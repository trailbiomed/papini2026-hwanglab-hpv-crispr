"""Expression specificity and HPV-cancer prognostics, from the Human Protein Atlas 25.1.

``proteinatlas.tsv`` has 119 columns per gene. The committed copy keeps the RNA specificity of four
atlases and the TCGA prognostics of the two HPV-driven cancers, for every gene in the release. The
single cell type atlas is read per cell type, not per cell type group: the group call merges
related types, and the per-type call is the one that names keratinocyte subtypes.

HPA maps genes by Ensembl 109; the hits carry HGNC 2026-08-07's Ensembl IDs, so a gene whose ID
changed between the two is absent here rather than matched by symbol.
"""

from __future__ import annotations

import io
import zipfile
from functools import cache

import pandas as pd

from hpvfxg.annotate.sources import BY_ID, reference_path
from hpvfxg.io.provenance import read_gz

#: Atlas prefix in the release and the table's name for it. Each has a specificity category, a
#: distribution, a score and a "name: value;..." string of the tissues or cells it is specific to.
ATLASES = {
    "RNA tissue": "tissue",
    "RNA single cell type": "cell_type",
    "RNA cancer": "cancer",
    "RNA cell line": "cell_line",
}
#: The "specific" column's unit differs by atlas.
_SPECIFIC = {
    "RNA tissue": "nTPM",
    "RNA single cell type": "nCPM",
    "RNA cancer": "pTPM",
    "RNA cell line": "nTPM",
}
PROGNOSTICS = {
    "Cancer prognostics - Cervical Squamous Cell Carcinoma and Endocervical Adenocarcinoma (TCGA)": "cesc",
    "Cancer prognostics - Head and Neck Squamous Cell Carcinoma (TCGA)": "hnsc",
}


def _atlas_columns(prefix: str) -> list[str]:
    return [
        f"{prefix} specificity",
        f"{prefix} distribution",
        f"{prefix} specificity score",
        f"{prefix} specific {_SPECIFIC[prefix]}",
    ]


KEPT = ["Gene", "Ensembl", *(c for p in ATLASES for c in _atlas_columns(p)), *PROGNOSTICS]


def filter_atlas(raw: bytes) -> bytes:
    """Every gene's identity, the four atlases' RNA specificity and the two prognostic columns."""
    with zipfile.ZipFile(io.BytesIO(raw)) as archive:
        (member,) = archive.namelist()
        table = pd.read_csv(archive.open(member), sep="\t", dtype=str, keep_default_na=False)
    return table[KEPT].to_csv(sep="\t", index=False, lineterminator="\n").encode()


FILTERS = {"hpa_specificity": filter_atlas}

TRANSFORMS = {
    "hpa_specificity": f"every row of proteinatlas.tsv, columns {', '.join(KEPT)}; row order kept",
}


@cache
def expression() -> pd.DataFrame:
    """Per Ensembl gene ID: ``hpa_<atlas>_specificity``, ``_distribution`` and ``_specific``, and
    ``hpa_prognostic_cesc`` and ``_hnsc`` as HPA publishes them, e.g. "unprognostic (4.04e-1)"."""
    path = reference_path(BY_ID["hpa"])
    table = pd.read_csv(io.BytesIO(read_gz(path)), sep="\t", dtype=str, keep_default_na=False)
    out = pd.DataFrame({"ensembl_gene_id": table["Ensembl"]})
    for prefix, name in ATLASES.items():
        specificity, distribution, _, specific = _atlas_columns(prefix)
        out[f"hpa_{name}_specificity"] = table[specificity]
        out[f"hpa_{name}_distribution"] = table[distribution]
        out[f"hpa_{name}_specific"] = table[specific]
    for column, name in PROGNOSTICS.items():
        out[f"hpa_prognostic_{name}"] = table[column]
    return out.set_index("ensembl_gene_id")


__all__ = ["ATLASES", "FILTERS", "KEPT", "PROGNOSTICS", "TRANSFORMS", "expression", "filter_atlas"]
