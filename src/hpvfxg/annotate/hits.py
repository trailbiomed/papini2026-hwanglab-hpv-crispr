"""The prioritization table: each hit's screen calls and cluster, with what public releases know.

Every source is joined on an identifier, never a symbol: BioGRID through the hit's HGNC Entrez ID,
OpenTargets and HPA through its HGNC Ensembl ID. A gene with no record in a source leaves that
source's columns empty, so an empty cell reads "not in the source", never "no".
"""

from __future__ import annotations

import pandas as pd

from hpvfxg.annotate import biogrid, hpa, opentargets
from hpvfxg.annotate.hgnc import hgnc
from hpvfxg.network.umap_figure import hit_phenotypes
from hpvfxg.screens import SCREENS

VERSION = "bp_string"
CARRIED = [
    "gene",
    "hgnc_id",
    "hgnc_symbol",
    "ensembl_gene_id",
    "uniprot_id",
    *(s.short_title for s in SCREENS),
    "screens_hit",
    "phenotype",
    "common_essential",
    "protein_names",
    f"cluster_{VERSION}",
    f"ce_cluster_{VERSION}",
]
_BOOLEAN = ["biogrid_hpv16_e6", "biogrid_hpv16_e7", "biogrid_hr_low_throughput"]


def _biogrid(network: pd.DataFrame) -> pd.DataFrame:
    """BioGRID columns per hit. A hit with an Entrez ID and no interaction reads false or empty; a
    hit with no Entrez ID has nothing to look up and is empty throughout."""
    table = biogrid.gene_interactions()
    rows = []
    for hgnc_id in network["hgnc_id"]:
        entrez = hgnc().entrez(hgnc_id)
        if not entrez:
            rows.append({})
        elif entrez in table.index:
            rows.append(table.loc[entrez].to_dict())
        else:
            rows.append({c: False for c in _BOOLEAN} | {"biogrid_hr_n_pubs": 0})
    out = pd.DataFrame(rows, columns=list(table.columns), index=network.index)
    for column in _BOOLEAN:
        out[column] = out[column].astype("boolean")
    out["biogrid_hr_n_pubs"] = out["biogrid_hr_n_pubs"].astype("Int64")
    return out


def _by_ensembl(network: pd.DataFrame, source: pd.DataFrame) -> pd.DataFrame:
    return source.reindex(network["ensembl_gene_id"].replace("", None)).set_axis(network.index)


def hit_annotations(network: pd.DataFrame, clusters: pd.DataFrame) -> pd.DataFrame:
    """One row per hit of ``hit_nodes_network.csv``, in its order, with the annotation columns.

    ``clusters`` is ``embedding_clusters.csv``; only the ``bp_string`` rows are read.
    """
    labels = hit_phenotypes(network)
    phenotype = dict(zip(labels["gene"], labels["phenotype"], strict=True))
    table = network.assign(phenotype=[phenotype.get(g, "") for g in network["gene"]])[CARRIED]
    # Matched as text: read with keep_default_na=False, a cluster column with empty cells is "48"
    # where the cluster table's is 48, and an int-keyed lookup misses every gene silently.
    profile = clusters.loc[clusters["version"] == VERSION]
    keys = [str(c) for c in profile["cluster"]]
    size = dict(zip(keys, profile["size"], strict=True))
    top_bp = dict(zip(keys, profile["top_bp"], strict=True))
    cluster = [str(c) for c in table[f"cluster_{VERSION}"]]
    table["cluster_size"] = pd.array([size.get(c) for c in cluster], dtype="Int64")
    table["cluster_top_bp"] = [top_bp.get(c) for c in cluster]
    return pd.concat(
        [
            table,
            _biogrid(network),
            _by_ensembl(network, opentargets.tractability()),
            _by_ensembl(network, hpa.expression()),
        ],
        axis=1,
    )


__all__ = ["CARRIED", "VERSION", "hit_annotations"]
