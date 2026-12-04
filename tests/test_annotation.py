"""BioGRID orientation and absence, and the drug-name parse: each wrong answer would look plausible.

A swapped A/B side or "6b" read as "6" still yields believable flags, and a gene with no Entrez ID
read as "no interaction" looks exactly like a real negative.
"""

import pandas as pd
import pytest

from hpvfxg.annotate.biogrid import gene_interactions
from hpvfxg.annotate.hgnc import hgnc
from hpvfxg.annotate.hits import hit_annotations
from hpvfxg.annotate.opentargets import drug_names
from hpvfxg.paths import Section, table_dir


def _entrez(symbol: str) -> str:
    resolution = hgnc().resolve(symbol)
    assert resolution is not None
    return hgnc().entrez(resolution.hgnc_id)


def test_rb1_binds_e7_across_high_risk_types():
    rb1 = gene_interactions().loc[_entrez("RB1")]
    assert rb1["biogrid_hpv16_e7"]
    assert {"16", "18", "31", "33", "45"} <= set(rb1["biogrid_hr_e7_types"].split("; "))
    assert rb1["biogrid_hr_low_throughput"]
    assert "6b" in rb1["biogrid_e6e7_types"].split("; ")


def test_chuk_is_a_single_publication_hpv16_e7_interactor():
    chuk = gene_interactions().loc[_entrez("CHUK")]
    assert chuk["biogrid_hpv16_e7"]
    assert not chuk["biogrid_hpv16_e6"]
    assert chuk["biogrid_hr_n_pubs"] == 1


@pytest.mark.parametrize("symbol", ["NF2", "LATS2", "WWTR1", "KDF1", "IRF6"])
def test_hippo_and_differentiation_hits_have_no_e6_e7_interaction(symbol):
    assert _entrez(symbol) not in gene_interactions().index


def _table() -> pd.DataFrame:
    tables = table_dir(Section.INTEGRATION)
    network = pd.read_csv(tables / "hit_nodes_network.csv", keep_default_na=False)
    clusters = pd.read_csv(tables / "embedding_clusters.csv", keep_default_na=False)
    return hit_annotations(network, clusters).set_index("gene")


def test_every_clustered_gene_gets_its_cluster_size():
    """A cluster id read as text and looked up as a number leaves every size empty, silently."""
    table = _table()
    clustered = table.loc[table["cluster_bp_string"].astype(str) != ""]
    assert clustered["cluster_size"].notna().all()
    assert (clustered["cluster_top_bp"].fillna("") != "").any()


def test_a_gene_without_an_entrez_id_is_empty_not_false():
    table = _table()
    loc = table.loc[table.index.str.startswith("LOC")]
    assert len(loc) and loc["biogrid_hpv16_e6"].isna().all()
    # A gene with an Entrez ID and no interaction is a real negative: false, not empty.
    nf2 = table.loc["NF2"]
    assert not pd.isna(nf2["biogrid_hpv16_e6"]) and not nf2["biogrid_hpv16_e6"]
    assert nf2["biogrid_hr_n_pubs"] == 0


def test_drug_names_parse():
    assert drug_names("['']") == ""
    assert drug_names("['PITAVASTATIN CALCIUM', 'LOVASTATIN', 'LOVASTATIN']") == "PITAVASTATIN CALCIUM; LOVASTATIN"
