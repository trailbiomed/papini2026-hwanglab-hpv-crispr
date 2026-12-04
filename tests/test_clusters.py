"""The common-essential cluster threshold, where >= and > give plausible but different figures, and
region naming, where a reused or dropped term still reads as a believable name."""

from hpvfxg.network.clusters import ce_clusters
from hpvfxg.network.umap_figure import region_name


def test_a_pair_with_one_common_essential_is_a_common_essential_cluster():
    cluster_of = {"A": 1, "B": 1, "C": 2, "D": 2}
    essential = {"A": True, "B": False, "C": False, "D": False}
    assert ce_clusters(cluster_of, essential) == {1}


def test_a_singleton_common_essential_is_its_own_common_essential_cluster():
    assert ce_clusters({"A": 1, "B": 2}, {"A": True, "B": False}) == {1}


def test_two_term_names_skip_terms_a_larger_cluster_took():
    """Shaped like clusters 7 and 28, which share their process terms."""
    used: set[str] = set()
    larger = region_name("mitochondrial translation; translation", "ribonucleoprotein complex", used, n_terms=2)
    # Each term wraps on its own at 24 characters; "mitochondrial translation" is 25.
    assert larger == "mitochondrial\ntranslation\ntranslation"
    smaller = region_name("mitochondrial translation; translation", "ribonucleoprotein complex", used, n_terms=2)
    assert smaller == "ribonucleoprotein\ncomplex"


def test_one_term_names_are_unchanged():
    used: set[str] = set()
    assert region_name("lipid metabolic process; steroid biosynthetic process", "", used) == "lipid metabolic process"
    assert region_name("lipid metabolic process; steroid biosynthetic process", "", used) == (
        "steroid biosynthetic\nprocess"
    )
