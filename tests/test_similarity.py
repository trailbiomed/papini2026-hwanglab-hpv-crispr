"""Gene similarity on toy vectors, where wrong weighting would still give plausible clusters."""

import numpy as np
import pandas as pd

from hpvfxg.network.similarity import COMPLEX_FIELD, concatenate, field_matrix, gene_terms

VECTORS = {
    "common": np.array([1.0, 0.0, 0.0]),
    "kinase": np.array([0.0, 1.0, 0.0]),
    "ribosome": np.array([0.0, 0.0, 1.0]),
}


def test_a_term_every_gene_carries_contributes_nothing():
    term_lists = [["common", "kinase"], ["common", "ribosome"], ["common", "kinase"], ["common", "ribosome"]]
    vectors, _ = field_matrix(term_lists, VECTORS.__getitem__)
    np.testing.assert_allclose(vectors[0], VECTORS["kinase"])
    np.testing.assert_allclose(vectors[1], VECTORS["ribosome"])


def test_a_missing_field_lowers_similarity_in_proportion():
    """Two genes agreeing on the one field both have, one missing a second field: 1 / sqrt(2)."""
    names = field_matrix([["kinase"], ["kinase"]], VECTORS.__getitem__)
    go = field_matrix([["ribosome"], []], VECTORS.__getitem__)
    assert not go[1][1]
    vectors = concatenate([names, go])
    np.testing.assert_allclose(vectors[0] @ vectors[1], 1 / np.sqrt(2))


def test_identical_annotation_is_similarity_one():
    names = field_matrix([["kinase"], ["kinase"], ["ribosome"]], VECTORS.__getitem__)
    go = field_matrix([["kinase", "ribosome"], ["kinase", "ribosome"], ["ribosome"]], VECTORS.__getitem__)
    vectors = concatenate([names, go])
    similarity = vectors @ vectors.T
    np.testing.assert_allclose(similarity[0, 1], 1.0)
    np.testing.assert_allclose(np.diag(similarity), 1.0)
    assert similarity[0, 2] < 1.0


def test_the_complex_field_keeps_named_complexes_only():
    nodes = pd.DataFrame(
        {
            "gene": ["CHUK", "GAPDH"],
            "in_opentargets": [True, True],
            "go_cc": ["IkappaB kinase complex; cytoplasm; protein-containing complex", "cytosol"],
        }
    )
    assert gene_terms(nodes, COMPLEX_FIELD) == [["IkappaB kinase complex"], []]


def test_a_term_on_one_gene_weighs_as_a_term_on_two():
    vectors, _ = field_matrix(
        [["kinase", "unique"], ["kinase"], ["other"], ["other"]],
        {**VECTORS, "unique": np.array([0.0, 0.0, 1.0]), "other": np.array([1.0, 0.0, 0.0])}.__getitem__,
    )
    # kinase is on 2 of 4 genes and unique on 1: capped, both weigh log(4/2), an equal mix.
    np.testing.assert_allclose(vectors[0], np.array([0.0, 1.0, 1.0]) / np.sqrt(2))


def test_a_field_weighted_twice_counts_twice():
    names = field_matrix([["kinase"], ["kinase"], ["ribosome"]], VECTORS.__getitem__)
    process = field_matrix([["ribosome"], ["kinase"], ["ribosome"]], VECTORS.__getitem__)
    # names agree (cosine 1), process disagrees (cosine 0): weights 1 and 2 give 1/3.
    vectors = concatenate([names, process], [1.0, 2.0])
    np.testing.assert_allclose(vectors[0] @ vectors[1], 1 / 3)
