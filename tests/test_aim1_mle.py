"""Aim 1 hit calling: the two classifications whose errors would look like plausible answers, and the
composite rank, where a wrong scale or a ranked control still gives believable numbers."""

from __future__ import annotations

import pandas as pd

from hpvfxg.annotate.depmap import common_essentials
from hpvfxg.stats.hits import is_control
from hpvfxg.stats.mle import composite_rank


def test_the_common_essential_list_reads_as_bare_symbols():
    """A parse that kept the Entrez suffix would match no gene.

    That fails quietly: CRISPRa recovers almost no common essentials anyway, so a count of zero
    on CP-7_2 is the expected answer, and only CP-5_2 would show anything was wrong.
    """
    essentials = common_essentials()
    assert len(essentials) == 1523
    assert not [s for s in essentials if "(" in s or " " in s]
    assert {"AAMP", "AARS1", "RPL3"} <= essentials


def test_controls_are_told_apart_from_genes():
    """Counting a control feature as a gene moves a hit count by one or two, which looks real."""
    for feature in (
        "NO_SITE_12",
        "ONE_INTERGENIC_SITE_3",
        "POTENTIALLY_ACTIVE_317",
        "INACTIVE_8",
        "MULTIPLE_2",
        "XLOC_004521",
    ):
        assert is_control(feature), feature
    assert not [s for s in common_essentials() if is_control(s)]
    assert not is_control("C1orf112") and not is_control("HLA-A")


def _hits(rows: list[tuple[str, int, float, float, bool]], selection: str = "pos") -> pd.DataFrame:
    return pd.DataFrame(
        [{"gene": g, "selection": selection, "hit_count": n, "best_fdr": f, "best_beta": b, "is_control": c}
         for g, n, f, b, c in rows]
    )


def test_composite_rank_averages_ties_and_scales_to_100():
    ranks = composite_rank(_hits([("A", 5, 0.0, 2.0, False), ("B", 5, 0.01, -3.0, False), ("C", 1, 0.04, 1.0, False)]))
    # A and B tie on hit count at average rank 1.5 of 3: 100 * (1 - 0.5 / 2) = 75.
    assert ranks["hit_count_rank"].tolist() == [75.0, 75.0, 0.0]
    assert ranks["best_fdr_rank"].tolist() == [100.0, 50.0, 0.0]
    # |best beta| ranks B, whose beta is negative, first.
    assert ranks["best_beta_rank"].tolist() == [50.0, 100.0, 0.0]
    assert ranks["screen_rank"].round(4).tolist() == [75.0, 75.0, 0.0]
    single = composite_rank(_hits([("A", 2, 0.03, 1.0, False)]))
    assert single.iloc[0].tolist() == [100.0, 100.0, 100.0, 100.0]


def test_a_control_hit_is_left_unranked_and_does_not_move_the_genes():
    genes = [("A", 5, 0.0, 2.0, False), ("B", 1, 0.04, 1.0, False)]
    with_control = composite_rank(_hits([*genes, ("NO_SITE_1", 8, 0.0, 9.0, True)]))
    assert with_control.iloc[2].isna().all()
    assert with_control.iloc[:2].equals(composite_rank(_hits(genes)))
