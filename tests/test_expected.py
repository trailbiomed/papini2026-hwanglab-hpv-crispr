"""Expected-hit tables, where the wrong FDR or the wrong control family still looks plausible.

A point sized by the smaller of two FDRs, or a band that takes in the potentially active guides,
draws a believable figure; only the toy frames below tell them apart.
"""

import pandas as pd

from hpvfxg.paths import Section, table_dir
from hpvfxg.screens import get
from hpvfxg.stats import mle
from hpvfxg.stats.expected import aim1_table, aim2_rows, control_band


def _rra(rows: list[tuple[str, str, float, float]]) -> pd.DataFrame:
    return pd.DataFrame(
        [{"gene": g, "selection": s, "lfc": lfc, "fdr": fdr, "direction": f"{s}-direction"} for g, s, lfc, fdr in rows]
    )


def test_a_negative_lfc_carries_its_depletion_fdr_even_when_enrichment_is_smaller():
    calls = _rra([("RB1", "neg", -1.5, 0.9), ("RB1", "pos", -1.5, 0.01)])
    row = aim2_rows(get("CP-12_1"), calls, {"RB1": 6}).iloc[0]
    assert row["selection"] == "neg"
    assert row["fdr"] == 0.9
    assert row["direction"] == "neg-direction"
    assert not row["hit"]


def test_the_control_band_reads_negative_controls_only():
    rows = [(f"NO_SITE_{i}", "neg", -2.0, 1.0) for i in range(3)]
    rows += [(f"ONE_INTERGENIC_SITE_{i}", "neg", -2.0, 1.0) for i in range(2)]
    rows += [(f"POTENTIALLY_ACTIVE_{i}", "neg", 5.0, 1.0) for i in range(10)]
    rows += [(f"NO_SITE_{i}", "pos", -2.0, 1.0) for i in range(3)]
    band = control_band(get("CP-12_1"), _rra(rows))
    assert band["n_controls"] == 5
    assert band["median"] == -2.0


def test_rb1_and_myc_hit_time_points_match_the_aim1_union_table():
    union = pd.read_csv(table_dir(Section.HITS) / "aim1_union_hits.csv")
    screens = (get("CP-5_2"), get("CP-7_2"))
    table = aim1_table(screens, {s.screen_id: mle.calls(s) for s in screens})
    for screen, gene in (("CP-5_2", "RB1"), ("CP-7_2", "MYC")):
        hits = table.loc[(table["screen"] == screen) & (table["gene"] == gene) & table["hit"], "timepoint"]
        expected = union.loc[(union["screen"] == screen) & (union["gene"] == gene), "hit_timepoints"].item()
        assert ", ".join(hits) == expected
