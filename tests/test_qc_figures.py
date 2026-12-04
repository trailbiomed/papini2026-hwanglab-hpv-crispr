"""The QC panels and the committed QC table."""

from __future__ import annotations

import matplotlib
import pandas as pd
import pytest

matplotlib.use("Agg")

from hpvfxg.figures.qc_panels import _ordered, lorenz_frame
from hpvfxg.io.local import qc_samples, read_qc_counts, sample_columns
from hpvfxg.paths import Section, table_dir
from hpvfxg.screens import (
    SCREENS,
    Aim,
    Engine,
    Modality,
    Screen,
    get,
    standard_label,
)

TABLE = table_dir(Section.QC) / "sample_metrics.csv"


@pytest.fixture(scope="module")
def table() -> pd.DataFrame:
    return pd.read_csv(TABLE)


@pytest.mark.parametrize("screen", SCREENS, ids=lambda s: s.screen_id)
def test_qc_covers_exactly_the_declared_samples_less_any_exclusion(screen):
    counts = read_qc_counts(screen)
    assert sample_columns(counts) == qc_samples(screen)
    # Nothing undeclared survives into the views: no unassigned-barcode column, and none of the
    # other arm's timepoints on the two screens that share a counts file.
    assert not [c for c in sample_columns(counts) if "Unlabeled" in c]
    # Nothing held out survives either.
    assert not set(sample_columns(counts)) & set(screen.qc_excluded)


def test_the_standard_label_reconciles_the_three_upstream_schemes(table):
    # The source label is how the screen wrote it and is never discarded; the standard label is
    # what every figure and cross-screen view renders.
    for source, label in zip(table["sample"], table["label"], strict=True):
        assert label == standard_label(source)
    # Standard labels are unique within a screen, or a figure would stack two bars on one tick.
    for _, rows in table.groupby("screen"):
        assert len(set(rows["label"])) == len(rows)

    by_label = table.set_index(["screen", "label"])
    # The same donor-1 day-70 harvest, written three ways upstream.
    assert by_label.loc[("CP-13_1", "D70_1"), "sample"] == "Aim1_D70-1"
    assert by_label.loc[("CP-14_1", "D70_1"), "sample"] == "5139_D70"
    assert by_label.loc[("CP-12_1", "D26_1"), "sample"] == "fresh_D26-1"
    # Donor numbering follows the metadata: 1 is HFK5139.
    assert by_label.loc[("CP-14_1", "D84_1"), "sample"] == "5139_D84"
    assert by_label.loc[("CP-14_1", "D84_2"), "sample"] == "5137_D84"

    # CP-13_1's donors were harvested on different days. The label states the day that sample was
    # taken; which days pair is a property of the contrast, not of a sample.
    rows = table[table["screen"] == "CP-13_1"].set_index("label")
    assert rows.loc["D70_1", "day"] == 70
    assert rows.loc["D74_2", "day"] == 74
    assert set(rows.index) == {"D70_1", "D84_1", "D74_2", "D88_2"}


def test_a_figure_built_from_the_committed_table_keeps_its_donor_grouping(table):
    """The donor column survives CSV as a float, and the lookup used to be keyed on the string.

    A figure built from `tables/` therefore lost its donor grouping entirely while one built from
    the in-memory frame kept it. The cross-screen Gini figure takes this path, so both must agree.
    """
    screen = get("CP-5_2")
    frame = _ordered(table.loc[table["screen"] == screen.screen_id], screen)
    assert set(frame["donor_name"]) == {"Donor 1 (HFK5139)", "Donor 2 (HFK5137)"}


def test_cp14_holds_its_plasmid_pool_out_of_qc(table):
    """A deliberate exception, so the three Aim 2 screens are read on the same footing.

    CP-14_1 declares a pDNA column; CP-12_1 and CP-13_1 declare none. Left in, it would make
    CP-14_1's guide distribution look different from the other two for a reason that is not
    biological, since a plasmid pool is near-even by construction and a selected population is not.
    """
    screen = get("CP-14_1")
    assert screen.qc_excluded == ("pDNA",)
    assert screen.qc_exclusion_reason

    rows = table[table["screen"] == "CP-14_1"]
    assert "pDNA" not in set(rows["sample"])
    assert set(rows["role"]) == {"timepoint"}
    # All three Aim 2 screens now carry the same number of QC samples.
    counts = {s: len(table[table["screen"] == s]) for s in ("CP-12_1", "CP-13_1", "CP-14_1")}
    assert set(counts.values()) == {4}, counts

    # The exclusion is specific to CP-14_1, not a rule about plasmid pools. Aim 1 declares pDNA
    # on both screens and both comparisons use it as the library reference.
    for screen_id in ("CP-5_2", "CP-7_2"):
        assert "pDNA library" in set(table[table["screen"] == screen_id]["role"]), screen_id
        assert get(screen_id).qc_excluded == ()

    # An exclusion with no reason is refused when the screen is declared.
    with pytest.raises(ValueError, match="without a reason"):
        Screen(
            screen_id="CP-0_0", aim=Aim.ANOIKIS, modality=Modality.CRISPRI, engine=Engine.RRA,
            library_id="CP0055", library_name="Dolcetto Set A",
            qc_excluded=("pDNA",),
        )


@pytest.mark.parametrize("screen", SCREENS, ids=lambda s: s.screen_id)
def test_every_plotted_lorenz_curve_reaches_the_corner(screen):
    """Thinning with a plain [::step] dropped each curve's last point.

    On a bottlenecked sample the final fraction of a percent of guides holds most of the reads, so
    the committed CP-14_1 D84_1 curve stopped at 25% of reads and hid the bottleneck it exists to
    show. Every curve must end at (1, 1).
    """
    frame = lorenz_frame(read_qc_counts(screen))
    for label, curve in frame.groupby("label"):
        last = curve.iloc[-1]
        assert last["guide_fraction"] == pytest.approx(1.0), label
        assert last["read_fraction"] == pytest.approx(1.0), label
