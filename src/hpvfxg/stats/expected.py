"""The expected-hit genes: how every screen scored five host genes HPV biology predicts.

RB1 and PTPN14 are degraded by E7, ZER1 is the CUL2 substrate receptor E7 uses to do it, UBE3A is
the ligase E6 uses to degrade p53, and both oncoproteins drive MYC. The tables here hold all five
in every screen, hit or not, so a non-hit reads as measured rather than missing.

Each builder takes the screens' ``calls`` frames rather than reading them, so the figure, the
tables and the tests see one set of frames.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence

import numpy as np
import pandas as pd

from hpvfxg.screens import Screen
from hpvfxg.stats.hits import FDR_THRESHOLD, NEG, POS

GENES = ("MYC", "PTPN14", "RB1", "UBE3A", "ZER1")
#: Okabe-Ito, kept clear of the grey hit cloud and the control band.
GENE_COLORS = {
    "MYC": "#D55E00",
    "PTPN14": "#009E73",
    "RB1": "#0072B2",
    "UBE3A": "#CC79A7",
    "ZER1": "#E69F00",
}
#: The libraries' negative controls: guides with no target site, and guides cutting one intergenic
#: site. The potentially active, inactive and multiple-site families are designed with, or carry,
#: a possible effect.
NEGATIVE_CONTROL_PREFIXES = ("NO_SITE_", "ONE_INTERGENIC_SITE_")


def _ordered(frame: pd.DataFrame, by: list[str]) -> pd.DataFrame:
    frame = frame.assign(_order=[GENES.index(g) for g in frame["gene"]])
    return frame.sort_values(["_order", *by], kind="stable").drop(columns="_order").reset_index(drop=True)


def aim1_table(screens: Sequence[Screen], calls: Mapping[str, pd.DataFrame]) -> pd.DataFrame:
    """One row per gene, Aim 1 screen and time point: beta, permutation FDR, selection, hit."""
    frames = []
    for screen in screens:
        frame = calls[screen.screen_id]
        frame = frame.loc[frame["gene"].isin(GENES)].copy()
        frame["modality"] = screen.modality.value
        frame["_screen"] = len(frames)
        frame["_day"] = [int(t.lstrip("D")) for t in frame["timepoint"]]
        frames.append(frame)
    table = _ordered(pd.concat(frames, ignore_index=True), ["_screen", "_day"])
    columns = ["gene", "screen", "modality", "timepoint", "beta", "fdr", "selection", "direction", "hit"]
    return table.loc[:, columns]


def aim2_rows(screen: Screen, calls: pd.DataFrame, num: Mapping[str, int]) -> pd.DataFrame:
    """Per gene, the gene LFC with the FDR, direction and hit call of the direction it points.

    RRA writes one LFC per gene and an FDR per direction. The smaller FDR is not taken: a gene can
    lean negative and still have a smaller enrichment FDR, and its point would then be sized by
    evidence for the direction it is not drawn in.
    """
    frame = calls.loc[calls["gene"].isin(GENES)]
    rows = []
    for gene, group in frame.groupby("gene", sort=False):
        by_selection = group.set_index("selection")
        lfc = float(by_selection.at[NEG, "lfc"])
        selection = NEG if lfc < 0 else POS
        row = by_selection.loc[selection]
        rows.append(
            {
                "gene": gene,
                "screen": screen.screen_id,
                "modality": screen.modality.value,
                "comparison": screen.comparison_label,
                "lfc": lfc,
                "selection": selection,
                "fdr": float(row["fdr"]),
                "direction": row["direction"],
                "hit": bool(row["fdr"] < FDR_THRESHOLD),
                "num": int(num[str(gene)]),
            }
        )
    return pd.DataFrame(rows)


def aim2_table(
    screens: Sequence[Screen], calls: Mapping[str, pd.DataFrame], summaries: Mapping[str, pd.DataFrame]
) -> pd.DataFrame:
    """:func:`aim2_rows` for every Aim 2 screen; ``summaries`` are the gene summaries, for ``num``."""
    frames = []
    for i, screen in enumerate(screens):
        summary = summaries[screen.screen_id]
        num = dict(zip(summary["id"].astype(str), summary["num"].astype(int), strict=True))
        frames.append(aim2_rows(screen, calls[screen.screen_id], num).assign(_screen=i))
    return _ordered(pd.concat(frames, ignore_index=True), ["_screen"]).drop(columns="_screen")


def guide_table(screens: Sequence[Screen], guides: Mapping[str, pd.DataFrame]) -> pd.DataFrame:
    """Every guide-by-replicate-pair row of the five genes, from each screen's per-guide summary."""
    frames = []
    for i, screen in enumerate(screens):
        frame = guides[screen.screen_id]
        frame = frame.loc[frame["Gene"].isin(GENES)]
        frames.append(
            pd.DataFrame(
                {
                    "gene": frame["Gene"].astype(str),
                    "screen": screen.screen_id,
                    "sgrna": frame["sgrna"].astype(str),
                    "lfc": frame["LFC"].astype(float),
                    "_screen": i,
                }
            )
        )
    table = _ordered(pd.concat(frames, ignore_index=True), ["_screen", "sgrna"])
    return table.drop(columns="_screen")


def control_band(screen: Screen, calls: pd.DataFrame) -> dict[str, object]:
    """The negative-control features' gene-level LFC: count, quartiles and median."""
    genes = np.asarray(calls["gene"], dtype=str)
    negative = np.array([g.startswith(NEGATIVE_CONTROL_PREFIXES) for g in genes])
    # The LFC is the same on both selection rows; one row per feature.
    lfc = np.asarray(calls.loc[negative & (np.asarray(calls["selection"]) == NEG), "lfc"], dtype=float)
    q25, median, q75 = np.percentile(lfc, [25, 50, 75])
    return {"screen": screen.screen_id, "n_controls": len(lfc), "q25": q25, "median": median, "q75": q75}


def control_bands(screens: Sequence[Screen], calls: Mapping[str, pd.DataFrame]) -> pd.DataFrame:
    return pd.DataFrame([control_band(s, calls[s.screen_id]) for s in screens])


def not_scored(screens: Sequence[Screen], scored: Mapping[str, set[str]]) -> list[tuple[str, str]]:
    """``(screen, gene)`` for each expected gene a screen produced no result for."""
    return [(s.screen_id, g) for s in screens for g in GENES if g not in scored[s.screen_id]]


def guide_median_mismatches(aim2: pd.DataFrame, guides: pd.DataFrame, tolerance: float = 0.01) -> pd.DataFrame:
    """Genes whose gene LFC is not the median of their per-guide rows, with both values and ``num``.

    MAGeCK can score a gene on fewer observations than its per-guide file lists, so the two can
    disagree. They are listed for the reader, not reconciled.
    """
    medians = guides.groupby(["gene", "screen"], sort=False)["lfc"].agg(["median", "size"]).reset_index()
    merged = aim2.merge(medians, on=["gene", "screen"])
    out = merged.loc[(merged["lfc"] - merged["median"]).abs() > tolerance]
    return out.rename(columns={"median": "guide_median", "size": "guide_rows"})[
        ["gene", "screen", "lfc", "guide_median", "guide_rows", "num"]
    ].reset_index(drop=True)


__all__ = [
    "GENES",
    "GENE_COLORS",
    "NEGATIVE_CONTROL_PREFIXES",
    "aim1_table",
    "aim2_rows",
    "aim2_table",
    "control_band",
    "control_bands",
    "guide_median_mismatches",
    "guide_table",
    "not_scored",
]
