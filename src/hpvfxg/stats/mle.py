"""Aim 1 hit calling over the MAGeCK MLE time courses.

Logic ported from the authors' earlier Aim 1 analysis notebooks. A feature is a hit at a
time point when its permutation FDR (``<tp>|fdr``) is below the threshold, and its selection is
the sign of that time point's beta. The Wald FDR is never read: it is far more permissive, and
calling on it would multiply the hits without saying so.

Two things differ from the notebook. Control and unassigned features are tracked apart from genes
rather than counted as hits beside them. And the union table keeps every time point's beta and
FDR, where the notebook's version dropped the time points whose sign opposed the row's selection.

Everything here derives from :func:`calls`, one row per feature and time point. The tables and
the figure are views of it, so they cannot disagree about what a hit is.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from hpvfxg.annotate.depmap import common_essentials
from hpvfxg.io.local import read_gene_summary
from hpvfxg.screens import Engine, Screen
from hpvfxg.stats.hits import FDR_THRESHOLD, NEG, POS, is_control


def calls(screen: Screen, fdr_threshold: float = FDR_THRESHOLD) -> pd.DataFrame:
    """One row per feature and time point: beta, FDR, selection, and whether it is a hit."""
    if screen.engine is not Engine.MLE:
        raise ValueError(f"{screen.screen_id} is not an MLE screen")
    summary = read_gene_summary(screen)
    essentials = common_essentials()
    frames = []
    for timepoint in screen.betas:
        beta = summary[f"{timepoint}|beta"].to_numpy(dtype=float)
        fdr = summary[f"{timepoint}|fdr"].to_numpy(dtype=float)
        selection = np.where(beta > 0, POS, np.where(beta < 0, NEG, ""))
        frames.append(
            pd.DataFrame(
                {
                    "screen": screen.screen_id,
                    "gene": summary["Gene"].astype(str),
                    "timepoint": timepoint,
                    "beta": beta,
                    "fdr": fdr,
                    "selection": selection,
                    "hit": (fdr < fdr_threshold) & (selection != ""),
                }
            )
        )
    frame = pd.concat(frames, ignore_index=True)
    genes = np.asarray(frame["gene"], dtype=str)
    controls = np.array([is_control(g) for g in genes])
    frame["is_control"] = controls
    frame["common_essential"] = np.isin(genes, sorted(essentials)) & ~controls
    frame["direction"] = [
        screen.direction_of(enriched=s == POS).value if s else "" for s in frame["selection"]
    ]
    return frame


def counts_per_timepoint(screen: Screen, frame: pd.DataFrame | None = None) -> pd.DataFrame:
    """Hits per time point and selection: genes, control features and common essentials apart."""
    frame = calls(screen) if frame is None else frame
    timepoint = np.asarray(frame["timepoint"], dtype=str)
    selection = np.asarray(frame["selection"], dtype=str)
    hit = np.asarray(frame["hit"], dtype=bool)
    control = np.asarray(frame["is_control"], dtype=bool)
    essential = np.asarray(frame["common_essential"], dtype=bool)
    rows = []
    for tp in screen.betas:
        for sel in (POS, NEG):
            at = hit & (timepoint == tp) & (selection == sel)
            rows.append(
                {
                    "screen": screen.screen_id,
                    "modality": screen.modality.value,
                    "timepoint": tp,
                    "selection": sel,
                    "direction": screen.direction_of(enriched=sel == POS).value,
                    "gene_hits": int(np.count_nonzero(at & ~control)),
                    "control_hits": int(np.count_nonzero(at & control)),
                    "common_essential_hits": int(np.count_nonzero(at & essential)),
                }
            )
    return pd.DataFrame(rows)


def direction_rank(frame: pd.DataFrame, selection: str, last: str = "D60") -> pd.DataFrame:
    """Rank every feature at the last time point by its evidence for one selection.

    Features with that beta sign come first: FDR ascending, ties to the larger |beta|, then the
    symbol, so every rank is unique and stable. Features with the opposite sign follow in the
    reverse of their own order, so the one most confidently selected the other way ranks last.

    Every feature gets a rank, because a comparison across screens needs one for every gene. A
    same-sign-only rank left 133 of the 368 CRISPRi depletion hits with no CRISPRa enrichment rank,
    their CRISPRa beta being negative, and so with no place on the paired plot.
    """
    at = frame[frame["timepoint"] == last].reset_index(drop=True)
    at["abs_beta"] = np.abs(np.asarray(at["beta"], dtype=float))
    # np.lexsort sorts by its last key first: FDR, then |beta| descending, then gene.
    best_first = np.lexsort(
        (
            np.asarray(at["gene"], dtype=str),
            -np.asarray(at["abs_beta"], dtype=float),
            np.asarray(at["fdr"], dtype=float),
        )
    )
    same = np.asarray(at["selection"], dtype=str)[best_first] == selection
    order = np.concatenate([best_first[same], best_first[~same][::-1]])
    at = at.iloc[order].reset_index(drop=True)
    at["rank"] = np.arange(1, len(at) + 1)
    return at


def paired_ranks(
    crispri: pd.DataFrame, crispra: pd.DataFrame, i_selection: str, a_selection: str, last: str = "D60"
) -> pd.DataFrame:
    """One row per gene scored by both screens: its rank in each screen's named selection.

    Genes are matched by exact symbol. Control features are left out: the two libraries' controls
    are different guides under shared family names, not one feature measured twice.
    """
    columns = ["gene", "rank", "hit", "common_essential"]
    sides = []
    for frame, selection, prefix in ((crispri, i_selection, "i"), (crispra, a_selection, "a")):
        ranked = direction_rank(frame, selection, last)
        ranked = ranked[~np.asarray(ranked["is_control"], dtype=bool)]
        ranked = ranked.assign(hit=np.asarray(ranked["hit"], dtype=bool) & (ranked["selection"] == selection))
        side = ranked[columns].copy()
        side.columns = [columns[0], *(f"{prefix}_{c}" for c in columns[1:])]
        sides.append(side)
    paired = sides[0].merge(sides[1], on="gene", how="inner")
    paired["common_essential"] = paired["i_common_essential"] | paired["a_common_essential"]
    return paired.drop(columns=["i_common_essential", "a_common_essential"])


def union_hits(screen: Screen, frame: pd.DataFrame | None = None) -> pd.DataFrame:
    """Every feature that is a hit at any time point, one row per selection it was called in.

    Laid out like the notebook's "Union of Hits Across Timepoints": the summary columns are taken
    over hit time points only, and every time point's beta and FDR follow as columns.
    """
    frame = calls(screen) if frame is None else frame
    wide_beta = frame.pivot(index="gene", columns="timepoint", values="beta")
    wide_fdr = frame.pivot(index="gene", columns="timepoint", values="fdr")
    ranks: dict[tuple[str, str], int] = {}
    for sel in (POS, NEG):
        ranked = direction_rank(frame, sel, screen.betas[-1])
        ranks.update(
            {(str(g), sel): int(r) for g, r in zip(ranked["gene"], ranked["rank"], strict=True)}
        )
    hits = frame[frame["hit"]]
    pairs = sorted({(str(g), str(s)) for g, s in zip(hits["gene"], hits["selection"], strict=True)})
    gene_of = np.asarray(hits["gene"], dtype=str)
    sel_of = np.asarray(hits["selection"], dtype=str)
    rows = []
    for gene, selection in pairs:
        group = hits[(gene_of == gene) & (sel_of == selection)]
        # Rows arrive in time-point order, because calls() stacks the time points in order.
        tps = np.asarray(group["timepoint"], dtype=str)
        betas = np.asarray(group["beta"], dtype=float)
        fdrs = np.asarray(group["fdr"], dtype=float)
        best_fdr = int(np.argmin(fdrs))
        best_beta = int(np.argmax(betas if selection == POS else -betas))
        row: dict[str, object] = {
            "screen": screen.screen_id,
            "modality": screen.modality.value,
            "gene": gene,
            "is_control": bool(np.asarray(group["is_control"], dtype=bool)[0]),
            "common_essential": bool(np.asarray(group["common_essential"], dtype=bool)[0]),
            "selection": selection,
            "direction": str(np.asarray(group["direction"], dtype=str)[0]),
            "hit_count": len(tps),
            "hit_timepoints": ", ".join(tps),
            "best_fdr": float(fdrs[best_fdr]),
            "best_fdr_timepoint": str(tps[best_fdr]),
            "best_beta": float(betas[best_beta]),
            "best_beta_timepoint": str(tps[best_beta]),
            "median_beta": float(np.median(betas)),
            "mean_beta": float(np.mean(betas)),
            "d60_rank": ranks.get((gene, selection)),
        }
        for tp in screen.betas:
            row[f"{tp}_beta"] = float(wide_beta.at[gene, tp])
            row[f"{tp}_fdr"] = float(wide_fdr.at[gene, tp])
        rows.append(row)
    table = pd.DataFrame(rows)
    table["d60_rank"] = table["d60_rank"].astype("Int64")
    # Positive selection first, then the notebook's order: most time points hit, then best FDR.
    order = np.lexsort(
        (
            np.asarray(table["gene"], dtype=str),
            np.asarray(table["best_fdr"], dtype=float),
            -np.asarray(table["hit_count"], dtype=int),
            np.asarray(table["selection"], dtype=str) != POS,
        )
    )
    table = table.iloc[order].reset_index(drop=True)
    return pd.concat([table, composite_rank(table)], axis=1)


#: The composite rank's columns, each 0-100 with 100 best.
RANK_COLUMNS = ["hit_count_rank", "best_fdr_rank", "best_beta_rank", "screen_rank"]


def _scaled(values: pd.Series, ascending: bool) -> pd.Series:
    n = len(values)
    if n == 1:
        return pd.Series(100.0, index=values.index)
    return 100 * (1 - (values.rank(ascending=ascending, method="average") - 1) / (n - 1))


def composite_rank(table: pd.DataFrame) -> pd.DataFrame:
    """The Aim 1 notebook's composite rank, per selection, over gene hits only.

    Hit count (more is better), best FDR (lower) and |best beta| (larger) are each ranked with ties
    averaged and scaled to 0-100; ``screen_rank`` is their mean. Ported from ``add_aggregate_rank``
    in the authors' earlier Aim 1 summary notebook, which ranked control features
    with the genes; here a control is left unranked, so one cannot push every gene's rank down.
    Computed before any rounding, which would tie FDRs that differ below it.
    """
    out = pd.DataFrame(np.nan, index=table.index, columns=RANK_COLUMNS)
    genes = ~table["is_control"].astype(bool)
    for selection in (POS, NEG):
        rows = table.loc[genes & (table["selection"] == selection)]
        if rows.empty:
            continue
        out.loc[rows.index, "hit_count_rank"] = _scaled(rows["hit_count"], ascending=False)
        out.loc[rows.index, "best_fdr_rank"] = _scaled(rows["best_fdr"], ascending=True)
        out.loc[rows.index, "best_beta_rank"] = _scaled(rows["best_beta"].abs(), ascending=False)
    out["screen_rank"] = out[RANK_COLUMNS[:3]].mean(axis=1, skipna=False)
    return out


__all__ = [
    "RANK_COLUMNS",
    "calls",
    "composite_rank",
    "counts_per_timepoint",
    "direction_rank",
    "paired_ranks",
    "union_hits",
]
