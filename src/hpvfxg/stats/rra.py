"""Aim 2 hit calling over the MAGeCK RRA comparisons.

Logic ported from ``extract_direction`` in the authors' earlier Aim 2 analysis notebooks. A
feature is a hit in a direction when that direction's FDR in the total-count gene summary is below
the threshold. Its rank is MAGeCK's own ``<dir>|rank``, copied unchanged so the figure and the
tables quote the number a reader finds in the engine's output. That rank orders by RRA score, not
by FDR, so the two need not agree.

Everything here derives from :func:`calls`, one row per feature and direction, so the tables and
the figure cannot disagree about what a hit is.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from hpvfxg.annotate.depmap import common_essentials
from hpvfxg.io.local import read_gene_summary
from hpvfxg.screens import Engine, Screen
from hpvfxg.stats.hits import FDR_THRESHOLD, NEG, POS, is_control

#: Depletion first: the order of the figure's columns and of every table.
SELECTIONS = (NEG, POS)


def calls(screen: Screen, fdr_threshold: float = FDR_THRESHOLD) -> pd.DataFrame:
    """One row per feature and direction: FDR, LFC, MAGeCK rank, and whether it is a hit."""
    if screen.engine is not Engine.RRA:
        raise ValueError(f"{screen.screen_id} is not an RRA screen")
    summary = read_gene_summary(screen)
    genes = summary["id"].astype(str)
    controls = np.array([is_control(g) for g in genes])
    essential = np.isin(np.asarray(genes, dtype=str), sorted(common_essentials())) & ~controls
    frames = []
    for selection in SELECTIONS:
        fdr = summary[f"{selection}|fdr"].to_numpy(dtype=float)
        frames.append(
            pd.DataFrame(
                {
                    "screen": screen.screen_id,
                    "gene": genes,
                    "selection": selection,
                    "fdr": fdr,
                    "lfc": summary[f"{selection}|lfc"].to_numpy(dtype=float),
                    "rank": summary[f"{selection}|rank"].to_numpy(dtype=int),
                    "hit": fdr < fdr_threshold,
                    "is_control": controls,
                    "common_essential": essential,
                    "direction": screen.direction_of(enriched=selection == POS).value,
                }
            )
        )
    return pd.concat(frames, ignore_index=True)


def counts_per_screen(screen: Screen, frame: pd.DataFrame | None = None) -> pd.DataFrame:
    """Hits per direction: genes, control features and common essentials apart."""
    frame = calls(screen) if frame is None else frame
    selection = np.asarray(frame["selection"], dtype=str)
    hit = np.asarray(frame["hit"], dtype=bool)
    control = np.asarray(frame["is_control"], dtype=bool)
    essential = np.asarray(frame["common_essential"], dtype=bool)
    rows = []
    for sel in SELECTIONS:
        at = hit & (selection == sel)
        rows.append(
            {
                "screen": screen.screen_id,
                "modality": screen.modality.value,
                "comparison": screen.comparison_label,
                "selection": sel,
                "direction": screen.direction_of(enriched=sel == POS).value,
                "gene_hits": int(np.count_nonzero(at & ~control)),
                "control_hits": int(np.count_nonzero(at & control)),
                "common_essential_hits": int(np.count_nonzero(at & essential)),
            }
        )
    return pd.DataFrame(rows)


def union_hits(frames: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """Every gene that is a hit in any comparison, one row each, every comparison's numbers beside.

    ``frames`` maps screen id to its :func:`calls` frame. A gene a library does not target has no
    row in that screen's frame, so its columns stay empty after the outer merge: not tested,
    which is never the same as not a hit.
    """
    genes = [f.loc[~f["is_control"].astype(bool)] for f in frames.values()]
    hit_genes = sorted(set().union(*(set(f.loc[f["hit"].astype(bool), "gene"]) for f in genes)))
    union = pd.DataFrame({"gene": hit_genes})
    hit_in: dict[str, list[str]] = {g: [] for g in hit_genes}
    for screen_id, frame in zip(frames, genes, strict=True):
        for sel in SELECTIONS:
            at = frame.loc[(frame["selection"] == sel) & frame["gene"].isin(hit_genes)]
            for gene, direction in zip(at.loc[at["hit"].astype(bool), "gene"], at.loc[at["hit"].astype(bool), "direction"], strict=True):
                hit_in[gene].append(f"{screen_id} {sel} ({direction})")
            prefix = f"{screen_id}_{sel}"
            columns = at[["gene", "fdr", "lfc", "rank", "hit"]].rename(
                columns={c: f"{prefix}_{c}" for c in ("fdr", "lfc", "rank", "hit")}
            )
            union = union.merge(columns, on="gene", how="left")
            union[f"{prefix}_rank"] = union[f"{prefix}_rank"].astype("Int64")
            union[f"{prefix}_hit"] = union[f"{prefix}_hit"].astype("boolean")
    essentials = common_essentials()
    union.insert(1, "common_essential", [g in essentials for g in hit_genes])
    union.insert(2, "hit_count", [len(hit_in[g]) for g in hit_genes])
    union.insert(3, "hit_in", ["; ".join(hit_in[g]) for g in hit_genes])
    fdr_columns = [c for c in union.columns if c.endswith("_fdr")]
    union["best_fdr"] = union[fdr_columns].min(axis=1)
    union = union.sort_values(["hit_count", "best_fdr", "gene"], ascending=[False, True, True])
    return union.drop(columns="best_fdr").reset_index(drop=True)


__all__ = ["SELECTIONS", "calls", "counts_per_screen", "union_hits"]
