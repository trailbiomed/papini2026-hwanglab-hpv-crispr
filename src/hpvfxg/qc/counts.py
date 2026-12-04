"""Library representation and sample-level QC.

The statistics are ported from the QC module of the authors' screening pipeline and behave
identically. The table they feed reports read depth per guide; it does not report the
cells-per-sgRNA coverage the screens were designed around, which no counts matrix can measure.

The plotting is new. The original returns Bokeh objects for an HTML report; a preprint needs static
files, and donor has to be visible on the views that carry the donor comparison.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from hpvfxg.io.local import COUNTS_INDEX_COLUMNS, sample_columns
from hpvfxg.screens import day_of_sample, donor_of_sample, sample_role, standard_label


def gini_index(x) -> float:
    """Gini coefficient of a count vector, the sorted-rank estimator.

    0 is a perfectly even library, 1 is all reads on one guide. Ported unchanged.
    """
    x = np.asarray(x, dtype=float)
    if len(x) == 0 or np.sum(x) == 0:
        return float("nan")
    n = len(x)
    x_sorted = np.sort(x)
    i = np.arange(1, n + 1)
    return float((2 * np.sum(i * x_sorted) - (n + 1) * np.sum(x_sorted)) / (n * np.sum(x_sorted)))


def lorenz_curve(sample_data) -> tuple[np.ndarray, np.ndarray]:
    """Cumulative read fraction against cumulative guide fraction, both ascending."""
    sorted_counts = np.sort(np.asarray(sample_data, dtype=float))
    n = len(sorted_counts)
    cumulative = np.cumsum(sorted_counts)
    total = cumulative[-1]
    if total == 0:
        return np.arange(1, n + 1) / n, np.zeros(n)
    return np.arange(1, n + 1) / n, cumulative / total


def median_normalize(counts_matrix: np.ndarray) -> np.ndarray:
    """Median-scale normalization: divide each column by its median over the overall median.

    This is the normalization behind every PCA and correlation view in the QC section. It is not
    the normalization behind the Aim 2 hit calls, which use total count.
    """
    medians = np.median(counts_matrix, axis=0)
    overall = np.median(medians)
    scale = np.where(medians == 0, 1.0, medians / overall)
    return counts_matrix / scale


def qc_metrics(counts: pd.DataFrame) -> pd.DataFrame:
    """Per-sample representation metrics, one row per sample column."""
    samples = sample_columns(counts)
    rows = []
    for column in samples:
        # Cross out of pandas once: every statistic below is over a plain vector, and a Series
        # here only makes the types ambiguous without buying anything.
        values = np.asarray(counts[column], dtype=float)
        total = float(values.sum())
        rows.append(
            {
                "sample": column,
                "label": standard_label(column),
                "donor": donor_of_sample(column),
                "day": day_of_sample(column),
                "role": sample_role(column),
                "total_reads": int(total),
                "median_reads_per_guide": float(np.median(values)),
                "max_reads_per_guide": int(values.max()),
                "percent_zero_guides": float((values == 0).mean() * 100),
                "gini_index": gini_index(values),
            }
        )
    return pd.DataFrame(rows)


def log_normalized_matrix(counts: pd.DataFrame) -> tuple[np.ndarray, list[str]]:
    """log10 of median-normalized counts, guides by samples, with the sample names."""
    samples = sample_columns(counts)
    matrix = counts.loc[:, samples].to_numpy(dtype=float)
    return np.log10(median_normalize(matrix) + 1), samples


#: Seed for the PCA. With tens of thousands of guides and tens of samples, sklearn's solver
#: heuristic picks randomized SVD, which is unseeded by default and moves the coordinates a little
#: on every run. Rasterized output hides that - the shifts round to the same pixels - but the
#: vector output does not, and a figure that cannot be rebuilt identically cannot be diffed.
PCA_RANDOM_STATE = 0


def pca_coordinates(counts: pd.DataFrame, n_components: int = 2) -> tuple[pd.DataFrame, np.ndarray]:
    """PCA over samples of log10 median-normalized counts.

    Returns one row per sample with its coordinates, donor and role, plus the explained-variance
    percentages. Donor is a column here rather than something the plot parses, because the donor
    comparison for this paper rests on this view.
    """
    from sklearn.decomposition import PCA

    log_matrix, samples = log_normalized_matrix(counts)
    n_components = min(n_components, len(samples))
    pca = PCA(n_components=n_components, random_state=PCA_RANDOM_STATE)
    coordinates = pca.fit_transform(log_matrix.T)
    frame = pd.DataFrame(
        coordinates, columns=[f"PC{i + 1}" for i in range(n_components)]
    )
    frame.insert(0, "sample", samples)
    frame["donor"] = [donor_of_sample(s) for s in samples]
    frame["role"] = [sample_role(s) for s in samples]
    return frame, pca.explained_variance_ratio_ * 100


def guide_count_summary(counts: pd.DataFrame) -> dict[str, int]:
    """Shape facts a methods section states, from a counts matrix.

    Guides and samples only. A gene count is deliberately absent: the counts frame holds one row
    per guide, and a guide that maps to several genes kept only the first of them, so counting
    distinct genes here undercounts by 1,171 on Dolcetto and 2,858 on Calabrese. The number of
    genes a library targets comes from the chip file, which carries every guide-gene pair.
    """
    return {
        "n_guides": len(counts),
        "n_samples": len(sample_columns(counts)),
    }


__all__ = [
    "COUNTS_INDEX_COLUMNS",
    "gini_index",
    "guide_count_summary",
    "log_normalized_matrix",
    "lorenz_curve",
    "median_normalize",
    "pca_coordinates",
    "qc_metrics",
    "sample_role",
]
