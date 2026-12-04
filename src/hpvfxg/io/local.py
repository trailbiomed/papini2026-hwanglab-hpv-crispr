"""Readers for the committed screen data.

Everything the analysis reads comes from ``data/``, never from S3. These readers take a
:class:`~hpvfxg.screens.Screen` rather than a path so that no call site has to know the layout, and
they return plain pandas frames.
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import pandas as pd

from hpvfxg.screens import MLE_COVARIATE, SCORED_NORM, Engine, Norm, Screen

#: Columns in a counts matrix that are not samples.
COUNTS_INDEX_COLUMNS = ("guide", "gene")

def read_table(path: Path, **kwargs) -> pd.DataFrame:
    """Read a tab-separated table, transparently gunzipping a ``.gz``."""
    if path.suffix == ".gz":
        with gzip.open(path, "rt") as fh:
            return pd.read_csv(fh, sep="\t", **kwargs)
    return pd.read_csv(path, sep="\t", **kwargs)


def read_metadata(screen: Screen) -> dict:
    return json.loads(screen.metadata_path().read_text())


def declared_samples(screen: Screen) -> list[str]:
    """Sample labels the metadata declares, in declaration order."""
    return [s["sampleLabel"] for s in read_metadata(screen)["samples"]]


def read_counts(screen: Screen, *, declared_only: bool = True) -> pd.DataFrame:
    """The guide-by-sample count matrix.

    ``declared_only`` keeps the columns the metadata declares, which is what every QC view wants:
    the counts files carry extras that no comparison uses, including unassigned-barcode columns and
    CP-12_1's ``fresh_D40-2``. Dropping them silently would be wrong, so
    :func:`undeclared_sample_columns` reports them and this flag only decides whether they are read.

    Declared samples missing from the counts file are not an error here either; none of the five
    screens has one today, and :func:`missing_sample_columns` would name any that appeared.
    """
    counts = read_table(screen.counts_path())
    # One row per guide, not per guide-gene pair. A guide that maps to several genes appears once
    # per gene in the counts file, carrying the same read counts on every one of those rows: a
    # Dolcetto file has 60,094 rows for 57,050 guides, a Calabrese file 65,200 for 56,762. Summing
    # without this overcounts a sample's reads by up to 14%, which goes straight into coverage.
    # The duplicated rows agree exactly, so keeping the first is not an arbitrary choice between
    # conflicting values; it does mean the surviving `gene` label is only the first of several,
    # which is why no gene count is derived from this frame.
    counts = counts.drop_duplicates(subset=["guide"])
    if not declared_only:
        return counts
    keep = [c for c in COUNTS_INDEX_COLUMNS if c in counts.columns]
    keep += [s for s in declared_samples(screen) if s in counts.columns]
    return counts.loc[:, keep]


def sample_columns(counts: pd.DataFrame) -> list[str]:
    return [c for c in counts.columns if c not in COUNTS_INDEX_COLUMNS]


def counts_columns(screen: Screen) -> list[str]:
    """The counts file's sample columns, read from its header alone."""
    return sample_columns(read_table(screen.counts_path(), nrows=0))


def undeclared_sample_columns(screen: Screen) -> list[str]:
    """Counts columns the metadata does not declare."""
    declared = set(declared_samples(screen))
    return [c for c in counts_columns(screen) if c not in declared]


def missing_sample_columns(screen: Screen) -> list[str]:
    """Samples the metadata declares that the counts file does not carry."""
    present = set(counts_columns(screen))
    return [s for s in declared_samples(screen) if s not in present]


def qc_samples(screen: Screen) -> list[str]:
    """Declared samples the QC views cover, after any documented exclusion.

    This is the sample set for every QC figure and for the QC table. It is not the sample set for
    hit calling, which reads gene summaries and is unaffected.
    """
    excluded = set(screen.qc_excluded)
    return [s for s in declared_samples(screen) if s not in excluded]


def read_qc_counts(screen: Screen) -> pd.DataFrame:
    """The counts matrix restricted to the samples the QC views cover."""
    counts = read_counts(screen, declared_only=True)
    if not screen.qc_excluded:
        return counts
    keep = [c for c in COUNTS_INDEX_COLUMNS if c in counts.columns] + qc_samples(screen)
    return counts.loc[:, [c for c in keep if c in counts.columns]]


def read_gene_summary(screen: Screen, norm: Norm = SCORED_NORM) -> pd.DataFrame:
    """Gene-level MAGeCK results.

    For an MLE screen the ``patient`` covariate columns are dropped: it is a donor batch term the
    model fitted to absorb structure, and its Wald FDR calls thousands of genes that are not
    findings. For an RRA screen ``norm`` defaults to the normalization the paper scores.

    **The two engines scored different gene universes, and the difference is not cosmetic.**
    A guide that maps to several genes appears once per gene in the counts file. MAGeCK MLE kept
    every one of those pairs and scored all 24,246 genes on Dolcetto; MAGeCK RRA collapsed to one
    gene per guide and scored 23,073. So 1,173 genes on Dolcetto and 2,860 on Calabrese carry an
    Aim 1 result and have no Aim 2 row at all. In a cross-aim table that absence means not tested,
    never not a hit, and :func:`scored_genes` is how to ask which applies.

    A second asymmetry, confirmed against the engine's own logged command line: the RRA runs used
    ``--paired`` over two donor pairs, so their ``num`` column counts guide-by-replicate-pair
    observations where the MLE ``sgRNA`` column counts unique guides. GATA3 reads 6 against 3.
    Comparing the two directly compares different things.
    """
    if screen.engine is Engine.MLE:
        frame = read_table(screen.gene_summary_path())
        covariate = [c for c in frame.columns if c.startswith(f"{MLE_COVARIATE}|")]
        return frame.drop(columns=covariate)
    return read_table(screen.gene_summary_path(norm))


def read_sgrna_summary(screen: Screen, norm: Norm = SCORED_NORM) -> pd.DataFrame:
    """Guide-level MAGeCK RRA results, the file written beside the gene summary.

    The runs were ``--paired``, so a row is one guide in one replicate pair (``<seq>_r0``,
    ``<seq>_r1``), not one guide. MAGeCK may score a gene on fewer rows than are listed here; its
    gene summary's ``num`` is the count it used.
    """
    if screen.engine is not Engine.RRA:
        raise ValueError(f"{screen.screen_id} is not an RRA screen")
    gene_path = screen.gene_summary_path(norm)
    return read_table(gene_path.with_name(gene_path.name.replace(".gene_summary.", ".sgrna_summary.")))


def scored_genes(screen: Screen, norm: Norm = SCORED_NORM) -> set[str]:
    """Genes this screen produced a result for.

    The gene universe differs by engine, so whether a gene is missing from a screen's hit list
    because it was tested and not called, or because it was never scored at all, is a question
    only this can answer. A cross-aim table that does not ask it will read 1,173 Dolcetto genes
    and 2,860 Calabrese genes as not-a-hit in Aim 2 when they were never tested there.
    """
    summary = read_gene_summary(screen, norm)
    column = "Gene" if "Gene" in summary.columns else "id"
    return set(pd.Series(summary[column]).astype(str))
