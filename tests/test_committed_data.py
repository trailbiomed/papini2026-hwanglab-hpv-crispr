"""The committed data layer, checked against what the libraries and metadata claim.

These tests read ``data/`` and so are the ones that fail if a fetch went wrong or a file was
hand-edited. They assert facts the upstream documents state independently, not values read back
out of the same files.
"""

from __future__ import annotations

import hashlib

import pandas as pd
import pytest

from hpvfxg.annotate.sources import BY_ID, SHARE_ALIKE_TABLES, SOURCES, Source
from hpvfxg.io.local import declared_samples, read_counts, read_metadata, read_table, sample_columns
from hpvfxg.io.provenance import Provenance
from hpvfxg.manuscript.values import pipeline_commit
from hpvfxg.qc.counts import sample_role
from hpvfxg.screens import DATA_ROOT, SCREENS, Modality, Norm, donor_of_sample, get


def test_every_committed_file_has_a_record_that_matches_its_bytes():
    """Re-hash the committed bytes against PROVENANCE.json, offline and without git.

    Catches a file corrupted in transit or edited by hand, a file committed with no record, and a
    record left behind for a file that is gone.
    """
    doc = Provenance(DATA_ROOT / "PROVENANCE.json")
    on_disk = {
        str(p.relative_to(DATA_ROOT.parent))
        for p in DATA_ROOT.rglob("*")
        if p.is_file() and p.name != "PROVENANCE.json"
    }
    assert on_disk - set(doc.records) == set(), "committed files with no provenance record"
    assert set(doc.records) - on_disk == set(), "provenance records with no file"

    mismatched = [
        key
        for key, record in doc.records.items()
        if hashlib.sha256((DATA_ROOT.parent / key).read_bytes()).hexdigest() != record.sha256
    ]
    assert mismatched == [], f"committed bytes do not match their record: {mismatched}"


def test_every_reference_names_a_public_download_verified_against_its_pin():
    """A reader can re-download every reference, and its record proves the bytes are the pinned ones.

    Every source carries a pin now, OpenTargets tractability included, so an unpinned or
    unverified reference record is a regression rather than a source that offers no digest.
    """
    doc = Provenance(DATA_ROOT / "PROVENANCE.json")
    references = {k: r for k, r in doc.records.items() if k.startswith("data/reference/")}
    assert references, "expected the committed references"
    not_public = {k: r.source_uri for k, r in references.items() if not r.source_uri.startswith("https://")}
    assert not_public == {}, f"reference records that name no public download: {not_public}"
    unverified = [k for k, r in references.items() if not r.verified]
    assert unverified == [], f"reference records not verified against their pin: {unverified}"


def test_every_reference_pin_records_its_terms():
    """A pin a reader cannot attribute is one the release cannot redistribute."""
    for source in SOURCES:
        assert source.license and source.terms_url and source.citation, source.source_id
    with pytest.raises(ValueError, match="hgnc_next: pin has no license"):
        Source(source_id="hgnc_next", version="x", filename="x", url="https://example.org", terms_url="u", citation="c")


def test_share_alike_tables_name_real_columns_of_share_alike_sources():
    # A typo'd path or column would leave a table out of the data licence with every other gate green.
    for copy in SHARE_ALIKE_TABLES:
        assert BY_ID[copy.source_id].share_alike, copy
        header = pd.read_csv(DATA_ROOT.parent / copy.path, nrows=0).columns
        assert set(copy.columns) <= set(header), (copy.path, sorted(set(copy.columns) - set(header)))


def test_the_five_screens_record_one_pipeline_commit():
    # The methods no longer name the private pipeline's commit; this is what still says one ran.
    assert len(pipeline_commit()) == 7


@pytest.mark.parametrize("screen", SCREENS, ids=lambda s: s.screen_id)
def test_reading_counts_yields_one_row_per_library_guide(screen):
    """A guide that maps to several genes appears once per gene in the file.

    Read without deduplication those rows double-count its reads, and that number goes straight
    into fold coverage. Keeping the first row is safe because every row of a guide carries the
    same counts.
    """
    raw = read_table(screen.counts_path())
    assert len(raw) > screen.library_guides, "the premise: the file repeats multi-gene guides"
    assert int(raw.groupby("guide")[sample_columns(raw)].nunique().max().max()) == 1

    counts = read_counts(screen, declared_only=False)
    assert len(counts) == screen.library_guides
    assert bool(pd.Series(counts["guide"]).is_unique)


@pytest.mark.parametrize("screen", SCREENS, ids=lambda s: s.screen_id)
def test_both_donors_resolve_for_every_real_sample(screen):
    """Driven from the committed metadata, not from labels written by hand.

    The hand-written version of this missed that CP-14_1 writes its cell line bare, as 5139_D84
    rather than HFK5139_D84, so every one of its samples silently fell back to "no donor" and the
    donor comparison disappeared from its figure.
    """
    samples = declared_samples(screen)
    # A single pooled plasmid column genuinely has no donor; CP-14_1 has one.
    unresolved = [
        s for s in samples if sample_role(s) != "pDNA library" and donor_of_sample(s) is None
    ]
    assert unresolved == []
    assert {donor_of_sample(s) for s in samples} - {None} == {"1", "2"}


@pytest.mark.parametrize("screen", SCREENS, ids=lambda s: s.screen_id)
def test_metadata_agrees_with_the_registry(screen):
    # A mislabelled modality would flip the meaning of every hit the screen calls.
    metadata = read_metadata(screen)
    assert metadata["experimentName"] == screen.screen_id
    expected = "crispr_i" if screen.modality is Modality.CRISPRI else "crispr_a"
    assert metadata["experimentType"] == expected
    assert metadata["libraryId"] == screen.library_id


def test_rra_default_normalization_is_the_one_the_paper_scores():
    path = get("CP-12_1").gene_summary_path()
    assert path.parent.name == Norm.TOTAL.value
    assert "CP-12_1_cmp_1.gene_summary" in path.name
    assert path.exists()
