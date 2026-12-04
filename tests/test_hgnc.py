"""HGNC resolution, where a wrong answer would join the wrong gene and still look plausible."""

from hpvfxg.annotate.hgnc import hgnc


def test_retired_screen_symbols_resolve_through_previous_symbols():
    """The libraries predate HGNC renaming FAM98B to TSLIG3B and NEPRO to RMP64."""
    resolver = hgnc()
    for screen_symbol, approved in (("FAM98B", "TSLIG3B"), ("NEPRO", "RMP64")):
        old = resolver.resolve(screen_symbol)
        new = resolver.resolve(approved)
        assert new is not None and new.match == "approved"
        assert old is not None and old.match == "previous"
        assert old.hgnc_id == new.hgnc_id and old.symbol == approved


def test_an_alias_two_records_share_resolves_to_nothing():
    """A20 is an alias of more than one approved gene; picking one would be a guess."""
    assert hgnc().resolve("A20") is None
