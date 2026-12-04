"""Provenance records derive verification from digests rather than asserting it."""

from __future__ import annotations

import pytest

from hpvfxg.io.provenance import Record, md5_bytes, sha256_bytes
from hpvfxg.screens import UNCONFIGURED_PRODUCER, producer_bucket

PAYLOAD = b"guide\tgene\tD24-1\nAAAA\tGATA3\t42\n"


def _record(**overrides) -> Record:
    base = {
        "path": "data/x.txt.gz",
        "source_uri": "s3://bucket/x.txt",
        "sha256": "stored",
        "size_bytes": 10,
        "content_sha256": sha256_bytes(PAYLOAD),
        "content_md5": md5_bytes(PAYLOAD),
    }
    return Record(**(base | overrides))


def test_verification_is_derived_from_digests():
    assert _record(upstream_digest=md5_bytes(PAYLOAD), upstream_digest_algo="md5").verified
    assert not _record(upstream_digest="0" * 32, upstream_digest_algo="md5").verified
    # A multipart S3 ETag is not a content digest, so no comparison is possible. The record has to
    # be able to say that without claiming the bytes are wrong.
    unverifiable = _record(upstream_digest=None, upstream_digest_algo=None)
    assert not unverifiable.verified
    assert unverifiable.upstream_digest is None


def test_an_unset_producer_bucket_exits_with_one_plain_line(monkeypatch):
    # A reader without the private store must be told why, not handed a boto3 credentials error.
    monkeypatch.delenv("PRODUCER_BUCKET", raising=False)
    with pytest.raises(SystemExit) as exc:
        producer_bucket()
    message = str(exc.value)
    assert message == UNCONFIGURED_PRODUCER
    assert "\n" not in message
    assert "private" in message and "SHA-256" in message and "PROVENANCE.json" in message
