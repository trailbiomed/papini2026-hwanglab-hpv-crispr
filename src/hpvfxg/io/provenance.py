"""Provenance for every committed input.

The repo commits its data so figures rebuild offline, which removes the usual way of asking where a
number came from. ``data/PROVENANCE.json`` is the replacement: for each committed file, the URI or
URL it came from, the digest of the bytes actually stored, and what the source said about them.

Verification is derived, not asserted. :attr:`Record.verified` compares the digest we computed
against the one the source published, so "we got what they had" is evidence rather than a claim.
"""

from __future__ import annotations

import gzip
import hashlib
import json
from dataclasses import asdict, dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

PROVENANCE_VERSION = 1


@dataclass
class Record:
    """One committed file and where it came from."""

    path: str
    source_uri: str
    sha256: str
    size_bytes: int
    #: Digest or ETag the source published, where it offers one. S3 ETags are the content MD5 only
    #: for single-part uploads, which is why the algorithm is named rather than assumed.
    upstream_digest: str | None = None
    upstream_digest_algo: str | None = None
    source_last_modified: str | None = None
    #: Set when the stored bytes are a recompression of what was fetched.
    stored_compression: str | None = None
    #: Digests of the decompressed content, so a recompression can still be compared upstream.
    #: Both are recorded because sources publish different algorithms: S3 ETags are MD5, the
    #: lab's pinned reference sources are SHA-256.
    content_sha256: str | None = None
    content_md5: str | None = None
    content_size_bytes: int | None = None
    n_rows: int | None = None
    source_version: str | None = None
    retrieved: str | None = None
    #: For a file computed from other committed files rather than fetched: each input's
    #: repo-relative path and content SHA-256, so a change upstream of it can be detected.
    derived_from: dict[str, str] | None = None
    #: Set when the committed file is a filtered copy rather than the download itself: the SHA-256
    #: of the raw download, and one sentence on what was kept. ``upstream_digest`` is then checked
    #: against the raw digest, since the committed content was never what the publisher shipped.
    derived_from_sha256: str | None = None
    transform: str | None = None

    @property
    def verified(self) -> bool:
        """True when a digest the source published matches one we computed from the bytes.

        False means unverified, not corrupt: a multipart S3 ETag is not a content digest and no
        comparison is possible, which is a different thing from a comparison that failed.
        """
        if self.upstream_digest is None or self.upstream_digest_algo is None:
            return False
        mine = {
            "sha256": self.derived_from_sha256 or self.content_sha256 or self.sha256,
            "md5": self.content_md5,
        }.get(self.upstream_digest_algo)
        if mine is None:
            return False
        return self.upstream_digest.lower() == mine.lower()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def md5_bytes(data: bytes) -> str:
    return hashlib.md5(data).hexdigest()


def write_gz(path: Path, data: bytes) -> tuple[str, int]:
    """Write ``data`` gzipped to ``path``, deterministically. Returns the stored digest and size.

    ``mtime=0`` matters: gzip stamps the current time into the header by default, so the same bytes
    would produce a different file on every fetch and the round-trip check in the plan could never
    pass.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    # GzipFile does not close a fileobj it was handed, so the outer `with` is what guarantees the
    # trailer is on disk before the bytes are read back and hashed.
    with path.open("wb") as raw, gzip.GzipFile(
        filename="", mode="wb", fileobj=raw, compresslevel=9, mtime=0
    ) as fh:
        fh.write(data)
    stored = path.read_bytes()
    return sha256_bytes(stored), len(stored)


def read_gz(path: Path) -> bytes:
    with gzip.open(path, "rb") as fh:
        return fh.read()


def now() -> str:
    return datetime.now(UTC).isoformat(timespec="seconds")


class Provenance:
    """The ``data/PROVENANCE.json`` document, keyed by repo-relative path."""

    def __init__(self, path: Path) -> None:
        self.path = path
        self.records: dict[str, Record] = {}
        if path.exists():
            self.load()

    def load(self) -> None:
        doc = json.loads(self.path.read_text())
        for key, raw in doc.get("files", {}).items():
            self.records[key] = Record(**raw)

    def add(self, record: Record) -> None:
        """Record a file, keeping its original retrieval date if the bytes have not changed.

        A re-fetch of identical bytes must leave this document identical too, or `make data-check`
        could never tell a changed source from a changed clock. So the date only moves when the
        content does.
        """
        previous = self.records.get(record.path)
        if previous is not None and previous.sha256 == record.sha256:
            record.retrieved = previous.retrieved
        if record.retrieved is None:
            record.retrieved = now()
        self.records[record.path] = record

    def prune(self, root: Path) -> list[str]:
        """Drop records whose file is no longer on disk, returning the paths removed.

        A fetch script that renames its output would otherwise leave the old entry behind, and a
        provenance document that lists files the repo does not have is worse than none.
        """
        gone = [key for key in self.records if not (root / key).exists()]
        for key in gone:
            del self.records[key]
        return gone

    def save(self) -> None:
        doc: dict[str, Any] = {
            "provenance_version": PROVENANCE_VERSION,
            "n_files": len(self.records),
            "files": {
                key: {k: v for k, v in asdict(rec).items() if v is not None}
                for key, rec in sorted(self.records.items())
            },
        }
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.path.write_text(json.dumps(doc, indent=2, sort_keys=False) + "\n")
