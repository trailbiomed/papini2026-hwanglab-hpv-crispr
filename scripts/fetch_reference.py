"""Populate ``data/reference/`` from the pinned sources in :mod:`hpvfxg.annotate.sources`.

Default sources are fetched; on-demand ones must be named. A source with a pinned digest is
verified before it is stored, and a mismatch is fatal: a reference that changed under its pin is
exactly the failure the pinning exists to catch.

    uv run --extra fetch python scripts/fetch_reference.py
    uv run --extra fetch python scripts/fetch_reference.py --source string_aliases --source string_physical_links
"""

from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from hpvfxg.annotate import biogrid, hpa, string
from hpvfxg.annotate.sources import BY_ID, SOURCES, Source, reference_path
from hpvfxg.io.provenance import (
    Provenance,
    Record,
    md5_bytes,
    sha256_bytes,
    write_gz,
)
from hpvfxg.screens import DATA_ROOT

#: Each filter sits in the module whose reader depends on its output.
FILTERS = {**string.FILTERS, **biogrid.FILTERS, **hpa.FILTERS}
TRANSFORMS = {**string.TRANSFORMS, **biogrid.TRANSFORMS, **hpa.TRANSFORMS}


def load_bytes(source: Source) -> tuple[bytes, str]:
    """Return the source's uncompressed bytes and the URL they came from.

    Always uncompressed, whatever the source shipped, because the caller gzips on write and records
    digests of the content. One rule decides it, the gzip magic number, rather than a filename:
    trusting a `.gz` suffix once returned compressed bytes that were then gzipped a second time.
    """
    import requests

    response = requests.get(source.url, timeout=300)
    response.raise_for_status()
    raw, origin = response.content, source.url

    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    return raw, origin


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", action="append", help="fetch these source ids only")
    args = parser.parse_args()

    if args.source:
        unknown = [s for s in args.source if s not in BY_ID]
        if unknown:
            raise SystemExit(f"unknown source(s): {', '.join(unknown)}")
        wanted = [BY_ID[s] for s in args.source]
    else:
        wanted = [s for s in SOURCES if not s.on_demand]

    prov = Provenance(DATA_ROOT / "PROVENANCE.json")

    for source in wanted:
        raw, origin = load_bytes(source)
        content_sha, content_md5 = sha256_bytes(raw), md5_bytes(raw)

        if source.sha256 and content_sha != source.sha256:
            raise SystemExit(
                f"{source.source_id}: digest mismatch against the pin.\n"
                f"  expected {source.sha256}\n  got      {content_sha}\n"
                f"  from     {origin}\n"
                "The pinned artifact changed, or this is a different copy. Resolve before using it."
            )

        # A filtered reference is cut from the verified download, so the pin still means
        # something; the raw digest and the filter go on the record.
        raw_sha = None
        if source.filter:
            raw_sha = content_sha
            raw = FILTERS[source.filter](raw)
            content_sha, content_md5 = sha256_bytes(raw), md5_bytes(raw)

        dest = reference_path(source)
        stored_sha, stored_size = write_gz(dest, raw)

        prov.add(
            Record(
                path=str(dest.relative_to(DATA_ROOT.parent)),
                source_uri=origin,
                sha256=stored_sha,
                size_bytes=stored_size,
                upstream_digest=source.sha256,
                upstream_digest_algo="sha256" if source.sha256 else None,
                stored_compression="gzip",
                content_sha256=content_sha,
                content_md5=content_md5,
                content_size_bytes=len(raw),
                n_rows=raw.count(b"\n"),
                source_version=source.version,
                derived_from_sha256=raw_sha,
                transform=TRANSFORMS[source.filter] if source.filter else None,
            )
        )
        pinned = "pinned+verified" if source.sha256 else "no digest published"
        print(f"{source.source_id:<28} {source.version:<22} {stored_size:>9} B  {pinned}")
        print(f"   from {origin}")
        print(f"   ->   {dest.relative_to(DATA_ROOT.parent)}")

    for stale in prov.prune(DATA_ROOT.parent):
        print(f"pruned stale record: {stale}")
    prov.save()
    print(f"\nprovenance: {prov.path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
