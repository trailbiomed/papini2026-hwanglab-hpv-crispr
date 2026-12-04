"""Mirror the five screens from the private producer store into ``data/screens/``, gzipped.

This is the only code in the repo that talks to S3, and it is for the authors: the store is
private, its bucket is named only by the ``PRODUCER_BUCKET`` environment variable, and a reader
checks the committed bytes against ``data/PROVENANCE.json`` with ``make test`` instead.
Everything downstream reads the committed files. Re-running it must reproduce byte-identical output,
which is why the gzip writer pins mtime and why nothing here stamps a timestamp into a data file.

    PRODUCER_BUCKET=<bucket> uv run --extra fetch python scripts/fetch_screens.py
    PRODUCER_BUCKET=<bucket> uv run --extra fetch python scripts/fetch_screens.py --screen CP-12_1 --dry-run
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from hpvfxg.io.provenance import (
    Provenance,
    Record,
    md5_bytes,
    sha256_bytes,
    write_gz,
)
from hpvfxg.screens import DATA_ROOT, SCREENS, SCREENS_ROOT, producer_bucket

#: Stored uncompressed. JSON and YAML metadata is small, and keeping it readable in the tree is
#: worth more than the few kB gzip would save.
PLAIN_SUFFIXES = {".json", ".yml", ".yaml", ".md"}

#: Everything in the prefix is mirrored, logs included, except ``staging/``. A MAGeCK log carries
#: the engine's own command line, which is the evidence that a contrast ran test-over-control the
#: way the metadata claims; that is worth 8 MB. ``staging/`` holds the producer's delivery
#: manifests and inputs as received: nothing here reads it, and it names internal locations.
EXCLUDED_DIRS = {"staging"}


def iter_objects(client, bucket: str, screen_id: str):
    paginator = client.get_paginator("list_objects_v2")
    prefix = f"crispr/{screen_id}/"
    for page in paginator.paginate(Bucket=bucket, Prefix=prefix):
        for obj in page.get("Contents", []):
            if EXCLUDED_DIRS.isdisjoint(obj["Key"].split("/")[:-1]):
                yield obj


def local_path_for(key: str) -> Path:
    """Mirror the S3 layout under data/screens, so a path proves which screen it came from."""
    relative = key.split("crispr/", 1)[1]
    return SCREENS_ROOT / relative


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--screen", action="append", help="limit to these screen ids")
    parser.add_argument("--dry-run", action="store_true", help="list what would be fetched")
    args = parser.parse_args()

    wanted = [s for s in SCREENS if not args.screen or s.screen_id in args.screen]
    if not wanted:
        print(f"no screens matched {args.screen}", file=sys.stderr)
        return 2

    # Before boto3, so a reader without the store sees one line rather than a credentials error.
    bucket = producer_bucket()

    import boto3

    client = boto3.client("s3")
    prov = Provenance(DATA_ROOT / "PROVENANCE.json")

    total_stored = 0
    n_files = 0

    for screen in wanted:
        print(f"== {screen.screen_id} ({screen.modality}, {screen.engine})")
        mirrored: set[Path] = set()
        for obj in iter_objects(client, bucket, screen.screen_id):
            key, size = obj["Key"], obj["Size"]
            name = Path(key).name
            dest = local_path_for(key)
            if args.dry_run:
                print(f"   {size:>10}  {key}")
                continue

            body = client.get_object(Bucket=bucket, Key=key)
            data = body["Body"].read()
            content_sha, content_md5 = sha256_bytes(data), md5_bytes(data)
            etag = body["ETag"].strip('"')
            # A multipart ETag carries a -N part suffix and is not a content digest.
            etag_is_md5 = "-" not in etag
            if etag_is_md5 and etag != content_md5:
                raise SystemExit(
                    f"{key}: the bytes received do not match the ETag S3 published "
                    f"({content_md5} != {etag}). The transfer is corrupt; nothing was written."
                )

            # Chip files repeat byte-for-byte across screens sharing a library. They are stored
            # per screen anyway: deduplicating saves ~2 MB and costs every reader a special case
            # for the screens whose directory would then be missing one. The digests below already
            # show which are identical.
            plain = Path(name).suffix in PLAIN_SUFFIXES
            if plain:
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_bytes(data)
                stored_sha, stored_size, compression = content_sha, len(data), None
            else:
                dest = dest.with_suffix(dest.suffix + ".gz")
                stored_sha, stored_size = write_gz(dest, data)
                compression = "gzip"

            n_rows = data.count(b"\n") if name.endswith((".txt", ".chip")) else None
            prov.add(
                Record(
                    path=str(dest.relative_to(DATA_ROOT.parent)),
                    source_uri=f"producer:{key}",
                    sha256=stored_sha,
                    size_bytes=stored_size,
                    upstream_digest=etag if etag_is_md5 else None,
                    upstream_digest_algo="md5" if etag_is_md5 else None,
                    source_last_modified=obj["LastModified"].isoformat(),
                    stored_compression=compression,
                    content_sha256=content_sha,
                    content_md5=content_md5,
                    content_size_bytes=len(data),
                    n_rows=n_rows,
                )
            )
            mirrored.add(dest)
            total_stored += stored_size
            n_files += 1
            print(f"   {len(data):>10} -> {stored_size:>9}  {dest.name}")

        # A mirror removes what it no longer mirrors: a file gone upstream, or one now excluded.
        # Otherwise a renamed output leaves its old file and record committed beside the new one.
        # Scoped to this screen's own directory.
        if not args.dry_run:
            for stale in sorted(p for p in screen.local_prefix.rglob("*") if p.is_file()):
                if stale not in mirrored:
                    stale.unlink()
                    print(f"   removed, not mirrored: {stale.relative_to(DATA_ROOT.parent)}")

    if args.dry_run:
        return 0

    for stale in prov.prune(DATA_ROOT.parent):
        print(f"pruned stale record: {stale}")
    prov.save()
    print(f"\n{n_files} files, {total_stored / 1e6:.1f} MB stored")
    print(f"provenance: {prov.path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
