"""Embed every annotation text the hits use, with the pinned model, and commit the vectors.

Reaches the network to download the model weights, so it is run by hand, like the other fetch
scripts, and never by CI or ``make figures``. The texts come from the committed node table; the
vectors are unit length, float32, in the same order as ``texts.tsv.gz``.

A re-run on another machine gives vectors that differ in the last bits, because float32 sums depend
on the CPU's kernels. So the committed files are rewritten only when the texts or the model
revision changed, or a vector moved by more than ``TOLERANCE``; otherwise the largest difference is
reported and nothing is touched.

    make embeddings
    uv run --extra embed python scripts/fetch_embeddings.py
"""

from __future__ import annotations

import io
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import pandas as pd

from hpvfxg.io.provenance import Provenance, Record, md5_bytes, sha256_bytes, write_gz
from hpvfxg.network import similarity
from hpvfxg.paths import Section, table_dir
from hpvfxg.screens import DATA_ROOT, REPO_ROOT

TOLERANCE = 1e-4
NODES_PATH = table_dir(Section.INTEGRATION) / "hit_nodes.csv"


def _rel(path: Path) -> str:
    return str(path.relative_to(REPO_ROOT))


def embed(texts: list[str]) -> np.ndarray:
    # Only in the optional `embed` extra, which the type checker's environment does not install.
    from sentence_transformers import SentenceTransformer  # pyright: ignore[reportMissingImports]

    model = SentenceTransformer(similarity.MODEL, revision=similarity.REVISION, device="cpu")
    vectors = model.encode(texts, batch_size=64, normalize_embeddings=True, show_progress_bar=True)
    return np.asarray(vectors, dtype=np.float32)


def main() -> int:
    nodes_bytes = NODES_PATH.read_bytes()
    nodes = pd.read_csv(io.BytesIO(nodes_bytes), keep_default_na=False)
    texts = similarity.annotation_texts(nodes)
    bad = texts.loc[texts["text"].str.contains(r"[\t\n]"), "text"].tolist()
    if bad:
        raise SystemExit(f"texts with a tab or newline cannot be stored as TSV: {bad[:5]}")
    texts_bytes = texts.to_csv(sep="\t", index=False, lineterminator="\n").encode()
    print(f"{len(texts)} texts: {texts['kind'].value_counts().to_dict()}")

    vectors = embed(texts["text"].tolist())
    print(f"vectors {vectors.shape}, {vectors.dtype}")

    unchanged_texts = (
        similarity.TEXTS_PATH.exists() and similarity.read_texts().equals(texts)
    )
    if unchanged_texts and similarity.VECTORS_PATH.exists():
        committed = similarity.read_vectors()
        diff = float(np.abs(committed - vectors).max()) if committed.shape == vectors.shape else np.inf
        print(f"largest absolute difference from the committed vectors: {diff:.3g}")
        if diff <= TOLERANCE:
            print(f"within {TOLERANCE:g}: committed files left untouched")
            return 0
        print(f"beyond {TOLERANCE:g}: rewriting")

    buffer = io.BytesIO()
    np.save(buffer, vectors, allow_pickle=False)
    vectors_bytes = buffer.getvalue()

    prov = Provenance(DATA_ROOT / "PROVENANCE.json")
    texts_sha, texts_size = write_gz(similarity.TEXTS_PATH, texts_bytes)
    prov.add(
        Record(
            path=_rel(similarity.TEXTS_PATH),
            source_uri=f"derived:{_rel(NODES_PATH)}",
            sha256=texts_sha,
            size_bytes=texts_size,
            stored_compression="gzip",
            content_sha256=sha256_bytes(texts_bytes),
            content_md5=md5_bytes(texts_bytes),
            content_size_bytes=len(texts_bytes),
            n_rows=len(texts),
            derived_from={_rel(NODES_PATH): sha256_bytes(nodes_bytes)},
        )
    )
    vectors_sha, vectors_size = write_gz(similarity.VECTORS_PATH, vectors_bytes)
    prov.add(
        Record(
            path=_rel(similarity.VECTORS_PATH),
            source_uri=f"hf:{similarity.MODEL}@{similarity.REVISION}",
            sha256=vectors_sha,
            size_bytes=vectors_size,
            stored_compression="gzip",
            content_sha256=sha256_bytes(vectors_bytes),
            content_md5=md5_bytes(vectors_bytes),
            content_size_bytes=len(vectors_bytes),
            n_rows=int(vectors.shape[0]),
            source_version=similarity.REVISION,
            derived_from={_rel(similarity.TEXTS_PATH): sha256_bytes(texts_bytes)},
        )
    )
    for stale in prov.prune(REPO_ROOT):
        print(f"pruned stale record: {stale}")
    prov.save()
    print(f"   {_rel(similarity.TEXTS_PATH)}  {texts_size} B")
    print(f"   {_rel(similarity.VECTORS_PATH)}  {vectors_size} B")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
