"""Screen interpretation: the prioritization table of hits.

Reads the committed integration tables and the pinned BioGRID HPV, OpenTargets and HPA copies, and
writes ``tables/annotation/hit_annotations.csv``: one row per hit with its screen calls, cluster,
known E6/E7 interactions, tractability and expression specificity. Runs after the network script,
whose clusters it reads.

    uv run python scripts/analysis/06_hit_annotation.py
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import pandas as pd

from hpvfxg.annotate.hits import hit_annotations
from hpvfxg.paths import Section, table_dir
from hpvfxg.screens import REPO_ROOT


def main() -> int:
    tables = table_dir(Section.INTEGRATION)
    network = pd.read_csv(tables / "hit_nodes_network.csv", keep_default_na=False)
    clusters = pd.read_csv(tables / "embedding_clusters.csv", keep_default_na=False)
    table = hit_annotations(network, clusters)
    path = table_dir(Section.ANNOTATION) / "hit_annotations.csv"
    table.to_csv(path, index=False, lineterminator="\n")
    print(f"   {path.relative_to(REPO_ROOT)}  ({len(table)} rows, {table.shape[1]} columns)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
