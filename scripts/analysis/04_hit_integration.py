"""Integration: the five-screen node table.

Reads the committed Aim 1 and Aim 2 hit tables, the screens' gene summaries (for what each
screen tested), and the pinned HGNC and DepMap references. Writes the node table.

    uv run python scripts/analysis/04_hit_integration.py
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np
import pandas as pd

from hpvfxg.network.nodes import hit_nodes
from hpvfxg.paths import Section, table_dir
from hpvfxg.screens import REPO_ROOT, Aim, by_aim


def _write(table: pd.DataFrame, path: Path) -> None:
    out = table.copy()
    for column in out.select_dtypes("float").columns:
        out[column] = out[column].round(6)
    out.to_csv(path, index=False, lineterminator="\n")
    print(f"   {path.relative_to(REPO_ROOT)}  ({len(out)} rows)")


def main() -> int:
    nodes = hit_nodes()
    aim1, aim2 = (
        nodes[[s.short_title for s in by_aim(aim)]].isin(["supports", "restricts"]).to_numpy().any(axis=1)
        for aim in (Aim.GROWTH, Aim.ANOIKIS)
    )
    print(f"union {len(nodes)} genes: Aim 1 {np.count_nonzero(aim1)}, Aim 2 {np.count_nonzero(aim2)}")
    _write(nodes, table_dir(Section.INTEGRATION) / "hit_nodes.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
