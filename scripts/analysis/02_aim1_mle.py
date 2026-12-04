"""Aim 1: hits from the two MAGeCK MLE growth screens, and the section's figure.

Reads the committed gene summaries and the pinned DepMap common essentials only. Writes two
tables and one figure.

    uv run python scripts/analysis/02_aim1_mle.py
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import matplotlib

matplotlib.use("Agg")

import pandas as pd

from hpvfxg.figures import hit_panels, theme
from hpvfxg.paths import Section, figure_dir, table_dir
from hpvfxg.screens import REPO_ROOT, get
from hpvfxg.stats.hits import scored_genes
from hpvfxg.stats.mle import RANK_COLUMNS, calls, counts_per_timepoint, union_hits

#: CRISPRi first: the figure puts it in the left column.
AIM1 = (get("CP-5_2"), get("CP-7_2"))


def _write(table: pd.DataFrame, path: Path) -> None:
    # Round floats so a rebuild on another machine is not a diff of trailing bits.
    out = table.copy()
    for column in out.select_dtypes("float").columns:
        out[column] = out[column].round(6)
    out.to_csv(path, index=False, lineterminator="\n")
    print(f"   {path.relative_to(REPO_ROOT)}  ({len(out)} rows)")


def main() -> int:
    theme.use()
    tables = table_dir(Section.HITS)
    figures = figure_dir(Section.HITS)

    all_calls, all_counts, all_union = {}, {}, {}
    for screen in AIM1:
        frame = calls(screen)
        all_calls[screen.screen_id] = frame
        all_counts[screen.screen_id] = counts_per_timepoint(screen, frame)
        all_union[screen.screen_id] = union_hits(screen, frame)

        last = all_counts[screen.screen_id]
        last = last[last["timepoint"] == screen.betas[-1]]
        print(
            f"{screen.screen_id:<8} {screen.modality.value}: {screen.betas[-1]} gene hits "
            f"{int(last['gene_hits'].sum())} + {int(last['control_hits'].sum())} control, "
            f"{int(last['common_essential_hits'].sum())} common essential; "
            f"union {len(all_union[screen.screen_id])} rows"
        )

    _write(pd.concat(all_counts.values(), ignore_index=True), tables / "aim1_hits_per_timepoint.csv")
    union = pd.concat(all_union.values(), ignore_index=True)
    # CP-7_2's D33 columns exist only in the second frame; the ranks still go last.
    union = union[[c for c in union.columns if c not in RANK_COLUMNS] + RANK_COLUMNS]
    _write(union, tables / "aim1_union_hits.csv")
    crispri, crispra = (all_calls[s.screen_id] for s in AIM1)
    _write(scored_genes(crispri, crispra), tables / "aim1_scored_genes.csv")

    figure = hit_panels.drawn_square(hit_panels.aim1_figure(AIM1, all_calls, all_counts, all_union).draw())
    for path in theme.save(figure, figures / "aim1_mle_panel"):
        print(f"   {path.relative_to(REPO_ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
