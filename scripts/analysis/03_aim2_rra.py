"""Aim 2: hits from the three MAGeCK RRA anoikis-resistance comparisons, and the section's figure.

Reads the committed total-count gene summaries and the pinned DepMap common essentials only.
Writes three tables and one figure.

    uv run python scripts/analysis/03_aim2_rra.py
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import matplotlib

matplotlib.use("Agg")

import pandas as pd

from hpvfxg.figures import rra_panels, theme
from hpvfxg.paths import Section, figure_dir, table_dir
from hpvfxg.screens import REPO_ROOT, Modality, get
from hpvfxg.stats.hits import scored_genes
from hpvfxg.stats.rra import calls, counts_per_screen, union_hits

#: Figure row order: CRISPRi fresh, CRISPRi frozen, CRISPRa frozen.
AIM2 = (get("CP-12_1"), get("CP-13_1"), get("CP-14_1"))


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

    all_calls, all_counts = {}, {}
    for screen in AIM2:
        frame = calls(screen)
        all_calls[screen.screen_id] = frame
        counts = counts_per_screen(screen, frame)
        all_counts[screen.screen_id] = counts
        by = counts.set_index("selection")
        print(
            f"{screen.screen_id:<8} {screen.modality.value} {screen.comparison_label}: "
            f"neg {by.at['neg', 'gene_hits']} + {by.at['neg', 'control_hits']} control, "
            f"pos {by.at['pos', 'gene_hits']} + {by.at['pos', 'control_hits']} control"
        )

    _write(pd.concat(all_counts.values(), ignore_index=True), tables / "aim2_hits_per_screen.csv")
    _write(union_hits(all_calls), tables / "aim2_union_hits.csv")
    # CP-12_1 and CP-13_1 are one library on one counts file, so either stands for CRISPRi.
    crispri = next(all_calls[s.screen_id] for s in AIM2 if s.modality is Modality.CRISPRI)
    crispra = next(all_calls[s.screen_id] for s in AIM2 if s.modality is Modality.CRISPRA)
    _write(scored_genes(crispri, crispra), tables / "aim2_scored_genes.csv")

    figure = rra_panels.aim2_figure(AIM2, all_calls)
    for path in theme.save(figure, figure_dir(Section.HITS) / "aim2_rra_panel"):
        print(f"   {path.relative_to(REPO_ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
