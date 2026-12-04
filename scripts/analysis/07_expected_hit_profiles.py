"""Screen interpretation: how every screen scored five genes HPV biology predicts.

Reads the committed MAGeCK MLE gene summaries, the RRA total-count gene and per-guide summaries and
the pinned DepMap common essentials. Writes four tables under ``tables/annotation/`` and the
supplementary figure drawn from them.

    uv run python scripts/analysis/07_expected_hit_profiles.py
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import matplotlib

matplotlib.use("Agg")

import pandas as pd

from hpvfxg.figures import expected_panels, theme
from hpvfxg.io.local import read_gene_summary, read_sgrna_summary
from hpvfxg.paths import Section, figure_dir, table_dir
from hpvfxg.screens import REPO_ROOT, get
from hpvfxg.stats import expected, mle, rra

AIM1 = (get("CP-5_2"), get("CP-7_2"))
#: Figure order: CRISPRi fresh, CRISPRi frozen, CRISPRa frozen.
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
    tables = table_dir(Section.ANNOTATION)
    aim1_calls = {s.screen_id: mle.calls(s) for s in AIM1}
    aim2_calls = {s.screen_id: rra.calls(s) for s in AIM2}
    union = {s.screen_id: mle.union_hits(s, aim1_calls[s.screen_id]) for s in AIM1}

    aim1 = expected.aim1_table(AIM1, aim1_calls)
    aim2 = expected.aim2_table(AIM2, aim2_calls, {s.screen_id: read_gene_summary(s) for s in AIM2})
    guides = expected.guide_table(AIM2, {s.screen_id: read_sgrna_summary(s) for s in AIM2})
    bands = expected.control_bands(AIM2, aim2_calls)

    _write(aim1, tables / "expected_hits_aim1.csv")
    _write(aim2, tables / "expected_hits_aim2.csv")
    _write(guides, tables / "expected_hit_guides_aim2.csv")
    _write(bands, tables / "aim2_control_bands.csv")

    figure = expected_panels.expected_figure(AIM1, AIM2, aim1, aim2, guides, bands, aim1_calls, union)
    for path in theme.save(figure, figure_dir(Section.ANNOTATION) / "expected_hit_profiles"):
        print(f"   {path.relative_to(REPO_ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
