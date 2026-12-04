"""The third-party notice and the data licence, rendered from the reference pins.

Writes ``THIRD_PARTY_NOTICES.md`` and ``DATA_LICENSE.md`` at the repo root from
``hpvfxg.manuscript.notices``. Reads only code, and the committed tables' presence, so it can run
in any order with the other analysis scripts.

    uv run python scripts/analysis/09_notices.py
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from hpvfxg.manuscript.notices import NOTICE_DOCUMENTS, documents
from hpvfxg.screens import REPO_ROOT


def main() -> int:
    for name, text in documents().items():
        path = NOTICE_DOCUMENTS[name]
        path.write_text(text, encoding="utf-8", newline="\n")
        print(f"   {path.relative_to(REPO_ROOT)}  ({len(text.splitlines())} lines)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
