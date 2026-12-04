"""Fail if a rebuild changed what a committed figure or table shows, or the set of files.

Run by `make figures-check` after `make figures`, in CI and locally alike. Reads `git status`,
so a file the rebuild wrote and nobody committed fails as much as a changed one.
"""

from __future__ import annotations

import subprocess
import sys

from hpvfxg.figures.compare import within_tolerance
from hpvfxg.screens import REPO_ROOT

CHECKED = ("figures", "tables", "captions", "methods", "THIRD_PARTY_NOTICES.md", "DATA_LICENSE.md")
MODIFIED = {" M", "M ", "MM"}
#: The UMAP layout and the figures drawn on it are rebuilt but not compared. umap-learn's numba
#: kernels are compiled for the host CPU, so the same seed and inputs draw a different layout on a
#: different CPU: the whole picture moves, not a few pixels, and no tolerance short of accepting any
#: layout would hold. The layout is for display only; no reported number is read from it.
CPU_DEPENDENT = ("tables/integration/embedding_umap.csv", "figures/output/integration/embedding_umap_")


def _git(*args: str) -> bytes:
    return subprocess.run(["git", *args], cwd=REPO_ROOT, check=True, capture_output=True).stdout


def main() -> int:
    lines = _git("status", "--porcelain", *CHECKED).decode().splitlines()
    pdfs, noise, layout, failed = [], [], [], []
    for line in sorted(lines):
        status, path = line[:2], line[3:]
        if status in MODIFIED and path.startswith(CPU_DEPENDENT):
            layout.append(path)
        elif status in MODIFIED and path.endswith(".pdf"):
            pdfs.append(path)
        elif status in MODIFIED and path.endswith(".png"):
            ok, detail = within_tolerance(
                _git("show", f"HEAD:{path}"), (REPO_ROOT / path).read_bytes()
            )
            (noise if ok else failed).append(
                f"{path}: {'within tolerance' if ok else 'changed'}, {detail}"
            )
        else:
            failed.append(line)

    if pdfs:
        print("PDFs rebuilt with different bytes, not failed (their PNGs are compared):")
        print("\n".join(pdfs))
    if layout:
        print("UMAP layout rebuilt differently on this CPU, not compared (it depends on the CPU):")
        print("\n".join(layout))
    if noise:
        print("PNGs rebuilt within rendering-noise tolerance:")
        print("\n".join(noise))
    if failed:
        print("\n".join(failed))
        print(
            "::error::Rebuilding changed or added a committed figure or table. Commit the rebuild."
        )
        return 1
    print(
        "figures-check: every compared PNG, table, caption and methods file rebuilt as committed"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
