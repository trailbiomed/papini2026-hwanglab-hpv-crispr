"""The committed PDFs open as editable artwork.

An editable PDF and one whose text was drawn as glyph outlines can render to identical pixels, so
neither the figure review nor the rebuild check would tell them apart. This does.
"""

from __future__ import annotations

import re
from pathlib import Path

from matplotlib import font_manager
from pypdf import PdfReader

from hpvfxg.figures.theme import FONT_DIR, FONT_FAMILY, FONT_FILES, register_fonts
from hpvfxg.paths import Section, figure_dir


def test_the_pdf_opens_as_editable_vector_artwork():
    """matplotlib defaults to Type 3, which Illustrator opens as glyph outlines, not text.

    With Type 3 a caption cannot be selected, retyped or restyled. The figures are meant to be
    editable artwork, so text stays TrueType text in the vendored face, and no panel is rasterized.
    """
    path = figure_dir(Section.QC) / "CP-5_2.pdf"
    pdf = path.read_bytes()
    assert b"/Type3" not in pdf
    assert pdf.count(b"/FontFile2") >= 1
    assert b"/Subtype /Image" not in pdf and b"/Subtype/Image" not in pdf

    # Subset-tagged, e.g. ABCDEF+LiberationSans. The tag is stable across rebuilds.
    fonts = {m.decode() for m in re.findall(rb"/BaseFont\s*/([A-Za-z0-9+\-]+)", pdf)}
    assert fonts and all("LiberationSans" in f for f in fonts), fonts
    assert any(f.endswith("LiberationSans-Bold") for f in fonts), fonts

    text = " ".join(PdfReader(path).pages[0].extract_text().split())
    assert "Gini index" in text
    assert "pDNA_1" in text and "D60_2" in text


def test_a_system_copy_of_the_font_cannot_win_the_lookup():
    """A different Liberation Sans release on the machine must not be the one drawn.

    The decoy is another font file under the family's name, put first in matplotlib's list, as a
    system copy found before the vendored one would be.
    """
    decoy = Path(font_manager.findfont("DejaVu Sans"))
    saved = list(font_manager.fontManager.ttflist)
    try:
        for weight in (400, 700):
            entry = font_manager.FontEntry(
                fname=str(decoy), name=FONT_FAMILY, style="normal", weight=weight
            )
            font_manager.fontManager.ttflist.insert(0, entry)
        font_manager.fontManager._findfont_cached.cache_clear()  # pyright: ignore[reportAttributeAccessIssue]
        register_fonts()
        for name, weight in zip(FONT_FILES, ("normal", "bold"), strict=True):
            properties = font_manager.FontProperties(family=[FONT_FAMILY], weight=weight)
            assert Path(font_manager.findfont(properties)) == FONT_DIR / name
    finally:
        font_manager.fontManager.ttflist[:] = saved
        font_manager.fontManager._findfont_cached.cache_clear()  # pyright: ignore[reportAttributeAccessIssue]
