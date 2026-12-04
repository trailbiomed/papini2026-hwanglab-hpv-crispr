"""The rebuild check passes rendering noise and fails anything a reader could see.

A wrong comparison would let a changed figure pass the rebuild check silently.
"""

from __future__ import annotations

import io

import numpy as np
from PIL import Image

from hpvfxg.figures.compare import within_tolerance

SIDE = 200  # 40,000 pixels, so 0.01% is 4


def _png(pixels: np.ndarray) -> bytes:
    buffer = io.BytesIO()
    Image.fromarray(pixels.astype(np.uint8), "RGB").save(buffer, format="PNG")
    return buffer.getvalue()


def _blank(side: int = SIDE) -> np.ndarray:
    return np.full((side, side, 3), 200, dtype=np.uint8)


def test_a_one_level_edge_shift_passes():
    rebuilt = _blank()
    rebuilt[10, 10:13, 0] += 1  # three pixels, like an anti-aliased leader-line edge
    ok, detail = within_tolerance(_png(_blank()), _png(rebuilt))
    assert ok, detail


def test_one_pixel_moved_nine_levels_fails():
    rebuilt = _blank()
    rebuilt[50, 50, 2] += 9
    assert not within_tolerance(_png(_blank()), _png(rebuilt))[0]


def test_a_widespread_one_level_shift_fails():
    rebuilt = _blank()
    rebuilt[0, :8, 1] += 1  # 8 of 40,000 pixels, 0.02%
    assert not within_tolerance(_png(_blank()), _png(rebuilt))[0]


def test_a_size_change_fails():
    assert not within_tolerance(_png(_blank()), _png(_blank(SIDE + 1)))[0]
