"""Whether a rebuilt PNG shows what the committed one shows.

Byte equality is too strict for PNGs: adjustText places labels in floating-point steps whose
last digits move with the CPU, so a leader line's anti-aliased edge can shade differently on
another runner. Main's CI run 41153867819 measured that noise on `aim2_rra_panel.png`: 73 of
9,986,535 pixels, each off by 1 level in one channel. A moved point, label or colour differs by
tens to hundreds of levels.
"""

from __future__ import annotations

import io

import numpy as np
from PIL import Image

#: Largest per-channel difference, in levels of 255, that is still rendering noise. Measured 1.
MAX_LEVEL = 8

#: Largest fraction of pixels allowed to differ at all. Measured 0.0007%. Catches a widespread
#: sub-threshold shift, such as the whole plot moving by a quarter pixel.
MAX_FRACTION = 0.0001


def _pixels(png: bytes) -> np.ndarray:
    return np.asarray(Image.open(io.BytesIO(png)).convert("RGBA"), dtype=np.int16)


def png_difference(committed: bytes, rebuilt: bytes) -> tuple[int, int, bool]:
    """Largest channel difference, number of differing pixels, and whether the sizes match."""
    old, new = _pixels(committed), _pixels(rebuilt)
    if old.shape != new.shape:
        return 0, 0, False
    delta = np.abs(old - new)
    return int(delta.max(initial=0)), int(delta.any(axis=-1).sum()), True


def within_tolerance(committed: bytes, rebuilt: bytes) -> tuple[bool, str]:
    """Whether the rebuild differs only by rendering noise, and the numbers that decided it."""
    max_level, n_pixels, same_size = png_difference(committed, rebuilt)
    if not same_size:
        return False, "size changed"
    width, height = Image.open(io.BytesIO(committed)).size
    total = width * height
    ok = max_level <= MAX_LEVEL and n_pixels <= MAX_FRACTION * total
    return ok, f"largest difference {max_level}, {n_pixels} of {total} pixels differ"
