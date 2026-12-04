"""QC statistics, on synthetic vectors where the right answer is known."""

from __future__ import annotations

import numpy as np
import pytest

from hpvfxg.qc.counts import gini_index, lorenz_curve, median_normalize


def test_gini_and_lorenz_on_known_inputs():
    # Gini runs from zero for an even library to one when a single guide holds everything.
    assert gini_index(np.full(1000, 50.0)) == pytest.approx(0.0, abs=1e-9)
    skewed = np.zeros(1000)
    skewed[0] = 1e6
    assert gini_index(skewed) > 0.99

    guide_fraction, read_fraction = lorenz_curve(np.random.default_rng(0).poisson(30, 500))
    assert read_fraction[-1] == pytest.approx(1.0)
    assert np.all(read_fraction <= guide_fraction + 1e-12)

    # A degenerate sample never crashes a screen's QC.
    assert np.isnan(gini_index([]))
    assert np.isnan(gini_index(np.zeros(10)))
    assert np.all(lorenz_curve(np.zeros(10))[1] == 0)
    assert np.all(np.isfinite(median_normalize(np.column_stack([np.full(10, 5.0), np.zeros(10)]))))
