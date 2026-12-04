"""Random walk with restart, where a wrong normalization would still give plausible profiles."""

import numpy as np
from scipy import sparse

from hpvfxg.network.physical import RESTART, restart_profiles


def test_profiles_are_distributions_that_favour_close_proteins():
    # A path a-b-c, and a separate pair d-e.
    edges = [(0, 1), (1, 2), (3, 4)]
    rows, cols = zip(*edges, strict=True)
    adjacency = sparse.coo_matrix(
        (np.ones(6), (rows + cols, cols + rows)), shape=(5, 5)
    ).tocsr()
    profiles = restart_profiles(adjacency, [0, 1, 3])
    np.testing.assert_allclose(profiles.sum(axis=1), 1.0)
    assert profiles[0, 0] >= RESTART
    assert profiles[0, 1] > profiles[0, 2] > 0
    assert profiles[0, 3] == profiles[0, 4] == 0
