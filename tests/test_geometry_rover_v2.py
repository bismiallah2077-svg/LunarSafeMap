import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from geometry_rover_v2 import detrended_roughness, endpoint_connection, slope_cost_density


def test_plane_has_no_micro_roughness_but_raw_standard_deviation_does():
    row, col = np.indices((31, 31))
    z = 2.0 * row + 3.0 * col + 100.0
    rough, good = detrended_roughness(z, np.ones(z.shape, bool), 20, 180)
    assert good[15, 15]
    assert rough[15, 15] < 1e-5
    assert np.std(z[11:20, 11:20]) > 1


def test_spike_remains_after_plane_detrending_and_missing_support_fails():
    z = np.zeros((31, 31))
    z[15, 15] = 9.0
    valid = np.ones(z.shape, bool)
    rough, good = detrended_roughness(z, valid, 20, 180)
    assert good[15, 15] and rough[15, 15] > 0.9
    valid[11:20, 11:20] = False
    rough, good = detrended_roughness(z, valid, 20, 180)
    assert not good[15, 15] and np.isnan(rough[15, 15])


def test_connection_uses_four_neighbours():
    mask = np.array([[1, 0], [0, 1]], dtype=bool)
    result = endpoint_connection(mask, (0, 0), (1, 1))
    assert result["components"] == 2
    assert result["connected"] is False


def test_slope_cost_is_monotone_and_normalized_at_limit():
    result = slope_cost_density(np.array([0., 10., 20.]), 20, 3)
    np.testing.assert_allclose(result, [1, 1.75, 4])
