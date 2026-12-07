import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from geometry_rover_v2_sensitivity import ahp_mask, neighborhood_connection, path_stats


def test_ahp_factor_changes_only_named_terms():
    slope = np.array([[14.0]])
    raw = np.array([[6.0]])
    micro = np.array([[0.5]])
    crater = np.array([[0.0]])
    domain = np.array([[True]])
    def result(detrend=False, relax_slope=False, remove_crater=False):
        return bool(ahp_mask(slope, raw, micro, crater, domain,
                             detrend=detrend, relax_slope=relax_slope,
                             remove_crater=remove_crater)[0, 0])
    assert not result()
    assert result(detrend=True)
    assert result(relax_slope=True)
    assert not result(remove_crater=True)


def test_path_slope_exposure_uses_half_edge_length_at_endpoints():
    slope = np.array([[10.0, 20.0]])
    result = path_stats([(0, 0), (0, 1)], slope, 20)
    assert result == {"route_length_m": 20.0, "route_slope_over_15_m": 10.0}


def test_endpoint_neighborhood_can_recover_single_excluded_goal_pixel():
    mask = np.ones((8, 3), dtype=bool)
    mask[6, 1] = False
    result = neighborhood_connection(mask, (1, 1), (6, 1), radius_pixels=1)
    assert result["near_connected"] is True
    assert result["goal_snap_pixels"] == 1.0
    assert (result["goal_snap_row"], result["goal_snap_col"]) != (6, 1)
