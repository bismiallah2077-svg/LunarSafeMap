import sys
from pathlib import Path

import numpy as np
import pytest
from affine import Affine

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from geometry_rover_route_audit import directional_slopes, local_gradient, solar_east_north_up
from geometry_safety_model import terrain_metrics
from geometry_rover_v2 import nearest_valid_endpoint


def test_directional_slopes_rotate_with_route_heading():
    east = directional_slopes(0.1, 0.0, 1.0, 0.0)
    north = directional_slopes(0.1, 0.0, 0.0, 1.0)
    assert east[0] == pytest.approx(np.degrees(np.arctan(0.1)))
    assert east[1] == pytest.approx(0.0)
    assert north[0] == pytest.approx(0.0)
    assert north[1] == pytest.approx(-east[0])


def test_native_gradient_respects_north_up_raster_sign():
    row, col = np.indices((9, 9))
    z = 0.2 * (4 * col) + 0.1 * (-4 * row)
    transform = Affine(4, 0, 0, 0, -4, 0)
    gx, gy = local_gradient(z, transform, 18, -18)
    assert gx == pytest.approx(0.2)
    assert gy == pytest.approx(0.1)


def test_solar_vector_points_east_for_eastern_subsolar_meridian():
    e, n, u = solar_east_north_up(np.array([0.]), np.array([0.]), {
        "moon_radius_m": 1737400,
        "central_meridian_deg": 0,
        "subsolar_longitude_deg": 90,
        "subsolar_latitude_deg": 0,
    })
    assert e[0] == pytest.approx(1)
    assert n[0] == pytest.approx(0)
    assert u[0] == pytest.approx(0, abs=1e-12)


def test_nearest_fill_halves_edge_normal_gradient_in_simple_planar_case():
    row, col = np.indices((7, 7))
    z = col.astype(float)
    valid = col < 5
    slope, _, good = terrain_metrics(z, valid, 1, 3)
    assert good[3, 4]
    assert slope[3, 4] == pytest.approx(np.degrees(np.arctan(0.5)))
    assert np.degrees(np.arctan(1.0)) == pytest.approx(45)


def test_excluded_endpoint_relocates_only_within_fixed_radius():
    mask = np.zeros((5, 5), dtype=bool)
    mask[2, 1] = True
    mask[1, 2] = True
    assert nearest_valid_endpoint(mask, (2, 2), 0) == (2, 2)
    assert nearest_valid_endpoint(mask, (2, 2), 1) == (1, 2)
    assert nearest_valid_endpoint(mask, (4, 4), 1) == (4, 4)
