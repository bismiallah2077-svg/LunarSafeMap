import sys
from pathlib import Path

import numpy as np
import pytest
from affine import Affine

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from geometry_rover_route_audit import directional_slopes, local_gradient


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
