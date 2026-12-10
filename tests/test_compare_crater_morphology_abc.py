import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from compare_crater_morphology_abc import profile_morphology


def test_radial_depth_and_wall_slope_on_analytic_bowl():
    radius = np.arange(0, 126, 5, dtype=float)
    elevation = -20 * np.maximum(1 - radius / 100, 0)
    result = profile_morphology(radius, elevation, 100, 5)
    assert result["depth_m"] == pytest.approx(17.5)
    assert result["depth_diameter"] == pytest.approx(17.5 / 200)
    assert result["wall_slope_p90_deg"] == pytest.approx(np.degrees(np.arctan(.2)))


def test_profile_is_excluded_when_rim_coverage_is_missing():
    radius = np.arange(0, 126, 5, dtype=float)
    elevation = -20 * np.maximum(1 - radius / 100, 0)
    elevation[radius >= 75] = np.nan
    assert profile_morphology(radius, elevation, 100, 5) is None
