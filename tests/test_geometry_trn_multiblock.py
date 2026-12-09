import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from geometry_trn_multiblock import (conformal_radius, correlated_truth_pixels,
                                     fixed_calibration_errors, footprint_halfwidth_m,
                                     holdout_calibration_errors, texture_provenance,
                                     summarize_holdout)


def test_texture_provenance_distinguishes_third_nac_from_same_pair():
    assert texture_provenance({})["kind"] == "same_stereo_pair"
    third = texture_provenance({"independent_texture_product_id": "M1412863252LE"})
    assert third == {"kind": "independent_orbital_nac", "product_id": "M1412863252LE"}


def test_footprint_uses_fov_and_height():
    assert math.isclose(footprint_halfwidth_m(3000, 45), 1242.640687, abs_tol=1e-5)


def test_split_conformal_radius_is_finite_sample_order_statistic():
    errors = np.arange(1, 101, dtype=float)
    assert conformal_radius(errors, 0.95) == 96.0


def test_holdout_counts_failures_outside_success_coverage_denominator():
    calibration = np.arange(1, 101, dtype=float)
    attempts = [
        {"status": "success", "horizontal_error_m": 10.0},
        {"status": "success", "horizontal_error_m": 99.0},
        {"status": "ransac_failed"},
    ]
    result = summarize_holdout(calibration, attempts)
    assert result["attempts"] == 3
    assert result["successes"] == 2
    assert result["failures"] == 1
    assert result["radius_95_m"] == 96.0
    assert result["success_only_coverage"] == 0.5


def test_correlated_height_changes_true_projection_but_not_map_point():
    map_points = np.array([[100.0, 0.0, 0.0], [-100.0, 0.0, 0.0]])
    pixels = correlated_truth_pixels(map_points, np.array([10.0, 10.0]),
                                     height_m=1000.0, focal_px=500.0,
                                     center_px=0.0)
    np.testing.assert_allclose(pixels[:, 0], [100 * 500 / 990, -100 * 500 / 990])
    np.testing.assert_array_equal(map_points[:, 2], [0.0, 0.0])


def test_geographic_holdout_never_calibrates_on_test_block_or_other_height():
    rows = [
        {"block": "south", "height_m": 1200.0, "status": "success", "horizontal_error_m": 99.0},
        {"block": "middle", "height_m": 1200.0, "status": "success", "horizontal_error_m": 2.0},
        {"block": "north", "height_m": 1200.0, "status": "success", "horizontal_error_m": 3.0},
        {"block": "north", "height_m": 3000.0, "status": "success", "horizontal_error_m": 88.0},
        {"block": "middle", "height_m": 1200.0, "status": "ransac_failed", "horizontal_error_m": None},
    ]
    np.testing.assert_array_equal(holdout_calibration_errors(rows, "south", 1200), [2.0, 3.0])


def test_frozen_development_blocks_exclude_new_evaluation_blocks():
    rows = [
        {"block": "south", "height_m": 1200.0, "status": "success", "horizontal_error_m": 2.0},
        {"block": "north", "height_m": 1200.0, "status": "success", "horizontal_error_m": 5.0},
        {"block": "extra_south", "height_m": 1200.0, "status": "success", "horizontal_error_m": 99.0},
        {"block": "south", "height_m": 3000.0, "status": "success", "horizontal_error_m": 88.0},
    ]
    np.testing.assert_array_equal(
        fixed_calibration_errors(rows, {"south", "middle", "north"}, 1200), [2.0, 5.0]
    )
