import sys
from pathlib import Path

import cv2
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from geometry_trn_bootstrap import (alignment_offset_at_anchor, solve_pose,
                                    principal_ray_ground_intercept, spatially_thin,
                                    truth_residual_diagnostic)


def test_pnp_recovers_known_nadir_camera_center():
    rng = np.random.default_rng(31)
    points = np.column_stack((rng.uniform(-500, 500, 100),
                              rng.uniform(-500, 500, 100),
                              rng.uniform(-10, 10, 100))).astype(float)
    camera = np.array([[900, 0, 383.5], [0, 900, 383.5], [0, 0, 1]], dtype=float)
    rotation = np.diag([1., -1., -1.])
    rvec, _ = cv2.Rodrigues(rotation)
    tvec = -rotation @ np.array([[0.], [0.], [1800.]])
    pixels, _ = cv2.projectPoints(points, rvec, tvec, camera, np.zeros(5))
    pixels = pixels.reshape(-1, 2)
    pixels[:10] = rng.uniform(0, 768, (10, 2))
    result = solve_pose(points, pixels, camera, 3, 30, 31)
    assert result["status"] == "success"
    assert result["inliers"] >= 80
    assert np.allclose(result["center_local_m"], [0, 0, 1800], atol=0.1)


def test_pnp_counts_insufficient_matches_as_failure():
    result = solve_pose(np.zeros((3, 3)), np.zeros((3, 2)), np.eye(3), 3, 20, 31)
    assert result["status"] == "insufficient_matches"


def test_attitude_prior_constrains_planar_translation_coupling():
    rng = np.random.default_rng(41)
    points = np.column_stack((rng.uniform(-500, 500, 80),
                              rng.uniform(-500, 500, 80),
                              np.zeros(80))).astype(float)
    camera = np.array([[900, 0, 383.5], [0, 900, 383.5], [0, 0, 1]], dtype=float)
    truth = np.diag([1., -1., -1.])
    rvec, _ = cv2.Rodrigues(truth)
    tvec = -truth @ np.array([[0.], [0.], [1800.]])
    pixels, _ = cv2.projectPoints(points, rvec, tvec, camera, np.zeros(5))
    pixels = pixels.reshape(-1, 2) + rng.normal(0, 0.5, (80, 2))
    result = solve_pose(points, pixels, camera, 3, 30, 41, truth, 0.1, 0.5)
    assert result["status"] == "success"
    assert result["attitude_prior_pose"]["status"] == "success"
    assert result["attitude_prior_spatial_pose"]["status"] == "success"
    assert result["attitude_locked_diagnostic"]["status"] == "success"
    assert np.linalg.norm(result["attitude_prior_pose"]["center_local_m"][:2]) < 5


def test_frozen_alignment_identity_has_zero_local_offset():
    offset = alignment_offset_at_anchor(np.eye(4), 1118, 283166, -380, 1737400, 354.81)
    assert np.allclose(list(offset.values()), 0, atol=1e-8)


def test_spatial_thinning_keeps_one_inlier_per_cell():
    pixels = np.array([[10., 10.], [11., 11.], [300., 300.], [700., 700.]])
    chosen = spatially_thin(np.arange(4), pixels, 768)
    assert chosen.tolist() == [0, 2, 3]


def test_locked_attitude_uses_radians_and_reports_optical_center():
    rng = np.random.default_rng(112)
    points = np.column_stack((rng.uniform(-700, 700, 100),
                              rng.uniform(-700, 700, 100), np.zeros(100)))
    camera = np.array([[900, 0, 383.5], [0, 900, 383.5], [0, 0, 1]], dtype=float)
    truth = np.diag([1., -1., -1.])
    rvec, _ = cv2.Rodrigues(truth)
    pixels, _ = cv2.projectPoints(points, rvec, np.array([[0.], [0.], [1800.]]),
                                   camera, np.zeros(5))
    tilt, _ = cv2.Rodrigues(np.array([0., np.deg2rad(0.1), 0.]))
    result = solve_pose(points, pixels.reshape(-1, 2), camera, 2, 20, 112,
                        tilt @ truth, 0.1, 2)
    locked = result["attitude_locked_diagnostic"]
    center = np.asarray(locked["center_local_m"])
    assert result["position_definition"] == "camera_optical_center_local_ENU"
    assert np.linalg.norm(center[:2]) == pytest.approx(1800 * np.tan(np.deg2rad(0.1)), abs=0.3)
    assert np.linalg.norm(locked["principal_ray_intercept_local_m"]) < 0.3
    assert np.allclose(principal_ray_ground_intercept(tilt @ truth, center),
                       locked["principal_ray_intercept_local_m"])


def test_true_pose_residual_is_zero_for_exact_synthetic_observations(tmp_path):
    points = np.array([[-100, -100, 0], [100, -100, 0], [0, 100, 0]], dtype=float)
    camera = np.array([[900, 0, 383.5], [0, 900, 383.5], [0, 0, 1]], dtype=float)
    truth = np.diag([1., -1., -1.])
    rvec, _ = cv2.Rodrigues(truth)
    pixels, _ = cv2.projectPoints(points, rvec, np.array([[0.], [0.], [1800.]]),
                                   camera, np.zeros(5))
    result = truth_residual_diagnostic(points, pixels.reshape(-1, 2),
                                        np.arange(3), camera, 1800,
                                        np.zeros((768, 768), dtype=np.uint8), tmp_path / "vectors")
    assert result["true_pose_rmse_px"] < 1e-9
