import sys
from pathlib import Path

import cv2
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from geometry_trn_bootstrap import solve_pose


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
    assert result["attitude_locked_diagnostic"]["status"] == "success"
    assert np.linalg.norm(result["attitude_prior_pose"]["center_local_m"][:2]) < 5
