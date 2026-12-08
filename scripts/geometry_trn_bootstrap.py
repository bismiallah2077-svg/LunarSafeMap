#!/usr/bin/env python3
"""Cross-camera synthetic descent TRN bootstrap; never an independent accuracy claim."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import cv2
import numpy as np
import rasterio
from rasterio.windows import from_bounds
from scipy import ndimage
from scipy.optimize import least_squares

from geometry_safety_model import OOFCalibration, sample_correlated_vertical_field


ROOT = Path(__file__).resolve().parents[1]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def bilinear_dem(dem: np.ndarray, transform, x, y):
    col, row = (~transform) * (x, y)
    return ndimage.map_coordinates(dem, [row - 0.5, col - 0.5], order=1,
                                   mode="constant", cval=np.nan)


def select_anchor(dem: np.ndarray, transform) -> tuple[float, float, float]:
    """Maximum DEM coverage clearance; deterministic row/column tie breaking."""
    valid = np.isfinite(dem)
    clearance = ndimage.distance_transform_edt(valid)
    # A later scan can use predefined geographic blocks; this fixes one bootstrap frame.
    row, col = np.unravel_index(np.argmax(clearance), clearance.shape)
    x, y = transform * (col + 0.5, row + 0.5)
    return float(x), float(y), float(clearance[row, col] * abs(transform.a))


def alignment_offset_at_anchor(matrix: np.ndarray, x: float, y: float, z: float,
                               radius: float, central_meridian_deg: float) -> dict:
    """Apply the frozen ECEF B-to-C transform to one projected lunar point."""
    latitude = y / radius
    longitude = math.radians(central_meridian_deg) + x / radius
    xyz = (radius + z) * np.array([math.cos(latitude) * math.cos(longitude),
                                    math.cos(latitude) * math.sin(longitude), math.sin(latitude)])
    aligned = matrix @ np.r_[xyz, 1.0]
    aligned_radius = np.linalg.norm(aligned[:3])
    aligned_latitude = math.asin(aligned[2] / aligned_radius)
    aligned_longitude = math.atan2(aligned[1], aligned[0])
    longitude_delta = math.atan2(math.sin(aligned_longitude - longitude),
                                 math.cos(aligned_longitude - longitude))
    return {"east_m": float(radius * longitude_delta),
            "north_m": float(radius * (aligned_latitude - latitude)),
            "up_m": float(aligned_radius - (radius + z))}


def truth_residual_diagnostic(landmarks: np.ndarray, pixels: np.ndarray,
                              indices: np.ndarray, camera: np.ndarray,
                              height: float, frame: np.ndarray, output: Path) -> dict:
    """Residual vectors at known pose; fit no pose parameters to this diagnostic."""
    rotation = np.diag([1., -1., -1.])
    rvec, _ = cv2.Rodrigues(rotation)
    tvec = -rotation @ np.array([[0.], [0.], [height]])
    expected, _ = cv2.projectPoints(landmarks[indices], rvec, tvec, camera,
                                     np.zeros(5))
    expected = expected.reshape(-1, 2)
    observed = pixels[indices]
    vectors = observed - expected
    with output.with_suffix(".csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["landmark_east_local_m", "landmark_north_local_m",
                         "expected_u_px", "expected_v_px", "observed_u_px",
                         "observed_v_px", "du_px", "dv_px"])
        for point, prediction, measurement, delta in zip(landmarks[indices], expected,
                                                          observed, vectors):
            writer.writerow([point[0], point[1], *prediction, *measurement, *delta])
    image = cv2.cvtColor(frame, cv2.COLOR_GRAY2BGR)
    for prediction, delta in zip(expected[::8], vectors[::8]):
        start = tuple(np.rint(prediction).astype(int))
        end = tuple(np.rint(prediction + 12 * delta).astype(int))
        cv2.arrowedLine(image, start, end, (0, 255, 255), 1, tipLength=0.2)
    cv2.imwrite(str(output.with_suffix(".png")), image)
    # Spatially coherent bin means should not be mistaken for N independent noise.
    bins = np.floor(observed / (frame.shape[0] / 8)).astype(int)
    bins = np.clip(bins, 0, 7)
    means = []
    assigned = np.zeros_like(vectors)
    for row in range(8):
        for col in range(8):
            inside = (bins[:, 1] == row) & (bins[:, 0] == col)
            if inside.any():
                cell_mean = vectors[inside].mean(axis=0)
                means.append(cell_mean)
                assigned[inside] = cell_mean
    means = np.asarray(means)
    global_mean = vectors.mean(axis=0)
    total_variation = np.mean(np.sum((vectors - global_mean)**2, axis=1))
    spatial_fraction = (float(np.mean(np.sum((assigned - global_mean)**2, axis=1)) /
                              total_variation) if total_variation > 0 else 0.0)
    return {"inlier_count": int(len(indices)),
            "true_pose_rmse_px": float(np.sqrt(np.mean(np.sum(vectors**2, axis=1)))),
            "mean_du_px": float(vectors[:, 0].mean()),
            "mean_dv_px": float(vectors[:, 1].mean()),
            "spatial_bins": int(len(means)),
            "bin_mean_vector_rms_px": float(np.sqrt(np.mean(np.sum(means**2, axis=1)))),
            "spatial_bin_explained_residual_variance": spatial_fraction,
            "vectors_csv": output.with_suffix(".csv").name,
            "vectors_png": output.with_suffix(".png").name}


def spatially_thin(indices: np.ndarray, pixels: np.ndarray,
                   image_size: int, grid: int = 8) -> np.ndarray:
    """Keep the first RANSAC inlier in each fixed image cell."""
    chosen, occupied = [], set()
    for index in indices:
        col, row = np.floor(pixels[index] * grid / image_size).astype(int)
        cell = (int(np.clip(row, 0, grid - 1)), int(np.clip(col, 0, grid - 1)))
        if cell not in occupied:
            occupied.add(cell)
            chosen.append(index)
    return np.asarray(chosen, dtype=int)


def principal_ray_ground_intercept(rotation: np.ndarray,
                                    camera_center: np.ndarray) -> np.ndarray:
    """Local z=0 intersection; separate from the camera optical center."""
    direction = rotation.T @ np.array([0., 0., 1.])
    return camera_center[:2] - camera_center[2] * direction[:2] / direction[2]


def read_image_patch(path: Path, bounds, reference_crs):
    with rasterio.open(path) as dataset:
        if dataset.crs != reference_crs:
            raise ValueError(f"CRS differs: {path}")
        window = from_bounds(*bounds, transform=dataset.transform).round_offsets().round_lengths()
        data = dataset.read(1, window=window, masked=True)
        valid = (~np.ma.getmaskarray(data)) & np.isfinite(data.data)
        values = data.data.astype(np.float32)
        finite = values[valid]
        if finite.size < 1000:
            raise ValueError(f"insufficient image coverage: {path}")
        low, high = np.percentile(finite, [1, 99])
        scaled = np.clip((values - low) / max(high - low, 1e-12) * 255, 0, 255)
        return np.where(valid, scaled, 0).astype(np.uint8), valid.astype(np.uint8), dataset.window_transform(window)


def render_nadir(source: np.ndarray, source_valid: np.ndarray, source_transform,
                 terrain: np.ndarray, dem_transform, x0: float, y0: float,
                 z_ref: float, height: float, size: int, focal: float):
    """Iterate ray/terrain intersection for each camera pixel, then sample right NAC."""
    vv, uu = np.indices((size, size), dtype=np.float32)
    dx = (uu - (size - 1) / 2) / focal
    dy = -(vv - (size - 1) / 2) / focal
    z = np.zeros_like(dx)
    for _ in range(5):
        x = x0 + dx * (height - z)
        y = y0 + dy * (height - z)
        z = bilinear_dem(terrain, dem_transform, x, y) - z_ref
    x = x0 + dx * (height - z)
    y = y0 + dy * (height - z)
    col, row = (~source_transform) * (x, y)
    map_x, map_y = (col - 0.5).astype(np.float32), (row - 0.5).astype(np.float32)
    frame = cv2.remap(source, map_x, map_y, cv2.INTER_LINEAR,
                      borderMode=cv2.BORDER_CONSTANT, borderValue=0)
    support = cv2.remap(source_valid, map_x, map_y, cv2.INTER_NEAREST,
                        borderMode=cv2.BORDER_CONSTANT, borderValue=0)
    support &= np.isfinite(z).astype(np.uint8)
    frame[~support.astype(bool)] = 0
    return frame, support


def matched_landmarks(map_image, frame, map_transform, dem, dem_transform,
                      x0, y0, z_ref, max_features, ratio):
    detector = cv2.SIFT_create(nfeatures=int(max_features))
    map_kp, map_desc = detector.detectAndCompute(map_image, None)
    frame_kp, frame_desc = detector.detectAndCompute(frame, None)
    if map_desc is None or frame_desc is None:
        return np.empty((0, 3)), np.empty((0, 2)), 0
    pairs = cv2.BFMatcher(cv2.NORM_L2).knnMatch(map_desc, frame_desc, k=2)
    pairs = [a for a, b in pairs if a.distance < ratio * b.distance]
    pixels = np.array([map_kp[p.queryIdx].pt for p in pairs], dtype=float).reshape(-1, 2)
    observations = np.array([frame_kp[p.trainIdx].pt for p in pairs], dtype=float).reshape(-1, 2)
    if not len(pairs):
        return np.empty((0, 3)), observations, 0
    x, y = map_transform * (pixels[:, 0] + 0.5, pixels[:, 1] + 0.5)
    z = bilinear_dem(dem, dem_transform, x, y)
    keep = np.isfinite(z)
    landmarks = np.column_stack((x[keep] - x0, y[keep] - y0, z[keep] - z_ref))
    return landmarks.astype(np.float64), observations[keep].astype(np.float64), len(pairs)


def solve_pose(landmarks: np.ndarray, pixels: np.ndarray, camera: np.ndarray,
               reprojection_px: float, min_inliers: int, seed: int,
               attitude_prior: np.ndarray | None = None,
               attitude_sigma_deg: float = 0.1,
               pixel_sigma_px: float = 2.0,
               truth_diagnostic: tuple[float, np.ndarray, Path] | None = None) -> dict:
    """Count every failed solve; free 6-DoF PnP is only the bootstrap diagnostic."""
    result = {"matches_with_dem": int(len(landmarks)), "status": "insufficient_matches"}
    if len(landmarks) < max(6, min_inliers):
        return result
    cv2.setRNGSeed(int(seed))
    try:
        ok, rvec, tvec, inliers = cv2.solvePnPRansac(
            landmarks, pixels, camera, np.zeros(5), iterationsCount=1000,
            reprojectionError=float(reprojection_px), confidence=0.999,
            flags=cv2.SOLVEPNP_EPNP)
    except cv2.error:
        result["status"] = "ransac_failed"
        return result
    result["inliers"] = int(len(inliers)) if inliers is not None else 0
    if not ok or inliers is None or len(inliers) < min_inliers:
        result["status"] = "ransac_or_inliers_failed"
        return result
    indices = inliers.ravel()
    if truth_diagnostic is not None:
        truth_height, diagnostic_frame, diagnostic_path = truth_diagnostic
        result["true_pose_diagnostic"] = truth_residual_diagnostic(
            landmarks, pixels, indices, camera, truth_height,
            diagnostic_frame, diagnostic_path)
    try:
        ok, rvec, tvec = cv2.solvePnP(landmarks[indices], pixels[indices], camera,
                                      np.zeros(5), rvec, tvec, True,
                                      flags=cv2.SOLVEPNP_ITERATIVE)
    except cv2.error:
        result["status"] = "refinement_failed"
        return result
    if not ok:
        result["status"] = "refinement_failed"
        return result
    rotation, _ = cv2.Rodrigues(rvec)
    center = (-rotation.T @ tvec).ravel()
    projected, _ = cv2.projectPoints(landmarks[indices], rvec, tvec, camera, np.zeros(5))
    residual = np.linalg.norm(projected.reshape(-1, 2) - pixels[indices], axis=1)
    result.update(status="success", center_local_m=center.tolist(),
                  position_definition="camera_optical_center_local_ENU",
                  principal_ray_intercept_local_m=principal_ray_ground_intercept(rotation, center).tolist(),
                  reprojection_rmse_px=float(np.sqrt(np.mean(residual**2))),
                  rotation_world_to_camera=rotation.tolist())
    if attitude_prior is not None:
        if pixel_sigma_px <= 0 or attitude_sigma_deg <= 0:
            raise ValueError("pixel and attitude prior sigmas must be positive")
        prior_radians = math.radians(attitude_sigma_deg)

        def residuals(parameters, chosen):
            trial_rvec = parameters[:3].reshape(3, 1)
            trial_tvec = parameters[3:].reshape(3, 1)
            image, _ = cv2.projectPoints(landmarks[chosen], trial_rvec, trial_tvec,
                                         camera, np.zeros(5))
            image_error = (image.reshape(-1, 2) - pixels[chosen]).ravel() / pixel_sigma_px
            trial_rotation, _ = cv2.Rodrigues(trial_rvec)
            difference, _ = cv2.Rodrigues(trial_rotation @ attitude_prior.T)
            return np.r_[image_error, difference.ravel() / prior_radians]

        image_size = int(round(2 * camera[0, 2] + 1))
        sparse_indices = spatially_thin(indices, pixels, image_size)
        result["spatially_thinned_inliers"] = int(len(sparse_indices))
        for name, chosen in (("attitude_prior_pose", indices),
                             ("attitude_prior_spatial_pose", sparse_indices)):
            if len(chosen) < 6:
                result[name] = {"status": "insufficient_spatial_inliers"}
                continue
            optimization = least_squares(lambda p: residuals(p, chosen),
                                         np.r_[rvec.ravel(), tvec.ravel()],
                                         max_nfev=80, method="lm")
            if optimization.success:
                prior_rvec = optimization.x[:3].reshape(3, 1)
                prior_rotation, _ = cv2.Rodrigues(prior_rvec)
                prior_tvec = optimization.x[3:].reshape(3, 1)
                prior_center = (-prior_rotation.T @ prior_tvec).ravel()
                prior_projection, _ = cv2.projectPoints(landmarks[chosen], prior_rvec,
                                                        prior_tvec, camera, np.zeros(5))
                prior_error = np.linalg.norm(prior_projection.reshape(-1, 2) - pixels[chosen], axis=1)
                result[name] = {
                    "status": "success", "center_local_m": prior_center.tolist(),
                    "principal_ray_intercept_local_m": principal_ray_ground_intercept(
                        prior_rotation, prior_center).tolist(),
                    "reprojection_rmse_px": float(np.sqrt(np.mean(prior_error**2))),
                    "rotation_world_to_camera": prior_rotation.tolist(),
                }
            else:
                result[name] = {"status": "optimization_failed"}
        # A limiting diagnostic: attitude is held at the noisy prior and only
        # translation is fitted. This is not a claimed measured-IMU solution.
        fixed_rvec, _ = cv2.Rodrigues(attitude_prior)

        def fixed_residuals(translation):
            image, _ = cv2.projectPoints(landmarks[indices], fixed_rvec,
                                         translation.reshape(3, 1), camera, np.zeros(5))
            return (image.reshape(-1, 2) - pixels[indices]).ravel()

        fixed_fit = least_squares(fixed_residuals, tvec.ravel(), max_nfev=80, method="lm")
        if fixed_fit.success:
            fixed_center = -attitude_prior.T @ fixed_fit.x
            fixed_pixel_error = fixed_residuals(fixed_fit.x).reshape(-1, 2)
            result["attitude_locked_diagnostic"] = {
                "status": "success", "center_local_m": fixed_center.tolist(),
                "principal_ray_intercept_local_m": principal_ray_ground_intercept(
                    attitude_prior, fixed_center).tolist(),
                "reprojection_rmse_px": float(np.sqrt(np.mean(np.sum(fixed_pixel_error**2, axis=1)))),
            }
        else:
            result["attitude_locked_diagnostic"] = {"status": "optimization_failed"}
    return result


def main(config_path: Path) -> Path:
    config = json.loads(config_path.read_text(encoding="utf-8"))
    if config.get("diagnostic_only") is not True:
        raise ValueError("seed-projected B imagery with C DEM is diagnostic only")
    paths = {key: ROOT / config[key] for key in ("map_image", "observation_image", "map_dem")}
    output = ROOT / config["output_dir"]
    output.mkdir(parents=True, exist_ok=True)
    with rasterio.open(paths["map_dem"]) as dataset:
        dem = dataset.read(1).astype(np.float32)
        transform, crs = dataset.transform, dataset.crs
    x0, y0, clearance = select_anchor(dem, transform)
    with rasterio.open(paths["map_image"]) as dataset:
        map_projection_dem = dataset.tags().get("DEM_FILE")
    with rasterio.open(paths["observation_image"]) as dataset:
        observation_projection_dem = dataset.tags().get("DEM_FILE")
    half = float(config["map_crop_halfwidth_m"])
    if clearance < half:
        raise ValueError(f"DEM clearance {clearance:.1f} m below crop halfwidth {half:.1f} m")
    bounds = (x0 - half, y0 - half, x0 + half, y0 + half)
    left, _, left_transform = read_image_patch(paths["map_image"], bounds, crs)
    right, right_valid, right_transform = read_image_patch(paths["observation_image"], bounds, crs)
    z_ref = float(bilinear_dem(dem, transform, np.array([x0]), np.array([y0]))[0])
    alignment_path = ROOT / config["alignment_transform"]
    alignment = np.loadtxt(alignment_path)
    if alignment.shape != (4, 4):
        raise ValueError("alignment transform must be 4x4")
    alignment_offset = alignment_offset_at_anchor(
        alignment, x0, y0, z_ref, float(config["moon_radius_m"]),
        float(config["central_meridian_deg"]))
    size = int(config["image_size_px"])
    height = float(config["height_above_map_m"])
    focal = (size / 2) / math.tan(math.radians(float(config["horizontal_fov_deg"])) / 2)
    camera = np.array([[focal, 0, (size - 1) / 2],
                       [0, focal, (size - 1) / 2], [0, 0, 1]], dtype=float)
    rng = np.random.default_rng(int(config["seed"]))
    calibration = OOFCalibration((), (), float(config["terrain_nmad_m"]),
                                 float(config["terrain_correlation_length_m"]),
                                 0, 0, 0, 0, 0)
    truth_rotation = np.diag([1., -1., -1.])
    prior_noise_deg = rng.normal(0, float(config["attitude_prior_sigma_deg"]), 3)
    prior_delta, _ = cv2.Rodrigues(np.deg2rad(prior_noise_deg))
    attitude_prior = prior_delta @ truth_rotation
    rows = []
    for label, truth_dem in (("same_dem_diagnostic", dem),
                             ("correlated_truth_terrain", None)):
        if truth_dem is None:
            # A local DCT field preserves spatial covariance without allocating
            # a second full-strip raster; map landmarks remain on the fixed DEM.
            row, col = rasterio.transform.rowcol(transform, x0, y0)
            radius = int(math.ceil(half / abs(transform.a))) + 5
            yslice = slice(row - radius, row + radius + 1)
            xslice = slice(col - radius, col + radius + 1)
            local = dem[yslice, xslice]
            if local.shape != (2 * radius + 1, 2 * radius + 1) or not np.all(np.isfinite(local)):
                raise ValueError("terrain perturbation tile lacks full DEM support")
            field = sample_correlated_vertical_field(local.shape, np.isfinite(local),
                                                       abs(transform.a), calibration, rng)
            truth_dem = dem.copy()
            truth_dem[yslice, xslice] += field.astype(np.float32)
        frame, support = render_nadir(right, right_valid, right_transform,
                                      truth_dem, transform, x0, y0, z_ref,
                                      height, size, focal)
        cv2.imwrite(str(output / f"{label}_frame.png"), frame)
        landmarks, pixels, raw_matches = matched_landmarks(
            left, frame, left_transform, dem, transform, x0, y0, z_ref,
            config["max_features"], config["ratio_test"])
        result = solve_pose(landmarks, pixels, camera, config["ransac_reprojection_px"],
                            config["min_inliers"], config["seed"], attitude_prior,
                            config["attitude_prior_sigma_deg"], config["pixel_sigma_px"],
                            (height, frame, output / f"{label}_true_pose_vectors"))
        result.update(case=label, raw_ratio_matches=raw_matches,
                      frame_support_fraction=float(support.mean()))
        if result["status"] == "success":
            center = np.asarray(result["center_local_m"])
            result["horizontal_error_m"] = float(np.linalg.norm(center[:2]))
            result["vertical_error_m"] = float(center[2] - height)
            estimate = np.asarray(result.pop("rotation_world_to_camera"))
            cosine = np.clip((np.trace(estimate @ truth_rotation.T) - 1) / 2, -1, 1)
            result["attitude_error_deg"] = math.degrees(math.acos(cosine))
            for key in ("attitude_prior_pose", "attitude_prior_spatial_pose",
                        "attitude_locked_diagnostic"):
                prior = result.get(key, {})
                if prior.get("status") != "success":
                    continue
                prior_center = np.asarray(prior["center_local_m"])
                prior["horizontal_error_m"] = float(np.linalg.norm(prior_center[:2]))
                prior["vertical_error_m"] = float(prior_center[2] - height)
                if "rotation_world_to_camera" in prior:
                    prior_rotation_est = np.asarray(prior.pop("rotation_world_to_camera"))
                    cosine = np.clip((np.trace(prior_rotation_est @ truth_rotation.T) - 1) / 2, -1, 1)
                    prior["attitude_error_deg"] = math.degrees(math.acos(cosine))
        rows.append(result)
    same_image = paths["map_image"].resolve() == paths["observation_image"].resolve()
    manifest = {"label": ("synthetic_same_image_fixture" if same_image else
                           "synthetic_cross_camera_bootstrap_not_independent_accuracy"),
                "source_relation": ("same_image" if same_image else "same_stereo_pair"),
                "config": config, "anchor_easting_m": x0, "anchor_northing_m": y0,
                "dem_clearance_m": clearance, "z_reference_m": z_ref,
                "camera_focal_px": focal, "attitude_prior_noise_deg": prior_noise_deg.tolist(),
                "mapprojection_seed_dem": map_projection_dem,
                "observation_projection_seed_dem": observation_projection_dem,
                "B_to_C_offset_at_anchor_m": alignment_offset,
                "cases": rows,
                "input_sha256": {**{key: sha256(path) for key, path in paths.items()},
                                 "alignment_transform": sha256(alignment_path)},
                "limits": "Two same-pair NAC images; simulated attitude prior, no measured IMU, descent image, independent illumination, absolute accuracy, or calibrated confidence interval"}
    (output / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, default=ROOT / "configs/geometry_trn_bootstrap.json")
    args = parser.parse_args()
    print(main(args.config))
