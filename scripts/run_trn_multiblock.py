#!/usr/bin/env python3
"""Synthetic TRN block/height stress test with leave-block-out 95% radii."""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

import cv2
import numpy as np
import rasterio
from rasterio.windows import Window
from scipy.stats import binomtest

from geometry_safety_model import OOFCalibration, sample_correlated_vertical_field
from geometry_trn_bootstrap import (ROOT, bilinear_dem, matched_landmarks,
                                    read_image_patch, render_nadir, sha256,
                                    solve_pose, spatially_thin)
from geometry_trn_multiblock import (correlated_truth_pixels, fixed_calibration_errors,
                                     footprint_halfwidth_m, holdout_calibration_errors,
                                     summarize_holdout, texture_provenance)


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(config_path: Path, trials_override: int | None = None,
        heights_override: list[float] | None = None, output_override: Path | None = None) -> dict:
    config = json.loads(config_path.read_text(encoding="utf-8"))
    output = ROOT / (output_override or config["output_dir"])
    output.mkdir(parents=True, exist_ok=True)
    trials = trials_override or int(config["coverage_trials_per_block_height"])
    heights = heights_override or config["heights_m"]
    size = int(config["image_size_px"])
    fov = float(config["horizontal_fov_deg"])
    focal = (size / 2) / math.tan(math.radians(fov) / 2)
    center = (size - 1) / 2
    camera = np.array([[focal, 0, center], [0, focal, center], [0, 0, 1]], dtype=float)
    calibration = OOFCalibration((), (), float(config["terrain_nmad_m"]),
                                 float(config["terrain_correlation_length_m"]),
                                 0, 0, 0, 0, 0)
    rng = np.random.default_rng(int(config["seed"]))
    dem_path = ROOT / config["dem"]
    with rasterio.open(dem_path) as dataset:
        dem = dataset.read(1).astype(np.float32)
        transform, crs = dataset.transform, dataset.crs
    half = float(config["ortho_halfwidth_m"])
    summaries, attempts = [], []
    for block in config["blocks"]:
        block_id = block["id"]
        x0, y0 = float(block["easting_m"]), float(block["northing_m"])
        bounds = (x0 - half, y0 - half, x0 + half, y0 + half)
        left_path = output / block_id / "left_C_1m.tif"
        right_path = output / block_id / "right_C_1m.tif"
        left, _, left_transform = read_image_patch(left_path, bounds, crs)
        right, right_valid, right_transform = read_image_patch(right_path, bounds, crs)
        z_ref = float(bilinear_dem(dem, transform, np.array([x0]), np.array([y0]))[0])
        # The 4 m DCT tile includes the full image patch with a small interpolation margin.
        dem_col, dem_row = (~transform) * (x0, y0)
        radius = int(math.ceil(half / abs(transform.a))) + 5
        row0, col0 = int(dem_row) - radius, int(dem_col) - radius
        tile = dem[row0:row0 + 2 * radius + 1, col0:col0 + 2 * radius + 1]
        if tile.shape != (2 * radius + 1, 2 * radius + 1) or not np.isfinite(tile).all():
            raise ValueError(f"{block_id}: correlated field tile lacks full DEM support")
        tile_transform = rasterio.windows.transform(
            Window(col0, row0, tile.shape[1], tile.shape[0]), transform)
        for height in heights:
            height = float(height)
            if footprint_halfwidth_m(height, fov) >= half - 20:
                raise ValueError(f"{block_id}: {height} m camera footprint exceeds ortho patch")
            frame, support = render_nadir(right, right_valid, right_transform,
                                          dem, transform, x0, y0, z_ref,
                                          height, size, focal)
            landmarks, pixels, raw = matched_landmarks(
                left, frame, left_transform, dem, transform, x0, y0, z_ref,
                config["max_features"], config["ratio_test"])
            record = {"block": block_id, "height_m": height,
                      "raw_ratio_matches": raw, "matches_with_dem": len(landmarks),
                      "frame_support_fraction": float(support.mean()),
                      "sparse_map_points": 0, "baseline_true_pose_rmse_px": None}
            chosen = np.array([], dtype=int)
            if len(landmarks) >= int(config["min_inliers"]):
                cv2.setRNGSeed(int(config["seed"]))
                try:
                    ok, _, _, inliers = cv2.solvePnPRansac(
                        landmarks, pixels, camera, np.zeros(5), iterationsCount=1000,
                        reprojectionError=float(config["ransac_reprojection_px"]),
                        confidence=0.999, flags=cv2.SOLVEPNP_EPNP)
                    if ok and inliers is not None and len(inliers) >= config["min_inliers"]:
                        chosen = spatially_thin(inliers.ravel(), pixels, size)
                except cv2.error:
                    pass
            if len(chosen) >= config["min_inliers"]:
                points = landmarks[chosen]
                observed = pixels[chosen]
                true_pixels = correlated_truth_pixels(points, np.zeros(len(points)),
                                                       height, focal, center)
                systematic = observed - true_pixels
                record["sparse_map_points"] = len(chosen)
                record["baseline_true_pose_rmse_px"] = float(
                    np.sqrt(np.mean(np.sum(systematic**2, axis=1))))
                map_x, map_y = x0 + points[:, 0], y0 + points[:, 1]
            summaries.append(record)
            print(f"{block_id} {height:g} m: {len(chosen)} spatial landmarks, "
                  f"support={support.mean():.3f}", flush=True)
            for draw in range(trials):
                row = {"block": block_id, "height_m": height, "draw": draw,
                       "status": "baseline_match_failed", "horizontal_error_m": None,
                       "free_pnp_error_m": None, "inliers": 0,
                       "failure_reason": ""}
                if len(chosen) >= config["min_inliers"]:
                    field = sample_correlated_vertical_field(
                        tile.shape, np.ones(tile.shape, bool), abs(transform.a),
                        calibration, rng)
                    height_error = bilinear_dem(field, tile_transform, map_x, map_y)
                    sim_pixels = correlated_truth_pixels(points, height_error,
                                                          height, focal, center)
                    sim_pixels += systematic + rng.normal(0, 0.5, sim_pixels.shape)
                    attitude_noise = rng.normal(0, float(config["attitude_prior_sigma_deg"]), 3)
                    attitude_delta, _ = cv2.Rodrigues(np.deg2rad(attitude_noise))
                    prior = attitude_delta @ np.diag([1., -1., -1.])
                    try:
                        solution = solve_pose(points, sim_pixels, camera,
                                              config["ransac_reprojection_px"],
                                              config["min_inliers"],
                                              int(config["seed"]) + draw, prior,
                                              config["attitude_prior_sigma_deg"],
                                              config["pixel_sigma_px"])
                    except (cv2.error, ValueError, np.linalg.LinAlgError) as error:
                        solution = {"status": "solver_exception"}
                        row["failure_reason"] = type(error).__name__
                    row["inliers"] = solution.get("inliers", 0)
                    row["status"] = solution["status"]
                    if solution["status"] == "success":
                        row["free_pnp_error_m"] = float(np.linalg.norm(
                            np.asarray(solution["center_local_m"])[:2]))
                        spatial = solution.get("attitude_prior_spatial_pose", {})
                        row["status"] = spatial.get("status", "missing_spatial_map")
                        if row["status"] == "success":
                            row["horizontal_error_m"] = float(np.linalg.norm(
                                np.asarray(spatial["center_local_m"])[:2]))
                attempts.append(row)
            write_csv(output / "attempts.csv", attempts)
    write_csv(output / "baseline.csv", summaries)
    coverage = []
    for height in heights:
        for block in config["blocks"]:
            test = [r for r in attempts if r["height_m"] == float(height)
                    and r["block"] == block["id"]]
            calibration_errors = holdout_calibration_errors(attempts, block["id"], height)
            if len(calibration_errors) == 0:
                coverage.append({"block": block["id"], "height_m": height,
                                 "status": "no_calibration_successes"})
                continue
            result = summarize_holdout(calibration_errors, test)
            hits = round(result["success_only_coverage"] * result["successes"])
            interval = binomtest(hits, result["successes"]).proportion_ci(
                confidence_level=0.95) if result["successes"] else None
            coverage.append({"block": block["id"], "height_m": height,
                             "calibration_successes": len(calibration_errors),
                             **result,
                             "success_coverage_exact_95_ci": [interval.low, interval.high]
                             if interval else None})
    frozen_evaluation = []
    if "development_blocks" in config:
        development = set(config["development_blocks"])
        evaluation = set(config["new_evaluation_blocks"])
        all_blocks = {block["id"] for block in config["blocks"]}
        if not development or not evaluation or development & evaluation or development | evaluation != all_blocks:
            raise ValueError("development and new evaluation blocks must be disjoint and exhaustive")
        for height in heights:
            train = fixed_calibration_errors(attempts, development, height)
            if not len(train):
                raise ValueError("no successful development calibration attempts")
            for block in config["new_evaluation_blocks"]:
                test = [row for row in attempts
                        if row["height_m"] == float(height) and row["block"] == block]
                result = summarize_holdout(train, test)
                frozen_evaluation.append({"block": block, "height_m": height,
                                          "development_successes": int(len(train)), **result})
    texture = texture_provenance(config)
    method = ("synthetic independent-orbital-NAC C-frame TRN matching pilot"
              if texture["kind"] == "independent_orbital_nac" else
              "synthetic same-pair C-frame TRN; geographic block held out in calibration")
    limits = ("Synthetic descent views from an independent orbital NAC, not a real descent image; "
              "third-image ortho uses the C DEM and is not independent pose truth. "
              "No absolute lunar-frame 95% interval."
              if texture["kind"] == "independent_orbital_nac" else
              "Synthetic correlated terrain, 0.5 px injected pixel jitter, simulated 0.1 degree attitude prior; "
              "same stereo-pair NAC texture. No independent descent image or absolute lunar-frame 95% interval.")
    manifest = {"method": method, "texture_source": texture,
                "config": config, "trials_per_block_height": trials,
                "software": {"numpy": np.__version__, "opencv": cv2.__version__,
                             "rasterio": rasterio.__version__},
                "code_sha256": {
                    "runner": sha256(Path(__file__)),
                    "protocol": sha256(ROOT / "scripts/geometry_trn_multiblock.py"),
                    "bootstrap": sha256(ROOT / "scripts/geometry_trn_bootstrap.py"),
                    "terrain_field": sha256(ROOT / "scripts/geometry_safety_model.py")},
                "input_sha256": {"config": sha256(config_path), "dem": sha256(dem_path),
                                 "ortho_manifest": sha256(output / "ortho_manifest.json")},
                "baseline": summaries, "leave_block_out_coverage": coverage,
                "frozen_development_to_new_blocks": frozen_evaluation,
                "limits": limits}
    (output / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--trials", type=int)
    parser.add_argument("--heights", nargs="+", type=float)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    run(ROOT / args.config, args.trials, args.heights, args.output)
