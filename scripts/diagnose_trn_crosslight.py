#!/usr/bin/env python3
"""Fixed-variant image matching audit for same-pair and independent NAC textures."""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

import cv2
import numpy as np
import rasterio

from geometry_trn_bootstrap import (ROOT, bilinear_dem, read_image_patch,
                                    render_nadir, sha256, spatially_thin)


def match_frame(map_image, map_valid, frame, support, map_transform,
                dem, dem_transform, center_xy, z_ref, camera, variant, max_features,
                min_inliers, seed):
    clahe = cv2.createCLAHE(clipLimit=2.0, tileGridSize=(8, 8))
    left = clahe.apply(map_image) if variant["clahe"] else map_image
    right = clahe.apply(frame) if variant["clahe"] else frame
    sift = cv2.SIFT_create(nfeatures=int(max_features))
    map_kp, map_desc = sift.detectAndCompute(left, map_valid)
    frame_kp, frame_desc = sift.detectAndCompute(right, support)
    result = {"map_keypoints": len(map_kp), "frame_keypoints": len(frame_kp),
              "ratio_matches": 0, "dem_matches": 0, "ransac_inliers": 0,
              "ransac_attempted": False, "ransac_ok": None,
              "ransac_returned_count": None, "spatial_points": 0,
              "status": "no_descriptors"}
    if map_desc is None or frame_desc is None or len(frame_desc) < 2:
        return result
    neighbors = cv2.BFMatcher(cv2.NORM_L2).knnMatch(map_desc, frame_desc, k=2)
    pairs = [a for pair in neighbors if len(pair) == 2
             for a, b in [pair] if a.distance < float(variant["ratio"]) * b.distance]
    result["ratio_matches"] = len(pairs)
    if not pairs:
        result["status"] = "no_ratio_matches"
        return result
    map_pixels = np.asarray([map_kp[p.queryIdx].pt for p in pairs], dtype=float)
    frame_pixels = np.asarray([frame_kp[p.trainIdx].pt for p in pairs], dtype=float)
    x, y = map_transform * (map_pixels[:, 0] + 0.5, map_pixels[:, 1] + 0.5)
    z = bilinear_dem(dem, dem_transform, x, y)
    keep = np.isfinite(z)
    map_pixels, frame_pixels, x, y, z = (v[keep] for v in (map_pixels, frame_pixels, x, y, z))
    points = np.column_stack((x - center_xy[0], y - center_xy[1], z - z_ref))
    result["dem_matches"] = len(points)
    if len(points) < min_inliers:
        result["status"] = "insufficient_dem_matches"
        return result
    cv2.setRNGSeed(seed)
    result["ransac_attempted"] = True
    try:
        ok, _, _, inliers = cv2.solvePnPRansac(
            points.astype(np.float64), frame_pixels.astype(np.float64),
            camera, np.zeros(5), iterationsCount=1000,
            reprojectionError=float(variant["ransac_px"]), confidence=0.999,
            flags=cv2.SOLVEPNP_EPNP)
    except cv2.error:
        result["status"] = "ransac_error"
        return result
    result["ransac_ok"] = bool(ok)
    result["ransac_returned_count"] = len(inliers) if inliers is not None else None
    result["ransac_inliers"] = len(inliers) if inliers is not None else 0
    if not ok or inliers is None or len(inliers) < min_inliers:
        result["status"] = "insufficient_ransac_inliers"
        return result
    result["spatial_points"] = len(spatially_thin(inliers.ravel(), frame_pixels, camera[0, 2] * 2 + 1))
    result["status"] = ("usable" if result["spatial_points"] >= min_inliers
                        else "insufficient_spatial_points")
    return result


def run(config_path: Path):
    config = json.loads(config_path.read_text())
    base = json.loads((ROOT / config["base_config"]).read_text())
    output = ROOT / config["output_dir"]
    output.mkdir(parents=True, exist_ok=True)
    block = base["blocks"][0]
    x0, y0 = float(block["easting_m"]), float(block["northing_m"])
    half = float(base["ortho_halfwidth_m"])
    bounds = (x0 - half, y0 - half, x0 + half, y0 + half)
    with rasterio.open(ROOT / base["dem"]) as ds:
        dem, transform, crs = ds.read(1).astype(np.float32), ds.transform, ds.crs
    z_ref = float(bilinear_dem(dem, transform, np.array([x0]), np.array([y0]))[0])
    left, left_valid, left_transform = read_image_patch(ROOT / config["map_ortho"], bounds, crs)
    size, fov = int(base["image_size_px"]), float(base["horizontal_fov_deg"])
    focal = (size / 2) / math.tan(math.radians(fov) / 2)
    camera = np.array([[focal, 0, (size - 1) / 2], [0, focal, (size - 1) / 2],
                       [0, 0, 1]], dtype=float)
    rows = []
    for source in ("same_pair", "independent"):
        path = ROOT / config[f"{source}_ortho"]
        right, right_valid, right_transform = read_image_patch(path, bounds, crs)
        for height in base["heights_m"]:
            frame, support = render_nadir(right, right_valid, right_transform,
                                          dem, transform, x0, y0, z_ref,
                                          float(height), size, focal)
            for variant in config["variants"]:
                measured = match_frame(left, left_valid, frame, support, left_transform,
                                       dem, transform, (x0, y0), z_ref, camera,
                                       variant, base["max_features"],
                                       config["min_inliers"], int(base["seed"]))
                row = {"source": source, "height_m": height, "variant": variant["id"],
                       "frame_support_fraction": float(support.mean()), **measured}
                rows.append(row)
                print(source, height, variant["id"], measured["ratio_matches"],
                      measured["ransac_inliers"], measured["status"], flush=True)
    with (output / "results.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    manifest = {"protocol": "fixed matching variants; descriptive, not independent pose truth",
                "config": config, "software": {"opencv": cv2.__version__,
                                                "numpy": np.__version__},
                "sha256": {key: sha256(ROOT / path) for key, path in {
                    "base_config": config["base_config"], "dem": base["dem"],
                    "map_ortho": config["map_ortho"],
                    "same_pair_ortho": config["same_pair_ortho"],
                    "independent_ortho": config["independent_ortho"],
                }.items()},
                "config_sha256": sha256(config_path), "results": rows}
    (output / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, required=True)
    args = parser.parse_args()
    run(ROOT / args.config)
