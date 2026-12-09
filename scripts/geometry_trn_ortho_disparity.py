#!/usr/bin/env python3
"""Measure local left-to-right displacement on one common ortho grid."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np
import rasterio

from geometry_trn_bootstrap import (ROOT, bilinear_dem, matched_landmarks,
                                    read_image_patch, select_anchor, sha256)


def measure(config_path: Path, output: Path) -> dict:
    config = json.loads(config_path.read_text(encoding="utf-8"))
    left_path = ROOT / config["map_image"]
    right_path = ROOT / config["observation_image"]
    with rasterio.open(ROOT / config["map_dem"]) as dataset:
        dem = dataset.read(1)
        if dataset.nodata is not None:
            dem = np.where(dem == dataset.nodata, np.nan, dem)
        dem_transform, crs = dataset.transform, dataset.crs
    if "anchor_easting_m" in config:
        x0, y0 = float(config["anchor_easting_m"]), float(config["anchor_northing_m"])
        clearance = float("inf")
    else:
        x0, y0, clearance = select_anchor(dem, dem_transform)
    half = float(config["map_crop_halfwidth_m"])
    if clearance < half:
        raise ValueError("DEM does not support requested image patch")
    bounds = (x0 - half, y0 - half, x0 + half, y0 + half)
    left, _, left_transform = read_image_patch(left_path, bounds, crs)
    right, _, right_transform = read_image_patch(right_path, bounds, crs)
    if left.shape != right.shape or left_transform != right_transform:
        raise ValueError("orthos must share exactly the same local grid")
    z0 = float(bilinear_dem(dem, dem_transform, np.array([x0]), np.array([y0]))[0])
    landmarks, right_pixels, raw_count = matched_landmarks(
        left, right, left_transform, dem, dem_transform, x0, y0, z0,
        config["max_features"], config["ratio_test"])
    x, y = x0 + landmarks[:, 0], y0 + landmarks[:, 1]
    left_col, left_row = (~left_transform) * (x, y)
    left_pixels = np.column_stack((left_col - 0.5, left_row - 0.5))
    delta = right_pixels - left_pixels
    # Fixed geometric filter excludes unrelated SIFT matches, without fitting a warp.
    keep = np.all(np.abs(delta) <= 8, axis=1)
    delta, left_pixels = delta[keep], left_pixels[keep]
    if len(delta) < 20:
        raise ValueError("too few local correspondences after fixed 8 px filter")
    output.mkdir(parents=True, exist_ok=True)
    with (output / "local_disparity.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["left_u_px", "left_v_px", "right_u_px", "right_v_px", "du_px", "dv_px"])
        for source, shift in zip(left_pixels, delta):
            writer.writerow([*source, *(source + shift), *shift])
    grid = np.clip((left_pixels / (left.shape[0] / 8)).astype(int), 0, 7)
    assigned = np.zeros_like(delta)
    occupied = 0
    for row in range(8):
        for col in range(8):
            cell = (grid[:, 1] == row) & (grid[:, 0] == col)
            if cell.any():
                assigned[cell] = delta[cell].mean(axis=0)
                occupied += 1
    centered = delta - delta.mean(axis=0)
    variance = np.mean(np.sum(centered**2, axis=1))
    summary = {
        "config": str(config_path.relative_to(ROOT)),
        "raw_ratio_matches": raw_count,
        "matches_with_dem": int(len(landmarks)),
        "retained_matches": int(len(delta)),
        "fixed_filter": "abs(du)<=8 px and abs(dv)<=8 px; no fitted transform",
        "median_du_px": float(np.median(delta[:, 0])),
        "median_dv_px": float(np.median(delta[:, 1])),
        "vector_rmse_px": float(np.sqrt(np.mean(np.sum(delta**2, axis=1)))),
        "vector_p95_px": float(np.percentile(np.linalg.norm(delta, axis=1), 95)),
        "occupied_8x8_cells": occupied,
        "spatial_cell_explained_centered_variance": (
            float(np.mean(np.sum((assigned - delta.mean(axis=0))**2, axis=1)) / variance)
            if variance > 0 else 0.0),
        "sha256": {"left": sha256(left_path), "right": sha256(right_path)},
        "scope": "same image grid, same stereo pair; descriptive displacement, not independent localization accuracy",
    }
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(measure(ROOT / args.config, ROOT / args.output), indent=2))
