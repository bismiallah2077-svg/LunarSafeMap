#!/usr/bin/env python3
"""Describe whether cross-image ortho displacement tracks local terrain."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np
import rasterio
from scipy import stats

from geometry_trn_bootstrap import ROOT, bilinear_dem, sha256


def fit_predict(train: np.ndarray, target: np.ndarray, train_y: np.ndarray) -> np.ndarray:
    mu = train.mean(axis=0)
    sigma = np.where(train.std(axis=0) > 1e-10, train.std(axis=0), 1)
    design = np.column_stack((np.ones(len(train)), (train - mu) / sigma))
    weights = np.linalg.lstsq(design, train_y, rcond=None)[0]
    return np.column_stack((np.ones(len(target)), (target - mu) / sigma)) @ weights


def block_holdout_r2(features: np.ndarray, values: np.ndarray, strip: np.ndarray) -> float:
    prediction = np.full(len(values), np.nan)
    for fold in range(4):
        test = strip == fold
        train = ~test
        if test.sum() < 20 or train.sum() < 20:
            raise ValueError("each spatial strip needs at least 20 matches")
        prediction[test] = fit_predict(features[train], features[test], values[train])
    return float(1 - np.sum((values - prediction)**2) /
                 np.sum((values - values.mean())**2))


def run(config_path: Path, matches_path: Path, output: Path) -> dict:
    config = json.loads(config_path.read_text(encoding="utf-8"))
    with matches_path.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    u = np.array([float(row["left_u_px"]) for row in rows])
    v = np.array([float(row["left_v_px"]) for row in rows])
    du = np.array([float(row["du_px"]) for row in rows])
    dv = np.array([float(row["dv_px"]) for row in rows])
    with rasterio.open(ROOT / config["map_image"]) as image:
        x, y = image.transform * (u + 0.5, v + 0.5)
        width, height = image.width, image.height
    with rasterio.open(ROOT / config["map_dem"]) as dataset:
        dem = dataset.read(1)
        if dataset.nodata is not None:
            dem = np.where(dem == dataset.nodata, np.nan, dem)
        transform = dataset.transform
    pixel = abs(transform.a)
    dz_dr, dz_dc = np.gradient(dem, pixel)
    z = bilinear_dem(dem, transform, x, y)
    gx = bilinear_dem(dz_dc, transform, x, y)
    gy = -bilinear_dem(dz_dr, transform, x, y)
    keep = np.isfinite(z) & np.isfinite(gx) & np.isfinite(gy)
    u, v, du, dv, z, gx, gy = [array[keep] for array in (u, v, du, dv, z, gx, gy)]
    slope = np.degrees(np.arctan(np.hypot(gx, gy)))
    cell = np.column_stack((np.clip((u / (width / 8)).astype(int), 0, 7),
                            np.clip((v / (width / 8)).astype(int), 0, 7)))
    cells = cell[:, 0] + 8 * cell[:, 1]
    centered = {}
    fields = {"du": du, "dv": dv, "z": z, "gx": gx, "gy": gy, "slope": slope}
    for name, values in fields.items():
        mean = np.zeros_like(values)
        for index in np.unique(cells):
            selected = cells == index
            mean[selected] = values[selected].mean()
        centered[name] = values - mean
    correlations = {}
    for displacement in ("du", "dv"):
        correlations[displacement] = {}
        for terrain in ("z", "gx", "gy", "slope"):
            correlations[displacement][terrain] = {
                "global_spearman": float(stats.spearmanr(fields[displacement], fields[terrain]).statistic),
                "within_8x8_cell_pearson": float(np.corrcoef(
                    centered[displacement], centered[terrain])[0, 1]),
            }
    strips = np.clip((u / (width / 4)).astype(int), 0, 3)
    north_south_strips = np.clip((v / (height / 4)).astype(int), 0, 3)
    spatial = np.column_stack((u, v))
    expanded = np.column_stack((u, v, z, gx, gy))
    holdout = {name: {"position_only_r2": block_holdout_r2(spatial, values, strips),
                      "position_plus_terrain_r2": block_holdout_r2(expanded, values, strips)}
               for name, values in (("du", du), ("dv", dv))}
    north_south_holdout = {
        name: {"position_only_r2": block_holdout_r2(spatial, values, north_south_strips),
               "position_plus_terrain_r2": block_holdout_r2(expanded, values, north_south_strips)}
        for name, values in (("du", du), ("dv", dv))}
    k, intercept = np.polyfit(gy, du, 1)
    within_k = np.dot(centered["gy"], centered["du"]) / np.dot(centered["gy"], centered["gy"])
    result = {"label": "descriptive_ortho_terrain_association_not_causal",
              "valid_matches": int(len(u)), "dem_pixel_m": pixel,
              "terrain_fields": ["elevation_m", "east_gradient", "north_gradient", "slope_deg"],
              "correlations": correlations,
              "du_vs_north_gradient": {
                  "global_slope_px_per_unit_gradient": float(k),
                  "global_intercept_px": float(intercept),
                  "within_8x8_cell_slope_px_per_unit_gradient": float(within_k),
                  "mean_dv_px": float(np.mean(dv)),
                  "median_dv_px": float(np.median(dv)),
              },
              "west_east_four_strip_holdout": holdout,
              "north_south_four_strip_holdout": north_south_holdout,
              "match_csv_sha256": sha256(matches_path),
              "dem_sha256": sha256(ROOT / config["map_dem"]),
              "limits": "Same stereo pair and spatially correlated features; no independent accuracy or causal attribution"}
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--matches", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(run(ROOT / args.config, ROOT / args.matches, ROOT / args.output), indent=2))
