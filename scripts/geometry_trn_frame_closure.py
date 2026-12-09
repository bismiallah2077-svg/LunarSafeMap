#!/usr/bin/env python3
"""Check whether the frozen B-to-C ECEF transform maps B DEM heights onto C."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
import rasterio

from geometry_trn_bootstrap import ROOT, bilinear_dem, sha256


def run(b_path: Path, c_path: Path, transform_path: Path, output: Path) -> dict:
    matrix = np.loadtxt(transform_path)
    if matrix.shape != (4, 4) or not np.allclose(matrix[3], [0, 0, 0, 1]):
        raise ValueError("expected a 4x4 affine ECEF matrix")
    with rasterio.open(b_path) as src:
        b = src.read(1)
        if src.nodata is not None:
            b = np.where(b == src.nodata, np.nan, b)
        b_transform, b_crs = src.transform, src.crs
    with rasterio.open(c_path) as src:
        c = src.read(1)
        if src.nodata is not None:
            c = np.where(c == src.nodata, np.nan, c)
        c_transform, c_crs = src.transform, src.crs
    if b_crs != c_crs:
        raise ValueError("B and C DEM CRS differ")
    row, col = np.mgrid[10:b.shape[0]-10:6, 10:b.shape[1]-10:6]
    row, col = row.ravel(), col.ravel()
    x, y = b_transform * (col + 0.5, row + 0.5)
    z = b[row, col]
    valid = np.isfinite(z)
    x, y, z = x[valid], y[valid], z[valid]
    radius = 1737400.0
    lon0 = math.radians(354.81)
    lon = lon0 + x / radius
    lat = y / radius
    local_radius = radius + z
    ecef = np.stack((local_radius * np.cos(lat) * np.cos(lon),
                     local_radius * np.cos(lat) * np.sin(lon),
                     local_radius * np.sin(lat), np.ones(len(z))))
    mapped = matrix @ ecef
    mapped_radius = np.linalg.norm(mapped[:3], axis=0)
    mapped_lon = np.arctan2(mapped[1], mapped[0])
    mapped_lat = np.arcsin(mapped[2] / mapped_radius)
    c_x = radius * ((mapped_lon - lon0 + np.pi) % (2 * np.pi) - np.pi)
    c_y = radius * mapped_lat
    c_z = bilinear_dem(c, c_transform, c_x, c_y)
    keep = np.isfinite(c_z)
    difference = c_z[keep] - (mapped_radius[keep] - radius)
    displacement = np.hypot(c_x[keep] - x[keep], c_y[keep] - y[keep])
    if not len(difference):
        raise ValueError("no B-to-C DEM overlap")
    result = {
        "source_B_dem": str(b_path.relative_to(ROOT)),
        "target_C_dem": str(c_path.relative_to(ROOT)),
        "forward_transform": str(transform_path.relative_to(ROOT)),
        "source_sample_count": int(len(z)),
        "overlap_count": int(len(difference)),
        "forward_horizontal_displacement_median_m": float(np.median(displacement)),
        "forward_north_displacement_median_m": float(np.median(c_y[keep] - y[keep])),
        "forward_east_displacement_median_m": float(np.median(c_x[keep] - x[keep])),
        "C_minus_transformed_B_height_median_m": float(np.median(difference)),
        "C_minus_transformed_B_height_nmad_m": float(1.4826 * np.median(np.abs(difference - np.median(difference)))),
        "C_minus_transformed_B_height_p95_abs_m": float(np.percentile(np.abs(difference), 95)),
        "sha256": {"B_dem": sha256(b_path), "C_dem": sha256(c_path),
                   "transform": sha256(transform_path)},
        "limit": "B is a resampled 4 m raster; C was gridded from transformed point cloud. Their raster heights need not agree exactly.",
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--b-dem", type=Path, required=True)
    parser.add_argument("--c-dem", type=Path, required=True)
    parser.add_argument("--transform", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(run(*(ROOT / p for p in (args.b_dem, args.c_dem, args.transform, args.output))), indent=2))
