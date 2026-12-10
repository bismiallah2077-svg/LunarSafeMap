#!/usr/bin/env python3
"""Measure fixed-catalogue crater profiles across A/B/C and 4/20 m support."""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path

import numpy as np
import rasterio
from rasterio.warp import Resampling, reproject
from scipy.ndimage import map_coordinates

from geometry_safety_model import aggregate_dem
from geometry_safety_propagation import _read_raster

ROOT = Path(__file__).resolve().parents[1]
BRANCHES = {
    "A": "outputs/formal_abc_20261203/A/stereo/run-DEM.tif",
    "B": "outputs/formal_abc_20261203/B/stereo/run-DEM.tif",
    "C": "outputs/formal_abc_20261203/safety.P9e6PS/results/C/dem_4m.tif",
}
CATALOGUE = "outputs/week6/craters_detected.csv"
RADIUS_M = 1_737_400.0
CENTRAL_MERIDIAN_DEG = 354.81
AZIMUTHS_DEG = tuple(range(0, 360, 45))


def file_hash(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def sample_profile(z: np.ndarray, transform, x: float, y: float,
                   radius_m: float, azimuth_deg: float, step_m: float):
    distances = np.arange(0, 1.25 * radius_m + step_m / 2, step_m)
    angle = math.radians(azimuth_deg)
    east = x + distances * math.sin(angle)
    north = y + distances * math.cos(angle)
    cols, rows = (~transform) * (east, north)
    heights = map_coordinates(z, [rows - 0.5, cols - 0.5], order=1,
                              mode="constant", cval=np.nan)
    return distances, heights


def profile_morphology(distances: np.ndarray, heights: np.ndarray,
                       radius_m: float, step_m: float) -> dict | None:
    finite = np.isfinite(heights)
    floor = heights[finite & (distances <= .25 * radius_m)]
    rim = heights[finite & (distances >= .75 * radius_m) &
                  (distances <= 1.25 * radius_m)]
    middle = (distances[:-1] >= .25 * radius_m) & (distances[1:] <= radius_m)
    wall = np.abs(np.diff(heights))[middle & finite[:-1] & finite[1:]]
    if finite.mean() < .9 or min(len(floor), len(rim), len(wall)) < 3:
        return None
    depth = float(np.percentile(rim, 90) - np.median(floor))
    if depth <= 0:
        return None
    return {"depth_m": depth, "depth_diameter": depth / (2 * radius_m),
            "wall_slope_p90_deg": float(np.degrees(np.arctan(
                np.percentile(wall, 90) / step_m)))}


def projected_catalogue() -> list[dict]:
    result = []
    with (ROOT / CATALOGUE).open(newline="") as stream:
        for index, item in enumerate(csv.DictReader(stream), 1):
            lon = float(item["lon"])
            east_delta = (lon - CENTRAL_MERIDIAN_DEG + 180) % 360 - 180
            result.append({"catalogue_row": index, "lon_deg": lon,
                           "lat_deg": float(item["lat"]),
                           "diameter_m": 1000 * float(item["diam_km"]),
                           "easting_m": RADIUS_M * math.radians(east_delta),
                           "northing_m": RADIUS_M * math.radians(float(item["lat"]))})
    return result


def resample_branch(path: Path, c_grid: dict) -> np.ndarray:
    destination = np.full((c_grid["height"], c_grid["width"]), np.nan, dtype="float32")
    with rasterio.open(path) as source:
        reproject(source=rasterio.band(source, 1), destination=destination,
                  src_transform=source.transform, src_crs=source.crs,
                  src_nodata=source.nodata, dst_transform=c_grid["transform"],
                  dst_crs=c_grid["crs"], dst_nodata=np.nan,
                  resampling=Resampling.bilinear)
    return destination


def run(out: Path) -> dict:
    c_dem, c_good, c_grid = _read_raster(ROOT / BRANCHES["C"])
    candidates = []
    for crater in projected_catalogue():
        row, col = rasterio.transform.rowcol(c_grid["transform"],
                                              crater["easting_m"], crater["northing_m"])
        if (0 <= row < c_dem.shape[0] and 0 <= col < c_dem.shape[1]
                and c_good[row, col]):
            candidates.append(crater)
    out.mkdir(parents=True, exist_ok=True)
    rows, samples = [], []
    for branch, filename in BRANCHES.items():
        four = c_dem.astype("float32", copy=False) if branch == "C" else resample_branch(
            ROOT / filename, c_grid)
        twenty, good20, _ = aggregate_dem(four, np.isfinite(four), 4.0, 20.0)
        twenty_transform = c_grid["transform"] * rasterio.Affine.scale(5)
        for support, elevation, transform in ((4, four, c_grid["transform"]),
                                               (20, twenty, twenty_transform)):
            for crater in candidates:
                measures = []
                radius = crater["diameter_m"] / 2
                for azimuth in AZIMUTHS_DEG:
                    distance, height = sample_profile(
                        elevation, transform, crater["easting_m"],
                        crater["northing_m"], radius, azimuth, float(support))
                    for d, h in zip(distance, height):
                        samples.append((crater["catalogue_row"], branch, support,
                                        azimuth, float(d), float(h) if np.isfinite(h) else ""))
                    metric = profile_morphology(distance, height, radius, float(support))
                    if metric is not None:
                        measures.append(metric)
                row = {**crater, "branch": branch, "support_m": support,
                       "valid_profiles": len(measures)}
                for name in ("depth_m", "depth_diameter", "wall_slope_p90_deg"):
                    row[name] = (float(np.median([m[name] for m in measures]))
                                 if len(measures) >= 4 else "")
                rows.append(row)
    with (out / "morphology.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(("catalogue_row", "branch", "support_m", "azimuth_deg",
                     "radius_m", "elevation_m"))
    writer.writerows(samples)
    (out / "radial_profiles.csv.gz").write_bytes(
        gzip.compress(stream.getvalue().encode(), mtime=0))
    complete = [r for r in rows if r["depth_m"] != ""]
    summary = {"catalogue_candidates_center_valid_C": len(candidates),
               "candidate_rows": [r["catalogue_row"] for r in candidates],
               "measured_branch_scale_rows": len(complete),
               "profile_rule": "8 fixed azimuths, sample step equals 4/20 m support; floor median within 0.25R, rim p90 over 0.75-1.25R, wall slope p90 over 0.25-1.0R; >=4 valid profiles",
               "caveat": "fixed SLDEM-derived catalogue centers and diameters; not independently refined crater rims",
               "input_sha256": {filename: file_hash(ROOT / filename) for filename in
                                (CATALOGUE, *BRANCHES.values())}}
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path,
                        default=ROOT / "outputs/geometry/crater_morphology_abc_20261210")
    args = parser.parse_args()
    print(json.dumps(run(args.output.resolve()), indent=2))
