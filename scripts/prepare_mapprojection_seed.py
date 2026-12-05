#!/usr/bin/env python3
"""Clean, fill, extrapolate, and smooth a coarse stereo mapprojection seed."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
import rasterio
from rasterio.transform import from_origin
from rasterio.warp import Resampling, reproject
from scipy.ndimage import distance_transform_edt, gaussian_filter, median_filter


def _nearest_fill(values: np.ndarray) -> np.ndarray:
    missing = ~np.isfinite(values)
    if not missing.any():
        return values.copy()
    if missing.all():
        raise ValueError("Cannot fill a raster with no finite elevations")
    indices = distance_transform_edt(missing, return_distances=False,
                                     return_indices=True)
    return values[tuple(indices)]


def _write_raster(path: Path, array: np.ndarray, profile: dict, *, dtype: str,
                  nodata=None) -> None:
    output_profile = profile.copy()
    output_profile.pop("blockxsize", None)
    output_profile.pop("blockysize", None)
    output_profile.update(driver="GTiff", count=1, dtype=dtype,
                          compress="deflate", nodata=nodata, tiled=False)
    path.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(path, "w", **output_profile) as dst:
        dst.write(array.astype(dtype), 1)


def prepare_seed_raster(
    *, input_dem: Path, output_dir: Path, target_crs: str,
    target_bounds: tuple[float, float, float, float],
    target_resolution_m: float, local_median_window_m: float,
    spike_threshold_m: float, smoothing_sigma_px: float,
) -> dict:
    """Create a no-hole, expanded seed while preserving a gross-error audit trail."""
    input_dem = Path(input_dem)
    output_dir = Path(output_dir)
    with rasterio.open(input_dem) as src:
        source = src.read(1).astype(np.float64)
        source[source == src.nodata] = np.nan
        source_profile = src.profile.copy()
        source_transform = src.transform
        source_crs = src.crs
        source_resolution = max(abs(src.transform.a), abs(src.transform.e))

    nearest = _nearest_fill(source)
    window = max(3, int(math.ceil(local_median_window_m / source_resolution)))
    if window % 2 == 0:
        window += 1
    local_median = median_filter(nearest, size=window, mode="nearest")
    spike_mask = np.isfinite(source) & (np.abs(source - local_median) > spike_threshold_m)
    cleaned = source.copy()
    cleaned[spike_mask] = np.nan
    cleaned_filled = _nearest_fill(cleaned)

    left, bottom, right, top = map(float, target_bounds)
    resolution = float(target_resolution_m)
    width = int(math.ceil((right - left) / resolution))
    height = int(math.ceil((top - bottom) / resolution))
    if width <= 0 or height <= 0:
        raise ValueError("Target bounds and resolution must define a nonempty raster")
    target_transform = from_origin(left, top, resolution, resolution)
    target = np.full((height, width), np.nan, dtype=np.float64)
    reproject(
        source=cleaned_filled,
        destination=target,
        src_transform=source_transform,
        src_crs=source_crs,
        dst_transform=target_transform,
        dst_crs=target_crs,
        src_nodata=np.nan,
        dst_nodata=np.nan,
        resampling=Resampling.bilinear,
    )
    extrapolation_mask = ~np.isfinite(target)
    extrapolated = _nearest_fill(target)
    seed = gaussian_filter(extrapolated, sigma=float(smoothing_sigma_px), mode="nearest")

    output_dir.mkdir(parents=True, exist_ok=True)
    preclean_path = output_dir / "coarse_preclean.tif"
    clean_mask_path = output_dir / "seed_clean_mask.tif"
    extrapolation_path = output_dir / "seed_extrapolation_mask.tif"
    seed_path = output_dir / "mapprojection_seed.tif"
    source_profile.update(transform=source_transform, crs=source_crs,
                          width=source.shape[1], height=source.shape[0])
    _write_raster(preclean_path, np.where(np.isfinite(source), source, -9999),
                  source_profile, dtype="float32", nodata=-9999)
    _write_raster(clean_mask_path, spike_mask.astype(np.uint8), source_profile,
                  dtype="uint8", nodata=0)
    target_profile = source_profile.copy()
    target_profile.update(transform=target_transform, width=width, height=height,
                          crs=target_crs)
    _write_raster(extrapolation_path, extrapolation_mask.astype(np.uint8),
                  target_profile, dtype="uint8", nodata=0)
    _write_raster(seed_path, seed, target_profile, dtype="float32", nodata=None)
    statistics = {
        "input_valid_pixels": int(np.isfinite(source).sum()),
        "removed_spike_pixels": int(spike_mask.sum()),
        "filled_input_nodata_pixels": int((~np.isfinite(source)).sum()),
        "extrapolated_target_pixels": int(extrapolation_mask.sum()),
        "remaining_nodata_pixels": int((~np.isfinite(seed)).sum()),
        "local_median_window_pixels": window,
        "spike_threshold_m": float(spike_threshold_m),
    }
    statistics_path = output_dir / "seed_statistics.json"
    statistics_path.write_text(json.dumps(statistics, indent=2) + "\n",
                               encoding="utf-8")
    return {
        "preclean": str(preclean_path), "clean_mask": str(clean_mask_path),
        "extrapolation_mask": str(extrapolation_path), "seed": str(seed_path),
        "statistics_path": str(statistics_path), "statistics": statistics,
    }


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dem", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--target-crs", required=True)
    parser.add_argument("--target-bounds", nargs=4, type=float, required=True)
    parser.add_argument("--target-resolution-m", type=float, required=True)
    parser.add_argument("--local-median-window-m", type=float, required=True)
    parser.add_argument("--spike-threshold-m", type=float, required=True)
    parser.add_argument("--smoothing-sigma-px", type=float, required=True)
    args = parser.parse_args(argv)
    result = prepare_seed_raster(
        input_dem=args.input_dem, output_dir=args.output_dir,
        target_crs=args.target_crs,
        target_bounds=tuple(args.target_bounds),
        target_resolution_m=args.target_resolution_m,
        local_median_window_m=args.local_median_window_m,
        spike_threshold_m=args.spike_threshold_m,
        smoothing_sigma_px=args.smoothing_sigma_px,
    )
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
