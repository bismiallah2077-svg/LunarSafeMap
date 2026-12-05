#!/usr/bin/env python3
"""Prepare disjoint NAC/SLDEM control and check rasters for a spatial diagnostic."""

import argparse
import json
import math
import warnings
from pathlib import Path

import numpy as np
import rasterio
from rasterio.transform import from_origin
from rasterio.warp import Resampling, reproject
from rasterio.windows import from_bounds

from geometry_experiment import split_holdout_bounds


def _crop(source, destination, bounds):
    with rasterio.open(source) as dataset:
        window = from_bounds(*bounds, transform=dataset.transform).round_offsets().round_lengths()
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore",
                message="Setting the shape on a NumPy array has been deprecated",
                category=DeprecationWarning,
            )
            data = dataset.read(1, window=window)
        profile = dataset.profile.copy()
        profile.update(
            width=data.shape[1],
            height=data.shape[0],
            transform=dataset.window_transform(window),
            compress="deflate",
        )
        with rasterio.open(destination, "w", **profile) as output:
            output.write(data, 1)


def _reproject_reference(source, destination, bounds, target_crs, resolution):
    left, bottom, right, top = bounds
    width = math.ceil((right - left) / resolution)
    height = math.ceil((top - bottom) / resolution)
    transform = from_origin(left, top, resolution, resolution)
    with rasterio.open(source) as dataset:
        nodata = dataset.nodata if dataset.nodata is not None else -9999.0
        destination_data = np.full((height, width), nodata, dtype="float32")
        reproject(
            source=rasterio.band(dataset, 1),
            destination=destination_data,
            src_transform=dataset.transform,
            src_crs=dataset.crs,
            src_nodata=dataset.nodata,
            dst_transform=transform,
            dst_crs=target_crs,
            dst_nodata=nodata,
            resampling=Resampling.bilinear,
        )
        profile = dataset.profile.copy()
        profile.update(
            width=width,
            height=height,
            transform=transform,
            crs=target_crs,
            dtype="float32",
            nodata=nodata,
            compress="deflate",
        )
        with rasterio.open(destination, "w", **profile) as output:
            output.write(destination_data, 1)


def prepare_holdout(nac_dem, reference_dem, output_dir, *, control_fraction,
                    buffer_m, reference_resolution_m):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    with rasterio.open(nac_dem) as nac:
        if nac.crs is None or not nac.crs.is_projected:
            raise ValueError("NAC DEM must use a projected CRS with metre units")
        control_bounds, check_bounds = split_holdout_bounds(
            nac.bounds, control_fraction, buffer_m
        )
        target_crs = nac.crs

    manifest = {
        "nac_control": str(output_dir / "nac_control.tif"),
        "nac_check": str(output_dir / "nac_check.tif"),
        "sldem_control": str(output_dir / "sldem_control.tif"),
        "sldem_check": str(output_dir / "sldem_check.tif"),
        "control_bounds": list(control_bounds),
        "check_bounds": list(check_bounds),
        "buffer_m": float(buffer_m),
        "control_fraction": float(control_fraction),
    }
    _crop(nac_dem, manifest["nac_control"], control_bounds)
    _crop(nac_dem, manifest["nac_check"], check_bounds)
    _reproject_reference(reference_dem, manifest["sldem_control"], control_bounds,
                         target_crs, float(reference_resolution_m))
    _reproject_reference(reference_dem, manifest["sldem_check"], check_bounds,
                         target_crs, float(reference_resolution_m))
    (output_dir / "manifest.json").write_text(json.dumps(manifest, indent=2))
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    args = parser.parse_args()
    config = json.loads(args.config.read_text(encoding="utf-8-sig"))
    manifest = prepare_holdout(
        config["nac_dem"],
        config["sldem_dem"],
        config["prepared_dir"],
        control_fraction=config["control_fraction"],
        buffer_m=config["buffer_m"],
        reference_resolution_m=config["reference_resolution_m"],
    )
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
