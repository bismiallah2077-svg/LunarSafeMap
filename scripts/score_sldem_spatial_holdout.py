#!/usr/bin/env python3
"""Score raw and aligned NAC DEMs on the SLDEM check partition."""

import argparse
import csv
import json
import statistics
import warnings
from pathlib import Path

import numpy as np
import rasterio
from rasterio.warp import Resampling, reproject

from geometry_experiment import metrics


def _read(dataset):
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message="Setting the shape on a NumPy array has been deprecated",
            category=DeprecationWarning,
        )
        return dataset.read(1, masked=True)


def _on_reference_grid(path, reference):
    nodata = -9999.0
    result = np.full((reference.height, reference.width), nodata, dtype="float32")
    with rasterio.open(path) as source:
        reproject(
            source=rasterio.band(source, 1),
            destination=result,
            src_transform=source.transform,
            src_crs=source.crs,
            src_nodata=source.nodata,
            dst_transform=reference.transform,
            dst_crs=reference.crs,
            dst_nodata=nodata,
            resampling=Resampling.bilinear,
        )
    return np.ma.masked_equal(result, nodata)


def score_holdout(raw_nac, aligned_nac, reference_dem):
    with rasterio.open(reference_dem) as reference:
        reference_data = _read(reference)
        raw = _on_reference_grid(raw_nac, reference)
        aligned = _on_reference_grid(aligned_nac, reference)
        x_resolution = abs(reference.transform.a)
        y_resolution = abs(reference.transform.e)

    filled_reference = reference_data.filled(np.nan)
    north_gradient, east_gradient = np.gradient(
        filled_reference, y_resolution, x_resolution
    )
    slope = np.degrees(np.arctan(np.hypot(east_gradient, north_gradient)))
    rows = []
    for stage, candidate in (("raw", raw), ("aligned", aligned)):
        mask = np.ma.getmaskarray(reference_data) | np.ma.getmaskarray(candidate)
        mask |= ~np.isfinite(slope)
        residual = np.ma.array(candidate - reference_data, mask=mask)
        bands = {
            "all": np.ones(slope.shape, dtype=bool),
            "[0,5)": slope < 5,
            "[5,15)": (slope >= 5) & (slope < 15),
            "[15,90]": slope >= 15,
        }
        for label, selection in bands.items():
            values = np.ma.array(residual, mask=mask | ~selection).compressed()
            if not len(values):
                continue
            median = statistics.median(map(float, values))
            summary = dict(stage=stage, slope_band_deg=label, **metrics(values))
            summary["nmad"] = 1.4826 * statistics.median(
                abs(float(value) - median) for value in values
            )
            rows.append(summary)
    if not rows:
        raise ValueError("No overlapping valid check pixels")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("experiment_dir", type=Path)
    args = parser.parse_args()
    config = json.loads(args.config.read_text(encoding="utf-8-sig"))
    rows = score_holdout(
        config["nac_check"],
        args.experiment_dir / "apply" / "run-DEM.tif",
        config["sldem_check"],
    )
    output = args.experiment_dir / "metrics.csv"
    with output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(output)


if __name__ == "__main__":
    main()
