#!/usr/bin/env python3
"""Sample the frozen aligned NAC DEM at provenance-preserving LOLA check points."""

import argparse
import csv
import json
import math
import warnings
from pathlib import Path

import numpy as np
import rasterio
from rasterio.warp import transform
from scipy.spatial import ConvexHull


class SampleUnavailable(ValueError):
    """A valid check observation cannot be sampled from the DEM coverage."""


def companion_output_path(samples_path, kind):
    samples_path = Path(samples_path)
    marker = "_samples"
    if marker not in samples_path.stem:
        raise ValueError("LOLA sample filename must contain '_samples'")
    stem = samples_path.stem.replace(marker, f"_{kind}", 1)
    return samples_path.with_name(stem + samples_path.suffix)


def _point_key(row):
    return (row["orbit_id"], row["product_id"], row["acquisition_utc"],
            float(row["longitude_deg"]), float(row["latitude_deg"]))


def common_stage_rows(raw_rows, aligned_rows):
    raw = {_point_key(row): row for row in raw_rows}
    aligned = {_point_key(row): row for row in aligned_rows}
    rows = []
    for key in sorted(raw.keys() & aligned.keys()):
        aligned_slope = aligned[key]["slope_deg"]
        aligned_aspect = aligned[key].get("aspect_deg", raw[key].get("aspect_deg", 0))
        rows.append({**raw[key], "slope_deg": aligned_slope,
                     "aspect_deg": aligned_aspect, "stage": "raw"})
        rows.append({**aligned[key], "slope_deg": aligned_slope,
                     "aspect_deg": aligned_aspect, "stage": "aligned"})
    if not rows:
        raise ValueError("No common raw/aligned LOLA check samples")
    return rows


def _bilinear(array, transform_affine, x, y):
    column, row = (~transform_affine) * (x, y)
    column -= 0.5
    row -= 0.5
    c0, r0 = math.floor(column), math.floor(row)
    if r0 < 0 or c0 < 0 or r0 + 1 >= array.shape[0] or c0 + 1 >= array.shape[1]:
        raise SampleUnavailable("LOLA check point lies outside the usable DEM interior")
    window = array[r0:r0 + 2, c0:c0 + 2]
    if np.ma.getmaskarray(window).any():
        raise SampleUnavailable("LOLA check point intersects DEM nodata")
    values = np.asarray(np.ma.getdata(window), dtype=float)
    if not np.isfinite(values).all():
        raise SampleUnavailable("LOLA check point intersects DEM nodata")
    dc, dr = column - c0, row - r0
    return float(
        values[0, 0] * (1 - dc) * (1 - dr)
        + values[0, 1] * dc * (1 - dr)
        + values[1, 0] * (1 - dc) * dr
        + values[1, 1] * dc * dr
    )


def _valid_data_envelope(mask, transform_affine):
    valid = ~np.asarray(mask, dtype=bool)
    valid_rows = np.flatnonzero(valid.any(axis=1))
    valid_columns = np.flatnonzero(valid.any(axis=0))
    if len(valid_rows) < 2 or len(valid_columns) < 2:
        raise ValueError("DEM has too little valid data to form a coverage envelope")
    points = []
    for row in valid_rows:
        columns = np.flatnonzero(valid[row])
        points.extend(((row, columns[0]), (row, columns[-1])))
    for column in valid_columns:
        rows = np.flatnonzero(valid[:, column])
        points.extend(((rows[0], column), (rows[-1], column)))
    projected = np.array([
        transform_affine * (column + 0.5, row + 0.5)
        for row, column in points
    ])
    hull = ConvexHull(projected)
    column_size = math.hypot(transform_affine.a, transform_affine.d)
    row_size = math.hypot(transform_affine.b, transform_affine.e)
    return hull.equations, 0.5 * (column_size + row_size)


def _coverage_class(envelope, margin, x, y):
    inside = np.all(envelope[:, :2] @ np.array([x, y]) + envelope[:, 2] <= margin)
    return ("inside_valid_envelope_nodata" if inside
            else "outside_valid_envelope")


def summarize_common_coverage(observations, raw_rows, aligned_rows,
                              raw_rejections, aligned_rejections):
    raw_valid = {_point_key(row) for row in raw_rows}
    aligned_valid = {_point_key(row) for row in aligned_rows}
    raw_rejected = {_point_key(row): row["coverage_class"] for row in raw_rejections}
    aligned_rejected = {
        _point_key(row): row["coverage_class"] for row in aligned_rejections
    }
    summary = {
        "valid_both": 0,
        "outside_valid_envelope": 0,
        "inside_valid_envelope_nodata": 0,
    }
    seen = set()
    for observation in observations:
        key = _point_key(observation)
        if key in seen:
            raise ValueError("Duplicate LOLA check observation")
        seen.add(key)
        if key in raw_valid and key in aligned_valid:
            summary["valid_both"] += 1
            continue
        classes = {raw_rejected.get(key), aligned_rejected.get(key)} - {None}
        if not classes:
            raise ValueError("LOLA observation is missing from samples and rejections")
        category = ("outside_valid_envelope"
                    if "outside_valid_envelope" in classes
                    else "inside_valid_envelope_nodata")
        summary[category] += 1
    return summary


def sample_check_rows(observations, aligned_dem, reference_radius_m, *, rejections=None):
    if rejections is None:
        rejections = []
    with rasterio.open(aligned_dem) as dataset:
        if dataset.crs is None or dataset.count != 1:
            raise ValueError("Aligned DEM must be a single georeferenced band")
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore",
                message="Setting the shape on a NumPy array has been deprecated.*",
                category=DeprecationWarning,
            )
            heights = np.ma.array(
                dataset.read(1).astype("float64"),
                mask=dataset.read_masks(1) == 0,
            )
        envelope, envelope_margin = _valid_data_envelope(
            np.ma.getmaskarray(heights), dataset.transform
        )
        x_resolution = abs(dataset.transform.a)
        y_resolution = abs(dataset.transform.e)
        south_gradient, east_gradient = np.gradient(
            heights.filled(np.nan), y_resolution, x_resolution
        )
        north_gradient = -south_gradient
        rows = []
        for observation in observations:
            if observation["partition"].strip() != "check":
                continue
            lon = float(observation["longitude_deg"])
            lat = float(observation["latitude_deg"])
            xs, ys = transform(
                "+proj=longlat +R=1737400 +no_defs", dataset.crs, [lon], [lat]
            )
            try:
                dem_height = _bilinear(heights, dataset.transform, xs[0], ys[0])
                east = _bilinear(east_gradient, dataset.transform, xs[0], ys[0])
                north = _bilinear(north_gradient, dataset.transform, xs[0], ys[0])
                slope = math.degrees(math.atan(math.hypot(east, north)))
                aspect = (math.degrees(math.atan2(-east, -north)) % 360
                          if east or north else 0)
            except SampleUnavailable as error:
                rejections.append({
                    "orbit_id": observation["orbit_id"].strip(),
                    "product_id": observation["product_id"].strip(),
                    "acquisition_utc": observation["acquisition_utc"].strip(),
                    "longitude_deg": lon, "latitude_deg": lat,
                    "coverage_class": _coverage_class(
                        envelope, envelope_margin, xs[0], ys[0]
                    ),
                    "reason": str(error),
                })
                continue
            radius = float(observation["radius_m"])
            values = (dem_height, slope, aspect, radius)
            if not all(map(math.isfinite, values)):
                raise ValueError("Non-finite LOLA check sample")
            rows.append({
                "orbit_id": observation["orbit_id"].strip(),
                "product_id": observation["product_id"].strip(),
                "lola_height_m": radius - float(reference_radius_m),
                "dem_height_m": dem_height,
                "slope_deg": slope,
                "aspect_deg": aspect,
                "longitude_deg": lon,
                "latitude_deg": lat,
                "acquisition_utc": observation["acquisition_utc"].strip(),
                "source_url": observation["source_url"].strip(),
                "source_sha256": observation["source_sha256"].strip(),
                "coordinate_frame": observation["coordinate_frame"].strip(),
                "radius_definition": observation["radius_definition"].strip(),
                "precision_m": float(observation["precision_m"]),
            })
    if not rows:
        raise ValueError("No check observations were sampled")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("experiment_dir", type=Path)
    args = parser.parse_args()
    config = json.loads(args.config.read_text(encoding="utf-8-sig"))
    provenance = Path(config["lola_control_points"]).parent / "lola_observation_provenance.csv"
    with provenance.open(newline="", encoding="utf-8-sig") as stream:
        check_orbits = {str(orbit) for orbit in config["check_orbits"]}
        observations = [
            row for row in csv.DictReader(stream)
            if row["partition"].strip() == "check"
            and row["orbit_id"].strip() in check_orbits
        ]
    raw_rejections = []
    aligned_rejections = []
    raw_rows = sample_check_rows(
        observations, config["nac_dem"], config["reference_radius_m"],
        rejections=raw_rejections,
    )
    aligned_rows = sample_check_rows(
        observations, args.experiment_dir / "apply" / "run-DEM.tif",
        config["reference_radius_m"], rejections=aligned_rejections,
    )
    rows = common_stage_rows(raw_rows, aligned_rows)
    rejections = ([{"stage": "raw", **row} for row in raw_rejections]
                  + [{"stage": "aligned", **row} for row in aligned_rejections])
    output = Path(config["lola_check_samples"])
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    rejection_output = companion_output_path(output, "rejections")
    with rejection_output.open("w", newline="", encoding="utf-8") as stream:
        fields = ("stage", "orbit_id", "product_id", "acquisition_utc",
                  "longitude_deg", "latitude_deg", "coverage_class", "reason")
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rejections)
    coverage = summarize_common_coverage(
        observations, raw_rows, aligned_rows, raw_rejections, aligned_rejections
    )
    coverage_output = companion_output_path(output, "coverage_summary")
    with coverage_output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=("category", "count", "percent_of_candidates"),
            lineterminator="\n",
        )
        writer.writeheader()
        for category, count in coverage.items():
            writer.writerow({
                "category": category,
                "count": count,
                "percent_of_candidates": 100 * count / len(observations),
            })
    print(output)
    print(rejection_output)
    print(coverage_output)


if __name__ == "__main__":
    main()
