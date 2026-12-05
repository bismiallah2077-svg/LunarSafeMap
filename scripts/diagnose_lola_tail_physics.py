#!/usr/bin/env python3
"""Diagnose whether LOLA check tails predate alignment or arise on steep terrain."""

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
import rasterio
from rasterio.warp import transform


def classify_tail_evidence(*, raw_residual_m, aligned_residual_m, slope_deg,
                           coarse_reference_residual_m):
    values = (raw_residual_m, aligned_residual_m, slope_deg,
              coarse_reference_residual_m)
    if not all(map(math.isfinite, values)) or not 0 <= slope_deg <= 90:
        raise ValueError("Tail evidence must be finite and slope must be in [0, 90]")
    if (slope_deg < 45 and abs(raw_residual_m) >= 100
            and abs(coarse_reference_residual_m) <= 50):
        return "preexisting_nac_gross_disagreement"
    if slope_deg >= 45 and abs(aligned_residual_m - raw_residual_m) >= 20:
        return "steep_slope_transform_sensitivity"
    if abs(raw_residual_m) > 20:
        return "preexisting_unresolved_disagreement"
    return "alignment_introduced_unresolved_tail"


def point_key(row):
    return (row["orbit_id"].strip(), row["product_id"].strip(),
            row["acquisition_utc"].strip(), row["longitude_deg"].strip(),
            row["latitude_deg"].strip())


def bilinear_sample(dataset, lon, lat):
    xs, ys = transform(
        "+proj=longlat +R=1737400 +no_defs", dataset.crs, [lon], [lat]
    )
    column, row = (~dataset.transform) * (xs[0], ys[0])
    column -= 0.5
    row -= 0.5
    c0, r0 = math.floor(column), math.floor(row)
    if r0 < 0 or c0 < 0 or r0 + 1 >= dataset.height or c0 + 1 >= dataset.width:
        return math.nan
    window = dataset.read(1, window=((r0, r0 + 2), (c0, c0 + 2)), masked=True)
    if np.ma.getmaskarray(window).any():
        return math.nan
    values = np.asarray(np.ma.getdata(window), dtype=float)
    if not np.isfinite(values).all():
        return math.nan
    dc, dr = column - c0, row - r0
    return float(
        values[0, 0] * (1 - dc) * (1 - dr)
        + values[0, 1] * dc * (1 - dr)
        + values[1, 0] * (1 - dc) * dr
        + values[1, 1] * dc * dr
    )


def robust_summary(values):
    data = np.asarray(values, dtype=float)
    median = float(np.median(data))
    return {
        "n": len(data),
        "mean_m": float(data.mean()),
        "median_m": median,
        "rmse_m": float(np.sqrt(np.mean(data ** 2))),
        "nmad_m": float(1.4826 * np.median(np.abs(data - median))),
        "p95_abs_m": float(np.percentile(np.abs(data), 95)),
        "abs_over_20m_n": int((np.abs(data) > 20).sum()),
        "abs_over_100m_n": int((np.abs(data) > 100).sum()),
    }


def write_csv(path, rows):
    rows = list(rows)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("samples", type=Path)
    parser.add_argument("--intersection-error", type=Path, required=True)
    parser.add_argument("--coarse-dem", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--threshold-m", type=float, default=20)
    args = parser.parse_args()

    with args.samples.open(newline="", encoding="utf-8-sig") as stream:
        samples = list(csv.DictReader(stream))
    raw = {point_key(row): row for row in samples if row["stage"] == "raw"}
    aligned = {point_key(row): row for row in samples if row["stage"] == "aligned"}
    if raw.keys() != aligned.keys():
        raise ValueError("Raw and aligned sample keys differ")

    args.output_dir.mkdir(parents=True, exist_ok=False)
    evidence = []
    with rasterio.open(args.intersection_error) as error_ds, rasterio.open(
        args.coarse_dem
    ) as coarse_ds:
        for key in sorted(raw):
            raw_row, aligned_row = raw[key], aligned[key]
            lola = float(raw_row["lola_height_m"])
            raw_residual = float(raw_row["dem_height_m"]) - lola
            aligned_residual = float(aligned_row["dem_height_m"]) - lola
            if abs(aligned_residual) <= args.threshold_m:
                continue
            lon = float(raw_row["longitude_deg"])
            lat = float(raw_row["latitude_deg"])
            coarse_height = bilinear_sample(coarse_ds, lon, lat)
            coarse_residual = coarse_height - lola
            slope = float(aligned_row["slope_deg"])
            evidence.append({
                "orbit_id": raw_row["orbit_id"],
                "product_id": raw_row["product_id"],
                "acquisition_utc": raw_row["acquisition_utc"],
                "longitude_deg": lon,
                "latitude_deg": lat,
                "slope_deg": slope,
                "raw_residual_m": raw_residual,
                "aligned_residual_m": aligned_residual,
                "alignment_height_change_m": aligned_residual - raw_residual,
                "intersection_error_m": bilinear_sample(error_ds, lon, lat),
                "coarse_reference_residual_m": coarse_residual,
                "evidence_class": classify_tail_evidence(
                    raw_residual_m=raw_residual,
                    aligned_residual_m=aligned_residual,
                    slope_deg=slope,
                    coarse_reference_residual_m=coarse_residual,
                ),
            })
    if not evidence:
        raise ValueError("No aligned residuals exceed the requested threshold")
    write_csv(args.output_dir / "tail_point_evidence.csv", evidence)

    orbit_rows = []
    for orbit in sorted({row["orbit_id"] for row in samples}, key=int):
        for stage in ("raw", "aligned"):
            residuals = [
                float(row["dem_height_m"]) - float(row["lola_height_m"])
                for row in samples
                if row["orbit_id"] == orbit and row["stage"] == stage
            ]
            orbit_rows.append({"orbit_id": orbit, "stage": stage,
                               **robust_summary(residuals)})
    write_csv(args.output_dir / "orbit_tail_summary.csv", orbit_rows)
    classes = {}
    for row in evidence:
        classes[row["evidence_class"]] = classes.get(row["evidence_class"], 0) + 1
    (args.output_dir / "summary.json").write_text(
        json.dumps({
            "threshold_m": args.threshold_m,
            "tail_points": len(evidence),
            "evidence_class_counts": classes,
            "coarse_dem_role": "corroborating terrain context only; not independent truth",
        }, indent=2),
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
