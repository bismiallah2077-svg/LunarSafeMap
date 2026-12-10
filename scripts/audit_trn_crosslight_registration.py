#!/usr/bin/env python3
"""Audit candidate displacement and selected crater centers across NAC orthos."""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

import cv2
import numpy as np
import rasterio

from geometry_trn_bootstrap import ROOT, bilinear_dem, read_image_patch, render_nadir


def run(config_path: Path, source: str) -> dict:
    config = json.loads(config_path.read_text())
    base = json.loads((ROOT / config["base_config"]).read_text())
    out = ROOT / config["output_dir"] / "registration_audit" / source
    out.mkdir(parents=True, exist_ok=True)
    block = base["blocks"][0]
    x0, y0 = float(block["easting_m"]), float(block["northing_m"])
    half = float(base["ortho_halfwidth_m"])
    bounds = (x0 - half, y0 - half, x0 + half, y0 + half)
    with rasterio.open(ROOT / base["dem"]) as ds:
        dem, dem_transform, crs = ds.read(1), ds.transform, ds.crs
    z_ref = float(bilinear_dem(dem, dem_transform, np.array([x0]), np.array([y0]))[0])
    left, left_valid, left_transform = read_image_patch(ROOT / config["map_ortho"], bounds, crs)
    third, third_valid, third_transform = read_image_patch(
        ROOT / config[f"{source}_ortho"], bounds, crs)
    if left_transform != third_transform or left.shape != third.shape:
        raise ValueError("map and third ortho grids differ")
    size, height = int(base["image_size_px"]), 1200.0
    focal = (size / 2) / math.tan(math.radians(float(base["horizontal_fov_deg"])) / 2)
    frame, support = render_nadir(third, third_valid, third_transform, dem,
                                  dem_transform, x0, y0, z_ref, height, size, focal)
    sift = cv2.SIFT_create(nfeatures=int(base["max_features"]))
    map_kp, map_desc = sift.detectAndCompute(left, left_valid)
    frame_kp, frame_desc = sift.detectAndCompute(frame, support)
    pairs = [a for neighbors in cv2.BFMatcher(cv2.NORM_L2).knnMatch(
        map_desc, frame_desc, k=2) if len(neighbors) == 2
        for a, b in [neighbors] if a.distance < 0.85 * b.distance]
    expected_count = {"same_pair": 767, "independent": 263}[source]
    if len(pairs) != expected_count:
        raise ValueError(f"expected frozen {expected_count} candidates; found {len(pairs)}")
    pixels = np.asarray([map_kp[p.queryIdx].pt for p in pairs])
    observed = np.asarray([frame_kp[p.trainIdx].pt for p in pairs])
    x, y = left_transform * (pixels[:, 0] + 0.5, pixels[:, 1] + 0.5)
    z = bilinear_dem(dem, dem_transform, x, y)
    expected = np.column_stack((
        (size - 1) / 2 + focal * (x - x0) / (height - (z - z_ref)),
        (size - 1) / 2 - focal * (y - y0) / (height - (z - z_ref))))
    delta = observed - expected
    with (out / "candidate_displacements.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["map_u_px", "map_v_px", "frame_u_px", "frame_v_px",
                         "predicted_u_px", "predicted_v_px", "du_px", "dv_px"])
        for map_point, target, prediction, diff in zip(pixels, observed, expected, delta):
            writer.writerow([*map_point, *target, *prediction, *diff])
    # Eight-pixel bins are large enough to reveal a registration peak without
    # claiming that an isolated accidental pair is geometrically verified.
    finite = np.isfinite(delta).all(axis=1)
    bins = np.floor(delta[finite] / 8).astype(int)
    counts = {}
    for col, row in bins:
        key = (int(col), int(row))
        counts[key] = counts.get(key, 0) + 1
    peaks = sorted(counts.items(), key=lambda item: (-item[1], item[0]))[:5]
    plot = np.full((800, 800, 3), 255, np.uint8)
    cv2.line(plot, (0, 400), (799, 400), (200, 200, 200), 1)
    cv2.line(plot, (400, 0), (400, 799), (200, 200, 200), 1)
    for du, dv in delta[finite]:
        px, py = int(round(400 + du / 2)), int(round(400 - dv / 2))
        if 0 <= px < 800 and 0 <= py < 800:
            cv2.circle(plot, (px, py), 2, (50, 80, 180), -1)
    cv2.imwrite(str(out / "candidate_displacements.png"), plot)
    summary = {"candidate_count": len(pairs), "finite_count": int(finite.sum()),
               "histogram_bin_px": 8,
               "top_bins": [{"du_bin": key[0], "dv_bin": key[1], "count": count}
                            for key, count in peaks],
               "within_20px_of_nominal": int(np.sum(np.linalg.norm(delta[finite], axis=1) <= 20)),
               "sun_campt_files": ["campt_left.pvl", "campt_third.pvl"]}
    if source == "independent":
        tie_path = out.parent / "manual_crater_ties.csv"
        with tie_path.open(newline="") as stream:
            ties = list(csv.DictReader(stream))
        offsets = []
        contact = cv2.hconcat([cv2.cvtColor(cv2.resize(left, (650, 650)), cv2.COLOR_GRAY2BGR),
                               cv2.cvtColor(cv2.resize(third, (650, 650)), cv2.COLOR_GRAY2BGR)])
        for tie in ties:
            a = np.array([float(tie["left_col_1m"]), float(tie["left_row_1m"])])
            b = np.array([float(tie["third_col_1m"]), float(tie["third_row_1m"])])
            if not (left_valid[int(a[1]), int(a[0])] and
                    third_valid[int(b[1]), int(b[0])]):
                raise ValueError(f"crater tie {tie['id']} is outside valid ortho")
            offsets.append(b - a)
            for point, xshift in ((a, 0), (b, 650)):
                at = (int(round(point[0] / 4 + xshift)), int(round(point[1] / 4)))
                cv2.circle(contact, at, 8, (0, 0, 255), 1)
                cv2.putText(contact, tie["id"], (at[0] + 10, at[1] - 5),
                            cv2.FONT_HERSHEY_SIMPLEX, 0.45, (0, 255, 255), 1)
        offsets = np.asarray(offsets)
        median = np.median(offsets, axis=0)
        summary["manual_crater_ties"] = {
            "count": len(ties), "median_third_minus_left_col_row_m": median.tolist(),
            "median_offset_norm_m": float(np.linalg.norm(median)),
            "range_col_m": [float(offsets[:, 0].min()), float(offsets[:, 0].max())],
            "range_row_m": [float(offsets[:, 1].min()), float(offsets[:, 1].max())],
            "selection_uncertainty": "visual centers, approximately 5-10 m per image"}
        cv2.imwrite(str(out / "manual_crater_ties.png"), contact)
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--source", choices=("same_pair", "independent"), required=True)
    args = parser.parse_args()
    print(json.dumps(run(ROOT / args.config, args.source), indent=2))
