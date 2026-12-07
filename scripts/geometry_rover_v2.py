#!/usr/bin/env python3
"""Audit a broken landing-safety corridor and test rover-terrain scenarios.

The 15/20 degree and micro-roughness thresholds are sensitivity assumptions,
not certified limits for a particular vehicle. No route success probability is
inferred from the inherited landing-safety probability field.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import rasterio
from scipy import ndimage

from geometry_route_cost import (_read_inputs, _write_raster, _write_routes,
                                 components, route)
from geometry_safety_model import (SafetyParameters, aggregate_dem, classify_safety,
                                   safety_score, terrain_metrics, roughness_window_pixels)
from geometry_safety_propagation import _read_raster, _resample_to_grid

ROOT = Path(__file__).resolve().parents[1]


def detrended_roughness(z: np.ndarray, valid: np.ndarray, pixel_m: float,
                        window_m: float) -> tuple[np.ndarray, np.ndarray]:
    """Local least-squares plane residual RMS in a square physical window.

    Moments are computed at each cell in coordinates relative to the window
    centre. Invalid neighbours are excluded; at least half the window must be
    valid and the local design matrix must have rank three.
    """
    if z.ndim != 2 or z.shape != valid.shape or pixel_m <= 0:
        raise ValueError("invalid elevation grid")
    n = roughness_window_pixels(pixel_m, window_m)
    offsets = np.arange(-(n // 2), n // 2 + 1, dtype=float) * pixel_m
    one = np.ones(n, dtype=float)
    mask = np.asarray(valid, dtype=bool) & np.isfinite(z)
    values = np.where(mask, z, 0.0).astype(float)
    weights = mask.astype(float)

    def moment(a: np.ndarray, x: np.ndarray = one, y: np.ndarray = one) -> np.ndarray:
        return ndimage.correlate1d(
            ndimage.correlate1d(a, x, axis=1, mode="constant", cval=0.0),
            y, axis=0, mode="constant", cval=0.0)

    count = moment(weights)
    sx, sy = moment(weights, offsets), moment(weights, one, offsets)
    sxx, syy = moment(weights, offsets**2), moment(weights, one, offsets**2)
    sxy = moment(weights, offsets, offsets)
    sz, szz = moment(values), moment(values**2)
    sxz, syz = moment(values, offsets), moment(values, one, offsets)
    divisor = np.maximum(count, 1.0)
    xx, yy, xy = sxx - sx*sx/divisor, syy - sy*sy/divisor, sxy - sx*sy/divisor
    xz, yz = sxz - sx*sz/divisor, syz - sy*sz/divisor
    determinant = xx*yy - xy*xy
    explained = np.divide(yy*xz*xz - 2*xy*xz*yz + xx*yz*yz,
                          determinant, out=np.zeros_like(sz), where=determinant > 1e-9)
    residual = np.maximum((szz - sz*sz/divisor - explained)/divisor, 0.0)
    good = mask & (count > .5*n*n) & (determinant > 1e-9)
    return np.where(good, np.sqrt(residual), np.nan), good


def endpoint_connection(mask: np.ndarray, start: tuple[int, int],
                        goal: tuple[int, int]) -> dict[str, int | bool]:
    labels, count = components(mask)
    first, second = int(labels[start]), int(labels[goal])
    return {"pixels": int(mask.sum()), "components": int(count),
            "start_component": first, "goal_component": second,
            "connected": bool(first and first == second)}


def run(config_path: Path) -> Path:
    config = json.loads(config_path.read_text(encoding="utf-8"))
    route_config = json.loads((ROOT / config["route_config"]).read_text(encoding="utf-8"))
    arrays, profile = _read_inputs(route_config)
    p, cls, gross = (arrays[name] for name in ("probability", "deterministic_class", "gross_mask"))
    bridge = json.loads((ROOT / route_config["output_dir"] / "run_manifest.json").read_text(
        encoding="utf-8"))["pairs"]["bridge"]
    start, goal = (tuple(map(int, item)) for item in bridge)
    with rasterio.open(ROOT / config["coverage_reason"]) as ds:
        coverage = ds.read(1)
        if (ds.shape, ds.transform, ds.crs) != (p.shape, profile["transform"], profile["crs"]):
            raise ValueError("coverage grid differs")
    dem, dem_valid, dem_profile = _read_raster(ROOT / config["dem"])
    aggregated, dem_good, support = aggregate_dem(dem, dem_valid,
                                                  abs(dem_profile["transform"].a),
                                                  config["support_m"])
    if (aggregated.shape != p.shape or support != config["support_m"] or
        dem_profile["transform"] * rasterio.Affine.scale(
            int(round(support / abs(dem_profile["transform"].a)))) != profile["transform"]):
        raise ValueError("aggregated DEM grid differs from formal C")
    gross_good = gross == 0
    baseline = np.isfinite(p) & (p >= 0) & gross_good & np.isin(cls, (1, 2))
    outside = coverage == 1
    internal = coverage == 2
    quality = ~gross_good & ~outside & ~internal
    danger = (cls == 3) & ~outside & ~internal & gross_good
    other = ~(baseline | outside | internal | quality | danger)
    if np.any(other):
        raise ValueError(f"unclassified cells in barrier audit: {int(other.sum())}")

    crater = _resample_to_grid(ROOT / config["crater_hazard"], p.shape,
                               profile["transform"], profile["crs"])
    slope, raw_rough, old_good = terrain_metrics(
        aggregated, dem_good & np.isfinite(crater), support, config["roughness_window_m"])
    original_score = safety_score(slope, raw_rough, crater, old_good, SafetyParameters())
    original_class = classify_safety(original_score, SafetyParameters().class_edges)
    comparable = old_good & np.isfinite(p)
    original_disagreement = int(np.count_nonzero(comparable & (original_class != cls)))
    if original_disagreement:
        raise ValueError(f"original landing class cannot be reproduced: {original_disagreement} cells")
    no_crater_score = safety_score(slope, raw_rough, np.zeros(p.shape),
                                   old_good, SafetyParameters())
    no_crater_class = classify_safety(no_crater_score, SafetyParameters().class_edges)
    no_crater = gross_good & np.isin(no_crater_class, (1, 2))
    micro, micro_good = detrended_roughness(
        aggregated, dem_good, support, config["roughness_window_m"])
    slope_v2, _, slope_good = terrain_metrics(
        aggregated, dem_good, support, config["roughness_window_m"])
    valid_v2 = gross_good & micro_good & slope_good

    scenarios = {"landing_soft": baseline,
                 "landing_no_crater": no_crater,
                 "landing_allow_danger": baseline | danger,
                 "landing_allow_internal_loss": baseline | internal,
                 "landing_allow_gross": baseline | quality,
                 "landing_allow_exterior": baseline | outside}
    for slope_limit in config["slope_limits_deg"]:
        for micro_limit in config["micro_roughness_limits_m"]:
            name = f"rover_s{slope_limit:g}_r{micro_limit:g}"
            scenarios[name] = valid_v2 & (slope_v2 <= slope_limit) & (micro <= micro_limit)
    out = ROOT / config["output_dir"]
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    features = []
    transform = profile["transform"]
    for name, mask in scenarios.items():
        row = {"scenario": name, **endpoint_connection(mask, start, goal)}
        if name.startswith("rover_") and row["connected"]:
            path = route(mask, np.ones(p.shape, dtype="float32"), start, goal, support)
            if path is None:
                raise RuntimeError("V2 connectivity disagrees with A* route")
            length = sum(support*np.hypot(b[0]-a[0], b[1]-a[1])
                         for a, b in zip(path, path[1:]))
            landing_danger_m = sum(
                support*np.hypot(b[0]-a[0], b[1]-a[1]) *
                (float(cls[a] == 3) + float(cls[b] == 3))/2
                for a, b in zip(path, path[1:]))
            def exposure(condition: np.ndarray) -> float:
                return float(sum(
                    support*np.hypot(b[0]-a[0], b[1]-a[1]) *
                    (float(condition[a]) + float(condition[b]))/2
                    for a, b in zip(path, path[1:])))
            rr, cc = np.array(path).T
            row.update(route_length_m=float(length),
                       route_old_landing_danger_m=float(landing_danger_m),
                       route_danger_without_crater_m=exposure(no_crater_class == 3),
                       route_crater_hazard_m=exposure(crater > 0),
                       route_slope_over_7p2_m=exposure(slope_v2 > 7.2),
                       route_raw_rough_over_5m_m=exposure(raw_rough > 5),
                       route_max_slope_deg=float(np.max(slope_v2[rr, cc])),
                       route_max_micro_roughness_m=float(np.max(micro[rr, cc])))
            coords = [[float((transform * (c+.5, r+.5))[0]),
                       float((transform * (c+.5, r+.5))[1])] for r, c in path]
            features.append({"properties": {"pair": "bridge", "policy": name, "alpha": 0},
                             "geometry": {"coordinates": coords}})
        rows.append(row)
    # A diagnostic bridge may cross the old landing-danger class, but never
    # missing coverage or known gross errors. Its penalty is an analysis
    # preference, not a rover cost calibration or a globally minimal cut.
    diagnostic_mask = baseline | danger
    diagnostic_path = route(diagnostic_mask,
                            1 + 1000 * danger.astype("float32"), start, goal, support)
    if diagnostic_path is None:
        raise RuntimeError("danger-only diagnostic bridge unexpectedly failed")
    def diagnostic_exposure(condition: np.ndarray) -> float:
        return float(sum(support*np.hypot(b[0]-a[0], b[1]-a[1]) *
                         (float(condition[a]) + float(condition[b]))/2
                         for a, b in zip(diagnostic_path, diagnostic_path[1:])))
    breach_cells = np.array([point for point in diagnostic_path if danger[point]], dtype=int)
    breach = {"route_length_m": diagnostic_exposure(diagnostic_mask),
              "old_danger_exposure_m": diagnostic_exposure(danger),
              "danger_pixel_count": int(len(breach_cells)),
              "danger_row_min": int(breach_cells[:, 0].min()),
              "danger_row_max": int(breach_cells[:, 0].max()),
              "danger_col_min": int(breach_cells[:, 1].min()),
              "danger_col_max": int(breach_cells[:, 1].max()),
              "median_slope_deg": float(np.nanmedian(slope_v2[breach_cells[:, 0], breach_cells[:, 1]])),
              "median_raw_roughness_m": float(np.nanmedian(raw_rough[breach_cells[:, 0], breach_cells[:, 1]])),
              "median_micro_roughness_m": float(np.nanmedian(micro[breach_cells[:, 0], breach_cells[:, 1]])),
              "crater_hazard_pixels": int(np.count_nonzero(crater[breach_cells[:, 0], breach_cells[:, 1]] > 0)),
              "danger_without_crater_pixels": int(np.count_nonzero(
                  no_crater_class[breach_cells[:, 0], breach_cells[:, 1]] == 3)),
              "penalty_multiplier": 1000,
              "interpretation": "high-penalty diagnostic, not a safe route or proven minimum cut"}
    diagnostic_raster = np.zeros(p.shape, dtype="uint8")
    for point in diagnostic_path:
        diagnostic_raster[point] = 2 if danger[point] else 1
    _write_raster(out / "breach_diagnostic_path.tif", diagnostic_raster, profile, 0)
    coords = [[float((transform * (c+.5, r+.5))[0]),
               float((transform * (c+.5, r+.5))[1])] for r, c in diagnostic_path]
    features.append({"properties": {"pair": "bridge", "policy": "danger_breach_diagnostic",
                                    "alpha": 1000},
                     "geometry": {"coordinates": coords}})
    _write_routes(out / "routes.gpkg", features, profile["crs"].to_wkt())
    with (out / "connectivity.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(dict.fromkeys(
            key for row in rows for key in row)), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    category = np.zeros(p.shape, dtype="uint8")
    for code, mask in ((1, outside), (2, internal), (3, quality), (4, danger), (5, baseline)):
        category[mask] = code
    _write_raster(out / "barrier_categories.tif", category, profile, 0)
    _write_raster(out / "slope_deg.tif", np.where(slope_good, slope_v2, -9999).astype("float32"), profile, -9999)
    _write_raster(out / "micro_roughness_180m.tif", np.where(micro_good, micro, -9999).astype("float32"), profile, -9999)
    for name, mask in scenarios.items():
        if name.startswith("rover_"):
            _write_raster(out / f"mask_{name}.tif", mask.astype("uint8"), profile, 255)
    counts = {"outside_envelope": int(outside.sum()), "inside_coverage_loss": int(internal.sum()),
              "gross": int(quality.sum()), "landing_danger": int(danger.sum()),
              "landing_passable": int(baseline.sum())}
    inputs = (config_path, ROOT / config["route_config"],
              ROOT / route_config["output_dir"] / "run_manifest.json",
              *(ROOT / route_config[key] for key in
                ("probability", "deterministic_class", "gross_mask")),
              ROOT / config["dem"], ROOT / config["coverage_reason"],
              ROOT / config["crater_hazard"])
    hashes = {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
              for path in inputs}
    (out / "run_manifest.json").write_text(json.dumps({
        "config": config, "bridge": bridge, "category_counts": counts,
        "breach_diagnostic": breach,
        "input_sha256": hashes, "original_class_disagreement_valid": original_disagreement,
        "no_crater_class_disagreement_valid": int(np.count_nonzero(
            old_good & np.isfinite(p) & (no_crater_class != cls))),
        "note": "No-crater class intentionally differs from original; V2 thresholds are scenario assumptions."
    }, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=ROOT / "configs/geometry_rover_v2.json")
    args = parser.parse_args()
    print(run(args.config.resolve()))
