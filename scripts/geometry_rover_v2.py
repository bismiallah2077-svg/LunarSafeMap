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
from rasterio.windows import from_bounds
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


def nearest_valid_endpoint(mask: np.ndarray, point: tuple[int, int],
                           radius: int) -> tuple[int, int]:
    """Move an excluded boundary endpoint to the nearest valid cell, deterministically."""
    if mask[point] or radius <= 0:
        return point
    row, col = point
    candidates = [(dr*dr + dc*dc, row+dr, col+dc)
                  for dr in range(-radius, radius+1)
                  for dc in range(-radius, radius+1)
                  if 0 <= row+dr < mask.shape[0] and 0 <= col+dc < mask.shape[1]
                  and mask[row+dr, col+dc]]
    if not candidates:
        return point
    _, moved_row, moved_col = min(candidates)
    return moved_row, moved_col


def slope_cost_density(slope_deg: np.ndarray, limit_deg: float,
                       beta: float) -> np.ndarray:
    """Dimensionless sensitivity cost; beta is not a calibrated energy model."""
    if limit_deg <= 0 or beta < 0:
        raise ValueError("positive slope limit and nonnegative beta required")
    return 1 + beta * (np.maximum(slope_deg, 0) / limit_deg) ** 2


def write_native_breach_inspection(out: Path, nac_path: Path, dem: np.ndarray,
                                   dem_transform, dem_crs, centre_x: float,
                                   south_y: float, north_y: float) -> dict:
    """Export a fixed 4 m centerline profile and a NAC/DEM visual audit crop."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    y_values = np.arange(south_y - 110, north_y + 121, 4.0)
    indexes = [rasterio.transform.rowcol(dem_transform, centre_x, float(y))
               for y in y_values]
    elevations = np.array([dem[r, c] for r, c in indexes], dtype=float)
    if not np.all(np.isfinite(elevations)):
        raise ValueError("native DEM profile has NoData")
    with (out / "breach_profile_4m.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("easting_m", "northing_m", "elevation_m", "inside_breach"))
        writer.writerows((centre_x, float(y), float(z),
                          int(south_y <= y <= north_y))
                         for y, z in zip(y_values, elevations))

    x0, x1 = centre_x - 360, centre_x + 360
    y0, y1 = south_y - 260, north_y + 270
    with rasterio.open(nac_path) as source:
        if source.crs != dem_crs:
            raise ValueError("NAC and DEM CRS differ")
        nac = source.read(1, window=from_bounds(x0, y0, x1, y1, source.transform)
                          .round_offsets().round_lengths()).astype(float)
        if source.nodata is not None:
            nac[nac == source.nodata] = np.nan
    r0, c0 = rasterio.transform.rowcol(dem_transform, x0, y1)
    r1, c1 = rasterio.transform.rowcol(dem_transform, x1, y0)
    crop = dem[r0:r1, c0:c1]
    gy, gx = np.gradient(np.nan_to_num(crop, nan=np.nanmedian(crop)), 4, 4)
    shade = np.clip(0.6 - 0.6*gx - 0.5*gy, 0, 1)
    fig, axes = plt.subplots(1, 3, figsize=(13, 6),
                             gridspec_kw={"width_ratios": [1, 1, 1.25]})
    low, high = np.nanpercentile(nac, [2, 98])
    axes[0].imshow(nac, cmap="gray", vmin=low, vmax=high,
                   extent=[x0, x1, y0, y1], origin="upper")
    axes[1].imshow(shade, cmap="gray", extent=[x0, x1, y0, y1], origin="upper")
    for axis, title in zip(axes[:2], ("BA mapprojected NAC", "C DEM hillshade, 4 m")):
        axis.plot([centre_x, centre_x], [south_y, north_y], color="red", lw=2)
        axis.set(xlim=(x0, x1), ylim=(y0, y1), xlabel="Easting (m)",
                 ylabel="Northing (m)", title=title)
    axes[2].plot(y_values, elevations, lw=1.5)
    axes[2].axvspan(south_y, north_y, color="red", alpha=.13)
    axes[2].set(xlabel="Northing (m)", ylabel="Elevation (m)",
                title="C DEM centerline profile, 4 m")
    axes[2].grid(alpha=.3)
    fig.tight_layout()
    fig.savefig(out / "breach_nac_dem_profile.png", dpi=170)
    plt.close(fig)
    south_z = float(elevations[np.argmin(abs(y_values - south_y))])
    north_z = float(elevations[np.argmin(abs(y_values - north_y))])
    return {"centre_easting_m": centre_x, "south_northing_m": south_y,
            "north_northing_m": north_y, "south_elevation_m": south_z,
            "north_elevation_m": north_z,
            "absolute_height_difference_m": abs(north_z - south_z),
            "mean_profile_slope_deg": float(np.degrees(np.arctan(
                abs(north_z - south_z) / (north_y - south_y))))}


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
        aggregated, dem_good, support, config["roughness_window_m"],
        slope_neighborhood=config.get("v2_slope_neighborhood", "legacy_nearest"))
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
    def describe_path(path: list[tuple[int, int]], density: np.ndarray) -> dict:
        def exposure(condition: np.ndarray) -> float:
            return float(sum(
                support*np.hypot(b[0]-a[0], b[1]-a[1]) *
                (float(condition[a]) + float(condition[b]))/2
                for a, b in zip(path, path[1:])))
        cost = float(sum(
            support*np.hypot(b[0]-a[0], b[1]-a[1]) *
            (float(density[a]) + float(density[b]))/2
            for a, b in zip(path, path[1:])))
        rr, cc = np.array(path).T
        return {"route_length_m": exposure(np.ones(p.shape, dtype=bool)),
                "route_cost_equivalent_m": cost,
                "route_old_landing_danger_m": exposure(cls == 3),
                "route_danger_without_crater_m": exposure(no_crater_class == 3),
                "route_crater_hazard_m": exposure(crater > 0),
                "route_slope_over_7p2_m": exposure(slope_v2 > 7.2),
                "route_slope_over_15_m": exposure(slope_v2 > 15),
                "route_raw_rough_over_5m_m": exposure(raw_rough > 5),
                "route_max_slope_deg": float(np.max(slope_v2[rr, cc])),
                "route_max_micro_roughness_m": float(np.max(micro[rr, cc]))}

    def add_feature(name: str, path: list[tuple[int, int]], beta: float) -> None:
        coords = [[float((transform * (c+.5, r+.5))[0]),
                   float((transform * (c+.5, r+.5))[1])] for r, c in path]
        features.append({"properties": {"pair": "bridge", "policy": name, "alpha": beta},
                         "geometry": {"coordinates": coords}})

    for name, mask in scenarios.items():
        radius = int(config.get("endpoint_relocation_max_pixels", 0)) if name.startswith("rover_") else 0
        local_start = nearest_valid_endpoint(mask, start, radius)
        local_goal = nearest_valid_endpoint(mask, goal, radius)
        row = {"scenario": name, **endpoint_connection(mask, local_start, local_goal)}
        if "endpoint_relocation_max_pixels" in config:
            row.update(start_relocation_m=float(support*np.linalg.norm(
                           np.subtract(local_start, start))),
                       goal_relocation_m=float(support*np.linalg.norm(
                           np.subtract(local_goal, goal))))
        if name.startswith("rover_") and row["connected"]:
            path = route(mask, np.ones(p.shape, dtype="float32"), local_start, local_goal, support)
            if path is None:
                raise RuntimeError("V2 connectivity disagrees with A* route")
            row.update(describe_path(path, np.ones(p.shape, dtype="float32")))
            add_feature(name, path, 0)
            if name in ("rover_s20_r1", "rover_s20_r2"):
                beta = float(config["slope_cost_beta"])
                density = np.where(mask, slope_cost_density(slope_v2, 20, beta), 1)
                row["route_cost_equivalent_m"] = describe_path(path, density)["route_cost_equivalent_m"]
                rows.append(row)
                weighted = route(mask, density, local_start, local_goal, support)
                if weighted is None:
                    raise RuntimeError("weighted route unexpectedly failed")
                weighted_name = name + "_slope_weighted"
                rows.append({"scenario": weighted_name,
                             **endpoint_connection(mask, local_start, local_goal),
                             **({key: row[key] for key in
                                ("start_relocation_m", "goal_relocation_m")}
                               if "endpoint_relocation_max_pixels" in config else {}),
                             **describe_path(weighted, density)})
                add_feature(weighted_name, weighted, beta)
            else:
                rows.append(row)
        else:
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
              "max_slope_deg": float(np.nanmax(slope_v2[breach_cells[:, 0], breach_cells[:, 1]])),
              "slope_over_15_pixels": int(np.count_nonzero(
                  slope_v2[breach_cells[:, 0], breach_cells[:, 1]] > 15)),
              "max_micro_roughness_m": float(np.nanmax(micro[breach_cells[:, 0], breach_cells[:, 1]])),
              "min_micro_roughness_m": float(np.nanmin(micro[breach_cells[:, 0], breach_cells[:, 1]])),
              "plane_variance_fraction": float(1 - np.nansum(
                  micro[breach_cells[:, 0], breach_cells[:, 1]] ** 2) / np.nansum(
                  raw_rough[breach_cells[:, 0], breach_cells[:, 1]] ** 2)),
              "crater_hazard_pixels": int(np.count_nonzero(crater[breach_cells[:, 0], breach_cells[:, 1]] > 0)),
              "danger_without_crater_pixels": int(np.count_nonzero(
                  no_crater_class[breach_cells[:, 0], breach_cells[:, 1]] == 3)),
              "penalty_multiplier": 1000,
              "interpretation": "high-penalty diagnostic, not a safe route or proven minimum cut"}
    flat = valid_v2 & (slope_v2 < 5)
    breach["flat_slope_micro_p10_m"] = float(np.percentile(micro[flat], 10))
    breach["flat_slope_micro_p15_m"] = float(np.percentile(micro[flat], 15))
    centre_x, north_y = transform * (breach["danger_col_min"] + .5,
                                     breach["danger_row_min"] + .5)
    _, south_y = transform * (breach["danger_col_max"] + .5,
                              breach["danger_row_max"] + .5)
    breach["native_inspection"] = write_native_breach_inspection(
        out, ROOT / config["nac_map"], dem, dem_profile["transform"],
        dem_profile["crs"], float(centre_x), float(south_y), float(north_y))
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
              ROOT / config["crater_hazard"], ROOT / config["nac_map"])
    def file_hash(path: Path) -> str:
        digest = hashlib.sha256()
        with path.open("rb") as stream:
            for block in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(block)
        return digest.hexdigest()
    hashes = {str(path.relative_to(ROOT)): file_hash(path) for path in inputs}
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
