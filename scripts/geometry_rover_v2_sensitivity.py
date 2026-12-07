#!/usr/bin/env python3
"""Fixed-domain AHP ablations and native-grid horizontal V2 stress tests."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from itertools import product
from pathlib import Path

import numpy as np
import rasterio
from scipy import ndimage

from geometry_route_cost import _read_inputs, components, route
from geometry_rover_v2 import ROOT, detrended_roughness, endpoint_connection
from geometry_safety_model import (SafetyParameters, aggregate_dem, classify_safety,
                                   safety_score, shift_and_aggregate_dem, terrain_metrics)
from geometry_safety_propagation import _read_raster, _resample_to_grid


def ahp_mask(slope: np.ndarray, raw: np.ndarray, micro: np.ndarray,
             crater: np.ndarray, domain: np.ndarray, *,
             detrend: bool, relax_slope: bool, remove_crater: bool) -> np.ndarray:
    """Hold AHP weights/class boundary fixed and change only named factors."""
    parameters = SafetyParameters(slope_limits_deg=(5, 20) if relax_slope else (5, 15))
    score = safety_score(slope, micro if detrend else raw,
                         np.zeros_like(crater) if remove_crater else crater,
                         domain, parameters)
    return np.isin(classify_safety(score, parameters.class_edges), (1, 2))


def path_stats(path: list[tuple[int, int]], slope: np.ndarray, support: float) -> dict:
    length = steep = 0.0
    for a, b in zip(path, path[1:]):
        distance = support * math.hypot(b[0]-a[0], b[1]-a[1])
        length += distance
        steep += distance * (float(slope[a] > 15) + float(slope[b] > 15)) / 2
    return {"route_length_m": length, "route_slope_over_15_m": steep}


def neighborhood_connection(mask: np.ndarray, start: tuple[int, int],
                            goal: tuple[int, int], radius_pixels: int = 2) -> dict:
    """Check whether small, fixed endpoint neighborhoods share a 4-neighbor component."""
    if radius_pixels < 0:
        raise ValueError("radius must be nonnegative")
    labels, _ = components(mask)
    def candidates(point):
        r, c = point
        r0, r1 = max(0, r-radius_pixels), min(mask.shape[0], r+radius_pixels+1)
        c0, c1 = max(0, c-radius_pixels), min(mask.shape[1], c+radius_pixels+1)
        return [(rr, cc, int(labels[rr, cc]))
                for rr in range(r0, r1) for cc in range(c0, c1)
                if (rr-r)**2 + (cc-c)**2 <= radius_pixels**2 and labels[rr, cc] > 0]
    a, b = candidates(start), candidates(goal)
    shared = {item[2] for item in a} & {item[2] for item in b}
    if not shared:
        return {"near_connected": False, "near_component": 0,
                "start_snap_pixels": None, "goal_snap_pixels": None,
                "start_snap_row": None, "start_snap_col": None,
                "goal_snap_row": None, "goal_snap_col": None}
    choices = []
    for label in shared:
        first = min((item for item in a if item[2] == label),
                    key=lambda item: ((item[0]-start[0])**2+(item[1]-start[1])**2,
                                      item[0], item[1]))
        second = min((item for item in b if item[2] == label),
                     key=lambda item: ((item[0]-goal[0])**2+(item[1]-goal[1])**2,
                                       item[0], item[1]))
        distance = math.dist(first[:2], start) + math.dist(second[:2], goal)
        choices.append((distance, label, first, second))
    _, label, first, second = min(choices)
    return {"near_connected": True, "near_component": int(label),
            "start_snap_pixels": float(math.dist(first[:2], start)),
            "goal_snap_pixels": float(math.dist(second[:2], goal)),
            "start_snap_row": first[0], "start_snap_col": first[1],
            "goal_snap_row": second[0], "goal_snap_col": second[1]}


def _write_csv(path: Path, rows: list[dict]) -> None:
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _hash(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def run(config_path: Path) -> Path:
    config = json.loads(config_path.read_text(encoding="utf-8"))
    v2 = json.loads((ROOT / config["v2_config"]).read_text(encoding="utf-8"))
    route_config = json.loads((ROOT / v2["route_config"]).read_text(encoding="utf-8"))
    arrays, profile = _read_inputs(route_config)
    p, cls, gross = (arrays[name] for name in ("probability", "deterministic_class", "gross_mask"))
    bridge = json.loads((ROOT / route_config["output_dir"] / "run_manifest.json").read_text(
        encoding="utf-8"))["pairs"]["bridge"]
    start, goal = (tuple(map(int, point)) for point in bridge)
    dem, valid, native_profile = _read_raster(ROOT / v2["dem"])
    native_pixel = abs(float(native_profile["transform"].a))
    support = float(v2["support_m"])
    aggregated, good, effective = aggregate_dem(dem, valid, native_pixel, support)
    if aggregated.shape != p.shape or effective != support:
        raise ValueError("C DEM and fixed route grid differ")
    crater = _resample_to_grid(ROOT / v2["crater_hazard"], p.shape,
                               profile["transform"], profile["crs"])
    slope, raw, terrain_good = terrain_metrics(
        aggregated, good & np.isfinite(crater), support, v2["roughness_window_m"])
    micro, micro_good = detrended_roughness(
        aggregated, good, support, v2["roughness_window_m"])

    # All eight factorial runs use exactly the same pixels. Any difference in
    # reachability therefore comes from the AHP factor changed, not coverage.
    common = terrain_good & micro_good & np.isfinite(p) & (p >= 0) & (gross == 0)
    original = ahp_mask(slope, raw, micro, crater, common,
                        detrend=False, relax_slope=False, remove_crater=False)
    if np.any(common & (original != np.isin(cls, (1, 2)))):
        raise ValueError("AHP baseline does not reproduce formal landing classes")
    ablations = []
    for detrend, relax_slope, remove_crater in product((False, True), repeat=3):
        mask = ahp_mask(slope, raw, micro, crater, common,
                        detrend=detrend, relax_slope=relax_slope,
                        remove_crater=remove_crater)
        ablations.append({"detrend": detrend, "relax_slope_ramp_to_20": relax_slope,
                          "remove_crater": remove_crater,
                          **endpoint_connection(mask, start, goal),
                          "newly_passable_vs_baseline": int(np.count_nonzero(mask & ~original)),
                          "lost_vs_baseline": int(np.count_nonzero(original & ~mask))})

    # A one-pixel halo conservatively excludes source-quality cells under all
    # predeclared shifts (<20 m in each axis). Keep it fixed in every trial.
    halo = int(config["gross_halo_pixels"])
    if halo < 0 or max(config["magnitudes_m"]) > halo*support:
        raise ValueError("gross halo must cover the maximum grid displacement")
    fixed_bad = ndimage.binary_dilation(gross != 0, iterations=halo) if halo else gross != 0
    base_valid = good & micro_good & np.isfinite(slope) & ~fixed_bad
    limit = float(config["slope_limit_deg"])
    baselines = {}
    for rough_limit in config["micro_roughness_limits_m"]:
        mask = base_valid & (slope <= limit) & (micro <= rough_limit)
        path = route(mask, np.ones(mask.shape, dtype="float32"), start, goal, support)
        if path is None:
            raise ValueError("baseline V2 endpoints disconnected after fixed quality halo")
        baselines[rough_limit] = (mask, path)

    stress_rows = []
    for magnitude in config["magnitudes_m"]:
        for azimuth in config["azimuths_deg"]:
            radians = math.radians(azimuth)
            dx, dy = float(magnitude)*math.sin(radians), float(magnitude)*math.cos(radians)
            moved, moved_valid, moved_support = shift_and_aggregate_dem(
                dem, valid, native_pixel, support, dx, dy)
            if moved.shape != p.shape or moved_support != support:
                raise ValueError("shifted grid differs")
            moved_slope, _, moved_good = terrain_metrics(
                moved, moved_valid, support, v2["roughness_window_m"])
            moved_micro, moved_micro_good = detrended_roughness(
                moved, moved_valid, support, v2["roughness_window_m"])
            shifted_valid = moved_good & moved_micro_good & ~fixed_bad
            for rough_limit, (baseline_mask, baseline_path) in baselines.items():
                mask = shifted_valid & (moved_slope <= limit) & (moved_micro <= rough_limit)
                connection = endpoint_connection(mask, start, goal)
                comparison = baseline_mask & shifted_valid
                moved_comparison = mask & base_valid
                union = comparison | moved_comparison
                overlap = comparison & moved_comparison
                on_base = np.array(baseline_path, dtype=int)
                nearby = neighborhood_connection(mask, start, goal)
                row = {"magnitude_m": magnitude, "azimuth_deg": azimuth,
                       "dx_m": dx, "dy_m": dy, "slope_limit_deg": limit,
                       "micro_limit_m": rough_limit,
                       **connection,
                       "fixed_endpoint_reason": (
                           "start_excluded" if connection["start_component"] == 0
                           else "goal_excluded" if connection["goal_component"] == 0
                           else "different_components" if not connection["connected"]
                           else "connected"),
                       **nearby,
                       "goal_slope_deg": float(moved_slope[goal]),
                       "goal_micro_roughness_m": float(moved_micro[goal]),
                       "goal_dem_valid": bool(moved_valid[goal]),
                       "mask_jaccard_common_domain": float(overlap.sum()/max(union.sum(), 1)),
                       "baseline_path_passable_pixel_fraction": float(np.mean(
                           mask[on_base[:, 0], on_base[:, 1]]))}
                if nearby["near_connected"]:
                    snapped_start = (nearby["start_snap_row"], nearby["start_snap_col"])
                    snapped_goal = (nearby["goal_snap_row"], nearby["goal_snap_col"])
                    new_path = route(mask, np.ones(mask.shape, dtype="float32"),
                                     snapped_start, snapped_goal, support)
                    if new_path is None:
                        raise RuntimeError("near-connected stress scenario has no route")
                    row.update(path_stats(new_path, moved_slope, support))
                stress_rows.append(row)

    out = ROOT / config["output_dir"]
    out.mkdir(parents=True, exist_ok=True)
    _write_csv(out / "ahp_factor_ablation.csv", ablations)
    _write_csv(out / "horizontal_stress.csv", stress_rows)
    summary = {str(rough): {
        "connected_trials": sum(row["connected"] for row in stress_rows
                                if row["micro_limit_m"] == rough),
        "trial_count": sum(row["micro_limit_m"] == rough for row in stress_rows),
        "near_connected_trials": sum(row["near_connected"] for row in stress_rows
                                     if row["micro_limit_m"] == rough),
        "baseline": path_stats(path, slope, support)}
        for rough, (_, path) in baselines.items()}
    inputs = [config_path, ROOT / config["v2_config"], ROOT / v2["dem"],
              ROOT / v2["crater_hazard"],
              *(ROOT / route_config[key] for key in
                ("probability", "deterministic_class", "gross_mask"))]
    (out / "run_manifest.json").write_text(json.dumps({
        "config": config, "bridge": bridge, "fixed_common_ahp_pixels": int(common.sum()),
        "fixed_quality_halo_pixels": int(fixed_bad.sum()),
        "summary": summary,
        "input_sha256": {str(path.relative_to(ROOT)): _hash(path) for path in inputs},
        "interpretation": "Discrete deterministic position stress, not a route-success probability"
    }, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path,
                        default=ROOT / "configs/geometry_rover_v2_sensitivity.json")
    args = parser.parse_args()
    print(run(args.config.resolve()))
