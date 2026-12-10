#!/usr/bin/env python3
"""Compare C-DEM geometry and AHP-parameter sensitivity on one 20 m domain."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import rasterio

from geometry_safety_model import (SafetyParameters, aggregate_dem,
                                   classify_safety, safety_score, terrain_metrics)
from geometry_safety_propagation import _read_raster, _resample_to_grid, _write_float
from week8_montecarlo import (AHP_WEIGHTS, ROUGH_DANGER, ROUGH_SAFE,
                              SLOPE_DANGER, SLOPE_SAFE, sample_weights)

ROOT = Path(__file__).resolve().parents[1]


def file_hash(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def compare(config_path: Path, draws: int, seed: int, out: Path) -> dict:
    if draws < 1:
        raise ValueError("draws must be positive")
    config = json.loads(config_path.read_text())
    route = json.loads((ROOT / config["route_config"]).read_text())
    p, p_valid, grid = _read_raster(ROOT / route["probability"])
    classes, _, class_grid = _read_raster(ROOT / route["deterministic_class"])
    gross, _, gross_grid = _read_raster(ROOT / route["gross_mask"])
    if any((item["transform"], item["crs"], item["height"], item["width"]) !=
           (grid["transform"], grid["crs"], grid["height"], grid["width"])
           for item in (class_grid, gross_grid)):
        raise ValueError("C probability, class and gross masks have different grids")
    native, native_good, native_grid = _read_raster(ROOT / config["dem"])
    elevation, valid, support = aggregate_dem(
        native, native_good, abs(native_grid["transform"].a), config["support_m"])
    if (elevation.shape != p.shape or support != config["support_m"] or
        native_grid["transform"] * rasterio.Affine.scale(
            int(round(support / abs(native_grid["transform"].a)))) != grid["transform"]):
        raise ValueError("aggregated DEM differs from formal C grid")
    crater = _resample_to_grid(ROOT / config["crater_hazard"], p.shape,
                               grid["transform"], grid["crs"])
    slope, roughness, terrain_good = terrain_metrics(
        elevation, valid & np.isfinite(crater), support, config["roughness_window_m"])
    fixed = SafetyParameters()
    baseline = classify_safety(
        safety_score(slope, roughness, crater, terrain_good, fixed), fixed.class_edges)
    common = (p_valid & np.isfinite(p) & terrain_good & (gross == 0) &
              (classes > 0) & np.isfinite(crater))
    mismatch = int(np.count_nonzero(common & (baseline != classes)))
    if mismatch:
        raise ValueError(f"fixed C safety class does not reproduce: {mismatch} cells")
    rng = np.random.default_rng(seed)
    safe_count = np.zeros(p.shape, dtype=np.uint16 if draws <= 65535 else np.uint32)
    for _ in range(draws):
        parameters = SafetyParameters(
            weights=tuple(sample_weights(rng, AHP_WEIGHTS, "dirichlet", concentration=15)),
            slope_limits_deg=(float(rng.choice(SLOPE_SAFE)), float(rng.choice(SLOPE_DANGER))),
            roughness_limits_m=(float(rng.choice(ROUGH_SAFE)), float(rng.choice(ROUGH_DANGER))),
        )
        score = safety_score(slope, roughness, crater, common, parameters)
        safe_count += (score < parameters.class_edges[0]) & common
    p_ahp = safe_count.astype(np.float32) / draws
    p_geometry = np.clip(p, 0, 1)
    baseline_safe = classes == 1
    geom_flip = np.where(baseline_safe, 1 - p_geometry, p_geometry)
    ahp_flip = np.where(baseline_safe, 1 - p_ahp, p_ahp)
    delta = ahp_flip - geom_flip
    domain = common
    summary = {
        "domain": "C branch 20 m; same DEM, fixed crater hazard and class edge; gross mask excluded",
        "common_pixels": int(domain.sum()), "pixel_area_m2": support**2,
        "fixed_class_mismatch_pixels": mismatch, "draws": draws, "seed": seed,
        "ahp_prior": "Week 8 Dirichlet weights concentration 15; discrete slope and roughness thresholds; crater catalogue and buffer fixed",
        "mean_geometry_flip_probability": float(geom_flip[domain].mean()),
        "mean_ahp_flip_probability": float(ahp_flip[domain].mean()),
        "mean_flip_probability_difference_ahp_minus_geometry": float(delta[domain].mean()),
        "geometry_transition_fraction_05_to_95": float(np.mean(
            (p_geometry[domain] > .05) & (p_geometry[domain] < .95))),
        "ahp_transition_fraction_05_to_95": float(np.mean(
            (p_ahp[domain] > .05) & (p_ahp[domain] < .95))),
        "ahp_flip_exceeds_geometry_by_0p1_fraction": float(np.mean(delta[domain] > .1)),
        "geometry_flip_exceeds_ahp_by_0p1_fraction": float(np.mean(delta[domain] < -.1)),
        "input_sha256": {str(path.relative_to(ROOT)): file_hash(path) for path in (
            config_path, ROOT / config["dem"], ROOT / config["crater_hazard"],
            *(ROOT / route[name] for name in
              ("probability", "deterministic_class", "gross_mask")))},
    }
    out.mkdir(parents=True, exist_ok=True)
    _write_float(out / "p_safe_ahp_parameter_20m.tif", np.where(domain, p_ahp, np.nan),
                 grid["transform"], grid["crs"])
    _write_float(out / "flip_difference_ahp_minus_geometry_20m.tif",
                 np.where(domain, delta, np.nan), grid["transform"], grid["crs"])
    with (out / "summary.json").open("w") as stream:
        json.dump(summary, stream, indent=2)
        stream.write("\n")
    with (out / "metrics.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("metric", "value"))
        writer.writerows((key, value) for key, value in summary.items()
                         if key != "input_sha256")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path,
                        default=ROOT / "configs/geometry_rover_v2.json")
    parser.add_argument("--draws", type=int, default=500)
    parser.add_argument("--seed", type=int, default=20261210)
    parser.add_argument("--output", type=Path,
                        default=ROOT / "outputs/geometry/geometry_ahp_uncertainty_20261210")
    args = parser.parse_args()
    print(json.dumps(compare(args.config.resolve(), args.draws, args.seed,
                             args.output.resolve()), indent=2))
