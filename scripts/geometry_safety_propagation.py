#!/usr/bin/env python3
"""Run one auditable DEM-geometry-to-safety propagation experiment."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
import warnings
from pathlib import Path
from typing import Any, Mapping

import numpy as np
import rasterio
import scipy
from affine import Affine
from rasterio.warp import Resampling, reproject

from geometry_safety_model import (
    SafetyParameters,
    aggregate_dem,
    calibrate_oof_residuals,
    classify_safety,
    classify_coverage_loss,
    hazard_exceedance_summary,
    potential_false_safe_classes,
    run_core_monte_carlo,
    safety_score,
    shift_and_aggregate_dem,
    terrain_metrics,
)


REPO = Path(__file__).resolve().parents[1]
FLOAT_NODATA = -9999.0


def load_config(path: Path) -> dict:
    with Path(path).open(encoding="utf-8") as stream:
        config = json.load(stream)
    if not isinstance(config, dict):
        raise ValueError("configuration root must be a JSON object")
    return config


def validate_config(config: Mapping[str, Any]) -> None:
    required = (
        "branch_id",
        "preliminary",
        "dem_path",
        "crater_hazard_path",
        "oof_samples_csv",
        "output_dir",
        "supports_m",
        "draws",
        "seed",
    )
    missing = [key for key in required if key not in config]
    if missing:
        raise ValueError("missing configuration keys: " + ", ".join(missing))
    preliminary = config["preliminary"]
    if not isinstance(preliminary, bool):
        raise ValueError("preliminary must be true or false")
    branch = str(config["branch_id"])
    if preliminary and branch != "P_current_nac":
        raise ValueError("preliminary runs must use branch_id P_current_nac")
    if not preliminary and branch not in {"A", "B", "C"}:
        raise ValueError("formal branch_id must be A, B, or C")
    if not preliminary and branch != "C":
        raise ValueError(
            "formal probability propagation is registered for branch C only; "
            "branches A and B enter the deterministic transition comparison"
        )
    supports = config["supports_m"]
    if not isinstance(supports, list) or not supports:
        raise ValueError("supports_m must be a non-empty list")
    if any(not np.isfinite(float(value)) or float(value) <= 0 for value in supports):
        raise ValueError("support scales must be finite and positive")
    if int(config["draws"]) < 1:
        raise ValueError("draws must be at least one")
    if not preliminary and int(config["draws"]) < 500:
        raise ValueError("formal branch C probability propagation requires at least 500 draws")


def _resolve(path: str | Path) -> Path:
    value = Path(path).expanduser()
    return value if value.is_absolute() else REPO / value


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _read_raster(path: Path) -> tuple[np.ndarray, np.ndarray, dict]:
    with rasterio.open(path) as dataset:
        # Rasterio 1.4 with NumPy 2.5 emits a compatibility deprecation from
        # inside its read buffer; constrain the suppression to that call.
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", DeprecationWarning)
            data = dataset.read(1, out_dtype="float64")
        valid = np.isfinite(data)
        if dataset.nodata is not None:
            valid &= data != dataset.nodata
        profile = {
            "crs": dataset.crs,
            "transform": dataset.transform,
            "width": dataset.width,
            "height": dataset.height,
            "nodata": dataset.nodata,
        }
    return data, valid, profile


def _resample_to_grid(
    path: Path,
    shape: tuple[int, int],
    transform: Affine,
    crs,
    *,
    binary: bool = False,
) -> np.ndarray:
    with rasterio.open(path) as source:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", DeprecationWarning)
            source_data = source.read(1)
        destination = np.full(shape, 0.0 if binary else np.nan, dtype="float32")
        reproject(
            source=source_data,
            destination=destination,
            src_transform=source.transform,
            src_crs=source.crs,
            src_nodata=source.nodata,
            dst_transform=transform,
            dst_crs=crs,
            dst_nodata=0 if binary else np.nan,
            resampling=Resampling.nearest,
        )
    if binary:
        return destination > 0.5
    return destination.astype("float64")


def _write_float(path: Path, array: np.ndarray, transform: Affine, crs) -> None:
    values = np.asarray(array, dtype="float32")
    profile = {
        "driver": "GTiff",
        "height": values.shape[0],
        "width": values.shape[1],
        "count": 1,
        "dtype": "float32",
        "crs": crs,
        "transform": transform,
        "nodata": FLOAT_NODATA,
        "compress": "deflate",
        "predictor": 3,
    }
    with rasterio.open(path, "w", **profile) as dataset:
        dataset.write(np.where(np.isfinite(values), values, FLOAT_NODATA), 1)


def _write_byte(
    path: Path,
    array: np.ndarray,
    transform: Affine,
    crs,
    *,
    nodata: int,
) -> None:
    values = np.asarray(array, dtype="uint8")
    profile = {
        "driver": "GTiff",
        "height": values.shape[0],
        "width": values.shape[1],
        "count": 1,
        "dtype": "uint8",
        "crs": crs,
        "transform": transform,
        "nodata": nodata,
        "compress": "deflate",
    }
    with rasterio.open(path, "w", **profile) as dataset:
        dataset.write(values, 1)


def _parameters(config: Mapping[str, Any]) -> SafetyParameters:
    raw = config.get("safety_parameters", {})
    return SafetyParameters(
        weights=tuple(float(value) for value in raw.get("weights", (0.5499, 0.2098, 0.2402))),
        slope_limits_deg=tuple(float(value) for value in raw.get("slope_limits_deg", (5.0, 15.0))),
        roughness_limits_m=tuple(float(value) for value in raw.get("roughness_limits_m", (1.0, 5.0))),
        class_edges=tuple(float(value) for value in raw.get("class_edges", (0.33, 0.66))),
        roughness_window_m=float(raw.get("roughness_window_m", 180.0)),
    )


def _horizontal_stress(
    native_elevation: np.ndarray,
    native_valid: np.ndarray,
    native_pixel_m: float,
    support_m: float,
    crater_hazard: np.ndarray,
    parameters: SafetyParameters,
    deterministic_class: np.ndarray,
    magnitudes_m: list[float],
    azimuths_deg: list[float],
) -> tuple[np.ndarray, np.ndarray, list[dict[str, float | int]]]:
    flips = np.zeros(deterministic_class.shape, dtype="uint16")
    tested = np.zeros(deterministic_class.shape, dtype="uint16")
    rows: list[dict[str, float | int]] = []
    for magnitude in magnitudes_m:
        if magnitude <= 0:
            continue
        magnitude_flips = np.zeros(deterministic_class.shape, dtype="uint16")
        magnitude_tested = np.zeros(deterministic_class.shape, dtype="uint16")
        for azimuth in azimuths_deg:
            radians = math.radians(azimuth)
            dx = magnitude * math.sin(radians)
            dy = magnitude * math.cos(radians)
            moved, moved_valid, effective_pixel_m = shift_and_aggregate_dem(
                native_elevation,
                native_valid,
                native_pixel_m,
                support_m,
                dx,
                dy,
            )
            slope, roughness, good = terrain_metrics(
                moved, moved_valid, effective_pixel_m, parameters.roughness_window_m
            )
            good &= np.isfinite(crater_hazard)
            score = safety_score(slope, roughness, crater_hazard, good, parameters)
            classes = classify_safety(score, parameters.class_edges)
            comparable = good & (deterministic_class > 0)
            flip = comparable & (deterministic_class == 1) & (classes != 1)
            magnitude_flips += flip.astype("uint16")
            magnitude_tested += comparable.astype("uint16")
        flips += magnitude_flips
        tested += magnitude_tested
        comparable_tests = int(magnitude_tested.sum())
        rows.append({
            "magnitude_m": float(magnitude),
            "azimuth_count": len(azimuths_deg),
            "comparable_tests": comparable_tests,
            "safe_to_unsafe_flips": int(magnitude_flips.sum()),
            "flip_fraction": float(magnitude_flips.sum() / max(comparable_tests, 1)),
            "flip_any_pixels": int((magnitude_flips > 0).sum()),
        })
    fraction = np.divide(
        flips,
        tested,
        out=np.full(deterministic_class.shape, np.nan, dtype="float64"),
        where=tested > 0,
    )
    return flips > 0, fraction, rows


def run_branch(config_path: Path) -> dict:
    config_path = Path(config_path).resolve()
    config = load_config(config_path)
    validate_config(config)
    dem_path = _resolve(config["dem_path"])
    crater_path = _resolve(config["crater_hazard_path"])
    oof_path = _resolve(config["oof_samples_csv"])
    output_dir = _resolve(config["output_dir"])
    for path in (dem_path, crater_path, oof_path):
        if not path.is_file():
            raise FileNotFoundError(path)
    output_dir.mkdir(parents=True, exist_ok=True)

    elevation, native_valid, dem_profile = _read_raster(dem_path)
    if dem_profile["crs"] is None or not dem_profile["crs"].is_projected:
        raise ValueError("the experiment DEM must use an explicit projected metre grid")
    transform = dem_profile["transform"]
    native_pixel_m = abs(float(transform.a))
    if not np.isclose(abs(float(transform.e)), native_pixel_m, rtol=1e-6):
        raise ValueError("the experiment DEM must use square pixels")
    with oof_path.open(newline="", encoding="utf-8-sig") as stream:
        calibration = calibrate_oof_residuals(
            csv.DictReader(stream), float(config.get("target_nmad_m", 2.696))
        )
    parameters = _parameters(config)
    summaries = []
    output_paths: list[Path] = []
    support_results: dict[str, dict] = {}
    for support in (float(value) for value in config["supports_m"]):
        aggregated, aggregated_valid, effective_pixel_m = aggregate_dem(
            elevation, native_valid, native_pixel_m, support
        )
        dem_footprint_valid = aggregated_valid.copy()
        factor = int(round(effective_pixel_m / native_pixel_m))
        result_transform = transform * Affine.scale(factor, factor)
        crater = _resample_to_grid(
            crater_path, aggregated.shape, result_transform, dem_profile["crs"]
        )
        aggregated_valid &= np.isfinite(crater)
        result = run_core_monte_carlo(
            aggregated,
            aggregated_valid,
            effective_pixel_m,
            crater,
            calibration,
            parameters,
            int(config["draws"]),
            int(config["seed"]),
        )
        false_safe = potential_false_safe_classes(
            result.deterministic_class, result.probability_safe, result.valid_mask
        )
        flip_any, flip_fraction, stress_rows = _horizontal_stress(
            elevation,
            native_valid,
            native_pixel_m,
            support,
            crater,
            parameters,
            result.deterministic_class,
            [float(value) for value in config.get("horizontal_shift_magnitudes", (0, 2.0, 4.3, 11.0))],
            [float(value) for value in config.get("horizontal_azimuths_deg", range(0, 360, 45))],
        )
        slope, roughness, terrain_good = terrain_metrics(
            aggregated,
            aggregated_valid,
            effective_pixel_m,
            parameters.roughness_window_m,
        )
        steep_sensitivity = np.isfinite(slope) & (slope >= 45.0) & flip_any
        # The probability denominator requires both a valid aggregated DEM and
        # enough neighbouring elevations to compute slope/roughness.  Mark all
        # pixels excluded from that denominator, not only source NoData.
        coverage_loss = ~result.valid_mask
        coverage_reason, coverage_summary = classify_coverage_loss(
            dem_footprint_valid, result.valid_mask
        )
        gross_path = config.get("known_gross_error_mask_path")
        known_gross = (
            _resample_to_grid(
                _resolve(gross_path), aggregated.shape, result_transform, dem_profile["crs"], binary=True
            )
            if gross_path
            else np.zeros(aggregated.shape, dtype=bool)
        )

        scale_name = f"support_{int(round(effective_pixel_m))}m"
        scale_dir = output_dir / scale_name
        scale_dir.mkdir(parents=True, exist_ok=True)
        stress_path = scale_dir / "horizontal_stress_summary.csv"
        with stress_path.open("w", newline="", encoding="utf-8") as stream:
            fieldnames = list(stress_rows[0]) if stress_rows else [
                "magnitude_m",
                "azimuth_count",
                "comparable_tests",
                "safe_to_unsafe_flips",
                "flip_fraction",
                "flip_any_pixels",
            ]
            writer = csv.DictWriter(stream, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(stress_rows)
        output_paths.append(stress_path)
        products = {
            "deterministic_score.tif": (result.deterministic_score, "float"),
            "deterministic_class.tif": (result.deterministic_class, "class"),
            "prob_safe_core.tif": (result.probability_safe, "float"),
            "potential_false_safe_class.tif": (false_safe, "class"),
            "horizontal_flip_any.tif": (
                np.where(result.valid_mask, flip_any.astype("uint8"), 255),
                "mask",
            ),
            "horizontal_flip_fraction.tif": (flip_fraction, "float"),
            "known_gross_error_mask.tif": (known_gross, "mask"),
            "steep_geometry_sensitivity_mask.tif": (
                np.where(result.valid_mask, steep_sensitivity.astype("uint8"), 255),
                "mask",
            ),
            "coverage_loss_mask.tif": (coverage_loss, "mask"),
            "coverage_loss_reason.tif": (coverage_reason, "mask"),
        }
        for filename, (array, kind) in products.items():
            path = scale_dir / filename
            if kind == "float":
                _write_float(path, array, result_transform, dem_profile["crs"])
            elif kind == "class":
                _write_byte(path, array, result_transform, dem_profile["crs"], nodata=0)
            else:
                _write_byte(path, np.asarray(array, dtype="uint8"), result_transform, dem_profile["crs"], nodata=255)
            output_paths.append(path)

        valid_pixels = int(result.valid_mask.sum())
        deterministic_safe = int(((result.deterministic_class == 1) & result.valid_mask).sum())
        robust_safe = int(((false_safe == 4) & result.valid_mask).sum())
        potential_false_safe = int(((false_safe >= 1) & (false_safe <= 3)).sum())
        exceedance = hazard_exceedance_summary(
            slope, roughness, terrain_good & np.isfinite(crater), parameters
        )
        probability_p95_tolerance = float(
            config.get("convergence_probability_p95_tolerance", 0.05)
        )
        safe_fraction_tolerance = float(
            config.get("convergence_safe_fraction_tolerance", 0.005)
        )
        summary = {
            "branch_id": config["branch_id"],
            "preliminary": bool(config["preliminary"]),
            "requested_support_m": support,
            "effective_pixel_m": effective_pixel_m,
            "valid_pixels": valid_pixels,
            **coverage_summary,
            "deterministic_safe_pixels": deterministic_safe,
            "robust_safe_pixels": robust_safe,
            "potential_false_safe_pixels": potential_false_safe,
            "deterministic_safe_fraction": deterministic_safe / max(valid_pixels, 1),
            "robust_safe_fraction": robust_safe / max(valid_pixels, 1),
            "potential_false_safe_fraction": potential_false_safe / max(deterministic_safe, 1),
            "horizontal_flip_any_pixels": int(flip_any.sum()),
            "draws": int(config["draws"]),
            "seed": int(config["seed"]),
            **exceedance,
            "roughness_window_m": parameters.roughness_window_m,
            "batch_probability_diff_p95": result.batch_probability_diff_p95,
            "batch_probability_diff_p99": result.batch_probability_diff_p99,
            "batch_safe_fraction_difference": result.batch_safe_fraction_difference,
            "convergence_probability_p95_tolerance": probability_p95_tolerance,
            "convergence_safe_fraction_tolerance": safe_fraction_tolerance,
            "converged": bool(
                np.isfinite(result.batch_probability_diff_p95)
                and np.isfinite(result.batch_safe_fraction_difference)
                and result.batch_probability_diff_p95 <= probability_p95_tolerance
                and result.batch_safe_fraction_difference <= safe_fraction_tolerance
            ),
        }
        summary_path = scale_dir / "summary.csv"
        with summary_path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(summary))
            writer.writeheader()
            writer.writerow(summary)
        output_paths.append(summary_path)
        summaries.append(summary)
        support_results[scale_name] = summary

    inputs = {
        "config": config_path,
        "dem": dem_path,
        "crater_hazard": crater_path,
        "oof_samples": oof_path,
    }
    if config.get("known_gross_error_mask_path"):
        inputs["known_gross_error_mask"] = _resolve(config["known_gross_error_mask_path"])
    manifest = {
        "branch_id": config["branch_id"],
        "preliminary": bool(config["preliminary"]),
        "configuration": config,
        "inputs": {
            name: {"path": str(path), "sha256": _sha256(path)} for name, path in inputs.items()
        },
        "calibration": {
            "orbit_ids": list(calibration.orbit_ids),
            "orbit_medians_m": list(calibration.orbit_medians_m),
            "target_nmad_m": calibration.target_nmad_m,
            "correlation_length_m": calibration.correlation_length_m,
            "semivariogram_sill_m2": calibration.semivariogram_sill_m2,
            "total_points": calibration.total_points,
            "core_points": calibration.core_points,
            "lag_bin_count": calibration.lag_bin_count,
            "fit_rmse_m2": calibration.fit_rmse_m2,
        },
        "random": {"draws": int(config["draws"]), "seed": int(config["seed"])},
        "software": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "rasterio": rasterio.__version__,
            "scipy": scipy.__version__,
        },
        "outputs": {
            str(path.relative_to(output_dir)): _sha256(path) for path in sorted(output_paths)
        },
    }
    manifest_path = output_dir / "run_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    return {
        "branch_id": config["branch_id"],
        "preliminary": bool(config["preliminary"]),
        "output_dir": str(output_dir),
        "supports": support_results,
        "calibration": manifest["calibration"],
    }


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    args = parser.parse_args(argv)
    result = run_branch(args.config)
    print(json.dumps(result, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
