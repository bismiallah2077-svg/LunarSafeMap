#!/usr/bin/env python3
"""Write auditable diagnostics for a completed LOLA orbit-holdout experiment."""

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

from geometry_experiment import lola_residual_scores


def _sample_key(row):
    return (row["orbit_id"].strip(), row["product_id"].strip(),
            row["acquisition_utc"].strip(), float(row["longitude_deg"]),
            float(row["latitude_deg"]))


def compare_alignment_models(models):
    indexed = {
        name: {
            _sample_key(row): row for row in rows
            if row["stage"].strip() == "aligned"
        }
        for name, rows in models.items()
    }
    common = set.intersection(*(set(rows) for rows in indexed.values()))
    if not common:
        raise ValueError("Alignment models have no common LOLA check points")
    result = []
    for name, rows in indexed.items():
        residuals = np.array([
            float(rows[key]["dem_height_m"]) - float(rows[key]["lola_height_m"])
            for key in sorted(common)
        ])
        median = float(np.median(residuals))
        result.append({
            "model": name,
            "n": len(residuals),
            "mean": float(residuals.mean()),
            "median": median,
            "rmse": float(np.sqrt(np.mean(residuals ** 2))),
            "nmad": float(1.4826 * np.median(np.abs(residuals - median))),
        })
    return result


def nuth_kaab_fit(rows, stage="aligned"):
    selected = [row for row in rows if row["stage"].strip() == stage]
    if len(selected) < 4:
        raise ValueError("Nuth-Kaab fit requires at least four samples")
    slope = np.radians([float(row["slope_deg"]) for row in selected])
    aspect = np.radians([float(row["aspect_deg"]) for row in selected])
    residual = np.array([
        float(row["dem_height_m"]) - float(row["lola_height_m"])
        for row in selected
    ])
    design = np.column_stack((
        np.ones(len(selected)),
        np.tan(slope) * np.cos(aspect),
        np.tan(slope) * np.sin(aspect),
    ))
    active = np.ones(len(selected), dtype=bool)
    for _ in range(10):
        coefficients = np.linalg.lstsq(design[active], residual[active], rcond=None)[0]
        errors = residual - design @ coefficients
        median = np.median(errors[active])
        nmad = 1.4826 * np.median(np.abs(errors[active] - median))
        if nmad == 0:
            break
        updated = np.abs(errors - median) <= 3 * nmad
        if np.array_equal(updated, active):
            break
        if updated.sum() < 4:
            raise ValueError("Robust Nuth-Kaab filtering retained too few samples")
        active = updated
    fitted = design[active] @ coefficients
    observed = residual[active]
    errors = observed - fitted
    total = np.sum((observed - observed.mean()) ** 2)
    north = float(coefficients[1])
    east = float(coefficients[2])
    return {
        "stage": stage,
        "n_total": len(selected),
        "n_used": int(active.sum()),
        "vertical_bias_m": float(coefficients[0]),
        "north_component_m": north,
        "east_component_m": east,
        "horizontal_magnitude_m": math.hypot(north, east),
        "azimuth_clockwise_from_north_deg": math.degrees(math.atan2(east, north)) % 360,
        "residual_rmse_m": float(np.sqrt(np.mean(errors ** 2))),
        "residual_nmad_m": float(1.4826 * np.median(np.abs(errors - np.median(errors)))),
        "r_squared": float(1 - np.sum(errors ** 2) / total) if total else 1.0,
    }


def orbit_longitude_bias(provenance_rows, sample_rows, check_orbits):
    result = []
    for orbit in map(str, check_orbits):
        candidates = [
            row for row in provenance_rows
            if row["partition"].strip() == "check" and row["orbit_id"].strip() == orbit
        ]
        used = [
            row for row in sample_rows
            if row["stage"].strip() == "aligned" and row["orbit_id"].strip() == orbit
        ]
        if not candidates or not used:
            raise ValueError(f"Orbit {orbit} lacks candidate or sampled observations")
        residuals = [
            float(row["dem_height_m"]) - float(row["lola_height_m"])
            for row in used
        ]
        result.append({
            "orbit_id": orbit,
            "candidate_n": len(candidates),
            "candidate_mean_longitude_deg": sum(
                float(row["longitude_deg"]) for row in candidates
            ) / len(candidates),
            "used_n": len(used),
            "used_mean_longitude_deg": sum(
                float(row["longitude_deg"]) for row in used
            ) / len(used),
            "aligned_mean_bias_m": sum(residuals) / len(residuals),
            "aligned_rmse_m": math.sqrt(sum(value * value for value in residuals) / len(residuals)),
        })
    return sorted(result, key=lambda row: row["candidate_mean_longitude_deg"])


def control_error_diagnostics(errors):
    values = np.asarray(errors, dtype=float)
    if not len(values) or not np.isfinite(values).all():
        raise ValueError("Control errors must be finite and nonempty")
    within_20 = values[values <= 20]
    return {
        "n": len(values),
        "rmse_m": float(np.sqrt(np.mean(values ** 2))),
        "median_m": float(np.median(values)),
        "p95_m": float(np.percentile(values, 95)),
        "p99_m": float(np.percentile(values, 99)),
        "over_20m_n": int((values > 20).sum()),
        "over_50m_n": int((values > 50).sum()),
        "within_20m_rmse_m": float(np.sqrt(np.mean(within_20 ** 2))),
    }


def signed_residual_diagnostics(rows, stage="aligned"):
    values = np.array([
        float(row["dem_height_m"]) - float(row["lola_height_m"])
        for row in rows if row["stage"].strip() == stage
    ])
    if not len(values) or not np.isfinite(values).all():
        raise ValueError("Check residuals must be finite and nonempty")
    median = float(np.median(values))
    within_20 = values[np.abs(values) <= 20]
    return {
        "stage": stage,
        "n": len(values),
        "mean_m": float(values.mean()),
        "median_m": median,
        "rmse_m": float(np.sqrt(np.mean(values ** 2))),
        "nmad_m": float(1.4826 * np.median(np.abs(values - median))),
        "abs_over_20m_n": int((np.abs(values) > 20).sum()),
        "abs_over_50m_n": int((np.abs(values) > 50).sum()),
        "abs_over_100m_n": int((np.abs(values) > 100).sum()),
        "within_20m_n": len(within_20),
        "within_20m_rmse_m": float(np.sqrt(np.mean(within_20 ** 2))),
    }


def write_csv(path, rows):
    rows = list(rows)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("experiment_dir", type=Path)
    parser.add_argument("--comparison-config", type=Path)
    args = parser.parse_args()
    config = json.loads(args.config.read_text(encoding="utf-8-sig"))
    with Path(config["lola_check_samples"]).open(newline="", encoding="utf-8-sig") as stream:
        samples = list(csv.DictReader(stream))
    provenance_path = Path(config["lola_control_points"]).parent / "lola_observation_provenance.csv"
    with provenance_path.open(newline="", encoding="utf-8-sig") as stream:
        provenance = list(csv.DictReader(stream))
    metrics = lola_residual_scores(
        samples, config["control_orbits"], config["check_orbits"]
    )
    write_csv(args.experiment_dir / "metrics.csv", metrics)
    orbit_rows = orbit_longitude_bias(provenance, samples, config["check_orbits"])
    write_csv(args.experiment_dir / "orbit_longitude_bias.csv", orbit_rows)
    errors = np.loadtxt(
        args.experiment_dir / "control" / "run-end_errors.csv",
        delimiter=",", comments="#", usecols=(-1,), ndmin=1,
    )
    diagnostics = {
        "nuth_kaab": nuth_kaab_fit(samples, "aligned"),
        "control_end_errors": control_error_diagnostics(errors),
        "check_residuals": signed_residual_diagnostics(samples, "aligned"),
    }
    (args.experiment_dir / "diagnostics.json").write_text(
        json.dumps(diagnostics, indent=2), encoding="utf-8"
    )
    if args.comparison_config:
        other_config = json.loads(
            args.comparison_config.read_text(encoding="utf-8-sig")
        )
        with Path(other_config["lola_check_samples"]).open(
            newline="", encoding="utf-8-sig"
        ) as stream:
            other_samples = list(csv.DictReader(stream))
        current_name = ("translation_only" if config.get("compute_translation_only")
                        else "rigid_6dof")
        other_name = ("translation_only"
                      if other_config.get("compute_translation_only") else "rigid_6dof")
        comparison = compare_alignment_models({
            current_name: samples,
            other_name: other_samples,
        })
        write_csv(args.experiment_dir / "alignment_model_comparison.csv", comparison)


if __name__ == "__main__":
    main()
