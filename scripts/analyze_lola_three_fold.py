#!/usr/bin/env python3
"""Aggregate three complete-orbit LOLA holdout folds into out-of-fold metrics."""

import argparse
import csv
import json
import math
import re
from collections import Counter
from pathlib import Path

import numpy as np


VECTOR = r"Vector3\(\s*([-+0-9.eE]+)\s*,\s*([-+0-9.eE]+)\s*,\s*([-+0-9.eE]+)\s*\)"


def validate_three_fold_design(folds):
    if len(folds) != 3:
        raise ValueError("Exactly three folds are required")
    universes = []
    check_counts = Counter()
    fold_ids = set()
    for fold in folds:
        fold_id = str(fold["fold_id"])
        if not fold_id or fold_id in fold_ids:
            raise ValueError("Fold IDs must be unique and nonempty")
        fold_ids.add(fold_id)
        control = {str(value) for value in fold["control_orbits"]}
        check = {str(value) for value in fold["check_orbits"]}
        if len(control) != 8 or len(check) != 4 or control & check:
            raise ValueError("Every fold must contain 8 disjoint control and 4 check orbits")
        universes.append(control | check)
        check_counts.update(check)
    if any(universe != universes[0] for universe in universes[1:]):
        raise ValueError("All folds must use the same 12-orbit universe")
    if set(check_counts) != universes[0] or any(value != 1 for value in check_counts.values()):
        raise ValueError("Every orbit must appear in the check set exactly once")
    return universes[0]


def parse_control_transform_log(text):
    translation = re.search(
        r"Translation vector \(North-East-Down, meters\):\s*" + VECTOR, text
    )
    euler = re.search(
        r"Euler angles \(North-East-Down, degrees\):\s*" + VECTOR, text
    )
    if not translation or not euler:
        raise ValueError("ASP log lacks control NED translation or Euler angles")
    north, east, down = map(float, translation.groups())
    roll_north, pitch_east, yaw_down = map(float, euler.groups())
    displacement = re.search(r"Maximum displacement[^\n]*?:\s*([-+0-9.eE]+)\s*m", text)
    return {
        "translation_north_m": north,
        "translation_east_m": east,
        "translation_down_m": down,
        "pitch_east_deg": pitch_east,
        "roll_north_deg": roll_north,
        "yaw_down_deg": yaw_down,
        "maximum_displacement_m": (
            float(displacement.group(1)) if displacement else math.nan
        ),
    }


def robust_residual_metrics(values):
    data = np.asarray(values, dtype=float)
    if not len(data) or not np.isfinite(data).all():
        raise ValueError("Residuals must be finite and nonempty")
    median = float(np.median(data))
    return {
        "n": len(data),
        "mean_m": float(data.mean()),
        "median_m": median,
        "rmse_m": float(np.sqrt(np.mean(data ** 2))),
        "nmad_m": float(1.4826 * np.median(np.abs(data - median))),
        "p95_abs_m": float(np.percentile(np.abs(data), 95)),
        "abs_over_20m_n": int((np.abs(data) > 20).sum()),
        "abs_over_50m_n": int((np.abs(data) > 50).sum()),
        "abs_over_100m_n": int((np.abs(data) > 100).sum()),
    }


def sample_key(row):
    return (row["orbit_id"], row["product_id"], row["acquisition_utc"],
            row["longitude_deg"], row["latitude_deg"])


def companion_path(samples_path, kind):
    path = Path(samples_path)
    if "_samples" not in path.stem:
        raise ValueError("Sample path must contain '_samples'")
    return path.with_name(path.stem.replace("_samples", f"_{kind}", 1) + path.suffix)


def write_csv(path, rows):
    rows = list(rows)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def residuals(rows):
    return [float(row["dem_height_m"]) - float(row["lola_height_m"]) for row in rows]


def orbit_spectrum_values(rows):
    x = np.array([float(row["candidate_mean_longitude_deg"]) for row in rows])
    y = np.array([float(row["mean_m"]) for row in rows])
    weights = np.sqrt([int(row["used_n"]) for row in rows])
    return x, y, weights


def plot_orbit_spectrum(rows, output):
    import matplotlib.pyplot as plt

    x, y, weights = orbit_spectrum_values(rows)
    coefficients = np.polyfit(x, y, 1, w=weights)
    fitted = np.polyval(coefficients, x)
    total = np.sum((y - y.mean()) ** 2)
    r_squared = float(1 - np.sum((y - fitted) ** 2) / total) if total else 1.0
    figure, axis = plt.subplots(figsize=(8, 5))
    axis.axhline(0, color="0.5", linewidth=1)
    axis.scatter(x, y, s=30 + np.sqrt([int(row["used_n"]) for row in rows]), zorder=3)
    order = np.argsort(x)
    axis.plot(x[order], fitted[order], color="tab:red",
              label=f"weighted linear fit, R²={r_squared:.3f}")
    for row, longitude, mean_bias in zip(rows, x, y, strict=True):
        axis.annotate(row["orbit_id"],
                      (longitude, mean_bias),
                      xytext=(3, 4), textcoords="offset points", fontsize=8)
    axis.set_xlabel("Candidate-orbit mean longitude (°E)")
    axis.set_ylabel("Out-of-fold mean NAC − LOLA residual (m)")
    axis.grid(alpha=0.25)
    axis.legend()
    figure.tight_layout()
    figure.savefig(output, dpi=180)
    plt.close(figure)
    return {"slope_m_per_degree": float(coefficients[0]),
            "intercept_m": float(coefficients[1]), "r_squared": r_squared}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    args = parser.parse_args()
    root = json.loads(args.config.read_text(encoding="utf-8-sig"))
    fold_specs = []
    loaded = []
    for spec in root["folds"]:
        config_path = Path(spec["config"])
        config = json.loads(config_path.read_text(encoding="utf-8-sig"))
        fold_specs.append({"fold_id": spec["fold_id"],
                           "control_orbits": config["control_orbits"],
                           "check_orbits": config["check_orbits"]})
        loaded.append((spec, config))
    universe = validate_three_fold_design(fold_specs)
    output_dir = Path(root["output_dir"])
    output_dir.mkdir(parents=True, exist_ok=False)

    transforms = []
    all_aligned = []
    all_raw = []
    coverage_total = Counter()
    candidate_longitudes = {}
    for spec, config in loaded:
        fold_id = str(spec["fold_id"])
        experiment_dir = Path(spec["experiment_dir"])
        parsed = parse_control_transform_log(
            (experiment_dir / "asp.log").read_text(encoding="utf-8", errors="replace")
        )
        transforms.append({"fold_id": fold_id, **parsed})
        samples_path = Path(config["lola_check_samples"])
        with samples_path.open(newline="", encoding="utf-8-sig") as stream:
            samples = list(csv.DictReader(stream))
        aligned = [row for row in samples if row["stage"] == "aligned"]
        raw = [row for row in samples if row["stage"] == "raw"]
        declared = {str(value) for value in config["check_orbits"]}
        if {row["orbit_id"] for row in aligned} != declared:
            raise ValueError(f"Fold {fold_id} sampled orbits differ from its check set")
        for row in aligned:
            all_aligned.append({"fold_id": fold_id, **row})
        for row in raw:
            all_raw.append({"fold_id": fold_id, **row})
        with companion_path(samples_path, "coverage_summary").open(
            newline="", encoding="utf-8-sig"
        ) as stream:
            for row in csv.DictReader(stream):
                coverage_total[row["category"]] += int(row["count"])
        provenance_path = samples_path.parent / "lola_observation_provenance.csv"
        with provenance_path.open(newline="", encoding="utf-8-sig") as stream:
            provenance = list(csv.DictReader(stream))
        for orbit in declared:
            values = [float(row["longitude_deg"]) for row in provenance
                      if row["partition"] == "check" and row["orbit_id"] == orbit]
            if not values:
                raise ValueError(f"Fold {fold_id} has no provenance for Orbit {orbit}")
            candidate_longitudes[orbit] = sum(values) / len(values)

    if len({sample_key(row) for row in all_aligned}) != len(all_aligned):
        raise ValueError("Out-of-fold samples contain duplicate observations")
    if {row["orbit_id"] for row in all_aligned} != universe:
        raise ValueError("Out-of-fold samples do not cover all 12 orbits")
    write_csv(output_dir / "oof_aligned_samples.csv", all_aligned)
    write_csv(output_dir / "transform_stability.csv", transforms)

    overall = [{"group": "all", **robust_residual_metrics(residuals(all_aligned))}]
    slope_rows = []
    for label, low, high in (("[0,5)", 0, 5), ("[5,15)", 5, 15),
                             ("[15,90]", 15, 90.000001)):
        selected = [row for row in all_aligned
                    if low <= float(row["slope_deg"]) < high]
        slope_rows.append({"slope_band_deg": label,
                           **robust_residual_metrics(residuals(selected))})
    write_csv(output_dir / "oof_robust_metrics.csv", overall)
    write_csv(output_dir / "oof_slope_metrics.csv", slope_rows)

    orbit_rows = []
    for orbit in sorted(universe, key=int):
        selected = [row for row in all_aligned if row["orbit_id"] == orbit]
        orbit_rows.append({
            "orbit_id": orbit,
            "fold_id": selected[0]["fold_id"],
            "candidate_mean_longitude_deg": candidate_longitudes[orbit],
            "used_mean_longitude_deg": sum(float(row["longitude_deg"])
                                             for row in selected) / len(selected),
            **{("used_n" if key == "n" else key): value
               for key, value in robust_residual_metrics(residuals(selected)).items()},
        })
    orbit_rows.sort(key=lambda row: row["candidate_mean_longitude_deg"])
    write_csv(output_dir / "orbit_oof_bias_longitude.csv", orbit_rows)
    fit = plot_orbit_spectrum(orbit_rows, output_dir / "orbit_oof_bias_vs_longitude.png")

    candidates = sum(coverage_total.values())
    internal = coverage_total["valid_both"] + coverage_total["inside_valid_envelope_nodata"]
    coverage_rows = [{
        "category": category,
        "count": coverage_total[category],
        "percent_of_candidates": 100 * coverage_total[category] / candidates,
    } for category in ("valid_both", "outside_valid_envelope",
                       "inside_valid_envelope_nodata")]
    write_csv(output_dir / "coverage_summary.csv", coverage_rows)

    parameter_names = [key for key in transforms[0] if key != "fold_id"]
    ranges = {
        key: max(float(row[key]) for row in transforms)
             - min(float(row[key]) for row in transforms)
        for key in parameter_names
    }
    (output_dir / "summary.json").write_text(json.dumps({
        "folds": 3,
        "orbit_universe": sorted(universe, key=int),
        "out_of_fold_points": len(all_aligned),
        "coverage_candidates": candidates,
        "internal_hole_rate_percent": (
            100 * coverage_total["inside_valid_envelope_nodata"] / internal
        ),
        "transform_parameter_ranges": ranges,
        "orbit_bias_longitude_fit": fit,
    }, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
