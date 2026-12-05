"""Verify A/B/C safety outputs and summarize the completed comparison."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
import rasterio as rio


def read_grid(path):
    with rio.open(path) as ds:
        return ds.read(1), (ds.crs, ds.transform, ds.shape), ds.nodata


def verify(root):
    summary = {}
    for scale in (20, 60):
        support = f"support_{scale}m"
        classes = {}
        grid = None
        for branch in "ABC":
            labels, current, _ = read_grid(root / branch / support / "deterministic_class.tif")
            if grid is None:
                grid = current
            if grid != current or not np.isin(labels, [0, 1, 2, 3]).all():
                raise ValueError(f"Unexpected class values or grid for {branch} {scale} m")
            classes[branch] = labels
        prob, current, nodata = read_grid(root / "C" / support / "prob_safe_core.tif")
        safe_valid = classes["C"] > 0
        valid_prob = np.isfinite(prob) & (prob != nodata)
        if (current != grid or not safe_valid.any() or not np.array_equal(valid_prob, safe_valid)
                or np.any((prob[valid_prob] < 0) | (prob[valid_prob] > 1))):
            raise ValueError(f"Invalid probability domain or values at {scale} m")
        risk, current, _ = read_grid(root / "C" / support / "potential_false_safe_class.tif")
        if current != grid:
            raise ValueError(f"Risk grid differs at {scale} m")
        with (root / "C" / support / "summary.csv").open() as stream:
            probability_summary = next(csv.DictReader(stream))
        domains = {}
        for domain in ("full", "gross_excluded"):
            compare = root / f"compare_{scale}m_{domain}/comparison_summary.json"
            result = json.loads(compare.read_text())
            size = result["common_valid_pixels"]
            if size <= 0 or any(np.asarray(m).sum() != size for m in result["transitions"].values()):
                raise ValueError(f"Invalid transitions denominator: {scale} m/{domain}")
            domains[domain] = {
                "common_valid_pixels": size,
                "safe_area_km2": {r["branch_id"]: r["common_safe_area_km2"]
                                 for r in result["coverage"]},
                "changed_pixels": {k: int(size - np.trace(m))
                                   for k, m in result["transitions"].items()},
            }
        if domains["gross_excluded"]["common_valid_pixels"] > domains["full"]["common_valid_pixels"]:
            raise ValueError("Gross-excluded domain exceeds the full common domain")
        c_safe = classes["C"] == 1
        unique, counts = np.unique(risk[c_safe], return_counts=True)
        summary[support] = {
            "domains": domains, "c_valid_probability_pixels": int(valid_prob.sum()),
            "c_deterministic_safe_pixels": int(c_safe.sum()),
            "c_safe_probability_below_0_95_pixels": int((c_safe & (prob < 0.95)).sum()),
            "risk_codes_among_deterministic_safe": dict(zip(map(int, unique), map(int, counts))),
            "monte_carlo": {key: value for key, value in probability_summary.items()
                            if "batch_" in key or key == "converged"},
        }
    summary["status"] = "verified"
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    args = parser.parse_args()
    result = json.dumps(verify(args.results), indent=2, ensure_ascii=False) + "\n"
    (args.results / "verified_summary.json").write_text(result)
    print(result)
