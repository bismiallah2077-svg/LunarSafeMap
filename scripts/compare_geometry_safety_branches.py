#!/usr/bin/env python3
"""Strict paired comparison for formal same-source A/B/C safety products."""
from __future__ import annotations

import argparse
import csv
import json
import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping

import numpy as np
import rasterio
from affine import Affine
from rasterio.crs import CRS
from rasterio.transform import rowcol
from rasterio.warp import transform as transform_coordinates


REPO = Path(__file__).resolve().parents[1]

@dataclass(frozen=True)
class BranchProducts:
    branch_id: str
    preliminary: bool
    support_m: float
    crs: object
    transform: Affine
    deterministic_class: np.ndarray
    probability_safe: np.ndarray | None
    valid_mask: np.ndarray
    directory: Path


@dataclass(frozen=True)
class GridDefinition:
    shape: tuple[int, int]
    crs: object
    transform: Affine
    support_m: float
    common_valid: np.ndarray


def _read_band(path: Path) -> tuple[np.ndarray, object, Affine, float | int | None]:
    with rasterio.open(path) as dataset:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", DeprecationWarning)
            array = dataset.read(1)
        return array, dataset.crs, dataset.transform, dataset.nodata


def _scale_name(support_m: float) -> str:
    rounded = round(support_m)
    if not np.isclose(support_m, rounded):
        raise ValueError("support scale must resolve to an integer-metre output directory")
    return f"support_{int(rounded)}m"


def _load_branch(directory: Path, expected_id: str, support_m: float) -> BranchProducts:
    manifest_path = directory / "run_manifest.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(manifest_path)
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    branch_id = str(manifest.get("branch_id", ""))
    if branch_id != expected_id:
        raise ValueError(f"branch directory {directory} declares {branch_id!r}, expected {expected_id}")
    scale_dir = directory / _scale_name(support_m)
    classes, class_crs, class_transform, class_nodata = _read_band(
        scale_dir / "deterministic_class.tif"
    )
    probability_path = scale_dir / "prob_safe_core.tif"
    probability = None
    if probability_path.is_file():
        raw_probability, probability_crs, probability_transform, probability_nodata = _read_band(
            probability_path
        )
        if class_crs != probability_crs or not class_transform.almost_equals(probability_transform):
            raise ValueError(f"branch {expected_id} class and probability grids differ")
        if classes.shape != raw_probability.shape:
            raise ValueError(f"branch {expected_id} class and probability shapes differ")
        probability = raw_probability.astype("float64")
        if probability_nodata is not None:
            probability[raw_probability == probability_nodata] = np.nan
    valid = np.isfinite(classes) & (classes >= 1) & (classes <= 3)
    if class_nodata is not None:
        valid &= classes != class_nodata
    return BranchProducts(
        branch_id=branch_id,
        preliminary=bool(manifest.get("preliminary", True)),
        support_m=float(support_m),
        crs=class_crs,
        transform=class_transform,
        deterministic_class=classes.astype("uint8"),
        probability_safe=probability,
        valid_mask=valid,
        directory=directory,
    )


def validate_branch_set(branches: Mapping[str, BranchProducts]) -> GridDefinition:
    """Require a complete formal A/B/C set on one identical grid."""
    if set(branches) != {"A", "B", "C"}:
        raise ValueError("formal comparison requires exactly branches A, B, and C")
    for name, product in branches.items():
        if product.branch_id != name:
            raise ValueError(f"branch mapping key {name} does not match product {product.branch_id}")
        if product.preliminary:
            raise ValueError(f"branch {name} is preliminary and cannot enter formal A/B/C comparison")
    reference = branches["A"]
    common = np.asarray(reference.valid_mask, dtype=bool).copy()
    for name in ("B", "C"):
        product = branches[name]
        if product.deterministic_class.shape != reference.deterministic_class.shape:
            raise ValueError(f"branch {name} grid shape differs from A")
        if product.crs != reference.crs:
            raise ValueError(f"branch {name} CRS differs from A grid")
        if not product.transform.almost_equals(reference.transform):
            raise ValueError(f"branch {name} transform differs from A grid")
        if not np.isclose(product.support_m, reference.support_m):
            raise ValueError(f"branch {name} support scale differs from A")
        if product.valid_mask.shape != reference.deterministic_class.shape:
            raise ValueError(f"branch {name} valid-mask shape differs from A grid")
        common &= product.valid_mask
    c_probability = branches["C"].probability_safe
    if c_probability is None:
        raise ValueError("branch C probability product is required for final risk reporting")
    if c_probability.shape != reference.deterministic_class.shape:
        raise ValueError("branch C probability grid shape differs from deterministic grid")
    return GridDefinition(
        shape=reference.deterministic_class.shape,
        crs=reference.crs,
        transform=reference.transform,
        support_m=reference.support_m,
        common_valid=common,
    )


def transition_matrix(
    source: np.ndarray,
    target: np.ndarray,
    common_valid: np.ndarray,
) -> np.ndarray:
    """Count 1=safe, 2=caution, 3=danger transitions on a common domain."""
    source = np.asarray(source)
    target = np.asarray(target)
    mask = np.array(common_valid, dtype=bool, copy=True)
    if not (source.shape == target.shape == mask.shape):
        raise ValueError("transition inputs must share one shape")
    mask &= (source >= 1) & (source <= 3) & (target >= 1) & (target <= 3)
    matrix = np.zeros((3, 3), dtype="int64")
    np.add.at(matrix, (source[mask].astype(int) - 1, target[mask].astype(int) - 1), 1)
    return matrix


def _write_float(path: Path, array: np.ndarray, grid: GridDefinition) -> None:
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        height=grid.shape[0],
        width=grid.shape[1],
        count=1,
        dtype="float32",
        crs=grid.crs,
        transform=grid.transform,
        nodata=-9999.0,
        compress="deflate",
        predictor=3,
    ) as dataset:
        dataset.write(np.where(np.isfinite(array), array, -9999.0).astype("float32"), 1)


def resolve_repository_path(
    value: str | Path, repository_root: Path = REPO
) -> Path:
    """Resolve config paths consistently from the LunarSafeMap repository."""
    path = Path(value).expanduser()
    return path.resolve() if path.is_absolute() else (repository_root / path).resolve()


def _candidate_site_statistics(
    candidate_path: Path,
    window_km: float,
    branches: Mapping[str, BranchProducts],
    grid: GridDefinition,
    report_uncovered: bool = False,
) -> list[dict]:
    if window_km <= 0:
        raise ValueError("candidate_window_km must be positive")
    with candidate_path.open(newline="", encoding="utf-8-sig") as stream:
        candidates = list(csv.DictReader(row for row in stream if not row.startswith("#")))
    window_pixels = max(1, int(round(window_km * 1000.0 / grid.support_m)))
    half_low = (window_pixels - 1) // 2
    half_high = window_pixels // 2
    records: list[dict] = []
    for index, candidate in enumerate(candidates, 1):
        label = (candidate.get("label") or candidate.get("name") or f"site-{index}").strip()
        if candidate.get("row") not in (None, "") and candidate.get("col") not in (None, ""):
            centre_row = int(candidate["row"])
            centre_col = int(candidate["col"])
        else:
            lon = float(candidate["lon"])
            lat = float(candidate["lat"])
            lunar_lonlat = CRS.from_string("+proj=longlat +R=1737400 +no_defs")
            xs, ys = transform_coordinates(lunar_lonlat, grid.crs, [lon], [lat])
            centre_row, centre_col = rowcol(grid.transform, xs[0], ys[0])
        row_start = max(0, centre_row - half_low)
        row_stop = min(grid.shape[0], centre_row + half_high + 1)
        col_start = max(0, centre_col - half_low)
        col_stop = min(grid.shape[1], centre_col + half_high + 1)
        outside = row_start >= row_stop or col_start >= col_stop
        if outside and not report_uncovered:
            raise ValueError(f"candidate {label} lies outside the comparison grid")
        if outside:
            row_start = row_stop = col_start = col_stop = 0
        common = grid.common_valid[row_start:row_stop, col_start:col_stop]
        for branch_id in "ABC":
            product = branches[branch_id]
            classes = product.deterministic_class[row_start:row_stop, col_start:col_stop]
            deterministic_safe = common & (classes == 1)
            safe_count = int(deterministic_safe.sum())
            probability = (
                product.probability_safe[row_start:row_stop, col_start:col_stop]
                if branch_id == "C" and product.probability_safe is not None
                else None
            )
            probability_usable = common & np.isfinite(probability) if probability is not None else None
            values = probability[probability_usable] if probability is not None else np.array([])
            false_safe = (
                deterministic_safe & np.isfinite(probability) & (probability < 0.95)
                if probability is not None
                else None
            )
            records.append({
                "label": label,
                "branch_id": branch_id,
                "row": int(centre_row),
                "col": int(centre_col),
                "window_km": float(window_km),
                "valid_pixels": int(common.sum()),
                "deterministic_safe_fraction": (
                    round(safe_count / int(common.sum()), 6)
                    if common.any() else (float("nan") if report_uncovered else 0.0)
                ),
                "mean_probability": round(float(np.mean(values)), 6) if values.size else float("nan"),
                "p05_probability": round(float(np.percentile(values, 5)), 6) if values.size else float("nan"),
                "potential_false_safe_fraction": (
                    round(int(false_safe.sum()) / safe_count, 6)
                    if false_safe is not None and safe_count
                    else float("nan")
                ),
            })
    for branch_id in "ABC":
        branch_records = [row for row in records if row["branch_id"] == branch_id]
        ranked = sorted(
            [row for row in branch_records if row["valid_pixels"] or not report_uncovered],
            key=lambda row: (-row["deterministic_safe_fraction"], row["label"]),
        )
        for rank, row in enumerate(ranked, 1):
            row["rank"] = rank
        for row in branch_records:
            row.setdefault("rank", None)
    rank_a = {row["label"]: row["rank"] for row in records if row["branch_id"] == "A"}
    for row in records:
        baseline = rank_a.get(row["label"])
        row["rank_change_from_A"] = (
            row["rank"] - baseline if row["rank"] is not None and baseline is not None else None
        )
    return records


def compare_branches(config_path: Path) -> dict:
    config_path = Path(config_path).resolve()
    config = json.loads(config_path.read_text(encoding="utf-8"))
    branch_paths = config.get("branches", {})
    if set(branch_paths) != {"A", "B", "C"}:
        raise ValueError("comparison config requires exactly branch directories A, B, and C")
    support_m = float(config["support_m"])
    branches = {
        name: _load_branch(resolve_repository_path(path), name, support_m)
        for name, path in branch_paths.items()
    }
    grid = validate_branch_set(branches)
    output_dir = resolve_repository_path(config["output_dir"])
    output_dir.mkdir(parents=True, exist_ok=True)
    pairs = (("A", "B"), ("B", "C"), ("A", "C"))
    transitions = {}
    transition_path = output_dir / "transition_matrices.csv"
    with transition_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=("comparison", "source_class", "target_class", "pixels")
        )
        writer.writeheader()
        for source, target in pairs:
            matrix = transition_matrix(
                branches[source].deterministic_class,
                branches[target].deterministic_class,
                grid.common_valid,
            )
            key = f"{source}_to_{target}"
            transitions[key] = matrix.tolist()
            for source_class in range(1, 4):
                for target_class in range(1, 4):
                    writer.writerow({
                        "comparison": key,
                        "source_class": source_class,
                        "target_class": target_class,
                        "pixels": int(matrix[source_class - 1, target_class - 1]),
                    })

    pixel_area_km2 = abs(grid.transform.a * grid.transform.e) / 1_000_000.0
    coverage_rows = []
    for name in "ABC":
        product = branches[name]
        own_valid = int(product.valid_mask.sum())
        common_safe = int(((product.deterministic_class == 1) & grid.common_valid).sum())
        robust_safe = (
            int(
                (
                    (product.deterministic_class == 1)
                    & (product.probability_safe >= 0.95)
                    & grid.common_valid
                ).sum()
            )
            if name == "C" and product.probability_safe is not None
            else None
        )
        coverage_rows.append({
            "branch_id": name,
            "own_valid_pixels": own_valid,
            "own_coverage_fraction_of_grid": own_valid / product.valid_mask.size,
            "common_valid_pixels": int(grid.common_valid.sum()),
            "common_safe_pixels": common_safe,
            "common_robust_safe_pixels": robust_safe,
            "common_safe_area_km2": common_safe * pixel_area_km2,
            "common_robust_safe_area_km2": (
                robust_safe * pixel_area_km2 if robust_safe is not None else None
            ),
        })
    coverage_path = output_dir / "branch_area_summary.csv"
    with coverage_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(coverage_rows[0]))
        writer.writeheader()
        writer.writerows(coverage_rows)

    candidate_rows: list[dict] = []
    if config.get("candidate_sites_csv"):
        candidate_rows = _candidate_site_statistics(
            resolve_repository_path(config["candidate_sites_csv"]),
            float(config.get("candidate_window_km", 5.0)),
            branches,
            grid,
            bool(config.get("report_uncovered_candidates", False)),
        )
        candidate_path = output_dir / "candidate_site_statistics.csv"
        with candidate_path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(candidate_rows[0]))
            writer.writeheader()
            writer.writerows(candidate_rows)

    result = {
        "support_m": support_m,
        "common_valid_pixels": int(grid.common_valid.sum()),
        "transitions": transitions,
        "coverage": coverage_rows,
        "candidate_sites": candidate_rows,
        "probability_branch": "C",
    }
    (output_dir / "comparison_summary.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    return result


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    args = parser.parse_args(argv)
    print(json.dumps(compare_branches(args.config), indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
