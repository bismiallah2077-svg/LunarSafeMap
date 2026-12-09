#!/usr/bin/env python3
"""Multi-block synthetic TRN protocol and held-out coverage summaries."""
from __future__ import annotations

import math

import numpy as np


def texture_provenance(config: dict) -> dict:
    """Label the source of synthetic frame texture independently of the pose solver."""
    product_id = config.get("independent_texture_product_id")
    if product_id:
        return {"kind": "independent_orbital_nac", "product_id": str(product_id)}
    return {"kind": "same_stereo_pair"}


def footprint_halfwidth_m(height_m: float, horizontal_fov_deg: float) -> float:
    if height_m <= 0 or not 0 < horizontal_fov_deg < 180:
        raise ValueError("height and FOV must describe a finite camera footprint")
    return height_m * math.tan(math.radians(horizontal_fov_deg) / 2)


def correlated_truth_pixels(map_points: np.ndarray, height_errors_m: np.ndarray,
                            height_m: float, focal_px: float,
                            center_px: float) -> np.ndarray:
    """Project perturbed true heights while map points remain fixed."""
    points = np.asarray(map_points, dtype=float)
    errors = np.asarray(height_errors_m, dtype=float)
    if points.ndim != 2 or points.shape[1] != 3 or errors.shape != (len(points),):
        raise ValueError("expected N map 3D points and N correlated height errors")
    depth = height_m - points[:, 2] - errors
    if np.any(depth <= 0):
        raise ValueError("true terrain intersects the camera plane")
    return np.column_stack((center_px + focal_px * points[:, 0] / depth,
                            center_px - focal_px * points[:, 1] / depth))


def conformal_radius(calibration_errors_m: np.ndarray, level: float = 0.95) -> float:
    errors = np.asarray(calibration_errors_m, dtype=float)
    if errors.ndim != 1 or not len(errors) or not np.isfinite(errors).all():
        raise ValueError("calibration errors must be a nonempty finite vector")
    if not 0 < level < 1:
        raise ValueError("coverage level must lie in (0,1)")
    index = min(math.ceil((len(errors) + 1) * level), len(errors)) - 1
    return float(np.sort(errors)[index])


def holdout_calibration_errors(attempts: list[dict], test_block: str,
                               height_m: float) -> np.ndarray:
    """Use only successes at the same height from other complete blocks."""
    return np.asarray([
        row["horizontal_error_m"] for row in attempts
        if row["height_m"] == float(height_m)
        and row["block"] != test_block and row["status"] == "success"
    ], dtype=float)


def fixed_calibration_errors(attempts: list[dict], development_blocks: set[str],
                             height_m: float) -> np.ndarray:
    """Freeze calibration on declared development blocks only."""
    return np.asarray([
        row["horizontal_error_m"] for row in attempts
        if row["height_m"] == float(height_m)
        and row["block"] in development_blocks and row["status"] == "success"
    ], dtype=float)


def summarize_holdout(calibration_errors_m: np.ndarray, attempts: list[dict]) -> dict:
    radius = conformal_radius(calibration_errors_m)
    successful = [row for row in attempts if row["status"] == "success"]
    errors = np.asarray([row["horizontal_error_m"] for row in successful], dtype=float)
    if not np.isfinite(errors).all():
        raise ValueError("successful solves require finite horizontal error")
    return {
        "attempts": len(attempts),
        "successes": len(successful),
        "failures": len(attempts) - len(successful),
        "failure_rate": (len(attempts) - len(successful)) / len(attempts) if attempts else None,
        "radius_95_m": radius,
        "success_only_coverage": float(np.mean(errors <= radius)) if len(errors) else None,
        "successful_error_p50_m": float(np.median(errors)) if len(errors) else None,
        "successful_error_p95_m": float(np.percentile(errors, 95)) if len(errors) else None,
    }
