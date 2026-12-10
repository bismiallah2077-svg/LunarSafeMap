#!/usr/bin/env python3
"""Pure array mathematics for propagating DEM geometry error into safety maps.

This module deliberately performs no raster or configuration I/O.  The file
runner in :mod:`geometry_safety_propagation` owns provenance and GeoTIFFs.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from typing import Iterable, Mapping

import numpy as np
from scipy import ndimage
from scipy.fft import dctn, idctn
from scipy.optimize import curve_fit


@dataclass(frozen=True)
class SafetyParameters:
    """Fixed Week-7 safety-model parameters used by geometry experiments."""

    weights: tuple[float, float, float] = (0.5499, 0.2098, 0.2402)
    slope_limits_deg: tuple[float, float] = (5.0, 15.0)
    roughness_limits_m: tuple[float, float] = (1.0, 5.0)
    class_edges: tuple[float, float] = (0.33, 0.66)
    roughness_window_m: float = 180.0


@dataclass(frozen=True)
class OOFCalibration:
    """Calibrated vertical-core error evidence from complete-Orbit OOF rows."""

    orbit_ids: tuple[str, ...]
    orbit_medians_m: tuple[float, ...]
    target_nmad_m: float
    correlation_length_m: float
    semivariogram_sill_m2: float
    total_points: int
    core_points: int
    lag_bin_count: int
    fit_rmse_m2: float


@dataclass(frozen=True)
class CoreMonteCarloResult:
    deterministic_score: np.ndarray
    deterministic_class: np.ndarray
    valid_mask: np.ndarray
    safe_counts: np.ndarray
    valid_counts: np.ndarray
    probability_safe: np.ndarray
    batch_probability_diff_p95: float
    batch_probability_diff_p99: float
    batch_safe_fraction_difference: float


@dataclass(frozen=True)
class BatchProbabilityDiagnostics:
    """Robust agreement diagnostics between two Monte Carlo draw batches."""

    probability_diff_p95: float
    probability_diff_p99: float
    safe_fraction_difference: float


def batch_probability_diagnostics(
    first_safe: np.ndarray,
    first_valid: np.ndarray,
    second_safe: np.ndarray,
    second_valid: np.ndarray,
) -> BatchProbabilityDiagnostics:
    r"""Compare two draw batches without a single-pixel :math:`L_\infty` trap."""
    arrays = [
        np.asarray(value, dtype="float64")
        for value in (first_safe, first_valid, second_safe, second_valid)
    ]
    if any(value.shape != arrays[0].shape for value in arrays[1:]):
        raise ValueError("batch count arrays must share one shape")
    first_probability = np.divide(
        arrays[0],
        arrays[1],
        out=np.full(arrays[0].shape, np.nan, dtype="float64"),
        where=arrays[1] > 0,
    )
    second_probability = np.divide(
        arrays[2],
        arrays[3],
        out=np.full(arrays[0].shape, np.nan, dtype="float64"),
        where=arrays[3] > 0,
    )
    comparable = np.isfinite(first_probability) & np.isfinite(second_probability)
    if not np.any(comparable):
        return BatchProbabilityDiagnostics(float("nan"), float("nan"), float("nan"))
    differences = np.abs(first_probability[comparable] - second_probability[comparable])
    first_fraction = float(arrays[0][comparable].sum() / arrays[1][comparable].sum())
    second_fraction = float(arrays[2][comparable].sum() / arrays[3][comparable].sum())
    return BatchProbabilityDiagnostics(
        probability_diff_p95=float(np.percentile(differences, 95)),
        probability_diff_p99=float(np.percentile(differences, 99)),
        safe_fraction_difference=abs(first_fraction - second_fraction),
    )


def _as_matching_arrays(elevation: np.ndarray, valid: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    z = np.asarray(elevation, dtype="float64")
    mask = np.array(valid, dtype=bool, copy=True)
    if z.ndim != 2 or z.shape != mask.shape:
        raise ValueError("elevation and valid must be matching 2-D arrays")
    return z, mask & np.isfinite(z)


def aggregate_dem(
    elevation: np.ndarray,
    valid: np.ndarray,
    native_pixel_m: float,
    support_m: float,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Block-average a DEM to the nearest integer physical support."""
    z, mask = _as_matching_arrays(elevation, valid)
    if not np.isfinite(native_pixel_m) or native_pixel_m <= 0:
        raise ValueError("native pixel size must be positive")
    if not np.isfinite(support_m) or support_m < native_pixel_m:
        raise ValueError("support must be at least the native pixel size")
    factor = max(1, int(round(support_m / native_pixel_m)))
    ny = (z.shape[0] // factor) * factor
    nx = (z.shape[1] // factor) * factor
    if ny == 0 or nx == 0:
        raise ValueError("support is larger than the DEM extent")
    z0 = np.where(mask, z, 0.0)[:ny, :nx]
    m0 = mask[:ny, :nx].astype("float64")
    sums = z0.reshape(ny // factor, factor, nx // factor, factor).sum(axis=(1, 3))
    counts = m0.reshape(ny // factor, factor, nx // factor, factor).sum(axis=(1, 3))
    good = counts > 0.5 * factor * factor
    averaged = np.where(good, sums / np.maximum(counts, 1.0), np.nan)
    return averaged, good, factor * float(native_pixel_m)


def classify_coverage_loss(
    footprint_valid: np.ndarray,
    final_valid: np.ndarray,
) -> tuple[np.ndarray, dict[str, float | int]]:
    """Split output loss into row-span exterior and envelope-interior loss.

    The operational footprint envelope spans the first through last valid DEM
    cell in each raster row.  This follows a narrow, tilted strip without
    filling its large axis-aligned bounding rectangle, while internal holes
    remain inside the envelope.  Codes are 0=final valid, 1=outside the
    envelope, and 2=inside-envelope loss (source NoData, fixed-layer NoData,
    or terrain-window erosion).
    """
    footprint = np.asarray(footprint_valid, dtype=bool)
    final = np.asarray(final_valid, dtype=bool)
    if footprint.ndim != 2 or footprint.shape != final.shape:
        raise ValueError("footprint_valid and final_valid must be matching 2-D arrays")
    if np.any(final & ~footprint):
        raise ValueError("final_valid must be a subset of the DEM footprint validity")

    envelope = np.zeros(footprint.shape, dtype=bool)
    for row_index in range(footprint.shape[0]):
        columns = np.flatnonzero(footprint[row_index])
        if columns.size:
            envelope[row_index, columns[0] : columns[-1] + 1] = True

    loss = ~final
    outside = loss & ~envelope
    internal = loss & envelope
    reason = np.zeros(footprint.shape, dtype="uint8")
    reason[outside] = 1
    reason[internal] = 2
    grid_pixels = reason.size
    envelope_pixels = int(envelope.sum())
    loss_pixels = int(loss.sum())
    outside_pixels = int(outside.sum())
    internal_pixels = int(internal.sum())
    return reason, {
        "coverage_loss_pixels": loss_pixels,
        "coverage_envelope_pixels": envelope_pixels,
        "coverage_outside_envelope_pixels": outside_pixels,
        "coverage_internal_loss_pixels": internal_pixels,
        "coverage_outside_envelope_fraction_of_grid": outside_pixels / max(grid_pixels, 1),
        "coverage_internal_loss_fraction_of_envelope": internal_pixels / max(envelope_pixels, 1),
        "coverage_internal_loss_fraction_of_total_loss": internal_pixels / max(loss_pixels, 1),
    }


def roughness_window_pixels(pixel_m: float, window_m: float) -> int:
    """Return the nearest odd pixel width for one physical roughness footprint."""
    if not np.isfinite(pixel_m) or pixel_m <= 0:
        raise ValueError("pixel size must be positive")
    if not np.isfinite(window_m) or window_m <= 0:
        raise ValueError("roughness window must be positive")
    pixels = max(3, int(round(window_m / pixel_m)))
    if pixels % 2 == 0:
        lower = pixels - 1
        upper = pixels + 1
        pixels = lower if abs(lower * pixel_m - window_m) <= abs(upper * pixel_m - window_m) else upper
    return pixels


def terrain_metrics(
    elevation: np.ndarray,
    valid: np.ndarray,
    pixel_m: float,
    roughness_window_m: float | None = None,
    slope_neighborhood: str = "legacy_nearest",
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return slope and raw local elevation standard deviation.

    ``roughness_window_m`` fixes the footprint in physical metres.  Passing
    ``None`` retains the legacy 3x3 definition for direct low-level callers.
    The statistic is intentionally not detrended because the inherited 1/5 m
    thresholds were defined for raw local standard deviation.
    """
    z, mask = _as_matching_arrays(elevation, valid)
    if not np.isfinite(pixel_m) or pixel_m <= 0:
        raise ValueError("pixel size must be positive")
    if not np.any(mask):
        empty = np.full(z.shape, np.nan, dtype="float64")
        return empty.copy(), empty, mask

    if slope_neighborhood == "legacy_nearest":
        nearest_indices = ndimage.distance_transform_edt(
            ~mask, return_distances=False, return_indices=True
        )
        gradients = z[tuple(nearest_indices)]
        slope_support = mask
    elif slope_neighborhood == "strict_center":
        gradients = np.where(mask, z, 0.0)
        slope_support = np.zeros_like(mask)
        slope_support[1:-1, 1:-1] = (
            mask[1:-1, 1:-1] & mask[:-2, 1:-1] & mask[2:, 1:-1]
            & mask[1:-1, :-2] & mask[1:-1, 2:]
        )
    else:
        raise ValueError("unknown slope neighborhood")
    gy, gx = np.gradient(gradients, pixel_m, pixel_m)
    slope = np.degrees(np.arctan(np.hypot(gx, gy)))

    window_pixels = (
        3
        if roughness_window_m is None
        else roughness_window_pixels(pixel_m, roughness_window_m)
    )
    window_area = float(window_pixels * window_pixels)
    weights = mask.astype("float64")
    count = ndimage.uniform_filter(
        weights, size=window_pixels, mode="constant", cval=0.0
    ) * window_area
    first = ndimage.uniform_filter(
        np.where(mask, z, 0.0), size=window_pixels, mode="constant", cval=0.0
    ) * window_area
    second = ndimage.uniform_filter(
        np.where(mask, z * z, 0.0), size=window_pixels, mode="constant", cval=0.0
    ) * window_area
    mean = first / np.maximum(count, 1.0)
    variance = np.maximum(second / np.maximum(count, 1.0) - mean * mean, 0.0)
    roughness = np.sqrt(variance)
    good = mask & slope_support & (count > 0.5 * window_area)
    return np.where(good, slope, np.nan), np.where(good, roughness, np.nan), good


def hazard_exceedance_summary(
    slope_deg: np.ndarray,
    roughness_m: np.ndarray,
    valid: np.ndarray,
    parameters: SafetyParameters,
) -> dict[str, float]:
    """Split deterministic threshold exceedance into slope/roughness causes."""
    slope = np.asarray(slope_deg, dtype="float64")
    roughness = np.asarray(roughness_m, dtype="float64")
    mask = np.array(valid, dtype=bool, copy=True)
    if not (slope.shape == roughness.shape == mask.shape):
        raise ValueError("slope, roughness, and valid arrays must share one shape")
    mask &= np.isfinite(slope) & np.isfinite(roughness)
    count = int(mask.sum())
    denominator = max(count, 1)
    slope_safe = mask & (slope >= parameters.slope_limits_deg[0])
    rough_safe = mask & (roughness >= parameters.roughness_limits_m[0])
    return {
        "slope_ge_safe_fraction": float(slope_safe.sum() / denominator),
        "roughness_ge_safe_fraction": float(rough_safe.sum() / denominator),
        "slope_only_ge_safe_fraction": float((slope_safe & ~rough_safe).sum() / denominator),
        "roughness_only_ge_safe_fraction": float((rough_safe & ~slope_safe).sum() / denominator),
        "both_ge_safe_fraction": float((slope_safe & rough_safe).sum() / denominator),
        "slope_ge_danger_fraction": float(
            (mask & (slope >= parameters.slope_limits_deg[1])).sum() / denominator
        ),
        "roughness_ge_danger_fraction": float(
            (mask & (roughness >= parameters.roughness_limits_m[1])).sum() / denominator
        ),
    }


def _ramp(values: np.ndarray, limits: tuple[float, float]) -> np.ndarray:
    safe, danger = (float(limits[0]), float(limits[1]))
    if danger <= safe:
        raise ValueError("danger threshold must exceed safe threshold")
    return np.clip((values - safe) / (danger - safe), 0.0, 1.0)


def safety_score(
    slope_deg: np.ndarray,
    roughness_m: np.ndarray,
    crater_hazard: np.ndarray,
    valid: np.ndarray,
    parameters: SafetyParameters,
) -> np.ndarray:
    """Evaluate the fixed AHP hazard score while preserving NoData."""
    slope = np.asarray(slope_deg, dtype="float64")
    roughness = np.asarray(roughness_m, dtype="float64")
    crater = np.asarray(crater_hazard, dtype="float64")
    mask = np.array(valid, dtype=bool, copy=True)
    if not (slope.shape == roughness.shape == crater.shape == mask.shape):
        raise ValueError("all safety layers must share one shape")
    mask &= np.isfinite(slope) & np.isfinite(roughness) & np.isfinite(crater)
    weights = np.asarray(parameters.weights, dtype="float64")
    if (
        weights.shape != (3,)
        or not np.all(np.isfinite(weights))
        or np.any(weights < 0)
        or weights.sum() <= 0
    ):
        raise ValueError("three finite non-negative weights with a positive sum are required")
    weights = weights / weights.sum()
    score = (
        weights[0] * _ramp(slope, parameters.slope_limits_deg)
        + weights[1] * _ramp(roughness, parameters.roughness_limits_m)
        + weights[2] * np.clip(crater, 0.0, 1.0)
    )
    return np.where(mask, score, np.nan)


def classify_safety(score: np.ndarray, edges: tuple[float, float]) -> np.ndarray:
    """Classify hazard score as 1=safe, 2=caution, 3=danger, 0=NoData."""
    values = np.asarray(score, dtype="float64")
    lower, upper = float(edges[0]), float(edges[1])
    if not 0 <= lower < upper <= 1:
        raise ValueError("class edges must satisfy 0 <= lower < upper <= 1")
    good = np.isfinite(values)
    result = np.zeros(values.shape, dtype="uint8")
    result[good] = 1
    result[good & (values >= lower)] = 2
    result[good & (values >= upper)] = 3
    return result


def potential_false_safe_classes(
    deterministic_class: np.ndarray,
    probability: np.ndarray,
    valid: np.ndarray,
) -> np.ndarray:
    """Classify stability only where the deterministic map calls a pixel safe."""
    classes = np.asarray(deterministic_class)
    p = np.asarray(probability, dtype="float64")
    mask = np.array(valid, dtype=bool, copy=True)
    if not (classes.shape == p.shape == mask.shape):
        raise ValueError("class, probability, and valid arrays must share one shape")
    mask &= (classes == 1) & np.isfinite(p)
    if np.any((p[mask] < 0) | (p[mask] > 1)):
        raise ValueError("probability must lie within [0, 1]")
    result = np.zeros(classes.shape, dtype="uint8")
    result[mask & (p < 0.50)] = 1
    result[mask & (p >= 0.50) & (p < 0.90)] = 2
    result[mask & (p >= 0.90) & (p < 0.95)] = 3
    result[mask & (p >= 0.95)] = 4
    return result


def shift_dem(
    elevation: np.ndarray,
    valid: np.ndarray,
    dx_m: float,
    dy_m: float,
    pixel_m: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Shift a DEM on its grid; bilinear heights and nearest validity."""
    z, mask = _as_matching_arrays(elevation, valid)
    if not np.isfinite(pixel_m) or pixel_m <= 0:
        raise ValueError("pixel size must be positive")
    # Raster rows grow southward for a north-up affine transform, hence the
    # minus sign for a positive northing displacement.
    shift_pixels = (-float(dy_m) / pixel_m, float(dx_m) / pixel_m)
    shifted = ndimage.shift(
        np.where(mask, z, np.nan), shift=shift_pixels, order=1, mode="constant", cval=np.nan
    )
    shifted_valid = ndimage.shift(
        mask.astype("uint8"), shift=shift_pixels, order=0, mode="constant", cval=0
    ).astype(bool)
    shifted_valid &= np.isfinite(shifted)
    return np.where(shifted_valid, shifted, np.nan), shifted_valid


def shift_and_aggregate_dem(
    elevation: np.ndarray,
    valid: np.ndarray,
    native_pixel_m: float,
    support_m: float,
    dx_m: float,
    dy_m: float,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Apply horizontal displacement on the native DEM, then aggregate.

    This preserves sub-support terrain structure and avoids treating bilinear
    smoothing on a coarse product as physical horizontal uncertainty.
    """
    shifted, shifted_valid = shift_dem(
        elevation, valid, dx_m, dy_m, native_pixel_m
    )
    return aggregate_dem(shifted, shifted_valid, native_pixel_m, support_m)


def _great_circle_distance_m(
    lon_a_deg: np.ndarray,
    lat_a_deg: np.ndarray,
    lon_b_deg: np.ndarray,
    lat_b_deg: np.ndarray,
    radius_m: float = 1_737_400.0,
) -> np.ndarray:
    lon_a = np.radians(lon_a_deg)
    lat_a = np.radians(lat_a_deg)
    lon_b = np.radians(lon_b_deg)
    lat_b = np.radians(lat_b_deg)
    dlon = lon_b - lon_a
    dlat = lat_b - lat_a
    hav = np.sin(dlat / 2.0) ** 2 + np.cos(lat_a) * np.cos(lat_b) * np.sin(dlon / 2.0) ** 2
    return 2.0 * radius_m * np.arcsin(np.sqrt(np.clip(hav, 0.0, 1.0)))


def _exponential_semivariogram(distance_m: np.ndarray, sill: float, range_m: float) -> np.ndarray:
    return sill * (1.0 - np.exp(-distance_m / range_m))


def calibrate_oof_residuals(
    rows: Iterable[Mapping[str, str]],
    target_nmad_m: float = 2.696,
) -> OOFCalibration:
    """Fit an along-track exponential semivariogram to robust OOF residuals."""
    grouped: dict[str, list[tuple[str, float, float, float]]] = {}
    total = 0
    for row in rows:
        orbit = str(row["orbit_id"]).strip()
        if not orbit:
            raise ValueError("OOF row has an empty orbit_id")
        lon = float(row["longitude_deg"])
        lat = float(row["latitude_deg"])
        residual = float(row["dem_height_m"]) - float(row["lola_height_m"])
        if not np.all(np.isfinite([lon, lat, residual])):
            raise ValueError("OOF coordinates and heights must be finite")
        grouped.setdefault(orbit, []).append(
            (str(row.get("acquisition_utc", total)), lon, lat, residual)
        )
        total += 1
    if len(grouped) < 3:
        raise ValueError("at least three complete Orbit groups are required")
    if not np.isfinite(target_nmad_m) or target_nmad_m <= 0:
        raise ValueError("target NMAD must be positive for OOF calibration")

    orbit_ids = tuple(sorted(grouped))
    medians: list[float] = []
    lags: list[np.ndarray] = []
    semivariances: list[np.ndarray] = []
    core_points = 0
    all_centered: list[np.ndarray] = []
    threshold = 3.0 * target_nmad_m
    for orbit in orbit_ids:
        observations = sorted(grouped[orbit], key=lambda item: item[0])
        lon = np.asarray([item[1] for item in observations], dtype="float64")
        lat = np.asarray([item[2] for item in observations], dtype="float64")
        residual = np.asarray([item[3] for item in observations], dtype="float64")
        median = float(np.median(residual))
        medians.append(median)
        centered = residual - median
        core = np.abs(centered) <= threshold
        core_points += int(core.sum())
        all_centered.append(centered[core])
        lon, lat, centered = lon[core], lat[core], centered[core]
        if centered.size < 4:
            continue
        offset = 1
        while offset < centered.size:
            distance = _great_circle_distance_m(
                lon[:-offset], lat[:-offset], lon[offset:], lat[offset:]
            )
            gamma = 0.5 * (centered[offset:] - centered[:-offset]) ** 2
            keep = np.isfinite(distance) & np.isfinite(gamma) & (distance > 0)
            if np.any(keep):
                lags.append(distance[keep])
                semivariances.append(gamma[keep])
            offset *= 2

    centered_values = np.concatenate(all_centered) if all_centered else np.array([])
    if centered_values.size < 6 or float(np.var(centered_values)) <= 1e-12:
        raise ValueError("centered OOF residuals have insufficient variation for a semivariogram")
    if not lags:
        raise ValueError("semivariogram has no positive along-track lags")
    lag_values = np.concatenate(lags)
    gamma_values = np.concatenate(semivariances)
    if lag_values.size < 6 or float(np.nanmax(gamma_values)) <= 1e-12:
        raise ValueError("semivariogram is degenerate")

    bin_count = min(12, max(3, int(np.sqrt(lag_values.size))))
    edges = np.unique(np.quantile(lag_values, np.linspace(0.0, 1.0, bin_count + 1)))
    centres: list[float] = []
    gamma_bins: list[float] = []
    for lower, upper in zip(edges[:-1], edges[1:]):
        in_bin = (lag_values >= lower) & (lag_values <= upper)
        if int(in_bin.sum()) < 2:
            continue
        centres.append(float(np.median(lag_values[in_bin])))
        gamma_bins.append(float(np.median(gamma_values[in_bin])))
    x = np.asarray(centres, dtype="float64")
    y = np.asarray(gamma_bins, dtype="float64")
    keep = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y >= 0)
    x, y = x[keep], y[keep]
    if x.size < 3 or float(np.max(y)) <= 1e-12:
        raise ValueError("semivariogram needs at least three non-degenerate lag bins")

    minimum_range = max(float(np.min(x)) / 10.0, 0.01)
    maximum_range = max(float(np.max(x)) * 10.0, minimum_range * 10.0)
    initial_sill = max(float(np.median(y[-max(1, y.size // 3):])), 1e-6)
    initial_range = float(np.median(x))
    try:
        fitted, _ = curve_fit(
            _exponential_semivariogram,
            x,
            y,
            p0=(initial_sill, initial_range),
            bounds=((1e-12, minimum_range), (max(float(np.max(y)) * 100.0, 1.0), maximum_range)),
            maxfev=20_000,
        )
    except (RuntimeError, ValueError, FloatingPointError) as exc:
        raise ValueError(f"semivariogram fit did not converge: {exc}") from exc
    sill, correlation_range = float(fitted[0]), float(fitted[1])
    if not np.all(np.isfinite([sill, correlation_range])) or sill <= 0 or correlation_range <= 0:
        raise ValueError("semivariogram fit returned non-positive parameters")
    prediction = _exponential_semivariogram(x, sill, correlation_range)
    fit_rmse = float(np.sqrt(np.mean((prediction - y) ** 2)))
    return OOFCalibration(
        orbit_ids=orbit_ids,
        orbit_medians_m=tuple(medians),
        target_nmad_m=float(target_nmad_m),
        correlation_length_m=correlation_range,
        semivariogram_sill_m2=sill,
        total_points=total,
        core_points=core_points,
        lag_bin_count=int(x.size),
        fit_rmse_m2=fit_rmse,
    )


def sample_correlated_vertical_field(
    shape: tuple[int, int],
    valid: np.ndarray,
    pixel_m: float,
    calibration: OOFCalibration,
    rng: np.random.Generator,
) -> np.ndarray:
    """Draw one correlated zero-median field for terrain-derivative propagation.

    Complete-Orbit medians remain external-accuracy diagnostics.  A spatially
    constant datum offset has zero slope and roughness derivative, so sampling
    it here would consume random numbers without changing the safety result.
    """
    mask = np.asarray(valid, dtype=bool)
    if tuple(shape) != mask.shape or mask.ndim != 2:
        raise ValueError("shape and valid mask must describe one 2-D grid")
    if not np.any(mask):
        raise ValueError("at least one valid pixel is required")
    if pixel_m <= 0 or not np.isfinite(pixel_m):
        raise ValueError("pixel size must be positive")
    if calibration.target_nmad_m == 0:
        return np.where(mask, 0.0, np.nan)
    if calibration.target_nmad_m < 0:
        raise ValueError("target NMAD cannot be negative")
    white = rng.normal(size=shape)
    amplitude = _exponential_covariance_cosine_amplitude(
        tuple(shape), float(pixel_m), float(calibration.correlation_length_m)
    )
    field = idctn(dctn(white, norm="ortho") * amplitude, norm="ortho")
    values = field[mask]
    median = float(np.median(values))
    nmad = 1.4826 * float(np.median(np.abs(values - median)))
    if not np.isfinite(nmad) or nmad <= 1e-12:
        raise ValueError("correlated field cannot be normalized to the target NMAD")
    field = (field - median) * (calibration.target_nmad_m / nmad)
    return np.where(mask, field, np.nan)


@lru_cache(maxsize=16)
def _exponential_covariance_cosine_amplitude(
    shape: tuple[int, int], pixel_m: float, correlation_length_m: float
) -> np.ndarray:
    """Reflective-boundary spectrum approximating 2-D exp(-r/L) covariance."""
    if correlation_length_m <= 0 or not np.isfinite(correlation_length_m):
        raise ValueError("correlation length must be finite and positive")
    angular_y = np.pi * np.arange(shape[0], dtype="float64")[:, None] / (
        shape[0] * pixel_m
    )
    angular_x = np.pi * np.arange(shape[1], dtype="float64")[None, :] / (
        shape[1] * pixel_m
    )
    angular_frequency = np.hypot(angular_x, angular_y)
    power = (1.0 + (correlation_length_m * angular_frequency) ** 2) ** -1.5
    return np.sqrt(power)


def run_core_monte_carlo(
    elevation: np.ndarray,
    valid: np.ndarray,
    pixel_m: float,
    crater_hazard: np.ndarray,
    calibration: OOFCalibration,
    parameters: SafetyParameters,
    draws: int,
    seed: int,
) -> CoreMonteCarloResult:
    """Propagate calibrated vertical-core error through the fixed safety model."""
    z, mask = _as_matching_arrays(elevation, valid)
    crater = np.asarray(crater_hazard, dtype="float64")
    if crater.shape != z.shape:
        raise ValueError("crater hazard and DEM must share one shape")
    if draws < 1:
        raise ValueError("draws must be at least one")
    slope, roughness, deterministic_valid = terrain_metrics(
        z, mask, pixel_m, parameters.roughness_window_m
    )
    deterministic_valid &= np.isfinite(crater)
    deterministic_score = safety_score(
        slope, roughness, crater, deterministic_valid, parameters
    )
    deterministic_class = classify_safety(deterministic_score, parameters.class_edges)
    safe_counts = np.zeros(z.shape, dtype="uint32")
    valid_counts = np.zeros(z.shape, dtype="uint32")
    split = draws // 2
    first_safe = np.zeros(z.shape, dtype="uint32")
    first_valid = np.zeros(z.shape, dtype="uint32")
    second_safe = np.zeros(z.shape, dtype="uint32")
    second_valid = np.zeros(z.shape, dtype="uint32")
    rng = np.random.default_rng(seed)
    for draw_index in range(draws):
        field = sample_correlated_vertical_field(z.shape, mask, pixel_m, calibration, rng)
        perturbed = np.where(mask, z + field, np.nan)
        slope_draw, roughness_draw, good_draw = terrain_metrics(
            perturbed, mask, pixel_m, parameters.roughness_window_m
        )
        good_draw &= np.isfinite(crater)
        score_draw = safety_score(
            slope_draw, roughness_draw, crater, good_draw, parameters
        )
        class_draw = classify_safety(score_draw, parameters.class_edges)
        safe_draw = ((class_draw == 1) & good_draw).astype("uint32")
        valid_draw = good_draw.astype("uint32")
        safe_counts += safe_draw
        valid_counts += valid_draw
        if draw_index < split:
            first_safe += safe_draw
            first_valid += valid_draw
        else:
            second_safe += safe_draw
            second_valid += valid_draw
    probability = np.divide(
        safe_counts,
        valid_counts,
        out=np.full(z.shape, np.nan, dtype="float64"),
        where=valid_counts > 0,
    )
    diagnostics = (
        BatchProbabilityDiagnostics(float("nan"), float("nan"), float("nan"))
        if split == 0
        else batch_probability_diagnostics(
            first_safe, first_valid, second_safe, second_valid
        )
    )
    return CoreMonteCarloResult(
        deterministic_score=deterministic_score,
        deterministic_class=deterministic_class,
        valid_mask=deterministic_valid,
        safe_counts=safe_counts,
        valid_counts=valid_counts,
        probability_safe=probability,
        batch_probability_diff_p95=diagnostics.probability_diff_p95,
        batch_probability_diff_p99=diagnostics.probability_diff_p99,
        batch_safe_fraction_difference=diagnostics.safe_fraction_difference,
    )

