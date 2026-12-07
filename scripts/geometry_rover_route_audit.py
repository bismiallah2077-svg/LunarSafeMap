#!/usr/bin/env python3
"""Directional slope and low-DN evidence along weighted V2 rover corridors."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import rasterio
from osgeo import ogr
from rasterio.enums import Resampling
from rasterio.windows import from_bounds

from geometry_rover_v2 import ROOT
from geometry_safety_model import aggregate_dem


def directional_slopes(dz_dx: float, dz_dy: float,
                       tangent_e: float, tangent_n: float) -> tuple[float, float]:
    """Signed along-track and cross-track grade angles in projected EN axes."""
    length = math.hypot(tangent_e, tangent_n)
    if length <= 0:
        raise ValueError("route tangent must be nonzero")
    east, north = tangent_e/length, tangent_n/length
    pitch = math.degrees(math.atan(dz_dx*east + dz_dy*north))
    cross = math.degrees(math.atan(-dz_dx*north + dz_dy*east))
    return pitch, cross


def local_gradient(z: np.ndarray, transform, x: float, y: float) -> tuple[float, float]:
    row, col = rasterio.transform.rowcol(transform, x, y)
    if not (0 < row < z.shape[0]-1 and 0 < col < z.shape[1]-1):
        return float("nan"), float("nan")
    values = (z[row, col-1], z[row, col+1], z[row-1, col], z[row+1, col])
    if not all(np.isfinite(value) for value in values):
        return float("nan"), float("nan")
    return ((float(values[1])-float(values[0]))/(2*transform.a),
            (float(values[2])-float(values[3]))/(2*abs(transform.e)))


def _hash(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024*1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _summary(values: list[float]) -> tuple[float, float]:
    valid = np.abs(np.asarray(values, dtype=float))
    valid = valid[np.isfinite(valid)]
    return (float(np.percentile(valid, 95)), float(valid.max())) if valid.size else (float("nan"),)*2


def run(config_path: Path) -> Path:
    config = json.loads(config_path.read_text(encoding="utf-8"))
    out = ROOT / config["output_dir"]
    out.mkdir(parents=True, exist_ok=True)
    with rasterio.open(ROOT / config["dem_4m"]) as ds:
        dem = ds.read(1)
        dem_valid = np.isfinite(dem)
        native_transform, crs, native_pixel = ds.transform, ds.crs, abs(ds.transform.a)
    coarse, coarse_valid, coarse_pixel = aggregate_dem(
        dem, dem_valid, native_pixel, 20)
    coarse_transform = native_transform * rasterio.Affine.scale(5)
    dataset = ogr.Open(str(ROOT / config["routes"]))
    if dataset is None:
        raise ValueError("cannot open route GeoPackage")
    layer = dataset.GetLayer(0)
    route_crs = rasterio.crs.CRS.from_wkt(layer.GetSpatialRef().ExportToWkt())
    if route_crs != crs:
        raise ValueError("route and DEM CRS differ")
    routes = {}
    for feature in layer:
        policy = feature.GetField("policy")
        if policy in config["policies"]:
            geometry = feature.GetGeometryRef()
            routes[policy] = [(geometry.GetX(i), geometry.GetY(i))
                              for i in range(geometry.GetPointCount())]
    if set(routes) != set(config["policies"]):
        raise ValueError("expected weighted routes are missing")

    with rasterio.open(ROOT / config["nac_image"]) as image:
        if image.crs != crs:
            raise ValueError("NAC and DEM CRS differ")
        stride = int(config["overview_stride"])
        overview = image.read(1, out_shape=(image.height//stride, image.width//stride),
                              resampling=Resampling.nearest, masked=True)
        valid_dn = np.ma.compressed(overview)
        valid_dn = valid_dn[np.isfinite(valid_dn) & (valid_dn > -1e10)]
        if not valid_dn.size:
            raise ValueError("NAC image has no valid reference pixels")
        low_dn = float(np.percentile(valid_dn, config["low_dn_quantile"]))
        point_rows, segment_rows = [], []
        for policy in config["policies"]:
            coords = routes[policy]
            distance = 0.0
            samples = list(image.sample(coords, masked=True))
            for i, (x, y) in enumerate(coords):
                if i:
                    distance += math.dist(coords[i-1], coords[i])
                before, after = coords[max(i-1, 0)], coords[min(i+1, len(coords)-1)]
                tangent_e, tangent_n = after[0]-before[0], after[1]-before[1]
                four = local_gradient(dem, native_transform, x, y)
                twenty = local_gradient(coarse, coarse_transform, x, y)
                pitch4, cross4 = directional_slopes(*four, tangent_e, tangent_n)
                pitch20, cross20 = directional_slopes(*twenty, tangent_e, tangent_n)
                pixel = samples[i][0]
                dn = (float(pixel) if not np.ma.is_masked(pixel) and
                      np.isfinite(pixel) and pixel > -1e10 else float("nan"))
                point_rows.append({"policy": policy, "vertex": i,
                                   "segment": int(distance // config["segment_length_m"]),
                                   "chainage_m": distance, "easting_m": x, "northing_m": y,
                                   "pitch_4m_deg": pitch4, "cross_4m_deg": cross4,
                                   "pitch_20m_deg": pitch20, "cross_20m_deg": cross20,
                                   "nac_dn": dn, "low_dn_candidate": bool(np.isfinite(dn) and dn <= low_dn)})

            sections = sorted({r["segment"] for r in point_rows if r["policy"] == policy})
            for segment in sections:
                chunk = [r for r in point_rows if r["policy"] == policy and r["segment"] == segment]
                p4, p4max = _summary([r["pitch_4m_deg"] for r in chunk])
                c4, c4max = _summary([r["cross_4m_deg"] for r in chunk])
                p20, _ = _summary([r["pitch_20m_deg"] for r in chunk])
                c20, _ = _summary([r["cross_20m_deg"] for r in chunk])
                valid_image = [r for r in chunk if np.isfinite(r["nac_dn"])]
                valid_slope20 = [r for r in chunk if np.isfinite(r["pitch_20m_deg"])
                                 and np.isfinite(r["cross_20m_deg"])]
                segment_rows.append({"policy": policy, "segment": segment,
                                     "start_m": min(r["chainage_m"] for r in chunk),
                                     "end_m": max(r["chainage_m"] for r in chunk),
                                     "vertices": len(chunk),
                                     "pitch_4m_abs_p95_deg": p4, "pitch_4m_abs_max_deg": p4max,
                                     "cross_4m_abs_p95_deg": c4, "cross_4m_abs_max_deg": c4max,
                                     "pitch_20m_abs_p95_deg": p20, "cross_20m_abs_p95_deg": c20,
                                     "slope_20m_gradient_valid_fraction": len(valid_slope20)/len(chunk),
                                     "nac_valid_fraction": len(valid_image)/len(chunk),
                                     "low_dn_candidate_fraction": sum(r["low_dn_candidate"] for r in chunk)/max(len(valid_image),1),
                                     "rock_below_3m": "unresolved_at_1m_GSD",
                                     "vehicle_clearance": "unassessed_no_vehicle_model"})

        _write_csv(out / "route_vertices.csv", point_rows)
        _write_csv(out / "route_segments_200m.csv", segment_rows)
        selected = []
        for policy in config["policies"]:
            candidates = [r for r in segment_rows if r["policy"] == policy]
            for field in ("cross_4m_abs_p95_deg", "pitch_4m_abs_p95_deg",
                          "low_dn_candidate_fraction"):
                ranked = sorted(candidates, key=lambda r: (-np.nan_to_num(r[field], nan=-1), r["segment"]))
                pick = next((r for r in ranked if r not in selected), None)
                if pick is not None:
                    selected.append(pick)
        _write_csv(out / "review_queue.csv", selected)
        _contact_sheet(image, routes, selected, point_rows, out / "review_contact_sheet.png")

    inputs = [config_path, *(ROOT / config[key] for key in ("routes", "dem_4m", "nac_image"))]
    (out / "run_manifest.json").write_text(json.dumps({
        "config": config, "low_dn_threshold": low_dn,
        "low_dn_reference_pixels": int(valid_dn.size),
        "route_vertices": len(point_rows), "segment_count": len(segment_rows),
        "selected_review_segments": len(selected),
        "input_sha256": {str(path.relative_to(ROOT)): _hash(path) for path in inputs},
        "limits": "Low DN is a shadow candidate, not confirmed shadow; no rock or clearance certification"
    }, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return out


def _write_csv(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _contact_sheet(image, routes: dict, selected: list[dict], points: list[dict], path: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 3, figsize=(12, 9))
    for axis, item in zip(axes.flat, selected):
        chunk = [p for p in points if p["policy"] == item["policy"] and p["segment"] == item["segment"]]
        x = float(np.mean([p["easting_m"] for p in chunk]))
        y = float(np.mean([p["northing_m"] for p in chunk]))
        x0, x1, y0, y1 = x-160, x+160, y-160, y+160
        tile = image.read(1, window=from_bounds(x0, y0, x1, y1, image.transform)
                          .round_offsets().round_lengths(), masked=True)
        finite = np.ma.compressed(tile)
        finite = finite[np.isfinite(finite) & (finite > -1e10)]
        if finite.size:
            low, high = np.percentile(finite, [2, 98])
            display = np.asarray(np.ma.filled(tile, np.nan), dtype="float64")
            display[~np.isfinite(display) | (display <= -1e10)] = np.nan
            axis.imshow(display, cmap="gray", vmin=low, vmax=max(high, low+1e-6),
                        extent=[x0, x1, y0, y1], origin="upper")
        coords = routes[item["policy"]]
        axis.plot([p[0] for p in coords], [p[1] for p in coords], color="cyan", lw=.8)
        axis.scatter([p["easting_m"] for p in chunk], [p["northing_m"] for p in chunk],
                     s=4, c="red")
        axis.set(xlim=(x0, x1), ylim=(y0, y1),
                 title=f'{item["policy"]} | seg {item["segment"]}',
                 xlabel="Easting (m)", ylabel="Northing (m)")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path,
                        default=ROOT / "configs/geometry_rover_route_audit.json")
    args = parser.parse_args()
    print(run(args.config.resolve()))
