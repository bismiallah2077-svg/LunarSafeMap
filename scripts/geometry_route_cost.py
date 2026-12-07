#!/usr/bin/env python3
"""Conservative route costs on the formal C 20 m landing-safety field."""
from __future__ import annotations

import argparse
import csv
import hashlib
import heapq
import json
import math
from pathlib import Path

import numpy as np
import rasterio
from osgeo import ogr, osr
from scipy import ndimage

ROOT = Path(__file__).resolve().parents[1]
FOUR = np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]], dtype=np.uint8)
STEPS = ((-1, 0), (0, -1), (0, 1), (1, 0),
         (-1, -1), (-1, 1), (1, -1), (1, 1))


def penalty(probability: np.ndarray, floor: float = 0.01) -> np.ndarray:
    if not 0 < floor < 1:
        raise ValueError("probability floor must lie in (0,1)")
    return -np.log(np.maximum(probability, floor))


def policy_masks(p: np.ndarray, classes: np.ndarray, gross: np.ndarray,
                 thresholds=(0.5, 0.9, 0.95)) -> dict[str, np.ndarray]:
    if not (p.shape == classes.shape == gross.shape):
        raise ValueError("input grids differ")
    valid = np.isfinite(p) & (p >= 0) & (p <= 1) & (gross == 0)
    masks = {"deterministic": valid & (classes == 1),
             "soft": valid & np.isin(classes, (1, 2))}
    for threshold in thresholds:
        masks[f"strict_{threshold:g}"] = masks["deterministic"] & (p >= threshold)
    return masks


def components(mask: np.ndarray) -> tuple[np.ndarray, int]:
    return ndimage.label(mask, structure=FOUR)


def _ranked_components(labels: np.ndarray) -> list[int]:
    counts = np.bincount(labels.ravel())
    if counts.size < 3:
        raise ValueError("two components are required")
    counts[0] = 0
    return sorted(np.flatnonzero(counts), key=lambda i: (-counts[i], i))


def benchmark_pairs(labels: np.ndarray) -> dict[str, tuple[tuple[int, int], tuple[int, int]]]:
    first, second = _ranked_components(labels)[:2]
    a = np.argwhere(labels == first)
    b = np.argwhere(labels == second)
    north = tuple(map(int, a[np.lexsort((a[:, 1], a[:, 0]))[0]]))
    south = tuple(map(int, a[np.lexsort((a[:, 1], -a[:, 0]))[0]]))
    if north[0] == south[0]:
        raise ValueError("largest component has no north-south extent")
    ca, cb = a.mean(axis=0), b.mean(axis=0)
    ai = np.lexsort((a[:, 1], a[:, 0], np.sum((a - cb) ** 2, axis=1)))[0]
    bi = np.lexsort((b[:, 1], b[:, 0], np.sum((b - ca) ** 2, axis=1)))[0]
    return {"within": (north, south),
            "bridge": (tuple(map(int, a[ai])), tuple(map(int, b[bi])))}


def _octile(a: tuple[int, int], b: tuple[int, int], pixel_m: float) -> float:
    dr, dc = abs(a[0] - b[0]), abs(a[1] - b[1])
    return pixel_m * (max(dr, dc) + (math.sqrt(2) - 1) * min(dr, dc))


def route(mask: np.ndarray, density: np.ndarray, start: tuple[int, int],
          goal: tuple[int, int], pixel_m: float) -> list[tuple[int, int]] | None:
    if mask.shape != density.shape or pixel_m <= 0:
        raise ValueError("invalid route grid or pixel size")
    h, w = mask.shape
    if any(not (0 <= r < h and 0 <= c < w) or not mask[r, c] for r, c in (start, goal)):
        return None
    if start == goal:
        return [start]
    best = np.full(mask.shape, np.inf)
    best[start] = 0.0
    previous: dict[tuple[int, int], tuple[int, int]] = {}
    queue = [(_octile(start, goal, pixel_m), -0.0, start[0], start[1], 0)]
    push_id = 0
    while queue:
        _, neg_g, r, c, _ = heapq.heappop(queue)
        g = -neg_g
        if g > best[r, c] + 1e-9:
            continue
        if (r, c) == goal:
            path = [goal]
            while path[-1] != start:
                path.append(previous[path[-1]])
            return path[::-1]
        for dr, dc in STEPS:
            nr, nc = r + dr, c + dc
            if not (0 <= nr < h and 0 <= nc < w and mask[nr, nc]):
                continue
            if dr and dc and not (mask[r + dr, c] and mask[r, c + dc]):
                continue
            distance = pixel_m * (math.sqrt(2) if dr and dc else 1.0)
            candidate = g + distance * (float(density[r, c]) + float(density[nr, nc])) / 2
            if candidate < best[nr, nc] - 1e-9:
                best[nr, nc] = candidate
                previous[nr, nc] = (r, c)
                push_id += 1
                heapq.heappush(queue, (candidate + _octile((nr, nc), goal, pixel_m),
                                       -candidate, nr, nc, push_id))
    return None


def weighted_quantile(values: np.ndarray, weights: np.ndarray, q: float) -> float:
    order = np.argsort(values, kind="stable")
    cumulative = np.cumsum(weights[order])
    return float(values[order[min(np.searchsorted(cumulative, q * cumulative[-1]), len(order) - 1)]])


def route_metrics(path: list[tuple[int, int]], p: np.ndarray, classes: np.ndarray,
                  risk: np.ndarray, density: np.ndarray, pixel_m: float) -> dict:
    rows, cols = np.array(path).T
    weights = np.zeros(len(path), dtype=float)
    length = cost = 0.0
    for i, (a, b) in enumerate(zip(path, path[1:])):
        d = pixel_m * math.hypot(a[0] - b[0], a[1] - b[1])
        weights[i] += d / 2
        weights[i + 1] += d / 2
        length += d
        cost += d * (float(density[a]) + float(density[b])) / 2
    if length <= 0:
        raise ValueError("route requires distinct endpoints")
    safe = classes[rows, cols] == 1
    caution = classes[rows, cols] == 2
    codes = {f"safe_code{k}_m": float(weights[safe & (risk[rows, cols] == k)].sum())
             for k in (1, 2, 3, 4)}
    safe_m = float(weights[safe].sum())
    caution_m = float(weights[caution].sum())
    if not (math.isclose(sum(codes.values()), safe_m, abs_tol=1e-6)
            and math.isclose(safe_m + caution_m, length, abs_tol=1e-6)):
        raise ValueError("route exposure lengths do not conserve total length")
    direct = pixel_m * math.dist(path[0], path[-1])
    return {"length_m": length, "cost_equivalent_m": cost,
            "direct_m": direct, "tortuosity": length / direct,
            "min_probability": float(np.min(p[rows, cols])),
            "p05_length_weighted": weighted_quantile(p[rows, cols], weights, .05),
            "p50_length_weighted": weighted_quantile(p[rows, cols], weights, .50),
            "safe_m": safe_m, "caution_m": caution_m, **codes}


def _read_inputs(config: dict) -> tuple[dict[str, np.ndarray], dict]:
    names = ("probability", "deterministic_class", "risk_class", "gross_mask")
    arrays, profiles = {}, {}
    for name in names:
        with rasterio.open(ROOT / config[name]) as ds:
            arrays[name], profiles[name] = ds.read(1), ds.profile
    first = profiles[names[0]]
    for name in names[1:]:
        current = profiles[name]
        if any(current[key] != first[key] for key in ("width", "height", "crs", "transform")):
            raise ValueError(f"{name} grid differs from probability")
    t = first["transform"]
    if first["crs"] is None or not first["crs"].is_projected or abs(t.a - 20) > 1e-6 or abs(t.e + 20) > 1e-6:
        raise ValueError("expected projected 20 m north-up grid")
    p, cls, risk, gross = (arrays[name] for name in names)
    probability_valid = np.isfinite(p) & (p >= 0) & (p <= 1)
    if np.any((cls != 0) & ~probability_valid):
        raise ValueError("classified pixels must have valid probability")
    valid = probability_valid & (gross == 0) & np.isin(cls, (1, 2, 3))
    if np.any(valid & (cls == 1) & (risk != np.select(
            [p < .5, p < .9, p < .95], [1, 2, 3], default=4))):
        raise ValueError("risk code differs from probability bins")
    if np.any((cls != 1) & (risk != 0)):
        raise ValueError("risk code must be zero outside deterministic safe")
    return arrays, first


def _write_raster(path: Path, array: np.ndarray, profile: dict, nodata: int | float) -> None:
    opts = profile.copy()
    opts.update(driver="GTiff", count=1, dtype=array.dtype, nodata=nodata,
                compress="deflate", predictor=3 if array.dtype.kind == "f" else 1)
    with rasterio.open(path, "w", **opts) as ds:
        ds.write(array, 1)


def _write_routes(path: Path, features: list[dict], crs_wkt: str) -> None:
    spatial_ref = osr.SpatialReference()
    if spatial_ref.ImportFromWkt(crs_wkt) != 0:
        raise ValueError("cannot encode lunar route CRS")
    if path.exists():
        path.unlink()
    dataset = ogr.GetDriverByName("GPKG").CreateDataSource(str(path))
    if dataset is None:
        raise RuntimeError("cannot create route GeoPackage")
    layer = dataset.CreateLayer("routes", spatial_ref, ogr.wkbLineString)
    for name, field_type in (("pair", ogr.OFTString), ("policy", ogr.OFTString),
                             ("alpha", ogr.OFTReal)):
        layer.CreateField(ogr.FieldDefn(name, field_type))
    for item in features:
        feature = ogr.Feature(layer.GetLayerDefn())
        for name, value in item["properties"].items():
            feature.SetField(name, value)
        geometry = ogr.Geometry(ogr.wkbLineString)
        for x, y in item["geometry"]["coordinates"]:
            geometry.AddPoint_2D(x, y)
        feature.SetGeometry(geometry)
        if layer.CreateFeature(feature) != 0:
            raise RuntimeError("cannot write route feature")
    dataset = None


def run(config_path: Path) -> Path:
    config = json.loads(config_path.read_text(encoding="utf-8"))
    arrays, profile = _read_inputs(config)
    p, cls, risk, gross = (arrays[name] for name in
                           ("probability", "deterministic_class", "risk_class", "gross_mask"))
    masks = policy_masks(p, cls, gross, config["strict_thresholds"])
    strict = f"strict_{max(config['strict_thresholds']):g}"
    labels, _ = components(masks[strict])
    pairs = benchmark_pairs(labels)
    out = ROOT / config["output_dir"]
    out.mkdir(parents=True, exist_ok=True)
    base = masks["soft"]
    risk_penalty = penalty(p, config["probability_floor"])
    for name, arr in (("risk_penalty.tif", np.where(base, risk_penalty, -9999).astype("float32")),
                      ("cost_density_alpha5.tif", np.where(base, 1 + config["main_alpha"] * risk_penalty, -9999).astype("float32"))):
        _write_raster(out / name, arr, profile, -9999)
    for name, mask in masks.items():
        _write_raster(out / f"mask_{name}.tif", mask.astype("uint8"), profile, 255)
    connectivity, label_maps = [], {}
    for name, mask in masks.items():
        lab, count = components(mask)
        label_maps[name] = lab
        sizes = np.bincount(lab.ravel())[1:]
        connectivity.append({"policy": name, "pixels": int(mask.sum()),
                             "components": count, "largest_pixels": int(sizes.max(initial=0))})
    with (out / "connectivity.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(connectivity[0]))
        writer.writeheader()
        writer.writerows(connectivity)
    results, features = [], []
    scenarios = [("deterministic", 0)] + [(policy, alpha)
        for policy in ("strict_0.5", "strict_0.9", "strict_0.95", "soft")
        for alpha in config["alphas"]]
    t = profile["transform"]
    for pair_name, (start, goal) in pairs.items():
        for policy, alpha in scenarios:
            mask = masks[policy]
            lab = label_maps[policy]
            row = {"pair": pair_name, "policy": policy, "alpha": alpha,
                   "start_row": start[0], "start_col": start[1],
                   "goal_row": goal[0], "goal_col": goal[1]}
            if lab[start] == 0 or lab[goal] == 0 or lab[start] != lab[goal]:
                row.update(status="unreachable", start_component=int(lab[start]),
                           goal_component=int(lab[goal]),
                           reason="endpoint_excluded" if lab[start] == 0 or lab[goal] == 0
                           else "different_components")
            else:
                density = 1 + alpha * risk_penalty
                path = route(mask, density, start, goal, 20)
                if path is None:
                    raise RuntimeError("connected components and route search disagree")
                row.update(status="ok", start_component=int(lab[start]),
                           goal_component=int(lab[goal]), **route_metrics(path, p, cls, risk, density, 20))
                coordinates = [[float((t * (c + .5, r + .5))[0]),
                                float((t * (c + .5, r + .5))[1])] for r, c in path]
                features.append({"type": "Feature", "properties": {"pair": pair_name,
                                 "policy": policy, "alpha": alpha},
                                 "geometry": {"type": "LineString", "coordinates": coordinates}})
            results.append(row)
    fields = list(dict.fromkeys(key for row in results for key in row))
    with (out / "route_metrics.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(results)
    _write_routes(out / "routes.gpkg", features, profile["crs"].to_wkt())
    hashes = {name: hashlib.sha256((ROOT / config[name]).read_bytes()).hexdigest()
              for name in ("probability", "deterministic_class", "risk_class", "gross_mask")}
    projected_pairs = {name: [[float((t * (col + .5, row + .5))[0]),
                                float((t * (col + .5, row + .5))[1])]
                               for row, col in pair] for name, pair in pairs.items()}
    (out / "run_manifest.json").write_text(json.dumps(
        {"config": config, "input_sha256": hashes, "pairs": pairs,
         "pair_projected_m": projected_pairs, "scenario_count": len(results)},
        indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path,
                        default=ROOT / "configs/geometry_route_cost.json")
    args = parser.parse_args()
    print(run(args.config))
