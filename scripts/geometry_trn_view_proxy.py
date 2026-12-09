#!/usr/bin/env python3
"""Unadjusted ISIS campt look-vector proxy for interpreting C-ortho disparity."""
from __future__ import annotations

import argparse
import json
import math
import os
import re
import subprocess
from pathlib import Path

import numpy as np

from geometry_trn_bootstrap import ROOT, sha256


LOOK = re.compile(r"LookDirectionBodyFixed\s*=\s*\(([^)]+)\)")


def east_look_tangent(look: np.ndarray, lon_deg: float, lat_deg: float) -> float:
    lon, lat = math.radians(lon_deg), math.radians(lat_deg)
    east = np.array([-math.sin(lon), math.cos(lon), 0.0])
    up = np.array([math.cos(lat) * math.cos(lon),
                   math.cos(lat) * math.sin(lon), math.sin(lat)])
    return float(np.dot(look, east) / -np.dot(look, up))


def campt_look(cube: Path, lat: float, lon: float, asp_prefix: Path) -> tuple[np.ndarray, str]:
    env = os.environ.copy()
    env.update(ISISROOT=str(asp_prefix), ISISDATA=str(asp_prefix / "data"),
               PATH=str(asp_prefix / "bin") + os.pathsep + env.get("PATH", ""))
    command = [str(asp_prefix / "bin" / "campt"), f"from={cube}", "type=ground",
               f"latitude={lat:.12f}", f"longitude={lon:.12f}"]
    result = subprocess.run(command, cwd=ROOT, env=env, capture_output=True,
                            text=True, check=True)
    match = LOOK.search(result.stdout)
    if match is None:
        raise ValueError(f"campt returned no body-fixed look vector for {cube}")
    return np.array([float(item) for item in match.group(1).split(",")]), result.stdout


def run(terrain_json: Path, output: Path, asp_prefix: Path) -> dict:
    summary = json.loads(terrain_json.read_text(encoding="utf-8"))
    x, y, radius, lon0 = 1118.0, 283166.0, 1737400.0, 354.81
    lat, lon = math.degrees(y / radius), lon0 + math.degrees(x / radius)
    paths = [ROOT / "data/interim/nac_pair/M1406988604LE_cal.cub",
             ROOT / "data/interim/nac_pair/M1406995626LE_cal.cub"]
    looks, records = [], []
    output.mkdir(parents=True, exist_ok=True)
    for side, path in zip(("left", "right"), paths):
        look, record = campt_look(path, lat, lon, asp_prefix)
        (output / f"campt_{side}.pvl").write_text(record, encoding="utf-8")
        looks.append(east_look_tangent(look, lon, lat))
        records.append({"product": path.name, "sha256": sha256(path),
                        "look_body_fixed": look.tolist(), "east_look_tangent": looks[-1]})
    difference = looks[1] - looks[0]
    slopes = summary["du_vs_north_gradient"]
    result = {"anchor_lon_deg": lon, "anchor_lat_deg": lat,
              "look_sources": records,
              "delta_east_look_tangent_right_minus_left": difference,
              "C_global_du_vs_gy_slope_m_per_gradient": slopes["global_slope_px_per_unit_gradient"],
              "C_within_cell_slope_m_per_gradient": slopes["within_8x8_cell_slope_px_per_unit_gradient"],
              "implied_north_offset_m_global": -slopes["global_slope_px_per_unit_gradient"] / difference,
              "implied_north_offset_m_within_cell": -slopes["within_8x8_cell_slope_px_per_unit_gradient"] / difference,
              "mean_dv_px": slopes["mean_dv_px"],
              "warning": "campt uses unadjusted ISIS cameras; BA and frozen C transform are absent. These inferred offsets are directional proxies, not measured camera shifts."}
    (output / "view_proxy.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--terrain-summary", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--asp-prefix", type=Path,
                        default=Path("/home/zwx/miniconda3/envs/asp"))
    args = parser.parse_args()
    print(json.dumps(run(ROOT / args.terrain_summary, ROOT / args.output,
                         args.asp_prefix), indent=2))
