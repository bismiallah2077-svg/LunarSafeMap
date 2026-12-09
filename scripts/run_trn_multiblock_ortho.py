#!/usr/bin/env python3
"""Project corrected C cameras onto C DEM at preregistered local blocks."""
from __future__ import annotations

import argparse
import json
import os
import subprocess
from pathlib import Path

from geometry_trn_bootstrap import ROOT, sha256


def run(config_path: Path) -> None:
    config = json.loads(config_path.read_text(encoding="utf-8"))
    out = ROOT / config["output_dir"]
    asp = Path(os.environ.get("ASP_PREFIX", "/home/zwx/miniconda3/envs/asp"))
    env = os.environ.copy()
    env.update(ISISROOT=str(asp), ISISDATA=str(asp / "data"),
               PATH=str(asp / "bin") + os.pathsep + env.get("PATH", ""))
    dem = ROOT / config["dem"]
    prefix = ROOT / config["camera_adjustments"]
    srs = ("+proj=eqc +lat_ts=0 +lat_0=0 "
           f"+lon_0={config['central_meridian_deg']} "
           f"+R={config['moon_radius_m']} +units=m +no_defs")
    half = float(config["ortho_halfwidth_m"])
    for block in config["blocks"]:
        local = out / block["id"]
        local.mkdir(parents=True, exist_ok=True)
        x, y = block["easting_m"], block["northing_m"]
        bounds = [str(v) for v in (x - half, y - half, x + half, y + half)]
        for side in ("left", "right"):
            target = local / f"{side}_C_1m.tif"
            if target.exists():
                continue
            command = [str(asp / "bin/mapproject"), "--bundle-adjust-prefix", str(prefix),
                       "--t_srs", srs, "--tr", str(config["ortho_pixel_m"]),
                       "--t_projwin", *bounds, str(dem),
                       str(ROOT / config[f"{side}_cube"]), str(target)]
            with (local / f"{side}_mapproject.log").open("w") as log:
                subprocess.run(command, cwd=ROOT, env=env, stdout=log,
                               stderr=subprocess.STDOUT, check=True)
            print(f"{block['id']} {side}: {target}", flush=True)
    manifest = {"config": str(config_path.relative_to(ROOT)),
                "dem_sha256": sha256(dem),
                "camera_adjustments_sha256": {
                    side: sha256(Path(f"{prefix}-{Path(config[f'{side}_cube']).stem}.adjust"))
                    for side in ("left", "right")},
                "images": {block["id"]: {
                    side: sha256(out / block["id"] / f"{side}_C_1m.tif")
                    for side in ("left", "right")}
                    for block in config["blocks"]}}
    (out / "ortho_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, required=True)
    args = parser.parse_args()
    run(ROOT / args.config)
