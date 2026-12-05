"""Freeze an independent LOLA alignment for A and compare it with C."""
import csv
import json
import os
import sys
from pathlib import Path

sys.path.insert(0, "/home/zwx/projects/LunarSafeMap/scripts")
os.environ["PATH"] = "/home/zwx/miniconda3/envs/asp/bin:/home/zwx/miniconda3/envs/asp/libexec:" + os.environ["PATH"]

import numpy as np
import rasterio as rio

from geometry_experiment import execute
from geometry_safety_model import aggregate_dem, classify_safety, safety_score, terrain_metrics
from geometry_safety_propagation import _parameters, _resample_to_grid
from run_formal_safety_chain import on_grid, write_tif

root = Path("outputs/formal_abc_20261203")
safety = root / "safety.P9e6PS/results"
production = root / "C-production.9Rhd2s"
out = root / "A-aligned"
out.mkdir(exist_ok=True)
dem = root / "A/stereo/run-DEM.tif"
config = json.loads((root / "B/lola-cv.Zmvp3c/fold-A/config.json").read_text())
config["nac_dem"] = str(dem)
config["lola_control_points"] = str(production / "control.csv")
config["control_orbits"] = json.loads(
    (root / "B/lola-cv.Zmvp3c/summary/summary.json").read_text()
)["orbit_universe"]
config["check_orbits"] = []
align = out / "alignment-v2"
if not (align / "apply/run-DEM.tif").exists():
    source = str(dem)
    control = str(production / "control.csv")
    prefix = str(align / "control/run")
    applied = str(align / "apply/run")
    commands = [
        ["pc_align", source, control, "--csv-format", config["csv_format"],
         "--datum", config["datum"], "--max-displacement", "100", "-o", prefix],
        ["pc_align", source, source, "--max-displacement", "-1", "--num-iterations", "0",
         "--initial-transform", prefix + "-inverse-transform.txt",
         "--save-transformed-source-points", "-o", applied],
        ["point2dem", *config["grid_options"], "-o", applied,
         applied + "-trans_source.tif"],
    ]
    execute(commands, config, align)

with rio.open(safety / "C/dem_4m.tif") as reference:
    z = on_grid(align / "apply/run-DEM.tif", reference.shape, reference.transform, reference.crs)
    transform, crs = reference.transform, reference.crs
params = _parameters(json.loads((safety / "safety_c.json").read_text()))
crater_path = Path("outputs/week7/hazard_crater.tif")
results = {}
for support in (20, 60):
    folder = out / f"support_{support}m"
    folder.mkdir(exist_ok=True)
    avg, valid, pixel = aggregate_dem(z, np.isfinite(z), 4, support)
    grid = transform * rio.Affine.scale(support / 4)
    crater = _resample_to_grid(crater_path, avg.shape, grid, crs)
    valid &= np.isfinite(crater)
    slope, rough, usable = terrain_metrics(avg, valid, pixel, params.roughness_window_m)
    labels = classify_safety(safety_score(slope, rough, crater, usable, params),
                             params.class_edges)
    write_tif(folder / "deterministic_class.tif", labels, grid, crs, 0)
    with rio.open(safety / f"C/support_{support}m/deterministic_class.tif") as c_ds:
        c = c_ds.read(1)
        assert c.shape == labels.shape and c_ds.transform == grid and c_ds.crs == crs
    with rio.open(safety / f"A/support_{support}m/deterministic_class.tif") as a_ds:
        a = a_ds.read(1)
    with rio.open(safety / f"B/support_{support}m/deterministic_class.tif") as b_ds:
        b = b_ds.read(1)
    with rio.open(safety / "A/gross_4m.tif") as mask_ds:
        a_gross = mask_ds.read(1).astype(bool)
    with rio.open(safety / "B/gross_4m.tif") as mask_ds:
        b_gross = mask_ds.read(1).astype(bool)
    with rio.open(safety / "C/gross_4m.tif") as mask_ds:
        c_gross = mask_ds.read(1).astype(bool)
    union = a_gross | b_gross | c_gross
    factor = support // 4
    excluded = union.reshape(union.shape[0] // factor, factor,
                             union.shape[1] // factor, factor).any(axis=(1, 3))
    common = (labels > 0) & (a > 0) & (b > 0) & (c > 0) & ~excluded
    direction = {}
    for name, src, dst in (("A_to_B", a, b), ("B_to_C", b, c),
                           ("A_to_C", a, c), ("A_aligned_to_C", labels, c)):
        direction[name] = {
            "changed": int((common & (src != dst)).sum()),
            "safe_to_non_safe": int((common & (src == 1) & (dst != 1)).sum()),
            "non_safe_to_safe": int((common & (src != 1) & (dst == 1)).sum()),
        }
    results[str(support)] = {"common_valid_pixels": int(common.sum()), "directions": direction}
(out / "direction_summary.json").write_text(json.dumps(results, indent=2) + "\n")
print(json.dumps(results, indent=2))
