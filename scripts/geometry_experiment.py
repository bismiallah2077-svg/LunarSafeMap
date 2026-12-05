"""ASP geometry experiment driver. Run from the repository root."""
import argparse
import csv
import json
import math
import statistics
import subprocess
import sys
from pathlib import Path


def metrics(values):
    values = [float(value) for value in values]
    if not values or not all(map(math.isfinite, values)):
        raise ValueError("Expected nonempty finite observations")
    return dict(n=len(values), mean=statistics.mean(values),
                median=statistics.median(values),
                rmse=math.sqrt(statistics.mean(v*v for v in values)))


def residuals(lines):
    result = []
    for line in lines:
        line = line.strip()
        if line.upper().startswith("# GCP"):
            break
        if line and not line.startswith("#"):
            lon, lat, height, error, count = line.split(",")
            value = float(error)
            if not math.isfinite(value) or value < 0 or int(count) < 2:
                raise ValueError(f"Invalid tie-point row: {line}")
            result.append(value)
    return result


def enu(source, reference):
    x, y, z = reference
    lon = math.atan2(y, x)
    lat = math.atan2(z, math.hypot(x, y))
    dx, dy, dz = (a-b for a, b in zip(source, reference, strict=True))
    east = -math.sin(lon)*dx + math.cos(lon)*dy
    radial = math.cos(lon)*dx + math.sin(lon)*dy
    return (east, -math.sin(lat)*radial + math.cos(lat)*dz,
            math.cos(lat)*radial + math.sin(lat)*dz)


def camera_ba_commands(config, out):
    cameras = config["inputs"]
    ba = f"{out}/ba/run"
    commands = [["bundle_adjust", *cameras, *config["ba_options"], "-o", ba]]
    for branch in ("raw", "ba"):
        prefix = f"{out}/{branch}/stereo"
        adjustment = ["--bundle-adjust-prefix", ba] if branch == "ba" else []
        commands += [
            ["parallel_stereo", *cameras, *config["stereo_options"], *adjustment, prefix],
            ["point2dem", *config["grid_options"], "--errorimage", "-o", prefix, f"{prefix}-PC.tif"],
        ]
    return commands


def validate_orbit_split(control_orbits, check_orbits):
    control = {str(orbit).strip() for orbit in control_orbits if str(orbit).strip()}
    check = {str(orbit).strip() for orbit in check_orbits if str(orbit).strip()}
    if not control or not check:
        raise ValueError("Control and check orbit groups must be nonempty")
    overlap = control & check
    if overlap:
        raise ValueError(f"Control and check orbit groups overlap: {sorted(overlap)}")
    return control, check


def lola_orbit_holdout_commands(config, out):
    validate_orbit_split(config["control_orbits"], config["check_orbits"])
    nac_dem = config["nac_dem"]
    lola_control = config["lola_control_points"]
    limit = float(config["max_displacement_m"])
    if not math.isfinite(limit) or limit <= 0:
        raise ValueError("max_displacement_m must be positive and finite")
    prefix = f"{out}/control/run"
    apply = f"{out}/apply/run"
    csv_options = ["--csv-format", config["csv_format"], "--datum", config["datum"]]
    alignment_options = (["--compute-translation-only"]
                         if config.get("compute_translation_only", False) else [])
    return [
        ["pc_align", nac_dem, lola_control, *csv_options,
         "--max-displacement", str(limit), *alignment_options, "-o", prefix],
        ["pc_align", nac_dem, nac_dem, "--max-displacement", "-1", "--num-iterations", "0",
         "--initial-transform", prefix+"-inverse-transform.txt",
         "--save-transformed-source-points", "-o", apply],
        ["point2dem", *config["grid_options"], "-o", apply, apply+"-trans_source.tif"],
    ]


def split_holdout_bounds(bounds, control_fraction, buffer_m):
    left, bottom, right, top = map(float, bounds)
    fraction = float(control_fraction)
    buffer_m = float(buffer_m)
    if not 0 < fraction < 1 or buffer_m < 0 or right <= left or top <= bottom:
        raise ValueError("Invalid spatial holdout geometry")
    split = left + fraction * (right - left)
    control_right = split - buffer_m / 2
    check_left = split + buffer_m / 2
    if control_right <= left or check_left >= right:
        raise ValueError("Spatial holdout buffer consumes a partition")
    return (left, bottom, control_right, top), (check_left, bottom, right, top)


def sldem_spatial_holdout_commands(config, out):
    limit = float(config["max_displacement_m"])
    if not math.isfinite(limit) or limit <= 0:
        raise ValueError("max_displacement_m must be positive and finite")
    prefix = f"{out}/control/run"
    apply = f"{out}/apply/run"
    full = config["nac_dem"]
    return [
        ["pc_align", config["nac_control"], config["sldem_control"],
         "--max-displacement", str(limit), "-o", prefix],
        ["pc_align", full, full, "--max-displacement", "-1", "--num-iterations", "0",
         "--initial-transform", prefix+"-inverse-transform.txt",
         "--save-transformed-source-points", "-o", apply],
        ["point2dem", *config["grid_options"], "-o", apply, apply+"-trans_source.tif"],
    ]


def execute(commands, config, out):
    out.mkdir(parents=True, exist_ok=False)
    (out/"plan.json").write_text(json.dumps({"config": config, "argv": commands}, indent=2))
    for command in commands:
        if "-o" in command:
            Path(command[command.index("-o") + 1]).parent.mkdir(parents=True, exist_ok=True)
        if command[0] == "parallel_stereo":
            Path(command[-1]).parent.mkdir(parents=True, exist_ok=True)
    with (out/"asp.log").open("wb") as log:
        for tool in dict.fromkeys(command[0] for command in commands):
            subprocess.run([tool, "--version"], stdout=log, stderr=subprocess.STDOUT,
                           check=True)
        for command in commands:
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)


def camera_ba_scores(out):
    import rasterio
    rows = []
    for stage in ("initial", "final"):
        path = out / "ba" / f"run-{stage}_residuals_pointmap.csv"
        with path.open() as report:
            rows.append(dict(stage=stage, metric="tie_point_mean_reprojection_px",
                             **metrics(residuals(report))))
    for branch in ("raw", "ba"):
        with rasterio.open(out / branch / "stereo-IntersectionErr.tif") as image:
            if image.count != 1:
                raise ValueError("Expected scalar ASP intersection-error raster")
            raster = image.read(1, masked=True)
            data = raster.compressed()
            if min(data, default=0) < 0:
                raise ValueError("Unexpected negative intersection error")
            rows.append(dict(stage=branch, metric="gridded_ray_gap_m", **metrics(data),
                             grid_cells=raster.size))
    return rows


def lola_residual_scores(rows, control_orbits, check_orbits):
    control, check = validate_orbit_split(control_orbits, check_orbits)
    groups = {}
    for row in rows:
        orbit = row["orbit_id"].strip()
        if orbit in control or orbit not in check:
            raise ValueError(f"Point is not from a declared check orbit: {orbit}")
        if not row["product_id"].strip():
            raise ValueError("Every LOLA point must retain a product_id")
        lola_height = float(row["lola_height_m"])
        dem_height = float(row["dem_height_m"])
        slope = float(row["slope_deg"])
        stage = row["stage"].strip()
        if stage not in {"raw", "aligned"}:
            raise ValueError(f"Invalid LOLA check stage: {stage}")
        if not all(map(math.isfinite, (lola_height, dem_height, slope))) or not 0 <= slope <= 90:
            raise ValueError("Invalid LOLA check sample")
        residual = dem_height - lola_height
        band = "[0,5)" if slope < 5 else "[5,15)" if slope < 15 else "[15,90]"
        for group in ("all", f"orbit:{orbit}", f"slope:{band}"):
            groups.setdefault((stage, group), []).append(residual)
    if not groups:
        raise ValueError("No LOLA check samples")
    result = []
    for (stage, group), values in groups.items():
        median = statistics.median(values)
        row = dict(stage=stage, group=group, **metrics(values))
        row["nmad"] = 1.4826 * statistics.median(abs(value - median) for value in values)
        result.append(row)
    return result


def check_scores(pairs, transform, control_ids):
    if len(transform) != 4 or any(len(row) != 4 for row in transform):
        raise ValueError("Expected ASP 4x4 matrix")
    if (transform[3] != [0, 0, 0, 1]
            or not all(math.isfinite(v) for row in transform for v in row)):
        raise ValueError("Invalid homogeneous transform")
    groups = {}
    seen = set()
    for pair in pairs:
        block = pair["block_id"].strip()
        point = pair["point_id"].strip()
        if not block or not point or block in control_ids or point in seen:
            raise ValueError(f"Invalid or reused check ID: {point} / {block}")
        seen.add(point)
        ref = tuple(float(pair[f"ref_{axis}"]) for axis in "xyz")
        raw = tuple(float(pair[f"src_{axis}"]) for axis in "xyz")
        if not all(map(math.isfinite, (*ref, *raw))) or not all(
                1.6e6 < math.hypot(*xyz) < 1.9e6 for xyz in (ref, raw)):
            raise ValueError("Expected Moon-centered Cartesian coordinates in meters")
        aligned = tuple(sum(a*b for a, b in zip(row, (*raw, 1), strict=True))
                        for row in transform[:3])
        slope = float(pair["slope_deg"])
        if not 0 <= slope <= 90:
            raise ValueError("Expected reference slope in [0, 90] degrees")
        band = "[0,5)" if slope < 5 else "[5,15)" if slope < 15 else "[15,90]"
        for stage, xyz in (("before", raw), ("after", aligned)):
            e, n, u = enu(xyz, ref)
            for name in ("all", band):
                groups.setdefault((stage, name), []).append((e, n, u))
    if not groups:
        raise ValueError("No independent check points")
    rows = []
    for (stage, band), values in groups.items():
        for name, vector in (
            ("east_m", [v[0] for v in values]),
            ("north_m", [v[1] for v in values]),
            ("up_m", [v[2] for v in values]),
            ("horizontal_m", [math.hypot(v[0], v[1]) for v in values]),
        ):
            rows.append(dict(stage=stage, slope_band_deg=band, metric=name,
                             **metrics(vector)))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=[
        "camera-ba", "sldem-spatial-holdout", "lola-orbit-holdout",
        "score-camera-ba", "score-lola-holdout"
    ])
    parser.add_argument("config", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--execute", action="store_true")
    args = parser.parse_args()
    cfg = json.loads(args.config.read_text(encoding="utf-8-sig"))
    if args.action in ("camera-ba", "sldem-spatial-holdout", "lola-orbit-holdout"):
        commands = {
            "camera-ba": camera_ba_commands,
            "sldem-spatial-holdout": sldem_spatial_holdout_commands,
            "lola-orbit-holdout": lola_orbit_holdout_commands,
        }[args.action](cfg, args.out)
        if args.execute:
            execute(commands, cfg, args.out)
        else:
            print(json.dumps(commands, indent=2))
        return
    if args.action == "score-camera-ba":
        rows = camera_ba_scores(args.out)
    else:
        with Path(cfg["lola_check_samples"]).open(newline="", encoding="utf-8-sig") as samples:
            rows = lola_residual_scores(
                csv.DictReader(samples), cfg["control_orbits"], cfg["check_orbits"]
            )
    fields = list(dict.fromkeys(key for row in rows for key in row))
    writer = csv.DictWriter(sys.stdout, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    main()

