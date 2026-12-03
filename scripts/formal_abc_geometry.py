#!/usr/bin/env python3
"""Plan the formal same-pair A/B/C photogrammetric geometry experiment."""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
from pathlib import Path


def choose_isis_reduce_factor(
    samples: int, preferred: int = 16, min_width: int = 400
) -> int:
    """Choose 16x when stable, otherwise 8x; reject narrower inputs."""
    samples = int(samples)
    if samples <= 0 or min_width <= 0:
        raise ValueError("samples and minimum reduced width must be positive")
    for factor in (int(preferred), 8):
        if factor > 0 and samples / factor >= min_width:
            return factor
    raise ValueError(
        f"Cube is too narrow: {samples} samples cannot retain {min_width} px at 8x"
    )


def _projection_options(config: dict, *, dem_grid: bool = False) -> list[str]:
    projection = config["projection"]
    tr = projection.get("dem_tr_m" if dem_grid else "mapproject_tr_m",
                        projection.get("tr_m"))
    options = ["--t_srs", str(projection["t_srs"]), "--tr", str(tr)]
    if projection.get("projwin"):
        options += ["--t_projwin", *map(str, projection["projwin"])]
    return options


def _branch_paths(config: dict, branch: str) -> dict[str, str]:
    root = Path(config["outputs"]["root"])
    branch_root = root / branch
    return {
        "left_map": str(branch_root / "mapproject" / "left_map.tif"),
        "right_map": str(branch_root / "mapproject" / "right_map.tif"),
        "stereo": str(branch_root / "stereo" / "run"),
        "seed": str(root / "seed" / "mapprojection_seed.tif"),
    }


def build_seed_commands(config: dict) -> list[list[str]]:
    """Return the ISIS-preserving coarse-seed command sequence."""
    inputs = config["inputs"]
    seed = config["seed"]
    factor = choose_isis_reduce_factor(
        inputs["samples"],
        seed.get("preferred_reduce_factor", 16),
        seed.get("minimum_reduced_width_px", 400),
    )
    root = Path(config["outputs"]["root"]) / "seed"
    left_reduced = root / "left_reduce.cub"
    right_reduced = root / "right_reduce.cub"
    coarse_prefix = root / "coarse" / "run"
    commands = []
    for cube in (inputs["left_cube"], inputs["right_cube"]):
        commands.append([
            "getkey", f"from={cube}", "grpname=Dimensions", "keyword=Samples"
        ])
    for source, target in (
        (inputs["left_cube"], left_reduced),
        (inputs["right_cube"], right_reduced),
    ):
        commands.append([
            "reduce", f"from={source}", f"to={target}",
            f"sscale={factor}", f"lscale={factor}",
        ])
    commands.append([
        "parallel_stereo", "--alignment-method", "homography",
        "--stereo-algorithm", config["stereo"]["algorithm"],
        "--subpixel-mode", str(config["stereo"]["subpixel_mode"]),
        str(left_reduced), str(right_reduced), str(coarse_prefix),
    ])
    commands.append([
        "point2dem", "--datum", "D_MOON", "--tr",
        str(seed["dem_spacing_m"]), "--errorimage", "-o", str(coarse_prefix),
        f"{coarse_prefix}-PC.tif",
    ])
    return commands


def build_ba_command(config: dict) -> list[str]:
    inputs = config["inputs"]
    seed = str(Path(config["outputs"]["root"]) / "seed" / "mapprojection_seed.tif")
    paths = _branch_paths(config, "A")
    return [
        "bundle_adjust", inputs["left_cube"], inputs["right_cube"],
        "--mapprojected-data", paths["left_map"], paths["right_map"], seed,
        *map(str, config["ba"]["options"]), "-o", config["ba"]["prefix"],
    ]


def build_branch_commands(config: dict, branch: str) -> list[list[str]]:
    """Build symmetric A/B mapproject, stereo, and point2dem commands."""
    if branch not in {"A", "B"}:
        raise ValueError("branch must be A or B")
    inputs = config["inputs"]
    paths = _branch_paths(config, branch)
    adjustment = (["--bundle-adjust-prefix", config["ba"]["prefix"]]
                  if branch == "B" else [])
    map_options = _projection_options(config)
    commands = [
        ["mapproject", *map_options, *adjustment, paths["seed"],
         inputs["left_cube"], paths["left_map"]],
        ["mapproject", *map_options, *adjustment, paths["seed"],
         inputs["right_cube"], paths["right_map"]],
    ]
    stereo = config["stereo"]
    commands.append([
        "parallel_stereo", "--alignment-method", "none",
        "--stereo-algorithm", str(stereo["algorithm"]),
        "--subpixel-mode", str(stereo["subpixel_mode"]),
        "--processes", str(stereo["processes"]),
        "--threads-multiprocess", str(stereo["threads"]),
        *map(str, stereo.get("extra_options", [])), *adjustment,
        paths["left_map"], paths["right_map"], inputs["left_cube"],
        inputs["right_cube"], paths["stereo"], paths["seed"],
    ])
    commands.append([
        "point2dem", *_projection_options(config, dem_grid=True),
        "--datum", "D_MOON", "--errorimage", "--orthoimage", paths["left_map"],
        "-o", paths["stereo"], f"{paths['stereo']}-PC.tif",
    ])
    return commands


def _load_config(config_path: Path) -> tuple[dict, str]:
    raw = config_path.read_bytes()
    return json.loads(raw), hashlib.sha256(raw).hexdigest()


def plan_experiment(config_path: Path) -> dict:
    """Write a command manifest without invoking ISIS or ASP."""
    config_path = Path(config_path)
    config, digest = _load_config(config_path)
    reduce_factor = choose_isis_reduce_factor(
        config["inputs"]["samples"],
        config["seed"].get("preferred_reduce_factor", 16),
        config["seed"].get("minimum_reduced_width_px", 400),
    )
    output_root = Path(config["outputs"]["root"])
    output_root.mkdir(parents=True, exist_ok=True)
    manifest_path = output_root / "plan_manifest.json"
    if manifest_path.exists():
        existing = json.loads(manifest_path.read_text(encoding="utf-8"))
        if existing.get("config_sha256") != digest:
            raise RuntimeError(
                f"Output root is reserved by a different config hash: {manifest_path}"
            )
    manifest = {
        "experiment_id": config["experiment_id"],
        "config": str(config_path),
        "config_sha256": digest,
        "expected_software": config.get("software", {}),
        "seed": {"reduce_factor": reduce_factor,
                 "commands": build_seed_commands(config)},
        "ba": {"command": build_ba_command(config)},
        "branches": {
            branch: {"commands": build_branch_commands(config, branch)}
            for branch in ("A", "B")
        },
        "plan_manifest": str(manifest_path),
        "executed": False,
    }
    manifest_path.write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return manifest


def validate_config(config_path: Path) -> dict:
    config, _ = _load_config(Path(config_path))
    missing = [path for path in (config["inputs"]["left_cube"],
                                 config["inputs"]["right_cube"])
               if not Path(path).is_file()]
    if missing:
        raise FileNotFoundError(f"Missing formal input cube(s): {missing}")
    return plan_experiment(Path(config_path))


def run_stage(config_path: Path, stage: str) -> None:
    manifest = validate_config(config_path)
    if stage == "seed":
        commands = manifest["seed"]["commands"]
    elif stage == "ba":
        commands = [manifest["ba"]["command"]]
    else:
        commands = manifest["branches"][stage]["commands"]
    for command in commands:
        subprocess.run(command, check=True)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="action", required=True)
    for action in ("plan", "validate"):
        child = subparsers.add_parser(action)
        child.add_argument("--config", type=Path, required=True)
    run = subparsers.add_parser("run-stage")
    run.add_argument("--config", type=Path, required=True)
    run.add_argument("--stage", choices=("seed", "ba", "A", "B"), required=True)
    args = parser.parse_args(argv)
    if args.action == "plan":
        print(json.dumps(plan_experiment(args.config), indent=2, ensure_ascii=False))
    elif args.action == "validate":
        print(json.dumps(validate_config(args.config), indent=2, ensure_ascii=False))
    else:
        run_stage(args.config, args.stage)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
