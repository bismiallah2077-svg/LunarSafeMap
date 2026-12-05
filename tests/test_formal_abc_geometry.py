import importlib.util
import json
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
MODULE_PATH = ROOT / "scripts" / "formal_abc_geometry.py"


def load_sut():
    assert MODULE_PATH.exists(), "formal A/B/C planner has not been implemented"
    spec = importlib.util.spec_from_file_location("formal_abc_geometry", MODULE_PATH)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def sample_config(tmp_path):
    return {
        "experiment_id": "formal-rimae-bode-abc-v1",
        "inputs": {
            "left_cube": "data/interim/nac_pair/M1406988604LE_cal.cub",
            "right_cube": "data/interim/nac_pair/M1406995626LE_cal.cub",
            "samples": 5064,
        },
        "outputs": {"root": str(tmp_path / "formal")},
        "seed": {
            "preferred_reduce_factor": 16,
            "minimum_reduced_width_px": 400,
            "dem_spacing_m": 300,
        },
        "projection": {
            "t_srs": "+proj=stere +lat_0=10 +lon_0=354.5 +R=1737400",
            "tr_m": 2,
            "projwin": [0, 0, 1000, 1000],
        },
        "ba": {
            "prefix": str(tmp_path / "formal" / "ba" / "run"),
            "options": ["--datum", "D_MOON", "--tri-weight", "0.1"],
        },
        "stereo": {
            "algorithm": "asp_mgm",
            "subpixel_mode": 9,
            "processes": 2,
            "threads": 4,
            "extra_options": [],
        },
    }


def strip_branch_only_differences(commands, branch):
    normalized = []
    for command in commands:
        row = []
        skip = False
        for token in command:
            if skip:
                skip = False
                continue
            if token == "--bundle-adjust-prefix":
                skip = True
                continue
            row.append(str(token).replace(f"/{branch}/", "/BRANCH/"))
        normalized.append(row)
    return normalized


def test_reduce_factor_uses_eight_for_5064_samples():
    sut = load_sut()
    assert sut.choose_isis_reduce_factor(5064) == 8


def test_reduce_factor_keeps_sixteen_for_wide_cube():
    sut = load_sut()
    assert sut.choose_isis_reduce_factor(10000) == 16


def test_reduce_factor_rejects_cube_too_narrow_even_at_eight():
    sut = load_sut()
    with pytest.raises(ValueError, match="400"):
        sut.choose_isis_reduce_factor(3199)


def test_seed_commands_query_width_then_use_isis_reduce(tmp_path):
    sut = load_sut()
    commands = sut.build_seed_commands(sample_config(tmp_path))
    assert [command[0] for command in commands[:4]] == [
        "getkey", "getkey", "reduce", "reduce"
    ]
    reduce_commands = [command for command in commands if command[0] == "reduce"]
    assert len(reduce_commands) == 2
    assert all("sscale=8" in command and "lscale=8" in command
               for command in reduce_commands)
    assert not any(command[0] in {"gdal_translate", "python", "python3"}
                   for command in commands[:4])


def test_a_and_b_commands_differ_only_by_ba_prefix_and_output_branch(tmp_path):
    sut = load_sut()
    config = sample_config(tmp_path)
    a_commands = sut.build_branch_commands(config, "A")
    b_commands = sut.build_branch_commands(config, "B")
    assert strip_branch_only_differences(a_commands, "A") == \
        strip_branch_only_differences(b_commands, "B")
    assert not any("--bundle-adjust-prefix" in command for command in a_commands)
    assert all(
        "--bundle-adjust-prefix" in command
        for command in b_commands
        if command[0] in {"mapproject", "parallel_stereo"}
    )


def test_mapprojected_stereo_has_required_order_and_no_hole_filling(tmp_path):
    sut = load_sut()
    commands = sut.build_branch_commands(sample_config(tmp_path), "B")
    stereo = next(command for command in commands if command[0] == "parallel_stereo")
    alignment = stereo.index("--alignment-method")
    assert stereo[alignment + 1] == "none"
    single_threads = stereo.index("--threads-singleprocess")
    assert stereo[single_threads + 1] == "4"
    assert stereo[-6].endswith("left_map.tif")
    assert stereo[-5].endswith("right_map.tif")
    assert stereo[-4].endswith("M1406988604LE_cal.cub")
    assert stereo[-3].endswith("M1406995626LE_cal.cub")
    assert stereo[-2].endswith("stereo/run")
    assert stereo[-1].endswith("mapprojection_seed.tif")
    flat = [str(token).lower() for command in commands for token in command]
    assert "--enable-fill-holes" not in flat
    assert "enable-fill-holes" not in flat
    assert "--dem-hole-fill-len" not in flat


def test_plan_writes_manifest_without_executing_external_commands(tmp_path, monkeypatch):
    sut = load_sut()
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps(sample_config(tmp_path)), encoding="utf-8")
    calls = []
    monkeypatch.setattr(sut.subprocess, "run", lambda *args, **kwargs: calls.append(args))
    manifest = sut.plan_experiment(config_path)
    assert calls == []
    assert manifest["seed"]["reduce_factor"] == 8
    assert manifest["config_sha256"]
    assert Path(manifest["plan_manifest"]).exists()


def test_plan_refuses_to_reuse_output_root_with_different_config_hash(tmp_path):
    sut = load_sut()
    config_path = tmp_path / "config.json"
    config = sample_config(tmp_path)
    config_path.write_text(json.dumps(config), encoding="utf-8")
    sut.plan_experiment(config_path)
    config["experiment_id"] = "changed-after-prefix-was-reserved"
    config_path.write_text(json.dumps(config), encoding="utf-8")
    with pytest.raises(RuntimeError, match="config hash"):
        sut.plan_experiment(config_path)


def test_completed_stage_with_matching_hash_is_skipped(tmp_path):
    sut = load_sut()
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps(sample_config(tmp_path)), encoding="utf-8")
    calls = []

    def runner(command, **kwargs):
        calls.append(command)
        return sut.subprocess.CompletedProcess(command, 0)

    first = sut.execute_stage(config_path, "A", runner=runner)
    first_call_count = len(calls)
    second = sut.execute_stage(config_path, "A", runner=runner)
    assert first["status"] == "complete"
    assert second["status"] == "complete"
    assert second["skipped"] is True
    assert len(calls) == first_call_count


def test_stage_passes_frozen_isisdata_to_every_external_command(tmp_path):
    sut = load_sut()
    config = sample_config(tmp_path)
    config["execution"] = {"environment": {"ISISDATA": "/opt/asp/data"}}
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps(config), encoding="utf-8")
    environments = []

    def runner(command, **kwargs):
        environments.append(kwargs["env"])
        return sut.subprocess.CompletedProcess(command, 0)

    sut.execute_stage(config_path, "A", runner=runner)
    assert environments
    assert all(environment["ISISDATA"] == "/opt/asp/data"
               for environment in environments)


def test_failed_stage_resumes_after_last_successful_command(tmp_path):
    sut = load_sut()
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps(sample_config(tmp_path)), encoding="utf-8")
    first_calls = []

    def fail_on_second(command, **kwargs):
        first_calls.append(command)
        if len(first_calls) == 2:
            raise sut.subprocess.CalledProcessError(1, command)
        return sut.subprocess.CompletedProcess(command, 0)

    with pytest.raises(sut.subprocess.CalledProcessError):
        sut.execute_stage(config_path, "A", runner=fail_on_second)
    status_path = tmp_path / "formal" / "stage_status" / "A.json"
    failed = json.loads(status_path.read_text(encoding="utf-8"))
    assert failed["status"] == "failed"
    assert failed["completed_commands"] == 1

    resumed_calls = []

    def succeed(command, **kwargs):
        resumed_calls.append(command)
        return sut.subprocess.CompletedProcess(command, 0)

    complete = sut.execute_stage(config_path, "A", runner=succeed)
    assert complete["status"] == "complete"
    assert len(resumed_calls) == 3



if __name__ == "__main__":
    result = pytest.main(["-q", __file__])
    if result == pytest.ExitCode.OK:
        print("RESULT: ALL CHECKS PASSED")
    raise SystemExit(int(result))

