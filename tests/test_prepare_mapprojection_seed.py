import importlib.util
from pathlib import Path

import numpy as np
import pytest
import rasterio
from rasterio.transform import from_origin

pytestmark = pytest.mark.filterwarnings(
    "ignore:Setting the shape on a NumPy array has been deprecated:DeprecationWarning"
)


ROOT = Path(__file__).resolve().parents[1]
MODULE_PATH = ROOT / "scripts" / "prepare_mapprojection_seed.py"


def load_sut():
    assert MODULE_PATH.exists(), "mapprojection seed cleaner has not been implemented"
    spec = importlib.util.spec_from_file_location("prepare_mapprojection_seed", MODULE_PATH)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def write_dem(path, array):
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        width=array.shape[1],
        height=array.shape[0],
        count=1,
        dtype="float32",
        crs="+proj=eqc +lat_ts=0 +lat_0=0 +lon_0=0 +R=1737400 +units=m",
        transform=from_origin(0, 500, 100, 100),
        nodata=-9999,
    ) as dst:
        dst.write(array.astype("float32"), 1)


def test_seed_removes_spike_fills_nodata_and_expands_extent(tmp_path):
    sut = load_sut()
    source = np.full((5, 5), -700.0, dtype=np.float32)
    source[2, 2] = 100.0
    source[1, 1] = -9999
    input_dem = tmp_path / "coarse.tif"
    write_dem(input_dem, source)
    outputs = sut.prepare_seed_raster(
        input_dem=input_dem,
        output_dir=tmp_path / "seed",
        target_crs="+proj=eqc +lat_ts=0 +lat_0=0 +lon_0=0 +R=1737400 +units=m",
        target_bounds=(-200, -200, 700, 700),
        target_resolution_m=100,
        local_median_window_m=300,
        spike_threshold_m=50,
        smoothing_sigma_px=1,
    )
    with rasterio.open(outputs["seed"]) as dataset:
        seed = dataset.read(1)
        assert dataset.bounds.left <= -200
        assert dataset.bounds.bottom <= -200
        assert dataset.bounds.right >= 700
        assert dataset.bounds.top >= 700
        assert np.isfinite(seed).all()
        assert seed.max() < -650
    with rasterio.open(outputs["clean_mask"]) as dataset:
        assert dataset.read(1).sum() >= 1
    with rasterio.open(outputs["extrapolation_mask"]) as dataset:
        assert dataset.read(1).sum() > 0
    assert outputs["statistics"]["removed_spike_pixels"] >= 1
    assert outputs["statistics"]["remaining_nodata_pixels"] == 0


def test_seed_reprojects_local_stereographic_to_target_eqc(tmp_path):
    sut = load_sut()
    input_dem = tmp_path / "coarse_stere.tif"
    array = np.full((5, 5), -700.0, dtype=np.float32)
    with rasterio.open(
        input_dem, "w", driver="GTiff", width=5, height=5, count=1,
        dtype="float32",
        crs="+proj=stere +lat_0=10 +lon_0=-5.19 +R=1737400 +units=m",
        transform=from_origin(-250, 250, 100, 100), nodata=-9999,
    ) as dst:
        dst.write(array, 1)
    outputs = sut.prepare_seed_raster(
        input_dem=input_dem,
        output_dir=tmp_path / "seed_reprojected",
        target_crs=(
            "+proj=eqc +lat_ts=0 +lat_0=0 +lon_0=354.81 "
            "+R=1737400 +units=m"
        ),
        target_bounds=(-500, 302700, 500, 303700),
        target_resolution_m=100,
        local_median_window_m=300,
        spike_threshold_m=50,
        smoothing_sigma_px=1,
    )
    with rasterio.open(outputs["seed"]) as dataset:
        assert dataset.crs.to_dict()["proj"] == "eqc"
        assert np.isfinite(dataset.read(1)).all()


if __name__ == "__main__":
    result = pytest.main(["-q", __file__])
    if result == pytest.ExitCode.OK:
        print("RESULT: ALL CHECKS PASSED")
    raise SystemExit(int(result))
