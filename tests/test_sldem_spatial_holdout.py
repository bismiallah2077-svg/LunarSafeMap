import sys
import tempfile
import unittest
from pathlib import Path

try:
    import numpy as np
    import rasterio
    from rasterio.transform import from_origin
except ImportError as exc:
    raise SystemExit(f"SKIP missing dependency: {exc}")

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from prepare_sldem_spatial_holdout import prepare_holdout
from score_sldem_spatial_holdout import score_holdout
from sample_lola_check_points import (
    companion_output_path,
    common_stage_rows,
    sample_check_rows,
    summarize_common_coverage,
)


class SpatialHoldoutPreparationTest(unittest.TestCase):
    def test_lola_companion_outputs_keep_experiment_suffix(self):
        samples = Path("lola_check_samples_translation_only.csv")
        self.assertEqual(
            companion_output_path(samples, "rejections"),
            Path("lola_check_rejections_translation_only.csv"),
        )
        self.assertEqual(
            companion_output_path(samples, "coverage_summary"),
            Path("lola_check_coverage_summary_translation_only.csv"),
        )

    def test_prepare_holdout_writes_disjoint_control_and_check_rasters(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            crs = "+proj=eqc +R=1737400 +units=m +no_defs"
            profile = {
                "driver": "GTiff",
                "width": 10,
                "height": 10,
                "count": 1,
                "dtype": "float32",
                "crs": crs,
                "transform": from_origin(0, 10, 1, 1),
                "nodata": -9999,
            }
            for name in ("nac.tif", "reference.tif"):
                with rasterio.open(root / name, "w", **profile) as dataset:
                    dataset.write(np.arange(100, dtype="float32").reshape(10, 10), 1)

            manifest = prepare_holdout(
                root / "nac.tif",
                root / "reference.tif",
                root / "prepared",
                control_fraction=0.6,
                buffer_m=2,
                reference_resolution_m=2,
            )

            with rasterio.open(manifest["nac_control"]) as control:
                self.assertEqual(control.bounds.right, 5)
            with rasterio.open(manifest["nac_check"]) as check:
                self.assertEqual(check.bounds.left, 7)
            with rasterio.open(manifest["sldem_control"]) as reference:
                self.assertEqual(reference.res, (2, 2))

    def test_score_holdout_reports_raw_and_aligned_residuals(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            profile = {
                "driver": "GTiff",
                "width": 5,
                "height": 5,
                "count": 1,
                "dtype": "float32",
                "crs": "+proj=eqc +R=1737400 +units=m +no_defs",
                "transform": from_origin(0, 10, 2, 2),
                "nodata": -9999,
            }
            for name, value in (("reference.tif", 0), ("raw.tif", 5), ("aligned.tif", 1)):
                with rasterio.open(root / name, "w", **profile) as dataset:
                    dataset.write(np.full((5, 5), value, dtype="float32"), 1)

            rows = score_holdout(root / "raw.tif", root / "aligned.tif",
                                 root / "reference.tif")
            raw = next(row for row in rows if row["stage"] == "raw" and row["slope_band_deg"] == "all")
            aligned = next(row for row in rows if row["stage"] == "aligned" and row["slope_band_deg"] == "all")
            self.assertEqual(raw["mean"], 5)
            self.assertEqual(aligned["mean"], 1)
            self.assertEqual(raw["n"], 25)

    def test_lola_check_sampling_retains_orbit_and_product(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            profile = {
                "driver": "GTiff", "width": 5, "height": 5, "count": 1,
                "dtype": "float32", "crs": "+proj=longlat +R=1737400 +no_defs",
                "transform": from_origin(0, 5, 1, 1), "nodata": -9999,
            }
            with rasterio.open(root / "dem.tif", "w", **profile) as dataset:
                dataset.write(np.full((5, 5), 10, dtype="float32"), 1)
            observation = {
                "partition": "check", "orbit_id": "B1", "product_id": "P1",
                "longitude_deg": "2.5", "latitude_deg": "2.5",
                "radius_m": "1737408", "acquisition_utc": "2020-01-01T00:00:00Z",
                "source_url": "https://pds/P1",
                "source_sha256": "a" * 64, "coordinate_frame": "Moon ME",
                "radius_definition": "center-of-mass radius", "precision_m": "1",
            }
            rows = sample_check_rows([observation], root / "dem.tif", 1737400)
            self.assertEqual(rows[0]["orbit_id"], "B1")
            self.assertEqual(rows[0]["product_id"], "P1")
            self.assertEqual(rows[0]["lola_height_m"], 8)
            self.assertEqual(rows[0]["dem_height_m"], 10)
            self.assertEqual(rows[0]["slope_deg"], 0)
            self.assertEqual(rows[0]["aspect_deg"], 0)

    def test_lola_check_sampling_records_nodata_rejection_and_continues(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            profile = {
                "driver": "GTiff", "width": 6, "height": 6, "count": 1,
                "dtype": "float32", "crs": "+proj=longlat +R=1737400 +no_defs",
                "transform": from_origin(0, 6, 1, 1), "nodata": -9999,
            }
            data = np.full((6, 6), 10, dtype="float32")
            data[1:3, 1:3] = -9999
            with rasterio.open(root / "dem.tif", "w", **profile) as dataset:
                dataset.write(data, 1)
            base = {
                "partition": "check", "orbit_id": "B1", "product_id": "P1",
                "radius_m": "1737408", "acquisition_utc": "2020-01-01T00:00:00Z",
                "source_url": "https://pds/P1", "source_sha256": "a" * 64,
                "coordinate_frame": "Moon ME", "radius_definition": "center-of-mass radius",
                "precision_m": "1",
            }
            observations = [
                dict(base, longitude_deg="1.5", latitude_deg="4.5"),
                dict(base, longitude_deg="4.5", latitude_deg="1.5"),
            ]
            rejections = []
            rows = sample_check_rows(observations, root / "dem.tif", 1737400,
                                     rejections=rejections)
            self.assertEqual(len(rows), 1)
            self.assertEqual(len(rejections), 1)
            self.assertIn("nodata", rejections[0]["reason"].lower())

    def test_lola_rejections_distinguish_outer_envelope_from_internal_hole(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            profile = {
                "driver": "GTiff", "width": 10, "height": 10, "count": 1,
                "dtype": "float32", "crs": "+proj=longlat +R=1737400 +no_defs",
                "transform": from_origin(0, 10, 1, 1), "nodata": -9999,
            }
            data = np.full((10, 10), -9999, dtype="float32")
            data[1:9, 1:9] = 10
            data[4:6, 4:6] = -9999
            with rasterio.open(root / "dem.tif", "w", **profile) as dataset:
                dataset.write(data, 1)
            base = {
                "partition": "check", "orbit_id": "B1", "product_id": "P1",
                "radius_m": "1737408", "acquisition_utc": "2020-01-01T00:00:00Z",
                "source_url": "https://pds/P1", "source_sha256": "a" * 64,
                "coordinate_frame": "Moon ME", "radius_definition": "center-of-mass radius",
                "precision_m": "1",
            }
            observations = [
                dict(base, longitude_deg="0.0", latitude_deg="5.5"),
                dict(base, longitude_deg="4.5", latitude_deg="5.5",
                     acquisition_utc="2020-01-01T00:00:01Z"),
                dict(base, longitude_deg="2.5", latitude_deg="7.5",
                     acquisition_utc="2020-01-01T00:00:02Z"),
            ]
            rejections = []
            rows = sample_check_rows(observations, root / "dem.tif", 1737400,
                                     rejections=rejections)
            self.assertEqual(len(rows), 1)
            self.assertEqual(
                {row["coverage_class"] for row in rejections},
                {"outside_valid_envelope", "inside_valid_envelope_nodata"},
            )

    def test_common_coverage_summary_is_mutually_exclusive(self):
        observations = [
            {"orbit_id": "B1", "product_id": "P1", "acquisition_utc": f"t{i}",
             "longitude_deg": str(i), "latitude_deg": "0"}
            for i in range(3)
        ]
        valid = [{**observations[0], "slope_deg": 0}]
        raw_rejections = [
            {**observations[1], "coverage_class": "outside_valid_envelope"},
            {**observations[2], "coverage_class": "inside_valid_envelope_nodata"},
        ]
        aligned_rejections = [
            {**observations[1], "coverage_class": "outside_valid_envelope"},
            {**observations[2], "coverage_class": "inside_valid_envelope_nodata"},
        ]
        summary = summarize_common_coverage(
            observations, valid, valid, raw_rejections, aligned_rejections
        )
        self.assertEqual(summary, {
            "valid_both": 1,
            "outside_valid_envelope": 1,
            "inside_valid_envelope_nodata": 1,
        })

    def test_lola_before_after_comparison_uses_common_points_only(self):
        base = {"orbit_id": "B1", "product_id": "P1", "longitude_deg": 1,
                "latitude_deg": 2, "acquisition_utc": "2020-01-01T00:00:00Z",
                "slope_deg": 3}
        raw = [{**base, "dem_height_m": 4},
               {**base, "acquisition_utc": "2020-01-01T00:00:01Z", "dem_height_m": 5}]
        aligned = [{**base, "dem_height_m": 1}]
        rows = common_stage_rows(raw, aligned)
        self.assertEqual(len(rows), 2)
        self.assertEqual({row["stage"] for row in rows}, {"raw", "aligned"})
        self.assertEqual({row["acquisition_utc"] for row in rows}, {base["acquisition_utc"]})


if __name__ == "__main__":
    result = unittest.main(exit=False)
    if result.result.wasSuccessful():
        print("RESULT: ALL CHECKS PASSED")
    raise SystemExit(0 if result.result.wasSuccessful() else 1)
