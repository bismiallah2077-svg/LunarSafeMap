import csv
import json
import sys
import tempfile
import unittest
import warnings
from pathlib import Path

try:
    import numpy as np
    import rasterio
    from rasterio.crs import CRS
    from rasterio.transform import from_origin
except ImportError as exc:
    raise SystemExit(f"SKIP missing dependency: {exc}")

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from geometry_safety_model import (
    OOFCalibration,
    SafetyParameters,
    aggregate_dem,
    batch_probability_diagnostics,
    calibrate_oof_residuals,
    classify_safety,
    classify_coverage_loss,
    hazard_exceedance_summary,
    potential_false_safe_classes,
    roughness_window_pixels,
    run_core_monte_carlo,
    safety_score,
    sample_correlated_vertical_field,
    shift_dem,
    shift_and_aggregate_dem,
    terrain_metrics,
)
from geometry_safety_propagation import load_config, run_branch, validate_config
from compare_geometry_safety_branches import (
    BranchProducts,
    compare_branches,
    resolve_repository_path,
    transition_matrix,
    validate_branch_set,
)


class GeometrySafetyArrayModelTest(unittest.TestCase):
    def setUp(self):
        self.parameters = SafetyParameters()

    def test_aggregate_dem_uses_physical_support_and_majority_validity(self):
        elevation = np.arange(16, dtype="float64").reshape(4, 4)
        valid = np.ones((4, 4), dtype=bool)
        valid[0, 0] = False

        aggregated, good, pixel_m = aggregate_dem(elevation, valid, 5.0, 10.0)

        np.testing.assert_allclose(aggregated, [[10 / 3, 4.5], [10.5, 12.5]])
        np.testing.assert_array_equal(good, np.ones((2, 2), dtype=bool))
        self.assertEqual(pixel_m, 10.0)

    def test_aggregate_dem_rejects_support_finer_than_native_pixels(self):
        with self.assertRaisesRegex(ValueError, "support"):
            aggregate_dem(np.ones((3, 3)), np.ones((3, 3), dtype=bool), 10.0, 5.0)

    def test_roughness_window_is_fixed_in_metres_not_pixels(self):
        self.assertEqual(roughness_window_pixels(20.0, 180.0), 9)
        self.assertEqual(roughness_window_pixels(59.0, 180.0), 3)

    def test_strict_slope_excludes_half_gradient_at_nodata_edge(self):
        z = np.tile(np.arange(5, dtype=float) * 20, (5, 1))
        valid = np.ones(z.shape, dtype=bool)
        valid[:, -1] = False
        legacy, _, legacy_good = terrain_metrics(z, valid, 20)
        strict, _, strict_good = terrain_metrics(
            z, valid, 20, slope_neighborhood="strict_center")
        self.assertTrue(legacy_good[2, 3])
        self.assertAlmostEqual(legacy[2, 3], np.degrees(np.arctan(0.5)))
        self.assertFalse(strict_good[2, 3])
        self.assertTrue(np.isnan(strict[2, 3]))
        self.assertTrue(strict_good[2, 2])
        self.assertAlmostEqual(strict[2, 2], 45.0)

    def test_coverage_loss_separates_row_span_exterior_from_internal_holes(self):
        footprint_valid = np.array(
            [
                [False, True, True, False, False],
                [False, True, False, True, False],
                [False, False, True, True, False],
            ]
        )
        final_valid = np.array(
            [
                [False, True, False, False, False],
                [False, False, False, True, False],
                [False, False, True, False, False],
            ]
        )

        reason, summary = classify_coverage_loss(footprint_valid, final_valid)

        np.testing.assert_array_equal(
            reason,
            [
                [1, 0, 2, 1, 1],
                [1, 2, 2, 0, 1],
                [1, 1, 0, 2, 1],
            ],
        )
        self.assertEqual(summary["coverage_loss_pixels"], 12)
        self.assertEqual(summary["coverage_outside_envelope_pixels"], 8)
        self.assertEqual(summary["coverage_internal_loss_pixels"], 4)
        self.assertEqual(
            summary["coverage_outside_envelope_pixels"]
            + summary["coverage_internal_loss_pixels"],
            summary["coverage_loss_pixels"],
        )
        self.assertAlmostEqual(summary["coverage_internal_loss_fraction_of_envelope"], 4 / 7)

    def test_hazard_exceedance_summary_separates_slope_roughness_and_overlap(self):
        slope = np.array([[0.0, 6.0, 0.0, 6.0]])
        roughness = np.array([[0.0, 0.0, 2.0, 2.0]])
        valid = np.ones(slope.shape, dtype=bool)

        summary = hazard_exceedance_summary(
            slope, roughness, valid, SafetyParameters()
        )

        self.assertEqual(summary["slope_ge_safe_fraction"], 0.5)
        self.assertEqual(summary["roughness_ge_safe_fraction"], 0.5)
        self.assertEqual(summary["slope_only_ge_safe_fraction"], 0.25)
        self.assertEqual(summary["roughness_only_ge_safe_fraction"], 0.25)
        self.assertEqual(summary["both_ge_safe_fraction"], 0.25)
        self.assertEqual(summary["slope_ge_danger_fraction"], 0.0)
        self.assertEqual(summary["roughness_ge_danger_fraction"], 0.0)

    def test_constant_vertical_offset_preserves_slope_and_roughness(self):
        yy, xx = np.mgrid[:9, :9]
        elevation = 0.2 * xx + 0.1 * yy
        valid = np.ones(elevation.shape, dtype=bool)

        slope_a, rough_a, good_a = terrain_metrics(elevation, valid, 5.0)
        slope_b, rough_b, good_b = terrain_metrics(elevation + 123.4, valid, 5.0)

        np.testing.assert_array_equal(good_a, good_b)
        np.testing.assert_allclose(slope_a[good_a], slope_b[good_b], atol=1e-11)
        np.testing.assert_allclose(rough_a[good_a], rough_b[good_b], atol=1e-11)

    def test_score_and_classification_keep_nodata_out(self):
        slope = np.array([[5.0, 10.0], [15.0, 0.0]])
        rough = np.array([[1.0, 3.0], [5.0, 0.0]])
        crater = np.array([[0.0, 0.0], [0.0, 0.0]])
        valid = np.array([[True, True], [True, False]])

        score = safety_score(slope, rough, crater, valid, self.parameters)
        classes = classify_safety(score, self.parameters.class_edges)

        self.assertAlmostEqual(score[0, 0], 0.0)
        self.assertAlmostEqual(score[0, 1], 0.37988798879887986, places=12)
        self.assertAlmostEqual(score[1, 0], 0.7597759775977597, places=12)
        self.assertTrue(np.isnan(score[1, 1]))
        np.testing.assert_array_equal(classes, [[1, 2], [3, 0]])

    def test_potential_false_safe_classes_only_label_deterministic_safe_pixels(self):
        deterministic = np.array([[1, 1, 1, 1, 2, 0]], dtype="uint8")
        probability = np.array([[0.49, 0.70, 0.92, 0.99, 0.10, np.nan]])
        valid = np.array([[True, True, True, True, True, False]])
        original_valid = valid.copy()

        result = potential_false_safe_classes(deterministic, probability, valid)

        np.testing.assert_array_equal(result, [[1, 2, 3, 4, 0, 0]])
        np.testing.assert_array_equal(valid, original_valid)

    def test_flat_plane_does_not_flip_under_horizontal_shift(self):
        elevation = np.full((15, 15), 100.0)
        valid = np.ones(elevation.shape, dtype=bool)
        crater = np.zeros(elevation.shape)
        slope, rough, good = terrain_metrics(elevation, valid, 5.0)
        base = classify_safety(
            safety_score(slope, rough, crater, good, self.parameters),
            self.parameters.class_edges,
        )

        shifted, shifted_valid = shift_dem(elevation, valid, 4.3, 0.0, 5.0)
        shifted_slope, shifted_rough, shifted_good = terrain_metrics(
            shifted, shifted_valid, 5.0
        )
        moved = classify_safety(
            safety_score(shifted_slope, shifted_rough, crater, shifted_good, self.parameters),
            self.parameters.class_edges,
        )
        common = good & shifted_good

        self.assertGreater(common.sum(), 0)
        np.testing.assert_array_equal(base[common], moved[common])

    def test_positive_north_shift_moves_feature_to_smaller_raster_row(self):
        elevation = np.zeros((7, 7), dtype="float64")
        elevation[4, 3] = 10.0
        shifted, shifted_valid = shift_dem(
            elevation, np.ones(elevation.shape, dtype=bool), 0.0, 5.0, 5.0
        )

        self.assertTrue(shifted_valid[3, 3])
        self.assertEqual(np.unravel_index(np.nanargmax(shifted), shifted.shape), (3, 3))

    def test_horizontal_stress_shifts_native_dem_before_aggregation(self):
        elevation = np.zeros((20, 20), dtype="float64")
        elevation[:, 4] = 100.0
        valid = np.ones(elevation.shape, dtype=bool)

        result, result_valid, result_pixel_m = shift_and_aggregate_dem(
            elevation, valid, 2.0, 10.0, 2.0, 0.0
        )
        shifted_native, shifted_valid = shift_dem(elevation, valid, 2.0, 0.0, 2.0)
        expected, expected_valid, expected_pixel_m = aggregate_dem(
            shifted_native, shifted_valid, 2.0, 10.0
        )
        coarse, coarse_valid, _ = aggregate_dem(elevation, valid, 2.0, 10.0)
        wrong_order, _ = shift_dem(coarse, coarse_valid, 2.0, 0.0, 10.0)

        np.testing.assert_allclose(result, expected, equal_nan=True)
        np.testing.assert_array_equal(result_valid, expected_valid)
        self.assertEqual(result_pixel_m, expected_pixel_m)
        self.assertFalse(np.allclose(result, wrong_order, equal_nan=True))

    def test_safety_score_rejects_negative_weights(self):
        parameters = SafetyParameters(weights=(1.0, -0.1, 0.1))
        with self.assertRaisesRegex(ValueError, "non-negative"):
            safety_score(
                np.zeros((2, 2)),
                np.zeros((2, 2)),
                np.zeros((2, 2)),
                np.ones((2, 2), dtype=bool),
                parameters,
            )

    def test_steep_wall_can_flip_safe_class_under_horizontal_shift(self):
        elevation = np.zeros((21, 21), dtype="float64")
        elevation[:, 10:] = 80.0
        valid = np.ones(elevation.shape, dtype=bool)
        crater = np.zeros(elevation.shape)
        slope, rough, good = terrain_metrics(elevation, valid, 5.0)
        base = classify_safety(
            safety_score(slope, rough, crater, good, self.parameters),
            self.parameters.class_edges,
        )

        shifted, shifted_valid = shift_dem(elevation, valid, 4.3, 0.0, 5.0)
        moved_slope, moved_rough, moved_good = terrain_metrics(
            shifted, shifted_valid, 5.0
        )
        moved = classify_safety(
            safety_score(moved_slope, moved_rough, crater, moved_good, self.parameters),
            self.parameters.class_edges,
        )
        common = good & moved_good

        self.assertGreater(np.sum((base == 1) & (moved != 1) & common), 0)


class OOFCalibrationAndMonteCarloTest(unittest.TestCase):
    @staticmethod
    def synthetic_rows(orbits=("A", "B", "C"), points=32, outlier=True):
        rows = []
        biases = {orbit: bias for orbit, bias in zip(orbits, (1.0, -1.0, 0.5, 2.0))}
        for orbit_index, orbit in enumerate(orbits):
            for point_index in range(points):
                residual = (
                    biases[orbit]
                    + 2.0 * np.sin(point_index / 3.0)
                    + 0.5 * np.cos(point_index / 7.0)
                )
                if outlier and orbit == orbits[0] and point_index == points // 2:
                    residual += 100.0
                lola = -900.0 + point_index
                rows.append({
                    "orbit_id": orbit,
                    "longitude_deg": str(354.0 + 0.15 * orbit_index),
                    "latitude_deg": str(9.0 + 0.0008 * point_index),
                    "acquisition_utc": f"2020-01-01T00:00:{point_index:02d}Z",
                    "lola_height_m": str(lola),
                    "dem_height_m": str(lola + residual),
                })
        return rows

    def test_calibration_keeps_complete_orbit_medians_and_filters_core_outlier(self):
        rows = self.synthetic_rows()

        calibration = calibrate_oof_residuals(rows)

        self.assertEqual(calibration.orbit_ids, ("A", "B", "C"))
        self.assertEqual(len(calibration.orbit_medians_m), 3)
        self.assertEqual(calibration.total_points, 96)
        self.assertLess(calibration.core_points, calibration.total_points)
        self.assertGreater(calibration.correlation_length_m, 0)
        self.assertTrue(np.isfinite(calibration.semivariogram_sill_m2))

    def test_calibration_rejects_fewer_than_three_complete_orbits(self):
        with self.assertRaisesRegex(ValueError, "three.*Orbit"):
            calibrate_oof_residuals(self.synthetic_rows(orbits=("A", "B")))

    def test_calibration_rejects_degenerate_centered_residuals(self):
        rows = []
        for orbit_index, orbit in enumerate(("A", "B", "C")):
            for point_index in range(12):
                lola = -1000.0 + point_index
                rows.append({
                    "orbit_id": orbit,
                    "longitude_deg": str(354.0 + orbit_index * 0.1),
                    "latitude_deg": str(9.0 + point_index * 0.001),
                    "acquisition_utc": str(point_index),
                    "lola_height_m": str(lola),
                    "dem_height_m": str(lola + orbit_index),
                })
        with self.assertRaisesRegex(ValueError, "semivariogram|variation"):
            calibrate_oof_residuals(rows)

    def test_correlated_field_is_reproducible_and_matches_target_nmad(self):
        calibration = calibrate_oof_residuals(self.synthetic_rows(outlier=False))
        valid = np.ones((128, 128), dtype=bool)

        field_a = sample_correlated_vertical_field(
            valid.shape, valid, 10.0, calibration, np.random.default_rng(42)
        )
        field_b = sample_correlated_vertical_field(
            valid.shape, valid, 10.0, calibration, np.random.default_rng(42)
        )
        nmad = 1.4826 * np.median(np.abs(field_a[valid] - np.median(field_a[valid])))

        np.testing.assert_array_equal(field_a, field_b)
        self.assertAlmostEqual(nmad, 2.696, places=6)

    def test_orbit_medians_are_diagnostic_only_and_do_not_change_sampled_field(self):
        calibration = calibrate_oof_residuals(self.synthetic_rows(outlier=False))
        shifted_medians = OOFCalibration(
            **{
                **calibration.__dict__,
                "orbit_medians_m": (-1000.0, 250.0, 9000.0),
            }
        )
        valid = np.ones((32, 32), dtype=bool)

        field_a = sample_correlated_vertical_field(
            valid.shape, valid, 10.0, calibration, np.random.default_rng(9)
        )
        field_b = sample_correlated_vertical_field(
            valid.shape, valid, 10.0, shifted_medians, np.random.default_rng(9)
        )

        np.testing.assert_array_equal(field_a, field_b)

    def test_correlated_field_does_not_wrap_opposite_grid_edges_together(self):
        calibration = OOFCalibration(
            orbit_ids=("A", "B", "C"),
            orbit_medians_m=(0.0, 0.0, 0.0),
            target_nmad_m=1.0,
            correlation_length_m=5.0,
            semivariogram_sill_m2=1.0,
            total_points=3,
            core_points=3,
            lag_bin_count=3,
            fit_rmse_m2=0.0,
        )
        rng = np.random.default_rng(3)
        first_edge = []
        last_edge = []
        valid = np.ones((32, 64), dtype=bool)
        for _ in range(64):
            field = sample_correlated_vertical_field(
                valid.shape, valid, 1.0, calibration, rng
            )
            first_edge.extend(field[:, 0])
            last_edge.extend(field[:, -1])

        edge_correlation = float(np.corrcoef(first_edge, last_edge)[0, 1])
        self.assertLess(abs(edge_correlation), 0.30)

    def test_monte_carlo_same_seed_reproduces_counts_exactly(self):
        calibration = calibrate_oof_residuals(self.synthetic_rows(outlier=False))
        yy, xx = np.mgrid[:25, :25]
        elevation = 0.2 * xx + 0.1 * yy
        valid = np.ones(elevation.shape, dtype=bool)
        crater = np.zeros(elevation.shape)

        a = run_core_monte_carlo(
            elevation, valid, 10.0, crater, calibration, SafetyParameters(), 6, 7
        )
        b = run_core_monte_carlo(
            elevation, valid, 10.0, crater, calibration, SafetyParameters(), 6, 7
        )

        np.testing.assert_array_equal(a.safe_counts, b.safe_counts)
        np.testing.assert_array_equal(a.valid_counts, b.valid_counts)
        np.testing.assert_array_equal(a.probability_safe, b.probability_safe)
        self.assertGreaterEqual(np.nanmin(a.probability_safe), 0.0)
        self.assertLessEqual(np.nanmax(a.probability_safe), 1.0)

    def test_zero_error_one_draw_exactly_reproduces_deterministic_class(self):
        calibration = OOFCalibration(
            orbit_ids=("A", "B", "C"),
            orbit_medians_m=(0.0, 0.0, 0.0),
            target_nmad_m=0.0,
            correlation_length_m=20.0,
            semivariogram_sill_m2=1.0,
            total_points=3,
            core_points=3,
            lag_bin_count=3,
            fit_rmse_m2=0.0,
        )
        elevation = np.zeros((15, 15), dtype="float64")
        valid = np.ones(elevation.shape, dtype=bool)
        crater = np.zeros(elevation.shape)

        result = run_core_monte_carlo(
            elevation,
            valid,
            5.0,
            crater,
            calibration,
            SafetyParameters(roughness_window_m=15.0),
            1,
            99,
        )

        expected = (result.deterministic_class == 1) & result.valid_mask
        np.testing.assert_array_equal(result.safe_counts.astype(bool), expected)
        np.testing.assert_array_equal(result.valid_counts.astype(bool), result.valid_mask)
        self.assertTrue(np.isnan(result.batch_probability_diff_p95))
        self.assertTrue(np.isnan(result.batch_probability_diff_p99))
        self.assertTrue(np.isnan(result.batch_safe_fraction_difference))

    def test_two_zero_error_batches_have_zero_probability_difference(self):
        calibration = OOFCalibration(
            orbit_ids=("A", "B", "C"),
            orbit_medians_m=(0.0, 0.0, 0.0),
            target_nmad_m=0.0,
            correlation_length_m=20.0,
            semivariogram_sill_m2=1.0,
            total_points=3,
            core_points=3,
            lag_bin_count=3,
            fit_rmse_m2=0.0,
        )
        elevation = np.zeros((15, 15), dtype="float64")
        valid = np.ones(elevation.shape, dtype=bool)
        result = run_core_monte_carlo(
            elevation,
            valid,
            5.0,
            np.zeros(elevation.shape),
            calibration,
            SafetyParameters(roughness_window_m=15.0),
            4,
            99,
        )

        self.assertEqual(result.batch_probability_diff_p95, 0.0)
        self.assertEqual(result.batch_probability_diff_p99, 0.0)
        self.assertEqual(result.batch_safe_fraction_difference, 0.0)

    def test_batch_convergence_is_not_controlled_by_one_pixel_linf_outlier(self):
        first_safe = np.zeros((10, 10), dtype="uint32")
        second_safe = np.zeros((10, 10), dtype="uint32")
        first_valid = np.ones((10, 10), dtype="uint32")
        second_valid = np.ones((10, 10), dtype="uint32")
        second_safe[0, 0] = 1

        diagnostics = batch_probability_diagnostics(
            first_safe, first_valid, second_safe, second_valid
        )

        self.assertEqual(diagnostics.probability_diff_p95, 0.0)
        self.assertGreater(diagnostics.probability_diff_p99, 0.0)
        self.assertAlmostEqual(diagnostics.safe_fraction_difference, 0.01)


class GeometrySafetyRasterRunnerTest(unittest.TestCase):
    @staticmethod
    def write_fixture(root: Path, *, orbit_count=3) -> Path:
        crs = "+proj=eqc +R=1737400 +units=m +no_defs"
        profile = {
            "driver": "GTiff",
            "width": 30,
            "height": 30,
            "count": 1,
            "dtype": "float32",
            "crs": crs,
            "transform": from_origin(1000, 2000, 5, 5),
            "nodata": -9999.0,
        }
        yy, xx = np.mgrid[:30, :30]
        dem = (0.1 * xx + 0.05 * yy).astype("float32")
        dem[4:6, 4:6] = -9999.0
        crater = np.zeros((30, 30), dtype="float32")
        crater[15:18, 15:18] = 1.0
        for path, data in ((root / "dem.tif", dem), (root / "crater.tif", crater)):
            with rasterio.open(path, "w", **profile) as dataset:
                dataset.write(data, 1)

        rows = OOFCalibrationAndMonteCarloTest.synthetic_rows(
            orbits=("A", "B", "C")[:orbit_count], points=24, outlier=False
        )
        oof_path = root / "oof.csv"
        with oof_path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)

        config = {
            "branch_id": "P_current_nac",
            "preliminary": True,
            "dem_path": str(root / "dem.tif"),
            "crater_hazard_path": str(root / "crater.tif"),
            "oof_samples_csv": str(oof_path),
            "output_dir": str(root / "result"),
            "supports_m": [10.0],
            "draws": 2,
            "seed": 17,
            "target_nmad_m": 2.696,
            "horizontal_shift_magnitudes": [0.0, 2.0, 4.3],
            "horizontal_azimuths_deg": [0.0, 90.0, 180.0, 270.0],
            "safety_parameters": {
                "weights": [0.5499, 0.2098, 0.2402],
                "slope_limits_deg": [5.0, 15.0],
                "roughness_limits_m": [1.0, 5.0],
                "class_edges": [0.33, 0.66],
                "roughness_window_m": 30.0,
            },
        }
        config_path = root / "config.json"
        config_path.write_text(json.dumps(config), encoding="utf-8")
        return config_path

    def test_preliminary_config_must_use_distinct_preliminary_branch_name(self):
        config = {
            "branch_id": "A",
            "preliminary": True,
            "supports_m": [20],
            "draws": 2,
            "seed": 1,
            "dem_path": "dem.tif",
            "crater_hazard_path": "crater.tif",
            "oof_samples_csv": "oof.csv",
            "output_dir": "out",
        }
        with self.assertRaisesRegex(ValueError, "P_current_nac"):
            validate_config(config)

    def test_formal_config_rejects_unknown_branch(self):
        config = {
            "branch_id": "D",
            "preliminary": False,
            "supports_m": [20],
            "draws": 2,
            "seed": 1,
            "dem_path": "dem.tif",
            "crater_hazard_path": "crater.tif",
            "oof_samples_csv": "oof.csv",
            "output_dir": "out",
        }
        with self.assertRaisesRegex(ValueError, "A, B, or C"):
            validate_config(config)

    def test_formal_config_requires_at_least_five_hundred_draws(self):
        config = {
            "branch_id": "C",
            "preliminary": False,
            "supports_m": [20],
            "draws": 499,
            "seed": 1,
            "dem_path": "dem.tif",
            "crater_hazard_path": "crater.tif",
            "oof_samples_csv": "oof.csv",
            "output_dir": "out",
        }
        with self.assertRaisesRegex(ValueError, "500"):
            validate_config(config)

    def test_formal_probability_runner_only_accepts_registered_branch_c(self):
        config = {
            "branch_id": "A",
            "preliminary": False,
            "supports_m": [20],
            "draws": 500,
            "seed": 1,
            "dem_path": "dem.tif",
            "crater_hazard_path": "crater.tif",
            "oof_samples_csv": "oof.csv",
            "output_dir": "out",
        }
        with self.assertRaisesRegex(ValueError, "only.*C|C.*only"):
            validate_config(config)

    def test_runner_writes_bounded_products_and_hashed_manifest(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            config_path = self.write_fixture(root)

            result = run_branch(config_path)

            scale = root / "result" / "support_10m"
            expected = {
                "deterministic_score.tif",
                "deterministic_class.tif",
                "prob_safe_core.tif",
                "potential_false_safe_class.tif",
                "horizontal_flip_any.tif",
                "horizontal_flip_fraction.tif",
                "known_gross_error_mask.tif",
                "steep_geometry_sensitivity_mask.tif",
                "coverage_loss_mask.tif",
                "coverage_loss_reason.tif",
                "horizontal_stress_summary.csv",
                "summary.csv",
            }
            self.assertTrue(expected.issubset({path.name for path in scale.iterdir()}))
            self.assertEqual(result["branch_id"], "P_current_nac")
            self.assertTrue(result["preliminary"])
            summary = result["supports"]["support_10m"]
            self.assertIn("slope_ge_safe_fraction", summary)
            self.assertIn("roughness_ge_safe_fraction", summary)
            self.assertIn("batch_probability_diff_p95", summary)
            self.assertIn("batch_safe_fraction_difference", summary)
            self.assertNotIn("batch_probability_max_difference", summary)
            self.assertEqual(
                summary["coverage_outside_envelope_pixels"]
                + summary["coverage_internal_loss_pixels"],
                summary["coverage_loss_pixels"],
            )
            with (scale / "horizontal_stress_summary.csv").open() as stream:
                stress_rows = list(csv.DictReader(stream))
            self.assertEqual({float(row["magnitude_m"]) for row in stress_rows}, {2.0, 4.3})
            with rasterio.open(scale / "prob_safe_core.tif") as dataset:
                self.assertEqual((dataset.height, dataset.width), (15, 15))
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", DeprecationWarning)
                    probability = dataset.read(1)
                probability_valid = probability != dataset.nodata
                probability = probability[probability_valid]
                self.assertEqual(dataset.res, (10.0, 10.0))
                self.assertGreater(probability.size, 0)
                self.assertGreaterEqual(float(probability.min()), 0.0)
                self.assertLessEqual(float(probability.max()), 1.0)
            with rasterio.open(scale / "coverage_loss_mask.tif") as dataset:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", DeprecationWarning)
                    coverage_loss = dataset.read(1).astype(bool)
            np.testing.assert_array_equal(coverage_loss, ~probability_valid)
            with rasterio.open(scale / "coverage_loss_reason.tif") as dataset:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", DeprecationWarning)
                    coverage_reason = dataset.read(1)
            np.testing.assert_array_equal(coverage_reason > 0, coverage_loss)
            for name in ("horizontal_flip_any.tif", "steep_geometry_sensitivity_mask.tif"):
                with rasterio.open(scale / name) as dataset:
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore", DeprecationWarning)
                        mask = dataset.read(1)
                    self.assertTrue(np.all(mask[~probability_valid] == dataset.nodata))
            manifest = json.loads((root / "result" / "run_manifest.json").read_text())
            self.assertTrue(manifest["preliminary"])
            self.assertEqual(manifest["branch_id"], "P_current_nac")
            self.assertEqual(manifest["configuration"]["supports_m"], [10.0])
            self.assertIn("scipy", manifest["software"])
            self.assertEqual(len(manifest["inputs"]["dem"]["sha256"]), 64)
            self.assertIn("support_10m/prob_safe_core.tif", manifest["outputs"])
            self.assertEqual(len(manifest["outputs"]["support_10m/prob_safe_core.tif"]), 64)

    def test_runner_refuses_probability_run_when_oof_calibration_is_not_independent(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            config_path = self.write_fixture(root, orbit_count=2)
            with self.assertRaisesRegex(ValueError, "three.*Orbit"):
                run_branch(config_path)


class GeometrySafetyBranchComparisonTest(unittest.TestCase):
    def test_comparison_relative_paths_resolve_from_repository_root(self):
        self.assertEqual(
            resolve_repository_path("outputs/geometry/A", Path("/repo")),
            Path("/repo/outputs/geometry/A"),
        )

    @staticmethod
    def product(
        branch_id="A",
        *,
        preliminary=False,
        shape=(2, 2),
        transform=None,
        crs=None,
        support_m=20.0,
        probability=True,
    ):
        transform = transform or from_origin(0, 40, 20, 20)
        crs = crs or CRS.from_string("+proj=eqc +R=1737400 +units=m +no_defs")
        classes = np.ones(shape, dtype="uint8")
        return BranchProducts(
            branch_id=branch_id,
            preliminary=preliminary,
            support_m=support_m,
            crs=crs,
            transform=transform,
            deterministic_class=classes,
            probability_safe=(np.ones(shape, dtype="float32") if probability else None),
            valid_mask=np.ones(shape, dtype=bool),
            directory=Path(branch_id),
        )

    def test_branch_set_requires_all_formal_abc_products(self):
        with self.assertRaisesRegex(ValueError, "A.*B.*C"):
            validate_branch_set({"A": self.product("A"), "B": self.product("B")})
        branches = {name: self.product(name) for name in "ABC"}
        branches["B"] = self.product("B", preliminary=True)
        with self.assertRaisesRegex(ValueError, "preliminary"):
            validate_branch_set(branches)

    def test_branch_c_probability_is_required_but_a_and_b_are_deterministic_only(self):
        branches = {
            "A": self.product("A", probability=False),
            "B": self.product("B", probability=False),
            "C": self.product("C", probability=True),
        }
        validate_branch_set(branches)
        branches["C"] = self.product("C", probability=False)
        with self.assertRaisesRegex(ValueError, "branch C.*probability"):
            validate_branch_set(branches)

    def test_branch_set_rejects_shape_crs_transform_and_support_mismatches(self):
        variants = (
            self.product("C", shape=(3, 2)),
            self.product("C", crs=CRS.from_epsg(3857)),
            self.product("C", transform=from_origin(1, 40, 20, 20)),
            self.product("C", support_m=60.0),
        )
        for product in variants:
            with self.subTest(product=product):
                branches = {"A": self.product("A"), "B": self.product("B"), "C": product}
                with self.assertRaisesRegex(ValueError, "grid|support|CRS|transform|shape"):
                    validate_branch_set(branches)

    def test_transition_matrix_counts_only_common_valid_class_pairs(self):
        source = np.array([[1, 1, 2], [3, 0, 2]], dtype="uint8")
        target = np.array([[1, 2, 1], [3, 2, 3]], dtype="uint8")
        common = np.array([[True, True, True], [True, True, False]])

        matrix = transition_matrix(source, target, common)

        np.testing.assert_array_equal(matrix, [[1, 1, 0], [1, 0, 0], [0, 0, 1]])

    @staticmethod
    def write_branch(
        root: Path,
        branch_id: str,
        classes: np.ndarray,
        probability: np.ndarray | None,
    ):
        branch = root / branch_id
        scale = branch / "support_10m"
        scale.mkdir(parents=True)
        profile = {
            "driver": "GTiff",
            "width": 2,
            "height": 2,
            "count": 1,
            "crs": "+proj=eqc +R=1737400 +units=m +no_defs",
            "transform": from_origin(0, 20, 10, 10),
        }
        with rasterio.open(scale / "deterministic_class.tif", "w", dtype="uint8", nodata=0, **profile) as ds:
            ds.write(classes.astype("uint8"), 1)
        if probability is not None:
            with rasterio.open(scale / "prob_safe_core.tif", "w", dtype="float32", nodata=-9999, **profile) as ds:
                ds.write(probability.astype("float32"), 1)
        (branch / "run_manifest.json").write_text(json.dumps({
            "branch_id": branch_id,
            "preliminary": False,
        }), encoding="utf-8")
        return branch

    def test_compare_branches_writes_deterministic_transitions_and_c_only_risk(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            classes = {
                "A": np.array([[1, 1], [2, 3]]),
                "B": np.array([[1, 2], [2, 3]]),
                "C": np.array([[2, 2], [1, 3]]),
            }
            probabilities = {
                "A": np.array([[0.9, 0.8], [0.4, 0.1]]),
                "B": np.array([[0.95, 0.7], [0.5, 0.2]]),
                "C": np.array([[0.6, 0.6], [0.8, 0.3]]),
            }
            branches = {
                name: str(
                    self.write_branch(
                        root,
                        name,
                        classes[name],
                        probabilities[name] if name == "C" else None,
                    )
                )
                for name in "ABC"
            }
            candidates_path = root / "candidates.csv"
            with candidates_path.open("w", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, fieldnames=("label", "row", "col"))
                writer.writeheader()
                writer.writerow({"label": "site-1", "row": 0, "col": 0})
            config = {
                "branches": branches,
                "support_m": 10.0,
                "output_dir": str(root / "comparison"),
                "candidate_sites_csv": str(candidates_path),
                "candidate_window_km": 0.01,
            }
            config_path = root / "compare.json"
            config_path.write_text(json.dumps(config), encoding="utf-8")

            result = compare_branches(config_path)

            self.assertEqual(result["common_valid_pixels"], 4)
            self.assertEqual(result["transitions"]["A_to_B"], [[1, 1, 0], [0, 1, 0], [0, 0, 1]])
            self.assertEqual(result["transitions"]["B_to_C"], [[0, 1, 0], [1, 1, 0], [0, 0, 1]])
            self.assertEqual(result["transitions"]["A_to_C"], [[0, 2, 0], [1, 0, 0], [0, 0, 1]])
            self.assertFalse((root / "comparison" / "probability_difference_B_minus_A.tif").exists())
            self.assertTrue((root / "comparison" / "transition_matrices.csv").is_file())
            self.assertTrue((root / "comparison" / "candidate_site_statistics.csv").is_file())
            self.assertEqual(len(result["candidate_sites"]), 3)
            by_branch = {row["branch_id"]: row for row in result["candidate_sites"]}
            self.assertTrue(np.isnan(by_branch["A"]["mean_probability"]))
            self.assertTrue(np.isnan(by_branch["B"]["mean_probability"]))
            self.assertEqual(by_branch["C"]["mean_probability"], 0.6)
            self.assertEqual(by_branch["A"]["deterministic_safe_fraction"], 1.0)
            self.assertEqual(by_branch["C"]["deterministic_safe_fraction"], 0.0)
            self.assertEqual(result["probability_branch"], "C")


if __name__ == "__main__":
    result = unittest.main(exit=False)
    if result.result.wasSuccessful():
        print("RESULT: ALL CHECKS PASSED")
    raise SystemExit(0 if result.result.wasSuccessful() else 1)
