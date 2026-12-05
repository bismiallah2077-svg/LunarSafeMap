import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from geometry_experiment import (
    camera_ba_commands,
    enu,
    lola_residual_scores,
    lola_orbit_holdout_commands,
    metrics,
    residuals,
    sldem_spatial_holdout_commands,
    split_holdout_bounds,
    validate_orbit_split,
)
from prepare_lola_orbit_holdout import partition_rows
from normalize_ode_lola_rdr import load_products, normalize_rows
from analyze_lola_holdout import (
    compare_alignment_models,
    nuth_kaab_fit,
    signed_residual_diagnostics,
)
from diagnose_lola_tail_physics import classify_tail_evidence
from analyze_lola_three_fold import (
    orbit_spectrum_values,
    parse_control_transform_log,
    robust_residual_metrics,
    validate_three_fold_design,
)


class GeometryTest(unittest.TestCase):
    def test_tail_physics_separates_preexisting_dem_blunder_from_steep_shift(self):
        self.assertEqual(
            classify_tail_evidence(
                raw_residual_m=850,
                aligned_residual_m=840,
                slope_deg=30,
                coarse_reference_residual_m=9,
            ),
            "preexisting_nac_gross_disagreement",
        )
        self.assertEqual(
            classify_tail_evidence(
                raw_residual_m=3,
                aligned_residual_m=95,
                slope_deg=80,
                coarse_reference_residual_m=5,
            ),
            "steep_slope_transform_sensitivity",
        )

    def test_three_fold_design_holds_every_orbit_out_once(self):
        folds = [
            {"fold_id": "a", "control_orbits": list("EFGHIJKL"),
             "check_orbits": list("ABCD")},
            {"fold_id": "b", "control_orbits": list("ABCDIJKL"),
             "check_orbits": list("EFGH")},
            {"fold_id": "c", "control_orbits": list("ABCDEFGH"),
             "check_orbits": list("IJKL")},
        ]
        self.assertEqual(validate_three_fold_design(folds), set("ABCDEFGHIJKL"))

    def test_three_fold_design_rejects_reused_check_orbit(self):
        folds = [
            {"fold_id": "a", "control_orbits": list("EFGHIJKL"),
             "check_orbits": list("ABCD")},
            {"fold_id": "b", "control_orbits": list("BCDEIJKL"),
             "check_orbits": list("AFGH")},
            {"fold_id": "c", "control_orbits": list("ABCDEFGH"),
             "check_orbits": list("IJKL")},
        ]
        with self.assertRaisesRegex(ValueError, "exactly once"):
            validate_three_fold_design(folds)

    def test_control_log_maps_ned_euler_to_pitch_roll_yaw(self):
        parsed = parse_control_transform_log(
            "Translation vector (North-East-Down, meters): Vector3(-34,0.2,-0.5)\n"
            "Maximum displacement of points between clouds: 38.7 m\n"
            "Euler angles (North-East-Down, degrees): Vector3(-0.047,-0.005,-0.033)\n"
        )
        self.assertEqual(parsed["translation_north_m"], -34)
        self.assertEqual(parsed["pitch_east_deg"], -0.005)
        self.assertEqual(parsed["roll_north_deg"], -0.047)
        self.assertEqual(parsed["yaw_down_deg"], -0.033)

    def test_robust_residual_metrics_reports_p95_and_nmad(self):
        result = robust_residual_metrics([-2, -1, 0, 1, 20])
        self.assertEqual(result["n"], 5)
        self.assertAlmostEqual(result["median_m"], 0)
        self.assertAlmostEqual(result["nmad_m"], 1.4826)
        self.assertGreater(result["p95_abs_m"], 16)

    def test_orbit_spectrum_uses_aggregated_mean_metric_field(self):
        x, y, weights = orbit_spectrum_values([
            {"candidate_mean_longitude_deg": "354.7", "mean_m": "-1.5", "used_n": "400"},
            {"candidate_mean_longitude_deg": "354.9", "mean_m": "2.0", "used_n": "100"},
        ])
        self.assertEqual(list(x), [354.7, 354.9])
        self.assertEqual(list(y), [-1.5, 2.0])
        self.assertEqual(list(weights), [20.0, 10.0])

    def test_residual_excludes_gcp(self):
        report = ["# lon, lat, height_above_datum, mean_residual, num_observations",
                  "0,0,2,0.25,2", "# GCP", "0,0,2,9,2"]
        self.assertEqual(residuals(report), [0.25])

    def test_local_errors_at_equator(self):
        east, north, up = enu((1737402, 3, 4), (1737400, 0, 0))
        self.assertEqual((east, north, up), (3, 4, 2))
        self.assertEqual(metrics([east, north])["rmse"], (12.5)**0.5)

    def test_camera_ba_keeps_stereo_settings_equal_between_branches(self):
        config = {
            "inputs": ["left.cub", "right.cub", "left.json", "right.json"],
            "ba_options": ["--datum", "D_MOON"],
            "stereo_options": ["--stereo-algorithm", "asp_mgm"],
            "grid_options": ["--tr", "4"],
        }
        commands = camera_ba_commands(config, Path("run"))
        raw, adjusted = commands[1], commands[3]
        self.assertEqual(raw[:-1], adjusted[:-3])
        self.assertEqual(adjusted[-3:-1], ["--bundle-adjust-prefix", "run/ba/run"])

    def test_lola_holdout_uses_dense_nac_as_reference_and_inverse_for_nac(self):
        config = {
            "nac_dem": "nac-dem.tif",
            "lola_control_points": "lola-control.csv",
            "lola_check_points": "lola-check.csv",
            "control_orbits": ["A1", "A2"],
            "check_orbits": ["B1"],
            "csv_format": "1:lon 2:lat 3:radius_m",
            "datum": "D_MOON",
            "max_displacement_m": 100,
            "grid_options": ["--tr", "4"],
        }
        commands = lola_orbit_holdout_commands(config, Path("run"))
        self.assertEqual(commands[0][:3], ["pc_align", "nac-dem.tif", "lola-control.csv"])
        self.assertIn("1:lon 2:lat 3:radius_m", commands[0])
        self.assertEqual(commands[0][-2:], ["-o", "run/control/run"])
        self.assertEqual(commands[1][:3], ["pc_align", "nac-dem.tif", "nac-dem.tif"])
        self.assertIn("--num-iterations", commands[1])
        self.assertEqual(commands[1][commands[1].index("--num-iterations") + 1], "0")
        self.assertEqual(
            commands[1][commands[1].index("--initial-transform") + 1],
            "run/control/run-inverse-transform.txt",
        )

    def test_lola_holdout_can_lock_rotation_for_translation_only(self):
        config = {
            "nac_dem": "nac-dem.tif",
            "lola_control_points": "lola-control.csv",
            "control_orbits": ["A1"],
            "check_orbits": ["B1"],
            "csv_format": "1:lon 2:lat 3:radius_m",
            "datum": "D_MOON",
            "max_displacement_m": 100,
            "grid_options": ["--tr", "4"],
            "compute_translation_only": True,
        }
        commands = lola_orbit_holdout_commands(config, Path("run"))
        self.assertIn("--compute-translation-only", commands[0])
        self.assertNotIn("--compute-translation-only", commands[1])

    def test_nuth_kaab_fit_recovers_synthetic_horizontal_shift(self):
        rows = []
        for aspect, residual in ((0, 5), (90, 6), (180, -1), (270, -2)):
            rows.append({
                "stage": "aligned", "slope_deg": "45", "aspect_deg": str(aspect),
                "lola_height_m": "0", "dem_height_m": str(residual),
            })
        fit = nuth_kaab_fit(rows, "aligned")
        self.assertAlmostEqual(fit["vertical_bias_m"], 2)
        self.assertAlmostEqual(fit["north_component_m"], 3)
        self.assertAlmostEqual(fit["east_component_m"], 4)
        self.assertAlmostEqual(fit["horizontal_magnitude_m"], 5)
        self.assertAlmostEqual(fit["r_squared"], 1)

    def test_alignment_model_comparison_uses_one_common_point_set(self):
        def row(point, height):
            return {
                "stage": "aligned", "orbit_id": "B1", "product_id": "P1",
                "acquisition_utc": point, "longitude_deg": "1", "latitude_deg": "2",
                "lola_height_m": "0", "dem_height_m": str(height),
            }
        models = {
            "rigid_6dof": [row("common", 1), row("rigid-only", 99)],
            "translation_only": [row("common", 3)],
        }
        comparison = compare_alignment_models(models)
        self.assertEqual({entry["n"] for entry in comparison}, {1})
        self.assertEqual(
            {entry["model"]: entry["mean"] for entry in comparison},
            {"rigid_6dof": 1, "translation_only": 3},
        )

    def test_signed_residual_diagnostics_count_both_tail_directions(self):
        rows = [
            {"stage": "aligned", "lola_height_m": "0", "dem_height_m": value}
            for value in ("-50", "-2", "2", "100")
        ]
        diagnostics = signed_residual_diagnostics(rows, "aligned")
        self.assertEqual(diagnostics["n"], 4)
        self.assertEqual(diagnostics["abs_over_20m_n"], 2)
        self.assertEqual(diagnostics["abs_over_50m_n"], 1)
        self.assertEqual(diagnostics["within_20m_n"], 2)
        self.assertEqual(diagnostics["within_20m_rmse_m"], 2)

    def test_lola_holdout_rejects_orbit_overlap(self):
        with self.assertRaisesRegex(ValueError, "orbit groups overlap"):
            validate_orbit_split(["A1", "A2"], ["A2", "B1"])

    def test_lola_holdout_requires_nonempty_orbit_groups(self):
        with self.assertRaisesRegex(ValueError, "nonempty"):
            validate_orbit_split([], ["B1"])

    def test_lola_scores_only_declared_check_orbits(self):
        rows = [
            dict(orbit_id="B1", product_id="P1", lola_height_m="10",
                 dem_height_m="12", slope_deg="3", stage="aligned"),
            dict(orbit_id="B1", product_id="P1", lola_height_m="20",
                 dem_height_m="18", slope_deg="3", stage="aligned"),
        ]
        scores = lola_residual_scores(rows, {"A1"}, {"B1"})
        overall = next(row for row in scores if row["stage"] == "aligned" and row["group"] == "all")
        self.assertEqual(overall["n"], 2)
        self.assertEqual(overall["mean"], 0)
        self.assertEqual(overall["rmse"], 2)
        self.assertAlmostEqual(overall["nmad"], 2.9652)

    def test_lola_scores_reject_control_orbit_points(self):
        row = dict(orbit_id="A1", product_id="P1", lola_height_m="10",
                   dem_height_m="12", slope_deg="3", stage="aligned")
        with self.assertRaisesRegex(ValueError, "check orbit"):
            lola_residual_scores([row], {"A1"}, {"B1"})

    def test_lola_scores_keep_raw_and_aligned_stages_separate(self):
        rows = [
            dict(orbit_id="B1", product_id="P1", lola_height_m="10",
                 dem_height_m="14", slope_deg="3", stage="raw"),
            dict(orbit_id="B1", product_id="P1", lola_height_m="10",
                 dem_height_m="11", slope_deg="3", stage="aligned"),
        ]
        scores = lola_residual_scores(rows, {"A1"}, {"B1"})
        raw = next(row for row in scores if row["stage"] == "raw" and row["group"] == "all")
        aligned = next(row for row in scores if row["stage"] == "aligned" and row["group"] == "all")
        self.assertEqual(raw["rmse"], 4)
        self.assertEqual(aligned["rmse"], 1)

    def test_lola_partition_is_by_orbit_and_disjoint_space(self):
        rows = [
            dict(orbit_id="A1", product_id="P1", longitude_deg="354.80",
                 latitude_deg="10", radius_m="1737410",
                 acquisition_utc="2019-01-01T00:00:00Z", source_url="https://pds/A1",
                 source_sha256="a" * 64, coordinate_frame="Moon ME",
                 radius_definition="center-of-mass radius", precision_m="1"),
            dict(orbit_id="B1", product_id="P2", longitude_deg="354.90",
                 latitude_deg="10", radius_m="1737420",
                 acquisition_utc="2020-01-01T00:00:00Z", source_url="https://pds/B1",
                 source_sha256="b" * 64, coordinate_frame="Moon ME",
                 radius_definition="center-of-mass radius", precision_m="1"),
        ]
        control, check = partition_rows(
            rows, {"A1"}, {"B1"}, "2015-01-01T00:00:00Z",
            (354.69, 9.13, 354.8328, 10.64),
            (354.8362, 9.13, 354.93, 10.64),
        )
        self.assertEqual([row["orbit_id"] for row in control], ["A1"])
        self.assertEqual([row["orbit_id"] for row in check], ["B1"])

    def test_lola_partition_rejects_orbit_in_wrong_spatial_partition(self):
        row = dict(orbit_id="A1", product_id="P1", longitude_deg="354.90",
                   latitude_deg="10", radius_m="1737410",
                   acquisition_utc="2019-01-01T00:00:00Z", source_url="https://pds/A1",
                   source_sha256="a" * 64, coordinate_frame="Moon ME",
                   radius_definition="center-of-mass radius", precision_m="1")
        with self.assertRaisesRegex(ValueError, "outside its declared spatial partition"):
            partition_rows(
                [row], {"A1"}, {"B1"}, "2015-01-01T00:00:00Z",
                (354.69, 9.13, 354.8328, 10.64),
                (354.8362, 9.13, 354.93, 10.64),
            )

    def test_lola_partition_ignores_unselected_orbits_and_points_outside_roi(self):
        base = dict(product_id="P", latitude_deg="10", radius_m="1737410",
                    acquisition_utc="2010-01-01T00:00:00Z", source_url="https://pds/P",
                    source_sha256="a" * 64, coordinate_frame="Moon ME",
                    radius_definition="center-of-mass radius", precision_m="0.1")
        rows = [
            dict(base, orbit_id="A1", longitude_deg="354.80"),
            dict(base, orbit_id="A1", longitude_deg="354.80", latitude_deg="11"),
            dict(base, orbit_id="B1", longitude_deg="354.90"),
            dict(base, orbit_id="UNUSED", longitude_deg="354.90"),
        ]
        control, check = partition_rows(
            rows, {"A1"}, {"B1"}, "2009-01-01T00:00:00Z",
            (354.69, 9.13, 354.8328, 10.64),
            (354.8362, 9.13, 354.93, 10.64),
        )
        self.assertEqual(len(control), 1)
        self.assertEqual(len(check), 1)

    def test_lola_partition_allows_orbit_only_holdout_over_one_shared_area(self):
        base = dict(product_id="P", latitude_deg="10", radius_m="1737410",
                    acquisition_utc="2010-01-01T00:00:00Z", source_url="https://pds/P",
                    source_sha256="a" * 64, coordinate_frame="Moon ME",
                    radius_definition="center-of-mass radius", precision_m="0.1",
                    longitude_deg="354.80")
        control, check = partition_rows(
            [dict(base, orbit_id="A1"), dict(base, orbit_id="B1")],
            {"A1"}, {"B1"}, "2009-01-01T00:00:00Z",
            (354.69, 9.13, 354.93, 10.64),
            (354.69, 9.13, 354.93, 10.64),
            require_spatial_disjoint=False,
        )
        self.assertEqual([row["orbit_id"] for row in control], ["A1"])
        self.assertEqual([row["orbit_id"] for row in check], ["B1"])

    def test_ode_lola_normalization_maps_utc_to_unique_product_and_converts_km(self):
        products = [{
            "Product_name": "lolardr_100010000.dat",
            "Start_orbit_number": "123",
            "UTC_start_time": "2010-01-01T00:00:00Z",
            "UTC_stop_time": "2010-01-01T01:59:59Z",
            "External_url": "https://pds/product",
        }]
        raw = [{
            "Coordinated_Universal_Time": "2010-01-01T00:30:00.12345678",
            "Pt_Longitude": "354.8", "Pt_Latitude": "10.0",
            "Pt_Radius": "1736.9", "Flg": "0",
        }]
        rows = normalize_rows(raw, products, "a" * 64)
        self.assertEqual(rows[0]["orbit_id"], "123")
        self.assertEqual(rows[0]["product_id"], "LOLARDR_100010000_DAT")
        self.assertEqual(rows[0]["radius_m"], 1736900)
        self.assertEqual(rows[0]["source_sha256"], "a" * 64)

    def test_ode_lola_normalization_rejects_unmatched_utc(self):
        raw = [{
            "Coordinated_Universal_Time": "2010-01-02T00:00:00",
            "Pt_Longitude": "354.8", "Pt_Latitude": "10",
            "Pt_Radius": "1736.9", "Flg": "0",
        }]
        with self.assertRaisesRegex(ValueError, "matched 0 RDR products"):
            normalize_rows(raw, [], "a" * 64)

    def test_ode_product_metadata_uses_local_cache(self):
        import csv
        import tempfile
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "products.csv"
            with path.open("w", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=(
                    "Product_name", "Start_orbit_number", "UTC_start_time",
                    "UTC_stop_time", "External_url",
                ))
                writer.writeheader()
                writer.writerow({
                    "Product_name": "p.dat", "Start_orbit_number": "7",
                    "UTC_start_time": "2010-01-01T00:00:00Z",
                    "UTC_stop_time": "2010-01-01T01:00:00Z",
                    "External_url": "https://pds/p",
                })
            products = load_products(path, (354, 9, 355, 11))
            self.assertEqual(products[0]["Start_orbit_number"], "7")

    def test_spatial_holdout_leaves_metric_buffer(self):
        control, check = split_holdout_bounds((0, 0, 1000, 500), 0.6, 100)
        self.assertEqual(control, (0, 0, 550, 500))
        self.assertEqual(check, (650, 0, 1000, 500))

    def test_sldem_holdout_applies_inverse_without_refitting(self):
        config = {
            "nac_control": "nac-control.tif",
            "sldem_control": "sldem-control.tif",
            "nac_dem": "nac-full.tif",
            "max_displacement_m": 400,
            "grid_options": ["--tr", "4"],
        }
        commands = sldem_spatial_holdout_commands(config, Path("run"))
        self.assertEqual(commands[0][:3], ["pc_align", "nac-control.tif", "sldem-control.tif"])
        self.assertEqual(commands[1][:3], ["pc_align", "nac-full.tif", "nac-full.tif"])
        self.assertEqual(
            commands[1][commands[1].index("--initial-transform") + 1],
            "run/control/run-inverse-transform.txt",
        )
        self.assertEqual(commands[1][commands[1].index("--num-iterations") + 1], "0")

    def test_synthetic_transform_and_control_separation(self):
        from geometry_experiment import check_scores
        pair = dict(point_id="check1", block_id="check", slope_deg="7",
                    ref_x=1737400, ref_y=0, ref_z=0,
                    src_x=1737402, src_y=3, src_z=4)
        matrix = [[1, 0, 0, -2], [0, 1, 0, -3], [0, 0, 1, -4], [0, 0, 0, 1]]
        rows = check_scores([pair], matrix, {"control"})
        self.assertEqual(len(rows), 16)
        self.assertTrue(all(r["rmse"] == 0 for r in rows if r["stage"] == "after"))
        horizontal = next(r for r in rows if r["metric"] == "horizontal_m")
        self.assertEqual(horizontal["rmse"], 5)
        with self.assertRaises(ValueError):
            check_scores([pair], matrix, {"check"})


if __name__ == "__main__":
    result = unittest.main(exit=False)
    if result.result.wasSuccessful():
        print("RESULT: ALL CHECKS PASSED")
    raise SystemExit(0 if result.result.wasSuccessful() else 1)

