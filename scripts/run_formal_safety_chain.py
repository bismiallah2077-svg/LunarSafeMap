"""Run the formal safety comparison from frozen A/B/C geometry products."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from pyproj import Transformer
import rasterio as rio
from rasterio.transform import from_origin, rowcol
from rasterio.warp import Resampling, reproject
from rasterio.windows import Window
from scipy import ndimage as ndi

from compare_geometry_safety_branches import compare_branches
from geometry_safety_model import aggregate_dem, classify_safety, safety_score, terrain_metrics
from geometry_safety_propagation import _parameters, _resample_to_grid, run_branch


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n")


def write_tif(path, data, transform, crs, nodata):
    with rio.open(path, "w", driver="GTiff", height=data.shape[0], width=data.shape[1],
                  count=1, dtype=data.dtype, transform=transform, crs=crs,
                  nodata=nodata, tiled=True, compress="deflate") as dst:
        dst.write(data, 1)


def stripes(height, step=256):
    return (slice(i, min(i + step, height)) for i in range(0, height, step))


def component_selection(mask, scratch, minimum, keep_large):
    """Four-neighbour component area selection with disk-backed labels."""
    labels = np.memmap(scratch, dtype="int32", mode="w+", shape=mask.shape)
    count = ndi.label(mask, output=labels)
    sizes = np.zeros(count + 1, dtype="int64")
    for band in stripes(mask.shape[0]):
        sizes += np.bincount(labels[band].ravel(), minlength=count + 1)
    selected = sizes >= minimum if keep_large else sizes < minimum
    selected[0] = False
    for band in stripes(mask.shape[0]):
        mask[band] = selected[labels[band]]
    del labels


def close_disk(mask, radius):
    result = np.zeros_like(mask)
    height = mask.shape[0]
    for band in stripes(height):
        start, end = max(0, band.start - 2 * radius), min(height, band.stop + 2 * radius)
        local = mask[start:end]
        if local.any():
            padded = np.pad(local, radius + 1)
            dilated = ndi.distance_transform_edt(~padded) <= radius
            closed = ndi.distance_transform_edt(dilated) > radius
            r = radius + 1
            result[band] = closed[r + band.start - start:r + band.stop - start, r:-r]
    return result


def native_gross(stereo, audit, dst):
    dst.mkdir()
    with rio.open(stereo / "run-F.tif") as f, TemporaryDirectory(dir=dst) as temp:
        if not np.allclose(f.res, (1, 1)):
            raise ValueError("This preregistered audit requires the 1 m native grid")
        scratch = Path(temp)
        deviation = np.memmap(scratch / "deviation", dtype="float32", mode="w+", shape=f.shape)
        valid_all = np.zeros(f.shape, dtype=bool)
        print(f"{dst.name}: 200 m disparity windows", flush=True)
        # Each 100 m core uses the componentwise median of its centered 200 m window.
        for rows in stripes(f.height, 100):
            lo, hi = max(0, rows.start - 50), min(f.height, rows.stop + 50)
            data = f.read((1, 2, 3), window=Window(0, lo, f.width, hi - lo))
            good = (data[2] > 0) & np.isfinite(data[:2]).all(axis=0)
            core = slice(rows.start - lo, rows.stop - lo)
            valid_all[rows] = good[core]
            for cols in stripes(f.width, 100):
                left, right = max(0, cols.start - 50), min(f.width, cols.stop + 50)
                local_valid = good[:, left:right]
                target = good[core, cols]
                out = deviation[rows, cols]
                out.fill(np.nan)
                if target.any():
                    centre = np.median(data[:2, :, left:right][:, local_valid], axis=1)
                    vectors = data[:2, core, cols][:, target] - centre[:, None]
                    out[target] = np.hypot(vectors[0], vectors[1])
        values = np.asarray(deviation)[valid_all]
        median = float(np.median(values, overwrite_input=True))
        np.subtract(values, median, out=values)
        np.abs(values, out=values)
        nmad = float(1.4826 * np.median(values, overwrite_input=True))
        del values
        threshold = median + 6 * nmad
        print(f"{dst.name}: disparity threshold {threshold:.4f} px, labeling match islands", flush=True)
        component_selection(valid_all, scratch / "labels", 400, keep_large=False)
        votes = np.zeros(f.shape, dtype="uint8")
        counts = np.zeros(3, dtype="int64")
        with rio.open(audit / "native_match_loss.tif") as loss, rio.open(
            audit / "native_ray_exceedance.tif"
        ) as rays:
            for source in (loss, rays):
                if source.shape != f.shape or source.crs != f.crs or source.transform != f.transform:
                    raise ValueError(f"Mismatched evidence grid: {source.name}")
            for band in stripes(f.height):
                window = Window(0, band.start, f.width, band.stop - band.start)
                stack = (
                    deviation[band] > threshold,
                    (loss.read(1, window=window) != 0) | valid_all[band],
                    rays.read(1, window=window) != 0,
                )
                for i, evidence in enumerate(stack):
                    counts[i] += int(evidence.sum())
                    votes[band] += evidence
        del deviation, valid_all
        print(f"{dst.name}: applying 2-of-3 vote and 10 m closing", flush=True)
        candidate = votes >= 2
        del votes
        before = int(candidate.sum())
        mask = close_disk(candidate, 10) if before else candidate
        component_selection(mask, scratch / "labels", 100, keep_large=True)
        write_tif(dst / "native_gross.tif", mask.view("uint8"), f.transform, f.crs, None)
        write_json(dst / "summary.json", {
            "evidence_counts_disparity_loss_or_islands_ray": counts.tolist(),
            "disparity_local_window_m": 200, "disparity_core_stride_m": 100,
            "disparity_median_px": median, "disparity_nmad_px": nmad,
            "disparity_threshold_px": threshold, "island_area_lt_m2": 400,
            "candidate_pixels": before, "closed_mask_pixels": int(mask.sum()),
            "closing_radius_m": 10, "minimum_area_m2": 100,
            "connectivity": 4, "ray_and_match_loss_source": str(audit),
        })


def on_grid(path, shape, transform, crs, mask=False):
    dest = np.zeros(shape, dtype="uint8") if mask else np.full(shape, np.nan, dtype="float32")
    with rio.open(path) as source:
        reproject(rio.band(source, 1), dest, dst_transform=transform, dst_crs=crs,
                  dst_nodata=0 if mask else np.nan,
                  resampling=Resampling.nearest if mask else Resampling.bilinear)
    return dest


def transform_b_mask(path, c_dem, transform, crs, c_to_b):
    radius = 1737400.0
    geog = "+proj=longlat +R=1737400 +no_defs"
    to_geo = Transformer.from_crs(crs, geog, always_xy=True)
    to_projected = Transformer.from_crs(geog, crs, always_xy=True)
    result = np.zeros(c_dem.shape, dtype="uint8")
    with rio.open(path) as source:
        mask = source.read(1)
        for band in stripes(c_dem.shape[0]):
            row, col = np.where(np.isfinite(c_dem[band]))
            row += band.start
            x = transform.c + (col + 0.5) * transform.a
            y = transform.f + (row + 0.5) * transform.e
            lon, lat = np.deg2rad(to_geo.transform(x, y))
            r = radius + c_dem[row, col]
            xyz = r * np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
            x, y, z = c_to_b[:3, :3] @ xyz + c_to_b[:3, 3, None]
            bx, by = to_projected.transform(np.rad2deg(np.arctan2(y, x)),
                                             np.rad2deg(np.arctan2(z, np.hypot(x, y))))
            br, bc = np.asarray(rowcol(source.transform, bx, by), dtype=int)
            valid = (br >= 0) & (br < mask.shape[0]) & (bc >= 0) & (bc < mask.shape[1])
            result[row[valid], col[valid]] = mask[br[valid], bc[valid]]
    return result


def run(root, cv, c_run, audit, out):
    out.mkdir()
    paths = {name: root / name / "stereo/run-DEM.tif" for name in "AB"}
    paths["C"] = c_run / "alignment/apply/run-DEM.tif"
    for name in "AB":
        native_gross(root / name / "stereo", audit / name, out / f"audit_{name}")
    with rio.open(paths["A"]) as reference:
        crs = reference.crs
        bounds = reference.bounds
    # Common origin and dimensions on 60 m lattice; 4 m divides both supports exactly.
    x, y = 60 * np.floor(bounds.left / 60), 60 * np.ceil(bounds.top / 60)
    shape = (int(np.ceil((y - bounds.bottom) / 60)) * 15,
             int(np.ceil((bounds.right - x) / 60)) * 15)
    transform = from_origin(x, y, 4, 4)
    c_to_b = np.loadtxt(c_run / "alignment/control/run-transform.txt")
    if c_to_b.shape != (4, 4) or not np.allclose(c_to_b[3], [0, 0, 0, 1]):
        raise ValueError("Invalid frozen C-to-B transform")
    cfg = json.loads(Path("configs/geometry_safety_propagation.json").read_text())
    # Derive the endpoint stress from B's measured cross-fold yaw spread.
    cv_summary = json.loads((cv / "summary/summary.json").read_text())
    yaw_span = cv_summary["transform_parameter_ranges"]["yaw_down_deg"]
    endpoint = round(0.5 * (bounds.top - bounds.bottom) * np.deg2rad(yaw_span), 1)
    cfg["horizontal_shift_magnitudes"][-1] = endpoint
    params = _parameters(cfg)
    masks, footprint_counts = {}, {}
    crater_path = Path(cfg["crater_hazard_path"])
    for name, path in paths.items():
        print(f"Common grid and deterministic classes: {name}", flush=True)
        folder = out / name
        folder.mkdir()
        z = on_grid(path, shape, transform, crs)
        valid = np.isfinite(z)
        if name == "C":
            mask = transform_b_mask(out / "audit_B/native_gross.tif", z, transform, crs, c_to_b)
        else:
            mask = on_grid(out / f"audit_{name}/native_gross.tif", shape, transform, crs, mask=True)
        masks[name] = (mask != 0) & valid
        footprint_counts[name] = int(valid.sum())
        write_tif(folder / "gross_4m.tif", masks[name].view("uint8"), transform, crs, None)
        if name == "C":
            write_tif(folder / "dem_4m.tif", z, transform, crs, np.nan)
            continue
        write_json(folder / "run_manifest.json", {"branch_id": name, "preliminary": False,
                   "method": "deterministic only", "dem_source": str(path), "base_support_m": 4})
        for scale in (20, 60):
            avg, domain, pixel = aggregate_dem(z, valid, 4, scale)
            t = transform * rio.Affine.scale(scale / 4)
            crater = _resample_to_grid(crater_path, avg.shape, t, crs)
            domain &= np.isfinite(crater)
            slope, rough, good = terrain_metrics(avg, domain, pixel, params.roughness_window_m)
            labels = classify_safety(safety_score(slope, rough, crater, good, params),
                                     params.class_edges)
            scale_dir = folder / f"support_{scale}m"
            scale_dir.mkdir()
            write_tif(scale_dir / "deterministic_class.tif", labels, t, crs, 0)
    union = masks["A"] | masks["B"] | masks["C"]
    write_json(out / "gross_summary.json", {
        "individual": {b: {"pixels": int(m.sum()), "area_m2": int(m.sum()) * 16,
                           "valid_dem_pixels": footprint_counts[b]} for b, m in masks.items()},
        "A_intersect_B_pixels": int((masks["A"] & masks["B"]).sum()),
        "A_union_B_pixels": int((masks["A"] | masks["B"]).sum()),
        "A_union_B_union_C_pixels": int(union.sum()),
        "pixel_area_m2": 16,
    })
    diag = json.loads((c_run / "calibration_diagnostic.json").read_text())
    cfg.update(branch_id="C", preliminary=False, dem_path=str(out / "C/dem_4m.tif"),
               known_gross_error_mask_path=str(out / "C/gross_4m.tif"),
               oof_samples_csv=str(cv / "summary/oof_aligned_samples.csv"),
               output_dir=str(out / "C"), target_nmad_m=diag["nmad_within_m"])
    c_config = out / "safety_c.json"
    write_json(c_config, cfg)
    print("C Monte Carlo and horizontal stress", flush=True)
    run_branch(c_config)
    finish_comparisons(out, union)


def finish_comparisons(out, union=None):
    if union is None:
        for name in "ABC":
            with rio.open(out / name / "gross_4m.tif") as source:
                mask = source.read(1) != 0
            union = mask if union is None else union | mask
    shape = union.shape
    for scale in (20, 60):
        factor = scale // 4
        exclude = union.reshape(shape[0] // factor, factor,
                                shape[1] // factor, factor).any(axis=(1, 3))
        for domain in ("full", "gross_excluded"):
            folders = {b: str(out / b) for b in "ABC"}
            if domain == "gross_excluded":
                for name in "ABC":
                    src = out / name
                    dst = out / domain / name
                    target = dst / f"support_{scale}m"
                    target.mkdir(parents=True, exist_ok=True)
                    write_json(dst / "run_manifest.json",
                               {"branch_id": name, "preliminary": False})
                    with rio.open(src / f"support_{scale}m/deterministic_class.tif") as ds:
                        labels = ds.read(1)
                        labels[exclude] = 0
                        write_tif(target / "deterministic_class.tif", labels, ds.transform, ds.crs, 0)
                    if name == "C":
                        link = target / "prob_safe_core.tif"
                        if not link.exists():
                            link.symlink_to((src / f"support_{scale}m/prob_safe_core.tif").resolve())
                    folders[name] = str(dst)
            comparison = out / f"compare_{scale}m_{domain}.json"
            write_json(comparison, {"support_m": scale, "branches": folders,
                       "output_dir": str(out / f"compare_{scale}m_{domain}"),
                       "candidate_sites_csv": "configs/landing_sites.csv",
                       "report_uncovered_candidates": True,
                       "candidate_window_km": 5.0})
            compare_branches(comparison)
    print("Formal A/B/C safety outputs complete", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare-only", action="store_true")
    for argument in ("root", "cv", "c_run", "audit", "out"):
        parser.add_argument(argument, type=Path)
    args = vars(parser.parse_args())
    if args.pop("compare_only"):
        finish_comparisons(args["out"])
    else:
        run(**args)
