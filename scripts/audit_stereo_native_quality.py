"""Audit native ASP grid evidence without mixing in the preview grid."""

import argparse
from contextlib import ExitStack
import json
from pathlib import Path

import numpy as np
import rasterio
from rasterio.windows import Window


def require_native_grid(reference, candidate):
    if (candidate.shape != reference.shape or candidate.crs != reference.crs
            or not candidate.transform.almost_equals(reference.transform)):
        raise ValueError(f"Native grid mismatch: {candidate.name}")


def row_envelope(valid):
    """Include interior gaps, excluding pixels beyond either observed edge."""
    columns = np.arange(valid.shape[1])
    left = valid.argmax(axis=1)
    right = valid.shape[1] - 1 - valid[:, ::-1].argmax(axis=1)
    return (valid.any(axis=1)[:, None] & (columns >= left[:, None])
            & (columns <= right[:, None]))


def native_evidence(left, filtered, refined, error):
    domain = row_envelope(filtered) & left
    loss = domain & ~refined
    valid_ray = domain & filtered & np.isfinite(error) & (error > 0)
    return loss, valid_ray


def audit(prefix, out):
    out.mkdir(parents=True, exist_ok=False)
    with ExitStack() as stack:
        names = ("lMask", "F", "RD", "PC", "GoodPixelMap")
        inputs = {k: stack.enter_context(rasterio.open(f"{prefix}-{k}.tif")) for k in names}
        reference = inputs["F"]
        for key in ("lMask", "RD", "PC"):
            require_native_grid(reference, inputs[key])
        profile = reference.profile.copy()
        profile.pop("photometric", None)
        profile.update(count=1, dtype="uint8", nodata=None, compress="deflate")
        windows = [
            Window(0, row, reference.width, min(256, reference.height - row))
            for row in range(0, reference.height, 256)
        ]
        chunks = []
        lost = 0
        with rasterio.open(out / "native_match_loss.tif", "w", **profile) as dst:
            for window in windows:
                left = inputs["lMask"].read(1, window=window) != 0
                filtered = inputs["F"].read(3, window=window) > 0
                refined = inputs["RD"].read(3, window=window) > 0
                error = inputs["PC"].read(4, window=window)
                loss, valid_ray = native_evidence(left, filtered, refined, error)
                chunks.append(error[valid_ray])
                lost += int(loss.sum())
                dst.write(loss.astype("uint8"), 1, window=window)
        errors = np.concatenate(chunks)
        del chunks
        if not errors.size:
            raise ValueError("No finite positive ray errors in the valid native domain")
        count = errors.size
        median = float(np.median(errors, overwrite_input=True))
        np.subtract(errors, median, out=errors)
        np.abs(errors, out=errors)
        nmad = float(1.4826 * np.median(errors, overwrite_input=True))
        del errors
        threshold = max(10.0, median + 6 * nmad)
        high = 0
        with rasterio.open(out / "native_ray_exceedance.tif", "w", **profile) as dst:
            for window in windows:
                error = inputs["PC"].read(4, window=window)
                filtered = inputs["F"].read(3, window=window) > 0
                left = inputs["lMask"].read(1, window=window) != 0
                mask = left & filtered & np.isfinite(error) & (error > threshold)
                high += int(mask.sum())
                dst.write(mask.astype("uint8"), 1, window=window)
        preview = inputs["GoodPixelMap"]
        red = 0
        for _, window in preview.block_windows(1):
            channels = preview.read((1, 2, 3), window=window)
            red += int(((channels[0] > channels[1]) & (channels[0] > channels[2])).sum())
        report = {
            "prefix": str(prefix), "native_shape": reference.shape,
            "native_resolution_m": reference.res,
            "preview_shape": preview.shape, "preview_resolution_m": preview.res,
            "preview_red_dominant_pixels": red,
            "preview_note": "Separate preview statistic. No per-pixel voting; no fill enabled.",
            "ray_valid_pixels": count,
            "ray_median_m": median, "ray_nmad_m": nmad,
            "ray_threshold_m": threshold, "ray_exceedance_pixels": high,
            "interior_match_loss_pixels": lost,
            "match_loss_domain": "Between first and last F-valid pixel per row, intersect left mask",
            "status": "component_evidence_only",
        }
        (out / "summary.json").write_text(json.dumps(report, indent=2) + "\n")
        print(json.dumps(report, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    audit(args.prefix, args.out)
