"""South block only. Diagnose lighting and registration before impact searches."""
import csv
import json
from pathlib import Path

import numpy as np
import rasterio
from scipy.ndimage import gaussian_filter
from scipy.signal import fftconvolve

ROOT = Path("outputs/geometry")
SRC = ROOT / "trn_c_multiblock_extension_20261208/south"
OUT = ROOT / "impact_pair_audit"
R = 48
SIZE = 256


def ncc(template, search):
    """Pearson correlation for each valid placement."""
    a = template.astype(float)
    b = search.astype(float)
    a -= a.mean()
    ones = np.ones_like(a)
    sums = fftconvolve(b, ones, mode="valid")
    variance = fftconvolve(b*b, ones, mode="valid") - sums**2/a.size
    norm = np.sqrt(np.maximum(variance, 0)*np.sum(a*a))
    if np.any(norm <= 0):
        raise ValueError("Flat template or search region")
    return fftconvolve(b, a[::-1, ::-1], mode="valid") / norm


def main():
    OUT.mkdir(exist_ok=True)
    inputs = dict(left="M1406988604LE", right="M1406995626LE", independent="M1412863252LE")
    masks, bands = [], []
    for key, product in inputs.items():
        with rasterio.open(SRC / f"{key}_C_1m.tif") as ds:
            assert product in ds.tags()["INPUT_IMAGE_FILE"]
            current = (ds.crs, ds.transform, ds.shape)
            if not masks:
                grid = current
            assert grid == current and ds.res == (1, 1)
            im = ds.read(1, masked=True).filled(np.nan)
        masks.append(np.isfinite(im))
        # NaNs propagate through filters; exclude their support from tile tests.
        bands.append(gaussian_filter(im, 2) - gaussian_filter(im, 8))
    report = dict(inputs=inputs, grid_m=1, search_radius_px=R, tile_px=SIZE,
                  overlap_km2=float((masks[0] & masks[2]).sum()/1e6),
                  triple_km2=float(np.logical_and.reduce(masks).sum()/1e6))
    h, w = bands[0].shape
    rows = []
    for i in range(R, h-SIZE-R+1, SIZE):
        for j in range(R, w-SIZE-R+1, SIZE):
            patch = [b[i-R:i+SIZE+R, j-R:j+SIZE+R] for b in bands]
            if not np.isfinite(patch).all():
                continue
            for label, image, sign in zip(("same_day", "cross_date"), patch[1:], (1, -1)):
                scores = ncc(patch[0][R:-R, R:-R], image)
                y, x = np.unravel_index(np.argmax(sign*scores), scores.shape)
                rows.append(dict(pair=label, row=i, col=j, dx=int(x-R), dy=int(y-R),
                                 raw=float(scores[R, R]), peak=float(scores[y, x])))
    if not rows:
        raise RuntimeError("No complete tiles")
    for label in ("same_day", "cross_date"):
        subset = [r for r in rows if r["pair"] == label]
        xy = np.array([[r["dx"], r["dy"]] for r in subset])
        med = np.median(xy, axis=0)
        # Northern templates estimate one shift. Leave a gap before southern validation.
        train = np.array([r["row"]+SIZE+R+32 <= h//2 for r in subset])
        dx, dy = np.rint(np.median(xy[train], axis=0)).astype(int)
        target = bands[1 if label == "same_day" else 2]
        held = []
        for row in subset:
            i, j = row["row"], row["col"]
            if i-R-32 < h//2:
                continue
            a = bands[0][i:i+SIZE, j:j+SIZE]
            b = target[i+dy:i+dy+SIZE, j+dx:j+dx+SIZE]
            held.append([row["raw"], np.corrcoef(a.ravel(), b.ravel())[0, 1]])
        report[label] = dict(tiles=len(subset), median_xy=med.tolist(),
                             north_train=int(train.sum()), fixed_xy=[int(dx), int(dy)],
                             south_test=len(held), south_raw_fixed=np.median(held, axis=0).tolist(),
                             median_raw=float(np.median([r["raw"] for r in subset])),
                             median_peak=float(np.median([r["peak"] for r in subset])),
                             edge_hits=int((np.abs(xy)==R).any(axis=1).sum()),
                             distance_to_median_p50_p90=np.percentile(
                                 np.linalg.norm(xy-med, axis=1), [50, 90]).tolist())
    with (OUT/"tiles.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    result = json.dumps(report, indent=2, allow_nan=False)
    (OUT/"summary.json").write_text(result+"\n")
    print(result)


if __name__ == "__main__":
    main()
