"""02-A. Compare frozen-alignment brightness residuals on common south tiles."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

import numpy as np
import rasterio as rio
import scipy
from scipy.ndimage import binary_erosion, map_coordinates

BASE = Path("outputs/geometry")
AUDIT = BASE / "impact_pair_audit"
SRC = BASE / "trn_c_multiblock_extension_20261208/south"
DIAG = BASE / "trn_crosslight_diagnostic_20261210"
DEM = Path("outputs/formal_abc_20261203/safety.P9e6PS/results/C/dem_4m.tif")
IDS = dict(left="M1406988604LE", right="M1406995626LE", independent="M1412863252LE")
PAIRS = ("same_day", "cross_date")
METHODS = ("direct", "gain", "terrain_blind", "terrain_gain")
SIZE, PAD, HALO = 256, 80, 68
EAST = np.cos(np.deg2rad(9.338))
FLAGS = ("image_missing", "nonpositive", "dem_missing", "ray_unknown", "shadow",
         "view_blocked", "low_cos", "edge_2px", "usable")


def sha(p):
    with open(p, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def camera(path, product):
    text = path.read_text()
    if product not in text:
        raise ValueError(path)
    def field(k):
        return float(re.search(r"\b"+k+r"\s*=\s*(\S+)", text)[1])
    if (field("PlanetocentricLatitude"), field("PositiveEast360Longitude")) != (9.338, 354.847):
        raise ValueError("wrong camera point")
    return dict(sun_az=field("SubSolarGroundAzimuth"), sun_el=90-field("Incidence"),
                view_az=field("SubSpacecraftGroundAzimuth"), view_el=90-field("Emission"))


def align(a, dx, dy):
    """Output at reference row i, col j samples target at i+dy, j+dx."""
    b = np.full_like(a, np.nan)
    h, w = b.shape
    y, x = max(0, -dy), max(0, -dx)
    yy, xx = min(h, h-dy), min(w, w-dx)
    b[y:yy, x:xx] = a[y+dy:yy+dy, x+dx:xx+dx]
    return b


def split(i, h):
    if i + SIZE + PAD <= h//2:
        return 1
    return 2 if i - PAD >= h//2 else 3


def tiles(shape):
    with (AUDIT/"tiles.csv").open() as f:
        rows = list(csv.DictReader(f))
    coords = [[(int(r["row"]), int(r["col"])) for r in rows if r["pair"] == k] for k in PAIRS]
    if coords[0] != coords[1] or len(coords[0]) != 89:
        raise ValueError("01 tile pairs changed")
    part = np.zeros(shape, np.uint8)
    for i, j in coords[0]:
        sl = np.s_[i:i+SIZE, j:j+SIZE]
        if part[sl].any() or part[sl].size != SIZE**2:
            raise ValueError("invalid windows")
        part[sl] = split(i, shape[0])
    if [int((part == k).sum()) for k in (1, 2, 3)] != [n*SIZE**2 for n in (40, 35, 14)]:
        raise ValueError("01 split changed")
    return part, coords[0]


def cosine(de, dn, az, el):
    a, e = np.deg2rad([az, el])
    return (np.sin(e)-np.cos(e)*(de*np.sin(a)+dn*np.cos(a)))/np.sqrt(1+de**2+dn**2)


def rays(z, az, el, halo=HALO, steps=64):
    """Local visibility on native C grid, 4 m steps. Missing ray support is unknown."""
    a, e = np.deg2rad([az, el])
    centre = z[halo:-halo, halo:-halo]
    blocked = np.zeros_like(centre, bool)
    unknown = ~np.isfinite(centre)
    h, w = centre.shape
    for k in range(1, steps+1):
        y, x = halo-k*np.cos(a), halo+k*np.sin(a)/EAST
        i, j = int(y), int(x)
        v, u = y-i, x-j
        b = z[i:i+h+1, j:j+w+1]
        q = (1-v)*((1-u)*b[:-1, :-1]+u*b[:-1, 1:])+v*((1-u)*b[1:, :-1]+u*b[1:, 1:])
        unknown |= ~np.isfinite(q)
        blocked |= q > centre + 4*k*np.tan(e)
    return blocked, unknown


def terrain(profile, cams):
    h, w = profile["height"], profile["width"]
    with rio.open(DEM) as ds:
        if ds.crs != profile["crs"] or ds.res != (4, 4):
            raise ValueError("C grid changed")
        t = ~ds.transform * profile["transform"]
        i, j = int(t.f)-2, int(t.c)-2
        win = rio.windows.Window(j-HALO, i-HALO, w//4+6+2*HALO, h//4+6+2*HALO)
        z = ds.read(1, window=win, masked=True, boundless=True).filled(np.nan).astype("f4")
    # Map 1 m pixel centres to fractional 4 m centre indices.
    xy = np.indices((h, w), dtype="f4")
    xy[0] = (xy[0]+0.5)*t.e + t.f-i-0.5
    xy[1] = (xy[1]+0.5)*t.a + t.c-j-0.5

    def up(a):
        return map_coordinates(a, xy, order=1, output=np.float32, cval=np.nan)

    def core(a):
        return a[HALO:-HALO, HALO:-HALO]

    dr, dc = np.gradient(z, 4, 4*EAST)
    dn, de = -up(core(dr)), up(core(dc))
    missing = ~np.isfinite(up(core(z))+dn+de)
    unknown, shadow, view, low = [np.zeros_like(missing) for _ in range(4)]
    mus = []
    for c in cams:
        mu = cosine(de, dn, c["sun_az"], c["sun_el"]).astype("f4")
        mus.append(mu)
        low |= (mu > 0) & (mu < 0.10)
        for name, bad in (("sun", shadow), ("view", view)):
            az, el = c[name+"_az"], c[name+"_el"]
            blocked, gap = rays(z, az, el)
            unknown |= up(gap) > 0
            bad |= up(blocked) > 0
            bad |= cosine(de, dn, az, el) <= 0
    return mus, [missing, unknown, shadow, view, low]


def flags_for(ims, masks):
    missing = ~np.logical_and.reduce([np.isfinite(a) for a in ims])
    dark = np.logical_or.reduce([a <= 0 for a in ims]) & ~missing
    f = np.zeros(missing.shape, "uint16")
    for k, mask in enumerate([missing, dark]+masks):
        f[mask] |= 1 << k
    ok = f == 0
    core = binary_erosion(ok, structure=np.ones((5, 5), bool))
    f[ok & ~core] |= 128
    f[core] |= 256
    return f, core


def predict(ref, obs, mu0, mu1, train):
    """Surface proxy is reference-only. North target used solely for two scalars."""
    blind = ref * mu1 / mu0
    g = float(np.median(obs[train]/ref[train]))
    c = float(np.median(obs[train]/blind[train]))
    return [ref, ref*g, blind, blind*c], dict(gain=g, terrain_gain=c)


def metrics(r):
    a = np.asarray(r, float)
    return dict(n=a.size, bias=float(a.mean()), mae=float(np.abs(a).mean()),
                rmse=float(np.sqrt(np.mean(a*a))), p95=float(np.percentile(np.abs(a), 95)))


def save_tif(out, profile, name, bands, nodata):
    with rio.open(out/name, "w", driver="GTiff", crs=profile["crs"], transform=profile["transform"],
                  width=profile["width"], height=profile["height"], count=len(bands),
                  tiled=True, compress="deflate", dtype=next(iter(bands.values())).dtype,
                  nodata=nodata) as ds:
        for k, (label, a) in enumerate(bands.items(), 1):
            ds.write(a, k)
            ds.set_band_description(k, label)


def write_csv(path, rows):
    with path.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main(out, right):
    out.mkdir(exist_ok=False)
    audit = json.loads((AUDIT/"summary.json").read_text())
    shifts = [audit[k]["fixed_xy"] for k in PAIRS]
    if audit["inputs"] != IDS or shifts != [[0, 0], [-9, -31]]:
        raise ValueError("frozen 01 inputs changed")
    pvls = [DIAG/"campt_left.pvl", right, DIAG/"campt_third.pvl"]
    cams = [camera(p, s) for p, s in zip(pvls, IDS.values())]
    files = [SRC/f"{key}_C_1m.tif" for key in IDS]
    images = []
    for path, product in zip(files, IDS.values()):
        with rio.open(path) as ds:
            if product not in ds.tags()["INPUT_IMAGE_FILE"] or Path(ds.tags()["DEM_FILE"]).resolve() != DEM.resolve():
                raise ValueError(path)
            if not images:
                profile = ds.profile
            if ds.res != (1, 1) or any(ds.profile[k] != profile[k] for k in ("width","height","crs","transform")):
                raise ValueError("ortho mismatch")
            images.append(ds.read(1, masked=True).filled(np.nan))
    raw = int(np.logical_and.reduce([np.isfinite(im) for im in images]).sum())
    if raw != round(audit["triple_km2"]*1e6):
        raise ValueError("01 footprint changed")
    part, coords = tiles(images[0].shape)
    for k, shift in enumerate(shifts, 1):
        images[k] = align(images[k], *shift)
    print("Computing native C visibility", flush=True)
    mus, masks = terrain(profile, cams)
    flags, good = flags_for(images, masks)
    save_tif(out, profile, "mask.tif", {"flags":flags, "split":part.astype("uint16")}, None)
    files += [DEM, AUDIT/"summary.json", AUDIT/"tiles.csv", *pvls, Path(__file__)]
    report = dict(head=subprocess.check_output(["git","rev-parse","HEAD"], text=True).strip(),
                  python=sys.version, scipy=scipy.__version__, numpy=np.__version__, rasterio=rio.__version__,
                  sha256={str(p):sha(p) for p in files}, inputs=IDS, cameras=cams, fixed_xy=shifts,
                  original_triple_px=raw, flags={s:1 << k for k,s in enumerate(FLAGS)}, counts={})
    for key, region in zip(("full", "north", "south", "gap"), (part>=0, part==1, part==2, part==3)):
        report["counts"][key] = dict(total=int(region.sum()), **{
            s:int(((flags & bit != 0) & region).sum()) for s,bit in report["flags"].items()})
    train, test = good & (part == 1), good & (part == 2)
    used = train | test
    if not train.any() or not test.any():
        raise ValueError("empty domain")
    print(report["counts"], flush=True)
    tile_rows, summary, stress = [], [], []
    for k, pair in enumerate(PAIRS, 1):
        obs = images[k]
        preds, gains = predict(images[0][used], obs[used], mus[0][used], mus[k][used], train[used])
        report[pair] = gains
        bands = {}
        for method, pred in zip(METHODS, preds):
            r = np.full(obs.shape, np.nan, "f4")
            r[used] = obs[used]-pred
            bands[method] = r
            for name, region in (("north", train), ("south", test)):
                summary.append(dict(pair=pair, method=method, split=name, **metrics(r[region])))
            for i,j in coords:
                sl = np.s_[i:i+SIZE, j:j+SIZE]
                if part[i,j] == 3:
                    continue
                patch = r[sl][good[sl]]
                if not patch.size:
                    raise ValueError(f"empty tile {i} {j}")
                tile_rows.append(dict(pair=pair, method=method, split="north" if part[i,j]==1 else "south",
                                      row=i, col=j, **metrics(patch)))
            if pair == "cross_date":
                for dx,dy in ((0,0),(-2,0),(2,0),(0,-2),(0,2)):
                    delta = align(obs, dx, dy)[test]-obs[test]
                    stress.append(dict(method=method, dx=dx, dy=dy, **metrics(r[test]+delta)))
        save_tif(out, profile, pair+".tif", bands, np.nan)
        del bands
    write_csv(out/"tiles.csv", tile_rows)
    write_csv(out/"metrics.csv", summary)
    write_csv(out/"stress.csv", stress)
    (out/"summary.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--right", required=True, type=Path)
    args = ap.parse_args()
    main(args.out, args.right)

