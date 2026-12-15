"""03-A. Frozen spatial holdout with paired synthetic photometric perturbations."""
import argparse
import csv
import json
from pathlib import Path
import sys
import subprocess

import numpy as np
import rasterio as rio
from scipy.ndimage import uniform_filter, maximum_filter, minimum_filter
from scipy.spatial import cKDTree

if __package__:
    from . import impact_light as m
else:
    import impact_light as m

PRIOR = m.BASE/"impact_light_02A_v1/run01"
RULES = dict(seed=20261214, sizes=[4, 8, 16, 24], pct=[5, 10, 20, 40, 60],
             signs=[1, -1], radii=[1, 3, 6, 9], budget_per_km2=50, min_recovery=.80,
             train=[48, 1328, 48, 1840], test=[1424, 1744, 48, 1840],
             guard=27, nms=3, bootstrap=2000)
METHODS = ("gain", "terrain_gain")


def domain(good):
    return minimum_filter(good.astype("u1"), size=55, mode="constant", cval=0).astype(bool)


def peaks(a, valid):
    """Largest unsigned box-versus-ring contrast across scales, then 7x7 NMS."""
    best = np.zeros_like(a)
    size = np.zeros_like(a, dtype="u1")
    for d, r in zip(RULES["sizes"], RULES["radii"]):
        small, large = 2*r+1, 2*d+1
        z = (uniform_filter(a, small)-uniform_filter(a, large))/(1-(small/large)**2)
        take = np.abs(z) > np.abs(best)
        best[take] = z[take]
        size[take] = d
    mag = np.abs(best)
    y, x = np.where(valid & (mag > 0) & (maximum_filter(mag, 7) == mag))
    return np.column_stack((y, x, best[y, x], size[y, x]))


def threshold(p, n):
    budget = int(n*RULES["budget_per_km2"]/1e6)
    if budget < 1 or len(p) <= budget:
        raise ValueError("insufficient calibration domain")
    return float(np.sort(np.abs(p[:, 2]))[::-1][budget])


def discover(a, valid, t):
    p = peaks(a, valid)
    return p[np.abs(p[:, 2]) > t]


def sites(valid):
    rng = np.random.default_rng(RULES["seed"])
    rows = []
    for y in range(40, 320, 80):
        for x in range(48, 1750, 64):
            i,j = np.array([y,x])+rng.integers(-5, 6, size=2)
            if not valid[i-6:i+7, j-6:j+7].all():
                continue
            rows.append([i+rng.uniform(-.45,.45), j+rng.uniform(-.45,.45),
                         rng.uniform(.70,1), rng.uniform(0,np.pi), (i//160)*7+j//256])
    return np.array(rows)


def inject(shape, points, d, contrast):
    """Log of a target-side brightness multiplier with a tapered elliptical profile."""
    out = np.zeros(shape, dtype="f4")
    y, x = np.mgrid[-17:18,-17:18]
    for cy,cx,q,theta,_ in points:
        i,j = round(cy),round(cx)
        dy, dx = y+i-cy, x+j-cx
        u = np.cos(theta)*dx+np.sin(theta)*dy
        v = np.cos(theta)*dy-np.sin(theta)*dx
        r = 2*np.hypot(u*np.sqrt(q),v/np.sqrt(q))/d
        w = .5+.5*np.cos(np.pi*np.clip((r-.6)/.4,0,1))
        out[i-17:i+18,j-17:j+18] = np.log1p(contrast*w)
    return out


def match(p, points, d, sign=0):
    if sign:
        p = p[p[:,2]*sign > 0]
    if not len(p):
        return np.full(len(points), np.inf)
    dist = cKDTree(p[:,:2]).query(points[:,:2])[0]
    return np.where(dist <= max(2,d/4),dist,np.inf)


def block_weights(points):
    _, ids = np.unique(points[:,4], return_inverse=True)
    n = int(ids.max())+1
    rng = np.random.default_rng(RULES["seed"]+1)
    return rng.multinomial(n, np.full(n, 1/n), size=RULES["bootstrap"])[:,ids]


def interval(b, w):
    low, high = np.percentile((w*b).sum(axis=1)/w.sum(axis=1),[2.5,97.5])
    return float(low),float(high)


def region(box, split, prior, cams):
    i,k,j,l = box
    win = rio.windows.Window(j,i,l-j,k-i)
    with rio.open(PRIOR/"mask.tif") as ds:
        flags, part = ds.read(window=win)
        profile = dict(ds.profile, width=l-j, height=k-i, transform=ds.window_transform(win))
    if not (part==split).all():
        raise ValueError("wrong split")
    good = flags==256
    ims = []
    for key,(dx,dy) in zip(m.IDS,[[0,0],*prior["fixed_xy"]]):
        with rio.open(m.SRC/f"{key}_C_1m.tif") as ds:
            ims.append(ds.read(1,window=rio.windows.Window(j+dx,i+dy,l-j,k-i),masked=True).filled(np.nan))
    mus, _ = m.terrain(profile,cams)
    out = {}
    for n,pair in enumerate(m.PAIRS,1):
        for method in METHODS:
            pred = ims[0][good]
            if method=="terrain_gain":
                pred = pred*mus[n][good]/mus[0][good]
            pred = pred*prior[pair][method]
            if not np.all(np.isfinite(pred) & (pred>0) & (ims[n][good]>0)):
                raise ValueError("invalid support")
            if split==1:
                with rio.open(PRIOR/(pair+".tif")) as ds:
                    ref = ds.read(2 if method=="gain" else 4,window=win)[good]
                np.testing.assert_allclose(ims[n][good]-pred,ref,atol=2e-6,rtol=0)
            a = np.zeros(good.shape,dtype="f4")
            a[good] = np.log(ims[n][good]/pred)
            out[pair,method] = a
    return out,domain(good),profile


def main(out):
    out.mkdir(exist_ok=False)
    prior = json.loads((PRIOR/"summary.json").read_text())
    if prior["fixed_xy"] != [[0,0],[-9,-31]] or prior["inputs"] != m.IDS:
        raise ValueError("unexpected inputs")
    for path,digest in prior["sha256"].items():
        if m.sha(Path(path)) != digest:
            raise ValueError(path)
    paths = [PRIOR/name for name in ("mask.tif","summary.json","same_day.tif","cross_date.tif")]
    paths += [Path(__file__),Path(m.__file__)]
    manifest = dict(rules=RULES,sha256={str(p):m.sha(p) for p in paths},
                    head=subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip(),
                    python=sys.version,numpy=np.__version__,scipy=m.scipy.__version__)
    (out/"plan.json").write_text(json.dumps(manifest,indent=2)+"\n")
    train, north, _ = region(RULES["train"],1,prior,prior["cameras"])
    cut = {}
    for key,a in train.items():
        p = peaks(a,north)
        cut[key] = threshold(p,int(north.sum()))
    (out/"frozen.json").write_text(json.dumps(dict(train_px=int(north.sum()),
        thresholds={f"{k}_{l}":v for (k,l),v in cut.items()}),indent=2)+"\n")
    print("Frozen",cut,flush=True)
    test, valid, profile = region(RULES["test"],3,prior,prior["cameras"])
    pts = sites(valid)
    if len(pts)<60 or len(np.unique(pts[:,4]))<10:
        raise ValueError("insufficient test coverage")
    w = block_weights(pts)
    n = int(valid.sum())
    yy,xx = RULES["test"][::2]
    m.save_tif(out,profile,"support.tif",{"search":valid.astype("u1")},None)
    m.write_csv(out/"sites.csv",[dict(site=h,row=cy+yy,col=cx+xx,axis_ratio=q,angle_rad=t,block=int(b))
                                 for h,(cy,cx,q,t,b) in enumerate(pts)])
    bg, details, control = {}, [], []
    for key,a in test.items():
        pair, method = key
        p = bg[key] = discover(a,valid,cut[key])
        control.append(dict(pair=pair,method=method,threshold=cut[key],north_px=int(north.sum()),
                            search_px=n,count=len(p),per_km2=len(p)*1e6/n))
        for i,j,z,d in p:
            details.append(dict(pair=pair,method=method,row=int(i)+yy,col=int(j)+xx,score=z,scale=int(d)))
    m.write_csv(out/"background.csv",control)
    if details:
        m.write_csv(out/"peaks.csv",details)
    print("Sites",len(pts),"controls",control,flush=True)
    results, trials, comparisons = [], [], []
    for d in RULES["sizes"]:
        for pct in RULES["pct"]:
            for sign in RULES["signs"]:
                delta = inject(valid.shape,pts,d,sign*pct/100)
                hits = {}
                for key,a in test.items():
                    pair, method = key
                    p = discover(a+delta,valid,cut[key])
                    old = np.isfinite(match(bg[key],pts,d))
                    dist = match(p,pts,d,sign)
                    found = np.isfinite(dist)
                    hit = hits[key] = found & ~old
                    lo,hi = interval(hit,w)
                    info = dict(pair=pair,method=method,diameter_m=d,contrast_pct=pct*sign)
                    results.append(dict(**info,n=len(pts),preexisting=int(old.sum()),raw=int(found.sum()),
                                        recovered=int(hit.sum()),rate=float(hit.mean()),low=lo,high=hi))
                    for h in range(len(pts)):
                        trials.append(dict(**info,site=h,old=int(old[h]),found=int(found[h]),
                                           recovered=int(hit[h]),distance_px=float(dist[h]) if found[h] else ""))
                for pair in m.PAIRS:
                    diff = hits[pair,METHODS[1]].astype(int)-hits[pair,METHODS[0]]
                    lo,hi = interval(diff,w)
                    comparisons.append(dict(pair=pair,diameter_m=d,contrast_pct=pct*sign,
                                            difference=float(diff.mean()),low=lo,high=hi))
        print("Finished",d,flush=True)
    m.write_csv(out/"recovery.csv",results)
    m.write_csv(out/"trials.csv",trials)
    m.write_csv(out/"paired.csv",comparisons)
    limits = []
    for pair,method in test:
        for d in RULES["sizes"]:
            for s in RULES["signs"]:
                rr = [r for r in results if (r["pair"],r["method"],r["diameter_m"])==(pair,method,d)
                      and s*r["contrast_pct"]>0]
                def boundary(col):
                    return next((abs(r["contrast_pct"]) for i,r in enumerate(rr)
                                 if min(t[col] for t in rr[i:])>=RULES["min_recovery"]), "NA")
                limits.append(dict(pair=pair,method=method,diameter_m=d,sign=s,
                                   min_pct=boundary("rate"),conservative_pct=boundary("low")))
    m.write_csv(out/"limits.csv",limits)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out",type=Path,required=True)
    main(parser.parse_args().out)

