"""03-B. No-background diagnostic for the frozen 03-A operator, without refitting."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
import rasterio

import impact_inject as s


def main(src, out):
    plan = json.loads((src/"plan.json").read_text())
    if s.RULES != plan["rules"] or s.m.sha(Path(s.__file__)) != plan["sha256"][str(Path(s.__file__))]:
        raise ValueError("operator changed")
    with rasterio.open(src/"support.tif") as ds:
        valid = ds.read(1).astype(bool)
    pts = s.sites(valid)
    with (src/"sites.csv").open() as f:
        sites = list(csv.DictReader(f))
    np.testing.assert_allclose(pts[:,:2],[[float(r["row"])-1424,float(r["col"])-48] for r in sites])
    cuts = json.loads((src/"frozen.json").read_text())["thresholds"]
    with (src/"recovery.csv").open() as f:
        rows = list(csv.DictReader(f))
    out.mkdir(exist_ok=False)
    inputs = [src/f for f in ["plan.json","frozen.json","support.tif","sites.csv","recovery.csv"]]
    (out/"manifest.json").write_text(json.dumps({str(p):s.m.sha(p) for p in inputs+[Path(__file__)]},indent=2))
    zero = np.zeros_like(valid,dtype="f4")
    assert not s.discover(zero,valid,min(cuts.values())).size
    result = []
    for d in s.RULES["sizes"]:
        for pct in s.RULES["pct"]:
            for sign in s.RULES["signs"]:
                x = s.inject(valid.shape,pts,d,sign*pct/100)
                p = s.peaks(x,valid)
                for key,cut in cuts.items():
                    raw, = [r for r in rows if r["pair"]+"_"+r["method"]==key and
                            int(r["diameter_m"])==d and int(r["contrast_pct"])==sign*pct]
                    detected = p[np.abs(p[:,2])>cut]
                    count = int(np.isfinite(s.match(detected,pts,d,sign)).sum())
                    z = dict(pair=raw["pair"],method=raw["method"],diameter_m=d,contrast_pct=sign*pct,
                             n=len(pts),clean_count=count,clean_rate=count/len(pts),
                             actual_count=int(raw["recovered"]),actual_rate=float(raw["rate"]),
                             cut=cut,max_signed_score=float(np.max(sign*p[:,2])))
                    result.append(z)
                    if raw["pair"]=="cross_date" and sign*pct==-60:
                        print(key,d,count,z["max_signed_score"])
    assert len(result)==160
    assert all(r["clean_count"]==0 for r in result if r["pair"]=="cross_date" and r["contrast_pct"]>=-40)
    s.m.write_csv(out/"diagnostic.csv",result)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--source",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args = parser.parse_args()
    main(args.source,args.out)

