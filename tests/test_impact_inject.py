"""03-A tests for science rules, sensitivity and saved outputs."""
import csv
import json
import os
from pathlib import Path

import numpy as np
import pytest
import rasterio
from scipy.spatial.distance import pdist

from scripts import impact_inject as s


def test_support_buffer():
    good = np.ones((100,100),bool)
    good[50,50] = False
    ok = s.domain(good)
    assert not ok.any()
    good[50,50] = True
    assert s.domain(good).sum() == 46**2
    north,south = s.RULES["train"],s.RULES["test"]
    assert south[0]-north[1] >= 80 and 1840-south[1]>=80


def test_injection_flux():
    p = np.array([[40,40,.85,.2,0]])
    for c in [-.6,.4]:
        a = s.inject((80,80),p,16,c)
        assert np.exp(a[40,40]) == pytest.approx(1+c)
        assert not a[:29].any()
        assert not a[:,52:].any()


def test_noiseless_recovery_and_sign():
    points = np.array([[40,40,1.,0,0]])
    valid = s.domain(np.ones((81,81),bool))
    assert not len(s.discover(np.zeros(valid.shape),valid,.05))
    for d in s.RULES["sizes"]:
        for sign in [-1,1]:
            a = s.inject(valid.shape,points,d,.4*sign)
            p = s.discover(a,valid,.05)
            assert np.isfinite(s.match(p,points,d,sign)[0])
            assert not np.isfinite(s.match(p,points,d,-sign)[0])


def test_cut_and_matching():
    p = np.array([[1,1,-i,4] for i in range(1,201)])
    cut = s.threshold(p,2_105_801)
    assert (abs(p[:,2])>cut).sum()==105
    assert np.isfinite(s.match(p,np.array([[1,7]]),24)[0])
    assert np.isinf(s.match(p,np.array([[1,7]]),16)[0])


def test_site_separation():
    v = s.domain(np.ones((320,1792),bool))
    pts = s.sites(v)
    np.testing.assert_equal(pts,s.sites(v))
    assert pdist(pts[:,:2]).min()>50
    assert np.unique(pts[:,4]).size==14


def test_local_response():
    # An isolated target and simultaneous injections give the same central scores.
    valid = s.domain(np.ones((320,1792),bool))
    pts = s.sites(valid)
    bg = np.random.default_rng(9).normal(size=valid.shape).astype("f4")*.08
    for d in (4,24):
        a = s.inject(valid.shape,pts,d,-.6)
        b = s.inject(valid.shape,pts[3:4],d,-.6)
        u = s.match(s.discover(bg+a,valid,.05),pts[3:4],d,-1)
        v = s.match(s.discover(bg+b,valid,.05),pts[3:4],d,-1)
        np.testing.assert_equal(u,v)


@pytest.mark.skipif("IMPACT03" not in os.environ,reason="local saved results")
def test_saved():
    out=Path(os.environ["IMPACT03"])
    def read(name):
        with (out/(name+".csv")).open() as f:
            return list(csv.DictReader(f))
    with rasterio.open(out/"support.tif") as ds:
        va = ds.read(1).astype(bool)
    site = read("sites")
    pts = s.sites(va)
    assert np.unique(pts[:,4]).size==14
    assert len(site)==len(pts)
    assert len(read("limits"))==32
    for r in read("background"):
        assert int(r["search_px"])==va.sum()
        p = [t for t in read("peaks") if t["pair"]==r["pair"] and t["method"]==r["method"]]
        assert int(r["count"])==len(p)
        assert all(abs(float(t["score"]))>float(r["threshold"]) for t in p)
    trials = read("trials")
    assert len(trials)==160*len(site)
    assert len(read("recovery"))==160
    for r in read("recovery"):
        sample = [t for t in trials if all(t[k]==r[k] for k in ("pair","method","diameter_m","contrast_pct"))]
        assert len(set(t["site"] for t in sample))==len(site)==len(sample)
        n = sum(int(t["found"]) and not int(t["old"]) for t in sample)
        assert n==int(r["recovered"])
        assert n/len(site)==pytest.approx(float(r["rate"]))
    for file,h in json.loads((out/"plan.json").read_text())["sha256"].items():
        assert s.m.sha(Path(file))==h

