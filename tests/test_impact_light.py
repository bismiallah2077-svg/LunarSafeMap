"""Synthetic invariants and optional local integration checks for 02-A."""
import csv
import os
from pathlib import Path

import numpy as np
import pytest
import rasterio as rio

from scripts import impact_light as m


def test_frozen_sign_no_wrap():
    a = np.arange(30., dtype="f4").reshape(5,6)
    b = m.align(a, -1, -2)
    np.testing.assert_equal(b[2:,1:], a[:-2,:-1])
    assert np.isnan(b[:2]).all() and np.isnan(b[:,0]).all()
    np.testing.assert_equal(m.align(a, 1, 2)[:-2,:-1], a[2:,1:])


def test_light_sign_and_flat():
    assert m.cosine(0., 0., 180, 30) == pytest.approx(.5)
    assert m.cosine(.2, 0, 90, 30) < m.cosine(.2, 0, 270, 30)
    assert m.cosine(0, .2, 0, 30) < m.cosine(0, .2, 180, 30)


def test_ridge_and_missing_ray():
    z = np.zeros((17, 17), "f4")
    z[:,10] = 6
    def check(az):
        b, u = m.rays(z, az, 25., halo=5, steps=3)
        return bool(b[3,3]), bool(u[3,3])
    assert check(90) == (True, False)
    assert check(270) == (False, False)
    z[:,10] = np.nan
    assert check(90) == (False, True)


def test_mask_and_margin():
    a = np.ones((25, 25))
    a[6,6], a[12,12] = np.nan, 0.
    masks = [np.zeros_like(a, bool) for _ in range(5)]
    for k, mask in enumerate(masks):
        mask[18, 5+k] = True
    f, good = m.flags_for([a], masks)
    assert f[6,6] == 1 and f[12,12] == 2
    np.testing.assert_equal(f[18,5:10], [4,8,16,32,64])
    assert f[14,14] == 128 and good[8,9] and f[8,9] == 256
    assert not good[:2].any()


def test_no_holdout_fit_or_target_albedo():
    x = np.ones(4)
    obs = np.array([2., 2., 1., 1.])
    train = np.array([True, True, False, False])
    def run():
        return m.predict(x, obs, x, .5*x, train)
    p, g = run()
    assert g == {"gain":2., "terrain_gain":4.}
    obs[~train] = 100
    np.testing.assert_equal(run()[0], p)
    obs[train] = 7
    np.testing.assert_equal(run()[0][2], .5*x)


def test_gap():
    assert [m.split(i,3200) for i in (1264,1265,1679,1680)] == [1,3,3,2]


@pytest.mark.skipif("IMPACT_RUN" not in os.environ, reason="local data only")
def test_saved_support_and_metrics():
    out = Path(os.environ["IMPACT_RUN"])
    with rio.open(out/"mask.tif") as ds:
        flags, part = ds.read()
        grid = ds.crs, ds.transform
    with (out/"metrics.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 16
    used = (flags==256) & np.isin(part, [1,2])
    for pair in m.PAIRS:
        with rio.open(out/(pair+".tif")) as ds:
            assert grid == (ds.crs, ds.transform) and ds.descriptions == m.METHODS
            for k, method in enumerate(m.METHODS, 1):
                a = ds.read(k)
                np.testing.assert_equal(np.isfinite(a), used)
                for s, label in ((1, "north"), (2, "south")):
                    row, = [r for r in rows if (r["pair"], r["method"], r["split"]) == (pair, method, label)]
                    b = a[used & (part==s)].astype(float)
                    assert b.size == int(row["n"])
                    assert np.abs(b).mean() == pytest.approx(float(row["mae"]), abs=1e-11)

