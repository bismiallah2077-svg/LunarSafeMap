#!/usr/bin/env python3
"""Render browse PNGs from the committed C20m safety and V2 route products."""
from __future__ import annotations

import sqlite3
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.lines import Line2D
import numpy as np
import rasterio
from shapely import wkb


ROOT = Path(__file__).resolve().parents[1]
SAFETY = ROOT / "outputs/formal_abc_20261203/safety.P9e6PS/results/C/support_20m"
ROUTES = ROOT / "outputs/formal_abc_20261203/route.C20m.v2/routes.gpkg"
OUT = ROOT / "docs/figures"


def read_map(name: str):
    with rasterio.open(SAFETY / name) as ds:
        data = ds.read(1, masked=True)
        bounds = ds.bounds
        extent = (bounds.left / 1000, bounds.right / 1000,
                  bounds.bottom / 1000, bounds.top / 1000)
        return data, extent, ds.crs


def route_geometry(policy: str):
    with sqlite3.connect(ROUTES) as db:
        row = db.execute("SELECT geom FROM routes WHERE policy = ?", (policy,)).fetchone()
    if row is None:
        raise ValueError(f"missing route: {policy}")
    blob = row[0]
    if blob[:2] != b"GP":
        raise ValueError("expected GeoPackage geometry")
    envelope_bytes = {0: 0, 1: 32, 2: 48, 3: 48, 4: 64}[(blob[3] >> 1) & 7]
    return wkb.loads(blob[8 + envelope_bytes:])


def canvas(title: str, extent):
    fig, ax = plt.subplots(figsize=(6.5, 13), dpi=170)
    fig.subplots_adjust(left=0.17, right=0.82, bottom=0.07, top=0.95)
    ax.set_facecolor("#e9ecef")
    ax.set_xlim(extent[0], extent[1])
    ax.set_ylim(extent[2], extent[3])
    ax.set_aspect("equal")
    ax.set_xlabel("Easting relative to 354.81 E (km)")
    ax.set_ylabel("Northing (km)")
    ax.set_title(title, fontsize=12)
    return fig, ax


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    probability, extent, crs = read_map("prob_safe_core.tif")
    risks, risk_extent, risk_crs = read_map("potential_false_safe_class.tif")
    if extent != risk_extent or crs != risk_crs:
        raise ValueError("safety products do not share a map grid")

    fig, ax = canvas("C branch | 20 m landing safety probability", extent)
    im = ax.imshow(probability, extent=extent, origin="upper", vmin=0, vmax=1,
                   cmap="viridis", interpolation="nearest")
    fig.colorbar(im, ax=ax, pad=0.02, label="P(safe core)", shrink=0.7)
    fig.savefig(OUT / "c20m_safety_probability.png", bbox_inches="tight")
    plt.close(fig)

    fig, ax = canvas("C branch | potential false-safe classes", extent)
    cmap = ListedColormap(["#e9ecef", "#a50026", "#f46d43", "#fee08b", "#1a9850"])
    classes = np.ma.masked_where(np.asarray(risks) == 0, np.asarray(risks))
    ax.imshow(classes, extent=extent, origin="upper", cmap=cmap,
              norm=BoundaryNorm(np.arange(-0.5, 5.5), cmap.N), interpolation="nearest")
    handles = [Line2D([0], [0], marker="s", color="none", markerfacecolor=cmap(i),
                      markersize=9, label=label) for i, label in enumerate(
        ["0: other / outside", "1: safe, P < 0.50", "2: safe, P 0.50–0.90",
         "3: safe, P 0.90–0.95", "4: robust safe, P ≥ 0.95"])]
    ax.legend(handles=handles, loc="lower left", fontsize=7, framealpha=0.95)
    fig.savefig(OUT / "c20m_potential_false_safe.png", bbox_inches="tight")
    plt.close(fig)

    fig, ax = canvas("C branch | V2 rover corridor examples", extent)
    ax.imshow(probability, extent=extent, origin="upper", vmin=0, vmax=1,
              cmap="Greys", alpha=0.7, interpolation="nearest")
    for policy, color, label in [
        ("rover_s20_r1_slope_weighted", "#0072B2", "20° / 1 m weighted"),
        ("rover_s20_r2_slope_weighted", "#D55E00", "20° / 2 m weighted"),
    ]:
        line = route_geometry(policy)
        x, y = line.xy
        ax.plot(np.asarray(x) / 1000, np.asarray(y) / 1000,
                color=color, linewidth=1.5, label=label)
    ax.legend(loc="lower left", fontsize=8, framealpha=0.95)
    fig.text(0.17, 0.03, "Regional corridor screening; vehicle clearance not assessed.", fontsize=8)
    fig.savefig(OUT / "c20m_rover_routes_v2.png", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
