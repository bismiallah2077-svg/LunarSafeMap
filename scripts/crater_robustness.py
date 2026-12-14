"""Sensitivity of relative d/D recovery. Run from repository root."""
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import expit, logit, ndtr, ndtri

ROOT = Path("outputs/geometry/crater_strip")
GRIDS = (8, 12, 20)
LINKS = {"logit": (expit, logit), "probit": (ndtr, ndtri)}
SEED = 20261214


def read(name):
    with (ROOT / name).open() as f:
        return list(csv.DictReader(f))


def change(base, row):
    if 2 * int(row["valid"]) <= int(row["phases"]):
        return np.nan
    value = float(row["ratio"]) / float(base["ratio"]) - 1
    if not np.isfinite(value):
        raise ValueError("Invalid ratio for accepted measurement")
    return value


def data():
    paired = read("paired.csv")
    selected = {int(r["id"]) for r in paired}
    scales = read("scales.csv")
    scores = {(int(r["id"]), int(r["grid"])): r for r in scales}
    assert len(scores) == len(scales)
    entries = []
    for r in sorted(read("review.csv"), key=lambda row: int(row["id"])):
        i = int(r["id"])
        base = scores[i, 4]
        if int(base["valid"]) != 1:
            continue
        entries.append((i, i in selected, float(r["y"]), float(r["D"]), float(base["D"]),
                        float(r["corr"]), float(r["scatter"]), float(r["asymmetry"]),
                        *[change(base, scores[i, g]) for g in GRIDS]))
    a = np.array(entries)
    assert len(np.unique(a[:, 0])) == len(a)
    core = a[a[:, 1] == 1]
    assert len(core) == 65 and len(selected) == 70
    original = {(int(r["id"]), int(r["g"])): float(r["relative_change"]) for r in paired}
    np.testing.assert_allclose(core[:, 8:], [[original[i, g] for g in GRIDS] for i in core[:, 0]],
                               equal_nan=True)
    return core, a


def fit(x, y, link="logit"):
    # Fisher scoring for two coefficients.
    beta = np.zeros(x.shape[1])
    for _ in range(60):
        eta = x @ beta
        p = LINKS[link][0](eta)
        var = np.maximum(p * (1 - p), 1e-15)
        dp = var if link == "logit" else np.exp(-0.5 * eta**2) / np.sqrt(2 * np.pi)
        step = np.linalg.solve((x.T * (dp**2 / var)) @ x, x.T @ ((y - p) * dp / var))
        beta += step
        if np.max(abs(step)) < 1e-8:
            return beta
    raise RuntimeError("No convergence")


def crossing(beta, link="logit"):
    if beta[1] <= 0:
        raise ValueError("No increasing crossing")
    return 10 * np.exp((LINKS[link][1](.9) - beta[0]) / beta[1])


def design(a, tol):
    n = (a[:, 4, None] / GRIDS).ravel()
    y = (np.abs(a[:, 8:]) <= tol).astype(float).ravel()
    return np.c_[np.ones(len(n)), np.log(n / 10)], y


def validation(x, y, groups, link):
    pred = np.empty_like(y)
    base = np.empty_like(y)
    for group in np.unique(groups):
        test = np.repeat(groups == group, 3)
        pred[test] = LINKS[link][0](x[test] @ fit(x[~test], y[~test], link))
        base[test] = np.tile(y[~test].reshape(-1, 3).mean(axis=0), test.sum() // 3)
    return pred, np.mean((pred-y)**2), np.mean((base-y)**2)


def samples(core, all_rows):
    yield "selected", core
    for col, name in [(5, "corr"), (6, "scatter"), (7, "asymmetry")]:
        high = core[:, col] > np.median(core[:, col])
        yield name + "_low", core[~high]
        yield name + "_high", core[high]
    # Restrict unverified proposals to the same initial diameter bins.
    matched = all_rows[(all_rows[:, 3] >= 40) & (all_rows[:, 3] < 320)]
    yield "unselected_candidates", matched[matched[:, 1] == 0]
    yield "all_candidates", matched


def write(name, rows):
    with (ROOT / "robustness" / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    core, candidates = data()
    out = ROOT / "robustness"
    out.mkdir(exist_ok=True)
    blocks = np.argsort(np.argsort(core[:, 2])) // 13
    draws = np.random.default_rng(SEED).integers(0, len(core), (2000, len(core)))
    results, predictions, selection = [], [], []
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10, 4.3), layout="constrained")
    nn = np.geomspace(core[:, 4].min()/20, core[:, 4].max()/8, 220)
    for t in [5, 10, 15, 20]:
        x, y = design(core, t/100)
        for link in LINKS:
            b = fit(x, y, link)
            cut = crossing(b, link)
            loo, bl, gl = validation(x, y, core[:, 0], link)
            spatial, bs, gs = validation(x, y, blocks, link)
            high = loo >= .9
            row = dict(tolerance_pct=t, link=link, successes=int(y.sum()), intercept=b[0],
                       slope=b[1], N90=cut, loo=bl, spatial=bs, grid_loo=gl, grid_spatial=gs,
                       high_n=high.sum(), high_ok=int(y[high].sum()),
                       high_20m=high[2::3].sum(), lower="", upper="")
            if link == "logit":
                cuts = []
                for draw in draws:
                    idx = (3*draw[:, None] + np.arange(3)).ravel()
                    cuts.append(crossing(fit(x[idx], y[idx])))
                lo, hi = np.percentile(cuts, [2.5, 97.5])
                row.update(lower=lo, upper=hi)
                color = ax.plot(nn, expit(b[0]+b[1]*np.log(nn/10)), label=f"{t}%")[0].get_color()
                bx.errorbar(t, cut, yerr=[[cut-lo], [hi-cut]], fmt="o", capsize=4, color=color)
            else:
                bx.plot(t, cut, "kx", ms=8, label="Probit" if t == 5 else None)
            results.append(row)
            for j in range(len(y)):
                predictions.append(dict(id=int(core[j//3, 0]), grid=GRIDS[j%3], tolerance_pct=t,
                                        link=link, block=blocks[j//3], stable=int(y[j]),
                                        loo=loo[j], spatial=spatial[j]))
    for label, a in samples(core, candidates):
        x, y = design(a, .1)
        b = fit(x, y)
        selection.append(dict(group=label, craters=len(a), successes=int(y.sum()),
                              failed=int(np.isnan(a[:, 8:]).sum()), N90=crossing(b),
                              max_N=a[:, 4].max()/8, median_D4=np.median(a[:, 4]),
                              corr=np.median(a[:, 5]), scatter=np.median(a[:, 6]),
                              asymmetry=np.median(a[:, 7])))
    # Fixed scales, no standardization from held-out cases.
    x, y = design(core, .1)
    z = np.repeat(core[:, 5:8], 3, axis=0)
    diagnostics = []
    for name, cols in [("N", []), ("corr", [0]), ("scatter", [1]),
                       ("asymmetry", [2]), ("all", [0, 1, 2]),
                       ("asymmetry_interaction", [2])]:
        design_matrix = np.column_stack((x, z[:, cols]))
        if name == "asymmetry_interaction":
            design_matrix = np.column_stack((design_matrix, z[:, 2] * x[:, 1]))
        rec = dict(extra=name)
        for tag, groups in [("loo", core[:, 0]), ("spatial", blocks)]:
            pred, score, _ = validation(design_matrix, y, groups, "logit")
            losses = ((pred-y)**2).reshape(-1, 3).mean(axis=1)
            rec[tag] = score
            rec[tag+"_loss"] = losses
        diagnostics.append(rec)
    for tag in ("loo", "spatial"):
        base = diagnostics[0][tag+"_loss"]
        for rec in diagnostics:
            delta = rec.pop(tag+"_loss") - base
            rec[tag+"_delta"] = delta.mean()
            rec[tag+"_lo"], rec[tag+"_hi"] = np.percentile(delta[draws].mean(axis=1), [2.5, 97.5])
    write("quality_cv.csv", diagnostics)
    write("models.csv", results)
    write("selection.csv", selection)
    write("heldout.csv", predictions)
    manifest = dict(seed=SEED, bootstrap=len(draws), inputs={
        name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
        for name in ["paired.csv", "scales.csv", "review.csv"]})
    (out/"manifest.json").write_text(json.dumps(manifest, indent=2)+"\n")
    ax.axhline(.9, ls=":", color="gray")
    ax.set(title="Relative d/D stability | 65 craters", xlabel="Pixels across crater (D4 / g)",
           ylabel="Fitted probability")
    ax.legend(title="Tolerance")
    bx.axhline(core[:, 4].max()/20, ls=":", color="gray", label="Max N observed at 20 m")
    bx.set(title="Logit with crater bootstrap 95% intervals", xlabel="Tolerance (%)",
           ylabel="Pixels at 90% predicted stability", xticks=[5, 10, 15, 20])
    bx.legend()
    fig.savefig(out/"robustness.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
