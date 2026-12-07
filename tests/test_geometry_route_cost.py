import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from geometry_route_cost import (benchmark_pairs, components, penalty, policy_masks,
                                 route, route_metrics)


def test_cost_and_policies():
    p = np.array([[1.0, .9, 0.0], [.95, -9999, .5]])
    cls = np.array([[1, 1, 2], [3, 0, 2]], dtype=np.uint8)
    gross = np.zeros_like(cls)
    gross[1, 2] = 1
    masks = policy_masks(p, cls, gross)
    assert masks["strict_0.95"].sum() == 1
    assert masks["soft"].sum() == 3
    assert penalty(np.array([1.0, .9, .01, 0.0])).tolist()[-1] == pytest.approx(
        penalty(np.array([.01]))[0])


def test_four_connectivity_and_strict_corner():
    mask = np.array([[1, 0], [0, 1]], dtype=bool)
    _, n = components(mask)
    assert n == 2
    assert route(mask, np.ones((2, 2)), (0, 0), (1, 1), 20) is None
    mask[0, 1] = 1
    assert route(mask, np.ones((2, 2)), (0, 0), (1, 1), 20) == [(0, 0), (0, 1), (1, 1)]
    mask[1, 0] = 1
    assert route(mask, np.ones((2, 2)), (0, 0), (1, 1), 20) == [(0, 0), (1, 1)]


def test_route_avoids_high_cost_and_is_repeatable():
    mask = np.ones((3, 5), dtype=bool)
    density = np.ones((3, 5))
    density[1, 1:4] = 100
    first = route(mask, density, (1, 0), (1, 4), 20)
    assert first == route(mask, density, (1, 0), (1, 4), 20)
    assert all(r != 1 for r, _ in first[1:-1])


def test_benchmarks_and_metric_conservation():
    mask = np.zeros((5, 6), dtype=bool)
    mask[:3, :2] = True
    mask[3:, 4:] = True
    labels, _ = components(mask)
    pairs = benchmark_pairs(labels)
    assert pairs["within"] == ((0, 0), (2, 0))
    assert labels[pairs["bridge"][0]] != labels[pairs["bridge"][1]]
    path = [(0, 0), (0, 1), (1, 1)]
    p = np.ones((2, 2))
    p[0, 1] = .8
    cls = np.array([[1, 1], [1, 2]], dtype=np.uint8)
    risk = np.array([[4, 2], [4, 0]], dtype=np.uint8)
    m = route_metrics(path, p, cls, risk, np.ones((2, 2)), 20)
    assert m["length_m"] == 40
    assert m["safe_m"] == 30
    assert m["caution_m"] == 10
    assert m["safe_code2_m"] == 20
    assert m["p05_length_weighted"] == .8
    assert m["p50_length_weighted"] == .8
    risk[0, 1] = 0
    with pytest.raises(ValueError, match="conserve"):
        route_metrics(path, p, cls, risk, np.ones((2, 2)), 20)
