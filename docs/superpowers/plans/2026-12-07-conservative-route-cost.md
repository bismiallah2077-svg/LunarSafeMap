# Conservative Route Cost Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [x]`) syntax for tracking.

**Goal:** Produce auditable C 20 m conservative corridor costs and two fixed route comparisons.

**Architecture:** Read four aligned GeoTIFFs, derive policy masks and four-neighbour components, then search the strict no-corner eight-neighbour graph with octile A*. A single route metric writer records length-weighted probabilities and class exposure; final maps and reports remain separate from upstream safety propagation.

**Tech Stack:** Python 3, NumPy, SciPy, rasterio, pytest.

**Spec:** `docs/superpowers/specs/2026-12-06-conservative-route-cost-design.md`

**Execution status (2026-12-07):** Tasks 1–3 implemented and focused tests passed; real C20m outputs and report generated. The vector route output uses GeoPackage to preserve the lunar CRS.

## Global Constraints

- Use only formal C 20 m inputs and preserve lunar CRS, transform, NoData and 20 m pixel size.
- Cost density `1 + alpha * -log(max(P, 0.01))`; alpha scan `0,1,5,10,20`.
- Strict masks `class==1 and P>=0.5/0.9/0.95`; soft `class in {1,2}`; both exclude gross/NoData.
- Four-neighbour components, eight-direction search with both orthogonal cells open on a diagonal.
- Never call this vehicle performance, route success probability or confirmed false-safe.

## Review Focus

- Misaligned grids must fail before route search.
- A diagonal through blocked side cells must fail.
- A disconnected cross-island pair must produce an explicit no-route row.
- Safe risk-code lengths plus caution length must equal total route length.
- Identical input and config must reproduce endpoint and path ordering.

---

### Task 1: Cost and graph core

**Files:** Create `scripts/geometry_route_cost.py`; create `tests/test_geometry_route_cost.py`.

**Interfaces:** `policy_masks(p, classes, gross) -> dict[str,np.ndarray]`; `components(mask) -> (labels,count)`; `route(mask, density, start, goal, pixel_m) -> list[tuple[int,int]] | None`.

- [x] Write small-array tests for masks, cost clipping, four-neighbour components, strict corner rule, octile A* optimality and deterministic ties.
- [x] Run focused tests and observe failures.
- [x] Implement pure functions and rerun focused tests.

### Task 2: Fixed benchmarks and metrics

**Files:** Modify `scripts/geometry_route_cost.py`; extend `tests/test_geometry_route_cost.py`.

**Interfaces:** `benchmark_pairs(labels) -> dict`; `route_metrics(path, p, classes, risk, density, pixel_m) -> dict`.

- [x] Write tests for largest/second-largest component selection, centroid-nearest cross pair, weighted probability quantiles, both length conservation identities and unreachable scenarios.
- [x] Implement the two preregistered pairs, metric calculation and stable scenario order.
- [x] Run focused tests.

### Task 3: Real C20m products and audit

**Files:** Create `configs/geometry_route_cost.json`; modify `scripts/geometry_route_cost.py`; create `docs/geometry_route_cost_results_CN.md`.

- [x] Implement strict input-grid and risk-code assertions, GeoTIFF/GeoPackage/CSV/manifest output, and `--config` CLI.
- [x] Run against the actual C20m rasters; record both benchmark pairs and the alpha scan without selecting routes post hoc.
- [x] Re-run and compare output hashes for determinism; run `pytest tests/test_geometry_route_cost.py` and `git diff --check`.
- [x] Document numerical results, saturation, connectivity and scientific limits. Commit selected small final products, preserving large upstream outputs locally.
