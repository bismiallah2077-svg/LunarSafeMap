# Formal A/B/C Geometry Chain Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build and execute an auditable same-pair A (raw camera), B (bundle-adjusted), and C (B plus frozen LOLA alignment) geometry chain, then produce deterministic branch transitions and the final C safety-probability products.

**Architecture:** A versioned JSON experiment contract drives a resume-safe command planner and runner. Seed creation, A/B stereo, native-grid gross-error masking, B orbit-level OOF calibration, frozen C alignment, and common-grid safety comparison remain separate stages with immutable manifests. Scientific algorithms are implemented as pure functions with synthetic tests; ASP/ISIS execution is an explicit stage using new output prefixes.

**Tech Stack:** Python 3, pytest, NumPy, rasterio/GDAL, SciPy, ISIS 10.0.0, Ames Stereo Pipeline 3.7.0, JSON/CSV/Markdown manifests.

**Spec:** `docs/superpowers/specs/2026-12-03-formal-abc-geometry-chain-design.md`

## Global Constraints

- Work in `/home/zwx/projects/LunarSafeMap`; do not overwrite existing `week4`, preliminary propagation, or LOLA CV products.
- Use the two calibrated unprojected Rimae Bode cubes for `M1406988604LE` and `M1406995626LE`.
- Seed cube reduction must use ISIS `reduce`; 5064 samples selects 8× because 16× yields fewer than 400 columns.
- A and B commands differ only by B's formal `--bundle-adjust-prefix`; projection, grid, stereo, filtering, and point2dem options remain identical.
- Disable stereo `enable-fill-holes` and point2dem DEM hole filling in the formal run.
- Compute gross-error votes on the aligned left-image grid using F/RD/GoodPixelMap and PC band 4; keep IntersectionErr only as a DEM-grid audit product.
- Use branch-local `max(10 m, median + 6 × NMAD)` ray-error thresholds; never pool A and B distributions.
- Preserve Orbit-level train/check separation; do not tune BA, masks, or C transforms using held-out LOLA or safety results.
- Do not push, publish, or create a release without explicit user authorization.

## Review Focus

- A/B bimodal ray-error inputs must still detect B errors above 10 m; pinned in Task 3.
- Missing or non-5064 cube widths must choose a safe reduction factor or stop; pinned in Task 1.
- F/RD/GoodPixelMap/PC shape mismatch must stop before voting; pinned in Task 3.
- A partially completed ASP stage with a changed config hash must not resume into the old prefix; pinned in Task 2.
- Orbit folds with overlap, omission, or duplicate OOF use must fail validation; pinned in Task 4.

---

### Task 1: Formal experiment contract and seed planner

**Files:**
- Create: `configs/formal_abc_geometry.json`
- Create: `scripts/formal_abc_geometry.py`
- Create: `tests/test_formal_abc_geometry.py`
- Modify: `docs/script_index.md`

**Interfaces:**
- Consumes: calibrated cube paths and frozen ASP/ISIS/grid parameters from the JSON contract.
- Produces: `choose_isis_reduce_factor(samples: int, preferred: int = 16, min_width: int = 400) -> int`, `build_seed_commands(config: dict) -> list[list[str]]`, `build_branch_commands(config: dict, branch: str) -> list[list[str]]`, and a CLI with `plan`, `validate`, and `run-stage` actions.

- [ ] **Step 1: Write failing planner tests**

Add tests asserting 5064 samples selects 8×, 10000 selects 16×, too-narrow inputs raise a validation error, seed commands invoke `getkey` then ISIS `reduce`, A/B command vectors are identical after removing only B's BA prefix pair, stereo uses `--alignment-method none`, and no fill-hole option is enabled.

- [ ] **Step 2: Run the focused tests and confirm RED**

Run: `pytest -q tests/test_formal_abc_geometry.py`
Expected: FAIL because the formal planner does not exist.

- [ ] **Step 3: Implement the minimal contract loader and pure command builders**

The runner must emit shell-safe argv arrays, reject output prefixes that already contain a different config hash, record software versions, and never execute during `plan`.

- [ ] **Step 4: Run the focused tests and confirm GREEN**

Run: `pytest -q tests/test_formal_abc_geometry.py`
Expected: PASS.

- [ ] **Step 5: Generate and inspect the formal plan manifest**

Run: `python scripts/formal_abc_geometry.py plan --config configs/formal_abc_geometry.json`
Expected: a manifest selecting 8× ISIS reduction and showing symmetric A/B commands.

- [ ] **Step 6: Commit the task files**

Commit message: `feat: add formal abc geometry planner`

### Task 2: Resume-safe seed and A/B execution stages

**Files:**
- Modify: `scripts/formal_abc_geometry.py`
- Modify: `tests/test_formal_abc_geometry.py`
- Create: `scripts/prepare_mapprojection_seed.py`
- Create: `tests/test_prepare_mapprojection_seed.py`

**Interfaces:**
- Consumes: command arrays and config hash from Task 1; coarse `PC.tif` and DEM.
- Produces: stage status JSON, SHA-256 inventory, robust cleaned/extrapolated `mapprojection_seed.tif`, clean/extrapolation masks, and immutable A/B output prefixes.

- [ ] **Step 1: Write failing tests for resume and synthetic seed cleaning**

Test that a matching completed stage is skipped, a changed hash refuses reuse, a synthetic +800 m spike is removed before smoothing, NoData is filled, and the output extent covers the requested buffered footprint.

- [ ] **Step 2: Run focused tests and confirm RED**

Run: `pytest -q tests/test_formal_abc_geometry.py tests/test_prepare_mapprojection_seed.py`
Expected: FAIL on missing runner and cleaner behavior.

- [ ] **Step 3: Implement stage execution and seed preparation**

Keep command execution separate from cleaning. Seed preparation must emit pre-clean, clean-mask, extrapolation-mask, and final rasters plus their statistics.

- [ ] **Step 4: Run focused tests and confirm GREEN**

Run: `pytest -q tests/test_formal_abc_geometry.py tests/test_prepare_mapprojection_seed.py`
Expected: PASS.

- [ ] **Step 5: Execute and validate the seed stage, then start BA/A/B stages**

Run each stage with the formal CLI. Stop on missing products, seed NoData, insufficient extent, version mismatch, or A/B grid asymmetry; retain all logs and ASP intermediates.

- [ ] **Step 6: Commit the task files and small manifests**

Commit message: `feat: execute auditable seed and stereo stages`

### Task 3: Native-grid gross-error audit

**Files:**
- Create: `scripts/audit_stereo_gross_errors.py`
- Create: `tests/test_audit_stereo_gross_errors.py`
- Modify: `configs/formal_abc_geometry.json`

**Interfaces:**
- Consumes: F, RD, GoodPixelMap, PC band 4, aligned-grid pixel size, and target DEM grid for one branch.
- Produces: `branch_ray_error_threshold(values: np.ndarray) -> float`, three evidence rasters, vote count, native gross-error mask, nearest-neighbor DEM mask, per-branch statistics JSON, and Orbit 1237 recall audit CSV.

- [ ] **Step 1: Write failing scientific regression tests**

Use synthetic A≈8 m and B≈0.16 m distributions plus B outliers at 15–60 m. Assert separate thresholds preserve the 10 m B threshold, pooled calculation is never called, all four native products must share shape/transform, no-fill loss is `RD invalid AND processing-domain valid`, 2-of-3 voting works, and mask reprojection uses nearest-neighbor.

- [ ] **Step 2: Run focused tests and confirm RED**

Run: `pytest -q tests/test_audit_stereo_gross_errors.py`
Expected: FAIL because the audit module does not exist.

- [ ] **Step 3: Implement branch-local statistics and native-grid voting**

Use finite, in-envelope ray errors for median/NMAD. Convert 200 m, 10 m, 400 m², and 100 m² rules from physical units using the aligned-grid transform; do not read LOLA residuals.

- [ ] **Step 4: Run focused tests and confirm GREEN**

Run: `pytest -q tests/test_audit_stereo_gross_errors.py`
Expected: PASS including the bimodal regression.

- [ ] **Step 5: Execute A/B audits and freeze outputs before LOLA/safety work**

Expected: independent A/B thresholds, branch areas, intersection/union areas, mapped DEM masks, hashes, and a separate post-freeze Orbit 1237 recall report.

- [ ] **Step 6: Commit the task files and audit summaries**

Commit message: `feat: add native-grid stereo gross error audit`

### Task 4: B three-fold Orbit OOF recalibration

**Files:**
- Modify: `configs/geometry_lola_three_fold_cv.json`
- Modify: `scripts/analyze_lola_three_fold.py`
- Modify: `tests/test_sldem_spatial_holdout.py`
- Create: `tests/test_lola_three_fold_model.py`

**Interfaces:**
- Consumes: formal B DEM, the frozen 12-Orbit folds, and existing pc_align/holdout outputs.
- Produces: validated 8-train/4-test folds, per-fold frozen transforms, all-Orbit OOF residuals, `NMAD_within`, `NMAD_total_oof`, nugget, partial/total sill, `sqrt(total_sill)`, range, fit RMSE, and model manifest.

- [ ] **Step 1: Write failing fold and variogram tests**

Assert overlap, omission, and repeated OOF Orbits fail; per-Orbit median removal precedes within-track NMAD/variogram estimation; nugget and sill fields are present and nonnegative.

- [ ] **Step 2: Run focused tests and confirm RED**

Run: `pytest -q tests/test_lola_three_fold_model.py tests/test_sldem_spatial_holdout.py`
Expected: FAIL on missing validations/model fields.

- [ ] **Step 3: Implement validation and model diagnostics**

Preserve total OOF NMAD as a conservative sensitivity scale; do not inject Orbit-level constant bias into planar slope/roughness perturbations.

- [ ] **Step 4: Run focused tests and confirm GREEN**

Run: `pytest -q tests/test_lola_three_fold_model.py tests/test_sldem_spatial_holdout.py`
Expected: PASS.

- [ ] **Step 5: Run all three B folds and freeze the model**

Expected: every Orbit is held out once; all point outputs retain Orbit and product IDs; coverage rejection reasons and slope strata are reported.

- [ ] **Step 6: Commit task files and small result tables**

Commit message: `feat: recalibrate b branch lola oof model`

### Task 5: Frozen C, A_aligned, common grids, and formal safety outputs

**Files:**
- Modify: `scripts/geometry_safety_propagation.py`
- Modify: `scripts/compare_geometry_safety_branches.py`
- Modify: `tests/test_geometry_safety_propagation.py`
- Create: `configs/formal_geometry_safety_propagation.json`
- Create: `docs/formal_abc_geometry_results_CN.md`

**Interfaces:**
- Consumes: A/B DEMs and masks, full-Orbit frozen transforms, B OOF model, fixed safety layers.
- Produces: C and A_aligned, 20 m/60 m common grids, two-domain transition matrices, branch coverage/gross-error areas, 5 km candidate-window changes, final C `P_safe_core`, false-safe classes, and horizontal stress maps.

- [ ] **Step 1: Write failing end-to-end metadata and grid tests**

Assert C applies exactly one frozen transform, its mask derives only from B, all common grids have identical CRS/transform/shape, A/B produce no probability maps, C uses the new B OOF manifest, and main/diagnostic domains are reported separately.

- [ ] **Step 2: Run focused tests and confirm RED**

Run: `pytest -q tests/test_geometry_safety_propagation.py`
Expected: FAIL on the new formal manifest requirements.

- [ ] **Step 3: Implement formal-run validation and reports**

Retain `A→B` as gauge-drift-inclusive, `A→C` as end-to-end, and `A_aligned→C` as an external-frame diagnostic rather than a strict causal estimate.

- [ ] **Step 4: Run focused and full tests**

Run: `pytest -q tests/test_geometry_safety_propagation.py && pytest -q`
Expected: all tests PASS.

- [ ] **Step 5: Execute formal comparison and verify artifacts**

Expected: deterministic A→B/B→C/A→C matrices, A_aligned diagnostic, final C probability/false-safe products, split coverage reasons, gross-mask areas, manifests, and hashes.

- [ ] **Step 6: Run final repository verification and commit**

Run: `python -m compileall scripts tests`, `git diff --check`, focused tests, then full tests. Commit message: `feat: complete formal abc geometry safety chain`.
