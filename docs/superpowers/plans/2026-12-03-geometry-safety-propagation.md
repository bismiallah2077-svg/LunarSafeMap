# Geometry Safety Propagation Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build a reproducible preliminary geometry-error propagation workflow that converts the independent LOLA validation evidence into DEM perturbations, fixed-parameter safety probabilities, potential false-safe products, and future paired A/B/C comparisons.

**Architecture:** A pure NumPy/SciPy model module owns terrain, scoring, perturbation, and classification math; a raster runner owns calibrated OOF inputs, GeoTIFF I/O, manifests, and one-branch Monte Carlo execution; a separate comparator rejects incompatible grids and produces paired branch statistics. The current run is explicitly `P_current_nac`; formal A/B/C output remains gated on same-source DEM availability.

**2026-12-03 implementation amendment:** review-driven corrections supersede the earlier details below where they conflict: Orbit medians are diagnostic-only and are not sampled into terrain derivatives; roughness uses a fixed 180 m physical window; convergence uses probability-difference P95 plus safe-area-fraction difference instead of a maximum-pixel norm; horizontal shifts are applied on the native DEM before aggregation and include an 11 m yaw-bound case; formal A/B/C comparison is deterministic, while probability/false-safe output is C-only.

**Tech Stack:** Python 3, NumPy, SciPy, Rasterio/GDAL, standard-library `csv`/`json`/`hashlib`, `unittest`.

**Spec:** `docs/superpowers/specs/2026-12-03-geometry-safety-propagation-design.md`

## Global Constraints

- Primary terrain support is 20 m; 60 m is a separate sensitivity result and must never be subtracted pixel-by-pixel from 20 m.
- Fixed safety weights are slope `0.5499`, roughness `0.2098`, crater `0.2402`, normalized before use.
- Fixed thresholds are slope 5/15 degrees, roughness 1/5 m, crater buffer 1000 m, and class edges 0.33/0.66.
- `P_safe_core` uses OOF vertical evidence only: target NMAD 2.696 m plus bootstrap sampling of 12 complete-Orbit median residuals.
- Correlation length must be estimated from per-Orbit centered OOF core points (`|dh - orbit_median| <= 3 * NMAD`); fewer than 3 usable Orbits or failed fitting is a hard error.
- Horizontal shifts (0, 2.0, 4.3 m over eight azimuths) are sensitivity scenarios, never probabilities.
- NoData, known gross errors, steep sensitivity, and coverage loss remain explicit masks and are excluded from probability denominators.
- Preliminary output must say `preliminary=true` and use branch id `P_current_nac`; no formal A/B/C claim is allowed without all same-source branches.
- Do not modify the scientific meaning of `scripts/week7_suitability.py` or `scripts/week8_montecarlo.py`.
- Do not commit, push, release, or mutate the remote repository during this execution.

## Review Focus

- DEMs whose native pixel size is coarser than a requested support scale must fail clearly rather than pretend to produce that scale (Task 1 tests).
- Constant or nearly constant OOF residuals must fail correlation calibration rather than yield a meaningless zero/infinite range (Task 2 tests).
- Raster NoData must remain excluded through aggregation, Monte Carlo counts, false-safe classification, and output writing (Tasks 1 and 3 tests).
- A preliminary configuration that calls a branch A/B/C or a formal comparison with a missing branch must be rejected (Tasks 3 and 4 tests).
- Two rasters with equal array shape but different CRS/affine transforms must be rejected before paired comparison (Task 4 tests).

---

### Task 1: Pure terrain and safety model

**Files:**
- Create: `scripts/geometry_safety_model.py`
- Create: `tests/test_geometry_safety_propagation.py`

**Interfaces:**
- Consumes: 2-D elevations/masks, native pixel size, fixed crater hazard, and `SafetyParameters`.
- Produces: `aggregate_dem(...)`, `terrain_metrics(...)`, `safety_score(...)`, `classify_safety(...)`, `potential_false_safe_classes(...)`, and `shift_dem(...)` for the runner and comparator.

- [ ] **Step 1: Write failing array tests**

  Add tests for zero-error deterministic reproduction, seed-independent constant vertical offset invariance, NoData exclusion, false-safe only on deterministic-safe pixels, probability bounds, flat-plane shift stability, steep-wall shift flips, and support smaller than native resolution rejection.

- [ ] **Step 2: Run the focused tests and confirm failure**

  Run: `/home/zwx/miniconda3/bin/conda run -n lunarsafe python -m unittest tests.test_geometry_safety_propagation -v`

  Expected: import failure for `geometry_safety_model`.

- [ ] **Step 3: Implement the pure interfaces**

  Implement these signatures with no file I/O:

  - `aggregate_dem(elevation: np.ndarray, valid: np.ndarray, native_pixel_m: float, support_m: float) -> tuple[np.ndarray, np.ndarray, float]`
  - `terrain_metrics(elevation: np.ndarray, valid: np.ndarray, pixel_m: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]`
  - `safety_score(slope_deg: np.ndarray, roughness_m: np.ndarray, crater_hazard: np.ndarray, valid: np.ndarray, parameters: SafetyParameters) -> np.ndarray`
  - `classify_safety(score: np.ndarray, edges: tuple[float, float]) -> np.ndarray`
  - `potential_false_safe_classes(deterministic_class: np.ndarray, probability: np.ndarray, valid: np.ndarray) -> np.ndarray`
  - `shift_dem(elevation: np.ndarray, valid: np.ndarray, dx_m: float, dy_m: float, pixel_m: float) -> tuple[np.ndarray, np.ndarray]`

  Use class codes `0=NoData, 1=safe, 2=caution, 3=danger`; false-safe codes `0=not applicable/NoData, 1=high risk, 2=medium risk, 3=boundary unstable, 4=robust safe`.

- [ ] **Step 4: Run the focused tests and confirm pass**

  Run the Task 1 command; expected all Task 1 tests `OK`.

### Task 2: OOF calibration and reproducible correlated perturbations

**Files:**
- Modify: `scripts/geometry_safety_model.py`
- Modify: `tests/test_geometry_safety_propagation.py`

**Interfaces:**
- Consumes: OOF rows containing `orbit_id`, `longitude_deg`, `latitude_deg`, `lola_height_m`, and `dem_height_m`.
- Produces: `OOFCalibration`, `calibrate_oof_residuals(...)`, `sample_correlated_vertical_field(...)`, and `run_core_monte_carlo(...)`.

- [ ] **Step 1: Write failing calibration and Monte Carlo tests**

  Cover complete-Orbit median extraction, 3*NMAD core filtering, fewer-than-three-Orbit rejection, degenerate semivariogram rejection, same-seed bitwise count reproduction, zero-error one-draw reproduction, and a synthetic correlated-field NMAD close to target.

- [ ] **Step 2: Run the new tests and confirm failure**

  Expected: missing calibration/sampling symbols.

- [ ] **Step 3: Implement OOF calibration**

  Implement:

  - `calibrate_oof_residuals(rows: Iterable[Mapping[str, str]], target_nmad_m: float = 2.696) -> OOFCalibration`
  - Residual definition `dh = dem_height_m - lola_height_m`.
  - Per-Orbit centering by median; great-circle along-track distances in acquisition order; binned empirical semivariance; bounded exponential fit `gamma(h)=sill*(1-exp(-h/range))` with positive finite range.
  - Record point/orbit counts, fitted range/sill, target NMAD, orbit medians, and fit diagnostics.

- [ ] **Step 4: Implement perturbation and Monte Carlo APIs**

  Implement:

  - `sample_correlated_vertical_field(shape: tuple[int, int], valid: np.ndarray, pixel_m: float, calibration: OOFCalibration, rng: np.random.Generator) -> np.ndarray`
  - `run_core_monte_carlo(elevation: np.ndarray, valid: np.ndarray, pixel_m: float, crater_hazard: np.ndarray, calibration: OOFCalibration, parameters: SafetyParameters, draws: int, seed: int) -> CoreMonteCarloResult`

  Each draw applies a zero-median correlated field renormalized to NMAD 2.696 m, recomputes terrain and fixed safety, and counts only valid pixels. Orbit medians remain in calibration diagnostics because a global constant offset has no slope/roughness effect.

- [ ] **Step 5: Run focused tests and confirm pass**

  Run the Task 1 command; expected all Task 1-2 tests `OK`.

### Task 3: Single-branch raster runner and auditable outputs

**Files:**
- Create: `scripts/geometry_safety_propagation.py`
- Create: `configs/geometry_safety_propagation.json`
- Modify: `tests/test_geometry_safety_propagation.py`

**Interfaces:**
- Consumes: validated JSON config, `P_current_nac` DEM, fixed crater hazard raster, OOF samples, optional gross-error mask.
- Produces: per-support GeoTIFF products, `summary.csv`, and `run_manifest.json` under a timestamp-free configured output directory.

- [ ] **Step 1: Write failing configuration and miniature-raster tests**

  Test preliminary branch-name enforcement, formal A/B/C completeness enforcement, explicit NoData, output value ranges, output filenames, manifest SHA-256 entries, effective valid-pixel counts per scale, and refusal to silently run when correlation calibration fails.

- [ ] **Step 2: Run the runner tests and confirm failure**

  Expected: missing `geometry_safety_propagation` module/functions.

- [ ] **Step 3: Implement configuration and raster I/O**

  Provide:

  - `load_config(path: Path) -> dict`
  - `validate_config(config: Mapping[str, Any]) -> None`
  - `run_branch(config_path: Path) -> dict`

  Resample the fixed crater hazard to each aggregated support with nearest neighbor, preserve a common valid mask, write all outputs with CRS/transform/NoData, and hash every input/output in the run manifest.

- [ ] **Step 4: Implement horizontal stress and failure masks**

  For each configured 2.0/4.3/11.0 m by eight-direction shift, shift the native DEM first, aggregate second, then recompute the deterministic class and accumulate `horizontal_flip_any` plus `horizontal_flip_fraction`. Write `horizontal_stress_summary.csv`; derive steep sensitivity from slope >=45 degrees AND any horizontal flip.

- [ ] **Step 5: Run miniature end-to-end tests and confirm pass**

  Run the Task 1 command; expected all Task 1-3 tests `OK`.

### Task 4: Formal branch comparison gate and paired statistics

**Files:**
- Create: `scripts/compare_geometry_safety_branches.py`
- Modify: `tests/test_geometry_safety_propagation.py`

**Interfaces:**
- Consumes: complete A/B/C result directories for the same support scale.
- Produces: strict grid validation, common-domain deterministic transition matrices, area/coverage table, C-only probability risk statistics, and optional 5 km candidate-window summaries.

- [ ] **Step 1: Write failing paired-comparison tests**

  Test rejection of different shapes, CRS, transforms, support scales, preliminary labels, and missing A/B/C; test a small valid case with exact A->B, B->C, and A->C transition counts on the common valid domain.

- [ ] **Step 2: Run comparator tests and confirm failure**

  Expected: missing comparator module/functions.

- [ ] **Step 3: Implement strict grid and branch validation**

  Implement `validate_branch_set(branches: Mapping[str, BranchProducts]) -> GridDefinition` and require branch ids exactly `{A, B, C}`, `preliminary=false`, identical support/CRS/transform/shape, then intersect deterministic validity masks. A/B may omit probability products; C must provide one.

- [ ] **Step 4: Implement paired summaries**

  Implement `transition_matrix(source: np.ndarray, target: np.ndarray, common_valid: np.ndarray) -> np.ndarray` and `compare_branches(config_path: Path) -> dict`; record each branch's own coverage separately from common-domain safety statistics.

- [ ] **Step 5: Run comparator tests and confirm pass**

  Run the Task 1 command; expected all Task 1-4 tests `OK`.

### Task 5: Preliminary run, documentation, and repository verification

**Files:**
- Create: `docs/geometry_safety_propagation_CN.md`
- Modify: `README_CN.md`
- Modify: `docs/script_index.md`
- Modify: `data/metadata/geometry_experiment_manifest.csv`
- Generate: `outputs/geometry/safety_propagation_corrected_20261203/`

**Interfaces:**
- Consumes: Tasks 1-4 and the current NAC/LOLA evidence already in the repository.
- Produces: a scientifically bounded `P_current_nac` 20 m primary result, 60 m sensitivity result, commands, metrics, provenance, and explicit formal-A/B/C blockers.

- [ ] **Step 1: Add the documented preliminary config**

  Set branch id `P_current_nac`, `preliminary=true`, DEM `outputs/week4/nac_dem.tif`, OOF CSV `outputs/geometry/lola_three_fold_cv_20261202/oof_aligned_samples.csv`, 200 draws, fixed seed, 20/60 m supports, and a dedicated output directory. Point the fixed crater layer at the existing Week 7 crater hazard only after explicit grid resampling in the runner.

- [ ] **Step 2: Run the preliminary experiment**

  Run: `/home/zwx/miniconda3/bin/conda run -n lunarsafe python scripts/geometry_safety_propagation.py --config configs/geometry_safety_propagation.json`

  Expected: both scale directories, required raster products, summary, and manifest; output labels remain preliminary.

- [ ] **Step 3: Run an independent repeatability check**

  Re-run into a temporary output path with the same seed and compare probability-raster hashes; expected identical hashes.

- [ ] **Step 4: Document results and limitations**

  Explain vertical probability versus horizontal sensitivity, internal coverage loss versus probability denominator, potential rather than confirmed false-safe, why `P_current_nac` cannot measure BA benefit, and which same-source A/B/C inputs are still required.

- [ ] **Step 5: Update indexes and manifest**

  Add the new scripts/config/tests/docs/results to the script index, README workflow, and hash manifest without overwriting prior experiment rows.

- [ ] **Step 6: Run final verification**

  Run focused unit tests, `scripts/run_all_tests.sh`, Python `compileall`, manifest hash verification, required-output assertions, probability range checks, deterministic seed checks, and `git diff --check`. Expected: all task-relevant checks pass; any unrelated legacy discovery issue is reported separately.

