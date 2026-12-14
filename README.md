# LunarSafeMap

LunarSafeMap is an undergraduate research project for learning and reproducing planetary remote sensing and deep-space mapping workflows, targeting lunar landing-site terrain safety and scientific value assessment (Rimae Bode, Nature Astronomy 2026).

## Current Progress

### Stereo, shape from shading and crater measurements

The [rim profile check](docs/crater_frame_check_CN.md) led to a [512 m SfS pilot](docs/sfs_rim_pilot_CN.md), a [weight sweep](docs/sfs339_scan_CN.md) and a [cross-illumination test](docs/sfs339_joint_CN.md). Fitting relative albedo improved brightness prediction. The control elevations did not establish an independent height gain, so the crater measurements retain the 4 m stereo DEM.

The [small-crater pilot](docs/nac_crater_pilot_CN.md), [synthetic scale tests](docs/crater_scale_model_CN.md) and [joint depth and diameter recovery](docs/crater_joint_CN.md) lead to a [65-crater strip study](docs/crater_strip_CN.md). At 10% tolerance the [stability model](docs/crater_stability_CN.md) reaches 90% predicted agreement with the 4 m reference at 16.01 pixels across a crater. The [sensitivity analysis](docs/crater_robustness_CN.md) shows how this estimate depends on tolerance and sample selection.

![Relative depth-to-diameter stability and sampling thresholds](outputs/geometry/crater_strip/robustness/robustness.png)

To reproduce the statistical analysis from the included tables, run `python scripts/crater_stability.py` and `python scripts/crater_robustness.py` from the repository root with NumPy, SciPy and Matplotlib. Rebuilding the upstream terrain and imagery requires the local NAC, ISIS and ASP products.

### Week 1-2: Environment & Planetary Data

- WSL2 Ubuntu 24.04 + conda environments (`asp`, `lunarsafe`)
- NASA Ames Stereo Pipeline 3.7.0 + ISIS 10.0.0 + GDAL 3.12
- Downloaded LROC NAC stereo pair M181058717LE / M181073012LE (2012-01-13) from PDS
- Imported to ISIS (`lronac2isis`), initialized geometry (`spiceinit`), calibrated (`lronaccal`)
- Generated `data/metadata/data_manifest.csv` (product ID, time, SHA-256, source URL)

### Week 3: Stereo DEM + First Error Analysis

- Reprojected overlap crops (SimpleCylindrical, 4 m/px)
- Generated point cloud, DEM, orthoimage and triangulation error map with ASP
- Compared ASP DEM against LDEM_128 reference
- **Result**: systematic vertical offset ≈ −264 m (datum mismatch); detrended RMSE ≈ 23 m
- See [docs/reproduction.md](docs/reproduction.md) for the full report

### Week 4: Rimae Bode study area + first NAC stereo DEM

**Study area & data foundation**

- Study area fixed from Yang et al. 2026: 8°N–13°N, 353°E–359°E
- LROC WAC mosaic for the area (100 m/px) from the USGS Moon WMS — [scripts/download_wac.py](scripts/download_wac.py)
- SLDEM2015 tile (512 ppd, ~59 m/px, 1.42 GB) downloaded complete — [scripts/download_sldem.sh](scripts/download_sldem.sh)
- Study-area DEM crop + km→m (3073 × 2561 px) — [scripts/preprocess_week4.py](scripts/preprocess_week4.py)
- Lunar CRS for the WMS GeoTIFF — [scripts/preprocess_wac.py](scripts/preprocess_wac.py)
- Base map with landmark craters — [scripts/make_study_area_map.py](scripts/make_study_area_map.py)
- Data manifest with size verification against the PDS labels — [scripts/build_data_manifest.py](scripts/build_data_manifest.py)

**Stereo pair found and processed**

- Pair: M1406988604LE + M1406995626LE (2022-05-12, orbits 57968/57969,
  convergence 23.1°) — found with [scripts/find_stereo_pairs.py](scripts/find_stereo_pairs.py)
  and validated with [scripts/stereo_check.py](scripts/stereo_check.py)
- Pipeline: ISIS import/calibrate/project → ASP `parallel_stereo` + `point2dem` —
  [scripts/run_nac_pair_rimae_bode.sh](scripts/run_nac_pair_rimae_bode.sh)
- SPIKE kernels for recent LROC data have to be supplied by hand:
  [docs/lroc_spice_kernels.md](docs/lroc_spice_kernels.md)
- **DEM**: 2176 × 13866 px at 3.28 m/px, 7 × 45 km strip, intersection error
  median 4.46 m
- **vs SLDEM2015**: vertical datum agrees to < 1 m (median offset −0.83 m);
  RMSE 35.3 m overall, but only 4 m MAE on terrain flatter than 5°, rising to
  ~88 m on crater walls steeper than 25° — see
  [docs/week4_nac_dem_results.md](docs/week4_nac_dem_results.md)

### Week 5: Terrain metrics, slope safety and uncertainty

- Slope / roughness / relief at 20, 60 and 200 m support, from both the NAC DEM
  (3.28 m/px) and SLDEM2015 (59 m/px) — [scripts/week5_terrain_metrics.py](scripts/week5_terrain_metrics.py)
- Slope fields agree at matched resolution (median difference −0.05°, MAE 1.58°),
  but SLDEM **misses 11.4 / 16.9 / 31.1 %** of the terrain steeper than
  10 / 15 / 20° — the safety-relevant conclusion of the week
- First risk map (slope ≥ 15° or roughness ≥ 2 m) with a threshold sweep —
  [scripts/week5_risk_map.py](scripts/week5_risk_map.py)
- Spatial error structure: along-track and across-swath profiles, residual map,
  residual vs intersection error — [scripts/week5_error_spatial.py](scripts/week5_error_spatial.py)
- **Result**: at 60 m support, SLDEM calls 60 % of the scene safe but only 37 %
  when restricted to the NAC footprint; coarse DEMs over-estimate safe area
- See [docs/progress_review.md](docs/progress_review.md) for the plan-vs-actual
  review of weeks 1-9

### Week 6: Automatic crater detection (PyTorch U-Net baseline)

- Labels: **Robbins (2018)** global catalogue (1,296,796 craters) — 9,457 craters
  in the training box, 535 in the study area — [scripts/week6_build_crater_labels.py](scripts/week6_build_crater_labels.py)
- Model: U-Net, 1,286,417 parameters, CPU training (12 epochs ≈ 11 min),
  BCE + Dice loss, per-tile robust standardisation —
  [scripts/week6_train_unet.py](scripts/week6_train_unet.py)
- **Geographic split** (no random tiles): south of 14°N trains, north of 14°N
  validates, Rimae Bode is the untouched test set
- **Pixel level**: test IoU 0.298, F1 0.460 (validation IoU 0.266) — the model
  transfers to unseen terrain
- **Detection level**: F1 0.488 overall; **8/8 craters ≥ 5 km, zero false
  positives**; 1–2 km craters are the bottleneck (R 0.512) —
  [scripts/week6_mask_to_catalog.py](scripts/week6_mask_to_catalog.py)
- **Manual review of 40 randomly sampled false positives**: half of them turn out
  to be real craters that the Robbins catalogue is missing, so the true detection
  precision is **0.726 (0.644–0.807)** instead of the reported 0.451. The
  correction is concentrated in the 1–2 km bin (P 0.467 → **0.804**) and is
  essentially zero for 2–5 km; over half of the genuine false positives are
  illumination / shadow artefacts —
  [scripts/week6_review_false_positives.py](scripts/week6_review_false_positives.py)
- **Missed craters reviewed with the same method**: 40 random samples out of the 250
  misses, judged for whether the rim is identifiable at 59 m/px. Only 45 % were, so
  the *detectable* recall is **0.717 (0.655–0.788)** instead of the reported 0.533.
  12 of the 40 were cases where the model did respond but the ≥ 1 km size filter
  dropped the blob; lowering it to 0.3 km recovers 44 true craters
  (R 0.533 → 0.615) at the cost of precision (0.451 → 0.334)
- Output catalogue with longitude, latitude and diameter:
  `outputs/week6/craters_detected.geojson` (632 features)
- **Feature ablation** (same seed, same 400 tiles, only the input channels change):
  DEM F1 0.460 → DEM+slope 0.462 → **DEM+slope+shade 0.548**; slope alone only
  shifts the trade-off (precision 0.368→0.447, recall 0.613→0.478), while
  hillshade lifts precision to 0.628 and cuts spurious detections from 347 to 81
  (detection-level F1 0.488 → 0.542) — [scripts/week6_ablation.sh](scripts/week6_ablation.sh)
- Methods, formulas and the 8 debugging lessons:
  [docs/week6_crater_detection.md](docs/week6_crater_detection.md)

### Week 7: Suitability model and validation against the paper

- Model: `S = w_slope·H_slope + w_rough·H_rough + w_crater·H_crater` on the SLDEM
  59.2 m grid, with piecewise-linear hazard ramps and the week-5 terrain metrics
  reused verbatim — [scripts/week7_suitability.py](scripts/week7_suitability.py)
- Candidate landing sites are **5 km sliding windows**, not the largest contiguous
  safe region (the first attempt returned a 10,724 km² "site", 39 % of the study
  area) — [docs/week7_suitability_plan.md](docs/week7_suitability_plan.md)
- **Ranking is far more sensitive to thresholds than to weights**: changing the
  weights keeps 9 of the top 10 sites, changing the thresholds keeps only 5
- Expert weights: interactive AHP with a consistency check (11 self tests) —
  [scripts/week7_ahp.py](scripts/week7_ahp.py),
  [docs/week7_expert_weights_CN.md](docs/week7_expert_weights_CN.md).
  The author's judgement (slope 3× roughness, 2× crater, roughness = crater)
  gives 0.550/0.210/0.240 with CR = 0.0157
- **Candidate-site comparison against Yang et al. (2026) Extended Data Table 4**:
  after correcting the coordinates, LS4 has the highest rank percentile under
  all four parameterisations (88.3–89.0); LS2 ranks lowest among the four
  (64.4–69.9), but all four centre pixels are classified safe —
  [scripts/week7_compare_literature.py](scripts/week7_compare_literature.py)
- Our own best site, (353.76°E, 11.08°N), is the same under every parameterisation
  and lies at least 32.4 km from the paper sites; the paper also weighs scientific
  value, which our safety-only model does not

### Week 8: Monte Carlo uncertainty

- 200 draws perturbing weights (Dirichlet around the AHP vector), slope thresholds
  {3,5,8}/{10,15,20}°, roughness {0.5,1,2}/{3,5,10} m, rim buffer {500,1000,2000} m
  and the crater catalogue (632 precision / 897 recall) —
  [scripts/week8_montecarlo.py](scripts/week8_montecarlo.py) (3.3 min per run)
- **Area is uncertain, ranking is not**: the safe fraction spans 0.38–0.93
  (5–95 %), yet the top sites keep rank percentile ≥ 99 in every draw
- **Thresholds dominate**: their spread in the safe fraction is 0.15–0.18, versus
  0.03 for the crater catalogue and 0.03–0.18 for the weights
- Only **26 %** of the study area is safe under *every* parameter combination and
  **35 %** is parameter-dependent (0.1 < P(safe) < 0.9) —
  [docs/week8_uncertainty.md](docs/week8_uncertainty.md)

### Week 9: Interpretation, failure cases and a discussion draft

- Quantitative case studies — [scripts/week9_case_studies.py](scripts/week9_case_studies.py):
  * **candidate coordinate correction**: at the exact LS2 location, its 5 km
    window has median slope **3.16°**, median roughness **2.85 m**, and no
    mapped craters. The old 9.0° / 7.8 m hazard claim came from a misplaced site
  * **parameter-sensitive terrain is terrain near the thresholds**: the largest
    sensitive region (7,439 km²) has median slope 6.2° / roughness 5.3 m, i.e.
    inside the perturbed threshold boxes, while the largest robustly safe region
    (2,332 km², containing our best site) sits at 1.6° / 1.6 m, far from them
  * our best site is smoother than every paper site: median slope 1.5°
    (p95 3.8°), median roughness 1.4 m
- Paper-style draft with methods, results, discussion, limitations, transferability
  and an English abstract: [docs/week9_discussion_CN.md](docs/week9_discussion_CN.md)
- The older `docs/LunarSafeMap_technical_report_v1.0.docx` predates the coordinate
  correction; its LS1–LS4 rankings and LS2 hazard case are superseded by the
  corrected CSVs and Markdown reports.
- Honest limitation list: only 3 of the planned 5 factors, non-perfect crater
  layer, **H1 (resolution) still untested** because the NAC strip overlaps none of
  the top candidate sites, and thresholds dominate the uncertainty
### Formal A/B/C geometry and safety propagation

The [experiment report](docs/formal_abc_safety_results_CN.md) documents the
raw-camera, bundle-adjusted, and LOLA-aligned branches. Selected final C products
and the [version/sample/error-model ledger](docs/geometry_result_version_ledger_CN.md)
distinguish the formal results from the earlier `P_current_nac` diagnostic. Products
are versioned: the [20 m safety probability map](outputs/formal_abc_20261203/safety.P9e6PS/results/C/support_20m/prob_safe_core.tif)
and [potential false-safe class map](outputs/formal_abc_20261203/safety.P9e6PS/results/C/support_20m/potential_false_safe_class.tif).
The report defines their domains and class codes; large upstream DEMs remain local.

Browse figures: [C20m safety probability](docs/figures/c20m_safety_probability.png),
[potential false-safe classes](docs/figures/c20m_potential_false_safe.png), and
[V2 rover corridor examples](docs/figures/c20m_rover_routes_v2.png). The
quantitative route geometry is the versioned
[GeoPackage](outputs/formal_abc_20261203/route.C20m.v2/routes.gpkg); the PNGs
are display copies regenerated by `scripts/render_final_safety_route_maps.py`.

### Synthetic descent TRN audit

The [stage synthesis](docs/geometry_trn_stage_synthesis_CN.md) connects the
formal C safety map, rover corridor, camera-frame correction, geographic
holdout, and independent-image stress test, with the role of each experiment.

The [B/C camera-frame correction](docs/geometry_trn_b_c_transform_direction_CN.md)
is a prerequisite for the [three-block, three-height synthetic TRN benchmark](docs/geometry_trn_multiblock_results_CN.md).
Nine same-pair NAC frames matched; 450 conditional pose simulations solved.
The geographically held-out nominal 95% radius covered only **39/50 (78%)**
at the north block at 1.2 km. The method is therefore **not calibrated for
95% geographic generalization**. Independent descent or cross-illumination
imagery and an external pose reference are still required for a real navigation
accuracy claim.

A [fixed-calibration test on three additional geographic blocks](docs/geometry_trn_new_block_validation_CN.md)
confirmed the limitation: the nominal 95% radius covered **407/450 (90.4%)**
of successful simulated poses, and only **32/50 (64%)** in the new southern
block at 1.2 km. These are same-pair synthetic results, not independent
descent-image or lunar-frame accuracy measurements.

An [independent NAC cross-illumination pilot](docs/geometry_trn_crosslight_pilot_CN.md)
used a third raw LROC observation over the southern strip. Its three test
frames yielded **0 usable landmark sets out of 3** with the frozen SIFT/RANSAC
settings. This records image-matching failure separately from conditional
pose-solver success; it does not supply an external position reference.
[A fixed-parameter matching diagnostic](docs/geometry_trn_crosslight_diagnostic_CN.md)
shows that relaxed descriptor ratio, CLAHE, and a wider geometric gate still
leave the third image without a usable landmark set.

### Geometry sensitivity extensions

The [three linked sensitivity experiments](docs/geometry_sensitivity_extensions_CN.md)
compare C geometry error with AHP weight and threshold choices on one 20 m
domain, rerun the rover V2 bridge with strict boundary slopes and a public
VIPER slope reference, and measure three covered crater profiles across
A/B/C at 4 m and 20 m support. They reuse the existing imagery and DEMs.

## Environments

### Python geospatial environment

```bash
conda activate lunarsafe
```

Used for raster processing, GIS, terrain analysis, and later machine learning.

### ASP environment

```bash
conda activate asp
export ISISDATA=/home/zwx/miniconda3/envs/asp/data
```

Verified versions: ASP 3.7.0, ISIS 10.0.0, GDAL 3.12.

## Reproduce

Week 2–3 (already completed):

```bash
bash scripts/run_week2_3.sh
```

Outputs land in `outputs/week23/`; error statistics in `dem_error_summary.csv` and `error_vs_covariates.csv`.

Week 4 (study-area foundation):

```bash
python scripts/download_wac.py --bbox "353 8 359 13" --res 100
bash scripts/download_sldem.sh SLDEM2015_512_00N_30N_315_360_FLOAT.IMG data/raw/sldem2015
python scripts/preprocess_week4.py --bbox "353 8 359 13"
python scripts/preprocess_wac.py
python scripts/make_study_area_map.py
python scripts/build_data_manifest.py data/raw data/metadata/data_manifest.csv
```

## Data Policy

Large planetary data products are not committed to Git. Raw data, intermediate products, ASP outputs, and model weights stay outside the repository; provenance is recorded in `data/metadata/data_manifest.csv`.
