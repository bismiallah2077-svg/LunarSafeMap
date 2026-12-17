# 脚本总索引（每个脚本属于哪一周、做什么）

这份索引回答一个具体问题：**GitHub 上到底有没有第 1 周到现在的全部脚本？**
答案是**有**，但早期脚本没有 `weekN_` 前缀，所以按文件名浏览时会误以为
"只有从 week5 开始的脚本"。

内容由 `git log --diff-filter=A` 追出每个文件的**首次提交日期**，
再按项目的 10 周计划归类。`tests/test_script_index.py` 会检查
"任何被 git 跟踪的脚本都必须出现在本文件里"，所以这份索引不会过期。

| 汇总 | 数量 |
|---|---|
| `scripts/` 下脚本 | 93（截至 2026-12-09 的 `062b51c`） |
| `tests/` 下测试 | 17 |
| `configs/` 下配置 | 26 |

---

## 第 1–2 周：环境、PDS 数据、ISIS 基础流程

| 脚本 | 首次提交 | 作用 |
|---|---|---|
| `run_week2_3.sh` | 2026-08-17 | 第 2–3 周一键流程（ISIS 导入 → 校正 → 投影 → ASP） |
| `preprocess_isis.sh` | 2026-08-17 | ISIS 批量预处理（lronac2isis / spiceinit / lronaccal / cam2map） |
| `run_pipeline_detached.sh` | 2026-08-17 | 长任务后台运行 + 日志（断电可续跑） |
| `build_data_manifest.py` | 2026-08-17 | 生成 `data/metadata/data_manifest.csv`（ID/分辨率/CRS/时间/哈希/链接） |
| `fetch_nac.py` | 2026-09-18 | 从 PDS 检索并下载 LROC NAC EDR |
| `search_lroc.py` | 2026-09-18 | LROC 产品检索辅助 |
| `fetch_lroc_kernels.sh` | 2026-09-22 | 按年份下载 SPICE 内核（SPK/CK） |
| `install_kernels_and_run.sh` | 2026-09-22 | 内核安装 + 流程串联（浏览器下载的文件自动就位） |
| `download_sldem.sh` | 2026-09-18 | SLDEM2015 下载 + 字节数校验 |
| `download_wac.py` | 2026-09-18 | LROC WAC 镶嵌图（USGS Moon WMS） |
| `preprocess_wac.py` | 2026-09-18 | WAC 投影到月球 CRS |
| `push_and_report.sh` | 2026-09-22 | 推送 + 本地/远端状态报告（直连失败自动走代理） |
| `cleanup_stray_files.sh` | 2026-09-22 | 清理误重定向产生的垃圾文件 |
| `backup_to_windows.sh` | 2026-10-02 | **单向备份**：仓库 → C 盘 `backup_repo/`（不再反向覆盖） |
| `run_all_tests.sh` | 2026-10-05 | 运行 `tests/` 下全部自测，缺依赖的自动跳过并汇总 |

## 第 3 周：ASP 官方月球案例 + 首次误差分析

| 脚本 | 首次提交 | 作用 |
|---|---|---|
| `run_lronac_quick_example.sh` | 2026-07-20 | ASP 官方月球快速案例（仓库里最早的脚本） |
| `compare_dem.py` | 2026-08-17 | ASP DEM vs 参考 DEM：偏移、RMSE、空间分布 |

## 第 4 周：Rimae Bode 数据基础 + 首对 NAC 立体 DEM

| 脚本 | 首次提交 | 作用 |
|---|---|---|
| `preprocess_week4.py` | 2026-09-18 | 研究区 DEM 裁剪 + km→m 统一单位 |
| `make_study_area_map.py` | 2026-09-18 | 研究区底图（含地标撞击坑） |
| `build_tiles.py` | 2026-09-18 | 切片索引（供第 6 周使用） |
| `find_stereo_pairs.py` | 2026-09-22 | 扫描 LROC 卷索引寻找立体像对 |
| `stereo_check.py` | 2026-09-19 | 像对收敛角/重叠/质量校验 |
| `run_nac_pair_rimae_bode.sh` | 2026-09-22 | ISIS + ASP 全流程（`parallel_stereo` + `point2dem`） |
| `check_pair_progress.sh` | 2026-09-22 | 中断续跑与进度检查 |
| `compare_nac_to_sldem.py` | 2026-09-22 | NAC DEM vs SLDEM2015 统计（全分辨率 + 分辨率匹配） |
| `coregister_nac_sldem.py` | 2026-09-22 | 配准检验、最小二乘残差模型、坡度依赖 |
| `analyze_nac_result.sh` | 2026-09-22 | 结果健康检查包装脚本 |
| `analyze_coregistration.sh` | 2026-09-22 | 配准分析包装脚本 |
| `week4_finalize.sh` | 2026-09-22 | 打包、登记产物哈希、推送 |

## 第 5 周：地形指标、坡度安全性与不确定性

| 脚本 | 首次提交 | 作用 |
|---|---|---|
| `week5_terrain_metrics.py` | 2026-09-22 | 多尺度（20/60/200 m）坡度、曲率、粗糙度、起伏度 |
| `week5_slope_safety_analysis.py` | 2026-09-22 | 坡度阈值交叉统计（SLDEM 漏掉多少陡坡） |
| `week5_error_spatial.py` | 2026-09-22 | 误差空间结构（沿轨/跨轨剖面、残差图） |
| `week5_risk_map.py` | 2026-09-22 | 首版风险图 + 阈值扫描 |
| `analyze_week5_terrain.sh` | 2026-09-22 | 包装：地形指标 |
| `analyze_week5_error.sh` | 2026-09-22 | 包装：误差空间 |
| `analyze_week5_risk.sh` | 2026-09-22 | 包装：风险图 |
| `week5_finalize.sh` | 2026-09-22 | 打包、登记产物、推送 |

## 第 6 周：撞击坑自动识别（U-Net）与人工核查

| 脚本 | 首次提交 | 作用 |
|---|---|---|
| `week6_build_crater_labels.py` | 2026-09-22 | Robbins 2018 目录 → 研究区/训练区子集 → 圆盘掩膜 |
| `week6_build_labels.sh` | 2026-09-22 | 包装（优先使用浏览器下载的 zip） |
| `week6_train_unet.py` | 2026-09-22 | U-Net 训练/评估/全幅预测，支持 1/2/3 输入通道 |
| `week6_ablation.sh` | 2026-09-22 | 输入特征消融（DEM / +坡度 / +坡度+阴影） |
| `week6_ablation_summary.py` | 2026-09-22 | 消融结果汇总表 + 柱状图 |
| `week6_mask_to_catalog.py` | 2026-09-22 | 掩膜 → 连通域 → 撞击坑目录 + 检测级指标（可扫描尺寸阈值） |
| `week6_review_false_positives.py` | 2026-09-22 | 人工核查工具：随机抽样、Wilson 区间、统计修正（第 6 周核心） |
| `week6_show_sample.py` | 2026-10-02 | 教学：把"一个样本"画出来（输入/标签/预测） |
| `week6_finalize.sh` | 2026-09-22 | 打包 + 登记产物 + 推送 |
| `week6_review_finalize.sh` | 2026-10-02 | 核查结果的打包推送（含精度/召回修正） |

## 第 7 周：适宜性模型与专家权重（尚未提交）

| 脚本 | 作用 |
|---|---|
| `week7_suitability.py` | 因子层（坡度/粗糙度/撞击坑）→ 归一化 → 加权 → 适宜性图 + 候选点排序（含 15 项自测） |
| `week7_ahp.py` | AHP 专家权重：几何平均法求权重 + 一致性比例 CR（含 11 项自测） |
| `week7_compare_literature.py` | 与论文 Fig. 5 的 4 个候选点对比：5 km 窗口评分、分位排名、距离最近的候选点（含 11 项自测，含暴力计数交叉校验） |
| `week7_finalize.sh` | 第 7 周打包：先跑全部自测，再登记产物、提交、推送，最后单向备份到 Windows |

## 第 8 周：不确定性分析（Monte Carlo）

| 脚本 | 作用 |
|---|---|
| `week8_montecarlo.py` | 200 次参数扰动（权重 Dirichlet + 阈值 + 缓冲区 + 坑目录）：逐站点排名稳定性、安全区面积分布、逐像元安全/危险概率（含 14 项自测） |
| `week8_finalize.sh` | 第 8 周打包（同上流程） |

## 第 9 周：科研解释（论文式讨论）

| 脚本 | 作用 |
|---|---|
| `week9_case_studies.py` | 案例分析：逐站点的物理地形事实（坡度/粗糙度/坑数/最近坑距）、参数敏感区与稳健区的连通区统计与地貌解释（含 6 项自测） |
| `week9_finalize.sh` | 第 9 周打包（同上流程） |

## 测试与配置

## 第 10 周：仓库收尾、技术报告与分辨率效应

| 脚本 | 作用 |
|---|---|
| `week10_finalize.sh` | 第 10 周打包：仓库收尾 + 技术报告 + 打 tag v1.0.0 + 单向备份 |
| `build_technical_report.py` | 由仓库结果生成技术报告 DOCX（17 页、7 张图、图片带 alt 文本，可重复生成） |
| `week10_resolution_effect.py` | 假设 H1：同一 DEM 逐级聚合（59 m → 948 m）的分辨率效应检验（8 项自测） |

## 第 11 周：为米级验证重新排序候选点

| 脚本 | 作用 |
|---|---|
| `week11_nac_footprint_sites.py` | 把 3–5 km 窗口限制在 NAC 立体覆盖范围内重新排序候选点，量化"要求米级验证"的代价（5 项自测） |
| `week11_h1_nac_vs_sldem.py` | H1 的真实数据检验：NAC（3.283 m）与 SLDEM（59.2 m）各自用原生指标，重投影到同一 237 m 网格后逐格网比较（5 项自测） |
| `week11_rock_abundance.py` | 第 4 个因子：Diviner 石块丰度（SAM 2023，量程 0–1 的面积占比）重采样到研究区网格 → H_rock → 4 因子适宜性，并与 3 因子逐格网对比（7 项自测） |

| 文件 | 作用 |
|---|---|
| `tests/test_week5_risk.py` | 风险图数值自测 |
| `tests/test_week5_error_spatial.py` | 误差空间自测 |
| `tests/test_week6_labels.py` | 标签栅格化解析解校验（12 项） |
| `tests/test_week6_channels.py` | 输入通道/数据增强回归（17 项） |
| `tests/test_script_index.py` | **本索引的完整性检查**：被跟踪的脚本必须都出现在这里 |
| `configs/data.yaml` | 研究区、数据源参数 |
| `configs/landing_sites.csv` | 论文候选点与地标（site1/2/4 待填） |
| `configs/ahp_matrix.csv` | AHP 判断矩阵模板 |

---

## 为什么脚本名不统一

项目是边做边长的：第 1–4 周的脚本按**功能**命名（`fetch_nac.py`、`preprocess_week4.py`），
第 5 周起改成按**周次**命名（`week5_*`、`week6_*`）。改名会破坏文档链接、
历史命令和打包脚本，所以**保留原样**，改用这份索引提供导航。

## 如何使用这份索引

```bash
# 看某个脚本的完整历史（谁在什么时候加的、改过几次）
git log --oneline --follow -- scripts/fetch_nac.py

# 列出所有被跟踪的脚本
git ls-files scripts | sort

# 检查索引是否过期（应当输出 OK）
python tests/test_script_index.py
```

---

## 编辑流程：仓库是唯一真源（2026-10-02 起）

早期为了在 Windows 侧用工具编辑，脚本曾经在
`C:\Users\zwx\Documents\Codex\2026-08-14\w\scripts` 维护一份副本，
再由打包脚本复制进仓库。这个做法出过一次真实事故：**C 盘的副本比仓库新，
而实际训练用的是仓库里的旧版本**。现在方向已经倒过来：

| 角色 | 位置 | 规则 |
|---|---|---|
| **唯一真源** | `\\wsl.localhost\Ubuntu-24.04\home\zwx\projects\LunarSafeMap` | 所有编辑都在这里做 |
| **备份** | `...\w\backup_repo\`（由 `scripts/backup_to_windows.sh` 生成） | 只读，单向覆盖，用于防止磁盘故障 |
| 历史存档 | `...\w\scripts`、`...\w\docs` 等 | 第 1–6 周的旧编辑副本，保留作历史，不再更新 |

验证命令（应当输出 `ALL FILES INDEXED`）：

```bash
python tests/test_script_index.py
```

## Geometry and accuracy experiments

- `formal_abc_geometry.py` plans and validates the same-pair formal A/B stereo chain, selects the ISIS-preserving seed reduction factor, and writes an immutable command manifest before any ASP stage is executed.
- `geometry_experiment.py` runs the ASP comparisons and writes metric tables.
- `geometry_camera_ba.json`, `geometry_lola_orbit_holdout.json`, `geometry_lola_orbit_holdout_translation_only.json`, and `geometry_lola_interleaved_orbit_holdout.json` define the camera, primary LOLA holdout, alignment-model, and full-width interleaved-orbit experiments.
- `geometry_sldem_spatial_holdout.json` defines the coupled SLDEM spatial diagnostic.
- `prepare_sldem_spatial_holdout.py` creates buffered, disjoint control and check rasters.
- `prepare_lola_orbit_holdout.py` enforces whole-orbit separation, optionally adds spatial separation for the primary experiment, and retains PDS provenance.
- `normalize_ode_lola_rdr.py` joins ODE point UTC to unique RDR product/orbit metadata and converts radius km to m.
- `sample_lola_check_points.py` samples the frozen aligned DEM without discarding Orbit/Product provenance.
- `analyze_lola_holdout.py` writes the common-point model comparison, orbit-longitude table, control-tail diagnostics, and Nuth–Kääb residual fit.
- `diagnose_lola_tail_physics.py` distinguishes pre-existing NAC gross disagreement from steep-slope transform sensitivity without deleting check points.
- `analyze_lola_three_fold.py` validates the 8/4 complete-Orbit folds and writes transform ranges, 12-Orbit out-of-fold spectra, robust scales, coverage, and a longitude plot.
- `geometry_safety_model.py` provides pure-array DEM aggregation, fixed-physical-window terrain metrics, native-grid horizontal shifts, fixed safety scoring, OOF semivariogram calibration, correlated vertical fields, robust batch diagnostics, and false-safe classes.
- `geometry_safety_propagation.py` runs the preliminary branch or formal C probability branch, writes GeoTIFF/CSV products (including per-magnitude horizontal stress), and records input/output hashes in `run_manifest.json`.
- `compare_geometry_safety_branches.py` refuses incomplete or mismatched formal A/B/C grids and writes deterministic paired transition matrices plus C-only probability-risk statistics; A/B probability products are neither required nor compared.
- `score_sldem_spatial_holdout.py` scores the frozen transform on the held-out region.
- `test_geometry_experiment.py` checks synthetic geometry and ASP report parsing.
- `test_sldem_spatial_holdout.py` checks the raster split and reference resolution.
- `test_geometry_safety_propagation.py` checks pure-array propagation, OOF calibration, miniature raster outputs, NoData/coverage semantics, deterministic seeds, and the formal A/B/C comparison gate.
- `data/metadata/geometry_experiment_manifest.csv` records input/output hashes and provenance roles.
- `data/metadata/lola_observation_template.csv` is the header-only canonical LOLA import contract.
- `geometry_lola_orbit_cv_fold_b.json`, `geometry_lola_orbit_cv_fold_c.json`, and `geometry_lola_three_fold_cv.json` define and aggregate the three-fold complete-Orbit experiment.
- `geometry_safety_propagation.json` defines the explicitly preliminary `P_current_nac` 20/60 m propagation run; it is not a formal A/B/C comparison.
- See [the experiment protocol](geometry_protocol_CN.md).
- See [the geometry-to-safety propagation report](geometry_safety_propagation_CN.md).

## 正式几何、安全传播与路线追加索引

本节补齐后续实验的可执行入口。A/B/C 的正式安全图是路线与 TRN 的共同地图基准；路线文件描述着陆后巡视走廊，TRN 文件描述着陆末端相对于该地图的位置。阶段证据见[定位实验总结](geometry_trn_stage_synthesis_CN.md)。

| 文件 | 作用 |
|---|---|
| `scripts/audit_stereo_native_quality.py` | 在立体原生网格审计交会误差与粗差掩膜 |
| `scripts/formal_a_aligned_diagnostic.py` | 冻结 LOLA 基准下分离 A/B 刚体差异与地形变化 |
| `scripts/prepare_mapprojection_seed.py` | 生成并检查正式立体投影种子 DEM |
| `scripts/run_formal_safety_chain.py` | 执行正式 A/B/C 安全传播链 |
| `scripts/verify_formal_safety_chain.py` | 核查正式产物、参数和哈希 |
| `tests/test_formal_abc_geometry.py` | 正式立体命令与数据契约测试 |
| `tests/test_prepare_mapprojection_seed.py` | 投影种子处理测试 |
| `configs/formal_abc_geometry.json` | 正式 A/B/C 几何实验配置 |
| `scripts/geometry_route_cost.py` | C20m 保守走廊与代价图实验 |
| `scripts/geometry_rover_v2.py` | 巡视器 V2 去趋势地形与通行掩膜 |
| `scripts/geometry_rover_v2_sensitivity.py` | V2 阈值、障碍与坡度加权路线敏感性 |
| `scripts/geometry_rover_route_audit.py` | 路线分段的 4 m 地形与影像审计 |
| `tests/test_geometry_route_cost.py` | 路线代价与图搜索测试 |
| `tests/test_geometry_rover_v2.py` | V2 通行掩膜与地形指标测试 |
| `tests/test_geometry_rover_v2_sensitivity.py` | V2 敏感性计算测试 |
| `tests/test_geometry_rover_route_audit.py` | 路线分段审计测试 |
| `configs/geometry_route_cost.json` | 保守安全走廊实验配置 |
| `configs/geometry_rover_v2.json` | V2 通行性实验配置 |
| `configs/geometry_rover_v2_sensitivity.json` | V2 阈值与路线敏感性配置 |
| `configs/geometry_rover_route_audit.json` | 路线影像及地形审计配置 |

## 下降相机 TRN 追加索引

| 文件 | 作用 |
|---|---|
| `scripts/geometry_trn_bootstrap.py` | 下视渲染、特征匹配与 PnP 基础计算 |
| `scripts/geometry_trn_ortho_disparity.py` | 左右正射图同网格视差测量 |
| `scripts/geometry_trn_disparity_terrain.py` | 正射视差与地形梯度关系诊断 |
| `scripts/geometry_trn_frame_closure.py` | B/C 相机和 DEM 变换方向闭环检查 |
| `scripts/geometry_trn_view_proxy.py` | 合成视角与地图影像代理诊断 |
| `scripts/geometry_trn_multiblock.py` | 相关地形扰动与留整块区间统计 |
| `scripts/run_trn_b_ortho.sh` | B 框架正射对照执行入口 |
| `scripts/run_trn_c_ortho.sh` | C 框架正射重建入口 |
| `scripts/run_trn_multiblock_ortho.py` | 多地块 C 框架正射图生成 |
| `scripts/run_trn_multiblock.py` | 多地块多高度合成位姿及覆盖率实验 |
| `scripts/render_final_safety_route_maps.py` | 从正式 C 图和 V2 路线重绘可浏览地图 |
| `scripts/diagnose_trn_crosslight.py` | 固定参数的同源／第三景特征与几何内点对照 |
| `scripts/audit_trn_crosslight_registration.py` | 第三景候选位移、同源正控及目视坑中心配准审计 |
| `tests/test_geometry_trn_bootstrap.py` | TRN 相机、匹配与解算基础测试 |
| `tests/test_geometry_trn_disparity_terrain.py` | 视差地形关系测试 |
| `tests/test_geometry_trn_multiblock.py` | 地理留出与固定校准测试 |
| `configs/geometry_trn_bootstrap.json` | TRN 首帧基准配置 |
| `configs/geometry_trn_c_ortho_audit.json` | C 正射输入审计配置 |
| `configs/geometry_trn_c_self_fixture.json` | 同地形诊断 fixture 配置 |
| `configs/geometry_trn_b_ortho_audit.json` | B 正射对照配置 |
| `configs/geometry_trn_c_ortho_directionfix_audit.json` | 修正 C 相机方向后的正射审计配置 |
| `configs/geometry_trn_c_ortho_directionfix_bootstrap.json` | 修正 C 相机方向后的首帧基准配置 |
| `configs/geometry_trn_multiblock.json` | 初步三地块三高度实验配置 |
| `configs/geometry_trn_multiblock_extension.json` | 三开发块到三新增块的固定校准检验 |
| `configs/geometry_trn_crosslight_south.json` | 第三景 NAC 南块异光照匹配试验配置 |
| `configs/geometry_trn_crosslight_diagnostic.json` | 异光照失败归因和固定参数对照配置 |
| `scripts/compare_geometry_ahp_uncertainty.py` | 同一 C 20 m 网格上的几何与 AHP 参数敏感性对比 |
| `scripts/compare_crater_morphology_abc.py` | A/B/C 坑深、坑壁坡度与深径比的 4/20 m 剖面对比 |
| `scripts/crater_frame_check.py` | B/C 同名剖面与固定坐标坑深对照，见[实验记录](crater_frame_check_CN.md) |
| `scripts/sfs_rim_pilot.py` | 339 号坑东缘立体基准、插值与单景、双景 SfS |
| `scripts/sfs_rim_metrics.py` | 坑缘内部高程、坡度与参与拟合的影像残差 |
| `scripts/sfs339_scan.py` | 339 号坑双景 SfS 八组参数扫描 |
| `scripts/sfs339_registration.py` | S1 正演与第三景分块相关配准 |
| `scripts/sfs339_forward.py` | 第三景相机局部修正与跨光照正演 |
| `scripts/sfs339_eval.py` | 正交分解、控制点复核与留出评价，见[报告](sfs339_scan_CN.md) |
| `scripts/sfs339_joint.py` | 局部配准与跨光照反照率对照 |
| `scripts/sfs339_joint_metrics.py` | 右景和控制点复核，见[报告](sfs339_joint_CN.md) |
| `scripts/nac_crater_pilot.py` | 南侧地形候选、NAC 影像复核与[小坑量测](nac_crater_pilot_CN.md) |
| `scripts/crater_scale_model.py` | [固定坑径的深径比误差模型](crater_scale_model_CN.md)与合成检验 |
| `scripts/crater_joint.py` | 联合量测坑径与坑深，生成[可靠性判据图](crater_joint_CN.md) |
| `scripts/crater_joint_check.py` | 验证误差场增量、复测 C02、汇总离散直径门槛 |
| `scripts/crater_strip_ortho.py` | 本地左景全条带 C 正射 |
| `scripts/crater_strip_scan.py` | 七尺度地形候选筛查 |
| `scripts/crater_strip_review.py` | NAC 明暗模板排序与复核图 |
| `scripts/crater_strip_scale.py` | 多尺度多格网相位坑形量测 |
| `scripts/crater_strip_summary.py` | [真实条带样本配对统计](crater_strip_CN.md) |
| `scripts/crater_stability.py` | [深径比连续稳定性模型](crater_stability_CN.md)、逐坑与空间分块验证 |
| `scripts/crater_robustness.py` | [深径比模型稳健性复核](crater_robustness_CN.md)、容差与选样对照 |
| `tests/test_crater_robustness.py` | 相位门槛、概率曲线反解与同坑留出测试 |
| `scripts/impact_pair_audit.py` | [新生撞击坑研究的南块跨期影像可比性与位移留出检验](impact_pair_audit_CN.md) |
| `scripts/impact_light.py` | [02-A 南块光照校正](impact_light_CN.md)、遮挡掩膜、留区残差和位移敏感性 |
| `scripts/impact_light_plot.py` | 生成 02-A 逐窗配对表、误差比较图和残差分布图 |
| `tests/test_impact_light.py` | 冻结位移、光照方向、遮挡缺测、分区与留区隔离、栅格复算 |
| `scripts/impact_inject.py` | [03-A 合成光学扰动](impact_injection_CN.md)、空间留出、检出与背景峰统计 |
| `scripts/impact_inject_plot.py` | 03-A 两路径同日与跨期检出率图 |
| `scripts/impact_inject_clean.py` | 03-B 冻结阈值的零背景尺度响应诊断 |
| `tests/test_impact_inject.py` | 03-A 掩膜支持、注入、定位匹配与存盘结果核验 |
| `scripts/impact_midas_map.py` | [MIDAS 单事件](impact_midas_CN.md) LOLA 正射 |
| `scripts/impact_midas_register.py` | [MIDAS 单事件](impact_midas_CN.md) 仿射留出与变化峰 |
| `scripts/impact_midas_measure.py` | [MIDAS 单事件](impact_midas_CN.md) 光学坑径及面积 |
| `scripts/impact_midas_check.py` | [MIDAS 单事件](impact_midas_CN.md) 分类计数与参数复核 |
| `scripts/impact_midas_intensity.py` | [05-B 强度与覆盖](impact_intensity_CN.md)，逐环核验及参数敏感性 |
| `scripts/impact_midas_background.py` | 按扇区复核背景阈值和方向排序 |
| `scripts/impact_midas_epochs.py` | [05-C 四期配准与留窗核验](impact_temporal_CN.md) |
| `scripts/impact_midas_temporal.py` | 六对时间组合、方向强度与敏感性图 |
| `scripts/impact_midas_spatial.py` | 时相间局部亮暗纹理相关性复核 |
| `scripts/impact_midas_terrain.py` | [阶段 05](impact_stage05_CN.md) 9 月事件地形光照检验 |
| `scripts/impact_march_native.py` | [阶段 05](impact_stage05_CN.md) 3 月事件原生条带与光度产品匹配 |
| `scripts/impact_compare_events.py` | [阶段 05](impact_stage05_CN.md) 双事件统一光学量测 |
| `scripts/impact_compare_check.py` | [阶段 05](impact_stage05_CN.md) 阈值对照与计数核验 |
| `configs/geometry_rover_v2_viper_reference.json` | 严格边缘坡度与 VIPER 公开坡度参考场景 |
| `tests/test_compare_crater_morphology_abc.py` | 坑形剖面解析几何及缺失覆盖测试 |

| `scripts/impact_catalog_screen.py` | [06-A](impact_progress_CN.md) LROC 目录完整性核验、分层抽样和制图 |

| `scripts/impact_geometry_screen.py` | [06-B](impact_progress_CN.md) 几何筛选 |

| `scripts/impact_strip_fetch.py` | [06-B](impact_progress_CN.md) 裁片下载 |

| `scripts/impact_strip_register.py` | [06-B](impact_progress_CN.md) 仿射试验 |

| `scripts/impact_strip_projective.py` | [06-B](impact_progress_CN.md) 投影试验 |

| `scripts/impact_strip_valid.py` | [06-B](impact_progress_CN.md) 掩膜配准 |

| `scripts/impact_strip_quality.py` | [06-B](impact_progress_CN.md) 留出复核及图表 |

| `scripts/impact_strip_local.py` | [06-B2](impact_progress_CN.md) v1 尺寸失败 |

| `scripts/impact_strip_local_v2.py` | [06-B2](impact_progress_CN.md) 局部位移 |

| `scripts/impact_local_check.py` | [06-B2](impact_progress_CN.md) 误差复算与绘图 |

| `scripts/impact_center_review.py` | [06-C](impact_progress_CN.md) 候选复核和初测 |

| `scripts/impact_review59.py` | [06-C](impact_progress_CN.md) 候选复核和初测 |

| `scripts/impact_candidate_measure.py` | [06-C](impact_progress_CN.md) 候选复核和初测 |

| `scripts/impact_candidate_shift.py` | [06-C](impact_progress_CN.md) 候选复核和初测 |

| `scripts/impact_scale_control.py` | [06-C 尺度与背景对照](impact_theory_CN.md) |

| `scripts/impact_radial_split.py` | [06-C](impact_progress_CN.md) 径向分区、亮暗贡献与回算 |

| `scripts/impact_scale_fit.py` | [06-D](impact_stage06_CN.md) 尺度拟合与留出验证 |

| `scripts/impact_scale_verify.py` | [06-D](impact_stage06_CN.md) 尺度拟合与留出验证 |

| `scripts/impact_terrain_match.py` | [07](impact_stage07_CN.md) 坡面匹配 |

| `scripts/impact_mechanism_controls.py` | [07](impact_stage07_CN.md) 同景和尺度对照 |

| `scripts/impact_phase_fetch.py` | [07](impact_stage07_CN.md) 相位条带下载 |

| `scripts/impact_march_response.py` | [07](impact_stage07_CN.md) 光度响应 |

| `scripts/impact_attribution_check.py` | [07](impact_stage07_CN.md) 基线与样本复核 |

## 撞击研究补强 2026-12-15

|脚本|用途|
|---|---|
| `scripts/impact_extra_screen.py` | [补强](impact_supplement_CN.md) 扩样筛查 |
| `scripts/impact_extra_fetch.py` | [补强](impact_supplement_CN.md) 条带下载 |
| `scripts/impact_extra_register.py` | [补强](impact_supplement_CN.md) 影像配准 |
| `scripts/impact_extra_review.py` | [补强](impact_supplement_CN.md) 候选图 |
| `scripts/impact_internal_audit.py` | [补强](impact_supplement_CN.md) 内区质检 |
| `scripts/impact_recenter.py` | [补强](impact_supplement_CN.md) 原组重配准 |
| `scripts/impact_extra_center.py` | [补强](impact_supplement_CN.md) 新组重配准 |
| `scripts/impact_retry_pair.py` | [补强](impact_supplement_CN.md) 扩大检索 |
| `scripts/impact_extra_asp.py` | [补强](impact_supplement_CN.md) 精细正射 |
| `scripts/impact_extra_asp_register.py` | [补强](impact_supplement_CN.md) 正射留出 |
| `scripts/impact_external_check.py` | [补强](impact_supplement_CN.md) 外测评分 |
| `scripts/impact_background_check.py` | [补强](impact_supplement_CN.md) 背景敏感性 |
| `scripts/impact_radial_placebo.py` | [补强](impact_supplement_CN.md) 小窗选峰 |
| `scripts/impact_wide_placebo.py` | [补强](impact_supplement_CN.md) 大窗选峰 |
| `scripts/impact_supplement_check.py` | [补强](impact_supplement_CN.md) 汇总核验 |

| `scripts/impact_mechanisms.py` | [阶段08](impact_stage08_CN.md) 机制检验 |

| `scripts/impact_direction_check.py` | [阶段08](impact_stage08_CN.md) 机制检验 |

| `scripts/impact_epoch_validation.py` | [阶段08](impact_stage08_CN.md) 机制检验 |

| `scripts/impact_outer09.py` | [09 轻量复核](impact_progress_CN.md) 七组基线评分断言及留一分析，绘图需 reportlab、pypdfium2 |
| `scripts/impact_shape10.py` | [10-A](impact_quantitative/shape10/report.md) 空间形态、旋转扇区与历史基线断言 |
| `scripts/impact_mc10b.py` | [10-B](impact_quantitative/mc10b/report.md) CDR 行下载、覆盖与分相机留出验证 |
| `scripts/impact_mc10c.py` | [10-C](impact_quantitative/mc10c/report.md) 相机初始化、核心区正射和匹配检查 |
| `scripts/impact_mc10d.py` | [10-D 至 F](impact_quantitative/mc10d/report.md) 正射、配准及量测复核 |
| `scripts/impact_mc10d_compare.py` | [10-D 至 F](impact_quantitative/mc10d/report.md) 正射、配准及量测复核 |
| `scripts/impact_mc10d_map.py` | [10-D 至 F](impact_quantitative/mc10d/report.md) 正射、配准及量测复核 |
| `scripts/impact_mc10d_measure.py` | [10-D 至 F](impact_quantitative/mc10d/report.md) 正射、配准及量测复核 |
| `scripts/impact_mc10d_stress.py` | [10-D 至 F](impact_quantitative/mc10d/report.md) 正射、配准及量测复核 |
| `scripts/impact_mc10g_compare.py` | [10-G](impact_quantitative/mc10g/report.md) 反向照明检验 |
| `scripts/impact_mc10g_fetch.py` | [10-G](impact_quantitative/mc10g/report.md) 反向照明检验 |
| `scripts/impact_mc10g_register.py` | [10-G](impact_quantitative/mc10g/report.md) 反向照明检验 |
| `scripts/impact_mc10h.py` | [10-H](impact_quantitative/mc10h/report.md) McGetchin 相机与背景敏感性，含 10-G 回归断言及空间留出 |
| `scripts/impact_mc10i.py` | [10-I](impact_quantitative/mc10i/report.md) McGetchin 地形与方向检验，含 旧中心回归断言及空间留出 |
| `scripts/impact_mc10j.py` | [10-J](impact_quantitative/mc10j/report.md) McGetchin 强度与衰减误差分解，含 10-I 保持率回归、删环与情景分解 |
| `scripts/impact_physics_annulus.py` | [物理反演](impact_quantitative/physics_annulus/report.md) McGetchin 上坡环带诊断，含 10-J 回归及两事件对照 |
| `scripts/impact_physics_scaling.py` | [撞击尺度律](impact_quantitative/physics_scaling/report.md) McGetchin 尺度律反演，含 回代和解析逆解检查 |
| `scripts/impact_physics_ballistics.py` | [抛射物弹道](impact_quantitative/physics_ballistics/report.md) McGetchin 地形首次落点与亮带对照，含 平地解析、步长及旋转检验 |
| `scripts/impact_physics_deposition.py` | [物质沉积](impact_quantitative/physics_deposition/report.md) McGetchin 沉积面密度与光学响应，含 落点回归、守恒和留出对照 |
| `scripts/impact_physics_mixing.py` | [月壤混合](impact_quantitative/physics_mixing/report.md) McGetchin 与 MIDAS 混合模型留出检验，含 600 格回归和空间留出 |
| `scripts/impact_physics_photometry.py` | [月表光度](impact_quantitative/physics_photometry/report.md) 两事件盘面函数与混合预测，含 混合模块回归和空间留出 |
| `scripts/impact_physics_inversion.py` | [联合反演](impact_quantitative/physics_inversion/report.md) McGetchin 共享参数与时空留出，含 光度复核与质量退化检验 |
| `scripts/impact_physics_contribution.py` | [多因素贡献分解](impact_quantitative/physics_contribution/report.md) 全因子方差分解、分期光学对照、弹道与反演复核及方差闭合测试 |
| `scripts/impact_physics_validation.py` | [贡献分解五项验证](impact_quantitative/physics_validation/report.md) 时间冻结迁移、消融、参数分布、分块重采样、观测误差及闭合测试 |
| `scripts/impact_physics_camera.py` | [相机辐射一致性](impact_quantitative/physics_camera/report.md) 径向与分块留出、历史基准复核、同片相对变化测试 |
`scripts/impact_shadow.py` 复用 10-G、10-D、物理光度和官方 3 m DTM。运行 `python scripts/impact_shadow.py`，内置原模型回归、同域检查、留区配准、样本量及 66 行汇总和 1080 行分格检查，实测通过。[报告](impact_quantitative/shadow/report.md)
