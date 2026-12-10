# 独立 NAC 异光照匹配压力测试：南块

后续对失败环节的固定参数对照见[匹配诊断报告](geometry_trn_crosslight_diagnostic_CN.md)。

状态：2026-12-09。此测试只检验现有 SIFT 比值筛选与 RANSAC 在第三景影像上能否提供足够地标，不检验真实下降定位精度。

## 输入与独立性

第三景为 LROC NAC EDR `M1412863252LE.IMG`，与 DEM 使用的 `M1406988604LE`/`M1406995626LE` 不是同一观测。原始文件来自 [PDS EDR](https://pds.lroc.im-ldi.com/data/LRO-L-LROC-2-EDR-V1.0/LROLRC_0052B/DATA/ESM4/2022200/NAC/M1412863252LE.IMG)，SHA-256 为 `827be6e2e0a30626c792e11c42d4de46e14005ed6b53d5fc74ed0eec954d2e8b`。[LROC 产品页](https://data.lroc.im-ldi.com/lroc/view_rdr/NAC_ROI_RIMABODELOB)记录其中心 9.49°N、354.81°E，入射角约 63°、像元约 0.85 m；[ODE 单景足迹](https://ode.rsl.wustl.edu/moon/datafile/kmlfiles/lro-l-lroc-2-edr/lrolrc_0052b/data/esm4/2022200/nac/M1412863252LE_xml.kml)确认其覆盖当前条带南段。

以 `lronac2isis → spiceinit web=yes → lronaccal` 处理 EDR，`spiceinit` 选择重建轨道和姿态内核。第三景用**自己的原始相机模型**及正式 C 4 m DEM 投到南块 1 m 网格；同源底图为 C 框架左 NAC 正射。该过程共享 C 地形，第三景仍可能有相机定位误差，因此不是独立月固位置真值，也未参与 C DEM、BA 或 LOLA 配准求解。拼接图未进入测试。

## 固定算法与结果

沿用[六块合成实验](geometry_trn_new_block_validation_CN.md)的 768×768 合成下降帧、45° 视场、SIFT 比值 0.75、RANSAC 5 px、最少 20 内点；未为第三景调参。只换右侧纹理源，三个高度各做一次帧级匹配。第三景与同源对照的地标数如下：

| 高度 | 同源比值筛选匹配 | 第三景比值筛选匹配 | 第三景有效帧占比 | 第三景可用稀疏地标 |
|---:|---:|---:|---:|---:|
| 1.2 km | 446 | 20 | 100% | **0** |
| 1.8 km | 529 | 12 | 87.7% | **0** |
| 3.0 km | 457 | 28 | 72.6% | **0** |

第三景的三帧均未通过固定 RANSAC/最少内点门槛，故**3/3 次定位尝试在图像匹配阶段失败**；不运行条件于有效地标的 Monte Carlo 位姿抽样，也不报告虚假的位置误差或 95% 区间。1.8/3.0 km 的有效帧还部分落出第三景足迹，不能将失败全部归咎于光照。原始相机相对 C 的位置偏差、不同照明方向和地表反照率也可能共同造成匹配减少；现有一次试验不足以拆分这些因素。

这验证了同源合成实验的关键边界：**900/900 次条件解算成功不等于独立影像定位成功**。后续若要推进 TRN，应先在足迹完全覆盖的地理块上建立跨照明地标匹配，并以宽容几何门槛/影像配准作诊断，再用事先固定的门槛在另一独立影像或地理块上检验；只有产生真实可用地标后才有资格讨论位姿误差和区间覆盖。绝对月固误差还需要独立位姿基准。

配置和结果： [geometry_trn_crosslight_south.json](../configs/geometry_trn_crosslight_south.json)，`outputs/geometry/trn_crosslight_south_20261209/baseline.csv` 与 `run_manifest.json`。原始 EDR、ISIS cube 和 1 m 正射影像仅保留本地，不纳入 Git。
