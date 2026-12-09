# TRN 首帧：ASP 正式 C 框架正射输入复核

> **已废止（2026-12-08）**：本页所用 C 相机误用了 `pc_align`
> 的 `run-transform.txt`。该次 `pc_align` 的第一个输入是 B DEM
> （参考），第二个是 LOLA（源），所以 B 相机到 C/LOLA 框架应使用
> `run-inverse-transform.txt`。本页位姿与残差数字只保留为错误输入
> 的诊断记录；正确结果见[方向复核报告](geometry_trn_b_c_transform_direction_CN.md)。

状态：2026-12-08。该实验用同一原始像对、同一 BA 调整和最终
冻结 LOLA 配准变换，制作首帧区域的左右 **C 框架**正射影像，
然后重复[先前 TRN 输入审计](geometry_trn_input_audit_CN.md)。
ASP 官方方法是先让 `bundle_adjust --input-adjustments-prefix` 读入
原 BA，再用 `--initial-transform` 应用 `pc_align` 的源到参考刚体
变换，`--apply-initial-transform-only` 只写新相机调整量；随后
`mapproject --bundle-adjust-prefix` 使用这些相机和 C DEM。
这样没有重估 BA 或 LOLA 变换。[ASP 相机变换方法](https://stereopipeline.readthedocs.io/en/stable/bundle_adjustment.html)、
[ASP `bundle_adjust` 选项](https://stereopipeline.readthedocs.io/en/stable/tools/bundle_adjust.html)。

复现命令写在 [`run_trn_c_ortho.sh`](../scripts/run_trn_c_ortho.sh)。
局部范围为 C 投影 `(218, 282266, 2018, 284066) m`，输出均为
**1800×1800、1 m/px**；这是首帧输入审计，不是整幅 NAC 重制。
两影像的 GeoTIFF `DEM_FILE` 均指向正式 C 4 m DEM，
`BUNDLE_ADJUST_PREFIX` 均指向新相机调整量，投影原点和像元
间距一致。新产物和哈希：

| 产物 | SHA256 |
|---|---|
| `left_C_1m.tif` | `12a52bde6964849e4cbce4424274e576af74da83f828ed902740bdf97cf648b2` |
| `right_C_1m.tif` | `c9f0abdda668e31286828de92567ffe1874b59f6aef621375ecaf534c1bddcb8` |
| 左相机 `.adjust` | `723b3ceb55782f82cddd331b9fdeb65eb94afdd370cad27fce7f94273e47db1b` |
| 右相机 `.adjust` | `99b00b88b0d3460072761c8fb6788fd431a0273c9df9399b0ec2e45d8c729463` |

冻结变换的 SHA256 为
`64d9d1f3cf1e4398faf1fcc811e8aebcdbb97165e08a98444c9e0e24cd6ae387`；
C DEM 为
`00fbd225480fd723a012eae31642b03d6d4618a9e2014939a198f31f261da4c4`。
原始左／右 `.cub` 的 SHA256 依次为
`dc3ba114bafc4e53afd4ce9459dfdbebdc4c3944f8e58ce67af4eb912d3d46a4`／
`141bad1564394e9fa134a8492ce5c3ec89f954fce03be50c6d47dac6738413ce`；
输入 BA 左／右调整量依次为
`ad8a65f95489c698a311db66cdfabf0fc1db0204a70ab76d75d516599c185b86`／
`e15d65242bc553a52062c1bfae2d01444f00e4d135ba0fa85f0d991f9674966b`。

同一锚点、同一高度 1800 m、同一模拟姿态扰动和特征参数下，
运行 [`geometry_trn_c_ortho_audit.json`](../configs/geometry_trn_c_ortho_audit.json)：

| 真值地形 | 输入影像 | 内点 | 真值位姿 RMSE | 自由 PnP 水平误差 | 密集 MAP | 8×8 分箱 MAP |
|---|---|---:|---:|---:|---:|---:|
| 同 DEM | seed 正射 | 840 | 2.778 px | 24.37 m | 17.54 m | 3.51 m |
| 同 DEM | **C 正射** | 925 | **1.202 px** | **2.89 m** | **2.08 m** | **0.24 m** |
| 相关场扰动 | seed 正射 | 797 | 2.622 px | 32.35 m | 21.91 m | 5.05 m |
| 相关场扰动 | **C 正射** | 928 | **1.219 px** | **14.57 m** | **10.63 m** | **1.79 m** |

同 DEM 的真值位姿残差降低约 **57%**，自由 PnP 的水平误差
降低约 **88%**。这证明旧输入链确实主导了首帧定位偏差的
相当一部分；但这不是独立 TRN 精度，因为左右图仍来自同一
立体像对，且只是一处锚点。新真值残差仍有平均 `du=+0.775 px`，
8×8 画幅分箱在同帧内解释 **71.7%** 中心化残差方差；
相关扰动情景为 **77.6%**。因此输入链虽统一，残余影像误差
仍有空间结构，不能把 925 点作为独立像点求 Hessian 95% 椭圆。

新[逐点真值残差 CSV](../outputs/geometry/trn_c_ortho_20261208/audit/same_dem_diagnostic_true_pose_vectors.csv)、
[矢量图](../outputs/geometry/trn_c_ortho_20261208/audit/same_dem_diagnostic_true_pose_vectors.png)
及[审计 manifest](../outputs/geometry/trn_c_ortho_20261208/audit/run_manifest.json)
保留了原始证据。正式多帧之前仍需量化这份余下的局部视差，
并用跨地理块、相关误差抽样验证后验覆盖率；若要检验跨光照
泛化，还需独立第三景。当前两幅局部 C 正射是**干净的几何输入
基线**，不是对影像噪声已独立同分布的证明。
