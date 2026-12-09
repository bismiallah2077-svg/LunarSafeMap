# TRN 首帧 B/C 框架与变换方向复核

2026-12-08；研究区局部窗口 `(218, 282266, 2018, 284066) m`，
左右影像均为同一 NAC 立体像对，1 m 正射像元。所有数值是同源
几何闭环诊断，不是独立定位精度。

## 先验反算

旧 C 正射的 3,198 个有效匹配点给出 `du ~ gy` 全域线性斜率
`k=+22.719 m/单位梯度`，8×8 块内去均值后的斜率
`+11.142 m/单位梯度`。锚点 `(1118, 283166) m` 处，ISIS `campt`
原始左右相机的月固视线矢量换算为带符号的东西向视线正切
`−0.08170`、`+0.33183`，差为 `+0.41354`。仅取发射角绝对值
无法获得东西方向的符号，因此用完整的 `LookDirectionBodyFixed`
向量与当地东、上单位矢量点积。按用户提出的一阶模型
`Δy≈−k/Δtanθx`，全域代理量为 **−54.94 m**，块内代理量为
**−26.94 m**（负号指向南）。旧 C 正射 `mean(dv)=−0.283 px`，
远小于上述量级，支持共同相机/DEM 框架错位，不支持同等量级的
左右相机相对沿轨错位。这一代理使用**未平差** ISIS 相机视线，
且一阶坡度模型忽略空间趋势，不能将 −26.94 m 解释为精确相机
位移；原始输出见
[视线代理 JSON](../outputs/geometry/trn_c_ortho_20261208/view_proxy/view_proxy.json)。

## B 框架因果对照

把同一 B 立体 DEM 双线性重采样到局部 4 m 网格，使用**原 BA
调整量**重新 `mapproject` 左右原始 `.cub` 到这张 B DEM；没有重估
BA。B 局部 DEM、正射和逐点结果保留在
[`trn_b_ortho_20261208`](../outputs/geometry/trn_b_ortho_20261208/)。
固定锚点、1.8 km 方窗、SIFT 参数和 `|du|,|dv|≤8 px` 过滤后：

| 输入框架 | 有效匹配点 | 位移 RMSE | `du` 与 `gy` Spearman | 8×8 块内 Pearson | `du~gy` 全域斜率 | 平均 `dv` |
|---|---:|---:|---:|---:|---:|---:|
| B 相机 / B DEM | 3,216 | 0.750 px | +0.144 | −0.016 | +0.520 px/梯度 | −0.124 px |
| 旧 C 相机 / C DEM | 3,198 | 2.973 px | **+0.866** | **+0.450** | +22.719 px/梯度 | −0.283 px |
| **修正 C 相机 / C DEM** | **3,219** | **0.761 px** | **+0.149** | **+0.030** | **+0.647 px/梯度** | **−0.138 px** |

B 中的强关联消失，定位到 B→C 框架处理。修正 C 后三项量级
回到 B 基线，构成直接的前后因果复核。三次匹配的点集不完全相同；
这只是同一区域、同一组算法的对照。

## 冻结矩阵方向审计与修复

正式 `pc_align` 命令的**第一个输入是 B DEM（参考）**，第二个
是 LOLA 控制点（源）。ASP 3.7.0 文档指出 `run-transform.txt`
作用于第二个输入，使之对齐第一个；当立体 DEM 在第一个输入时，
相机必须使用 `run-inverse-transform.txt`。参见
[ASP `pc_align` 相机变换说明](https://stereopipeline.readthedocs.io/en/stable/tools/pc_align.html)。

既有生产 C DEM 用逆矩阵把 B DEM 向 **北 31.76 m、向西 1.85 m**
移动；旧 C 相机却用正矩阵向相反方向移动。对 5,184 个局部 B
DEM 样本点施加矩阵、再采样现有 C DEM 的高程闭环为：

| 用于映射 B→C 的矩阵 | C 减映射 B 的高程中位数 | NMAD | 绝对残差 p95 |
|---|---:|---:|---:|
| `run-transform.txt`（错误方向） | −3.739 m | 3.141 m | 13.691 m |
| **`run-inverse-transform.txt`（正确方向）** | **−0.001 m** | **0.054 m** | **0.100 m** |

闭环证据见[正向测试](../outputs/geometry/trn_b_ortho_20261208/frame_closure.json)
和[逆向测试](../outputs/geometry/trn_b_ortho_20261208/frame_closure_inverse.json)。
`scripts/run_trn_c_ortho.sh` 现已使用逆矩阵，并输出到新的目录，
没有覆盖旧影像。现有生产 C DEM 与安全概率图**没有因此发现方向
错误**；问题出在后续制作 TRN 专用 C 正射相机时。旧 C 正射、
旧首帧 PnP 指标和旧 `du~gy` 结论均标记为废止。

## 修正后的首帧重算

使用同一 C DEM、同一模拟下降相机设置、同一随机种子重算首帧：

| 情景 | 内点 | 真值位姿重投影 RMSE | 自由 PnP 水平误差 | 密集 MAP 水平误差 | 8×8 稀疏 MAP 水平误差 |
|---|---:|---:|---:|---:|---:|
| 同 DEM | 921 | 0.434 px | 0.415 m | 0.293 m | 1.997 m |
| 相关扰动真值地形 | 934 | 0.681 px | 10.545 m | 7.401 m | 1.470 m |

重算的[首帧 manifest](../outputs/geometry/trn_c_ortho_directionfix_20261208/bootstrap/run_manifest.json)
保存了相机、DEM、变换哈希及全部解算字段。单帧的随机场实现
和 SIFT 内点相关性仍可能让一次 MAP / 稀疏 MAP 排名反转；
这些数字不能作为 95% 置信区间覆盖率或多区域泛化性能。

## 可复现命令与下一道门槛

```bash
conda activate lunarsafe
bash scripts/run_trn_b_ortho.sh outputs/geometry/trn_b_ortho_20261208
bash scripts/run_trn_c_ortho.sh outputs/geometry/trn_c_ortho_directionfix_20261208
python scripts/geometry_trn_ortho_disparity.py \
  --config configs/geometry_trn_c_ortho_directionfix_audit.json \
  --output outputs/geometry/trn_c_ortho_directionfix_20261208/disparity
python scripts/geometry_trn_disparity_terrain.py \
  --config configs/geometry_trn_c_ortho_directionfix_audit.json \
  --matches outputs/geometry/trn_c_ortho_directionfix_20261208/disparity/local_disparity.csv \
  --output outputs/geometry/trn_c_ortho_directionfix_20261208/disparity_terrain/summary.json
python scripts/geometry_trn_bootstrap.py \
  --config configs/geometry_trn_c_ortho_directionfix_bootstrap.json
```

下一阶段可从修正后的 C 输入开展多地理块/多高度 TRN 复核：
先固定空间块与失败定义，再估计地图相对位姿区间的经验覆盖率。
跨光照独立第三景仍缺；本轮不声称真实下降导航精度。
