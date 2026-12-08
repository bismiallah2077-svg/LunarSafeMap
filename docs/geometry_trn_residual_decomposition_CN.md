# C 正射 TRN 首帧的残差来源对照

状态：2026-12-08。固定同一 C DEM、锚点、1800 m 高度、相机内参、随机种子、SIFT 与 PnP 参数，只改变合成观测的纹理来源。

- **自身渲染 fixture**：左 C 正射图同时供地图地标与合成观测；只测渲染插值、地标提取和匹配的计算底噪。
- **跨相机消融**：左 C 正射图供地图、右 C 正射图供合成观测；两图已由 ASP 在相同 C DEM 和 C 框架相机上投影。

| 同 DEM、真值位姿诊断 | 自身渲染 fixture | 左右 C 正射 |
|---|---:|---:|
| RANSAC 内点 | 984 | 925 |
| 真值位姿残差 RMSE | **0.198 px** | **1.202 px** |
| 平均水平残差 `du` | +0.120 px | +0.775 px |
| 8×8 画幅分箱解释的中心化残差方差 | 6.1% | **71.7%** |
| 自由 PnP 水平误差 | 0.28 m | 2.89 m |

自身渲染的残差很小且没有明显空间结构，说明当前剩余约 1.2 px 不主要来自渲染／DEM 采样的计算底噪。它与**左右影像之间**的空间结构差异相关，包括未消尽的正射视差、亚像素特征中心变化以及影像辐射差异；本对照还不能把这三项逐一识别。8×8 比例是在同一帧内拟合并评估的描述量，不可当作跨帧预测率。

另在两张 1 m C 正射原网格上直接用 SIFT 对应点测位移，不拟合单应性或仿射变换；按固定 `|du|,|dv|≤8 px` 排除明显错配后，3213 组候选中保留 **3198** 组：位移中位数 `(+1.632, −0.302) px`（图像向右、向下；在此 1 m 网格相当于东 +1.63 m、北 +0.30 m），矢量 RMSE **2.973 px/m**，p95 **6.125 px/m**。8×8 空间分箱解释 81.1% 的中心化位移方差。同图直接匹配 6000 组的位移严格为零。见[跨影像位移汇总](../outputs/geometry/trn_c_ortho_20261208/disparity_cross/summary.json)、[逐点 CSV](../outputs/geometry/trn_c_ortho_20261208/disparity_cross/local_disparity.csv)与[同图对照](../outputs/geometry/trn_c_ortho_20261208/disparity_self/summary.json)。这里的“位移”是正射图上的纹理对应点偏移，不等于独立地面控制点误差；它与下视帧的 1.202 px 处于不同像元尺度，不能直接相减。

两情景的 RANSAC 内点集合并不相同，因此不能把两个 RMSE 直接平方相减，或把 0.198 px 当成可独立扣除的已知噪声方差。跨相机残差依然不符合 925 个独立零均值像点的似然假设；**95% 位置区间覆盖率实验仍需相关误差模型**。下一步检查正射位移与 C DEM 高程及坡向的关系；再预注册多地理块和高度，并按帧／块留出评估。

复现：

```bash
conda activate lunarsafe
python scripts/geometry_trn_bootstrap.py --config configs/geometry_trn_c_self_fixture.json
python scripts/geometry_trn_bootstrap.py --config configs/geometry_trn_c_ortho_audit.json
python scripts/geometry_trn_ortho_disparity.py --config configs/geometry_trn_c_ortho_audit.json --output outputs/geometry/trn_c_ortho_20261208/disparity_cross
```

[自身渲染 manifest](../outputs/geometry/trn_c_ortho_20261208/self_fixture/run_manifest.json)与[跨相机 manifest](../outputs/geometry/trn_c_ortho_20261208/audit/run_manifest.json)保留输入哈希、匹配数和逐像点残差路径。
