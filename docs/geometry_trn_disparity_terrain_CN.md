# C 正射局部位移与地形坡向的关系

> **已废止（2026-12-08）**：这里的 C 相机使用了与 C DEM
> 相反方向的 `pc_align` 变换。`du` 与 `gy` 的 +0.866 相关是输入
> 框架错配信号，不能解释为 C 产品固有的残余地形视差。详见
> [B/C 方向复核](geometry_trn_b_c_transform_direction_CN.md)。

状态：2026-12-08。输入为[左右 C 正射逐点位移](../outputs/geometry/trn_c_ortho_20261208/disparity_cross/local_disparity.csv)中的 **3,198** 个匹配点，以及 C 4 m DEM。逐点按同一投影坐标双线性采样高程、东西／南北梯度和坡度；另在 8×8 空间块内分别去掉位移和地形变量的块均值，以减弱大尺度位置趋势。完整数值和哈希见[结果 JSON](../outputs/geometry/trn_c_ortho_20261208/disparity_terrain/summary.json)。

| 位移分量与地形变量 | 全域 Spearman | 块内去均值 Pearson |
|---|---:|---:|
| 东西位移 `du` 与北向高程梯度 `gy` | **+0.866** | **+0.450** |
| `du` 与东向梯度 `gx` | +0.110 | +0.075 |
| `du` 与绝对坡度 | +0.214 | +0.029 |
| 南北像素位移 `dv` 与 `gy` | −0.298 | −0.057 |

以位置 `(u,v)` 为基线，加入高程、`gx`、`gy`，用四个**整条空间留区**轮流测试，不随机按点拆分：

| 留区方向 | `du` 仅位置 (R^2) | `du` 位置＋地形 (R^2) | `dv` 位置＋地形 (R^2) |
|---|---:|---:|---:|
| 东西四条 | 0.201 | **0.757** | 0.082 |
| 南北四条 | −1.611 | **0.560** | −0.163 |

东西位移的可预测部分明显关联**带符号的北向坡度**，而非高程或坡度大小本身。这与地形相关的残余正射几何视差相容；但同一立体像对、同一 C DEM 的误差可能同时进入位移与梯度，相关性不是因果证明。南北留区中位置模型外推失败而地形模型仍有正 (R^2)，支持该关联不只是简单的影像位置趋势；`dv` 没有相同的稳定信号。

这是一处 1.8 km 局部区域、同源影像的描述性审计，不能据 3,198 个空间相关匹配点给出显著性 p 值或导航置信区间。下一步需要在多个**地理块**和不同高度复核这条梯度关系，并将局部系统位移与相关随机残差分开后，再校准 TRN 位置区间。

复现：

```bash
conda activate lunarsafe
python scripts/geometry_trn_disparity_terrain.py \
  --config configs/geometry_trn_c_ortho_audit.json \
  --matches outputs/geometry/trn_c_ortho_20261208/disparity_cross/local_disparity.csv \
  --output outputs/geometry/trn_c_ortho_20261208/disparity_terrain/summary.json
python -m pytest tests/test_geometry_trn_disparity_terrain.py -q
```
