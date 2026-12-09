# NAC–LOLA 三折完整轨道样本外检核

> **版本说明**：本报告检核旧 `P_current_nac` DEM，保留旧产品的轨道留出证据。正式 BA 后 B DEM 已重新运行三折；最终 C 的误差标定与安全图采用[正式 A/B/C 结果](formal_abc_safety_results_CN.md)。18,039 点与正式 17,920 点的关系见[版本口径表](geometry_result_version_ledger_CN.md)。

## 实验设计

在完成[上游尾部物理归因](geometry_lola_upstream_physical_attribution_CN.md)后，对同一批12条 LOLA Orbit 做3折完整轨道留出。每折8条轨道控制、4条轨道检查；控制和检查共享完整空间范围，但 Orbit ID 严格不相交。每条轨道恰好一次进入检查集，因此12条轨道全部获得一次真正样本外结果。

| 折 | 检查 Orbit | 候选点 | before/after共同有效点 | 包络内空洞点 |
|---|---|---:|---:|---:|
| A | 5583、1237、6104、4192 | 13,300 | 6,275 | 410 |
| B | 9059、9927、7147、2975 | 10,877 | 5,556 | 223 |
| C | 10796、8364、1932、5061 | 12,969 | 6,208 | 376 |

“100%样本外覆盖”是指12条候选 Orbit 都被留出一次，不表示所有37,146个候选点都有有效 DEM。实际共同有效样本为18,039点。

## 判据一：变换参数跨折稳定性

ASP 的 NED Euler 向量按局部轴解释为：绕北轴为 Roll，绕东轴为 Pitch，绕下轴为 Yaw。

| 折 | dN（m） | dE（m） | dD（m） | Pitch/E（°） | Roll/N（°） | Yaw/D（°） |
|---|---:|---:|---:|---:|---:|---:|
| A | -34.027 | +0.269 | -0.492 | -0.005107 | -0.047660 | -0.033206 |
| B | -32.074 | +1.562 | -0.455 | -0.004892 | -0.032499 | -0.017522 |
| C | -30.817 | -2.617 | -0.133 | -0.005080 | -0.029440 | -0.004810 |
| 极差 | 3.210 | 4.179 | 0.359 | 0.000215 | 0.018221 | 0.028396 |

Pitch/E 极稳定，但 Roll/N 并未稳定在 -0.046°附近，跨折极差已达0.0182°；Yaw/D 极差为0.0284°，也超过0.015–0.02°判据。由于 Roll 和 Yaw 同时对控制轨组合敏感，当前结果不能把 Yaw 波动唯一归因于源 DEM 沿轨非刚性畸变或点分布偏斜。更保守的结论是：单一6自由度刚体解对轨道选择存在可检测敏感性，其中东西轴 Pitch 最稳定，跨轨 Roll 与平面 Yaw 均不够稳定。

三折冻结应用阶段的最大位移均为0 m，检查轨道没有参与二次优化。

## 判据二：12轨样本外偏差—经度全谱

![12条轨道样本外均值偏差—经度](assets/geometry_lola_three_fold_orbit_spectrum.png)

12条轨道均值偏差对平均经度的加权线性拟合斜率为 -18.98 m/°，在全部0.210°经度跨度上相当于约 -3.99 m，但 R² 仅0.030。低解释率表明东西向单一线性残余倾斜不是主导模型。均值的表观斜率还受到 Orbit 1237 和5583 已归因尾部点的明显影响；不删除这两条轨道时也应同时查看逐轨中位数和 NMAD。

除已归因的1237/5583外，多数轨道均值约在 -2.51 至 +0.63 m，且符号不随经度单调变化；最东侧4192为 -3.04 m，西侧10796为 -2.51 m，而相邻的8364为 +0.13 m。当前证据更符合轨间米级径向/代表性差异叠加局部异常，而不是一条稳定东西向斜坡。

完整逐轨表保存在 `orbit_oof_bias_longitude.csv`，包含候选/有效平均经度、均值、中位数、RMSE、NMAD、p95和尾部数量。

## 判据三：合并、逐轨和坡度稳健尺度

18,039个样本外点的正式合并结果为：

| n | 均值（m） | 中位数（m） | RMSE（m） | NMAD（m） | p95 `|dh|`（m） | `|dh|>20 m` |
|---:|---:|---:|---:|---:|---:|---:|
| 18,039 | +0.192 | -0.059 | 19.074 | 2.696 | 5.448 | 20 |

RMSE 被20个已完成物理归因的尾部点控制，不能作为典型像元误差；NMAD和p95更能描述主体分布。所有尾部点都保留在正式总体指标中。

| 坡度 | n | 中位数（m） | NMAD（m） | p95 `|dh|`（m） | RMSE（m） |
|---|---:|---:|---:|---:|---:|
| 0–5° | 3,960 | -0.580 | 2.619 | 5.189 | 2.656 |
| 5–15° | 10,364 | +0.040 | 2.758 | 5.404 | 2.806 |
| 15–90° | 3,715 | +0.176 | 2.757 | 6.088 | 41.679 |

三组 NMAD 为2.62–2.76 m，主体误差随坡度基本拉平；陡坡 RMSE 仍被1237/5583尾部控制。逐轨 NMAD 范围为1.43–3.92 m，其中 Orbit 4192最高，不能只报告合并值。

覆盖汇总为18,039点共同有效、18,098点位于有效外包络之外、1,009点位于包络内但命中 NoData/匹配空洞。内部有效包络共有19,048个候选点，真实内部覆盖损失率为5.30%（1,009 / 19,048）；占全部候选点为2.72%。

## 结论和下一步

三折结果否定了两个过强解释：既不能把原单折的旋转简单视为稳定 -0.046° Roll，也不能用东西向线性倾斜解释12轨偏差全谱。更可信的工程结论是：主体样本外垂直一致性约为 NMAD 2.70 m、p95绝对残差5.45 m；跨轨 Roll 与 Yaw 对控制轨组合敏感；少量局部 NAC 粗差和陡壁采样敏感性支配RMSE尾部。

下一步不应继续增加折数，而应回到成图上游：恢复或重建 `run-PC.tif`、视差和滤波掩膜，对1237异常高块做点云/影像级复核；同时对陡坡检查点报告足迹尺度与沿坡向位移敏感性。只有上游异常修复后，才适合评估是否用分块/非刚性模型替代单一刚体变换。

## 复现

```bash
python scripts/prepare_lola_orbit_holdout.py configs/geometry_lola_orbit_cv_fold_b.json
python scripts/prepare_lola_orbit_holdout.py configs/geometry_lola_orbit_cv_fold_c.json

python scripts/geometry_experiment.py lola-orbit-holdout configs/geometry_lola_orbit_cv_fold_b.json outputs/geometry/lola_orbit_cv_fold_b_RUN --execute
python scripts/sample_lola_check_points.py configs/geometry_lola_orbit_cv_fold_b.json outputs/geometry/lola_orbit_cv_fold_b_RUN
python scripts/analyze_lola_holdout.py configs/geometry_lola_orbit_cv_fold_b.json outputs/geometry/lola_orbit_cv_fold_b_RUN

python scripts/geometry_experiment.py lola-orbit-holdout configs/geometry_lola_orbit_cv_fold_c.json outputs/geometry/lola_orbit_cv_fold_c_RUN --execute
python scripts/sample_lola_check_points.py configs/geometry_lola_orbit_cv_fold_c.json outputs/geometry/lola_orbit_cv_fold_c_RUN
python scripts/analyze_lola_holdout.py configs/geometry_lola_orbit_cv_fold_c.json outputs/geometry/lola_orbit_cv_fold_c_RUN

python scripts/analyze_lola_three_fold.py configs/geometry_lola_three_fold_cv.json
```

汇总输出位于 `outputs/geometry/lola_three_fold_cv_20261202/`。三折配置、逐折 ASP 日志、冻结变换、逐点样本、覆盖拒绝原因、12轨全谱和汇总 JSON 构成完整审计链。
