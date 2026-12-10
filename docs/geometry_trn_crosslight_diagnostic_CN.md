# 独立 NAC 匹配失败归因与固定参数对照

状态：2026-12-10。承接[第三景首轮结果](geometry_trn_crosslight_pilot_CN.md)的 20/12/28 个初筛匹配与 3/3 帧失败。本轮先将四套参数写入[固定配置](../configs/geometry_trn_crosslight_diagnostic.json)，随后对**同一南块、三个高度、同源与第三景两种纹理**一次性执行全部对照。第三景仍为 `M1412863252LE`；C 4 m DEM、地图左正射、合成相机视场和起点均不变。结果是匹配入口诊断，不产生独立位姿真值。

## 分阶段定位故障

1. **覆盖**：第三景合成帧有效像元比例在 1.2/1.8/3.0 km 为 **100% / 87.7% / 72.6%**。1.2 km 的失败不能归因于帧外 NoData；更高两档的覆盖损失是附加限制。
2. **可检测特征**：第三景原始 SIFT 帧关键点为 **4,971 / 4,273 / 3,046**，地图侧达到约 6,000 个预设上限。失败不是“图上没有角点”。
3. **描述子筛选**：原比值 0.75 的匹配为 **20 / 12 / 28**；仅放宽至 0.85 后为 **263 / 245 / 286**。放宽增加候选，却未增加任何满足几何模型的内点。
4. **几何一致性**：放宽比值、加 CLAHE，或再将 PnP RANSAC 阈值从 5 px 扩至 12 px，三个高度仍均未得到满足 20 内点门槛的地标集。该结果把直接瓶颈定位在**候选匹配缺乏足够一致的地图—影像几何对应**。异光照使局部描述子不稳定、第三景原始相机相对 C 的配准误差、影像足迹和辐射差异可能共同作用；本轮不能把贡献唯一归因于某一物理因素。

## 预设参数与对照结果

四套参数为：`original`（原图 SIFT、比值 0.75、PnP RANSAC 5 px）；`ratio_085`（只改比值 0.85）；`clahe_ratio_085`（双方 CLAHE，clip=2、8×8 tiles，SIFT 比值 0.85）；`clahe_ratio_085_geom_12`（上行再将几何门槛改为 12 px）。四套均保留 6,000 最大特征、1,000 次 RANSAC、20 内点与 8×8 空间分箱，种子沿用 20261208。**12 px 仅作诊断宽容门槛，不能当作已验证的定位精度。**

| 纹理 / 高度 | 原配置比值匹配 | 比值 0.85 | CLAHE + 0.85 | CLAHE + 0.85 + 12 px | 几何结论 |
|---|---:|---:|---:|---:|---|
| 同源 1.2 km | 446 / 419 | 767 / 451 | 739 / 511 | 739 / 512 | 全部可用 |
| 同源 1.8 km | 529 / 500 | 773 / 531 | 718 / 518 | 718 / 518 | 全部可用 |
| 同源 3.0 km | 457 / 436 | 727 / 448 | 684 / 474 | 684 / 474 | 全部可用 |
| 第三景 1.2 km | 20 / 0 | 263 / 0 | 218 / 0 | 218 / 0 | 全部失败 |
| 第三景 1.8 km | 12 / 0 | 245 / 0 | 230 / 0 | 230 / 0 | 全部失败 |
| 第三景 3.0 km | 28 / 0 | 286 / 0 | 240 / 0 | 240 / 0 | 全部失败 |

各单元格为“比值筛选匹配 / PnP RANSAC 内点”。第三景 1.8 km 原配置仅有 12 个匹配，未达到 20 点门槛，因此未执行 PnP；该格的 0 是**未解算**。其余 11 个第三景单元格均调用了 OpenCV `solvePnPRansac`，返回 `ok=False, inliers=None`；表中 0 是脚本对“未返回内点集”的数值占位，**并非 OpenCV 返回了恰好零个内点，更不证明候选中绝对没有真匹配**。CSV 中新增 `ransac_attempted`、`ransac_ok`、`ransac_returned_count`，保留原始语义。

1,000 次随机采样本身有低内点率盲区。若 250 个候选中实际有 20 或 30 个真匹配，四点最小集在 1,000 次独立抽样中至少出现一次全真组合的概率分别仅为 `1−(1−C(20,4)/C(250,4))^1000 = 3.0%` 和 `1−(1−C(30,4)/C(250,4))^1000 = 15.8%`。因此 RANSAC 失败不能单独用于估计真匹配数。同源影像的高内点数验证程序和求解器在本配置下可运行；简单放宽门槛得到的是更多**未被验证的候选对应**，不能转写成定位成功。本轮所有改进方案均未打通第三景，故没有更新位姿误差或 95% 区间。

## 最后归因核查：光照、正射位移与候选分布

在南块代表点 `9.338°N, 354.847°E`，对两景原始 ISIS `.cub` 用 `campt type=ground` 读取太阳信息。方位角从正北顺时针计；平地太阳高度由亚太阳点和代表点的球面几何计算，与 `90°−Incidence` 一致到约 `0.001°`。

| 影像 | 观测时间 UTC | 太阳方位角 | 入射角 | 平地太阳高度 |
|---|---|---:|---:|---:|
| C 左景 `M1406988604LE` | 2022-05-12 09:56:01.940 | 98.437° | 48.572° | 41.429° |
| 第三景 `M1412863252LE` | 2022-07-19 09:46:36.477 | 266.807° | 62.846° | 27.154° |

太阳方位相差 **168.370°**，几乎从相反方向照亮坑缘。两个 [`campt` 输出](../outputs/geometry/trn_crosslight_diagnostic_20261210/campt_left.pvl)及[第三景输出](../outputs/geometry/trn_crosslight_diagnostic_20261210/campt_third.pvl)保留原始字段。

在相同的 1 m C 正射格网上，目视选取六个可在两景中对应的撞击坑中心，并在[选点图](../outputs/geometry/trn_crosslight_diagnostic_20261210/registration_audit/independent/manual_crater_ties.png)和[坐标表](../outputs/geometry/trn_crosslight_diagnostic_20261210/registration_audit/manual_crater_ties.csv)中公开位置。第三景减 C 左景的列、行位移中位数为 **`−14.0, −28.5` 像元**，即约向西 14 m、向北 28.5 m，合位移 **31.8 m**；六点列位移范围 `−24～+4 m`、行位移 `−31～−23 m`。这是目视坑中心审计，单景选点约有 `5–10 m` 不确定度，不能当作精密控制点或全条带几何精度。

对 1.2 km 帧的 263 个 `ratio_085` 候选，将地图 3D 点按名义真值位姿投到合成相机后，统计观测像点减预测像点 `(du,dv)`。[位移散点](../outputs/geometry/trn_crosslight_diagnostic_20261210/registration_audit/independent/candidate_displacements.png)未出现与该约 32 m 正射位移对应的紧密峰：8 px 分箱的最高格仅 **3/263**；同一算法在同源正控中的最高格为 **185/767**。这一对照表明正射错位是**几十米而非数百米**，同时当前 SIFT 候选没有提取出与真实地貌位移一致的稳定匹配群。强烈的反向光照和约 32 m 的几何错位同时存在；这组观测把直接失效环节定位到跨景特征对应，不能把两个因素的因果贡献精确拆分。后续若引入粗位置先验约束、跨光照特征或地图地貌特征，应作为新方法预先固定，并另做留出检验。

完整 24 行结果与输入 SHA-256 位于本地 `outputs/geometry/trn_crosslight_diagnostic_20261210/results.csv` 和 `run_manifest.json`。复现：

```bash
conda activate lunarsafe
python scripts/diagnose_trn_crosslight.py --config configs/geometry_trn_crosslight_diagnostic.json
python scripts/audit_trn_crosslight_registration.py --config configs/geometry_trn_crosslight_diagnostic.json --source same_pair
python scripts/audit_trn_crosslight_registration.py --config configs/geometry_trn_crosslight_diagnostic.json --source independent
```

太阳字段来自原始相机 ISIS 环境，例如：

```bash
campt from=data/raw/trn_independent/M1412863252LE_cal.cub type=ground \
  latitude=9.338 longitude=354.847 \
  to=outputs/geometry/trn_crosslight_diagnostic_20261210/campt_third.pvl
```

左景将 `from` 改为 `data/interim/nac_pair/M1406988604LE_cal.cub`、`to` 改为 `campt_left.pvl`。六个坑中心由人工目视选择，复算统计不涉及重新选点。
