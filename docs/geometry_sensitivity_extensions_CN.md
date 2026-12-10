# 几何成果的三项同源拓展：模型、巡视走廊与坑形

状态：2026-12-10。沿用正式 A/B/C 像对、C 分支 LOLA 冻结配准和已发表的 C 20 m 概率场。本报告是三项**条件敏感性实验**；不增加影像、LOLA 检核点或车辆地面试验数据。

## 1. 几何误差与 AHP 参数不确定性

旧 Week 8 蒙特卡洛位于约 60 m 的 SLDEM 格网，不能与 NAC C 分支 20 m 概率场逐像元相减。本次复用 [`week8_montecarlo.py`](../scripts/week8_montecarlo.py) 的 Dirichlet 权重抽样（中心 `0.5499/0.2098/0.2402`、浓度 15）以及坡度安全/危险阈值 `{3,5,8}/{10,15,20}°`、原始粗糙度安全/危险阈值 `{0.5,1,2}/{3,5,10} m`，在**固定 C DEM、固定坑危险层、固定 0.33 分类阈值**上重算 500 次。几何侧直接读取已完成的 C 分支 500 次相关 DEM 扰动概率。两者仅在同一 20 m 地形有效、无已知粗差的 431,960 个像元上比较；固定 AHP 分类与正式 C 分类逐像元一致（差异 0）。

对每个像元，以固定分类为基准，将安全像元的换类概率记为 `1−P_safe`，非安全像元记为 `P_safe`；全域均值是**指定扰动规则下的平均分类翻转敏感度**。

| 指标 | 几何扰动 | AHP 权重/阈值扰动 |
|---|---:|---:|
| 平均换类概率 | 3.74% | 12.91% |
| `0.05<P_safe<0.95` 像元占比 | 15.54% | 51.07% |

AHP 参数扰动的平均换类敏感度约为几何扰动的 **3.45 倍**；36.67% 的公共像元上，AHP 换类概率比几何侧高至少 0.10，反向仅 0.19%。这意味着在**当前 Week 8 先验范围**下，模型权重与阈值选择比 C DEM 的残余几何扰动更能改变“安全”标签。两种概率场来自不同的条件模型，不能解释为经过同一真实事件校准的事故概率，也不能据此说几何精度不重要。完整指标见[汇总](../outputs/geometry/geometry_ahp_uncertainty_20261210/summary.json)，[参数概率图](../outputs/geometry/geometry_ahp_uncertainty_20261210/p_safe_ahp_parameter_20m.tif)与[换类敏感度差图](../outputs/geometry/geometry_ahp_uncertainty_20261210/flip_difference_ahp_minus_geometry_20m.tif)。

## 2. V2 边缘坡度修正与 VIPER 公开参考

旧 `terrain_metrics()` 对 NoData 先最近邻填补再中心差分，单侧缺失时边界法向梯度可被确定性折半。本次新增 `strict_center` 坡度口径：只有中心及四个正交邻像元全部有效时才计算坡度；V2 新配置显式启用。旧正式安全图与旧 V2 配置继续采用原口径，以保留其复现链。数组测试覆盖平面真坡 45°、旧边缘假坡 26.57°、严格口径剔除该边缘像元。

[NASA VIPER 任务资料](https://science.nasa.gov/mission/viper/rover-and-instruments/)给出可行驶约 **15°** 坡度；[NASA 技术要求](https://ntrs.nasa.gov/api/citations/20220000441/downloads/viper-mobility-2022-01-27.pdf)给出至少 25 cm 地面净空，以及在约 ±15° 坡上跨越 10 cm 障碍的测试要求。本次以 **20 m 总坡度 ≤15°** 作区域参考筛选；它在数学上同时约束该尺度的纵坡和侧坡分量，但不是独立的任务侧坡认证值。沿用的 180 m 去平面粗糙度 1/2 m 是原 V2 **实验敏感性门槛**，不是 VIPER 公布的净空标准；20 m DEM 无法检查 10 cm 障碍、车体净空或轮地作用。

| 参考场景 | 旧 V2 可通行像元 | 严格坡度后 | 固定跨岛端点结果 |
|---|---:|---:|---|
| 15° / 微粗糙度 1 m | 239,072 | 235,903（−1.33%） | 不连通 |
| 15° / 微粗糙度 2 m | 340,007 | 335,848（−1.22%） | 不连通 |

原终点紧邻覆盖边界，在严格中心差分下被排除；按预设**最多两像元**的最近有效点规则，终点向条带内移动 20 m 后，两场景仍落在不同四邻域分量。故旧 20° 场景能够桥接的跨岛走廊，在这个 15° 参考约束下没有可报告的通路；不能把“原终点失效”单独当成不连通证据。见[连通性表](../outputs/formal_abc_20261203/route.C20m.v2_viper_reference/connectivity.csv)和[运行清单](../outputs/formal_abc_20261203/route.C20m.v2_viper_reference/run_manifest.json)。

## 3. A/B/C 与分辨率对陨石坑形态的影响

沿用 Week 6 的 SLDEM 来源坑目录中心和直径；在 C 有效条带中有 4 个坑中心，其中 1 个大坑只得到 2–3 条有效方位剖面，未达预设的 **至少 4/8 条**门槛。其余 3 个坑在 A/B/C × 4/20 m 六组中均有足够覆盖。A/B 原 DEM 双线性重采样到 C 的固定 4 m 格网，20 m 产品由对应 4 m DEM 做多数有效块平均。八个方位各按该尺度的像元间距取样；坑底取 `r≤0.25R` 的高程中位数，坑缘取 `0.75R–1.25R` 的 90 分位数，坑壁坡度取 `0.25R–R` 径向梯度角的 90 分位数，最后取有效方位中位数。完整[逐点剖面压缩表](../outputs/geometry/crater_morphology_abc_20261210/radial_profiles.csv.gz)与[坑形表](../outputs/geometry/crater_morphology_abc_20261210/morphology.csv)保留每个筛选结果。

| 目录行 / 直径 | B 4 m 深度 | C 4 m 深度 | B→C 的 `d/D` | C 4→20 m 坑壁坡度 p90 |
|---|---:|---:|---:|---:|
| 303 / 2.384 km | 145.74 m | 146.38 m | 0.0611→0.0614 | 12.26°→11.47° |
| 339 / 1.275 km | 156.55 m | 167.25 m | 0.1228→0.1312 | 23.54°→22.29° |
| 386 / 1.022 km | 53.40 m | 45.66 m | 0.0522→0.0447 | 7.68°→6.85° |

三坑的 A→B 4 m 深度差均在 **0.4 m 内**；固定目录坐标下 B→C 可达约 **+10.7/−7.7 m**。这组差异包含 LOLA 冻结配准后的**坑位相对固定采样圆移动**，不能直接归因于立体重建改变了坑的真实形状。对于这三个约 1–2.4 km 的坑，C 的 4→20 m 聚合使所列坑壁坡度 p90 降低约 **0.8–1.3°**；小坑、边缘不完整坑与细于 20 m 的坑缘结构仍需另行测量。坑目录直径并非本次 NAC 影像独立重标，因此这里的 `d/D` 是**固定目录定义下的产品敏感性**，不是地貌演化结论。

## 复现

```bash
conda activate lunarsafe
python scripts/compare_geometry_ahp_uncertainty.py --draws 500 --seed 20261210
python scripts/geometry_rover_v2.py --config configs/geometry_rover_v2_viper_reference.json
python scripts/compare_crater_morphology_abc.py
python -m pytest tests/test_geometry_safety_propagation.py tests/test_geometry_rover_route_audit.py tests/test_compare_crater_morphology_abc.py -q
```

各脚本在输出摘要或运行清单中记录输入与参数。原始 NAC、LOLA、完整 A/B/C DEM 留在本地数据目录；本报告引用的轻量表格与地图可随代码提交。
