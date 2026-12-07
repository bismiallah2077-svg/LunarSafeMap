# LunarSafeMap

面向月球候选着陆区的多源遥感地形安全性与科学价值评价（本科科研训练项目）。
研究对象为 Yang et al. (2026, *Nature Astronomy* 10, 644–654,
doi:10.1038/s41550-026-02790-0) 提出的 Rimae Bode 载人登月候选区
（353–359°E, 8–13°N）。英文版见 [README.md](README.md)。

## 核心科学问题

在不同空间分辨率、地形指标与权重设置下，月球候选着陆区的安全性评价结果是否稳定？
自动撞击坑识别能否提高安全区划分的客观性与可复现性？

三个假设：**H1 分辨率效应**（粗 DEM 高估安全区）、**H2 多源融合效应**
（联合评价优于单一坡度）、**H3 评价不确定性**（固定权重得到的最佳点可能不稳定）。

## 主要结论（第 1–9 周）

| 环节 | 结论 |
|---|---|
| 撞击坑识别 | 测试区像素 IoU 0.298 / F1 0.460，检测级 F1 0.488；≥5 km 的 8 个坑全部检出且零虚警 |
| 人工核查修正 | 随机抽样 40 个虚警 → **精度 0.451 修正为 0.726（0.644–0.807）**；40 个漏检 → **可探测召回 0.717（0.655–0.788）** |
| 适宜性模型 | 等权安全区 58.4 %；作者 AHP 权重（CR = 0.0157）70.7 %；最优候选点 (353.76°E, 11.08°N) 在所有参数化下一致 |
| 文献候选点核查 | 按 Yang et al. (2026) Extended Data Table 4 精确坐标重算，**LS4 在四种参数化下分位最高**（88.3–89.0 %），LS2 最低但仍为 64.4–69.9 %；四点中心均为 safe |
| 不确定性 | 安全区比例 5–95 % 区间 **0.38–0.93**，但排序稳健（最优站点每次抽样分位 ≥ 99） |
| 不确定性来源 | **阈值主导**（组间极差 0.15–0.18）≫ 权重 > 撞击坑目录（0.03） |
| 空间格局 | 仅 **26.1 %** 区域在任何参数下都安全，**35.2 %** 取决于参数 |

完整的科学讨论见 [docs/week9_discussion_CN.md](docs/week9_discussion_CN.md)。
2026-12-05 前生成的 `docs/LunarSafeMap_technical_report_v1.0.docx` 使用了 Fig. 5 读图近似坐标，
其中 LS1–LS4 的排名和 LS2 危险案例已失效；请以当前 CSV 和 Markdown 报告为准。

正式 A/B/C 几何误差传播见[实验报告](docs/formal_abc_safety_results_CN.md)；
已入库的最终 20 m 产品包括
[C 安全概率图](outputs/formal_abc_20261203/safety.P9e6PS/results/C/support_20m/prob_safe_core.tif)与
[潜在假安全分级图](outputs/formal_abc_20261203/safety.P9e6PS/results/C/support_20m/potential_false_safe_class.tif)。
图层含义、NoData 与验收摘要见报告。

从安全区到路径的保守筛查见[路径代价实验报告](docs/geometry_route_cost_results_CN.md)。
它在 C 分支 20 m 条带上对照确定性最短路、高置信走廊和软警戒通行，
并输出相对代价 GeoTIFF、月球 CRS 路线 GeoPackage 与逐路径风险长度。

## 仓库结构

```text
scripts/    数据处理、几何检核与安全传播脚本（完整索引见 docs/script_index.md）
docs/       方法、实验记录与复盘文档（中文为主）
configs/    研究区参数、论文候选点、AHP 判断矩阵
tests/      自测脚本（含索引完整性检查与几何传播小栅格测试）
outputs/    各周产物（CSV / GeoJSON / PNG；大栅格不进 Git，仅登记哈希）
data/       本地数据（原始与中间数据不入库）
```

## 快速开始

```bash
conda env create -f environment.yml          # 需要 GDAL 的地理空间环境（lunarsafe）
conda activate lunarsafe
bash scripts/run_all_tests.sh                # 运行全部自测

# 复现第 7–9 周的核心结果（不需要重新下载原始数据）
python scripts/week7_suitability.py --weights 0.5499,0.2098,0.2402 --tag ahp
python scripts/week7_compare_literature.py --tag ahp
python scripts/week8_montecarlo.py --n 200 --concentration 15 --tag k15
python scripts/week9_case_studies.py --tag k15
```

完整的复现入口（含 ISIS/ASP 立体测图与神经网络训练）见
[docs/reproduction.md](docs/reproduction.md)；工作流图见 [docs/workflow.md](docs/workflow.md)。

## 数据管理原则

大型行星数据（PDS 原始影像、ISIS cube、ASP 输出、模型权重）**不提交到 Git**；
仓库只记录数据来源、产品清单（含大小与 SHA-256）、处理脚本与参数。
溯源信息见 `data/metadata/data_manifest.csv` 与 `data/metadata/derived_products.csv`。

## 引用

引用方式见 [CITATION.cff](CITATION.cff)。代码采用 MIT 许可；第三方数据与软件遵循各自条款。

## 摄影测量几何与精度控制

[实验协议](docs/geometry_protocol_CN.md)提供原始相机与 BA 对照、LOLA 轨道隔离配准和独立检查的配置、命令和验收标准。
相机与 BA 真实裁剪影像结果见[实验记录](docs/geometry_camera_ba_results_CN.md)。
NAC–SLDEM 空间留区诊断见[留区实验记录](docs/geometry_sldem_spatial_holdout_results_CN.md)。
NAC–LOLA 轨道隔离外部检查、6 自由度/纯平移对照、覆盖损失拆分及坡度—坡向回归见[LOLA 留轨实验记录](docs/geometry_lola_orbit_holdout_results_CN.md)；跨条带完整 Orbit 交错留出及横滚敏感性检验见[交错留轨实验记录](docs/geometry_lola_interleaved_orbit_holdout_results_CN.md)。
LOLA 尾部误差的 DEM/陡坡物理归因见[上游物理归因记录](docs/geometry_lola_upstream_physical_attribution_CN.md)，12轨三折样本外检核和变换稳定性见[三折检核报告](docs/geometry_lola_three_fold_cv_results_CN.md)。
几何误差向固定安全模型的初步传播、180 m物理粗糙度窗口、20/60 m尺度对照、潜在 false-safe 和原生网格水平压力测试见[安全传播报告](docs/geometry_safety_propagation_CN.md)。当前分支明确命名为 `P_current_nac`；正式 A/B/C 必须等待同一 Rimae Bode 像对的原相机、BA 和 BA+LOLA DEM 齐备。届时 A/B/C 只做确定性分类转移，概率风险仅对完成系统误差校正的 C 分支报告。

```bash
python scripts/geometry_safety_propagation.py \
  --config configs/geometry_safety_propagation.json
```
