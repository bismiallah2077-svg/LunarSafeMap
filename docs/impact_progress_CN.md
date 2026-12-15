# 月球新生撞击坑与月壤扰动｜实验进度

研究问题是如何区分真实撞击扰动与拍摄条件造成的差异，再估计坑径、扰动范围及其与地形的关系。沿用 LunarSafeMap 的 C 地形、NAC 正射与相机记录。岩块滚落留作后续独立研究，安全评价和 AHP 不计入本项目进度。

## 里程碑

2026-12-14 启动时完成 1/7。02-A 后完成 2/7，03-B 后完成 **3/7**，阶段 03 子任务 **5/5**。04-D 后 **4/7**，05-C 完成同一案例的四期复核。05-E 后完成 **5/7**，阶段 05 完成 5/5。06-A 后仍为 5/7，阶段 06 完成 1/4。06-B 后 2/4，总计仍 5/7。06-D 后完成 6/7，阶段 06 为 4/4。07-D 后完成 7/7，阶段 07 为 4/4。按验收通过的阶段计数，各阶段工作量不同。每次实验结束更新本表，并在下方追加记录，保留失败及被替代的结果。

|阶段|研究任务|状态|验收证据|
|---|---|---|---|
|01|跨期几何与光照可比性|已完成|[南块留出检验](impact_pair_audit_CN.md)，含产品 ID、共域和冻结位移|
|02|地形光照校正与伪变化抑制|已完成|[02-A 同域对照](impact_light_CN.md)，含同日、跨期、留区残差、掩膜与位移检核|
|03|合成事件检测能力|已完成|[03-A 留区与 03-B 零背景](impact_injection_CN.md)，已量测边界，跨期未达 80%|
|04|真实新生坑复现|已完成|[外部坐标引导复现 1/1](impact_midas_CN.md)，非盲测|
|05|多事件扰动量测|已完成，2 例|[阶段 05 结论、两例同域量测及局限](impact_stage05_CN.md)|
|06|尺度关系建模|已完成，4/4，探索性|[指数、区间、事件留出与适用范围](impact_stage06_CN.md)|
|07|地貌过程归因|已完成，4/4|[竞争性解释、混杂与未决机制](impact_stage07_CN.md)|
|08|追加物理机制检验|完成 5/5|[模型、方向、地形及光度](impact_stage08_CN.md)|

## 首轮后补强

原七阶段 7/7，补强实验 6/6 已执行。[首轮完整总结](impact_baseline_CN.md) · [补强结论与剩余限制](impact_supplement_CN.md)。以新增检验更新解释，原七阶段记录保持不变。

## 实验日志

### 01-A · 2026-12-14 · 南块可比性 · 已完成

- 输入为五月 M1406988604LE、M1406995626LE 和七月 M1412863252LE。共同面积 6.93325 km²。共 89 窗，北部 40 估计、南部 35 检核、中间 14 隔离。
- 在仓库根目录 lunarsafe 环境运行 `python scripts/impact_pair_audit.py`。见[代码](../scripts/impact_pair_audit.py)、[汇总](../outputs/geometry/impact_pair_audit/summary.json)与[窗口表](../outputs/geometry/impact_pair_audit/tiles.csv)。
- 固定跨期列行位移为 −9、−31 px，留区纹理相关中位数由 −0.002 变为 −0.613，同日对照为 0.975。仅支持明暗反转诊断，未确认新生事件。
- 下一步仅用五月数据估计表面参数，七月作预测目标。禁止把跨期联合 SfS 反照率带回独立检验。没有真值时只报候选密度，不能把所有跨期异常都判为虚警。

## 记录要求

每个实验使用独立编号，记录日期、目的、状态、输入及版本、命令与参数、训练与检核划分、样本数及分母、指标、图表路径、失败原因或结论边界、下一步。重跑保留旧版并标注替代关系。每次汇报附七阶段进度、当前子任务完成数及结果链接。未经许可不下载新数据，不推送远程。

### 02-A · 2026-12-14 · 南块地形光照校正 · 已完成

- 项目完成 2/7。阶段 02 子任务 5/5，已完成输入与冻结分区核验、共同掩膜、四种预测、两组留区及位移检核、图表与测试归档。验收对象为残差对照，事件检出能力留给 03。
- 版本 v1/run01，基线 8b25d08，首版未替代 01。输入为 01 三景正射、正式 C 4 m 地形及三景 campt，见[报告与参数](impact_light_CN.md)和[版本清单](../outputs/geometry/impact_light_02A_v1/run01/summary.json)。只用五月左景估相对表面亮度，未读跨期联合 SfS。
- 在仓库根目录 lunarsafe 环境设置 `base=outputs/geometry/impact_light_02A_v1`，运行 `python scripts/impact_light.py --right $base/campt_right.pvl --out $base/run01`、`python scripts/impact_light_plot.py $base/run01`、`IMPACT_RUN=$base/run01 python -m pytest -q tests/test_impact_light.py`。7 项通过，保留[测试日志](../outputs/geometry/impact_light_02A_v1/run01/../test01.log)中的依赖弃用警告。新计算另立编号和目录。
- 同日 (0, 0)，跨期 (−9, −31) px。位移后共域 6,870,139 像元，256 m 局部射线、低入射余弦 0.10、质量筛选和 2 px 边界带后全块可用 6,845,546。北 40 窗 2,620,437 像元估增益，隔离 14 窗，南 35 窗 2,292,813 像元检核。各方法同掩膜。
- 南部跨期 MAE 依次为直接 0.010858、辐射 0.003848、无增益地形 0.003958、地形加增益 0.002547。加地形后相对辐射基线降低 33.80%，34/35 窗改善。保留第 33 窗增加 3.35% 及同日整体增加 6.23% 的反例。±2 px 扰动不改变两条有增益路径的排序。不能据此归因或确认、排除事件。
- [比较图](../outputs/geometry/impact_light_02A_v1/run01/comparison.png) · [残差图](../outputs/geometry/impact_light_02A_v1/run01/residuals.png) · [指标表](../outputs/geometry/impact_light_02A_v1/run01/metrics.csv) · [逐窗配对](../outputs/geometry/impact_light_02A_v1/run01/paired.csv) · [位移对照](../outputs/geometry/impact_light_02A_v1/run01/stress.csv) · [掩膜](../outputs/geometry/impact_light_02A_v1/run01/mask.tif) · [同日栅格](../outputs/geometry/impact_light_02A_v1/run01/same_day.tif) · [跨期栅格](../outputs/geometry/impact_light_02A_v1/run01/cross_date.tif)
- 下一步 03 先划定独立评估区、冻结注入和检测规则，保留两条有增益路径。未授权下载新数据，04 仍待授权。

### 03-A · 2026-12-14 · 真实背景合成检出 · 完成检验，跨期未达标

- 阶段 03 子任务 4/5，已完成独立划区、规则冻结、配对注入和背景及边界量测，待补充尺度响应诊断。原 01、02 版本保留。研究输入为 01 三景与 02-A v1/run01 的掩膜、北部增益、C 地形和相机记录。基线 8b25d08，见[方案与哈希](../outputs/geometry/impact_injection_03A_v1/run01/plan.json)。
- 仓库根目录 lunarsafe 环境设 `a=outputs/geometry/impact_injection_03A_v1/run01`。执行 `python scripts/impact_inject.py --out "$a"`、`IMPACT03="$a" python -m pytest -q tests/test_impact_inject.py` 和 `python scripts/impact_inject_plot.py "$a"`。[7 项测试通过](../outputs/geometry/impact_injection_03A_v1/run01/../test01.log)，保留依赖弃用警告。
- 北部 35 窗有效 2,105,801 px，按 50 峰/km² 分路径冻结阈值。原隔离带南北各留 96 px，另做 27 px 支持检查，测试 450,978 px。种子 20261214，105 个位置，14 空间块。两类背景 × 两路径 × 4、8、16、24 m × 亮暗各 5 档（5%、10%、20%、40%、60%），共 160 格。每格分母 105，原有峰不计功。详见[实验报告](impact_injection_CN.md)。
- 同日达到 80% 的最小已测档为 ±20%，背景误报代理两路径均为 93 峰（206.22/km²）。跨期最高为 24 m 暗化 60% 的 66/105（62.9%），无达标档。辐射与地形路径分别有 19 和 18 个未核实背景峰，不能相加或判定事件。保留 8、16 m 相比 4 m 检出较低的结果，下一步固定阈值做零背景诊断。
- [检出率图](../outputs/geometry/impact_injection_03A_v1/run01/recovery.png) · [逐格结果](../outputs/geometry/impact_injection_03A_v1/run01/recovery.csv) · [背景对照](../outputs/geometry/impact_injection_03A_v1/run01/background.csv) · [边界表](../outputs/geometry/impact_injection_03A_v1/run01/limits.csv) · [原始判定](../outputs/geometry/impact_injection_03A_v1/run01/trials.csv)

### 03-B · 2026-12-14 · 零背景尺度诊断 · 已完成

- 项目完成 3/7，阶段 03 子任务 5/5。完成能力量测，不代表现有检测器满足 80% 目标。03-B v1/run01 为事后诊断，未替代 03-A。基线 8b25d08，沿用 03-A 同一留区、105 个位置、160 格和北部冻结阈值，仅将背景对数残差置零，不重新拟合。
- lunarsafe 环境接用 03-A 的 a 目录，运行 `python scripts/impact_inject_clean.py --source "$a" --out outputs/geometry/impact_injection_03B_v1/run01`。见[输入版本](../outputs/geometry/impact_injection_03B_v1/run01/manifest.json)、[逐格对照表](../outputs/geometry/impact_injection_03B_v1/run01/diagnostic.csv)、[日志](../outputs/geometry/impact_injection_03B_v1/run01/../run01.log)及[03-A 图](../outputs/geometry/impact_injection_03A_v1/run01/recovery.png)。
- 跨期阈值下，暗化 60% 的 8、16 m 纯信号均为 0/105，最高响应 0.656、0.651，低于两条路径阈值。24 m 纯信号检出 90/105 与 101/105，真实背景降到 66/105 与 64/105。误差受检测尺度、明暗变换、阈值及背景影响。仅表征合成光学扰动，不能推断真实坑径或确认、排除撞击。
- 下一步 04 仍待数据授权。本地改进可先做分尺度标定，再另划留区验证，不用已查看的 03-A 隔离带宣称独立复验。未下载新数据，未推送远程。

### 04-A · 2026-12-14 · 公开事件选区 · 初筛完成

- 总进度 3/7，04 子任务 1/4（选区、数据与标注核验、前后配准及检测、独立复核）。原仓库 8b25d08，v1。仅人工查阅 LROC 目录说明、NASA/LROC 案例和论文，无影像下载或影像计算。未替代 01–03，未修改原产物。
- 定向核查 2 例，2/2 有前后单景和 5 m 撞击后 DTM。Python 复核日期次序、入射角差及约坑径/较粗采样间距。首选 MIDAS-20130911（1°、约 37 px），保留 MSFC-20130317（6°、约 13 px）。见[报告与官方前后图来源](impact_event_screen_CN.md)和[事件表](../outputs/geometry/impact_event_screen_04A_v1/events.csv)。
- 无训练、检核或本地检出结果。前景拼接存在跨期输入，不作单期真值。两处 DTM 均不能代表撞击前独立地形。下一步待数据授权后核验单景及独立标注，保留第二例作复核。

### 04-B1 · 2026-12-14 · MIDAS 两景下载和 ISIS 导入 · 完成

- 项目 3/7，04 仍为 1/4，04-B 中数据入库 2/2，独立标注待核验。用户已授权下载新影像。首选 MIDAS-20130911，v1，EDR M1119014742LE、M1149637354LE。第二例未下载。
- Python requests 从 LROC PDS 取单景，按标签核对产品、日期、记录长度并复读 SHA-256，合计 471,893,904 字节。ISIS 执行 `lronac2isis from=<EDR.IMG> to=<新文件.cub>`，两次退出码均 0。见[入库表、逐景命令和工具分工](impact_ingest_CN.md)及[CSV](../outputs/geometry/impact_ingest_04B1_v1/images.csv)。
- 本轮只验收文件，无训练或检核区，无检测结果。下一步处理两景相机与定标，核查独立标注。未更改 01–03 和 04-A 结果。

### 04-B2 · 2026-12-14 · MIDAS 相机初始化、辐射定标及公开坐标定位 · 完成

- 项目 3/7，阶段 04 完成 1/4。04-B 中 M1119014742LE 与 M1149637354LE 两景均已定标定位，独立标注仍待核验。04-B2 v1 只处理副本，04-B1 导入文件保留。
- 初次本地 spiceinit 缺轨道核，web=yes 服务报错。NASA 直连与早期镜像路径未通，USGS 整月大文件下载中止。最终从 NASA NAIF LRO SPICE 归档取得覆盖时段的 lrosc v01、lrolc v08/v06 及 lrorg v01，存放在 data/interim/impact/MIDAS-20130911/kernels。使用 primary_lrorg 文件和 lrosc v01，其他版本未参与。手动核质量标志均为 Unknown，未测绝对定位误差。
- ISIS 依次运行 `spiceinit from=副本 ck=lrosc extra=lrolc spk=primary_lrorg`、`lronaccal`、`campt type=ground latitude=-17.167 longitude=339.599`。实际命令及失败输出按产品号保存在 [v1 目录](../outputs/geometry/impact_camera_04B2_v1/)，后缀依次为 local、web、nasa、cal、cam。使用 ISIS 默认月球形状模型。无训练或检核划分。
- 公开位置在前后景（ISIS 1 基列、行）分别为 (2651.61, 5715.28)、(2618.81, 20954.21)。中心最近像元复读与 campt 差小于 0.00001。各 512×512 原始方向裁片均有 262144/262144 个有限且绝对值小于 1 的像元。入射角差 0.644°，太阳地面方位差 1.363°。见[几何表](../outputs/geometry/impact_camera_04B2_v1/geometry.csv)、[公开位置对照](../outputs/geometry/impact_camera_04B2_v1/location.png)。按景 1%–99.8% 拉伸，不用显示灰度作变化量。未正射、未精配准、未独立检出。下一步冻结独立参考标注和匹配容差，检查共域与几何残差。

### 04-B3、04-C、04-D · 2026-12-14 · MIDAS 已知事件复现完成

- 阶段 04 完成 4/4，项目 4/7。外部 LROC 坐标、100 m 容差及搜索规则投影前存档。原 04-B2 两景及 2011 LOLA，v1。lunarsafe 依次运行 `python scripts/impact_midas_map.py` 和 `python scripts/impact_midas_register.py`。112 窗对半划分，43 拟合，56 留出中位 0.48 m、P90 1.41 m。1200 m 内 45 m 变化峰距公开位置 46.65 m。已知案例命中 1/1，非独立盲检。[报告与参数](impact_midas_CN.md) · [留出表](../outputs/geometry/impact_midas_v1/ties.csv) · [局部图](../outputs/geometry/impact_midas_v1/detail.png)

### 05-A · 2026-12-14 · 2013 年 9 月单事件量测与复核完成

- 05 已量测 1 例，项目仍 4/7。沿用 04-D 输出。运行 `python scripts/impact_midas_measure.py`，v1 全幅有限值断言因空边失败，保留[失败记录](../outputs/geometry/impact_midas_v1/failure_v1.log)，v2 限定有效支持区后通过。运行 `python scripts/impact_midas_check.py` 核验计数和 9 组参数。
- 12 点拟合光学直径 30.23 m，600 m 范围坑外 1130252 px，3 m 平滑背景 P99 扣背景后 462251 m²。1100 m 内净面积 718540 m²，参数范围 0.482–1.112 km²。非物质边界，无深度推断。[结果图](../outputs/geometry/impact_midas_v1/result.png) · [剖面](../outputs/geometry/impact_midas_v1/radial.csv) · [面积表](../outputs/geometry/impact_midas_v1/sensitivity.csv) · [范围检验](../outputs/geometry/impact_midas_v1/extent.csv)。下一步按用户安排，未扩展其他场景。

### 05-B · 2026-12-14 · MIDAS 强度与覆盖 · 完成

- 项目 4/7，05 仍 1 例。05-B 完成 3/3（逐环强度、方向对比、背景复核）。基线 8b25d08，复用 05-A aligned、change、fit、radial，无新增训练区。lunarsafe 环境运行 `python scripts/impact_midas_intensity.py outputs/geometry/impact_midas_intensity_05B_v3` 后运行 `python scripts/impact_midas_background.py`。复跑须换新目录并同步第二脚本 out。
- [v1](../outputs/geometry/impact_midas_intensity_05B_v1/run.log) 的单精度距离使环带分母差 1–2 px，[v2](../outputs/geometry/impact_midas_intensity_05B_v2/run.log) 替换未命中，仍失败。v3 双精度 58/58 环带分母与超阈数均复核通过。保留旧源码和日志。
- 坑外至 600 m 共 1130252 px，平均强度 0.02205、P95 0.05093。西东均值比 1.53。24 组共同阈值检验与 8×3 组各向背景检验显示覆盖排序可反转，不据此判断成因。[图](../outputs/geometry/impact_midas_intensity_05B_v3/intensity.png) · [结果表](../outputs/geometry/impact_midas_intensity_05B_v3/areas.csv) · [分向背景](../outputs/geometry/impact_midas_intensity_05B_v3/sector_background.csv) · [报告](impact_intensity_CN.md)。后续用独立时相检验背景。

### 05-C · 2026-12-14 · 同坑四期对照 · 已完成

- 总进度 4/7，阶段 05 仍 1 例。本轮 4/4（选景、配准、同域强度、空间复核）。基线 8b25d08，v1/run01。48 条 CDRNAC4 记录中新增 M124707982RC、M1417641871LC 两期条带。早期 ODE 类别错误保留响应，2010 首段匹配失败保留。脚本按 [报告](impact_temporal_CN.md) 顺序在 lunarsafe 中运行，初次用 run01。
- 800 m 内留窗 41/43 个，P90 0.79/0.81 m。坑外至 600 m 西/东 141287/141271 px。3 m 平滑，650–760 m 参考环。前前、原跨期、新跨期、后后平均绝对变化西东比 0.90、1.57、1.72、1.51。后后有符号差为负，不能据绝对量判持续增亮。300–600 m 主跨期组合纹理相关 0.921，对照相关 −0.892，保留光照混杂。下一步可核查匹配照明和地形敏感性，不作入射方向推断。
- [图](../outputs/geometry/impact_midas_05C_v1/run01/metrics/comparison.png) · [方向](../outputs/geometry/impact_midas_05C_v1/run01/metrics/directions.csv) · [敏感性](../outputs/geometry/impact_midas_05C_v1/run01/metrics/checks.csv) · [空间复核](../outputs/geometry/impact_midas_05C_v1/run01/metrics/spatial.csv)

### 05-D · 2026-12-14 · MIDAS 地形与照明敏感性 · 完成

- 阶段 05 完成 4/5。8b25d08，impact_05DE_v1。lunarsafe 运行 `python scripts/impact_midas_terrain.py`。沿用 05-C 四期影像和 2014 年 SEPTIMPACT 撞击后地形。仅作 100–600 m 外围敏感性，不作独立前期预测。东西 137437/137450 px。两档平滑、6 个偏移、6 对时相，共 72 行，无训练。校正后四组跨期西东比始终大于 1，前前和后后随位置设置变化。[地形表](../outputs/geometry/impact_05DE_v1/terrain.csv) · [校正表](../outputs/geometry/impact_05DE_v1/correction.csv)。

### 05-E · 2026-12-14 · 3 月事件与双事件比较 · 完成

- 总进度 5/7，05 完成 5/5。v1，新增 2012-02-12、2013-07-28 光度产品及后景原生条带。依次运行 python scripts/impact_march_native.py、impact_compare_events.py、impact_compare_check.py（均在 scripts）。3 月高分主方向 3284 内点，镜像分支 23 内点弃用。未掩膜试探出现边缘假峰，正式剔除。光学直径 18.35/30.23 m。20–400 m 同域各 20024 像元，无训练，42 组外环比较 9 月均值更强，面积只有 21 组更大。两例不用于总体归因或幂律外推。下一步先扩充事件。
- [阶段结论](impact_stage05_CN.md) · [图](../outputs/geometry/impact_05DE_v1/summary.png) · [数据](../outputs/geometry/impact_05DE_v1/compare.csv) · [共同阈值](../outputs/geometry/impact_05DE_v1/fixed.csv) · [逐环](../outputs/geometry/impact_05DE_v1/radial.csv) · [方向](../outputs/geometry/impact_05DE_v1/sectors.csv)

### 06-A · 2026-12-14 · 目录初筛 v1 完成
- 5/7，阶段 06 分为 A 目录初筛、B 影像质检与配准、C 统一量测、D 尺度拟合与逐事件留出。完成 1/4。基于 [LROC 目录](https://data.lroc.im-ldi.com/lroc/view_rdr/SHAPEFILE_GLOBAL_NEW_CRATERS)，Speyerer 等 2016，doi:10.1038/nature19829。浏览器直取 ZIP 失败，WSL 下载成功，原件 data/raw/impact/06A/catalog.zip，来源与哈希见 [source](../outputs/geometry/impact_06A_v1/source.txt)。lunarsafe 运行 python scripts/impact_catalog_screen.py outputs/geometry/impact_06A_v1，重跑换新目录。
- 222 条，1.2–16 m，编号格式全通过，两例旧坐标各 ±0.1° 框均无重合。为减轻小坑分辨率影响暂缓 <5 m 的 156 条，保留 66 条。按 [5,8)、[8,12)、≥12 m 各随机取 5 条，种子 614，不看亮度结果。复核 15 条、30 个不同编号、PNG 完整。新增合格量测 0。分层队列不能估计发生率。
- 本轮拟定 B 主样本条件为前后原始采样均≤坑径/5，入射角差≤5°、太阳方位圆周差≤10°、发射角均≤20°，20–400 m 共同有效率≥95%，1100–1450 m 参考环≥50%，遮挡无效剔除，外围留出配准 P90≤1 m。缺字段待核，失败逐条保留。C 沿用 05-E 的 5 m 网格、σ=5 m、参考环 P99 净面积和平均绝对对数残差，另测共同阈值。目录坑径与拟合坑径分列，统一复测再合并。D 保留非正净面积记录，不能直接取对数。两例大坑单独检验杠杆效应。
- [分布图](../outputs/geometry/impact_06A_v1/bands.png) · [初筛表](../outputs/geometry/impact_06A_v1/audit.csv) · [首批队列](../outputs/geometry/impact_06A_v1/queue.csv)

### 06-B · 2026-12-14 · 首批影像配准初检 v1
- 项目 5/7，阶段 2/4。ODE CDRNAC4 按坑址查询，203、67 请求中断后扩大至 ±0.002° 补齐，按编号匹配。LROC 产品页太阳直射点算坑址球面方位，ODE 中心入射角、发射角和标称采样。15 对照明通过，55、203、47 采样不足。12 对共 24 景 PDS 定标裁片在 data/raw/impact/06B。部分请求超时后重试，重复写入由独占创建拦截。
- lunarsafe 依次 python scripts/impact_geometry_screen.py、impact_strip_fetch.py、impact_strip_valid.py、impact_strip_quality.py（各脚本在 scripts，均传 outputs/geometry/impact_06B_v1，复跑换目录，缓存对应原参数）。58 仿射试验 3.70 m、投影试验 3.53 m 均未通过，保留 registration 与 hregistration。正式 vregistration 以四角近似 1 m 网格，剔除非正及低于正值中位数 15% 的深暗区并收缩边缘，仅代理遮挡。500 m 外 SIFT 比率 0.72，400 m 棋盘空间分块，单应 RANSAC 2 px，拟合内点及检验点各≥20，检验匹配不按误差删点。逐表重算 P90 通过。
- 10 对 P90 超 1 m，其中 214、71 背景不足，221 主区不足。45、56 暂过，56 临界，59 以 1.040 m 未过。角点舍入、绝对坑心位置、地形遮挡和局部比例尚待复核。06-C 先定位坑心复核掩膜，未增加正式量测，不据此拟合。
- [图](../outputs/geometry/impact_06B_v1/quality.png) · [表](../outputs/geometry/impact_06B_v1/quality.csv)

### 06-B2 · 2026-12-15 · 局部配准对照
- 总计 5/7，阶段 2/4，12/12 对复算。v1 展平网格超出 OpenCV remap 尺寸限制，保留失败代码。v2 保持二维分块。lunarsafe 依次运行 python scripts/impact_strip_local_v2.py outputs/geometry/impact_06B_v1 和 python scripts/impact_local_check.py outputs/geometry/impact_06B_v1。v2 自动续算，独立重跑另设 dest。
- 逐点复核原分组与误差。用训练块中全局残差小于 12 m 的点估计逆位移，25 m 节点、225 m 高斯平滑，4 次稳健加权。留出点不剔除。12 对 P90 均下降，中位 2.417→0.798 m。8 对误差达标，214、71 背景不足，45、56、59、61、68、215 暂过。已复算误差与门槛。500–800 m 留出不能证明 500 m 内插值精度，未做 ASP 正射与独立坑心验证，不能直接纳入拟合。
- [图](../outputs/geometry/impact_06B_local_v2/comparison.png) · [逐对结果](../outputs/geometry/impact_06B_local_v2/compare.csv)

### 06-C · 2026-12-15 · 首批光学初测 v1
- 总计 5/7，阶段 2/4。复核 6/6，初测 5/6。lunarsafe 环境运行 python scripts/impact_center_review.py outputs/geometry/impact_06B_v1，随后依次运行 scripts 下 impact_review59.py、impact_candidate_measure.py、impact_candidate_shift.py。复跑更换各脚本输出路径。沿用 B2 模型，目录点 400 m 内取 15 m 窗变化峰，人工对照前后坑形定点，非盲测。59 初峰疑似旧地貌，扩至 ±650 m 方框、19 m 窗仍未定位，保留 wide.png，未记零。
- 主区 20–400 m 各完整，背景 1100–1450 m 各自有效方位覆盖 58.6–96.4%。预平滑 1.5 m，5 m 网格及 5 m 高斯平滑，背景中位校正与绝对值 P99，净面积扣背景。25 组中心复核，四向 5 m 偏移最大相对变化强度 0.91%、面积 1.83%（四舍五入）。不检验配准误差。各景背景方位不同，尚需统一掩膜、复测坑径和坑内配准核验，暂缓与 05 合并建模。
- [图](../outputs/geometry/impact_06C_v1/centers.png) · [初测](../outputs/geometry/impact_06C_v1/measure.csv) · [敏感性](../outputs/geometry/impact_06C_v1/sensitivity.csv)

### 06-C 尺度窗口与理论对照 · 2026-12-15 · v1
- 总计 5/7，阶段 2/4，五例两窗口两背景 20/20。lunarsafe 运行 python scripts/impact_scale_control.py，重跑另设 dest。原始均值复算通过。逐景背景下强度与坑径秩相关 0.90→0.70。共同背景仅 25.9%，未过门槛，保留为敏感性检验。暂不合并旧两例或推断成因。
- [理论与设计](impact_theory_CN.md) · [图](../outputs/geometry/impact_06C_scale_v1/compare.png) · [表](../outputs/geometry/impact_06C_scale_v1/compare.csv)

### 06-C 径向亮暗分离 · 2026-12-15 · v1
- 总计 5/7，06 为 2/4。lunarsafe 运行 python scripts/impact_radial_split.py，复跑换 dest。5 例×9 环=45/45。亮、暗贡献为正、负对数变化的绝对值总和各除以全环像元数，合计等于强度。按像元加权复核 4–13D 与上版一致。主背景 1100–1450 m，另测 850–1200 m，各用原中心及四向偏移 5 m（只移动分析环，背景固定），含主设置共 450 行。
- 215、45、61、56 在 4–7、7–10、10–13D 宽环带依次减弱，各细环均暗化占优。68 中段增强，4–5D 暗化、5–13D 亮化占优，十组设置同向。十组非独立样本，不能确定物理分界。未统一相对分辨率、未排除局部配准和光照影响。后续按方位分解 68 并对照斜坡及太阳方向。
- [曲线](../outputs/geometry/impact_06C_radial_v1/profiles.png) · [主表](../outputs/geometry/impact_06C_radial_v1/rings.csv) · [复核](../outputs/geometry/impact_06C_radial_v1/checks.csv)

### 06-C 收尾 · 2026-12-15 · v1
- 3/4。五例目录直径主组，七例混合直径敏感性组。59 未定位保留。68 号 108 格，8–9D 南至西方向集中，需排查太阳方位。见[方向表](../outputs/geometry/impact_06_final_v1/sectors.csv)。

### 06-D · 2026-12-15 · v1
- 项目 6/7，阶段 4/4。6 个幂律模型，36 次逐事件预测经独立回算通过。仅固定窗强度预测优于训练几何均值，面积和相对窗结果保留。见[报告](impact_stage06_CN.md)、[图](../outputs/geometry/impact_06_final_v1/models.png)、[表](../outputs/geometry/impact_06_final_v1/loo.csv)。

### 07-A · 2026-12-15 · 地形匹配 v1
- 6/7，1/4。72 行基线复核一致。四组跨期匹配后西强，支持区域仅 9.4–18.1%。[表](../outputs/geometry/impact_07_v1/terrain.csv)
### 07-B · 2026-12-15 · 同景外围对照 v1
- 6/7，2/4。68 号两档平滑均强于 36 个外围中心，太阳方向重叠。异向前景角度不匹配。[表](../outputs/geometry/impact_07_v1/controls.csv)
### 07-C · 2026-12-15 · 平滑控制 v1
- 6/7，3/4。五例两档平滑，最大相对变动约 3.05%。[图](../outputs/geometry/impact_07_v1/summary.png)
### 07-D · 2026-12-15 · 同日与多相位 v1
- 7/7，4/4。21 景中 11 景覆盖未达九成，保留切片和记录。10 景中 1 景选区，9 景检验。同日反差不同，相位单调关系不稳。复现命令和边界见[报告](impact_stage07_CN.md) · [图](../outputs/geometry/impact_07_v1/phase.png) · [数据](../outputs/geometry/impact_07_v1/march.csv)。

### 补强 A · 2026-12-15 · 1/6 目录扩样
- 7/7。51 条筛查，37 对完成配准，11 对通过外围质检。87 号 ODE 中断、超时，改产品页排除。条带下载失败重试。62 扩搜定位后背景不足，59 仍未可靠定位，162 与 45 共用前景。九例留作外测。[表](../outputs/geometry/impact_strengthen_v1/screen.csv)
### 补强 B · 2026-12-15 · 2/6 坑心邻域
- 16 组纹理复核及重新屏蔽，原五例四例存在训练区进入量测区。保留原值与更正值。[表](../outputs/geometry/impact_strengthen_v1/events.csv)
### 补强 C · 2026-12-15 · 3/6 样本外预测
- 九例与严格六例强度模型优势不一致。[评分](../outputs/geometry/impact_strengthen_v1/scores.csv)
### 补强 D · 2026-12-15 · 4/6 背景
- 14 例 × 7 设置，远环无全体共同有效像元，近环仅作敏感性。[表](../outputs/geometry/impact_strengthen_v1/robustness.csv)
### 补强 E · 2026-12-15 · 5/6 ASP
- 同 56 窗 52 窗改善，使用撞击后地形，限制见报告。[图](../outputs/geometry/impact_strengthen_v1/validation.png)
### 补强 F · 2026-12-15 · 6/6 径向选峰
- 13/14 负斜率，新增九例近远差均超过各自外围选峰最大值。[径向](../outputs/geometry/impact_strengthen_v1/radial.png) · [对照](../outputs/geometry/impact_strengthen_v1/wide_placebo.png)

### 08-A 至 08-E · 2026-12-15 · 收尾 v1
- 首轮 7/7，补强 6/6，新增 08 完成 5/5。A 区域下坡夹角 105.5°，B 主配准 14/14 暗化背太阳、重配准 13/14，9 月事件为不同表现。C 月海内 3 例、外 11 例。D 378 条形状预测评分，经验幂律误差 1.467 倍。E 同日直接差分 25/25 为正。保留物理参数未决项。新图使用英文。
- [报告](impact_stage08_CN.md) · [模型图](../outputs/geometry/impact_08_v1/mechanisms.png) · [方向](../outputs/geometry/impact_08_v1/direction.png) · [评分](../outputs/geometry/impact_08_v1/scores.csv)
