# LunarSafeMap 正式 A/B/C 摄影测量几何链设计

## 1. 目标与结论边界

本阶段建立同一 Rimae Bode LROC NAC 像对的完整可审计链：

`原始相机 A → 自由网 BA 分支 B → LOLA 冻结配准分支 C → 公共网格 → 确定性安全转移 → C 概率风险`

唯一正式影像对为 `M1406988604LE` 与 `M1406995626LE`。A、B 必须从同一套未投影、已完成 SPICE 初始化和辐射校正的 ISIS cube 重建。旧 `outputs/week4/nac_dem.tif` 不得充当 A，也不得参与正式精度评价；旧 ASP 日志已警告 map-projected 输入缺少反投影 DEM，且原点云和视差中间件已经缺失。

正式报告区分四种科学量：

- `A→B`：包含自由网弱基准漂移的原始 BA 变化；
- `B→C`：LOLA 冻结刚体配准造成的变化；
- `A→C`：未校正产品到完整校正产品的端到端变化；
- `A_aligned→C`：A、C 统一到 LOLA 基准后的 BA 内部几何效应诊断，不表述为严格的纯因果 BA 贡献。

概率风险只对 C 生成。A、B 不用各自残差拟合零均值随机场，避免把系统偏移和倾斜转换为高频地形噪声。

## 2. 软件、坐标与不可变参数

- ASP `3.7.0`，Build ID `3d1953916`，构建日期 `2026-06-09`；
- ISIS `10.0.0`；GDAL `3.12.2`；
- 月球球半径 `R0 = 1737400 m`；
- A、B 共用同一 stereo 算法、子像素模式、过滤参数、输出投影、像元原点、格网范围和点云格网化参数；
- B 相对 A 的相机处理差异只能来自同一 `bundle_adjust` 输出前缀；
- 所有正式输出写入新的时间标识目录，不覆盖旧 `week4`、初步传播或既有 LOLA 三折结果；
- 大型原始、中间和结果栅格不提交 Git，命令、配置、摘要、来源及 SHA-256 进入实验清单。

## 3. 无外部数据的 mapprojection seed

旧 DEM 不作为 seed。固定 seed 按以下顺序生成：

1. 先用 ISIS `getkey` 读取原始 cube 的 `Core/Dimensions/Samples`，再用 ISIS `reduce` 创建降采样副本；禁止用 GDAL 或 Python 数组缩放 `.cub`，以确保 `AlphaCube` 与线阵相机模型同步更新。首选 16 倍，但若降采样后宽度小于 400 px，则自动改为 8 倍。两景本次实测均为 5064 samples，故正式因子冻结为 **8 倍**，输出宽度约 633 px；
2. 对降采样 cube 执行无 BA 的粗立体，保留粗视差、过滤结果、点云和日志；
3. 在视差/点云域先执行稳健异常剔除，禁止直接对高程尖峰做均值或高斯平滑；
4. 粗 DEM 重采样到 200–500 m 物理格网；
5. 对内部空洞插值，并向两景共同有效足迹外平滑外推；seed 有效范围必须在所有方向覆盖正式 mapproject 目标范围及预注册缓冲区；
6. 异常剔除和外推完成后才执行低通平滑，生成唯一的 `mapprojection_seed.tif`。

seed 不使用 SLDEM、LOLA 或其他外部高程控制。常数高程参考球只用于小范围运行时与视差搜索诊断，不得替代正式粗立体 seed。

seed 验收条件：

- 无 NoData；
- 对偏离 500 m 物理窗口局部中位数超过 50 m 的候选尖峰，只有同时得到视差连续性和低交会误差支持时才保留为真实地形；其余必须在平滑前剔除并记录清洗掩膜；
- 覆盖正式目标格网及缓冲区；
- 保存粗立体输入、清洗前后 DEM、清洗掩膜、外推掩膜、命令、日志和哈希；
- 不把 seed 的高程误差或覆盖率作为 A/B/C 精度结果。

## 4. BA 与 A/B 同源立体

### 4.1 Bundle adjustment

`bundle_adjust` 输入原始未投影校正 cube。若用 seed mapprojected 影像辅助同名点提取，必须使用原生 `--mapprojected-data`，使像点通过同一 seed DEM 反投影回原始 ISIS 相机模型后参与优化。

正式自由网 B 使用预注册的标准 BA 配置。不得根据安全图、LOLA 检查残差或 A/B/C 转移结果事后挑选 BA 参数。输出至少保留：

- `.adjust` 文件和匹配文件；
- `initial/final_residuals_pointmap.csv`；
- `camera_offsets.txt` 与相机变化报告；
- 初末逐相机重投影统计、同名点数和空间分布；
- 完整 ASP 日志、版本和命令。

若两景相机中心的平均水平变化超过 10 m，或 A/B DEM 冻结刚体诊断的水平平移超过 5 m，另运行 `--camera-position-uncertainty 10,10` 的敏感性 BA 分支。该分支只用于解释 gauge drift，不得在看到 LOLA 或安全结果后替换正式 B。

### 4.2 Mapproject 与 stereo

A、B 分别执行 mapproject：

- 相同 `mapprojection_seed.tif`；
- 相同 `--t_srs`、`--tr`、目标范围、格网原点和缓冲区；
- A 使用原始相机；
- B 额外使用正式 BA 的 `--bundle-adjust-prefix`。

`parallel_stereo` 必须：

- 显式设置 `--alignment-method none`；
- 依次传入 mapprojected 左/右影像、原始左/右 cube、输出前缀和同一 seed DEM；
- B 同时传入与 mapproject 完全相同的 `--bundle-adjust-prefix`；
- A、B 使用相同 `asp_mgm`、`subpixel-mode 9`、进程数、线程数、相关和过滤参数。
- 显式关闭已废弃的立体视差填洞选项 `enable-fill-holes`；正式视差产品不做 inpainting，DEM 阶段也不启用 `point2dem --dem-hole-fill-len`。若未来开展填洞敏感性实验，必须使用新输出目录，并把填补像元与正式有效匹配像元分开统计。

`point2dem` 使用固定投影、固定像元间距、固定范围和显式误差输出。A、B 必须完整保留：

- `D.tif`、`RD.tif`、`F.tif`、`GoodPixelMap.tif`；
- `lMask.tif`、`rMask.tif`；
- `PC.tif`、`PC-center.txt`；
- `DEM.tif`、`IntersectionErr.tif`；
- 全阶段日志、状态文件和配置快照。

## 5. 自由网基准漂移审计

在 LOLA 配准和安全成图前完成以下只读诊断：

- 两景相机中心与姿态的共同变化、相对变化；
- 初末重投影 RMSE、NMAD、p95 和样本量；
- A、B 点云/DEM 的冻结刚体差异；
- A、B 交会误差分布和有效覆盖；
- A、B 地形差的东西向、南北向和坡度分层结构。

LOLA 初始偏移可以用于披露 B 的绝对位置，但不得用于回调 BA 参数或选择正式 B。报告明确说明 `A→B` 同时包含相机相对几何修正和自由网基准漂移。

## 6. 粗差审计与防泄漏

### 6.1 规则冻结

粗差判定函数在查看 A/B/C 安全图和新 LOLA 检查残差前冻结。A、B 使用同一函数、固定常数和形态学规则，但各自计算分支内稳健统计量。输入只允许来自上游立体质量产品：

- `F.tif` 的局部视差稳健异常；
- `GoodPixelMap.tif` 与 `RD.tif` 的未匹配、过滤损失或孤立匹配块；
- `PC.tif` 第 4 波段的逐像元射线交会误差；
- PC/DEM 局部突变只作辅助证据，不能单独把真实陡坡判为粗差。

三项投票证据必须全部在 `parallel_stereo` 的左影像原生/对齐网格上计算：`F.tif`、`RD.tif`、`GoodPixelMap.tif` 与 `PC.tif` 第 4 波段逐像元对应。`point2dem --errorimage` 生成的 `IntersectionErr.tif` 是第 4 波段在 DEM 网格上的格网化结果，只保留作审计和可视化，禁止与原生网格产品直接逐像元投票。

同一判定函数分别应用于 A、B，但连续指标的稳健基线必须在**各分支自身包络内独立计算**，禁止合并 A/B 分布。视差异常使用分支自身的 200 m 物理窗口局部稳健偏离及全域 6 NMAD 门槛；射线交会误差阈值为 `err > max(10 m, median_branch + 6 × NMAD_branch)`。这使 A 可适应其约 8 m 的全局射线间隙，同时 B 仍保持 10 m 的粗差灵敏度，避免双峰分布把阈值抬升至 30–60 m。

正式链路关闭 `enable-fill-holes`，因此不得把红色 `GoodPixelMap` 像元称为“已填补像元”。第三项证据定义为内部未匹配/过滤损失：`RD.tif` 无效且其对应的左影像/F 处理域有效；`GoodPixelMap` 只用于交叉核对该语义和识别面积小于 400 m²的孤立有效匹配块。若另行启用填洞敏感性实验，填补像元才定义为 `(F.tif 第 3 通道有效) AND (GoodPixelMap 为红色)`，并须在 manifest 中记录开关。

正式粗差候选必须至少得到两个指标支持；在左影像原生网格上按实际像元分辨率换算并执行 10 m 半径闭运算，删除面积小于 100 m²的区域，再以最近邻方式一次性映射到对应 DEM 网格。所有分支阈值统计量、邻域尺寸、连通规则、原生到 DEM 的变换和形态学操作写入配置及 manifest。此前 Orbit 1237 的 9 个已确认异常点和 3 个未决点只在规则冻结后用于审计召回情况，禁止用于选阈值、扩边界或删轨。

### 6.2 分支掩膜

- A、B 分别输出自己的粗差掩膜；
- C 掩膜只能由 B 掩膜通过最终冻结刚体变换以最近邻方式映射生成；
- 禁止根据 C 的 LOLA 检查残差反推或修改 C 掩膜；
- 汇总分别报告 A、B、C、A∩B、A∪B 和 A∪B∪C 的像元数、面积及各自有效包络占比。

正式统计采用双域：

1. 主结果：A/B/C 公共有效域扣除三分支粗差掩膜并集；
2. 诊断结果：完整公共有效域，不扣粗差，用于观察 BA 是否修复局部异常。

## 7. B 三折完整 Orbit 留出与 C

B 使用与当前实验相同的 12 条 LOLA RDR Orbit 宇宙，执行三折 8 训/4 测完整 Orbit 留出。禁止按点随机划分。每条轨道恰好作为检查轨一次。

每折只用控制 Orbit 估计刚体变换，冻结后应用到完整 B DEM，再在检查 Orbit 上计算原始高程残差。输出：

- NED 平移和局部 Roll/Pitch/Yaw；
- 参数跨折极差；
- 逐轨样本外偏差—经度全谱；
- 总体与逐轨 RMSE、NMAD、p95；
- 坡度分层误差；
- 包络外、包络内 NoData 和有效检查点数；
- 变换、日志、逐点样本及轨道/产品来源。

OOF 误差模型同时记录：

- `NMAD_within`：逐轨去中位数后的主体 NMAD；
- `NMAD_total_oof`；
- nugget、partial sill、total sill、`sqrt(total_sill)`；
- 相关长度、最小滞后距、滞后箱数量和拟合 RMSE。

主随机场按 `NMAD_within` 定标。总 OOF NMAD 只作为明确标注的保守压力测试。轨间常数偏差只作外部精度诊断，不转换成坡度/粗糙度噪声。nugget 先作为诊断量保存；除非能独立归因于 DEM 空间误差，否则不作为逐像元白噪声注入。

三折模型冻结后，用全部 12 条控制 Orbit 对 B 估计最终生产变换。冻结变换只应用一次，生成 C。三折 OOF 指标仍是 C 的独立性能估计；全轨拟合残差不是独立检查。

另外用相同全轨冻结协议将 A 配准到 LOLA，生成 `A_aligned`，仅用于统一外部基准后的 BA 净效应诊断。

## 8. 公共网格与正式安全传播

A、B、C 和 `A_aligned` 重投影到显式统一的月球投影、像元原点和范围。输出 20 m 主尺度与约 60 m 敏感性尺度。每个分支分别记录：

- 自身逐行条带包络；
- 包络外空白；
- 包络内 NoData/固定层缺失/180 m 核窗口侵蚀；
- 粗差面积；
- 公共有效交集和质量控制公共域。

A、B 只生成确定性安全分数和类别。C 以 `preliminary=false` 运行正式概率传播，使用 B 的新 OOF 参数，输出：

- `P_safe_core`；
- 四级潜在 false-safe；
- 已更新的低/中水平位移压力场景；
- 由新三折 Yaw 极差换算的条带端部上界场景；
- 从 B 映射得到的正式 `known_gross_error_mask`；
- 覆盖、粗差、陡坡和水平敏感性产品。

比较器在主域和诊断域分别输出：

- A→B、B→C、A→C 确定性分类转移矩阵；
- `A_aligned→C` 辅助诊断；
- 安全/警戒/危险面积；
- 各分支自身覆盖率、粗差率和公共域面积；
- 候选着陆点 5 km 窗口内的确定性类别比例变化；
- C 的概率均值、p05 和潜在 false-safe 比例。

## 9. 配置、运行状态与失败策略

每一步先生成只读 plan，再显式执行。输出目录必须全新。命令、软件版本、配置、输入输出哈希和运行时间进入 manifest。

以下情况必须停止，不能静默降级：

- ASP/ISIS 版本与预注册版本不一致；
- seed 有空洞、残余尖峰或范围不足；
- mapproject A/B 网格不一致；
- B 的 mapproject 或 stereo 未读取同一 BA 前缀；
- A/B 任何必需中间质量产品缺失；
- 粗差阈值在查看 LOLA 或安全结果后发生变化；
- 三折 Orbit 集合重叠、缺失或未实现每轨一次样本外检查；
- C 变换在检查集或安全结果上再次优化；
- 公共网格 CRS、仿射、形状、尺度或有效域不一致。

长任务允许恢复 ASP 已完成的 tile，但恢复必须使用相同配置和前缀；任何参数变化必须使用新输出目录。

## 10. 验收标准

1. A/B 输入影像、seed、ASP 参数、输出格网一致，差异仅为 B 读取正式 BA 调整量。
2. BA 报告保留相机偏移、初末重投影和同名点空间证据；自由网漂移被量化和披露。
3. A/B 的 PC、视差、过滤、掩膜和交会误差产品完整且有哈希；自动检查 seed 使用 ISIS `reduce`，且本像对因 16 倍宽度不足 400 px 而选择 8 倍。
4. 粗差规则在 LOLA/安全结果前冻结；A/B 不共享稳健分布统计，投票只在原生左影像网格完成；C 掩膜可由 B 掩膜和冻结变换完全复现。
5. B 三折实现 12 条 Orbit 100% 样本外覆盖，8训/4测且轨道号不泄漏。
6. manifest 同时包含 `NMAD_within`、总 OOF NMAD、nugget、sill、相关长度和拟合诊断。
7. C 只由 B 加一次冻结全轨变换生成；A_aligned 使用同一协议但不进入主产品链。
8. A/B/C 公共网格通过 CRS、仿射、形状、像元原点和有效域检查。
9. 主域与诊断域的转移矩阵分别输出，主域明确扣除粗差并集。
10. C 概率图通过预注册批次收敛门槛；A/B 不生成伪概率图。
11. 单元测试、合成栅格测试、命令 plan 测试、全仓测试、语法检查、manifest 哈希和 `git diff --check` 全部通过。

## 11. 官方方法依据

- ASP Bundle adjustment: <https://stereopipeline.readthedocs.io/en/stable/tools/bundle_adjust.html>
- ASP mapproject: <https://stereopipeline.readthedocs.io/en/stable/tools/mapproject.html>
- ASP mapprojected stereo: <https://stereopipeline.readthedocs.io/en/stable/next_steps.html>
- ASP output files: <https://stereopipeline.readthedocs.io/en/stable/outputfiles.html>
- ASP pc_align: <https://stereopipeline.readthedocs.io/en/stable/tools/pc_align.html>
