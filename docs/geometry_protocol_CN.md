# LunarSafeMap 摄影测量几何与精度控制

## 起点与能力审计

基线为 ceb7bde，起始工作树干净。沿用原有 WSL 工作树和数据。

| 能力 | 仓库证据 | 状态 |
|---|---|---|
| ISIS、原始相机与立体 DEM | scripts/preprocess_isis.sh、scripts/run_lronac_quick_example.sh、docs/lronac_quick_notes.md | 已有 ISIS/CSM 输入和实例，已有交会误差图流程 |
| 同名点、BA 与对照 | scripts/stereo_check.py 和 stereo 脚本已有影像对与稠密匹配流程 | 原流程缺少显式 bundle_adjust 和原始/调整对照 |
| 参考地形与配准 | scripts/coregister_nac_sldem.py、outputs/week4/nac_vs_sldem_coregistration.csv、docs/reproduction.md | 有栅格偏移分析，原流程把 pc_align 列为后续 |
| 精度检核 | scripts/compare_dem.py、scripts/week11_h1_nac_vs_sldem.py | 有 DEM 差值和协变量分析，缺少分离控制的独立水平检查 |
| 地形、安全与传播 | scripts/week5_slope_safety_analysis.py、scripts/week6_train_unet.py、scripts/week7_suitability.py、scripts/week8_montecarlo.py | 有坡度跨阈值、陨坑识别、适宜性和参数不确定性；尚未接入独立检核得到的空间相关 DEM 误差 |

## 相机模型与 BA 对照

在 Linux 仓库根目录执行。启用 ASP 3.7.0 环境运行 ASP；汇总需要 rasterio（可用 lunarsafe 环境）。

    python scripts/geometry_experiment.py camera-ba configs/geometry_camera_ba.json outputs/geometry/camera_ba_RUN
    python scripts/geometry_experiment.py camera-ba configs/geometry_camera_ba.json outputs/geometry/camera_ba_RUN --execute
    python scripts/geometry_experiment.py score-camera-ba configs/geometry_camera_ba.json outputs/geometry/camera_ba_RUN > outputs/geometry/camera_ba_RUN/metrics.csv

首次命令只打印参数。执行时输出目录必须全新，保留 plan.json、ASP 版本、原始报告和日志。当前配置复用仓库示例影像和相机，固定 stereo 窗口、算法、子像素模式和目标像元尺寸。

同名点在两景影像中的像坐标定义两条视线。BA 同时估计相机调整量和地面点，使投影回影像后的残差变小。最小化的是受稳健损失约束的像空间误差。用 ASP pointmap 分别报告初末每个地面同名点的平均像素残差及样本量，保留 ASP 原始逐相机统计和收敛角文件。两次报告的有效样本可能不同，RMSE 是点均值的 RMSE。交会间隙描述两束视线的几何一致性，格网产品还受采样、插值与覆盖影响。比较分支时共同检查有效数、足迹及交集；表中各分支使用各自有效域。像空间改善与地面绝对精度需要分别验证。

验收需要两个分支均产出点云和交会误差图，BA 有非零观测且收敛记录可读，指标表有四行。额外审阅相机逐景观测数量和残差、匹配分布、收敛角以及有效覆盖。记录实际结果，改善幅度由实验决定。

## 三组实验的数据链边界

| 实验 | 影像或 DEM | 控制/参考 | 可回答的问题 | 与其他实验的关系 |
|---|---|---|---|---|
| 相机与 BA 快速对照 | ASP 示例 M181058717LE / M181073012LE 裁剪影像 | 同名点，无外部高程控制 | BA 是否改善像空间闭合和视线交会 | 使用不同影像对，不是 Rimae Bode 成图 DEM 的上游步骤 |
| NAC–SLDEM 空间留区 | `outputs/week4/nac_dem.tif`，由 M1406988604LE / M1406995626LE 生成 | 西侧 SLDEM 控制，东侧 SLDEM 检查 | 长波配准能否外推到未拟合区域 | SLDEM 含早期 LOLA，属于耦合参考诊断 |
| NAC–LOLA 轨道留出 | 同一 `outputs/week4/nac_dem.tif` | 西侧 Orbit A 控制，东侧 Orbit B 检查 | 冻结变换后的轨道留出外部高程误差 | 与 SLDEM 实验共享 NAC DEM，但不使用 SLDEM 变换 |

`outputs/week4/nac_dem.tif` 的生成脚本没有运行 `bundle_adjust`。因此相机 BA 数字、SLDEM 留区数字和 LOLA 检核数字必须分别报告，不能写成一条从 BA 后 DEM 连续传递到外检的误差收敛链。要建立完整链条，需要对 M1406988604LE / M1406995626LE 重跑原始相机和 BA 两个整幅分支，再分别执行同一 LOLA 轨道留出协议。

## LOLA 轨道隔离与独立检核

数据下载、字段映射和留轨规则见 [LOLA 数据获取与归档](lola_data_acquisition_CN.md)。
真实 Rimae Bode 主实验见 [LOLA 留轨实验记录](geometry_lola_orbit_holdout_results_CN.md)，跨条带控制敏感性对照见[交错留轨实验记录](geometry_lola_interleaved_orbit_holdout_results_CN.md)。

SLDEM2015 由 SELENE TC 立体地形与早期 LOLA 数据联合平差生成，且与米级 NAC DEM 存在约 30 倍分辨率差。SLDEM 空间留区只用于检查长波一致性、网格平滑和代表性误差，不作为绝对精度主实验。

空间留区诊断的复现命令为：

    python scripts/prepare_sldem_spatial_holdout.py configs/geometry_sldem_spatial_holdout.json
    python scripts/geometry_experiment.py sldem-spatial-holdout configs/geometry_sldem_spatial_holdout.json outputs/geometry/sldem_spatial_holdout_RUN --execute
    python scripts/score_sldem_spatial_holdout.py configs/geometry_sldem_spatial_holdout.json outputs/geometry/sldem_spatial_holdout_RUN

绝对精度主实验按轨道号隔离。控制轨道组 A 只用于估计刚体变换，检查轨道组 B 在空间和轨道上均不参与控制。严禁按点随机拆分，否则同一轨道的系统误差会同时进入控制和检查。

    python scripts/normalize_ode_lola_rdr.py configs/geometry_lola_orbit_holdout.json
    python scripts/prepare_lola_orbit_holdout.py configs/geometry_lola_orbit_holdout.json
    python scripts/geometry_experiment.py lola-orbit-holdout configs/geometry_lola_orbit_holdout.json outputs/geometry/lola_orbit_holdout_RUN
    python scripts/geometry_experiment.py lola-orbit-holdout configs/geometry_lola_orbit_holdout.json outputs/geometry/lola_orbit_holdout_RUN --execute
    python scripts/sample_lola_check_points.py configs/geometry_lola_orbit_holdout.json outputs/geometry/lola_orbit_holdout_RUN
    python scripts/analyze_lola_holdout.py configs/geometry_lola_orbit_holdout.json outputs/geometry/lola_orbit_holdout_RUN

纯平移约束对照使用相同的控制和检查轨道：

    python scripts/geometry_experiment.py lola-orbit-holdout configs/geometry_lola_orbit_holdout_translation_only.json outputs/geometry/lola_orbit_holdout_translation_only_RUN --execute
    python scripts/sample_lola_check_points.py configs/geometry_lola_orbit_holdout_translation_only.json outputs/geometry/lola_orbit_holdout_translation_only_RUN
    python scripts/analyze_lola_holdout.py configs/geometry_lola_orbit_holdout_translation_only.json outputs/geometry/lola_orbit_holdout_translation_only_RUN

### 两种方向敏感性设计

跨条带交错留轨优先用于检验窄单侧控制的旋转外推：从完整 Orbit 中沿东西方向均衡抽取 3–4 条作检查轨，其余轨道作控制，使两组都覆盖完整条带宽度，同时保持 Orbit ID 严格不相交。当前配置固定检查 Orbit 5583、1237、6104、4192，控制其余 8 条：

    python scripts/prepare_lola_orbit_holdout.py configs/geometry_lola_interleaved_orbit_holdout.json
    python scripts/geometry_experiment.py lola-orbit-holdout configs/geometry_lola_interleaved_orbit_holdout.json outputs/geometry/lola_interleaved_orbit_holdout_RUN --execute
    python scripts/sample_lola_check_points.py configs/geometry_lola_interleaved_orbit_holdout.json outputs/geometry/lola_interleaved_orbit_holdout_RUN
    python scripts/analyze_lola_holdout.py configs/geometry_lola_interleaved_orbit_holdout.json outputs/geometry/lola_interleaved_orbit_holdout_RUN

南北沿轨空间留区回答另一问题：它让控制区拥有完整东西跨轨宽度，用于诊断约 45 km 沿轨方向的俯仰漂移或高频颤振弯曲。但近南北走向的同一 LOLA Orbit 会同时穿过北、南区域，所以该设计不具备轨道号独立性，只能报告为“沿轨空间外推诊断”，不能替代独立 Orbit 检核。

单次交错分折会更换检查轨道构成，合并均值/RMSE 不能与另一分折直接作因果比较。至少同时报告局部旋转分量、逐 Orbit 统计、尾部数量、稳健尺度，并在两个设计共有的检查 Orbit/共同有效点上作配对比较；后续正式结论应使用多折、空间均衡的完整 Orbit 留出。

### 上游物理归因与三折完整 Orbit 检核

多折之前先对单折尾部做上游归因，不能把所有大残差统称为 LOLA 粗差：

    python scripts/diagnose_lola_tail_physics.py \
      data/interim/geometry/lola_interleaved/check_samples.csv \
      --intersection-error outputs/week4/nac_intersection_err.tif \
      --coarse-dem outputs/week4/sldem_on_nac_grid.tif \
      --output-dir outputs/geometry/lola_tail_physical_attribution_RUN

SLDEM 在此只提供百米级地貌旁证，不进入独立精度统计。诊断结果见[上游物理归因记录](geometry_lola_upstream_physical_attribution_CN.md)。

正式交叉检核固定为3折而非4折，每折8条控制、4条检查。12条完整 Orbit 按经度分层，每条恰好一次进入检查集。折 A 沿用交错留轨实验，折 B/C 使用独立配置；三折汇总命令为：

    python scripts/analyze_lola_three_fold.py configs/geometry_lola_three_fold_cv.json

汇总必须报告：(1) NED平移及按局部轴定义的 Pitch/E、Roll/N、Yaw/D跨折极差；(2) 12条 Orbit 样本外均值偏差—平均经度散点和拟合解释率；(3) 合并、逐轨和坡度分层 NMAD、p95及尾部数量；(4) 有效包络内空洞率。三折真实结果见[三折检核报告](geometry_lola_three_fold_cv_results_CN.md)。

`pc_align` 要求更稠密的云作为第一个参考输入，因此命令顺序必须是 NAC DEM 在前、LOLA 控制轨道点在后。工具输出的直接变换是 LOLA→NAC。将变换应用到整幅 NAC DEM 时必须读取 `inverse-transform.txt`，并设置 `--num-iterations 0`，禁止再次优化。

检查样本必须保留 `orbit_id,product_id,lola_height_m,dem_height_m,slope_deg,aspect_deg`。输出以 `NAC DEM - LOLA` 定义带符号高程残差，报告偏差、RMSE、NMAD、逐轨道统计和坡度分层统计。坡度—坡向余弦回归可反演等效水平偏移，并同时报告样本数、方位、残差和 R²。该反演不是独立二维控制点检核。

导入 CSV 的规范字段为 `orbit_id,product_id,longitude_deg,latitude_deg,radius_m,acquisition_utc,source_url`。当前 ODE 查询区只有 2009–2012 年轨道，配置接受 2009-07-01 之后的观测，并以 100 m 缓冲带对应的经度边界强制控制点在西区、检查点在东区；这既按完整 Orbit 隔离，也避免同一地表位置参与拟合和检核。验收要求轨道组 A/B 非空且无交集，所有点保留产品 ID、下载地址、原始文件哈希、坐标框架、半径定义和产品精度。无法证明轨道未参与 SLDEM 或其他上游控制时，结论降级为外部点状一致性检核。

## 合成测试与后续传播

    python -m unittest discover -s tests -p test_geometry_experiment.py

合成数据只用于验证报告解析、坐标变换和指标逻辑。下阶段用独立检查残差估计偏差及空间相关性，以多次扰动 DEM 重算相同尺度的坡度、粗糙度和安全规则，报告跨阈值概率；保留 AHP 权重扰动与地形误差的各自贡献。真实检查样本量与空间分布决定可支持的模型。

相机与 BA 真实裁剪影像结果和限制说明见
[geometry_camera_ba_results_CN.md](geometry_camera_ba_results_CN.md)。

README 可在复现入口加入本协议及两个配置，并给几何结果分别标注内部一致性、独立检查与合成测试。

- [ASP Bundle Adjustment](https://stereopipeline.readthedocs.io/en/stable/tools/bundle_adjust.html)
- [ASP pc_align](https://stereopipeline.readthedocs.io/en/stable/tools/pc_align.html)
- [ASP point2dem](https://stereopipeline.readthedocs.io/en/stable/tools/point2dem.html)

