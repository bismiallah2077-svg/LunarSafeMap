# LOLA 独立留轨数据获取与归档

## 数据产品和查询范围

使用 LOLA RDR 单点测高，不使用 LOLA GDR 格网。RDR 是经标定、轨道处理后定位到月球质心坐标框架的逐激光脉冲产品；ODE 的 Point-per-row 输出附带字段说明标签。查询参数固定为：

| 参数 | 值 |
|---|---|
| 西/东经度 | 354.6931°E / 354.9287°E |
| 南/北纬度 | 9.1316°N / 10.6328°N |
| 观测 UTC | 不设置时间过滤；本区产品级覆盖仅到 2012-02-11 |
| 输出 | Point-per-row CSV/ASCII，并一并下载 PDS label |
| 通道 | 全部有效通道，保留原通道字段 |

在 [ODE LOLA RDR Query V2.0](https://ode.rsl.wustl.edu/moon/tools.aspx) 提交后台查询。本区经 ODE 产品级 REST 元数据核查共有 61 个相交 RDR 产品，观测时间为 2009-08-10 至 2012-02-11；因此设置 2015 年以后的时间窗会得到零点。主实验不使用 SLDEM 配准，而是用 LOLA Orbit A 配准由 ISIS+ASP 独立生成、未使用 SLDEM/LOLA 控制的 NAC DEM，再以完整 Orbit B 检核。因此早期 LOLA B 虽与 SLDEM2015 数据源存在关系，却没有参与本主实验的地图制作或控制。不要选择 Simple Topography 或 Binned Image。PDS 对产品结构、轨道编号、坐标及版本的说明见 [LOLA RDR SIS](https://pds-geosciences.wustl.edu/lro/lro-l-lola-3-rdr-v1/lrolol_1xxx/document/rdrsis.htm)；数据集标识为 `LRO-L-LOLA-3-RDR-V1.0`。

ODE 标准 Point-per-row CSV 提供逐点 UTC、经纬度和半径，但本次实际导出的 28 列中不含 Orbit 与 PDS Product ID。不得把 `IFRM` 帧号当作 Orbit。规范化时应以逐点 UTC 落入某个 RDR 产品的 `UTC_start_time–UTC_stop_time` 为连接条件，再从 ODE 产品元数据取得唯一的 `Start_orbit_number` 和 `Product_name`。若一个点匹配零个或多个产品，导入必须停止并人工审查。

## 原始归档和规范化

把 ODE 下载的原始压缩包、CSV 和 label 原样放在 `data/raw/lola/`，不修改原文件。计算 SHA-256，并在实验记录中保留 ODE 查询时间、查询参数、数据集版本、压缩包文件名和下载地址。`data/raw/` 已被 Git 忽略，真实数据不随代码仓库发布。

根据随下载文件提供的 PDS label 和 ODE 产品元数据，把字段映射到 `data/metadata/lola_observation_template.csv` 的规范字段：

- `orbit_id`：完整 LRO Orbit 编号；
- `product_id`：ODE/PDS 产品 ID，例如 `LOLARDR_YYDDDHHMM_DAT`；
- `longitude_deg`、`latitude_deg`：月球质心、行星中心纬度、东经 0–360°；
- `radius_m`：测点到月球质心的距离，单位 m，不得把地形高程直接填入；
- `acquisition_utc`：每个观测的 UTC，必须含时区；
- `source_url`：产品或下载归档的可追溯 URL。
- `source_sha256`：该行来源产品或归档文件的 SHA-256；
- `coordinate_frame`、`radius_definition`：按 PDS label 原文记录坐标框架及半径定义；
- `precision_m`：按产品说明记录的测高精度，单位 m，不得由本次残差反推。

原始 ZIP 路径写入 `configs/geometry_lola_orbit_holdout.json` 后运行：

    python scripts/normalize_ode_lola_rdr.py configs/geometry_lola_orbit_holdout.json

程序读取 ZIP 内的 Point-per-row CSV，根据 ODE 产品起止 UTC 恢复 Orbit/Product ID，依据 label 将 `Pt_Radius` 从 km 转为 m，并写出 `data/interim/geometry/rimae_bode_lola_rdr.csv`。产品元数据缓存在 `data/interim/geometry/lola_rdr_products.csv`，之后可离线复现。字段映射必须依据下载附带的 label，不能凭列序猜测。

## 轨道和空间分组

先按 Orbit 汇总点数及经度中位数，再选择完整轨道：控制轨道 A 的所有入选点须位于西区 `354.6931–354.8328°E`，检查轨道 B 的所有入选点须位于东区 `354.8362–354.9287°E`。中间约 100 m 缓冲带不使用。禁止把同一 Orbit 拆到两组，也禁止从跨越两区的轨道中按点截取后同时用于控制与检查。

把选定 Orbit ID 填入 `configs/geometry_lola_orbit_holdout.json` 的 `control_orbits` 和 `check_orbits`。随后运行：

    python scripts/prepare_lola_orbit_holdout.py configs/geometry_lola_orbit_holdout.json

导入器会再次强制检查观测时间、完整 Orbit 集合、空间边界、重复点、产品 ID 和来源 URL。通过后才会生成 ASP 数值点文件和完整的 `lola_observation_provenance.csv`。

## 独立性表述边界

本区没有 2015 年后的有效 LOLA 覆盖，不能声称使用“后期 LOLA”。独立性来自处理链隔离：NAC DEM 的 ISIS+ASP 建图没有使用 SLDEM 或 LOLA；Orbit A 只用于本次刚体配准；Orbit B 在轨道和空间上均留出，只用于冻结变换后的检查。Orbit A/B 仍来自同一仪器、轨道解算和月球质心参考框架，可能共享长波系统误差。论文中应表述为“相对于未参与地图制作和本次配准、且在轨道与空间上留出的 LOLA RDR 轨道的外部高程检查”，不要表述为完全无共同系统误差的绝对真值。
