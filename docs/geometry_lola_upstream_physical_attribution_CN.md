# LOLA 检查尾部误差的上游物理归因

## 目的与证据边界

本诊断在三折留轨前完成，目的是区分三类机制：原始 NAC DEM 已存在的立体粗差、刚体变换在陡坡上的水平—垂直放大、以及证据不足的未决差异。它不依据残差删除检查点，正式精度统计仍保留全部样本。

使用的上游证据包括原始 `outputs/week4/nac_dem.tif`、ASP `nac_intersection_err.tif`、配准前后同一点高程、坡度，以及 `sldem_on_nac_grid.tif`。SLDEM 仅用于判断百米级地貌量级是否与 LOLA 相互支持；由于其包含早期 LOLA 且分辨率较低，不能作为独立精度真值。原始 `run-PC.tif` 已不在当前仓库中，因此不能进一步回溯每个异常像元的三维点和视线交会记录。

## Orbit 1237：配准前已存在的局部 NAC 异常高块

Orbit 1237 有九个连续点位于约 354.749°E、9.749–9.753°N：

- LOLA 高程约为 -712 至 -654 m；
- 原始 NAC DEM 高程约为 +142 至 +178 m，配准前残差已达 +807 至 +889 m；
- 配准后残差仍为 +797 至 +882 m，刚体变换只改变约 -7 至 -12 m；
- SLDEM 与 LOLA 的差异仅约 +4 至 +11 m；
- 代表点周围 200 m 的 NAC DEM 中位数约 -690 m，但局部异常块达到 +195 m；同处 SLDEM 约 -692 m；
- 交会误差约 1.4–10.6 m，部分异常点偏高，但并非所有异常点都有极端交会误差。

因此该序列不是本次 `pc_align` 产生的，也不符合单条 LOLA 随机径向粗差的形态。现有证据支持“局部 NAC 立体匹配/点云栅格化异常高块”这一上游归因。交会误差并不能单独筛尽该类问题，后续应回到原始视差、滤波掩膜和 `run-PC.tif` 复核；当前缺失点云是归因链的明确限制。

## Orbit 5583：陡壁上的变换和代表性敏感性

Orbit 5583 的尾部点位于条带西缘，坡度为 56–87°。原始 84 个有效点中有 6 个 `|dh|>20 m`，配准后增至 10 个；但 NMAD 从 2.84 m 降至 1.63 m。配准导致同一地理采样点的 DEM 高程变化范围达到 -150 至 +127 m，而该折控制解的水平平移量约 34 m。

在坡度 `alpha` 上，水平错位 `d` 可产生约 `d * tan(alpha)` 的高程差。80° 坡面上 34 m 位移的上界已接近 193 m，与实际观察到的百米级变化同量级。多个尾部点的交会误差只有 0.6–1.5 m，说明这些点不能简单归为视线交会失败；陡壁像元、LOLA 足迹与 DEM 像元的代表性差异，以及水平变换后的跨坡采样更可能共同主导。

因此 Orbit 5583 不能整体删除，也不能把其配准后尾部直接归为 LOLA 粗差。它应作为“陡坡变换敏感性”单独报告，并用 NMAD、p95 和尾部数量与 RMSE 并列表达。

## 可重复判别结果

诊断脚本对交错留轨 A 折的20个 `|dh_aligned|>20 m` 点逐点保留证据：

| 证据类别 | 点数 | 含义 |
|---|---:|---|
| 配准前 NAC 粗差证据充分 | 9 | 平缓/中坡，原始残差超过100 m，SLDEM 与 LOLA 在50 m内一致 |
| 陡坡变换敏感性 | 8 | 坡度不低于45°，配准导致高程变化超过20 m |
| 配准前未决差异 | 3 | 配准前已超过20 m，但现有证据不足以唯一归因 |

三折 OOF 合并后的20个 `|dh|>20 m` 点全部来自这两条轨道，B、C 两折没有超过20 m的检查残差。因此三折结果中的 RMSE 重尾与本诊断是一致的数据链，不是另一个未解释异常源。

## 复现

```bash
python scripts/diagnose_lola_tail_physics.py \
  data/interim/geometry/lola_interleaved/check_samples.csv \
  --intersection-error outputs/week4/nac_intersection_err.tif \
  --coarse-dem outputs/week4/sldem_on_nac_grid.tif \
  --output-dir outputs/geometry/lola_tail_physical_attribution_RUN
```

真实输出位于 `outputs/geometry/lola_tail_physical_attribution_20261202/`，包括逐点证据、逐轨配准前后统计和机器可读分类汇总。
