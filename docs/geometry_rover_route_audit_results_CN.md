# 坡度加权 V2 线路的 NAC／4 m DEM 分段审计

运行于 2026-12-07。方法接口见
[巡视走廊与下降 TRN 协议](geometry_rover_audit_trn_protocol_CN.md)。
输入为 C 的 4 m DEM、BA 后左景 1 m NAC 正射影像，以及 V2 的
`20°/1 m`、`20°/2 m` **坡度加权**路线；不是早期纯最短路或旧
`danger` 诊断穿越线。按累计路径长固定切成 200 m 分段。

## 计算口径

从 4 m 和聚合 20 m DEM 计算局部东西／南北高程梯度；取路线前后
顶点的投影坐标差为切向，将坡度投影到切向得到**有符号纵坡**，
投影到左法向得到**有符号侧坡**。分段表给出绝对值 p95 与最大值。
若中心差分所需的邻像元无高程，保留 `NaN`，不以邻近坡度填补。

NAC 低 DN 候选阈值由本景有效像元的固定步长抽样第 10 百分位
确定，本次为 **0.02379**（影像自身数值单位）。这只是低亮度
候选区；阴影、暗色地表与辐射处理不能靠单阈值区分。接触图使用
局部显示拉伸，不能据图上亮度直接反推原始 DN 阈值。

## 分段结果

| 加权路线 | 顶点数 | 200 m 分段 | 4 m 纵坡 >15° 顶点 | 4 m 侧坡 >15° 顶点 | 20 m 中心梯度缺失顶点 | 低 DN 候选顶点 |
|---|---:|---:|---:|---:|---:|---:|
| 20°/1 m | 1,018 | 114 | 52 | 47 | 1 | 215 |
| 20°/2 m | 802 | 91 | 40 | 8 | **154** | 47 |

顶点计数不是行驶距离、危险次数或独立样本数。4 m 梯度的局部尖峰
高于 20 m 分类尺度是预期的尺度效应；它要求人工审阅及车型约束，
不能仅凭数值判定车辆会侧翻或打滑。`20°/2 m` 路线有较多 20 m
梯度缺失，表明其部分路段贴近 DEM 有效域边缘：中心像元可用于
V2 路径搜索，邻像元却不足以计算中心差分。应优先检查覆盖边界，
不能将缺失解释成平坦。

复核队列每条线路各选侧坡 p95、纵坡 p95、低 DN 占比靠前且不重复的
三个分段。接触图中的青线为整条路线、红点为选中分段顶点：

![加权路线 NAC 复核接触图](../outputs/formal_abc_20261203/route.C20m.v2/route_audit/review_contact_sheet.png)

图上可见小坑及明暗坡面，但单景光学影像不足以测量 2–3 m 以下
岩块的可靠尺寸，也不能确认暗区一定是阴影。没有车宽、轴距、
轮径、净空和侧坡极限，因此 `route_segments_200m.csv` 显式保留
`rock_below_3m=unresolved_at_1m_GSD` 和
`vehicle_clearance=unassessed_no_vehicle_model`。坑缘也尚未逐段
人工标注。本次是**复核队列与可观测性审计**，不是巡视路线认证。

## 复现与输出

```bash
conda activate lunarsafe
python scripts/geometry_rover_route_audit.py --config configs/geometry_rover_route_audit.json
python -m pytest tests/test_geometry_rover_route_audit.py -q
```

输出位于 `outputs/formal_abc_20261203/route.C20m.v2/route_audit/`：
`route_vertices.csv`、`route_segments_200m.csv`、`review_queue.csv`、
`review_contact_sheet.png` 和 `run_manifest.json`。后续获取车型参数及
更细影像／立体地形后，应复审队列并追加实际岩块和净空判定。
