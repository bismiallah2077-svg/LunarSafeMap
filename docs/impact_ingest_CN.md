# 04-B1 · 2013 年 9 月 11 日事件影像入库与方法分工

2026-12-14 · [进度](impact_progress_CN.md) · [选区依据](impact_event_screen_CN.md) · [来源、尺寸、SHA-256 和导入结果](../outputs/geometry/impact_ingest_04B1_v1/images.csv)

按 [LROC 公开事件](https://lroc.im-ldi.com/images/810)选两期 NAC 左景，ID 末尾 E 表示本次使用 EDR。仅下载首选自然撞击案例，第二例保留。未使用混合时相的拼接底图。

|产品|UTC 开始|列 × 行|字节|原始抽样 P01 / P50 / P99|
|---|---|---:|---:|---|
|[M1119014742LE](https://pds.lroc.im-ldi.com/data/LRO-L-LROC-2-EDR-V1.0/LROLRC_0015/DATA/ESM/2013086/NAC/M1119014742LE.IMG)|2013-03-27T09:11:14.580|5064 × 40960|207426504|100.0 / 109.0 / 128.0|
|[M1149637354LE](https://pds.lroc.im-ldi.com/data/LRO-L-LROC-2-EDR-V1.0/LROLRC_0019/DATA/ESM/2014075/NAC/M1149637354LE.IMG)|2014-03-16T19:28:06.849|5064 × 52224|264467400|121.0 / 128.0 / 141.0|

原件保存在 data/raw/impact/MIDAS-20130911，下载时记录来源和摘要。读取 PDS3 标签检查产品、日期、RECORD_BYTES × FILE_RECORDS 和本地复读哈希。抽样为从记录 2 开始的 8 位原值，行步长 50，列去两端各 128 后步长 9。仅作非空检查，未做辐射定标，不能用两期原始灰度推断变化。未与独立官方校验和比对。

## 工具与项目代码边界

- 本轮用 lunarsafe Python 的 requests 获取文件、hashlib 和 NumPy 验收，调用 ISIS 的 lronac2isis。两景命令见[前景日志](../outputs/geometry/impact_ingest_04B1_v1/M1119014742LE.log)与[后景日志](../outputs/geometry/impact_ingest_04B1_v1/M1149637354LE.log)。输出在 data/interim/impact/MIDAS-20130911。虽装在 asp 环境中，该命令属于 ISIS。
- [预处理脚本](../scripts/preprocess_isis.sh)编排 ISIS 格式导入、spiceinit 关联相机轨道姿态、lronaccal 定标。campt 查询成像几何。此次只完成格式导入。
- [原三维实验](../scripts/formal_abc_geometry.py)由我们定义分组与参数，调用 ASP 的 bundle_adjust、parallel_stereo、point2dem 等。正射流程见[多块投影](../scripts/run_trn_multiblock_ortho.py)。参考 [ASP NAC 示例](https://stereopipeline.readthedocs.io/en/latest/examples/lronac.html)及 [mapproject](https://stereopipeline.readthedocs.io/en/latest/tools/mapproject.html)。这两景按时序对处理，未用它们解算 DEM。
- [01](../scripts/impact_pair_audit.py) 实现滤波、相关搜索及空间留出。[02](../scripts/impact_light.py) 实现静态 C 法向光照近似、遮挡、增益与同域残差比较。[03](../scripts/impact_inject.py) 和[零背景诊断](../scripts/impact_inject_clean.py)实现配对注入、多尺度局部检测和计分。这些是项目自编实现，依赖通用科学计算库，不能据此认定基础算法均为原创。

下一步完成几何初始化、辐射定标，核查覆盖、照明和独立参考标注。既有站点地形形成于撞击后，不用作撞击前独立真值。
