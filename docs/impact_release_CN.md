# 月球撞击研究实验基线 v1.0-impact-research

从 [阶段进度](impact_progress_CN.md) 开始阅读。[首轮总结](impact_baseline_CN.md)、[样本外复核](impact_supplement_CN.md) 和 [物理解释的证据边界](impact_stage08_CN.md) 依次更新结论。结果仅适用于当前样本与量测条件，保留失败脚本及日志用于审计。

## 存档和复算

随版本保存研究代码、测试、报告、主要统计表和英文结果图。原始影像、DEM、相机文件、TIF、模型数组和大部分缓存保留在实验机，历史报告中的本地栅格链接仅在数据齐备时可用。目录内已有结果文件，复算时请使用新的版本输出目录，避免覆盖基线。历史脚本包含固定路径及独占创建操作，按阶段日志选择有效版本。

输入来自 [LROC 新生坑目录](https://data.lroc.im-ldi.com/lroc/view_rdr/SHAPEFILE_GLOBAL_NEW_CRATERS)、[月海边界](https://data.lroc.im-ldi.com/lroc/view_rdr/SHAPEFILE_LROC_GLOBAL_MARE)、[3 月光度产品](https://data.lroc.im-ldi.com/lroc/view_rdr/NAC_PHO_E207N3357)、[9 月地形](https://data.lroc.im-ldi.com/lroc/view_rdr/NAC_DTM_SEPTIMPACT) 和各阶段记录的 NAC 影像。使用 lunarsafe 环境，正射实验另需 ASP 和 ISIS 数据。

无需科学数据的检查运行 `python tests/test_script_index.py` 和 `python -m compileall -q scripts tests`。原实验机可另运行 `python -m pytest -q tests/test_impact_light.py tests/test_impact_inject.py`。影像指标核验需要本地缓存，详见阶段报告。
