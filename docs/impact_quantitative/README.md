# 月球新生撞击坑的光学扰动定量研究

基于 MIDAS 和 McGetchin 事件的 LROC NAC 重复观测，比较光学扰动的径向变化与方位差异，并检验观测几何和物理模型的解释范围。

## 主要结果

McGetchin 的 4–5 倍坑径环带内，3 月和 8 月相对 2013 年的上坡平均对数亮度变化经地形与光度修正后分别为 +0.05586 和 +0.03098。两期相对对向扇区的差值随校正方案改变，不能据此唯一确定抛射方向或材料性质。详见[阴影复核](shadow/report.md)和[分格数据](shadow/cells.csv)。

[模型贡献分解](physics_contribution/report.md)描述给定情景的方差份额。[稳健性检验](physics_validation/report.md)比较不同参数分布及预测表现。物理模型参数属于条件估计。

## 使用说明

本目录为定量结果快照。对应计算脚本位于 [scripts](../../scripts)，从仓库根目录运行。原始影像、相机内核、外部地形及大体量中间栅格需另备。报告中未附的文件名指本地复算产物。影像和官方地形来源为 NASA / LROC PDS。保留各阶段未通过的检验，后续结论以同域复核为准。

## 研究记录

- [外环预测复核](outer09/outer.csv)
- [10-A 月球新生坑空间形态 · 2026-12-16](shape10/report.md)
- [McGetchin 10-B · 数据与几何可行性](mc10b/report.md)
- [McGetchin 10-C · 核心区初检 v1](mc10c/report.md)
- [McGetchin 光学形态量测 · 10-C 至 10-F v1](mc10d/report.md)
- [McGetchin 10-G｜反向照明复核 v1](mc10g/report.md)
- [McGetchin 10-H · 左右相机与背景选择](mc10h/report.md)
- [McGetchin · 10-I 撞击前区域地形与光学扰动方向](mc10i/report.md)
- [McGetchin 10-J · 方向强度与径向衰减的分离检验](mc10j/report.md)
- [物理反演 · McGetchin 上坡环带增亮](physics_annulus/report.md)
- [McGetchin 撞击尺度律与参数非唯一性](physics_scaling/report.md)
- [McGetchin 物理反演 · 抛射物首次落点与光学亮带](physics_ballistics/report.md)
- [McGetchin 物理反演 · 抛射物沉积与光学响应](physics_deposition/report.md)
- [月壤光学混合模型 · 两事件空间预测](physics_mixing/report.md)
- [月表光度 · 两事件的空间留出检验](physics_photometry/report.md)
- [McGetchin 西侧亮带与左右相机辐射一致性](physics_camera/report.md)
- [McGetchin 联合物理反演 · 哪些参数能由影像约束？](physics_inversion/report.md)
- [McGetchin 的抛射落距、沉积与光学变化分别受哪些因素影响？](physics_contribution/report.md)
- [McGetchin 贡献率与跨期预测能否重复？](physics_validation/report.md)
- [McGetchin 上坡增亮的高分辨率地形与阴影检验](shadow/report.md)
