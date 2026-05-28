# Braided River TDA Analysis — Jiayi's Work Documentation

本文档记录 Jiayi 负责的所有分析代码、输出文件及其含义。所有分析基于 `detrended.tiff`（662 帧，每帧 160×1600 高程时间序列）。

\---

## 1\. 数据概述

### 输入文件

|文件|描述|
|-|-|
|`baseline.tiff`|1 帧 (160×1600)，河流整体坡度趋势（上游高、下游低）|
|`detrended.tiff`|662 帧 (每帧 160×1600)，去趋势化后的高程数据。detrended ≈ 原始高程 − baseline|

### 数据特征

* 数据为 32-bit int 高程值，需归一化后才能可视化
* x 方向 (1600 像素) 代表河流长度：左侧 = 上游 (source)，右侧 = 下游 (mouth)
* y 方向 (160 像素) 代表河流宽度
* 低高程 = 候选河道 (candidate channel)，高高程 = 候选沙洲/岛屿 (candidate bar/island)
* **注意**：数据是高程值，不是水深。低高程不等于"有水"，只代表地面较低

### 区域划分

|Region|X 范围|含义|
|-|-|-|
|source|0–533|上游|
|middle|533–1066|中游|
|mouth|1066–1600|下游|

\---

## 2\. 代码文件与输出

### `overview.py`

逐帧查看器，使用 matplotlib 滑块浏览 662 帧地形图。无输出文件。

\---

### `persistent homology.py`

对每帧做 sublevel set filtration，使用 `gudhi.CubicalComplex` 计算 H0（连通分量/岛屿）和 H1（环路/闭合水道）的 persistent homology。对 6 个代表帧 (t=0, 94, 188, 377, 566, 661) 生成单帧详细分析，对全部 662 帧计算时间演化统计。

每帧独立归一化到 0–1，显著性阈值 persistence > 0.01。

**输出文件：**

|文件|内容|
|-|-|
|`frame\_t{0,94,188,377,566,661}\_analysis.png`|单帧分析：地形图 + persistence diagram + H0 barcode + H1 barcode|
|`time\_evolution.png`|4 条曲线：H0 count、H1 count、avg persistence H0、avg persistence H1|
|`topology\_over\_time.csv`|逐帧数据：time\_step, n\_islands\_h0, n\_loops\_h1, avg\_persistence\_h0, avg\_persistence\_h1|

\---

### `reeb graph.py`

对每帧用中位数阈值二值化（低于中位数 = 低高程通道），沿 x 方向逐列扫描，用 `scipy.ndimage.label` 追踪低高程段的连通性变化。一个节点连到多个后续节点 = split（分叉），多个节点连到一个后续节点 = merge（汇合）。最小宽度过滤 ≥3 像素。

对 6 个代表帧生成单帧分析，对采样帧计算时间演化。

**输出文件：**

|文件|内容|
|-|-|
|`reeb\_t{0,94,188,377,566,661}.png`|单帧分析：地形图 + 二值化掩膜与 Reeb graph 叠加 + split/merge 沿河分布柱状图|
|`reeb\_time\_evolution.png`|3 条曲线：split events、merge events、avg channels per cross-section|
|`reeb\_over\_time.csv`|采样帧数据：time\_step, split\_events, merge\_events, avg\_channels|

\---

### `reeb graph\_byregion.py`

在 `reeb graph.py` 基础上，分别对 source/middle/mouth 三个区域独立计算 Reeb graph 指标，并增加早期阶段 (t=0–100) 的放大图。

**输出文件：**

|文件|内容|
|-|-|
|`reeb\_by\_region.png`|6 子图：split/merge/channels 三区域对比 + merge/split 比率 + 早期 channels 放大 + 早期 splits 放大|
|`reeb\_by\_region.csv`|采样帧数据：time\_step, source/middle/mouth 各自的 splits, merges, channels|

\---

### `braiding\_index.py`

计算每帧每个横截面上的活跃通道数（低高程段数，宽度 ≥3 像素），取全帧平均作为 braiding index。同时按 source/middle/mouth 分区域计算。

**输出文件：**

|文件|内容|
|-|-|
|`braiding\_index.png`|2 子图：整体 braiding index 时间演化 + 三区域对比|
|`braiding\_index.csv`|采样帧数据：time\_step, braiding\_index, source\_bi, middle\_bi, mouth\_bi|

\---

### `Low-elevation_fraction.py`

计算每帧每一列中低于中位数高程的像素占比（low-elevation fraction），生成时空热力图和三区域曲线。这衡量的是高程分布，不是水域面积。

**输出文件：**

|文件|内容|
|-|-|
|`Low-elevation\_fraction.png`|2 子图：时空热力图 (x=位置, y=时间, 颜色=低高程占比) + 三区域 low-elevation fraction 曲线|
|`Low-elevation\_fraction.csv`|采样帧数据：time\_step, source\_wf, middle\_wf, mouth\_wf|

\---

### `split\_merge\_pairing.py`

将每个 split 事件与下游最近的 merge 事件配对，两者之间的 x 距离 = 岛屿长度。统计岛屿长度分布及其随时间和区域的变化。

**输出文件：**

|文件|内容|
|-|-|
|`split\_merge\_pairing.png`|4 子图：岛屿长度分布（多时间步叠加）+ 平均/中位长度时间演化 + 配对数量时间演化 + t=661 三区域长度对比|
|`split\_merge\_pairing.csv`|采样帧数据：time\_step, n\_paired\_islands, mean\_length, median\_length|

\---

## 3\. 方法说明

### Persistent Homology

Threshold-free 的拓扑方法。对高程数据做 sublevel set filtration（从最小高程开始逐个像素按高程排序"点亮"），记录每个拓扑特征的 birth 和 death。H0 = 连通分量（岛屿数），H1 = 环路（闭合通道数）。使用 `gudhi.CubicalComplex` 实现。

### Reeb Graph（简化实现）

基于固定阈值的拓扑方法。用中位数阈值二值化后，沿 x 方向逐列扫描追踪低高程段的连通性变化，记录分叉 (split) 和汇合 (merge) 事件。依赖固定阈值，不如 persistent homology 稳健，但能直观揭示通道网络的空间结构。

### 两者关系

Persistent homology 量化"有多少特征、每个多显著"，Reeb graph 揭示"通道怎么连接、在哪里分叉合并"。前者 threshold-free 更稳健，后者依赖阈值但提供空间结构信息。

\---

## 4\. 对应 Research Questions

|RQ|问题|对应代码/输出|
|-|-|-|
|RQ1|H0 拓扑如何随时间演化？|`persistent homology.py` → `time\_evolution.png`, `frame\_t\*\_analysis.png`|
|RQ2|高程斑块的数量、面积、大小分布如何变化？|`split\_merge\_pairing.py` → `split\_merge\_pairing.png`|
|RQ4|上中下游是否有不同动态？|`reeb graph\_byregion.py`, `braiding\_index.py`, `wet\_fraction.py` → 三区域对比图|
|RQ6|通道网络结构如何演化？|`reeb graph.py`, `braiding\_index.py`, `split\_merge\_pairing.py` → 所有河道分析输出|



