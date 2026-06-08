# 方法论：辫状河高程数据的拓扑与形态分析

本文档详细说明每个分析脚本所使用的原理、实现细节和关键指标。所有分析基于 `detrended.tiff`（662 帧，每帧 160×1600 像素，表示去趋势化后的河床高程时间序列）。

---

## 1. Persistent Homology（`persistent_homology.py`）

### 原理

Persistent homology 是一种无需选定阈值的拓扑方法。它通过 sublevel set filtration 遍历所有可能的高程阈值：从最低高程开始，按高程升序逐个"点亮"像素。随着 filtration level 升高，拓扑特征（连通分量、环路）会诞生并最终消亡（合并到其他特征中）。每个特征的诞生-消亡对记录在 persistence diagram 中。persistence 值大（death 减 birth）的特征代表稳健的拓扑结构，短命特征通常是噪声。

计算两个同调维度：

- H0（连通分量）：filtration 过程中出现的每个孤立区域对应一个候选岛屿或沙洲。当两个区域合并时，较晚诞生的那个"消亡"。显著 H0 特征的数量反映拓扑上独立的高高程斑块的数目。
- H1（环路）：当 filtration 形成一圈低高程像素包围一个高高程区域时，一个环路诞生。H1 特征捕捉闭合的通道结构。

### 实现细节

- 每帧独立归一化到 [0, 1]，使 persistence 值在帧间具有相对可比性。
- 使用 `gudhi.CubicalComplex`，将归一化后的二维高程数组传入 `top_dimensional_cells` 参数。该方法将每个像素视为 cubical complex 中的一个 cell，原生执行 sublevel set filtration。
- 无穷 death 的 H0 特征（最后存活的连通分量，即全局背景）被单独分离，不纳入统计。
- 显著性阈值：persistence > 0.01。仅超过此阈值的特征计入时间演化统计。

### 关键输出

- 单帧分析：persistence diagram（birth vs. death 散点图）、H0 和 H1 barcode（按 persistence 排序取前 50 个特征）。
- 时间演化（全部 662 帧，逐帧计算）：H0 count、H1 count、平均 H0 persistence、平均 H1 persistence。这四条曲线揭示河流何时发展出更多拓扑复杂性（count 上升），以及特征的显著程度如何变化（平均 persistence 升降）。

---

## 2. Reeb Graph（`reeb_graph.py`、`reeb_graph_byregion.py`）

### 原理

Reeb graph 沿选定方向捕捉标量场的连通性结构。对于辫状河的二维高程场，从上游（左侧，x=0）向下游（右侧，x=1600）逐列扫描，追踪低高程通道段的连接、分叉和汇合，从而揭示通道网络的分支拓扑。

- Split 事件：前一列的一个通道段在下一列对应多个段（通道绕过新出现的沙洲分叉）。
- Merge 事件：前一列的多个通道段在下一列汇聚为一个段（通道在岛屿下游重新合流）。

Split 和 merge 的数量及空间分布刻画了每个时间步河流的辫状复杂度。

### 实现细节

- 使用固定阈值（中位数，即第 50 百分位数）对每帧进行二值化：低于中位数的像素归为低高程（候选通道），高于中位数的归为高高程（候选沙洲/岛屿）。
- 逐列从左向右扫描，步长为 2 像素（出于计算效率）。
- 每一列使用 `scipy.ndimage.label` 识别低高程像素的独立连通段。
- 相邻列的段通过垂直方向的重叠判定进行连接（容差 +/- 2 像素，以适应轻微横向偏移）。
- 在 `reeb_graph_byregion.py` 中增加了最小段宽过滤：宽度不足 3 像素的段被丢弃。基础版 `reeb_graph.py` 中没有此过滤。
- Split 检测：如果前一列的一个段连接到当前列的多个段，在当前 x 位置记录一次 split。
- Merge 检测：如果当前列的一个段接收来自前一列多个段的连接，记录一次 merge。

### 区域分析

沿 x 方向将帧等分为三个区域：

| 区域 | X 范围 |
|------|--------|
| source（上游） | 0 -- 533 |
| middle（中游） | 533 -- 1066 |
| mouth（下游） | 1066 -- 1600 |

区域分析时，对每个区域独立切片并在子帧上构建 Reeb graph。这意味着区域边界处存在截断效应（跨越边界的通道会被切断），但足以捕捉区域间辫状行为的差异。

额外指标：每个区域的 merge/split 比率。比率接近 1 说明分叉和汇合基本平衡；显著偏离 1 则说明通道动态存在不对称性。

### 关键输出

- 单帧：地形图、二值化掩膜上叠加 Reeb graph 边、split/merge 沿河密度柱状图。
- 时间演化（每 10 帧采样）：总 split 事件数、总 merge 事件数、平均每横截面通道数。
- 区域对比：三个指标按 source/middle/mouth 分解，加上 merge/split 比率和早期阶段（t=0 到 100）放大图。

---

## 3. Braiding Index（`braiding_index.py`）

### 原理

Braiding index 是标准的地貌学指标：统计每个横截面（列）上的活跃通道数，取全帧所有列的平均值。braiding index 为 1 表示单通道河流，值越高说明多通道辫状结构越复杂。

### 实现细节

- 使用第 50 百分位数（中位数）阈值二值化每帧。
- 遍历所有 1600 列，每列用 `scipy.ndimage.label` 统计低高程段的数目。
- 最小宽度过滤：仅垂直方向连续不少于 3 个低高程像素的段才计为有效通道。
- 该帧的 braiding index = 所有列通道数的均值。
- 区域 braiding index = 对应区域 x 范围内各列通道数的均值。

### 与 Reeb graph 通道数的区别

Reeb graph 的"平均每横截面通道数"指标功能类似，但 Reeb graph 每 2 列采样一次，且使用基于重叠的连通性追踪。Braiding index 是对所有列的直接计数，作为独立指标更简洁直观。

### 关键输出

- 整体 braiding index 随时间变化曲线。
- 区域 braiding index（source / middle / mouth）随时间变化曲线。

---

## 4. Low-Elevation Fraction（`Low-elevation_fraction.py`）

### 原理

Low-elevation fraction 衡量每一列中低于中位数高程的像素占比，反映河流横截面中有多大比例被低洼地形（潜在通道区域）占据。与 braiding index 不同的是，braiding index 统计的是离散通道的条数，而 low-elevation fraction 统计的是低洼区域的总面积占比，不区分通道数目。

两个指标互补：高 fraction 但低 braiding index 意味着通道数少但每条都宽；低 fraction 但高 braiding index 意味着有很多条窄通道。二者结合可以区分不同的辫状模式。

### 实现细节

- 二值化阈值与 Reeb graph 和 braiding index 一致，使用第 50 百分位数。
- 额外噪声过滤：二值化后，面积小于 10 像素的连通分量被移除（`scipy.ndimage.label` 识别连通分量后，逐个检查面积）。
- 每列的 fraction = 该列二值向量的均值（即 1 的个数除以 160）。
- 结果存储为二维热力图（时间 x 位置），每 5 帧采样一次，时间分辨率高于其他分析（其他为每 10 帧）。
- 区域平均值 = 对应 x 范围内各列 fraction 的均值。

### 关键输出

- 时空热力图：x 轴 = 沿河位置，y 轴 = 时间，颜色 = low-elevation fraction。揭示河流低洼区域在何时何处扩张或收缩。
- 三区域 low-elevation fraction 随时间变化曲线。

---

## 5. Split-Merge Pairing 与岛屿长度（`split_merge_pairing.py`）

### 原理

当一条通道绕过岛屿分叉、又在下游汇合时，split 点和 merge 点之间的距离近似该岛屿的长度。通过将 split 事件与最近的下游 merge 事件配对，可以估计岛屿长度的分布。

### 实现细节

此脚本使用了比完整 Reeb graph 更简单的 split/merge 检测方法：

- 逐列统计低高程段的数目（使用 `scipy.ndimage.label`）。
- 如果从第 x-1 列到第 x 列通道数增加，记为 split；通道数减少，记为 merge。
- 配对策略：贪心从左到右匹配，每个 split 与下游最近的未被使用的 merge 配对，两者的 x 距离即为岛屿长度。每个 merge 只使用一次。

这种贪心配对是一种近似。在复杂的辫状模式中（嵌套或重叠的岛屿），部分配对可能不对应单一物理岛屿。但汇总分布仍能有效刻画典型的岛屿尺度。

### 关键输出

- 代表时间步的岛屿长度分布直方图。
- 平均和中位岛屿长度随时间演化（每 10 帧采样）。
- 配对岛屿数量随时间演化。
- t=661 时刻三区域岛屿长度分布对比。

---

## 6. 跨方法的共性设计选择

### 阈值选取

所有基于阈值的分析（Reeb graph、braiding index、low-elevation fraction、split-merge pairing）均使用每帧的第 50 百分位数（中位数）。对去趋势化数据而言，中位数是自然的分界点：大约一半表面高于、一半低于中位数，使二值化分区保持平衡。但结果对此选择敏感，这是相比无阈值的 persistent homology 方法的已知局限。

### 归一化

Persistent homology 对每帧独立归一化到 [0, 1]，因此 persistence 值反映帧内的相对拓扑显著性，而非帧间的绝对高程差异。基于阈值的方法使用原始去趋势高程值（取中位数），因此会响应帧间高程方差的变化。

### 时间采样

| 脚本 | 采样间隔 |
|------|----------|
| persistent_homology.py | 全部 662 帧，逐帧计算 |
| reeb_graph.py | 每 10 帧 |
| reeb_graph_byregion.py | 每 10 帧 |
| braiding_index.py | 每 10 帧 |
| Low-elevation_fraction.py | 每 5 帧 |
| split_merge_pairing.py | 每 10 帧 |

### 噪声过滤

| 脚本 | 过滤策略 |
|------|----------|
| persistent_homology.py | persistence > 0.01 |
| reeb_graph_byregion.py | 通道段宽度 >= 3 像素 |
| braiding_index.py | 通道段宽度 >= 3 像素 |
| Low-elevation_fraction.py | 连通分量面积 >= 10 像素 |
| reeb_graph.py | 无最小宽度过滤 |
| split_merge_pairing.py | 无显式过滤 |

---

## 7. 研究问题覆盖情况

| RQ | 问题 | 使用的方法 | 理由 |
|----|------|-----------|------|
| RQ1 | H0 拓扑如何随时间演化？ | Persistent homology（H0 count、平均 persistence、barcode、persistence diagram） | 通过无阈值 filtration 直接追踪拓扑特征的数量和显著性 |
| RQ2 | 高程斑块的数量、面积、大小分布如何变化？ | Split-merge pairing（岛屿长度分布）、persistent homology（H0 count 作为斑块数量） | 岛屿长度近似斑块沿河方向的尺度；H0 count 给出斑块总数 |
| RQ3 | Persistence diagram distance 能否识别重大重组期？ | **尚未实现** | 需要计算相邻帧 persistence diagram 之间的 bottleneck 或 Wasserstein distance |
| RQ4 | 上中下游是否有不同动态？ | Reeb graph 分区域、braiding index 分区域、low-elevation fraction 分区域 | 三个独立指标按相同空间分区分解，可交叉验证区域差异 |
| RQ5 | 能否用历史拓扑指标预测未来变化？ | **留作未来工作** | 需要在 TDA 衍生特征上进行时间序列回归 |
| RQ6 | 通道网络结构如何演化？ | Reeb graph（split/merge 事件、网络边）、braiding index（通道数）、split-merge pairing（岛屿尺度） | Reeb graph 捕捉网络拓扑；braiding index 量化复杂度；岛屿长度刻画辫状单元的尺度 |
