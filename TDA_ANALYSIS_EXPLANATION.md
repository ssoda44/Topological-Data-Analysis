# TDA 分析结果解释文档

本文档解释 `EDA.py` 生成的 TDA 图像和 CSV 文件分别能说明什么，以及如何把它们用于河道 / 沙洲形态演化分析。

## 1. 分析目标

本项目使用拓扑数据分析（Topological Data Analysis, TDA）研究 `detrended.tiff` 中 662 个时间帧的地貌变化。

核心问题是：

- 沙洲 / bars / islands 的数量和稳定性如何随时间变化？
- 通道结构是否形成闭合环路或复杂网络？
- source、middle、mouth 三个区域的形态演化是否不同？
- 哪些时间段发生了明显的形态突变？
- TDA 结果是否比传统 threshold 方法更稳定？

## 2. 数据预处理

脚本首先对整个 TIFF stack 做全局 robust normalization：

```text
normalized = clip((frame - global_p2) / (global_p98 - global_p2), 0, 1)
```

这里使用所有 662 帧的第 2 和第 98 百分位作为全局上下界，而不是每一帧单独归一化。

这样做的好处是：

- 不同时间帧之间的数值可以直接比较；
- 避免每帧独立缩放导致真实强度变化被抹平；
- persistence 的 birth/death/persistence 都处在统一尺度下。

## 3. TDA 计算含义

脚本对每个区域、每个时间帧计算两类 cubical persistence：

| Homology | 输入 | 解释 |
|---|---|---|
| `H0_neg` | `-frame` | 用于识别 islands / bars。因为取负后，原本高的地貌结构会更早进入 filtration，因此 H0 表示显著连通高地结构。 |
| `H1_pos` | `frame` | 用于识别 channel loops。H1 表示闭合环状结构，可以理解为通道网络中的环、封闭路径或包围结构。 |

直观理解：

- H0 关注“有多少个稳定连通块”；
- H1 关注“有多少个稳定环状结构”；
- persistence 越大，说明该结构越显著、越不容易被噪声解释。

## 4. 区域划分

当前脚本把每一帧按 x 方向三等分：

| Region | 默认含义 |
|---|---|
| `source` | 左侧三分之一 |
| `middle` | 中间三分之一 |
| `mouth` | 右侧三分之一 |

如果真实水流方向不是从左到右，需要在 `EDA.py` 的 `get_regions()` 中调整切片方向。

## 5. 输出图像解释

### `tda_outputs/selected_persistence_diagrams.png`

这张图展示若干代表性时间帧的 persistence diagrams。

每个点代表一个拓扑特征：

- x 轴是 birth；
- y 轴是 death；
- 点离对角线越远，persistence 越大；
- 离对角线很近的点通常代表短暂结构或噪声。

看图时重点关注：

- `H0_neg` 中远离对角线的点是否变多；
- `H1_pos` 中是否出现明显远离对角线的点；
- 某些时间帧是否突然出现大量显著结构。

可用于报告中的解释：

> Persistence diagrams show that the most persistent geomorphic structures are concentrated in specific time periods. Points farther from the diagonal indicate robust bars or channel loops rather than threshold-level noise.

### `tda_outputs/tda_persistence_summaries.png`

这是最重要的 TDA 时间序列图。它按 source / middle / mouth 展示四个 persistence summary。

#### `persistent_count`

表示 persistence 大于 `0.03` 的显著拓扑结构数量。

- `H0_neg` 的 count 增加：显著 bars / islands 变多；
- `H1_pos` 的 count 增加：环状通道或闭合 channel structures 变多。

#### `total_persistence`

所有显著结构 persistence 的总和。

它衡量整体拓扑强度：

- 高值说明不仅结构多，而且整体较稳定；
- 如果 count 不高但 total persistence 高，说明少数结构很强；
- 如果 count 高但 total persistence 低，说明结构多但可能较弱。

#### `max_persistence`

最显著单个结构的 persistence。

它适合识别主导结构：

- 某一区域突然出现高峰，可能表示一个大型 bar、主通道边界或强环状结构形成；
- max persistence 与 total persistence 同时升高，说明整体变化和主导结构同时增强。

#### `persistence_entropy`

表示 persistence 分布的复杂度。

- 高 entropy：多个结构贡献比较均匀，系统更复杂；
- 低 entropy：少数结构占主导，系统更集中或更简单；
- entropy 上升通常可以解释为地貌结构分散化、网络化或复杂化。

### `tda_outputs/tda_consecutive_distances.csv`

该 CSV 没有单独图像，但它是识别“突变时刻”的关键文件。

它记录连续两帧之间的 bottleneck distance：

```text
frame_from, frame_to, region, homology, distance
```

解释方式：

- distance 越大，说明两帧之间 persistence diagram 变化越大；
- 高峰对应形态快速重组、通道切换、沙洲合并 / 分裂等事件；
- 可以分别比较 `H0_neg` 和 `H1_pos`，判断突变主要来自 bars 还是 channel loops。

建议分析步骤：

1. 找出每个 region 中 distance 最大的几个 frame transition；
2. 回到原始帧或 `time_slices_preview.png` 查看对应时刻；
3. 判断变化是沙洲形成、沙洲消失、通道合并、还是环状通道出现。

### `tda_outputs/threshold_tda_comparison.png`

这张图比较 TDA 结果和传统 threshold baseline。

它回答的问题是：

> 我的结论是不是只是由某个阈值选择造成的？

看图时：

- 如果 threshold count 和 TDA count 趋势一致，说明 threshold 结果较可信；
- 如果 threshold count 剧烈波动但 TDA 较稳定，说明 threshold 对噪声敏感；
- 如果两者在某些时段明显分歧，这些时段需要重点解释。

TDA 的优势是它不只依赖一个固定阈值，而是考察结构在整个 filtration 中能持续多久。

## 6. CSV 文件解释

### `tda_outputs/tda_persistence_summaries.csv`

字段含义：

| 字段 | 含义 |
|---|---|
| `frame` | 时间帧编号 |
| `region` | `source` / `middle` / `mouth` |
| `homology` | `H0_neg` 或 `H1_pos` |
| `persistence_min` | 统计显著结构时使用的最小 persistence |
| `persistent_count` | 显著拓扑结构数量 |
| `total_persistence` | 显著结构 persistence 总和 |
| `max_persistence` | 最大 persistence |
| `persistence_entropy` | persistence 分布熵 |

适合用于：

- 画时间序列；
- 比较 source/middle/mouth；
- 找出拓扑复杂度最高的阶段；
- 与实验阶段、流量变化或沉积事件对应。

### `tda_outputs/tda_consecutive_distances.csv`

字段含义：

| 字段 | 含义 |
|---|---|
| `frame_from` | 前一帧 |
| `frame_to` | 后一帧 |
| `region` | 区域 |
| `homology` | 拓扑类型 |
| `distance_type` | 当前为 `bottleneck` |
| `distance_persistence_min` | 计算距离前保留的最小 persistence |
| `distance` | 连续两帧 diagram 距离 |

适合用于：

- 检测突变时间；
- 比较哪个区域最不稳定；
- 区分 bars 变化和 channel-loop 变化。

### `tda_outputs/threshold_baseline_by_region.csv`

字段含义：

| 字段 | 含义 |
|---|---|
| `frame` | 时间帧编号 |
| `region` | 区域 |
| `channel_percentile` | 阈值百分位，当前为 15 |
| `channel_area_fraction` | 被识别为 channel 的面积比例 |
| `threshold_island_count` | threshold 方法下的 island 数量 |
| `threshold_channel_loop_count` | threshold 方法下的 channel loop proxy |

该文件是 baseline，不是最终 TDA 结论。它用于检查 TDA 结论是否和简单阈值法一致。

## 7. 如何写进报告

可以按以下逻辑组织结果：

1. 首先展示 selected persistence diagrams，说明 TDA 能区分短暂噪声和稳定结构。
2. 然后展示 persistence summaries，比较 source、middle、mouth 的变化趋势。
3. 使用 consecutive diagram distances 找出形态突变时刻。
4. 最后用 threshold comparison 说明 TDA 结果不是单一阈值造成的。

示例表述：

> The H0 persistence computed on the negative height field captures persistent bar-like connected components, while H1 persistence computed on the original height field captures loop-like channel structures. Compared with the threshold baseline, the persistence summaries are less sensitive to a single cutoff and therefore provide a more robust description of geomorphic organization.

中文表述：

> H0 on negative frames 用于刻画稳定的沙洲 / 高地连通结构，H1 on original frames 用于刻画通道网络中的闭合环路。相比单一阈值法，persistence-based summaries 同时考虑了结构在多个阈值尺度下的持续性，因此能更稳健地区分真实地貌结构和短暂噪声。

## 8. 需要注意的限制

- 当前 source / middle / mouth 是按图像 x 方向三等分，需要确认是否符合实际水流方向。
- `persistence_min = 0.03` 会影响 persistent count，建议在报告中说明该阈值。
- `threshold baseline` 依赖 `CHANNEL_PERCENTILE = 15`，只应作为对照，不应作为唯一结论。
- 第一帧几乎全为 channel-like 或接近常值时，TDA 指标可能为 0，这是数据本身导致的，不代表算法错误。

