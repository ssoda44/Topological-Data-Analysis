**基于 elevation 的 candidate island-like high-elevation patches：每一帧识别候选高地形 patch，统计它们的数量、面积分布；同时用 H0 persistent homology 看这些高地形结构的 connected-component topology 是否随时间变化。**

# RQ1/RQ2 方法说明

这个文件说明 `rq1_rq2_high_elevation_analysis.ipynb` 中使用的方法。当前 notebook 只服务以下两个 research questions：

- **RQ1. How does the H0 topology of relatively high bed-elevation structures evolve through time?**
- **RQ2. How do the number, area, and size distribution of candidate high-elevation patches change over time?**

本分析研究 braided river elevation time series 中相对较高的 bed-elevation structures 随时间的变化。直观上，这些结构可能对应 bar-like 或 island-like 高地形区域；但由于当前数据只有 bed elevation，没有 water level 或 flow depth，本 notebook 不把它们直接定义为 confirmed islands。

因此，本分析使用更谨慎的表述：

- candidate high-elevation patches
- relatively high bed-elevation structures
- candidate bar-like structures
- island-like high-elevation patches

这些 terms 的意思是：数据中相对较高、空间上连通的河床结构。它们可以作为岛屿或沙洲相关结构的候选对象，但不能单独证明其为真实露出水面的 islands。

## 1. Research scope

RQ1 和 RQ2 对应同一个研究对象的两个方面：相对较高的 bed-elevation structures。

RQ2 关注 morphology。为了测量 patch 数量、面积和大小分布，需要先给出一个可操作的 patch definition。由于数据中没有 water level，无法用真实水面边界定义 islands，因此本 notebook 使用 normalized elevation threshold 来定义 candidate high-elevation patches。这个 threshold 不是声称真实岛屿边界，而是一个用于量化 high-elevation patches 的 operational definition。

RQ1 关注 topology。这里使用 **H0 persistent homology** 来分析 high-elevation connected components 在不同 elevation thresholds 下如何出现、持续和合并。H0 对应 connected components，因此适合描述相对高的 bed-elevation regions 是否更 fragmented、是否有更多 prominent components，以及是否存在更显著的 high-elevation structures。

RQ2 和 RQ1 的关系是：

- RQ2 给出一个直观的 patch-level morphology summary；
- RQ1 给出一个 threshold-aware topological summary；
- RQ2 需要一个 data-driven operational threshold 来测量面积；
- RQ1 通过 persistent homology 减少对单一 threshold 的依赖。

本 notebook 主要检查以下问题：

RQ1:

- Does the number of persistent H0 components increase or decrease over time?
- Does total H0 persistence indicate stronger or weaker high-elevation topology over time?
- Do selected persistence diagrams show more or less prominent high-elevation components across representative frames?

RQ2:

- Does candidate patch count change over time?
- Does total candidate high-elevation patch area change over time?
- Does the patch size distribution shift toward smaller fragmented patches or larger consolidated patches?

## 2. 数据读取

Notebook 自动寻找 `detrended.tiff`。默认支持两个位置：

1. repo 根目录下的 `detrended.tiff`
2. `data/detrended.tiff`

数据应为三维 TIFF stack，shape 为：

```text
(time, y, x)
```

其中：

* `time` 是时间帧；
* `y` 是 transverse direction；
* `x` 是 longitudinal direction；
* 每个像素值表示该位置的 detrended bed elevation。

如果数据 shape 为：

```text
(662, 160, 1600)
```

则表示数据包含 662 个 time steps，每一帧是一个 160 × 1600 的 2D elevation field。

## 3. 数据检查

读取数据后先检查：

* shape
* dtype
* finite value range
* NaN count
* Inf count
* selected frames 的基本统计量

这些检查用于确认数据是否能安全进入后续分析。NaN 或 Inf 可能影响 normalization、threshold masks、connected components 和 persistence intervals。如果某些 frame 是 constant frame，或者 percentile range 非常小，则这些 frame 的 relative elevation structure 不明显，需要在 preprocessing 中处理，避免除零错误或无意义的 topology results。

Notebook 还包含一个简单的 frame quality-control step。经过 normalization 后，如果某一帧仍然是 degenerate 或 nearly constant frame，则该帧会被标记为 invalid frame。Invalid frames 仍然保留在 CSV 中，避免删除 raw results；但 representative figures 和 cleaned trend plots 不使用这些 frames，以免 frame 0 这类 initialization frame 被误读为正常地貌结构。

## 4. Percentile normalization

每一帧单独做 **percentile normalization**。默认使用：

```text
1st percentile 和 99th percentile
```

公式为：

```text
normalized = clip((frame - p1) / (p99 - p1), 0, 1)
```

这样做是为了把每一帧内部的相对高程结构放到类似 `[0, 1]` 的范围中，使不同时间帧中的 relative high-elevation structures 更容易比较，同时减少极端值的影响。

这里没有使用 min/max normalization，因为 min 和 max 更容易受到异常高值或异常低值影响。使用 1st 和 99th percentile 可以让 normalization 更稳健。

Percentile normalization 不是唯一可选方法。它强调的是每一帧内部的 relative elevation structure，因此适合本 notebook 对 candidate high-elevation patches 和 H0 topology 的分析。不过，它可能削弱 absolute elevation magnitude 随时间变化的信息。作为 future work，可以比较 global normalization 或不同 percentile choices 对结果的影响。

在 normalization 前，NaN 和 Inf 会用该帧有限值的 median 替换。如果某一帧几乎没有有效值，或者 percentile range 过小，则返回 zero frame，避免后续计算崩溃。

## 5. RQ2: Candidate high-elevation patch extraction

RQ2 需要测量 candidate high-elevation patches 的数量、面积和 size distribution。由于 elevation field 是连续数值，patch 的边界不会自动给出。在计算 patch area 之前，需要先把 continuous heightmap 转换成 binary mask，再对 mask 做 connected-component labeling。

如果数据中有 water level 或 flow depth，可以用更物理的条件定义 exposed areas，例如：

```text
bed elevation > water level
```

但当前数据只有 bed elevation，没有 water-surface elevation 或 flow-depth information。因此，本 notebook 不能直接识别 confirmed islands，而是从 bed-elevation field 中提取 relatively high bed-elevation structures，作为 candidate bar-like 或 island-like patches。

本分析采用 **multi-Otsu thresholding** 作为 RQ2 的主要 patch extraction 方法。Multi-Otsu 会根据每一帧 normalized elevation values 的分布自动寻找 thresholds，并把 pixels 分成多个 elevation classes。本 notebook 将每一帧分为三类：

```text
lower-elevation class
intermediate-elevation class
higher-elevation class
```

其中最高的一类，也就是 `higher-elevation class`，被提取为 candidate high-elevation area。这样做的原因是 braided river bed elevation field 通常不是简单的 low/high 二分结构，而是包含 lower channel-like areas、intermediate bed areas 和 relatively high bar-like 或 island-like structures。使用三类分割比手动设定固定数值阈值更符合这类 heightmap 的形态特点。

每一帧的处理流程为：

```text
normalized elevation frame
→ multi-Otsu thresholding
→ highest-elevation class
→ binary candidate high-elevation mask
→ connected-component labeling
→ candidate high-elevation patches
→ patch count, area, and size-distribution statistics
```

对 binary mask 做 connected-component labeling 后，每个 connected component 被视为一个 candidate high-elevation patch。这些 patches 可能对应 bar-like 或 island-like bed structures，但由于没有 water level，本 notebook 不把它们解释为 confirmed islands。

每个 patch 的 area 使用 pixel count 表示：

```text
patch area = number of pixels in the connected component
```

如果之后获得 spatial resolution，可以将 pixel count 换算为真实面积。本 notebook 中的 area 默认以 pixels 为单位。

Connected-component labeling 后可能会产生 very small components。这些小 components 可能来自噪声，也可能是真实的小型 high-elevation patches。由于 RQ2 本身关注 patch count 和 size distribution，过强的 small-component filtering 可能会低估小 patches 的数量，并改变 size distribution。

因此，`MIN_PATCH_PIXELS` 不应被解释为物理面积阈值，而只是一个 optional size-filtering parameter。主分析应使用较保守的过滤设置，例如：

```text
MIN_PATCH_PIXELS = 5
```

并可以在 sensitivity check 中比较不同设置：

```text
MIN_PATCH_PIXELS = 0
MIN_PATCH_PIXELS = 5
MIN_PATCH_PIXELS = 20
```

如果主要趋势在不同 filtering settings 下保持相似，则说明结果对 small-component filtering 较稳定。如果差异明显，则需要在 discussion 中说明 patch count 和 small-patch statistics 对该参数敏感。

需要注意的是，multi-Otsu thresholding 仍然不是 physical waterline。它提供的是一个 data-driven operational boundary，用于从 bed-elevation field 中提取 candidate high-elevation patches。没有 water-level information 时，这些 patches 应被解释为 relatively high bed-elevation structures，而不是 confirmed exposed islands。


## 6. RQ2 metrics

每一帧保存以下指标：

* `patch_count`：candidate high-elevation patches 的数量
* `total_area`：所有 candidate patches 的总面积
* `area_fraction`：candidate patch area 占整帧总像素面积的比例
* `mean_area`：平均 patch 面积
* `median_area`：中位数 patch 面积
* `max_area`：最大 patch 面积
* `q75_area`：patch 面积的 75th percentile
* `q90_area`：patch 面积的 90th percentile

这些指标分别描述 patch 数量、总覆盖范围、典型 patch 大小，以及 size distribution 中较大 patches 的变化。最终报告中可以重点讨论：

* `patch_count`
* `total_area` 或 `area_fraction`
* `median_area`
* `q90_area` 或 `max_area`

`mean_area` 和 `q75_area` 可以作为补充。

结果解释时可以使用以下逻辑：

* `patch_count` 增加而 `median_area` 降低，表示 high-elevation structures 可能更 fragmented。
* `patch_count` 降低而 `median_area` 或 `max_area` 增加，表示 patches 可能合并成更大的 structures。
* `total_area` 或 `area_fraction` 增加，表示 candidate high-elevation regions 的总体覆盖范围增加。
* `q90_area` 或 `max_area` 增加，表示 large patches 在 size distribution 中变得更突出。

由于 RQ2 的 patch extraction 依赖一个 operational threshold，结果应和 RQ1 的 persistent homology metrics 一起解释，而不应单独作为真实 island boundaries 的证据。

## 7. RQ1: H0 persistent homology of high-elevation superlevel sets

RQ1 使用 **H0 persistent homology** 分析 high-elevation structures 的 topology。

在 persistent homology 中，**H0** 表示 connected components。本项目中，H0 features 对应 relatively high bed-elevation regions 形成的 connected components。

本分析关注 high-elevation **superlevel sets**：

```text
{ pixels where elevation >= threshold }
```

阈值较高时，只保留最高的 structure cores。阈值降低时，更多 high-elevation regions 被纳入，不同 components 可能扩张并合并。

与 RQ2 不同，persistent homology 不只检查一个 threshold。它追踪 components 在多个 threshold levels 下如何出现、持续和合并，因此可以减少对单一 threshold 的依赖。它还可以用 persistence values 区分 prominent components 和 weak/noisy components。

## 8. 使用 `-normalized_frame` 的原因

GUDHI 的 cubical persistence 默认计算 **sublevel-set persistence**：

```text
{ pixels where value <= threshold }
```

但本 notebook 需要分析 high-elevation **superlevel sets**：

```text
{ pixels where elevation >= threshold }
```

为了用 sublevel-set persistence 分析 high-elevation structures，notebook 对 normalized elevation field 取负：

```text
-normalized_frame
```

取负后，原本高的 elevation values 会变成低值。例如：

```text
original high elevation: 0.9
after negation: -0.9
```

这样，在 `-normalized_frame` 的 sublevel filtration 中，原本高的 regions 会更早进入 filtration。因此，对 `-normalized_frame` 做 H0 sublevel persistence，可以等价地分析原始 normalized frame 的 high-elevation superlevel-set behavior。

报告中可以简洁表述为：

```text
Because GUDHI computes sublevel-set cubical persistence by default, H0 persistence of high-elevation superlevel sets was implemented by applying cubical persistence to the negated normalized elevation field.
```

## 9. Birth, death, and persistence

每个 H0 component 对应一个 persistence interval，包括：

* `birth`
* `death`
* `persistence`

对于 H0：

* `birth` 表示一个 connected component 第一次出现；
* `death` 表示它与另一个 component 合并；
* `persistence` 表示它作为独立 component 持续的强度。

在代码实现中，GUDHI 输出 sublevel-set intervals。对 `-normalized_frame` 计算后，notebook 使用正的 persistence value：

```text
persistence = death - birth
```

解释时重点在 persistence 的含义：

* persistence 大：component 更突出、更独立；
* persistence 小：component 较弱，可能是小尺度结构或噪声。

Notebook 会清理 infinite intervals 和无效 intervals，只保留 positive persistence values。然后使用 persistence threshold，例如：

```text
PERSISTENCE_THRESHOLD = 0.05
```

这个 threshold 不是 elevation threshold，而是用于过滤低 persistence 的 weak topological features。

## 10. RQ1 metrics

每一帧保存以下指标：

* `h0_persistent_component_count`
* `h0_mean_persistence`
* `h0_total_persistence`
* `h0_max_persistence`

这些指标的含义如下：

* `h0_persistent_component_count` 高，表示有更多拓扑上显著的 high-elevation connected components。
* `h0_total_persistence` 高，表示整体 high-elevation topology 更强。
* `h0_max_persistence` 高，表示存在一个特别显著的 high-elevation component。
* `h0_mean_persistence` 高，表示 persistent components 平均更稳定、更不容易被噪声解释。

这些指标不直接测量 patch area。Patch area 和 size distribution 属于 RQ2；H0 persistence metrics 属于 RQ1，用于描述 high-elevation connected components 的 topological prominence。

## 11. Persistence diagram

Notebook 只选择少数 representative frames 画 persistence diagrams，不对每一帧都画图。

每一帧都可以计算一个 persistence diagram。如果数据有 662 帧，理论上可以得到 662 个 diagrams。实际展示时只选择几个 representative frames，例如 early frame、middle frame、late frame，或者 H0 metrics / patch metrics 比较有代表性的 frames。

Persistence diagram 中：

* x 轴是 `birth`
* y 轴是 `death`
* diagonal line 表示 `birth = death`
* 点离 diagonal 越远，`persistence` 越大

每个点代表一个 H0 connected component。远离 diagonal 的点表示更显著、更稳定的 high-elevation component。靠近 diagonal 的点通常代表短暂结构或噪声。

Persistence diagram 不直接显示 island 或 patch 的面积大小。它显示的是 topological persistence。Patch area 和 size distribution 由 RQ2 的 connected-component metrics 描述；persistence diagram 用于解释 RQ1 的 H0 topology。

## 12. 输出文件

Notebook 建议只生成少量核心输出，避免 outputs folder 过于混乱。

核心输出包括：

```text
outputs/rq1_h0_persistence_metrics.csv
outputs/rq2_candidate_patch_metrics.csv
outputs/rq1_h0_metrics_over_time.png
outputs/rq1_selected_persistence_diagrams.png
outputs/rq2_patch_metrics_over_time.png
outputs/rq2_selected_candidate_patch_masks.png
outputs/selected_normalized_heightmaps.png
outputs/selected_heightmap_and_patch_masks.png
outputs/rq2_otsu_thresholds_over_time.png
```

这些输出的作用如下：

* `rq2_candidate_patch_metrics.csv` 保存 RQ2 的 patch count、area 和 size distribution metrics。
* `rq2_patch_metrics_over_time.png` 展示 candidate patches 的数量和面积分布如何随时间变化。
* `rq2_selected_candidate_patch_masks.png` 展示 selected frames 中 threshold 提取出的 candidate patches。
* `rq1_h0_persistence_metrics.csv` 保存 RQ1 的 H0 persistence metrics。
* `rq1_h0_metrics_over_time.png` 展示 high-elevation H0 topology 如何随时间变化。
* `rq1_selected_persistence_diagrams.png` 展示 selected frames 的 H0 persistence diagrams 和 diagonal。
* `selected_normalized_heightmaps.png` 展示 selected frames 的 normalized elevation field。
* `selected_heightmap_and_patch_masks.png` 对比 selected frames 的 heightmap 和 extracted patch masks，用于检查 patch extraction 是否合理。
* `rq2_otsu_thresholds_over_time.png` 展示 multi-Otsu thresholds 和 area fraction 随时间变化，用于检查 patch area jumps 是否和 threshold changes 有关。

这些 outputs 覆盖了数据形态、threshold-based patch extraction、patch morphology metrics、H0 persistence metrics 和 representative persistence diagrams，足够支撑 RQ1/RQ2 的课程展示和 final report。

## 13. 不包括的内容

本 notebook 不包括：

* H1 channel loops
* bottleneck distance
* Wasserstein distance
* future prediction
* individual object tracking
* full island tracking
* every-frame persistence diagram visualization
* full augmented merge tree analysis

这些内容可能适合其他 research questions 或 future work，但不属于当前 notebook 的核心范围。

Individual island tracking 需要跨时间匹配同一个 object，这和当前的 per-frame morphology / per-frame topology analysis 不同。本 notebook 研究的是整体 high-elevation structure statistics 和 topology evolution，而不是追踪单个岛屿从一帧到下一帧的位置变化。

## 14. 与 final report 的对应关系

本 notebook 可以支持 final report 中以下部分。

### Dataset description

说明使用 `detrended.tiff`，数据 shape 为 `(time, y, x)`，每一帧是 2D detrended river-bed elevation field。

### Relevant features and research questions

说明本项目关注 relatively high bed-elevation structures，因为它们可能对应 bar-like 或 island-like structures。RQ1 关注 H0 topology，RQ2 关注 patch count、area 和 size distribution。

### TDA technique

说明使用 **H0 persistent homology of high-elevation superlevel sets**。由于数据是 gridded scalar field，因此使用 cubical persistence。

### Tool motivation

如果使用 GUDHI，可以写：

```text
GUDHI was used because it provides cubical persistence tools suitable for image-like gridded scalar fields. Since the elevation data are stored as raster frames, cubical complexes are more appropriate than point-cloud filtrations.
```

### Results and visualizations

可以使用：

* selected heightmaps
* selected patch masks
* RQ2 patch metrics over time
* RQ1 H0 metrics over time
* selected persistence diagrams with diagonal

### Discussion

可以讨论：

* candidate patches 是否变多或变少；
* high-elevation area 是否扩大；
* patch size distribution 是否偏向 fragmentation 或 consolidation；
* H0 persistent components 是否变多；
* total persistence 是否增强；
* RQ1 topology metrics 和 RQ2 morphology metrics 是否给出一致趋势。

### Limitations and future work

可以讨论：

* 没有 water level / flow depth，因此不能确认 true islands；
* RQ2 的 operational threshold 会影响 candidate patch extraction；
* percentile normalization 会强调 relative within-frame structure，可能削弱 absolute elevation magnitude changes；
* downsampling 可能丢失小尺度 structures；
* 本分析没有做 individual patch tracking；
* future work 可以包括 threshold sensitivity、global normalization comparison、diagram distances、object tracking 或 augmented merge tree analysis。
