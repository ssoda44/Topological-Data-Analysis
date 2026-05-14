# Topological Data Analysis of a Simulated Braided River

## Abstract

Braided rivers consist of multiple shifting channels separated by sediment bars. Their morphology is highly dynamic: bars can appear, merge, split, migrate, or disappear, while channels continuously reorganize. In this project, we study a simulated braided river heightmap dataset using topological data analysis. The dataset contains 662 time steps, each represented as a 1600 by 160 elevation map of the river bed. We focus on the detrended TIFF stack provided for the assignment.

Our main research question is how the number and strength of relevant bar-like structures evolve over time. We model each heightmap as a scalar field and compute 0-dimensional persistent homology of superlevel-set filtrations. In this setting, connected high-elevation components correspond to candidate bars or islands, and their persistence measures how robust they are across elevation thresholds. We implemented the H0 persistence computation ourselves using a union-find algorithm on the pixel grid. The analysis suggests that the river starts from a topologically simple state, rapidly develops many persistent bar-like structures, reaches a peak in complexity around frames 220-280, and later remains complex but more stable.

## 1. Dataset

The dataset represents Run 3 of a physics-based simulation of a braided sand-bed river. The original simulation is described by Schuurman, Marra, and Kleinhans (2013). For this project we used the processed TIFF version provided in the assignment:

- `baseline.tiff`: a single baseline height image of shape `160 x 1600`.
- `detrended.tiff`: a TIFF stack of shape `662 x 160 x 1600`.

Each of the 662 slices is a detrended elevation map, obtained by subtracting the same baseline image from the river-bed elevation at that time step. We used the complete temporal range of the processed dataset, but for the current exploratory run we sampled every 20th frame plus the final frame, resulting in 35 analyzed frames. Before computing persistence, each frame was robustly normalized using the 2nd and 98th percentiles and downsampled by a factor of 8, reducing each analyzed image to `20 x 200`. This made the computation fast enough for repeated experimentation while preserving the large-scale structure of the river.

The generated overview images are:

![Baseline heightmap](visualizations/baseline.png)

![Detrended preview](visualizations/detrended_preview.png)

## 2. Relevant Features and Research Questions

Braided rivers are characterized by the interaction between channels and bars. In an elevation map, bars usually appear as relatively high connected regions, while channels are lower regions that separate them. Relevant geometric and topological features therefore include:

- the number of connected high-elevation regions, interpreted as candidate bars;
- the persistence of these regions across elevation thresholds;
- spatial differences between upstream, middle, and downstream parts of the river;
- sudden changes in the persistence structure, which may indicate morphological events such as bar formation, merging, or channel reorganization.

The project focuses on four research questions.

**RQ1. How does the number of relevant bars change over time?**

We use persistent H0 classes of superlevel sets to count robust connected high-elevation regions. A high-persistence H0 class is interpreted as a relevant bar-like feature rather than a small local fluctuation.

**RQ2. Does the topological complexity differ along the river?**

Each frame is split into three equal sections along the long axis: upstream-left, middle, and downstream-right. We compute the same persistence summaries for each section to compare the spatial distribution of bar-like structures.

**RQ3. How does the overall topological complexity evolve?**

For each sampled frame, we compute summary statistics from the H0 persistence diagram: number of relevant features, total persistence, maximum persistence, mean persistence, and persistence entropy.

**RQ4. Can we detect major morphological changes over time?**

We compare consecutive sampled frames by computing a Wasserstein distance between their relevant H0 lifetime distributions. Peaks in this signal indicate time intervals where the topology changes more strongly.

## 3. Related Work

Schuurman, Marra, and Kleinhans (2013) introduced the physics-based simulation used to generate this dataset. Their work studies bar pattern formation, dynamics, and sensitivity in large braided sand-bed rivers. The paper shows that a numerical model can reproduce many morphological characteristics of braided rivers, although long-term prediction remains difficult. This motivates our use of time-dependent summaries: rather than attempting to predict individual bars, we study how global topological complexity changes over the simulation.

Kleinhans et al. (2017) studied a closely related problem: extracting representative networks for braided rivers from terrain data. Their method uses Morse-Smale complexes, persistence, and network extraction on polyhedral terrain. Compared with their channel-network approach, our project uses a simpler topological object, H0 persistent homology, to quantify bar-like high-elevation regions over time. This choice is suitable for a course project because it is interpretable, implementable from scratch, and directly connected to the research questions.

Persistent homology is a standard TDA method for studying multiscale topological features. Instead of choosing one fixed threshold, it tracks how topological features appear and disappear throughout a filtration. For scalar fields such as terrain heightmaps, this is especially useful because different bars and channels may be visible at different elevation levels.

## 4. Method

### 4.1 Superlevel-Set Filtration

Let `h_t(x, y)` be the normalized detrended height value at pixel `(x, y)` in frame `t`. For a threshold `a`, we define the superlevel set

`X_t(a) = {(x, y) | h_t(x, y) >= a}`.

Starting from high thresholds and gradually decreasing the threshold, new connected components appear near local maxima. These components represent candidate high regions of the river bed. When two components merge, the younger component dies. The lifetime of a component is

`persistence = birth height - death height`.

A component with large persistence remains visible across a wide range of thresholds and is therefore treated as a relevant bar-like feature.

### 4.2 H0 Persistent Homology

We compute 0-dimensional persistent homology on the pixel grid using 4-neighbour connectivity. Pixels are processed from highest to lowest value. When a pixel is activated, it creates a new component. If it touches active neighbouring pixels, the corresponding components are merged. The component with the higher birth value survives, while the other component dies at the current threshold.

This produces finite H0 persistence pairs `(birth, death)`. The global component that survives until the end is essential and is not included in the finite-pair summary. In the current analysis, a feature is counted as relevant if its persistence is at least `0.10` after robust normalization.

### 4.3 Spatial Sections

To compare different parts of the river, each downsampled frame is divided into three equal vertical sections along the long axis. The same H0 persistence pipeline is applied to each section independently. This gives spatially resolved summaries of bar-like complexity.

### 4.4 Change Signal

For each pair of consecutive sampled frames, we compare the distributions of relevant H0 lifetimes. The current implementation uses `scipy.stats.wasserstein_distance` when available. This is not a full bottleneck or Wasserstein distance between persistence diagrams, but it provides a simple and interpretable signal of changes in the persistence structure.

## 5. Implementation

The analysis was implemented in Python in `braided river.py`. The main tools were:

- `tifffile` for reading the TIFF stack page by page;
- `numpy` for array processing and normalization;
- `matplotlib` for visualizations;
- `scipy.stats.wasserstein_distance` for the lifetime-based change signal;
- a custom union-find implementation for H0 persistent homology.

We originally attempted to memory-map the large TIFF stack, but the TIFF file was not memory-mappable. Therefore the final implementation reads frames page by page using `tifffile.TiffFile`, which avoids loading the full stack into memory. Another practical issue was the computational cost of processing a `160 x 1600` grid for many frames. To keep the analysis feasible, the default run uses downsampling by a factor of 8 and analyzes every 20th frame. The script supports denser analyses through command-line parameters, for example:

```powershell
python braided river.py --frame-step 5 --downsample 4
```

For the full temporal sampling with the same downsampling:

```powershell
python braided river.py --frame-step 1 --downsample 8
```

## 6. Results

The current run analyzed 35 sampled frames with:

- frame step: `20`;
- downsampling factor: `8`;
- normalization: robust percentile normalization;
- relevant persistence threshold: `0.10`.

The main output files are:

- `visualizations/tda_metrics.csv`;
- `visualizations/section_metrics.csv`;
- `visualizations/change_signal.csv`;
- `visualizations/tda_metrics_over_time.png`;
- `visualizations/section_comparison.png`;
- `visualizations/topological_change_signal.png`;
- `visualizations/representative_persistence_diagrams.png`.

### 6.1 Evolution of Bar-Like Features

The number of relevant H0 features increases strongly during the early part of the simulation. Frame 0 contains no relevant finite H0 pairs, which is expected because the first frame is nearly flat after detrending. By frame 100, the analysis detects 33 relevant features. The number continues to rise and reaches its maximum around frames 220-280.

The maximum number of relevant features in the current run is 172 at frame 240. Nearby frames also show high complexity: frame 220 has 171 relevant features, frame 260 has 169, and frame 280 has 166. After this peak, the number of relevant features decreases but remains high. At the final frame 661, the analysis still detects 91 relevant features.

![TDA metrics over time](visualizations/tda_metrics_over_time.png)

This suggests three broad phases:

- Early phase, frames 0-200: average 37.4 relevant features.
- Middle phase, frames 220-400: average 141.4 relevant features.
- Late phase, frames 420-661: average 94.1 relevant features.

The same trend is visible in total persistence and persistence entropy. Total persistence peaks at 30.26 around frame 220, while persistence entropy reaches 5.06 around frame 240. This indicates that the middle part of the simulation has both many features and a broad distribution of feature lifetimes.

### 6.2 Spatial Comparison

The section analysis shows that all three parts of the river develop persistent bar-like structures, but the downstream-right section has the highest average number of relevant features in the current run:

| Section | Average relevant features | Maximum relevant features | Average total persistence |
|---|---:|---:|---:|
| upstream-left | 29.4 | 49 | 7.55 |
| middle | 28.4 | 66 | 5.64 |
| downstream-right | 32.9 | 76 | 6.03 |

![Section comparison](visualizations/section_comparison.png)

The downstream-right section has the largest average count and maximum count of relevant H0 features. The upstream-left section has the largest average total persistence. This may indicate that the downstream side contains more separate bar-like components, while upstream structures are slightly fewer but more persistent. Because the assignment data does not explicitly label flow direction in the TIFF file, this interpretation should be treated carefully; the labels describe positions along the image axis used in the analysis.

### 6.3 Change Signal

The lifetime-based Wasserstein signal highlights intervals where the persistence structure changes most strongly. The largest value occurs at frame 60, with a distance of approximately 0.140. Other relatively large changes occur near frames 100, 120, 180, and 200.

![Topological change signal](visualizations/topological_change_signal.png)

These peaks mainly occur during the early-to-middle transition, when the river changes from a simple initial morphology into a more braided state. Later in the simulation, the change signal becomes smaller, suggesting that the river remains dynamic but fluctuates around a more established braided pattern.

### 6.4 Representative Persistence Diagrams

The representative diagrams show how the distribution of H0 points changes across the simulation. Early frames have few or no high-persistence features, while middle and late frames contain many points far from the diagonal. Points far from the diagonal represent components with long lifetimes and are interpreted as robust bar-like structures.

![Representative persistence diagrams](visualizations/representative_persistence_diagrams.png)

## 7. Discussion

The results support the idea that the simulated braided river undergoes a clear topological development. The initial state is nearly flat after detrending and has no robust high-elevation connected components. As the simulation progresses, local maxima and connected high regions emerge, corresponding to the formation of bars. The rapid increase in relevant H0 features during the first 200 frames suggests that the river develops a braided morphology relatively quickly.

The peak around frames 220-280 is especially interesting. At this stage, the river has the largest number of persistent high-elevation components and the highest persistence entropy. This indicates not only many bars, but also a diverse set of bars with different persistence values. After the peak, the number of relevant features decreases but does not return to the early low values. A possible interpretation is that the river reaches a more mature braided pattern, where bars and channels continue to evolve but the overall level of complexity becomes more stable.

The spatial comparison suggests that the complexity is not uniformly distributed along the image axis. The downstream-right section has the largest number of relevant components, while the upstream-left section has slightly higher average total persistence. This could point to differences between areas with many smaller bars and areas with fewer but stronger bars. However, this conclusion depends on the mapping between image coordinates and physical river direction, so it should be validated with dataset documentation or visual inspection.

## 8. Limitations

There are several limitations to the current analysis.

First, H0 persistent homology of superlevel sets detects connected high regions, not geological bars directly. Some detected components may correspond to noise, small ridges, or artifacts of normalization and downsampling. We reduce this problem using a persistence threshold, but the threshold remains a modelling choice.

Second, the analysis uses downsampled frames. Downsampling makes the computation faster and emphasizes large structures, but it may remove small bars or narrow channels. A future run with `--downsample 4` or full resolution on selected frames would help assess the sensitivity of the results.

Third, the current change signal compares only lifetime distributions rather than full persistence diagrams. This loses information about exact birth and death coordinates. A more complete comparison could use bottleneck distance or Wasserstein distance between full diagrams.

Fourth, the current method focuses on bars rather than channels. Channels could be studied with sublevel-set filtrations, because they correspond to low-elevation regions. This would provide a complementary view of river evolution.

Finally, Morse-Smale complexes or Reeb graphs would describe channel networks more directly. These methods are more complex to implement, but they would connect more closely to the related work on representative networks for braided rivers.

## 9. Future Work

Several extensions would strengthen the project:

- run a denser temporal analysis using `--frame-step 5` or `--frame-step 1`;
- perform a sensitivity analysis over persistence thresholds such as `0.05`, `0.10`, and `0.15`;
- compare downsampling factors `4` and `8`;
- add sublevel-set H0 persistence to study channels;
- compute H1 persistence to investigate loop-like structures;
- compare selected frames with a Morse-Smale complex or Reeb graph method;
- validate whether detected high-persistence components correspond visually to meaningful bars.

## 10. Conclusion

This project applies topological data analysis to a simulated braided river heightmap time series. By implementing H0 persistent homology for superlevel sets, we obtain interpretable summaries of bar-like high-elevation structures over time. The results show a transition from an initially simple morphology to a highly braided state, with peak topological complexity around frames 220-280. Later frames remain complex but appear more stable according to the lifetime-based change signal.

The method is simple, transparent, and directly connected to the geomorphological interpretation of bars. Although it does not extract full channel networks, it provides a useful quantitative first step toward understanding the temporal evolution of braided river morphology.

## References

Schuurman, F., Marra, W. A., and Kleinhans, M. G. (2013). *Physics-based modeling of large braided sand-bed rivers: Bar pattern formation, dynamics, and sensitivity*. Journal of Geophysical Research: Earth Surface, 118(4), 2509-2527. DOI: [10.1002/2013JF002896](https://doi.org/10.1002/2013JF002896).

Kleinhans, M., van Kreveld, M., Ophelders, T., Sonke, W., Speckmann, B., and Verbeek, K. (2017). *Computing Representative Networks for Braided Rivers*. Proceedings of the 33rd International Symposium on Computational Geometry (SoCG 2017), 48:1-48:16. DOI: [10.4230/LIPIcs.SoCG.2017.48](https://doi.org/10.4230/LIPIcs.SoCG.2017.48).

Edelsbrunner, H., Letscher, D., and Zomorodian, A. (2002). *Topological persistence and simplification*. Discrete & Computational Geometry, 28, 511-533.

Edelsbrunner, H. and Harer, J. (2010). *Computational Topology: An Introduction*. American Mathematical Society.
