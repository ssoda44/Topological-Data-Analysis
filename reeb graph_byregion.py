import numpy as np
import tifffile
import matplotlib.pyplot as plt
from scipy import ndimage
import os

os.makedirs("results", exist_ok=True)

# ============================================================
# 1. Load data
# ============================================================
data = tifffile.imread("detrended.tiff")
if data.ndim == 2:
    frames = data.reshape(-1, 160, 1600)
else:
    frames = data
print(f"Total frames: {frames.shape[0]}, each: {frames.shape[1]}x{frames.shape[2]}")


# ============================================================
# 2. Build Reeb graph from one frame
# ============================================================
def build_reeb_graph(frame, threshold_percentile=50):
    """
    Build a Reeb graph by scanning columns left to right.
    - Below threshold = water (channel)
    - Above threshold = land (island/bar)
    Returns: nodes list, edges list, split/merge counts
    """
    arr = frame.astype(np.float64)
    threshold = np.percentile(arr, threshold_percentile)
    binary = (arr < threshold).astype(int)  # 1 = water, 0 = land

    nodes = []  # (x, y_center, component_id)
    edges = []  # (node_i, node_j)
    splits = []  # x positions where channels split
    merges = []  # x positions where channels merge

    prev_components = []  # list of (y_min, y_max, node_id) for previous column

    node_id = 0

    for x in range(0, arr.shape[1], 2):  # sample every 2 pixels for speed
        col = binary[:, x]

        # Find connected water segments in this column
        labeled, n_features = ndimage.label(col)
        curr_components = []

        for seg_id in range(1, n_features + 1):
            ys = np.where(labeled == seg_id)[0]
            if len(ys) < 3:  # 加这一行：宽度不到3个像素的不算河道
                continue
            y_min, y_max = ys.min(), ys.max()
            y_center = (y_min + y_max) / 2
            nodes.append((x, y_center, node_id))
            curr_components.append((y_min, y_max, node_id))
            node_id += 1

        # Connect to previous column components (check overlap)
        if prev_components:
            for p_ymin, p_ymax, p_id in prev_components:
                connected_to = []
                for c_ymin, c_ymax, c_id in curr_components:
                    # Check if segments overlap vertically
                    if c_ymin <= p_ymax + 2 and c_ymax >= p_ymin - 2:
                        edges.append((p_id, c_id))
                        connected_to.append(c_id)

                # One prev -> multiple curr = SPLIT (channel branching)
                if len(connected_to) > 1:
                    splits.append(x)

            for c_ymin, c_ymax, c_id in curr_components:
                connected_from = []
                for p_ymin, p_ymax, p_id in prev_components:
                    if c_ymin <= p_ymax + 2 and c_ymax >= p_ymin - 2:
                        connected_from.append(p_id)

                # Multiple prev -> one curr = MERGE (channels joining)
                if len(connected_from) > 1:
                    merges.append(x)

        prev_components = curr_components

    return nodes, edges, splits, merges, binary, threshold


# ============================================================
# 3. Visualize Reeb graph for a single frame
# ============================================================
def plot_reeb_graph(frame, t, threshold_percentile=50):
    nodes, edges, splits, merges, binary, threshold = build_reeb_graph(frame, threshold_percentile)

    fig, axes = plt.subplots(3, 1, figsize=(18, 14))
    fig.suptitle(f"Reeb Graph Analysis — t={t}", fontsize=15)

    # (a) Original terrain with jet colormap
    ax = axes[0]
    arr = frame.astype(np.float64)
    arr_norm = (arr - arr.min()) / (arr.max() - arr.min())
    im = ax.imshow(arr_norm, cmap='jet', aspect='auto')
    ax.set_title(f"Detrended surface t={t}")
    plt.colorbar(im, ax=ax, label='Normalized elevation')

    # (b) Binary channel mask + Reeb graph overlay
    ax = axes[1]
    ax.imshow(binary, cmap='Blues', aspect='auto', alpha=0.3)

    # Draw Reeb graph edges
    node_dict = {n[2]: (n[0], n[1]) for n in nodes}
    for e in edges:
        x1, y1 = node_dict[e[0]]
        x2, y2 = node_dict[e[1]]
        ax.plot([x1, x2], [y1, y2], 'k-', linewidth=0.3, alpha=0.4)

    # Mark splits (red) and merges (blue)
    split_xs = list(set(splits))
    merge_xs = list(set(merges))

    for sx in split_xs:
        ax.axvline(x=sx, color='red', alpha=0.05, linewidth=0.5)
    for mx in merge_xs:
        ax.axvline(x=mx, color='blue', alpha=0.05, linewidth=0.5)

    ax.set_title(f"Reeb graph overlay — {len(list(set(splits)))} split positions, {len(list(set(merges)))} merge positions")

    # (c) Split/merge density along river length
    ax = axes[2]
    bin_width = 50
    x_bins = np.arange(0, 1600, bin_width)
    split_hist = np.zeros(len(x_bins))
    merge_hist = np.zeros(len(x_bins))

    for sx in splits:
        idx = min(sx // bin_width, len(split_hist) - 1)
        split_hist[idx] += 1
    for mx in merges:
        idx = min(mx // bin_width, len(merge_hist) - 1)
        merge_hist[idx] += 1

    ax.bar(x_bins, split_hist, width=bin_width * 0.4, color='red', alpha=0.6, label='Splits (branching)')
    ax.bar(x_bins + bin_width * 0.4, merge_hist, width=bin_width * 0.4, color='blue', alpha=0.6, label='Merges (joining)')
    ax.set_xlabel('Position along river (x)')
    ax.set_ylabel('Count')
    ax.set_title('Channel split/merge density along river (upstream → downstream)')
    ax.legend()

    plt.tight_layout()
    plt.savefig(f"results/reeb_t{t}.png", dpi=150, bbox_inches='tight')
    plt.show()

    print(f"\nt={t} Reeb Graph Summary:")
    print(f"  Total nodes: {len(nodes)}")
    print(f"  Total edges: {len(edges)}")
    print(f"  Split events: {len(splits)} at {len(set(splits))} unique positions")
    print(f"  Merge events: {len(merges)} at {len(set(merges))} unique positions")
    print(f"  Threshold (percentile {threshold_percentile}): {threshold:.2f}")

    return len(splits), len(merges)


# Run on representative frames
for t in [0, 94, 188, 377, 566, 661]:
    plot_reeb_graph(frames[t], t)


# ============================================================
# 4. Time evolution of channel complexity
# ============================================================
print("\nComputing Reeb graph stats over time (sampled)...")
sample_indices = list(range(0, frames.shape[0], 10))
all_splits = []
all_merges = []
n_channels = []

for idx, i in enumerate(sample_indices):
    nodes, edges, splits, merges, binary, _ = build_reeb_graph(frames[i])
    all_splits.append(len(splits))
    all_merges.append(len(merges))

    # Count average number of channels per column
    channel_counts = []
    for x in range(0, frames[i].shape[1], 10):
        col = binary[:, x]
        _, n = ndimage.label(col)
        channel_counts.append(n)
    n_channels.append(np.mean(channel_counts))

    if idx % 10 == 0:
        print(f"  {idx}/{len(sample_indices)} done (frame {i})")

print("Done!")

# Plot time evolution
fig, axes = plt.subplots(1, 3, figsize=(18, 5))
fig.suptitle("Channel Structure Evolution Over Time", fontsize=15)

axes[0].plot(sample_indices, all_splits, 'r-', linewidth=0.8)
axes[0].set_title("Split events per frame")
axes[0].set_xlabel("Time step")
axes[0].set_ylabel("Count")

axes[1].plot(sample_indices, all_merges, 'b-', linewidth=0.8)
axes[1].set_title("Merge events per frame")
axes[1].set_xlabel("Time step")
axes[1].set_ylabel("Count")

axes[2].plot(sample_indices, n_channels, 'g-', linewidth=0.8)
axes[2].set_title("Average channels per cross-section")
axes[2].set_xlabel("Time step")
axes[2].set_ylabel("Avg count")

plt.tight_layout()
plt.savefig("results/reeb_time_evolution.png", dpi=150, bbox_inches='tight')
plt.show()

# ============================================================
# 5. Split/Merge by Region (source / middle / mouth)
# ============================================================
print("\nComputing Reeb graph by region...")

def build_reeb_graph_region(frame, x_start, x_end, threshold_percentile=50):
    """Build Reeb graph for a sub-region of the frame."""
    region = frame[:, x_start:x_end]
    return build_reeb_graph(region, threshold_percentile)

sample_indices_region = list(range(0, frames.shape[0], 10))
source_splits, source_merges, source_channels = [], [], []
middle_splits, middle_merges, middle_channels = [], [], []
mouth_splits, mouth_merges, mouth_channels = [], [], []

for idx, i in enumerate(sample_indices_region):
    for region_name, x_start, x_end, s_list, m_list, c_list in [
        ('source', 0, 533, source_splits, source_merges, source_channels),
        ('middle', 533, 1066, middle_splits, middle_merges, middle_channels),
        ('mouth', 1066, 1600, mouth_splits, mouth_merges, mouth_channels),
    ]:
        nodes, edges, splits, merges, binary, _ = build_reeb_graph(frames[i][:, x_start:x_end])
        s_list.append(len(splits))
        m_list.append(len(merges))

        channel_counts = []
        for x in range(0, x_end - x_start, 10):
            col = binary[:, x]
            _, n = ndimage.label(col)
            channel_counts.append(n)
        c_list.append(np.mean(channel_counts))

    if idx % 10 == 0:
        print(f"  {idx}/{len(sample_indices_region)} done (frame {i})")

print("Done!")

# Plot regional comparison
fig, axes = plt.subplots(2, 3, figsize=(20, 10))
fig.suptitle("Channel Structure by Region Over Time", fontsize=15)

# Row 1: Split events
axes[0, 0].plot(sample_indices_region, source_splits, 'b-', linewidth=0.8, label='source')
axes[0, 0].plot(sample_indices_region, middle_splits, color='orange', linewidth=0.8, label='middle')
axes[0, 0].plot(sample_indices_region, mouth_splits, 'g-', linewidth=0.8, label='mouth')
axes[0, 0].set_title("Split events by region")
axes[0, 0].set_xlabel("Time step")
axes[0, 0].set_ylabel("Count")
axes[0, 0].legend()
axes[0, 0].grid(alpha=0.3)

# Row 1: Merge events
axes[0, 1].plot(sample_indices_region, source_merges, 'b-', linewidth=0.8, label='source')
axes[0, 1].plot(sample_indices_region, middle_merges, color='orange', linewidth=0.8, label='middle')
axes[0, 1].plot(sample_indices_region, mouth_merges, 'g-', linewidth=0.8, label='mouth')
axes[0, 1].set_title("Merge events by region")
axes[0, 1].set_xlabel("Time step")
axes[0, 1].set_ylabel("Count")
axes[0, 1].legend()
axes[0, 1].grid(alpha=0.3)

# Row 1: Average channels
axes[0, 2].plot(sample_indices_region, source_channels, 'b-', linewidth=0.8, label='source')
axes[0, 2].plot(sample_indices_region, middle_channels, color='orange', linewidth=0.8, label='middle')
axes[0, 2].plot(sample_indices_region, mouth_channels, 'g-', linewidth=0.8, label='mouth')
axes[0, 2].set_title("Avg channels per cross-section by region")
axes[0, 2].set_xlabel("Time step")
axes[0, 2].set_ylabel("Avg count")
axes[0, 2].legend()
axes[0, 2].grid(alpha=0.3)

# Row 2: Merge/Split ratio (how much merging dominates)
source_ratio = [m / s if s > 0 else 0 for s, m in zip(source_splits, source_merges)]
middle_ratio = [m / s if s > 0 else 0 for s, m in zip(middle_splits, middle_merges)]
mouth_ratio = [m / s if s > 0 else 0 for s, m in zip(mouth_splits, mouth_merges)]

axes[1, 0].plot(sample_indices_region, source_ratio, 'b-', linewidth=0.8, label='source')
axes[1, 0].plot(sample_indices_region, middle_ratio, color='orange', linewidth=0.8, label='middle')
axes[1, 0].plot(sample_indices_region, mouth_ratio, 'g-', linewidth=0.8, label='mouth')
axes[1, 0].axhline(y=1.0, color='gray', linestyle='--', alpha=0.5, label='ratio=1')
axes[1, 0].set_title("Merge/Split ratio by region")
axes[1, 0].set_xlabel("Time step")
axes[1, 0].set_ylabel("Merge/Split ratio")
axes[1, 0].legend()
axes[1, 0].grid(alpha=0.3)

# Row 2: Early phase zoom (t=0-100)
mask = [i for i, t in enumerate(sample_indices_region) if t <= 100]
axes[1, 1].plot([sample_indices_region[i] for i in mask], [source_channels[i] for i in mask], 'b-o', linewidth=1, markersize=3, label='source')
axes[1, 1].plot([sample_indices_region[i] for i in mask], [middle_channels[i] for i in mask], color='orange', linestyle='-', marker='o', linewidth=1, markersize=3, label='middle')
axes[1, 1].plot([sample_indices_region[i] for i in mask], [mouth_channels[i] for i in mask], 'g-o', linewidth=1, markersize=3, label='mouth')
axes[1, 1].set_title("Early phase zoom: channels (t=0-100)")
axes[1, 1].set_xlabel("Time step")
axes[1, 1].set_ylabel("Avg channels")
axes[1, 1].legend()
axes[1, 1].grid(alpha=0.3)

# Row 2: Early phase zoom splits
axes[1, 2].plot([sample_indices_region[i] for i in mask], [source_splits[i] for i in mask], 'b-o', linewidth=1, markersize=3, label='source')
axes[1, 2].plot([sample_indices_region[i] for i in mask], [middle_splits[i] for i in mask], color='orange', linestyle='-', marker='o', linewidth=1, markersize=3, label='middle')
axes[1, 2].plot([sample_indices_region[i] for i in mask], [mouth_splits[i] for i in mask], 'g-o', linewidth=1, markersize=3, label='mouth')
axes[1, 2].set_title("Early phase zoom: splits (t=0-100)")
axes[1, 2].set_xlabel("Time step")
axes[1, 2].set_ylabel("Split count")
axes[1, 2].legend()
axes[1, 2].grid(alpha=0.3)

plt.tight_layout()
plt.savefig("results/reeb_by_region.png", dpi=150, bbox_inches='tight')
plt.show()
print("Saved: results/reeb_by_region.png")

# Save regional CSV
import csv
with open("results/reeb_by_region.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["time_step", "source_splits", "source_merges", "source_channels",
                     "middle_splits", "middle_merges", "middle_channels",
                     "mouth_splits", "mouth_merges", "mouth_channels"])
    for i in range(len(sample_indices_region)):
        writer.writerow([sample_indices_region[i],
                         source_splits[i], source_merges[i], source_channels[i],
                         middle_splits[i], middle_merges[i], middle_channels[i],
                         mouth_splits[i], mouth_merges[i], mouth_channels[i]])
print("Saved: results/reeb_by_region.csv")


# Save CSV
'''import csv
with open("results/reeb_over_time.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["time_step", "split_events", "merge_events", "avg_channels"])
    for i in range(len(sample_indices)):
        writer.writerow([sample_indices[i], all_splits[i], all_merges[i], n_channels[i]])
print("Saved: results/reeb_over_time.csv")'''