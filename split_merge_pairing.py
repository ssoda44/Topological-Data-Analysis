import numpy as np
import tifffile
import matplotlib.pyplot as plt
from scipy import ndimage
import os
import csv

os.makedirs("results", exist_ok=True)

# Load data
data = tifffile.imread("detrended.tiff")
if data.ndim == 2:
    frames = data.reshape(-1, 160, 1600)
else:
    frames = data
print(f"Total frames: {frames.shape[0]}")


# ============================================================
# Split-Merge Pairing: find island lengths between split and merge
# ============================================================
def find_island_lengths(frame, threshold_percentile=50):
    """Track channel splits and merges, estimate island lengths."""
    arr = frame.astype(np.float64)
    threshold = np.percentile(arr, threshold_percentile)
    binary = (arr < threshold).astype(int)

    # Track number of channels per column
    n_channels = []
    for x in range(binary.shape[1]):
        col = binary[:, x]
        _, n = ndimage.label(col)
        n_channels.append(n)

    # Find split and merge positions
    splits = []
    merges = []
    for x in range(1, len(n_channels)):
        diff = n_channels[x] - n_channels[x - 1]
        if diff > 0:
            splits.append(x)
        elif diff < 0:
            merges.append(x)

    # Pair each split with the next merge to estimate island length
    island_lengths = []
    merge_idx = 0
    for s in splits:
        while merge_idx < len(merges) and merges[merge_idx] <= s:
            merge_idx += 1
        if merge_idx < len(merges):
            length = merges[merge_idx] - s
            island_lengths.append(length)
            merge_idx += 1

    return island_lengths, splits, merges


# Analyze representative frames
representative_frames = [94, 188, 377, 566, 661]

fig, axes = plt.subplots(2, 2, figsize=(16, 12))
fig.suptitle("Split-Merge Pairing: Island Length Analysis", fontsize=15)

# Plot 1: Island length distributions for different time steps
ax = axes[0, 0]
all_lengths_over_time = []
colors = ['#85B7EB', '#5DCAA5', '#F0997B', '#ED93B1', '#AFA9EC']

for i, t in enumerate(representative_frames):
    lengths, _, _ = find_island_lengths(frames[t])
    if lengths:
        ax.hist(lengths, bins=30, alpha=0.5, label=f't={t} (n={len(lengths)})',
                color=colors[i], edgecolor='white', linewidth=0.5)
    all_lengths_over_time.append((t, lengths))

ax.set_title("Island length distribution")
ax.set_xlabel("Island length (pixels)")
ax.set_ylabel("Count")
ax.legend(fontsize=9)

# Plot 2: Mean and median island length over time
ax = axes[0, 1]
sample_indices = list(range(0, frames.shape[0], 10))
mean_lengths = []
median_lengths = []
n_islands_paired = []

for idx, i in enumerate(sample_indices):
    lengths, _, _ = find_island_lengths(frames[i])
    if lengths:
        mean_lengths.append(np.mean(lengths))
        median_lengths.append(np.median(lengths))
    else:
        mean_lengths.append(0)
        median_lengths.append(0)
    n_islands_paired.append(len(lengths))

    if idx % 10 == 0:
        print(f"  {idx}/{len(sample_indices)} done (frame {i})")

ax.plot(sample_indices, mean_lengths, 'r-', linewidth=1, label='Mean length')
ax.plot(sample_indices, median_lengths, 'b-', linewidth=1, label='Median length')
ax.set_title("Island length over time")
ax.set_xlabel("Time step")
ax.set_ylabel("Length (pixels)")
ax.legend()
ax.grid(alpha=0.3)

# Plot 3: Number of paired islands over time
ax = axes[1, 0]
ax.plot(sample_indices, n_islands_paired, 'g-', linewidth=1)
ax.set_title("Number of split-merge paired islands")
ax.set_xlabel("Time step")
ax.set_ylabel("Count")
ax.grid(alpha=0.3)

# Plot 4: Island length by region for last frame
ax = axes[1, 1]
last_frame = frames[661]
arr = last_frame.astype(np.float64)
threshold = np.percentile(arr, 50)
binary = (arr < threshold).astype(int)

# Compute for each region
regions = {'source': (0, 533), 'middle': (533, 1066), 'mouth': (1066, 1600)}
for region_name, (x_start, x_end) in regions.items():
    region_binary = binary[:, x_start:x_end]
    region_frame = last_frame[:, x_start:x_end]
    lengths, _, _ = find_island_lengths(region_frame)
    if lengths:
        ax.hist(lengths, bins=20, alpha=0.5, label=f'{region_name} (n={len(lengths)})',
                edgecolor='white', linewidth=0.5)

ax.set_title("Island length by region (t=661)")
ax.set_xlabel("Island length (pixels)")
ax.set_ylabel("Count")
ax.legend()

plt.tight_layout()
plt.savefig("results/split_merge_pairing.png", dpi=150, bbox_inches='tight')
plt.show()
print("Saved: results/split_merge_pairing.png")

# Save CSV
with open("results/split_merge_pairing.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["time_step", "n_paired_islands", "mean_length", "median_length"])
    for i in range(len(sample_indices)):
        writer.writerow([sample_indices[i], n_islands_paired[i], mean_lengths[i], median_lengths[i]])
print("Saved: results/split_merge_pairing.csv")