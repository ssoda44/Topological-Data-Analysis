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
# Braiding Index: average number of active channels per cross-section
# ============================================================
sample_indices = list(range(0, frames.shape[0], 10))
braiding_indices = []
braiding_per_position = []  # for spatial analysis

for idx, i in enumerate(sample_indices):
    arr = frames[i].astype(np.float64)
    threshold = np.percentile(arr, 50)
    binary = (arr < threshold).astype(int)

    channels_per_col = []
    for x in range(binary.shape[1]):
        col = binary[:, x]
        labeled, n = ndimage.label(col)
        # 只数宽度>=3的河道
        real_channels = 0
        for seg_id in range(1, n + 1):
            if np.sum(labeled == seg_id) >= 3:
                real_channels += 1
        channels_per_col.append(real_channels)

    if idx % 10 == 0:
        print(f"  {idx}/{len(sample_indices)} done (frame {i})")

print("Done!")

# Plot 1: Braiding index over time
fig, axes = plt.subplots(2, 1, figsize=(16, 10))

axes[0].plot(sample_indices, braiding_indices, 'g-', linewidth=1)
axes[0].set_title("Braiding Index Over Time", fontsize=14)
axes[0].set_xlabel("Time step")
axes[0].set_ylabel("Average channels per cross-section")
axes[0].grid(alpha=0.3)

# Plot 2: Braiding index by region (source / middle / mouth)
source_bi = [np.mean(bp[:533]) for bp in braiding_per_position]
middle_bi = [np.mean(bp[533:1066]) for bp in braiding_per_position]
mouth_bi = [np.mean(bp[1066:]) for bp in braiding_per_position]

axes[1].plot(sample_indices, source_bi, 'b-', linewidth=1, label='source (upstream)')
axes[1].plot(sample_indices, middle_bi, 'orange', linewidth=1, label='middle')
axes[1].plot(sample_indices, mouth_bi, 'g-', linewidth=1, label='mouth (downstream)')
axes[1].set_title("Braiding Index by Region", fontsize=14)
axes[1].set_xlabel("Time step")
axes[1].set_ylabel("Average channels per cross-section")
axes[1].legend()
axes[1].grid(alpha=0.3)

plt.tight_layout()
plt.savefig("results/braiding_index.png", dpi=150, bbox_inches='tight')
plt.show()
print("Saved: results/braiding_index.png")

# Save CSV
with open("results/braiding_index.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["time_step", "braiding_index", "source_bi", "middle_bi", "mouth_bi"])
    for i in range(len(sample_indices)):
        writer.writerow([sample_indices[i], braiding_indices[i], source_bi[i], middle_bi[i], mouth_bi[i]])
print("Saved: results/braiding_index.csv")