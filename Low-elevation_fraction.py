import numpy as np
import tifffile
import matplotlib.pyplot as plt
import os
import csv

from scipy import ndimage

os.makedirs("results", exist_ok=True)

# Load data
data = tifffile.imread("detrended.tiff")
if data.ndim == 2:
    frames = data.reshape(-1, 160, 1600)
else:
    frames = data
print(f"Total frames: {frames.shape[0]}")

# ============================================================
# Wet Fraction Heatmap: fraction of each column that is "water"
# ============================================================
sample_indices = list(range(0, frames.shape[0], 5))  # every 5 frames
heatmap = np.zeros((len(sample_indices), frames.shape[2]))

for idx, i in enumerate(sample_indices):
    arr = frames[i].astype(np.float64)
    threshold = np.percentile(arr, 50)
    binary = (arr < threshold).astype(int)

    # 过滤掉面积小于10像素的连通区域
    labeled, n = ndimage.label(binary)
    for seg_id in range(1, n + 1):
        if np.sum(labeled == seg_id) < 10:
            binary[labeled == seg_id] = 0

    heatmap[idx, :] = binary.mean(axis=0)

    if idx % 20 == 0:
        print(f"  {idx}/{len(sample_indices)} done (frame {i})")

print("Done!")

# Plot heatmap
fig, axes = plt.subplots(2, 1, figsize=(18, 10))

im = axes[0].imshow(heatmap, aspect='auto', cmap='Blues',
                     extent=[0, 1600, sample_indices[-1], sample_indices[0]])
axes[0].set_title("Low-elevation Fraction Heatmap (time × position)", fontsize=14)
axes[0].set_xlabel("Position along river (x)")
axes[0].set_ylabel("Time step")
plt.colorbar(im, ax=axes[0], label='Low-elevation fraction')

# Plot average wet fraction by region over time
source_wf = heatmap[:, :533].mean(axis=1)
middle_wf = heatmap[:, 533:1066].mean(axis=1)
mouth_wf = heatmap[:, 1066:].mean(axis=1)

axes[1].plot(sample_indices, source_wf, 'b-', linewidth=1, label='source (upstream)')
axes[1].plot(sample_indices, middle_wf, color='orange', linewidth=1, label='middle')
axes[1].plot(sample_indices, mouth_wf, 'g-', linewidth=1, label='mouth (downstream)')
axes[1].set_title("Average Low-elevation Fraction by Region Over Time", fontsize=14)
axes[1].set_ylabel("Low-elevation fraction")
axes[1].set_xlabel("Time step")
axes[1].legend()
axes[1].grid(alpha=0.3)

plt.tight_layout()
plt.savefig("results/Low-elevation_fraction.png", dpi=150, bbox_inches='tight')
plt.show()
print("Saved: results/Low-elevation_fraction.png")

# Save CSV
with open("results/Low-elevation_fraction.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["time_step", "source_wf", "middle_wf", "mouth_wf"])
    for i in range(len(sample_indices)):
        writer.writerow([sample_indices[i], source_wf[i], middle_wf[i], mouth_wf[i]])
print("Saved: results/Low-elevation_fraction.csv")