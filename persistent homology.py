import numpy as np
import tifffile
import gudhi
import matplotlib.pyplot as plt
import os

# Create output folder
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
# 2. Persistent homology on a single frame
# ============================================================
def compute_persistence(frame):
    arr = frame.astype(np.float64)
    arr_norm = (arr - arr.min()) / (arr.max() - arr.min())
    cc = gudhi.CubicalComplex(top_dimensional_cells=arr_norm)
    persistence = cc.persistence()

    h0 = [(b, d) for dim, (b, d) in persistence if dim == 0 and d != float('inf')]
    h1 = [(b, d) for dim, (b, d) in persistence if dim == 1 and d != float('inf')]
    h0_inf = [(b, d) for dim, (b, d) in persistence if dim == 0 and d == float('inf')]
    return h0, h1, h0_inf, arr_norm


# ============================================================
# 3. Visualize and save single frame analysis
# ============================================================
def plot_single_frame(frame, t, threshold=0.01):
    h0, h1, h0_inf, arr_norm = compute_persistence(frame)

    h0_sig = [(b, d) for b, d in h0 if (d - b) > threshold]
    h1_sig = [(b, d) for b, d in h1 if (d - b) > threshold]

    fig, axes = plt.subplots(2, 2, figsize=(18, 10))
    fig.suptitle(f"Persistent Homology Analysis — t={t}", fontsize=15)

    # (a) Terrain
    ax = axes[0, 0]
    im = ax.imshow(arr_norm, cmap='jet', aspect='auto')
    ax.set_title(f"Detrended surface t={t}")
    plt.colorbar(im, ax=ax, label='Normalized elevation')

    # (b) Persistence Diagram
    ax = axes[0, 1]
    if h0:
        h0a = np.array(h0)
        ax.scatter(h0a[:, 0], h0a[:, 1], s=12, alpha=0.5, label=f'H0: {len(h0)}', c='blue')
    if h1:
        h1a = np.array(h1)
        ax.scatter(h1a[:, 0], h1a[:, 1], s=12, alpha=0.5, label=f'H1: {len(h1)}', c='red')
    ax.plot([0, 1], [0, 1], 'k--', alpha=0.3)
    ax.set_xlabel('Birth')
    ax.set_ylabel('Death')
    ax.set_title('Persistence Diagram')
    ax.legend()

    # (c) Barcode H0
    ax = axes[1, 0]
    h0_sorted = sorted(h0_sig, key=lambda x: x[1] - x[0], reverse=True)
    for i, (b, d) in enumerate(h0_sorted[:50]):
        ax.plot([b, d], [i, i], 'b-', linewidth=1.5)
    ax.set_xlabel('Filtration value')
    ax.set_ylabel('Feature index')
    ax.set_title(f'Barcode H0 — {len(h0_sig)} significant islands (persistence > {threshold})')

    # (d) Barcode H1
    ax = axes[1, 1]
    h1_sorted = sorted(h1_sig, key=lambda x: x[1] - x[0], reverse=True)
    for i, (b, d) in enumerate(h1_sorted[:50]):
        ax.plot([b, d], [i, i], 'r-', linewidth=1.5)
    ax.set_xlabel('Filtration value')
    ax.set_ylabel('Feature index')
    ax.set_title(f'Barcode H1 — {len(h1_sig)} significant loops (persistence > {threshold})')

    plt.tight_layout()
    plt.savefig(f"results/frame_t{t}_analysis.png", dpi=150, bbox_inches='tight')
    plt.show()

    print(f"\nt={t} Summary:")
    print(f"  H0 total: {len(h0)}, significant: {len(h0_sig)} (islands)")
    print(f"  H1 total: {len(h1)}, significant: {len(h1_sig)} (loops/channels)")


# Run on representative frames
for t in [0, 94, 188, 377, 566, 661]:
    plot_single_frame(frames[t], t)


# ============================================================
# 4. Time evolution across all 662 frames
# ============================================================
print("\nComputing persistence for all frames...")
threshold = 0.01
n_islands = []
n_loops = []
avg_persistence_h0 = []
avg_persistence_h1 = []

for i in range(frames.shape[0]):
    h0, h1, _, _ = compute_persistence(frames[i])
    h0_sig = [(b, d) for b, d in h0 if (d - b) > threshold]
    h1_sig = [(b, d) for b, d in h1 if (d - b) > threshold]

    n_islands.append(len(h0_sig))
    n_loops.append(len(h1_sig))
    avg_persistence_h0.append(np.mean([d - b for b, d in h0_sig]) if h0_sig else 0)
    avg_persistence_h1.append(np.mean([d - b for b, d in h1_sig]) if h1_sig else 0)

    if i % 50 == 0:
        print(f"  Frame {i}/{frames.shape[0]} done")

# Save time evolution plot
fig, axes = plt.subplots(2, 2, figsize=(16, 10))
fig.suptitle("Topological Evolution Over Time", fontsize=15)

axes[0, 0].plot(n_islands, 'b-', linewidth=0.8)
axes[0, 0].set_title("Number of significant islands (H0)")
axes[0, 0].set_xlabel("Time step")
axes[0, 0].set_ylabel("Count")

axes[0, 1].plot(n_loops, 'r-', linewidth=0.8)
axes[0, 1].set_title("Number of significant loops (H1)")
axes[0, 1].set_xlabel("Time step")
axes[0, 1].set_ylabel("Count")

axes[1, 0].plot(avg_persistence_h0, 'b-', linewidth=0.8)
axes[1, 0].set_title("Average persistence H0 (island significance)")
axes[1, 0].set_xlabel("Time step")
axes[1, 0].set_ylabel("Avg persistence")

axes[1, 1].plot(avg_persistence_h1, 'r-', linewidth=0.8)
axes[1, 1].set_title("Average persistence H1 (loop significance)")
axes[1, 1].set_xlabel("Time step")
axes[1, 1].set_ylabel("Avg persistence")

plt.tight_layout()
plt.savefig("results/time_evolution.png", dpi=150, bbox_inches='tight')
plt.show()

# Save raw data as CSV for later use
import csv
with open("results/topology_over_time.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["time_step", "n_islands_h0", "n_loops_h1", "avg_persistence_h0", "avg_persistence_h1"])
    for i in range(len(n_islands)):
        writer.writerow([i, n_islands[i], n_loops[i], avg_persistence_h0[i], avg_persistence_h1[i]])

print("\nAll results saved to ./results/")