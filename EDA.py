import numpy as np
import tifffile as tiff
import matplotlib
import csv
import math
from pathlib import Path

matplotlib.use("Agg")
import matplotlib.pyplot as plt

try:
    from scipy import ndimage as ndi
except ImportError:
    ndi = None

try:
    import gudhi as gd
except ImportError:
    gd = None


TIFF_PATH = "detrended.tiff"
BASELINE_PATH = "baseline.tiff"
OUTPUT_DIR = Path("tda_outputs")

# If lower detrended values correspond to channels, this mask highlights channels.
# Try 10, 15, 20 if the output is too sparse/dense.
CHANNEL_PERCENTILE = 15

# Ignore tiny connected components caused by pixel noise.
MIN_ISLAND_PIXELS = 30

# Percentiles to compare when checking whether channel/island conclusions
# are stable under the threshold choice.
SENSITIVITY_PERCENTILES = [5, 10, 15, 20, 25, 30]

# Connected-component counting is the slow part, so threshold sensitivity uses
# a representative subset of frames.
SENSITIVITY_FRAMES = 120

# The first frame is nearly constant in this dataset, so transition diagnostics
# skip the initial warm-up frames.
WARMUP_FRAMES = 5

# TDA settings. Persistence is measured after global robust normalization,
# so values are in normalized height units.
GLOBAL_NORMALIZATION_PERCENTILES = (2, 98)
PERSISTENCE_MIN = 0.03
DISTANCE_PERSISTENCE_MIN = 0.01
SELECTED_DIAGRAM_FRAMES = 8
RUN_EDA_BASELINE = True
RUN_TDA = True
TDA_REGIONS = ["source", "middle", "mouth"]

# Source/middle/mouth are assumed to be left/center/right thirds along x.
# Change get_regions() if your physical flow direction is different.


def robust_scale(frame, low=2, high=98):
    lo, hi = np.percentile(frame, [low, high])
    if hi == lo:
        return np.zeros_like(frame, dtype=float)
    return np.clip((frame - lo) / (hi - lo), 0, 1)


def global_robust_normalize(stack, percentiles=GLOBAL_NORMALIZATION_PERCENTILES):
    lo, hi = np.percentile(stack, percentiles)
    if hi == lo:
        return np.zeros(stack.shape, dtype=np.float32), float(lo), float(hi)

    normalized = (stack.astype(np.float32) - np.float32(lo)) / np.float32(hi - lo)
    np.clip(normalized, 0.0, 1.0, out=normalized)
    return normalized, float(lo), float(hi)


def get_regions(frame_shape):
    _, width = frame_shape
    one_third = width // 3
    two_thirds = 2 * width // 3
    return {
        "full": (slice(None), slice(None)),
        "source": (slice(None), slice(0, one_third)),
        "middle": (slice(None), slice(one_third, two_thirds)),
        "mouth": (slice(None), slice(two_thirds, None)),
    }


def channel_mask(frame, percentile=CHANNEL_PERCENTILE):
    threshold = np.percentile(frame, percentile)
    return frame <= threshold


def count_components(mask, min_pixels=MIN_ISLAND_PIXELS):
    if ndi is None:
        return np.nan

    labels, n_labels = ndi.label(mask)
    if n_labels == 0:
        return 0

    sizes = np.bincount(labels.ravel())
    return int(np.sum(sizes[1:] >= min_pixels))


def count_candidate_islands(frame):
    channels = channel_mask(frame)

    # Candidate islands are non-channel components. This is a first-pass proxy;
    # later TDA should replace this with persistent components across thresholds.
    land = ~channels
    return count_components(land)


def save_time_slice_preview(stack, output_path="time_slices_preview.png"):
    indices = np.linspace(0, stack.shape[0] - 1, 8, dtype=int)

    fig, axes = plt.subplots(len(indices), 2, figsize=(14, 10), constrained_layout=True)
    for row, idx in enumerate(indices):
        frame = stack[idx]
        scaled = robust_scale(frame)
        mask = channel_mask(frame)

        axes[row, 0].imshow(scaled, cmap="terrain", aspect="auto")
        axes[row, 0].set_title(f"t={idx}: detrended surface")
        axes[row, 0].axis("off")

        axes[row, 1].imshow(mask, cmap="gray", aspect="auto")
        axes[row, 1].set_title(f"t={idx}: channel mask, p{CHANNEL_PERCENTILE}")
        axes[row, 1].axis("off")

    plt.savefig(output_path, dpi=200)
    plt.close(fig)
    print(f"Saved time-slice preview to: {output_path}")


def save_island_count_plot(stack, output_path="candidate_island_counts.png"):
    if ndi is None:
        print("scipy is not installed, skipping connected-component counts.")
        return

    counts = [count_candidate_islands(stack[t]) for t in range(stack.shape[0])]

    plt.figure(figsize=(12, 4))
    plt.plot(counts, linewidth=1)
    plt.xlabel("time index")
    plt.ylabel("candidate island count")
    plt.title(f"Candidate islands over time, channel threshold p{CHANNEL_PERCENTILE}")
    plt.tight_layout()
    plt.savefig(output_path, dpi=200)
    plt.close()

    print(f"Saved island-count plot to: {output_path}")
    print(f"Island count min/median/max: {np.min(counts)} / {np.median(counts):.1f} / {np.max(counts)}")


def save_time_statistics(stack, output_path="time_statistics.png"):
    means = np.mean(stack, axis=(1, 2))
    stds = np.std(stack, axis=(1, 2))
    p05 = np.percentile(stack, 5, axis=(1, 2))
    p15 = np.percentile(stack, 15, axis=(1, 2))
    p50 = np.percentile(stack, 50, axis=(1, 2))
    p85 = np.percentile(stack, 85, axis=(1, 2))
    p95 = np.percentile(stack, 95, axis=(1, 2))

    fig, axes = plt.subplots(3, 1, figsize=(12, 9), sharex=True, constrained_layout=True)

    axes[0].plot(means, label="mean", color="tab:blue", linewidth=1.5)
    axes[0].plot(p50, label="median", color="tab:orange", linewidth=1.2)
    axes[0].set_ylabel("height value")
    axes[0].set_title("Frame-level center values over time")
    axes[0].legend(loc="best")

    axes[1].plot(stds, color="tab:red", linewidth=1.5)
    axes[1].set_ylabel("std")
    axes[1].set_title("Spatial roughness over time")

    axes[2].fill_between(np.arange(stack.shape[0]), p05, p95, color="tab:green", alpha=0.2, label="p05-p95")
    axes[2].fill_between(np.arange(stack.shape[0]), p15, p85, color="tab:green", alpha=0.35, label="p15-p85")
    axes[2].plot(p50, color="black", linewidth=1, label="median")
    axes[2].set_xlabel("time index")
    axes[2].set_ylabel("height value")
    axes[2].set_title("Distribution spread over time")
    axes[2].legend(loc="best")

    plt.savefig(output_path, dpi=200)
    plt.close(fig)

    roughness_jumps = np.abs(np.diff(stds))
    warmup_start = min(WARMUP_FRAMES, len(roughness_jumps) - 1)
    max_change_t = int(np.argmax(roughness_jumps[warmup_start:]) + warmup_start + 1)
    print(f"Saved time statistics to: {output_path}")
    print(f"Largest roughness jump after warm-up occurs near time index: {max_change_t}")


def save_threshold_sensitivity(stack, output_path="threshold_sensitivity.png"):
    if ndi is None:
        print("scipy is not installed, skipping threshold sensitivity.")
        return

    sample_count = min(SENSITIVITY_FRAMES, stack.shape[0])
    frame_indices = np.linspace(0, stack.shape[0] - 1, sample_count, dtype=int)

    area_fractions = {}
    island_counts = {}
    for percentile in SENSITIVITY_PERCENTILES:
        fractions = []
        counts = []
        for t in frame_indices:
            mask = channel_mask(stack[t], percentile=percentile)
            fractions.append(float(np.mean(mask)))
            counts.append(count_components(~mask))
        area_fractions[percentile] = np.array(fractions)
        island_counts[percentile] = np.array(counts)

    fig, axes = plt.subplots(2, 1, figsize=(12, 8), sharex=True, constrained_layout=True)

    for percentile in SENSITIVITY_PERCENTILES:
        axes[0].plot(frame_indices, area_fractions[percentile], linewidth=1.2, label=f"p{percentile}")
    axes[0].set_ylabel("channel area fraction")
    axes[0].set_title("Channel area sensitivity to percentile threshold")
    axes[0].legend(ncol=3, loc="best")

    for percentile in SENSITIVITY_PERCENTILES:
        axes[1].plot(frame_indices, island_counts[percentile], linewidth=1.2, label=f"p{percentile}")
    axes[1].set_xlabel("time index")
    axes[1].set_ylabel("candidate island count")
    axes[1].set_title("Island-count sensitivity to percentile threshold")
    axes[1].legend(ncol=3, loc="best")

    plt.savefig(output_path, dpi=200)
    plt.close(fig)

    final_counts = {p: int(island_counts[p][-1]) for p in SENSITIVITY_PERCENTILES}
    print(f"Saved threshold sensitivity to: {output_path}")
    print(f"Final sampled island counts by threshold: {final_counts}")


def save_change_hotspots(stack, baseline_path=BASELINE_PATH, output_path="change_hotspots.png"):
    first = stack[0].astype(float)
    final = stack[-1].astype(float)
    total_change = final - first

    baseline_change = None
    try:
        baseline = tiff.imread(baseline_path).astype(float)
        if baseline.shape == final.shape:
            baseline_change = final - baseline
        else:
            print(f"Baseline shape {baseline.shape} does not match frame shape {final.shape}; skipping baseline panel.")
    except FileNotFoundError:
        print(f"Baseline file not found: {baseline_path}; skipping baseline panel.")

    abs_frame_delta = np.abs(np.diff(stack.astype(float), axis=0))
    activity = np.mean(abs_frame_delta, axis=0)

    n_cols = 3 if baseline_change is not None else 2
    fig, axes = plt.subplots(1, n_cols, figsize=(6 * n_cols, 5), constrained_layout=True)
    if n_cols == 2:
        axes = np.array(axes)

    vmax = np.percentile(np.abs(total_change), 99)
    im0 = axes[0].imshow(total_change, cmap="coolwarm", vmin=-vmax, vmax=vmax, aspect="auto")
    axes[0].set_title("Final minus first frame")
    axes[0].axis("off")
    fig.colorbar(im0, ax=axes[0], fraction=0.046, pad=0.04)

    if baseline_change is not None:
        vmax = np.percentile(np.abs(baseline_change), 99)
        im1 = axes[1].imshow(baseline_change, cmap="coolwarm", vmin=-vmax, vmax=vmax, aspect="auto")
        axes[1].set_title("Final minus baseline")
        axes[1].axis("off")
        fig.colorbar(im1, ax=axes[1], fraction=0.046, pad=0.04)
        activity_ax = axes[2]
    else:
        activity_ax = axes[1]

    im2 = activity_ax.imshow(robust_scale(activity), cmap="magma", aspect="auto")
    activity_ax.set_title("Mean absolute frame-to-frame change")
    activity_ax.axis("off")
    fig.colorbar(im2, ax=activity_ax, fraction=0.046, pad=0.04)

    plt.savefig(output_path, dpi=200)
    plt.close(fig)

    print(f"Saved change hotspots to: {output_path}")


def require_gudhi():
    if gd is None:
        raise ImportError(
            "GUDHI is required for cubical persistence. Install it in the active "
            "environment, for example: conda run -n MLE pip install gudhi"
        )


def finite_diagram(diagram):
    diagram = np.asarray(diagram, dtype=float)
    if diagram.size == 0:
        return np.empty((0, 2), dtype=float)
    finite = np.isfinite(diagram[:, 0]) & np.isfinite(diagram[:, 1])
    positive = diagram[:, 1] > diagram[:, 0]
    return diagram[finite & positive]


def cubical_diagram(field, dim):
    require_gudhi()
    cells = np.ascontiguousarray(field, dtype=np.float64)
    complex_ = gd.CubicalComplex(top_dimensional_cells=cells)
    complex_.persistence(homology_coeff_field=2, min_persistence=0.0)
    return finite_diagram(complex_.persistence_intervals_in_dimension(dim))


def frame_tda_diagrams(frame):
    return {
        "H0_neg": cubical_diagram(-frame, dim=0),
        "H1_pos": cubical_diagram(frame, dim=1),
    }


def persistence_summary(diagram, min_persistence=PERSISTENCE_MIN):
    lifetimes = diagram[:, 1] - diagram[:, 0] if len(diagram) else np.array([])
    lifetimes = lifetimes[lifetimes >= min_persistence]

    if len(lifetimes) == 0:
        return {
            "persistent_count": 0,
            "total_persistence": 0.0,
            "max_persistence": 0.0,
            "persistence_entropy": 0.0,
        }

    total = float(np.sum(lifetimes))
    probabilities = lifetimes / total
    entropy = -float(np.sum(probabilities * np.log(probabilities)))
    return {
        "persistent_count": int(len(lifetimes)),
        "total_persistence": total,
        "max_persistence": float(np.max(lifetimes)),
        "persistence_entropy": entropy,
    }


def filtered_for_distance(diagram, min_persistence=DISTANCE_PERSISTENCE_MIN):
    if len(diagram) == 0:
        return diagram
    lifetimes = diagram[:, 1] - diagram[:, 0]
    return np.ascontiguousarray(diagram[lifetimes >= min_persistence], dtype=np.float64)


def diagram_distance(diagram_a, diagram_b):
    require_gudhi()
    distance_fn = getattr(gd, "bottleneck_distance", None)
    if distance_fn is None:
        try:
            from gudhi.hera import bottleneck_distance as distance_fn
        except ImportError:
            return math.nan

    a = filtered_for_distance(diagram_a)
    b = filtered_for_distance(diagram_b)
    if len(a) == 0 and len(b) == 0:
        return 0.0
    return float(distance_fn(a, b))


def write_csv(path, rows, fieldnames):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def threshold_baseline_rows(stack, regions):
    rows = []
    for t_idx, frame in enumerate(stack):
        for region_name, region_slice in regions.items():
            roi = frame[region_slice]
            channels = channel_mask(roi)
            land = ~channels
            if ndi is None:
                island_count = math.nan
                channel_loop_count = math.nan
            else:
                island_count = count_components(land)
                filled_channels = ndi.binary_fill_holes(channels)
                channel_loop_count = count_components(filled_channels & ~channels, min_pixels=1)

            rows.append(
                {
                    "frame": t_idx,
                    "region": region_name,
                    "channel_percentile": CHANNEL_PERCENTILE,
                    "channel_area_fraction": float(np.mean(channels)),
                    "threshold_island_count": island_count,
                    "threshold_channel_loop_count": channel_loop_count,
                }
            )
    return rows


def save_selected_persistence_diagrams(stack, regions, output_path):
    frame_indices = np.linspace(0, stack.shape[0] - 1, SELECTED_DIAGRAM_FRAMES, dtype=int)
    full_slice = regions["full"]

    fig, axes = plt.subplots(len(frame_indices), 2, figsize=(10, 2.5 * len(frame_indices)), constrained_layout=True)
    for row, t_idx in enumerate(frame_indices):
        diagrams = frame_tda_diagrams(stack[t_idx][full_slice])
        for col, key in enumerate(["H0_neg", "H1_pos"]):
            ax = axes[row, col]
            diagram = diagrams[key]
            if len(diagram):
                ax.scatter(diagram[:, 0], diagram[:, 1], s=8, alpha=0.55)
                lo = float(np.min(diagram[:, 0]))
                hi = float(np.max(diagram[:, 1]))
                ax.plot([lo, hi], [lo, hi], color="black", linewidth=0.8, alpha=0.6)
            ax.set_title(f"t={t_idx}, {key}")
            ax.set_xlabel("birth")
            ax.set_ylabel("death")

    plt.savefig(output_path, dpi=200)
    plt.close(fig)
    print(f"Saved selected persistence diagrams to: {output_path}")


def save_tda_summary_plot(summary_rows, output_path):
    metrics = ["persistent_count", "total_persistence", "max_persistence", "persistence_entropy"]
    fig, axes = plt.subplots(4, 2, figsize=(14, 12), sharex=True, constrained_layout=True)

    for col, homology in enumerate(["H0_neg", "H1_pos"]):
        for row, metric in enumerate(metrics):
            ax = axes[row, col]
            for region in ["source", "middle", "mouth"]:
                xs = [r["frame"] for r in summary_rows if r["region"] == region and r["homology"] == homology]
                ys = [r[metric] for r in summary_rows if r["region"] == region and r["homology"] == homology]
                ax.plot(xs, ys, linewidth=1.0, label=region)
            ax.set_title(f"{homology}: {metric}")
            if row == len(metrics) - 1:
                ax.set_xlabel("frame")
            ax.legend(loc="best")

    plt.savefig(output_path, dpi=200)
    plt.close(fig)
    print(f"Saved TDA summary plot to: {output_path}")


def save_threshold_tda_comparison(summary_rows, baseline_rows, output_path):
    fig, axes = plt.subplots(3, 2, figsize=(14, 9), sharex=True, constrained_layout=True)

    for row, region in enumerate(["source", "middle", "mouth"]):
        h0_rows = [r for r in summary_rows if r["region"] == region and r["homology"] == "H0_neg"]
        h1_rows = [r for r in summary_rows if r["region"] == region and r["homology"] == "H1_pos"]
        b_rows = [r for r in baseline_rows if r["region"] == region]

        axes[row, 0].plot([r["frame"] for r in h0_rows], [r["persistent_count"] for r in h0_rows], label="TDA H0 count")
        axes[row, 0].plot([r["frame"] for r in b_rows], [r["threshold_island_count"] for r in b_rows], label="threshold islands", alpha=0.75)
        axes[row, 0].set_title(f"{region}: islands/bars")
        axes[row, 0].set_ylabel("count")
        axes[row, 0].legend(loc="best")

        axes[row, 1].plot([r["frame"] for r in h1_rows], [r["persistent_count"] for r in h1_rows], label="TDA H1 count")
        axes[row, 1].plot([r["frame"] for r in b_rows], [r["threshold_channel_loop_count"] for r in b_rows], label="threshold channel loops", alpha=0.75)
        axes[row, 1].set_title(f"{region}: channel loops")
        axes[row, 1].legend(loc="best")

    axes[-1, 0].set_xlabel("frame")
    axes[-1, 1].set_xlabel("frame")
    plt.savefig(output_path, dpi=200)
    plt.close(fig)
    print(f"Saved threshold/TDA comparison to: {output_path}")


def run_tda_pipeline(stack):
    require_gudhi()
    OUTPUT_DIR.mkdir(exist_ok=True)

    normalized, lo, hi = global_robust_normalize(stack)
    regions = get_regions(normalized.shape[1:])
    print(f"Global robust normalization p{GLOBAL_NORMALIZATION_PERCENTILES}: {lo:.3f} to {hi:.3f}")

    save_selected_persistence_diagrams(
        normalized,
        regions,
        OUTPUT_DIR / "selected_persistence_diagrams.png",
    )

    summary_rows = []
    distance_rows = []
    previous_diagrams = {}

    for t_idx, frame in enumerate(normalized):
        if t_idx % 25 == 0 or t_idx == normalized.shape[0] - 1:
            print(f"TDA frame {t_idx + 1}/{normalized.shape[0]}")

        for region_name in TDA_REGIONS:
            region_slice = regions[region_name]
            diagrams = frame_tda_diagrams(frame[region_slice])
            for homology, diagram in diagrams.items():
                row = {
                    "frame": t_idx,
                    "region": region_name,
                    "homology": homology,
                    "persistence_min": PERSISTENCE_MIN,
                }
                row.update(persistence_summary(diagram))
                summary_rows.append(row)

                key = (region_name, homology)
                if key in previous_diagrams:
                    distance_rows.append(
                        {
                            "frame_from": t_idx - 1,
                            "frame_to": t_idx,
                            "region": region_name,
                            "homology": homology,
                            "distance_type": "bottleneck",
                            "distance_persistence_min": DISTANCE_PERSISTENCE_MIN,
                            "distance": diagram_distance(previous_diagrams[key], diagram),
                        }
                    )
                previous_diagrams[key] = diagram

    summary_fields = [
        "frame",
        "region",
        "homology",
        "persistence_min",
        "persistent_count",
        "total_persistence",
        "max_persistence",
        "persistence_entropy",
    ]
    distance_fields = [
        "frame_from",
        "frame_to",
        "region",
        "homology",
        "distance_type",
        "distance_persistence_min",
        "distance",
    ]
    baseline_fields = [
        "frame",
        "region",
        "channel_percentile",
        "channel_area_fraction",
        "threshold_island_count",
        "threshold_channel_loop_count",
    ]

    analysis_regions = {name: regions[name] for name in TDA_REGIONS}
    baseline_rows = threshold_baseline_rows(normalized, analysis_regions)
    write_csv(OUTPUT_DIR / "tda_persistence_summaries.csv", summary_rows, summary_fields)
    write_csv(OUTPUT_DIR / "tda_consecutive_distances.csv", distance_rows, distance_fields)
    write_csv(OUTPUT_DIR / "threshold_baseline_by_region.csv", baseline_rows, baseline_fields)
    save_tda_summary_plot(summary_rows, OUTPUT_DIR / "tda_persistence_summaries.png")
    save_threshold_tda_comparison(summary_rows, baseline_rows, OUTPUT_DIR / "threshold_tda_comparison.png")

    print(f"Saved TDA CSV outputs to: {OUTPUT_DIR.resolve()}")


def main():
    stack = tiff.imread(TIFF_PATH)
    print(f"File: {TIFF_PATH}")
    print(f"Shape: {stack.shape}  (time, y, x)")
    print(f"Dtype: {stack.dtype}")
    print(f"Min/Max: {stack.min()} / {stack.max()}")

    if RUN_EDA_BASELINE:
        save_time_slice_preview(stack)
        save_island_count_plot(stack)
        save_time_statistics(stack)
        save_threshold_sensitivity(stack)
        save_change_hotspots(stack)

    if RUN_TDA:
        run_tda_pipeline(stack)


if __name__ == "__main__":
    main()
