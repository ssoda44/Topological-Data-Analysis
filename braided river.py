import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import tifffile as tiff

try:
    from scipy.stats import wasserstein_distance
except ImportError:
    wasserstein_distance = None


ROOT_DIR = Path(__file__).resolve().parent
DATA_DIR = ROOT_DIR / "Braided River"
OUTPUT_DIR = ROOT_DIR / "visualizations"


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "TDA analysis for the braided river heightmap stack. "
            "The main analysis computes H0 persistent homology of "
            "superlevel sets, which treats high connected components as bars."
        )
    )
    parser.add_argument("--data-dir", type=Path, default=DATA_DIR)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument(
        "--frame-step",
        type=int,
        default=20,
        help="Analyze every Nth frame. Use 1 for all 662 frames.",
    )
    parser.add_argument(
        "--downsample",
        type=int,
        default=8,
        help="Block-average downsampling factor before TDA. Use 1 for full resolution.",
    )
    parser.add_argument(
        "--min-persistence",
        type=float,
        default=0.10,
        help="Minimum persistence for a bar to count as relevant.",
    )
    parser.add_argument(
        "--normalization",
        choices=("robust", "minmax", "none"),
        default="robust",
        help="Frame normalization before TDA. Robust uses the 2nd and 98th percentiles.",
    )
    parser.add_argument(
        "--representative-frames",
        default="0,100,300,661",
        help="Comma-separated frame ids for detailed heightmap + persistence plots.",
    )
    parser.add_argument(
        "--max-frames",
        type=int,
        default=None,
        help="Optional cap for quick testing.",
    )
    return parser.parse_args()


def robust_limits(image, lower=2, upper=98):
    lo, hi = np.percentile(image, [lower, upper])
    if lo == hi:
        lo, hi = float(np.min(image)), float(np.max(image))
    return lo, hi


def save_image(image, title, output_path, cmap="viridis"):
    vmin, vmax = robust_limits(image)

    fig, ax = plt.subplots(figsize=(14, 3))
    shown = ax.imshow(image, cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto")
    ax.set_title(title)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    fig.colorbar(shown, ax=ax, label="value")
    fig.tight_layout()
    fig.savefig(output_path, dpi=200)
    plt.close(fig)


def save_detrended_preview(detrended_path, output_path):
    with tiff.TiffFile(detrended_path) as tif:
        frame_count = len(tif.pages)
        frame_ids = np.linspace(0, frame_count - 1, 6, dtype=int)

        fig, axes = plt.subplots(2, 3, figsize=(15, 6), constrained_layout=True)
        for ax, frame_id in zip(axes.ravel(), frame_ids):
            frame = tif.pages[frame_id].asarray()
            vmin, vmax = robust_limits(frame)
            shown = ax.imshow(frame, cmap="coolwarm", vmin=vmin, vmax=vmax, aspect="auto")
            ax.set_title(f"Frame {frame_id}")
            ax.set_xlabel("x")
            ax.set_ylabel("y")
            fig.colorbar(shown, ax=ax, fraction=0.046, pad=0.04)

    fig.suptitle("Detrended TIFF preview", fontsize=14)
    fig.savefig(output_path, dpi=200)
    plt.close(fig)


def get_tiff_shape(path):
    with tiff.TiffFile(path) as tif:
        return tif.series[0].shape, tif.series[0].dtype


def normalize_frame(frame, mode):
    frame = frame.astype(np.float64, copy=False)

    if mode == "none":
        return frame

    if mode == "minmax":
        lo = float(np.min(frame))
        hi = float(np.max(frame))
    else:
        lo, hi = np.percentile(frame, [2, 98])

    if hi <= lo:
        return np.zeros_like(frame, dtype=np.float64)

    normalized = (frame - lo) / (hi - lo)
    return np.clip(normalized, 0.0, 1.0)


def downsample_mean(image, factor):
    if factor <= 1:
        return image

    height, width = image.shape
    new_height = (height // factor) * factor
    new_width = (width // factor) * factor
    cropped = image[:new_height, :new_width]
    return cropped.reshape(
        new_height // factor,
        factor,
        new_width // factor,
        factor,
    ).mean(axis=(1, 3))


def prepare_frame(frame, downsample, normalization):
    frame = normalize_frame(frame, normalization)
    return downsample_mean(frame, downsample)


def find_root(parent, item):
    root = item
    while parent[root] != root:
        root = parent[root]

    while parent[item] != item:
        next_item = parent[item]
        parent[item] = root
        item = next_item

    return root


def h0_superlevel_persistence(image):
    """Compute finite H0 persistence pairs for superlevel sets of a 2D image."""
    height, width = image.shape
    values = image.ravel()
    order = np.argsort(values)[::-1]
    n_pixels = values.size

    parent = np.full(n_pixels, -1, dtype=np.int32)
    birth = np.zeros(n_pixels, dtype=np.float64)
    active = np.zeros(n_pixels, dtype=bool)
    pairs = []

    find = find_root
    active_array = active
    parent_array = parent
    birth_array = birth

    for pixel in order:
        pixel = int(pixel)
        active[pixel] = True
        parent[pixel] = pixel
        birth[pixel] = values[pixel]
        current_value = values[pixel]
        row = pixel // width
        col = pixel - row * width

        if row > 0:
            neighbor = pixel - width
            if active_array[neighbor]:
                root_a = find(parent_array, pixel)
                root_b = find(parent_array, neighbor)
                if root_a != root_b:
                    if birth_array[root_a] >= birth_array[root_b]:
                        survivor = root_a
                        dead = root_b
                    else:
                        survivor = root_b
                        dead = root_a
                    parent_array[dead] = survivor
                    pairs.append((birth_array[dead], current_value, birth_array[dead] - current_value))

        if row + 1 < height:
            neighbor = pixel + width
            if active_array[neighbor]:
                root_a = find(parent_array, pixel)
                root_b = find(parent_array, neighbor)
                if root_a != root_b:
                    if birth_array[root_a] >= birth_array[root_b]:
                        survivor = root_a
                        dead = root_b
                    else:
                        survivor = root_b
                        dead = root_a
                    parent_array[dead] = survivor
                    pairs.append((birth_array[dead], current_value, birth_array[dead] - current_value))

        if col > 0:
            neighbor = pixel - 1
            if active_array[neighbor]:
                root_a = find(parent_array, pixel)
                root_b = find(parent_array, neighbor)
                if root_a != root_b:
                    if birth_array[root_a] >= birth_array[root_b]:
                        survivor = root_a
                        dead = root_b
                    else:
                        survivor = root_b
                        dead = root_a
                    parent_array[dead] = survivor
                    pairs.append((birth_array[dead], current_value, birth_array[dead] - current_value))

        if col + 1 < width:
            neighbor = pixel + 1
            if active_array[neighbor]:
                root_a = find(parent_array, pixel)
                root_b = find(parent_array, neighbor)
                if root_a != root_b:
                    if birth_array[root_a] >= birth_array[root_b]:
                        survivor = root_a
                        dead = root_b
                    else:
                        survivor = root_b
                        dead = root_a
                    parent_array[dead] = survivor
                    pairs.append((birth_array[dead], current_value, birth_array[dead] - current_value))

    if not pairs:
        return np.empty((0, 3), dtype=np.float64)

    pairs = np.asarray(pairs, dtype=np.float64)
    return pairs[pairs[:, 2] > 0]


def persistence_entropy(lifetimes):
    total = float(np.sum(lifetimes))
    if total <= 0:
        return 0.0
    probabilities = lifetimes / total
    probabilities = probabilities[probabilities > 0]
    return float(-np.sum(probabilities * np.log(probabilities)))


def summarize_diagram(diagram, min_persistence):
    if diagram.size == 0:
        lifetimes = np.empty(0, dtype=np.float64)
    else:
        lifetimes = diagram[:, 2]

    relevant = lifetimes[lifetimes >= min_persistence]
    return {
        "finite_pairs": int(lifetimes.size),
        "relevant_features": int(relevant.size),
        "total_persistence": float(np.sum(relevant)) if relevant.size else 0.0,
        "max_persistence": float(np.max(relevant)) if relevant.size else 0.0,
        "mean_persistence": float(np.mean(relevant)) if relevant.size else 0.0,
        "persistence_entropy": persistence_entropy(relevant),
    }


def split_sections(image):
    labels = ("upstream_left", "middle", "downstream_right")
    sections = np.array_split(image, 3, axis=1)
    return list(zip(labels, sections))


def lifetime_distance(left, right):
    left = np.asarray(left, dtype=np.float64)
    right = np.asarray(right, dtype=np.float64)

    if left.size == 0 and right.size == 0:
        return 0.0
    if left.size == 0:
        return float(np.mean(right))
    if right.size == 0:
        return float(np.mean(left))

    if wasserstein_distance is not None:
        return float(wasserstein_distance(left, right))

    max_len = max(left.size, right.size)
    left_sorted = np.pad(np.sort(left), (0, max_len - left.size))
    right_sorted = np.pad(np.sort(right), (0, max_len - right.size))
    return float(np.mean(np.abs(left_sorted - right_sorted)))


def sampled_frame_ids(frame_count, frame_step, max_frames):
    if frame_step < 1:
        raise ValueError("--frame-step must be at least 1")

    frame_ids = list(range(0, frame_count, frame_step))
    if frame_count - 1 not in frame_ids:
        frame_ids.append(frame_count - 1)

    if max_frames is not None:
        frame_ids = frame_ids[:max_frames]

    return frame_ids


def parse_frame_list(text, frame_count):
    frame_ids = []
    for part in text.split(","):
        stripped = part.strip()
        if not stripped:
            continue
        frame_id = int(stripped)
        if 0 <= frame_id < frame_count:
            frame_ids.append(frame_id)
    return sorted(set(frame_ids))


def write_csv(path, rows):
    if not rows:
        return

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def plot_metric_time_series(rows, output_path):
    frames = np.array([row["frame"] for row in rows])
    relevant = np.array([row["relevant_features"] for row in rows])
    total = np.array([row["total_persistence"] for row in rows])
    entropy = np.array([row["persistence_entropy"] for row in rows])

    fig, axes = plt.subplots(3, 1, figsize=(12, 9), sharex=True, constrained_layout=True)
    axes[0].plot(frames, relevant, color="#1f77b4", marker="o", markersize=3)
    axes[0].set_ylabel("Relevant H0 bars")
    axes[0].set_title("Topological evolution over time")

    axes[1].plot(frames, total, color="#2ca02c", marker="o", markersize=3)
    axes[1].set_ylabel("Total persistence")

    axes[2].plot(frames, entropy, color="#d62728", marker="o", markersize=3)
    axes[2].set_ylabel("Persistence entropy")
    axes[2].set_xlabel("Frame")

    for ax in axes:
        ax.grid(alpha=0.25)

    fig.savefig(output_path, dpi=200)
    plt.close(fig)


def plot_section_comparison(rows, output_path):
    sections = sorted({row["section"] for row in rows})
    fig, axes = plt.subplots(2, 1, figsize=(12, 8), sharex=True, constrained_layout=True)

    for section in sections:
        section_rows = [row for row in rows if row["section"] == section]
        frames = np.array([row["frame"] for row in section_rows])
        relevant = np.array([row["relevant_features"] for row in section_rows])
        total = np.array([row["total_persistence"] for row in section_rows])
        axes[0].plot(frames, relevant, marker="o", markersize=3, label=section)
        axes[1].plot(frames, total, marker="o", markersize=3, label=section)

    axes[0].set_title("Spatial comparison along the river")
    axes[0].set_ylabel("Relevant H0 bars")
    axes[1].set_ylabel("Total persistence")
    axes[1].set_xlabel("Frame")

    for ax in axes:
        ax.grid(alpha=0.25)
        ax.legend()

    fig.savefig(output_path, dpi=200)
    plt.close(fig)


def plot_change_signal(rows, output_path):
    frames = np.array([row["frame"] for row in rows])
    changes = np.array([row["lifetime_wasserstein"] for row in rows])

    fig, ax = plt.subplots(figsize=(12, 4), constrained_layout=True)
    ax.plot(frames, changes, color="#9467bd", marker="o", markersize=3)
    ax.set_title("Change signal between sampled frames")
    ax.set_xlabel("Frame")
    ax.set_ylabel("Wasserstein distance of H0 lifetimes")
    ax.grid(alpha=0.25)
    fig.savefig(output_path, dpi=200)
    plt.close(fig)


def plot_representative_diagrams(
    detrended_path,
    frame_ids,
    output_path,
    downsample,
    normalization,
    min_persistence,
):
    if not frame_ids:
        return

    fig, axes = plt.subplots(
        len(frame_ids),
        2,
        figsize=(13, 3.5 * len(frame_ids)),
        constrained_layout=True,
    )
    if len(frame_ids) == 1:
        axes = np.asarray([axes])

    with tiff.TiffFile(detrended_path) as tif:
        for row_index, frame_id in enumerate(frame_ids):
            raw_frame = tif.pages[frame_id].asarray()
            frame = prepare_frame(raw_frame, downsample, normalization)
            diagram = h0_superlevel_persistence(frame)

            ax_img, ax_diag = axes[row_index]
            vmin, vmax = robust_limits(frame)
            image = ax_img.imshow(frame, cmap="coolwarm", vmin=vmin, vmax=vmax, aspect="auto")
            ax_img.set_title(f"Frame {frame_id} heightmap")
            ax_img.set_xlabel("x")
            ax_img.set_ylabel("y")
            fig.colorbar(image, ax=ax_img, fraction=0.046, pad=0.04)

            ax_diag.set_title(f"Frame {frame_id} H0 persistence")
            ax_diag.set_xlabel("birth")
            ax_diag.set_ylabel("death")
            ax_diag.grid(alpha=0.25)
            ax_diag.plot([0, 1], [0, 1], color="black", linewidth=1, alpha=0.4)

            if diagram.size:
                low = diagram[diagram[:, 2] < min_persistence]
                high = diagram[diagram[:, 2] >= min_persistence]
                if low.size:
                    ax_diag.scatter(
                        low[:, 0],
                        low[:, 1],
                        s=6,
                        color="0.65",
                        alpha=0.35,
                        label="low persistence",
                    )
                if high.size:
                    ax_diag.scatter(
                        high[:, 0],
                        high[:, 1],
                        s=16,
                        color="#d62728",
                        alpha=0.85,
                        label="relevant bars",
                    )
                ax_diag.legend(loc="lower right")

            ax_diag.set_xlim(0, 1)
            ax_diag.set_ylim(0, 1)

    fig.savefig(output_path, dpi=200)
    plt.close(fig)


def analyze_stack(
    detrended_path,
    frame_ids,
    downsample,
    normalization,
    min_persistence,
):
    metric_rows = []
    section_rows = []
    change_rows = []
    previous_lifetimes = None

    with tiff.TiffFile(detrended_path) as tif:
        total_frames = len(frame_ids)
        for index, frame_id in enumerate(frame_ids, start=1):
            print(f"[{index}/{total_frames}] analyzing frame {frame_id}")
            raw_frame = tif.pages[frame_id].asarray()
            frame = prepare_frame(raw_frame, downsample, normalization)

            full_diagram = h0_superlevel_persistence(frame)
            full_summary = summarize_diagram(full_diagram, min_persistence)
            full_lifetimes = (
                full_diagram[:, 2][full_diagram[:, 2] >= min_persistence]
                if full_diagram.size
                else np.empty(0, dtype=np.float64)
            )

            distance = (
                0.0
                if previous_lifetimes is None
                else lifetime_distance(previous_lifetimes, full_lifetimes)
            )
            previous_lifetimes = full_lifetimes

            metric_rows.append(
                {
                    "frame": frame_id,
                    "height": frame.shape[0],
                    "width": frame.shape[1],
                    "lifetime_wasserstein": distance,
                    **full_summary,
                }
            )
            change_rows.append(
                {
                    "frame": frame_id,
                    "lifetime_wasserstein": distance,
                    "relevant_features": full_summary["relevant_features"],
                }
            )

            for section_name, section in split_sections(frame):
                section_diagram = h0_superlevel_persistence(section)
                section_summary = summarize_diagram(section_diagram, min_persistence)
                section_rows.append(
                    {
                        "frame": frame_id,
                        "section": section_name,
                        "height": section.shape[0],
                        "width": section.shape[1],
                        **section_summary,
                    }
                )

    return metric_rows, section_rows, change_rows


def main():
    args = parse_args()
    output_dir = args.output_dir
    output_dir.mkdir(exist_ok=True)

    baseline_path = args.data_dir / "baseline.tiff"
    detrended_path = args.data_dir / "detrended.tiff"

    baseline = tiff.imread(baseline_path)
    detrended_shape, detrended_dtype = get_tiff_shape(detrended_path)
    frame_count = int(detrended_shape[0])
    frame_ids = sampled_frame_ids(frame_count, args.frame_step, args.max_frames)
    representative_frames = parse_frame_list(args.representative_frames, frame_count)

    print(f"Baseline shape: {baseline.shape}, dtype: {baseline.dtype}")
    print(f"Detrended shape: {detrended_shape}, dtype: {detrended_dtype}")
    print(f"Analyzing {len(frame_ids)} sampled frames: step={args.frame_step}")
    print(f"Downsample factor: {args.downsample}")
    print(f"Normalization: {args.normalization}")
    print(f"Relevant H0 threshold: persistence >= {args.min_persistence}")

    save_image(baseline, "Baseline", output_dir / "baseline.png", cmap="terrain")
    save_detrended_preview(detrended_path, output_dir / "detrended_preview.png")

    metric_rows, section_rows, change_rows = analyze_stack(
        detrended_path=detrended_path,
        frame_ids=frame_ids,
        downsample=args.downsample,
        normalization=args.normalization,
        min_persistence=args.min_persistence,
    )

    write_csv(output_dir / "tda_metrics.csv", metric_rows)
    write_csv(output_dir / "section_metrics.csv", section_rows)
    write_csv(output_dir / "change_signal.csv", change_rows)

    plot_metric_time_series(metric_rows, output_dir / "tda_metrics_over_time.png")
    plot_section_comparison(section_rows, output_dir / "section_comparison.png")
    plot_change_signal(change_rows, output_dir / "topological_change_signal.png")
    plot_representative_diagrams(
        detrended_path=detrended_path,
        frame_ids=representative_frames,
        output_path=output_dir / "representative_persistence_diagrams.png",
        downsample=args.downsample,
        normalization=args.normalization,
        min_persistence=args.min_persistence,
    )

    print(f"Saved outputs to: {output_dir}")
    print("Key files:")
    print(f"  - {output_dir / 'tda_metrics.csv'}")
    print(f"  - {output_dir / 'section_metrics.csv'}")
    print(f"  - {output_dir / 'tda_metrics_over_time.png'}")
    print(f"  - {output_dir / 'section_comparison.png'}")
    print(f"  - {output_dir / 'topological_change_signal.png'}")
    print(f"  - {output_dir / 'representative_persistence_diagrams.png'}")


if __name__ == "__main__":
    main()
