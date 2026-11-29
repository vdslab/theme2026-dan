"""Render Figure 2 and paired examples from the verified shape measurements."""

import argparse
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from shapely.geometry import Point, Polygon

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from experiments.visnotes_agenda_b_01.run_experiment import CONDITIONS, DATASETS
from experiments.visnotes_polygon_trace_01.shape_experiment import boundary, graph, read

INK = "#182b38"
MUTED = "#536672"
COLORS = ("#526577", "#a64c29", "#007383")
LABELS = ("Original XY", "Local smoothing", "Fixed-color smoothing")
DATASET_LABELS = ("Original (internal)", "DBLP TVCG (public)")


def write_figure(fig, path):
    for file_format in ("pdf", "png"):
        with path.with_suffix(f".{file_format}").open("xb") as handle:
            fig.savefig(handle, format=file_format, dpi=300, facecolor="white")
    plt.close(fig)


def axes_style(ax):
    ax.spines[["left", "top", "right"]].set_visible(False)
    ax.spines["bottom"].set_color("#b7c5ce")
    ax.tick_params(length=0, labelsize=7, colors=MUTED)
    ax.grid(axis="x", color="#e5ecf0", linewidth=.6)
    ax.set_axisbelow(True)


def figure_two(output, report, public_only=False):
    datasets = [("tvcg", DATASET_LABELS[1])] if public_only else list(zip(DATASETS, DATASET_LABELS))
    fig, axes = plt.subplots(len(datasets), 3, squeeze=False, figsize=(7.16, 2.42 if public_only else 3.45))
    fig.subplots_adjust(left=.07, right=.97, bottom=.25 if public_only else .19,
                        top=.70 if public_only else .78, wspace=.38, hspace=.87)
    fig.text(.033, .968, "Local polygon smoothing under a fixed coloring", fontsize=12, weight="bold", color=INK, va="top")
    fig.text(.035, .875, "One sweep on each full input. Dots show means and bars show medians.",
             fontsize=8, color=MUTED, va="top")
    for row, (dataset, label) in enumerate(datasets):
        cases = report["datasets"][dataset]
        regularity, inclusion, layers = axes[row]
        for ax in axes[row]:
            axes_style(ax)
            ax.set_yticks([])
            ax.set_ylim(2.5, -.5)
        regularity.set_title(f"{label}\nRegularity ratio (lower is better)", loc="left", fontsize=8.4, color=INK)
        inclusion.set_title("Nonmember point–face pairs", loc="left", fontsize=8.4, color=INK)
        layers.set_title("Same-layer overlaps\nwith original coloring", loc="left", fontsize=8.4, color=INK)
        for j, (condition, color) in enumerate(zip(CONDITIONS, COLORS)):
            case = cases[condition]
            ratio = case["shape"]["regular_polygon_ratio"]
            regularity.plot([ratio["median"], ratio["mean"]], [j, j], color=color, linewidth=.9)
            regularity.plot(ratio["mean"], j, "o", color=color, markersize=4)
            regularity.plot(ratio["median"], j, "|", color=color, markersize=8)
            count = case["shape"]["nonmember_containment"]["count"]
            delta = count - cases["baseline"]["shape"]["nonmember_containment"]["count"]
            inclusion.plot(delta, j, "o", color=color, markersize=4)
            inclusion.annotate(f"{count:,}", (delta, j), xytext=(5, 0), textcoords="offset points",
                               color=INK, fontsize=7.5, va="center")
            fixed = case["original_color_metrics"]
            violations = fixed["overlap_violation_count"]
            layers.plot(violations, j, "o", color=color, markersize=4)
            layers.annotate(f"{violations} · {fixed['used_layer_count']} layers", (violations, j),
                            xytext=(5, 0), textcoords="offset points", color=INK, fontsize=7.5, va="center")
        inclusion.axvline(0, color="#99aab4", linewidth=.75, linestyle=":", zorder=0)
        inclusion.set_xlabel("Change in count", fontsize=7.5, color=MUTED, labelpad=1)
        xmin, xmax = inclusion.get_xlim()
        inclusion.set_xlim(xmin - 1, xmax + max(1, .28 * (xmax - xmin)))
        max_violations = max(1, max(cases[c]["original_color_metrics"]["overlap_violation_count"] for c in CONDITIONS))
        layers.set_xlim(-.1 * max_violations, 1.78 * max_violations)
        layers.set_xticks([0] if max_violations == 1 else [0, max_violations])
    legend = [Line2D([], [], color=color, marker="o", linewidth=1, markersize=4, label=label)
              for color, label in zip(COLORS, LABELS)]
    fig.legend(handles=legend, loc="lower left", bbox_to_anchor=(.028, .012), ncol=3, frameon=False, fontsize=8)
    write_figure(fig, output / "fig2-shape-and-coloring")


def containment_example(result_dir, report):
    fig, axes = plt.subplots(2, 2, figsize=(7.16, 4.55))
    fig.subplots_adjust(left=.07, right=.97, top=.79, bottom=.08, hspace=.52, wspace=.19)
    fig.text(.04, .94, "New nonmember points inside a smoothed polygon", color=INK, fontsize=12, weight="bold")
    fig.text(.04, .885, "Paired views use the same XY units and frame. A diamond identifies the nonmember point.",
             fontsize=7.8, color=MUTED)
    for i, (dataset, path) in enumerate(DATASETS.items()):
        candidate_path = result_dir / dataset / "fixed-color-local" / "fixed-layout.json"
        base, edges = graph(path)
        candidate, _ = graph(candidate_path)
        pairs = report["datasets"][dataset]["fixed-color-local"]["shape"]["nonmember_containment"]["added_face_vertex_pairs"]
        if not pairs:
            for ax in axes[i]:
                ax.set_axis_off()
            axes[i, 0].set_title(DATASET_LABELS[i], loc="left", fontsize=9, color=INK)
            axes[i, 0].text(.05, .4, "No newly contained nonmember points", transform=axes[i, 0].transAxes, color=INK)
            continue

        def ring_for(xy, edge_id):
            ring = boundary(edges[edge_id])
            return np.array([xy[vid] for vid in [*ring, ring[0]]])

        def normalized_depth(pair):
            edge_id, node_id = pair
            poly = Polygon(ring_for(candidate, edge_id))
            return poly.boundary.distance(Point(candidate[node_id])) / np.sqrt(poly.area)

        eid, vid = max(pairs, key=normalized_depth)
        rings = [ring_for(xy, eid) for xy in (base, candidate)]
        points = np.array([base[vid], candidate[vid]])
        center = points.mean(axis=0)
        minmax = np.ptp(np.concatenate(rings), axis=0).max()
        radius = max(.18 * minmax, .65 * np.linalg.norm(points[1] - points[0]))
        for ax, ring, point, label, color in zip(axes[i], rings, points, ("Original XY", "Smoothed XY"), COLORS[::2]):
            ax.fill(*ring.T, color=color, alpha=.08)
            ax.plot(*ring.T, color=color, lw=1.1)
            ax.plot(*point, "D", color="#a13a59", markerfacecolor="white", markeredgewidth=1.4, markersize=4.5)
            ax.set_xlim(center[0] - radius, center[0] + radius)
            ax.set_ylim(center[1] - radius, center[1] + radius)
            ax.set_aspect("equal")
            ax.set_xticks([])
            ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_color("#cad4da")
            ax.set_title(f"{DATASET_LABELS[i]}, {label}\nface {eid} · point {vid}", color=INK, fontsize=8)
    write_figure(fig, result_dir / "nonmember-containment-examples")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result_directory", type=Path)
    parser.add_argument("--public-output", type=Path, help="write a TVCG-only Figure 2 to a new directory")
    args = parser.parse_args()
    source = read(args.result_directory / "summary.json")
    if args.public_output:
        args.public_output.mkdir(parents=True, exist_ok=False)
        figure_two(args.public_output, source, public_only=True)
    else:
        figure_two(args.result_directory, source)
        containment_example(args.result_directory, source)


if __name__ == "__main__":
    main()
