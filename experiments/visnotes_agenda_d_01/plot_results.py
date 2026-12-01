"""Plot participant-level reading contrasts from the separately verified analysis."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


PANELS = (
    ("sharing", "accuracy", "Shared-vertex accuracy", 100, "Percentage points"),
    ("sharing", "falsePositiveRate", "False-positive rate", 100, "Percentage points"),
    ("sharing", "correctDecisionMedianMs", "Time for correct decisions", 0.001, "Seconds"),
    ("tracing", "accuracy", "Pillar tracing accuracy", 100, "Percentage points"),
    ("tracing", "correctMedianMs", "Time for correct tracing", 0.001, "Seconds"),
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("analysis", type=Path)
    parser.add_argument("output", type=Path, help="new figure path (.pdf or .png)")
    args = parser.parse_args()
    report = json.loads(args.analysis.read_text(encoding="utf-8"))
    datasets = report["byDataset"]
    fig, grid = plt.subplots(2, 3, figsize=(9, 4.8), layout="constrained")
    names = {"dblp": "TVCG", "original": "Internal example"}
    for ax, (task, metric, title, scale, unit) in zip(grid.flat, PANELS):
        ax.axvline(0, color="#8b9699", lw=0.9)
        labels = []
        for index, (dataset, rows) in enumerate(datasets.items()):
            contrast = rows["paired"][task][metric]
            labels.append(f"{names[dataset]} (n={contrast['n']})")
            if contrast["mean"] is None:
                continue
            mean = contrast["mean"] * scale
            if contrast["interval95"] is not None:
                a, b = (value * scale for value in contrast["interval95"])
                ax.hlines(index, a, b, color="#326674", lw=2)
            ax.scatter(mean, index, color="#174553", s=30, zorder=3)
        ax.set(yticks=range(len(labels)), yticklabels=labels, ylim=(-0.6, max(0.6, len(labels) - 0.4)),
               title=title, xlabel=unit)
        ax.spines[["right", "top", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
    grid.flat[-1].set_axis_off()
    fig.suptitle("Change from outline to dimmed background" + (" (pilot)" if report["mode"] == "pilot" else ""))
    with args.output.open("xb") as handle:
        fig.savefig(handle, format=args.output.suffix.lstrip("."), dpi=200)


if __name__ == "__main__":
    main()
