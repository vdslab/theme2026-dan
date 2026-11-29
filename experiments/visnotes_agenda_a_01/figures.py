"""Create the public benchmark figure from independently checked case records."""

from collections import defaultdict
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter, ScalarFormatter
import numpy as np

from experiments.visnotes_common import file_hash, read_json, save_json
from experiments.visnotes_agenda_a_01.verify import ELEVATIONS, require

LABELS = {"dblp": "DBLP TVCG", "dblp-medium": "DBLP TPAMI", "marseille": "Marseille"}
COLORS = ("#0b6585", "#a9391c", "#4c7138")
MARKERS = ("o", "s", "^")


def figure_data(audit, measurement):
    paths = (audit / "audited-cases.json", audit / "gate.json", measurement / "audited-cases.json")
    audited, gate, measured = [read_json(path) for path in paths]
    require(len(gate["inputs"]) == 3 and all(
        row["status"] in ("verified", "timeout") for row in measured["cases"]
    ), "the figure requires a complete archive audit and all measurement outcomes")
    archived = defaultdict(list)
    for case in audited["cases"]:
        if case["status"] == "verified":
            archived[(case["input"], case["condition"])].append(case)
    rows = {}
    for item in gate["inputs"]:
        name = item["input"]
        reference = archived[(name, item["baseline"])][0]
        full = archived[(name, "full")]
        timing = defaultdict(list)
        for case in measured["cases"]:
            if case["input"] != name or case["condition"] not in ("tree-sa", "squared"):
                continue
            if case["status"] == "verified" and not case["wall_over_budget"]:
                timing[case["condition"]].append({
                    "seed": case["seed"], "wall_seconds": case["solver_wall_seconds"],
                    "l2_scaled_qp": case["metrics"]["l2_scaled_qp"],
                    "termination_reason": case["termination_reason"],
                })
            else:
                timing[case["condition"]].append({"seed": case["seed"], "status": case["status"],
                                                   "wall_seconds": case["solver_wall_seconds"]})
        require(all(len(timing[name]) == 5 for name in ("tree-sa", "squared")), "matched speed data is incomplete")
        rows[name] = {
            "label": LABELS[name], "baseline": item["baseline"],
            "pillar_reference": reference["metrics"]["pillar_length"],
            "pillar_proposal": [row["metrics"]["pillar_length"] for row in full],
            "worst_vertex_span_reference": reference["metrics"]["worst_vertex_span"],
            "worst_vertex_span_proposal": [row["metrics"]["worst_vertex_span"] for row in full],
            "quadratic_reference": reference["metrics"]["l2_scaled_qp"],
            "matched_speed": dict(timing),
            "projected_pair_reference": [
                reference["projection"][str(angle)]["positive_area_overlap_pairs"] for angle in ELEVATIONS
            ],
            "projected_pair_proposal": [
                [row["projection"][str(angle)]["positive_area_overlap_pairs"] for row in full]
                for angle in ELEVATIONS
            ],
        }
    return {
        "archive_and_measurement_sha256": {str(path): file_hash(path) for path in paths},
        "quantitative_baseline": "Minimum #layers, then minimum total pillar length among 3 first-fit orders",
        "projection": {"azimuth_degrees": 45, "elevation_degrees": list(ELEVATIONS)},
        "datasets": rows,
    }


def figure(audit, measurement, output):
    data = figure_data(audit, measurement)
    output.mkdir(parents=True, exist_ok=False)
    save_json(output / "figure-3-data.json", data)

    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8, "axes.labelcolor": "#243139",
        "axes.spines.right": False, "axes.spines.top": False, "axes.edgecolor": "#8c999f",
        "xtick.color": "#243139", "ytick.color": "#243139", "pdf.fonttype": 42,
    })
    fig, (pillars, speed, overlap) = plt.subplots(1, 3, figsize=(7.1, 3.02), layout="constrained")
    fig.get_layout_engine().set(wspace=.07, hspace=.05)
    for ax in (pillars, speed, overlap):
        ax.grid(axis="y", color="#e1e7e9", linewidth=.55, zorder=0)
        ax.set_axisbelow(True)

    for index, (record, color, marker) in enumerate(zip(data["datasets"].values(), COLORS, MARKERS, strict=True)):
        reference_pillar = record["pillar_reference"]
        ref_span = record["worst_vertex_span_reference"]
        for offset, reference, values, representation in (
            (-.13, reference_pillar, record["pillar_proposal"], "o"),
            (.13, ref_span, record["worst_vertex_span_proposal"], "D"),
        ):
            ratios = np.asarray(values) / reference
            pillars.vlines(index + offset, min(ratios), max(ratios), color=color, lw=1.2)
            pillars.scatter(index + offset, median(ratios), marker=representation, color=color, s=21, zorder=3)
        for method, shape, fill in (("tree-sa", "s", "none"), ("squared", "o", color)):
            timed = [row for row in record["matched_speed"][method] if "l2_scaled_qp" in row]
            speed.scatter(
                [row["wall_seconds"] for row in timed],
                [row["l2_scaled_qp"] / record["quadratic_reference"] for row in timed],
                marker=shape, facecolors=fill, edgecolors=color, s=22, linewidths=.85, alpha=.8, zorder=3,
            )
        differences = [
            median(samples) - base for samples, base in zip(
                record["projected_pair_proposal"], record["projected_pair_reference"], strict=True
            )
        ]
        overlap.plot(range(3), differences, marker=marker, color=color, markersize=3.65, linewidth=1.2)
    for axis, label in (
        (pillars, "(a) Pillar spans"), (speed, "(b) Quadratic objective"), (overlap, "(c) Projected crossings"),
    ):
        axis.set_title(label, loc="left", fontsize=9, fontweight="bold", pad=8)
    pillars.axhline(1, color="#69767d", lw=.75, dashes=(3, 3))
    pillars.set(ylabel="Ratio to best first-fit", xticks=range(3), xticklabels=("TVCG", "TPAMI", "Marseille"))
    pillars.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    pillars.legend(
        handles=[Line2D([], [], color="#243139", marker=marker, linestyle="none", label=label, markersize=4)
                 for marker, label in (("o", "Total"), ("D", "Worst vertex"))],
        loc="lower left", fontsize=7, frameon=False, borderpad=.1,
    )
    speed.axvline(35, color="#69767d", lw=.75, dashes=(3, 3))
    speed.axhline(1, color="#69767d", lw=.75, dashes=(3, 3))
    speed.set(xlabel="Wall-clock seconds", ylabel="Ratio to best first-fit", xscale="log",
              xticks=(1, 3, 10, 35), xlim=(.78, 43))
    speed.xaxis.set_major_formatter(ScalarFormatter())
    speed.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    speed.legend(
        handles=[
            Line2D([], [], color="#243139", marker=marker, markerfacecolor=fill,
                   linestyle="none", label=label, markersize=4)
            for marker, fill, label in (("o", "#243139", "Direct"), ("s", "none", "Tree"))
        ],
        fontsize=7, frameon=False, loc="best",
    )
    overlap.axhline(0, color="#69767d", lw=.75, dashes=(3, 3))
    overlap.set(xlabel="View elevation", ylabel="Change in overlap pairs", xticks=range(3),
                xticklabels=[f"{angle}°" for angle in ELEVATIONS], xlim=(-.14, 2.14))
    overlap.legend(LABELS.values(), frameon=False, loc="best", fontsize=7)
    for extension in ("pdf", "png"):
        fig.savefig(output / f"figure-3.{extension}", dpi=300, facecolor="white")
    plt.close(fig)
