"""Plot summary visual comparison for viewer_perf_and_demo_01 report."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT_DIR = ROOT / "results/experiments/viewer_perf_and_demo_01"


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--results-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--copy-to", type=Path, default=None)
    args = parser.parse_args()

    res = args.results_dir
    bench = json.loads((res / "bench_after_tier1.json").read_text(encoding="utf-8"))
    before = json.loads((res / "smoke/smoke_before_ov_report.json").read_text(encoding="utf-8"))
    after_vp = json.loads((res / "smoke/smoke_cool_wcag_report.json").read_text(encoding="utf-8"))

    fig, axes = plt.subplots(1, 3, figsize=(12.2, 3.85), dpi=200)
    fig.patch.set_facecolor("white")

    # Panel A: Vispubdata Before vs After Tier 1
    ax = axes[0]
    labels = ["Draw calls\n(overview)", "Geometries\n(overview)", "JS Heap\n(MB x10)"]
    b_heap = before["metrics"]["mem"]["usedJSHeapMB"]
    a_heap = after_vp["metrics"]["mem"]["usedJSHeapMB"]
    b_vals = [before["metrics"]["drawCalls"], before["metrics"]["geometries"], b_heap * 10.0]
    a_vals = [after_vp["metrics"]["drawCalls"], after_vp["metrics"]["geometries"], a_heap * 10.0]
    x = np.arange(len(labels))
    w = 0.36
    ax.bar(x - w / 2, b_vals, w, color="#94a3b8", label="Before (a0d560f8)")
    ax.bar(x + w / 2, a_vals, w, color="#1e5aa8", label="After Tier 1")
    for i, (bv, av) in enumerate(zip(b_vals, a_vals)):
        lbl_b = f"{int(round(bv))}" if i < 2 else f"{b_heap:.1f}"
        lbl_a = f"{int(round(av))}" if i < 2 else f"{a_heap:.1f}"
        ax.text(i - w / 2, bv + 95, lbl_b, ha="center", va="bottom", fontsize=7.5)
        ax.text(i + w / 2, av + 95, lbl_a, ha="center", va="bottom", fontsize=7.5, color="#0e2a5c", fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_title("Vispubdata LCC Before vs. After", fontsize=9.5, fontweight="bold")
    ax.set_ylim(0, max(b_vals) * 1.18)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(fontsize=7.5, frameon=False)
    ax.grid(axis="y", alpha=0.25)

    # Panel B: 3-dataset Draw Calls
    ax = axes[1]
    ds_names = ["TPAMI\n'13-'20", "Vispubdata\nLCC", "TVCG\n'13-'20"]
    keys = ["DBLP-TPAMI '13-'20", "Vispubdata '10-'21 LCC", "DBLP-TVCG '13-'20"]
    s_dc = [next(r["drawCalls"] for r in bench["results"] if r["datasetName"] == k and r["mode"] == "single") for k in keys]
    d_dc = [next(r["drawCalls"] for r in bench["results"] if r["datasetName"] == k and r["mode"] == "synced-dual") for k in keys]
    x = np.arange(3)
    ax.bar(x - w / 2, s_dc, w, color="#0e2a5c", label="Single pane")
    ax.bar(x + w / 2, d_dc, w, color="#3385c6", label="Synced dual")
    for i, (sv, dv) in enumerate(zip(s_dc, d_dc)):
        ax.text(i - w / 2, sv + 14, str(sv), ha="center", va="bottom", fontsize=7.5, fontweight="bold")
        ax.text(i + w / 2, dv + 14, str(dv), ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks(x)
    ax.set_xticklabels(ds_names, fontsize=8)
    ax.set_title("Tier 1 Draw Calls (3 Large Datasets)", fontsize=9.5, fontweight="bold")
    ax.set_ylim(0, max(d_dc) * 1.2)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(fontsize=7.5, frameon=False)
    ax.grid(axis="y", alpha=0.25)

    # Panel C: SwiftShader Mean FPS
    ax = axes[2]
    s_fps = [next(r["fpsMean"] for r in bench["results"] if r["datasetName"] == k and r["mode"] == "single") for k in keys]
    d_fps = [next(r["fpsMean"] for r in bench["results"] if r["datasetName"] == k and r["mode"] == "synced-dual") for k in keys]
    ax.bar(x - w / 2, s_fps, w, color="#0e2a5c", label="Single pane")
    ax.bar(x + w / 2, d_fps, w, color="#3385c6", label="Synced dual")
    for i, (sv, dv) in enumerate(zip(s_fps, d_fps)):
        ax.text(i - w / 2, sv + 0.6, f"{sv:.1f}", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
        ax.text(i + w / 2, dv + 0.6, f"{dv:.1f}", ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks(x)
    ax.set_xticklabels(ds_names, fontsize=8)
    ax.set_title("SwiftShader WebGL Mean FPS", fontsize=9.5, fontweight="bold")
    ax.set_ylabel("FPS (software rendering)", fontsize=8)
    ax.set_ylim(0, max(s_fps) * 1.22)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(fontsize=7.5, frameon=False)
    ax.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    out_png = res / "viewer_perf_comparison.png"
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    if args.copy_to is not None:
        args.copy_to.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(args.copy_to, dpi=200, bbox_inches="tight")
    print(f"Saved {out_png.name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
