#!/usr/bin/env python3
"""Render all 5 refreshed IEEE VGTC (7.16 inch true-scale) VisNotes figures.

Outputs vector PDF + high-DPI (400 DPI) PNG pairs into:
  results/experiments/visnotes_visual_refresh_01/figures/
Never modifies original data, existing paper/figures/, or past experiment results.
"""

from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
import sys
import tempfile
from itertools import groupby
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch, Polygon as MplPolygon, Rectangle
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

# ---------------------------------------------------------------------------
# IEEE VGTC True-Scale Art Direction Constants
# ---------------------------------------------------------------------------
FIG_WIDTH_FULL = 7.16   # inches (IEEE VGTC double-column full text width)
FIG_WIDTH_COL = 3.48    # inches (IEEE VGTC single-column width)
PNG_DPI = 400           # high-resolution raster output (300-600 DPI)

# Strict typography hierarchy (minimum >= 6.5pt everywhere)
FS_TITLE = 8.5          # panel titles (8.5-9.0pt Bold)
FS_LABEL = 7.5          # axis labels (7.5-8.0pt)
FS_LEGEND = 6.9         # legends (6.8-7.5pt)
FS_TICK = 6.8           # tick labels (>= 6.5pt)
FS_ANNOT = 6.6          # data annotations & badges (strictly >= 6.5pt)

# Unified Visual Refresh Palette
COL_PROP_TEAL = "#0f766e"
COL_PROP_BLUE = "#0369a1"
COL_PROP_LIGHT = "#5eead4"
COL_BASE_SLATE = "#64748b"
COL_BASE_SLATE_LT = "#cbd5e1"
COL_BASE_AMBER = "#d97706"
COL_HUB_CRIMSON = "#be123c"
COL_INK = "#0f172a"
COL_MUTED = "#475569"
COL_GRID = "#e2e8f0"
COL_BG = "#ffffff"
COL_STAGE = "#f8fafc"

# Layer-independent 12-color Okabe-Ito extended palette (exact match with viewer_visnotes.js)
OKABE_ITO_12 = [
    "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#6A3D9A",
    "#B2182B", "#1B9E77", "#7570B3", "#A6761D", "#33A02C",
]

# Read-only input paths
BENCH_SUMMARY_PATH = ROOT / "results/experiments/visnotes_final_bench_01/summary.json"
MILP_SUMMARY_PATH = ROOT / "results/experiments/visnotes_milp_probe_01/summary.json"
EXP05_PARADOX_PATH = ROOT / "results/experiments/visnotes_agenda_b_01/run-02/exp05-audit/report.json"
SHAPE_STUDY_PATH = ROOT / "results/experiments/visnotes_visual_shape_study_01/run-02/summary.json"
C2_SUMMARY_PATH = ROOT / "results/experiments/visnotes_c2_repair_01/summary.json"
C3_COUNTERFACTUAL_PATH = ROOT / "results/experiments/visnotes_final_bench_01/c3_counterfactual.json"
SELECTED_CASES_PATH = ROOT / "results/experiments/visnotes_visual_refresh_01/selected_cases.json"
CAPTURE_MJS_PATH = Path(__file__).resolve().parent / "capture_fig_shots.mjs"

DEFAULT_OUT_DIR = ROOT / "results/experiments/visnotes_visual_refresh_01/figures"
SHOT_CACHE_DIR = ROOT / "results/experiments/visnotes_visual_refresh_01/figures/_raw_shots"

CORE_11_DATASETS = [
    "cleaned_masuta_separated",
    "organ_hematolymphoid",
    "organ_urologic",
    "organ_gynecologic",
    "dblp_tvcg",
    "dblp_tpami",
    "marseille_fixed",
    "dblp_tor_2020",
    "dblp_thms_2023",
    "dblp_tpami_2020",
    "original",
]

DATASET_SHORT = {
    "cleaned_masuta_separated": "Masuta-Sep",
    "organ_hematolymphoid": "Hema",
    "organ_urologic": "Uro",
    "organ_gynecologic": "Gyn",
    "dblp_tvcg": "TVCG",
    "dblp_tpami": "TPAMI",
    "marseille_fixed": "Marseille",
    "dblp_tor_2020": "TOR-20",
    "dblp_thms_2023": "THMS-23",
    "dblp_tpami_2020": "TPAMI-20",
    "original": "Masuta-Orig",
}


def read_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8-sig"))


def apply_vgtc_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": FS_LABEL,
        "axes.titlesize": FS_TITLE,
        "axes.titleweight": "bold",
        "axes.titlecolor": COL_INK,
        "axes.labelsize": FS_LABEL,
        "axes.labelcolor": COL_INK,
        "axes.edgecolor": "#cbd5e1",
        "axes.linewidth": 0.75,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": FS_TICK,
        "ytick.labelsize": FS_TICK,
        "xtick.color": COL_MUTED,
        "ytick.color": COL_MUTED,
        "xtick.major.width": 0.65,
        "ytick.major.width": 0.65,
        "xtick.major.size": 2.8,
        "ytick.major.size": 2.8,
        "legend.fontsize": FS_LEGEND,
        "legend.frameon": True,
        "legend.facecolor": "#ffffff",
        "legend.edgecolor": "#e2e8f0",
        "legend.framealpha": 0.94,
        "grid.color": COL_GRID,
        "grid.linewidth": 0.55,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "figure.facecolor": COL_BG,
        "axes.facecolor": COL_BG,
    })


def audit_min_fontsize(fig: plt.Figure, min_allowed: float = 6.5) -> float:
    """Inspect all Text artists in a figure and assert none are below min_allowed pt."""
    sizes: list[float] = []
    for txt in fig.findobj(matplotlib.text.Text):
        if txt.get_text().strip():
            sizes.append(float(txt.get_fontsize()))
    min_found = min(sizes) if sizes else min_allowed
    if min_found < min_allowed - 1e-6:
        raise ValueError(f"Typography violation: found text at {min_found:.2f}pt < {min_allowed}pt")
    return min_found


def save_true_scale_figure(
    fig: plt.Figure,
    out_dir: Path,
    stem: str,
    title: str,
    dpi: int = PNG_DPI,
) -> dict[str, Any]:
    """Save figure at exact canvas inches (no bbox_inches='tight' scaling drift)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    min_fs = audit_min_fontsize(fig, min_allowed=6.5)
    w_in, h_in = fig.get_size_inches()
    pdf_path = out_dir / f"{stem}.pdf"
    png_path = out_dir / f"{stem}.png"
    fig.savefig(pdf_path, facecolor=COL_BG, metadata={"Title": title})
    fig.savefig(png_path, dpi=dpi, facecolor=COL_BG)
    plt.close(fig)
    return {
        "stem": stem,
        "pdf": str(pdf_path.relative_to(ROOT)).replace("\\", "/"),
        "png": str(png_path.relative_to(ROOT)).replace("\\", "/"),
        "width_in": round(float(w_in), 3),
        "height_in": round(float(h_in), 3),
        "dpi": dpi,
        "min_font_pt": round(min_fs, 2),
    }


# ---------------------------------------------------------------------------
# Figure 2: Benchmark, Ablation, MILP Gap, and Adaptive Log-Time Frontier
# ---------------------------------------------------------------------------
def render_fig2_benchmark(out_dir: Path = DEFAULT_OUT_DIR) -> dict[str, Any]:
    """Generate Fig. 2 (7.16" x 4.45") from visnotes_final_bench_01 + visnotes_milp_probe_01."""
    apply_vgtc_style()
    bench = read_json(BENCH_SUMMARY_PATH)
    milp = read_json(MILP_SUMMARY_PATH)

    by_dc = {(r["input"], r["condition"]): r for r in bench["aggregated"]}

    fig = plt.figure(figsize=(FIG_WIDTH_FULL, 4.45), dpi=PNG_DPI, facecolor=COL_BG)
    gs = fig.add_gridspec(
        2, 2,
        left=0.072, right=0.985, top=0.935, bottom=0.105,
        wspace=0.255, hspace=0.44,
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # ---- Panel (a): Method Comparison across 11 benchmarks (median % of Greedy) ----
    method_specs = [
        ("greedy-input", "Greedy"),
        ("dsatur", "DSatur"),
        ("base_3d", "Base 3D"),
        ("proj35_4dir_w05", "4-Dir\nw=0.5"),
        ("proj35_4dir_w10", "4-Dir\nw=1.0"),
    ]
    b_meds, p_meds, fp_meds = [], [], []
    for cond, _ in method_specs:
        b_r, p_r, fp_r = [], [], []
        for ds in CORE_11_DATASETS:
            if (ds, cond) not in by_dc or (ds, "greedy-input") not in by_dc:
                continue
            r = by_dc[(ds, cond)]
            g = by_dc[(ds, "greedy-input")]
            b0 = float(g["metrics"]["pillar_length"]["median"])
            p0 = float(g["metrics"]["pillar_penetration_count"]["median"])
            fp0 = float(g["proj35_4dir"]["mean_fp"]["median"])
            if b0 > 0:
                b_r.append(float(r["metrics"]["pillar_length"]["median"]) / b0 * 100.0)
            if p0 > 0:
                p_r.append(float(r["metrics"]["pillar_penetration_count"]["median"]) / p0 * 100.0)
            if fp0 >= 5.0:
                fp_r.append(float(r["proj35_4dir"]["mean_fp"]["median"]) / fp0 * 100.0)
        b_meds.append(float(np.median(b_r)))
        p_meds.append(float(np.median(p_r)))
        fp_meds.append(float(np.median(fp_r)))

    x_a = np.arange(len(method_specs))
    w_a = 0.255
    bars_b = ax_a.bar(x_a - w_a, b_meds, w_a, color=COL_PROP_BLUE, label="Pillar B (n=11)", zorder=3)
    bars_p = ax_a.bar(x_a, p_meds, w_a, color=COL_HUB_CRIMSON, label="Penetr. P(z) (n=8)", zorder=3)
    bars_f = ax_a.bar(x_a + w_a, fp_meds, w_a, color=COL_PROP_TEAL, label="4-Dir FP (n=9)", zorder=3)
    ax_a.axhline(100.0, color=COL_BASE_SLATE, ls="--", lw=0.75, zorder=2)
    ax_a.grid(axis="y", linestyle=":", zorder=1)

    for bars, col in ((bars_b, COL_PROP_BLUE), (bars_p, COL_HUB_CRIMSON), (bars_f, COL_PROP_TEAL)):
        for i, bar in enumerate(bars):
            hv = bar.get_height()
            if i in (1, 2, 4):
                ax_a.text(
                    bar.get_x() + bar.get_width() / 2.0,
                    hv + 2.5,
                    f"{hv:.0f}",
                    ha="center", va="bottom",
                    fontsize=FS_ANNOT,
                    fontweight="bold" if i == 4 else "normal",
                    color=col if i == 4 else COL_INK,
                    bbox=dict(boxstyle="square,pad=0.04", fc="#ffffff", ec="none", alpha=0.75) if (i == 4 and 88 <= hv <= 102) else None,
                    zorder=5,
                )

    # Highlight proposed column subtly
    ax_a.axvspan(3.55, 4.45, color="#f0fdfa", zorder=0)
    ax_a.set_xticks(x_a)
    ax_a.set_xticklabels([lbl for _, lbl in method_specs], fontsize=FS_TICK)
    ax_a.set_ylabel("Median vs. Greedy (%)", fontsize=FS_LABEL)
    ax_a.set_ylim(0, 162)
    ax_a.set_yticks([0, 25, 50, 75, 100, 125])
    ax_a.set_title("(a) Multi-Metric Benchmark (11 Datasets)", loc="left", pad=5)
    ax_a.legend(loc="upper center", ncol=3, fontsize=6.5, columnspacing=0.65, handlelength=1.0, handletextpad=0.3, borderpad=0.25)

    # ---- Panel (b): Component & Move-Set Ablation (4 ablation datasets, % vs Base 3D) ----
    ab_ds = ["cleaned_masuta_separated", "organ_urologic", "dblp_tvcg", "dblp_thms_2023"]
    ab_specs = [
        ("base_3d", "Base 3D\n(λ=0)", COL_BASE_SLATE),
        ("proj35_single_w05", "Single-Az\n(45°)", COL_BASE_AMBER),
        ("no_shift", "No-Shift\n(4-Dir)", "#475569"),
        ("warm_plus1_per_stage", "Warm+1\n(K+1)", COL_PROP_BLUE),
        ("proj35_4dir_w10", "4-Dir w=1.0\n(Ours)", COL_PROP_TEAL),
    ]
    ab_metrics = [
        ("B", "pillar_length", "metrics"),
        ("P(z)", "pillar_penetration_count", "metrics"),
        ("Mean FP", "mean_fp", "proj35_4dir"),
        ("max_dir FP", "max_fp", "proj35_4dir"),
    ]
    ab_vals: dict[str, list[float]] = {c: [] for c, _, _ in ab_specs}
    ab_times: dict[str, float] = {}
    for cond, _, _ in ab_specs:
        t_list = [float(by_dc[(d, cond)]["metrics"]["search_elapsed_seconds"]["median"]) for d in ab_ds]
        ab_times[cond] = float(np.median(t_list))
        for _, mkey, group in ab_metrics:
            rats = []
            for d in ab_ds:
                v_base = float(by_dc[(d, "base_3d")][group][mkey]["median"])
                v_cur = float(by_dc[(d, cond)][group][mkey]["median"])
                rats.append(v_cur / v_base * 100.0)
            ab_vals[cond].append(float(np.mean(rats)))

    # Horizontal dot-dumbbell / grouped plot for super clean reading across 4 metrics
    y_b = np.arange(len(ab_metrics))
    offsets = np.linspace(-0.28, 0.28, len(ab_specs))
    markers = ["o", "^", "s", "P", "D"]
    ax_b.axvline(100.0, color=COL_BASE_SLATE, ls="--", lw=0.75, zorder=1)
    ax_b.grid(axis="x", linestyle=":", zorder=0)

    for (cond, lbl, col), dy, mk in zip(ab_specs, offsets, markers):
        xs_m = ab_vals[cond]
        is_ours = cond == "proj35_4dir_w10"
        ax_b.hlines(y_b + dy, 100.0, xs_m, color=col, lw=1.35 if is_ours else 0.85, alpha=0.85 if is_ours else 0.65, zorder=2)
        ax_b.scatter(
            xs_m, y_b + dy,
            s=28 if is_ours else 18,
            color=col, marker=mk,
            edgecolors="#ffffff" if is_ours else col,
            linewidths=0.45,
            label=lbl.replace("\n", " "),
            zorder=4 if is_ours else 3,
        )
        if is_ours:
            for yi, xv in zip(y_b, xs_m):
                # Place Ours labels to the right of the teal diamond (clear of Warm+1 '+' on the left)
                if xv < 99.5:
                    ax_b.text(
                        xv + 1.0,
                        yi + dy,
                        f"{xv:.1f}%",
                        ha="left", va="center",
                        fontsize=FS_ANNOT,
                        fontweight="bold",
                        color=COL_PROP_TEAL,
                        bbox=dict(boxstyle="square,pad=0.06", fc="#ffffff", ec="none", alpha=0.88),
                        zorder=5,
                    )
                else:
                    ax_b.text(
                        xv + 0.9,
                        yi + dy,
                        f"{xv:.1f}%",
                        ha="left", va="center",
                        fontsize=FS_ANNOT,
                        fontweight="bold",
                        color=COL_PROP_TEAL,
                        zorder=5,
                    )

    ax_b.set_yticks(y_b)
    ax_b.set_yticklabels([m[0] for m in ab_metrics], fontsize=FS_TICK)
    ax_b.set_ylim(5.55, -0.55)
    ax_b.set_xlim(86.5, 108.5)
    ax_b.set_xlabel("Mean Relative to Base 3D (%, ↓ better)", fontsize=FS_LABEL)
    ax_b.set_title("(b) Component Ablation (4 Benchmarks)", loc="left", pad=5)
    ax_b.legend(
        loc="lower center", ncol=2, fontsize=6.5,
        columnspacing=0.65, handletextpad=0.25, borderpad=0.22, labelspacing=0.2,
    )

    # ---- Panel (c): Enhanced MILP Lower Bound Gap ----
    milp_ds = [
        ("organ_hematolymphoid", "Hema\n(E=24)"),
        ("organ_urologic", "Uro\n(E=31)"),
        ("organ_gynecologic", "Gyn\n(E=41)"),
        ("dblp_tpami", "TPAMI\n(E=126)"),
    ]
    milp_map = {(r["dataset"], r["condition"]): r for r in milp["rows"]}
    x_c = np.arange(len(milp_ds))
    w_c = 0.26

    legacy_gap = [float(milp_map[(d, "legacy_ext_g0")]["certified_gap_vs_best_ub"]) * 100.0 for d, _ in milp_ds]
    enh_solver = [float(milp_map[(d, "enh_cgl_g025_incl")]["solver_relative_gap"]) * 100.0 for d, _ in milp_ds]
    enh_cert = [float(milp_map[(d, "enh_cgl_g025_incl")]["certified_gap_vs_best_ub"]) * 100.0 for d, _ in milp_ds]

    c1 = ax_c.bar(x_c - w_c, legacy_gap, w_c, color=COL_BASE_SLATE_LT, edgecolor=COL_BASE_SLATE, lw=0.6, label="Legacy EXT", zorder=3)
    c2 = ax_c.bar(x_c, enh_solver, w_c, color=COL_BASE_AMBER, label="Enh. Solver", zorder=3)
    c3 = ax_c.bar(x_c + w_c, enh_cert, w_c, color=COL_PROP_TEAL, label="Enh. Cert. vs. SA", zorder=3)
    ax_c.grid(axis="y", linestyle=":", zorder=1)

    for i in range(len(milp_ds)):
        ax_c.text(c1[i].get_x() + w_c / 2.0, legacy_gap[i] + 2.0, f"{legacy_gap[i]:.0f}%", ha="center", va="bottom", fontsize=FS_ANNOT, color=COL_MUTED)
        close_pair = abs(enh_solver[i] - enh_cert[i]) < 10.0 and i < 3
        if close_pair:
            ax_c.text(c2[i].get_x() + w_c / 2.0 - 0.02, enh_solver[i] + 10.0, f"{enh_solver[i]:.1f}%", ha="center", va="bottom", fontsize=FS_ANNOT, color="#b45309")
            ax_c.plot([c2[i].get_x() + w_c / 2.0, c2[i].get_x() + w_c / 2.0 - 0.02], [enh_solver[i] + 1.0, enh_solver[i] + 9.2], color="#d97706", lw=0.55)
            ax_c.text(c3[i].get_x() + w_c / 2.0 + 0.08, enh_cert[i] + 1.8, f"{enh_cert[i]:.1f}%", ha="center", va="bottom", fontsize=FS_ANNOT, fontweight="bold", color=COL_PROP_TEAL)
        else:
            if abs(enh_solver[i] - enh_cert[i]) >= 4.0:
                ax_c.text(c2[i].get_x() + w_c / 2.0, enh_solver[i] + 2.0, f"{enh_solver[i]:.1f}%", ha="center", va="bottom", fontsize=FS_ANNOT, color="#b45309")
            # Nudge Gyn (i=2) cert label right so it never touches the tall orange bar
            x_cert = c3[i].get_x() + (w_c * 0.68 if i == 2 else w_c * 0.5 + 0.03)
            ax_c.text(x_cert, enh_cert[i] + 2.0, f"{enh_cert[i]:.1f}%", ha="left" if i == 2 else "center", va="bottom", fontsize=FS_ANNOT, fontweight="bold", color=COL_PROP_TEAL)

    ax_c.text(
        0.98, 0.52,
        "Small (E≤6):\n0.0% exact\n(<0.1s)",
        transform=ax_c.transAxes, ha="right", va="top",
        fontsize=FS_ANNOT, fontweight="bold", color=COL_PROP_TEAL,
        bbox=dict(boxstyle="round,pad=0.22", fc="#f0fdfa", ec="#99f6e4", lw=0.65),
    )
    ax_c.set_xticks(x_c)
    ax_c.set_xticklabels([lbl for _, lbl in milp_ds], fontsize=FS_TICK)
    ax_c.set_ylabel("Optimality Gap (%)", fontsize=FS_LABEL)
    ax_c.set_ylim(0, 134)
    ax_c.set_yticks([0, 25, 50, 75, 100])
    ax_c.set_title("(c) Enhanced MILP Lower-Bound Gap", loc="left", pad=5)
    ax_c.legend(loc="upper center", ncol=3, fontsize=6.5, columnspacing=0.55, handlelength=0.95, handletextpad=0.3, borderpad=0.24)

    # ---- Panel (d): Adaptive Log-Time vs. Pillar Cost Frontier (NO 75% blank left space!) ----
    frontier_methods = [
        ("greedy-input", "Greedy", COL_BASE_SLATE, "o", 22),
        ("dsatur+free", "DSatur+Free", "#94a3b8", "s", 20),
        ("base_3d", "Base 3D", COL_PROP_BLUE, "^", 24),
        ("proj35_4dir_w10", "4-Dir (Ours)", COL_PROP_TEAL, "D", 28),
        ("tree_sa", "Tree-SA", COL_BASE_AMBER, "X", 30),
    ]
    all_t: list[float] = []
    ax_d.grid(True, which="major", linestyle=":", zorder=1)

    for cond, lbl, col, mk, sz in frontier_methods:
        ts, bs = [], []
        for ds in CORE_11_DATASETS:
            if (ds, cond) not in by_dc or (ds, "greedy-input") not in by_dc:
                continue
            b0 = float(by_dc[(ds, "greedy-input")]["metrics"]["pillar_length"]["median"])
            if b0 <= 0:
                continue
            t_val = float(by_dc[(ds, cond)]["metrics"]["search_elapsed_seconds"]["median"])
            b_pct = float(by_dc[(ds, cond)]["metrics"]["pillar_length"]["median"]) / b0 * 100.0
            ts.append(max(t_val, 2e-4))
            bs.append(b_pct)
            all_t.append(max(t_val, 2e-4))
        ax_d.scatter(
            ts, bs, s=sz, color=col, marker=mk,
            alpha=0.90 if cond == "proj35_4dir_w10" else 0.78,
            edgecolors="#ffffff" if cond == "proj35_4dir_w10" else col,
            linewidths=0.45,
            label=lbl,
            zorder=4 if cond == "proj35_4dir_w10" else 3,
        )

    # Annotate key datasets with completely collision-free positions
    annot_targets = [
        ("marseille_fixed", "proj35_4dir_w10", "Marseille (0.13s, 35%)", (10, -2), "left"),
        ("dblp_tvcg", "proj35_4dir_w10", "TVCG (0.25s)", (6, -15), "center"),
        ("cleaned_masuta_separated", "proj35_4dir_w10", "Masuta (0.86s)", (-18, 17), "center"),
        ("dblp_tpami_2020", "proj35_4dir_w10", "TPAMI-20\n(10.1s)", (-2, -20), "center"),
        ("dblp_tvcg", "tree_sa", "Tree-SA\n(29.8s)", (-10, 14), "right"),
    ]
    for ds, cond, txt, (dx, dy), ha in annot_targets:
        if (ds, cond) in by_dc:
            b0 = float(by_dc[(ds, "greedy-input")]["metrics"]["pillar_length"]["median"])
            tv = float(by_dc[(ds, cond)]["metrics"]["search_elapsed_seconds"]["median"])
            bv = float(by_dc[(ds, cond)]["metrics"]["pillar_length"]["median"]) / b0 * 100.0
            ax_d.annotate(
                txt,
                xy=(tv, bv),
                xytext=(dx, dy),
                textcoords="offset points",
                ha=ha, va="center",
                fontsize=FS_ANNOT,
                color=COL_PROP_TEAL if cond == "proj35_4dir_w10" else "#b45309",
                fontweight="bold" if ds in ("dblp_tvcg", "dblp_tpami_2020") and cond == "proj35_4dir_w10" else "normal",
                arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.55, shrinkA=0, shrinkB=2.5),
                zorder=5,
            )

    ax_d.set_xscale("log")
    t_lo = min(all_t) * 0.55
    t_hi = max(all_t) * 1.9
    ax_d.set_xlim(t_lo, t_hi)
    ax_d.set_ylim(24, 112)
    ax_d.set_xticks([1e-3, 1e-2, 1e-1, 1.0, 10.0])
    ax_d.set_xticklabels(["1 ms", "10 ms", "0.1 s", "1 s", "10 s"], fontsize=FS_TICK)
    ax_d.xaxis.set_minor_locator(mticker.NullLocator())
    ax_d.set_xlabel("Search Time (s, adaptive log scale)", fontsize=FS_LABEL)
    ax_d.set_ylabel("Pillar Length B / Greedy (%)", fontsize=FS_LABEL)
    ax_d.set_title("(d) Runtime–Quality Frontier (Log Scale)", loc="left", pad=5)
    ax_d.legend(loc="lower left", ncol=1, fontsize=6.5, handletextpad=0.25, borderpad=0.24, labelspacing=0.22)

    meta = save_true_scale_figure(
        fig, out_dir, "fig2_benchmark_refreshed",
        "Fig. 2: Benchmark Comparison, Ablation, MILP Gap, and Adaptive Log-Time Frontier",
    )
    meta["sources"] = [
        str(BENCH_SUMMARY_PATH.relative_to(ROOT)).replace("\\", "/"),
        str(MILP_SUMMARY_PATH.relative_to(ROOT)).replace("\\", "/"),
    ]
    meta["key_numbers"] = {
        "median_vs_greedy_4dir_w10": {
            "B_pct": round(b_meds[-1], 2),
            "P_pct": round(p_meds[-1], 2),
            "FP_pct": round(fp_meds[-1], 2),
        },
        "milp_cert_gap_pct": {d: round(g, 2) for (d, _), g in zip(milp_ds, enh_cert)},
        "log_time_span_s": [round(min(all_t), 5), round(max(all_t), 3)],
    }
    return meta


# ---------------------------------------------------------------------------
# Figure 3: XY-Z Paradox, Strict 4-Azimuth TP/FP Separation, and WP2 Shape Study
# ---------------------------------------------------------------------------
def render_fig3_paradox_shape(out_dir: Path = DEFAULT_OUT_DIR) -> dict[str, Any]:
    """Generate Fig. 3 (7.16" x 4.55") abolishing 24-line spaghetti:
       (a) XY-Z Paradox (original 39L -> paper 76L, 0-shared overlap explosion)
       (b) 4-Azimuth Profile on DBLP TVCG (strict FP vs TP separation)
       (c) Cross-Dataset 4-Dir TP/FP Summary (Mean + worst max_dir FP)
       (d) WP2 Shape Approaches (S0 vs S2 vs S2+S3 vs S4a Collapse)
    """
    apply_vgtc_style()
    paradox = read_json(EXP05_PARADOX_PATH)
    bench = read_json(BENCH_SUMMARY_PATH)
    shape = read_json(SHAPE_STUDY_PATH)

    by_dc = {(r["input"], r["condition"]): r for r in bench["aggregated"]}

    fig = plt.figure(figsize=(FIG_WIDTH_FULL, 4.55), dpi=PNG_DPI, facecolor=COL_BG)
    gs = fig.add_gridspec(
        2, 2,
        left=0.075, right=0.955, top=0.935, bottom=0.105,
        wspace=0.285, hspace=0.46,
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # ---- Panel (a): XY-Z Paradox on Masuta (original 39L -> paper 76L) ----
    p_keys = ["original", "paper", "scalable", "arranged"]
    p_lbls = ["Original\n(Input)", "Paper\n(2D Reg.)", "Scalable\n(2D Reg.)", "Arranged\n(2D Adj.)"]
    cases = paradox["cases"]

    ov0 = [int(cases[k]["overlaps_by_shared_count"]["0"]) for k in p_keys]
    ov_ge1 = [
        int(cases[k]["overlaps_by_shared_count"]["1"])
        + int(cases[k]["overlaps_by_shared_count"]["2"])
        + int(cases[k]["overlaps_by_shared_count"]["3+"])
        for k in p_keys
    ]
    ks = [int(cases[k]["bounds"]["dsatur_upper_bound"]) for k in p_keys]
    regs = [float(cases[k]["shape"]["regular_polygon_ratio"]["mean"]) for k in p_keys]

    x_a = np.arange(len(p_keys))
    w_a = 0.48
    b_ge1 = ax_a.bar(x_a, [v / 1000.0 for v in ov_ge1], w_a, color=COL_BASE_SLATE_LT, edgecolor=COL_BASE_SLATE, lw=0.6, label="≥1-shared overlaps", zorder=3)
    b_0 = ax_a.bar(x_a, [v / 1000.0 for v in ov0], w_a, bottom=[v / 1000.0 for v in ov_ge1], color=COL_HUB_CRIMSON, alpha=0.88, label="0-shared (spurious)", zorder=3)
    ax_a.grid(axis="y", linestyle=":", zorder=1)

    ax_a2 = ax_a.twinx()
    ax_a2.spines["top"].set_visible(False)
    ax_a2.spines["right"].set_visible(True)
    ax_a2.spines["right"].set_color(COL_PROP_BLUE)
    ax_a2.spines["right"].set_linewidth(0.75)
    ax_a2.plot(x_a, ks, color=COL_PROP_BLUE, marker="D", markersize=4.5, lw=1.6, label="Layers K (DSatur)", zorder=5)
    ax_a2.set_ylim(0, 118)
    ax_a2.set_yticks([0, 20, 40, 60, 80])
    ax_a2.set_ylabel("Layers K", fontsize=FS_LABEL, color=COL_PROP_BLUE)
    ax_a2.tick_params(axis="y", colors=COL_PROP_BLUE, labelsize=FS_TICK)

    for i, (o0, o1, kv, rv) in enumerate(zip(ov0, ov_ge1, ks, regs)):
        ax_a2.text(
            i, kv + (4.5 if i != 0 else 5.5),
            f"K={kv}",
            ha="center", va="bottom",
            fontsize=FS_ANNOT, fontweight="bold", color=COL_PROP_BLUE,
            bbox=dict(boxstyle="round,pad=0.10", fc="#ffffff", ec="none", alpha=0.85),
            zorder=6,
        )
        ax_a.text(
            i, (o1 + o0 * 0.5) / 1000.0,
            f"{o0:,}",
            ha="center", va="center",
            fontsize=FS_ANNOT, fontweight="bold", color="#ffffff",
            zorder=4,
        )
        ax_a.text(
            i, 0.35,
            f"R={rv:.1f}",
            ha="center", va="bottom",
            fontsize=FS_ANNOT, color=COL_INK,
            zorder=4,
        )

    ax_a.annotate(
        "+145%\n0-shared\n(39→76L)",
        xy=(0.76, (ov_ge1[1] + ov0[1] * 0.72) / 1000.0),
        xytext=(-0.34, 7.2),
        fontsize=FS_ANNOT, fontweight="bold", color=COL_HUB_CRIMSON,
        arrowprops=dict(arrowstyle="->", color=COL_HUB_CRIMSON, lw=0.85),
        zorder=6,
    )
    ax_a.set_xticks(x_a)
    ax_a.set_xticklabels(p_lbls, fontsize=FS_TICK)
    ax_a.set_ylabel("Overlap Pairs (×10³)", fontsize=FS_LABEL)
    ax_a.set_ylim(0, 12.6)
    ax_a.set_yticks([0, 2, 4, 6, 8, 10])
    ax_a.set_title("(a) XY–Z Paradox (Masuta: 39L → 76L)", loc="left", pad=5)

    handles_a = [b_0, b_ge1, Line2D([0], [0], color=COL_PROP_BLUE, marker="D", markersize=4, lw=1.5, label="Layers K")]
    ax_a.legend(handles=handles_a, loc="upper center", ncol=3, fontsize=6.5, columnspacing=0.55, handlelength=0.95, handletextpad=0.25, borderpad=0.22)

    # ---- Panel (b): Strict 4-Azimuth FP vs TP Profile on DBLP TVCG (4 clean lines, NO 24 spaghetti) ----
    azs = [45, 135, 225, 315]
    x_az = np.arange(len(azs))
    prof_specs = [
        ("greedy-input", "Greedy", COL_BASE_SLATE, ":", "o"),
        ("base_3d", "Base 3D (λ=0)", COL_PROP_BLUE, "--", "s"),
        ("proj35_single_w05", "Single-Az (45°)", COL_BASE_AMBER, "-.", "^"),
        ("proj35_4dir_w10", "4-Dir (Ours)", COL_PROP_TEAL, "-", "D"),
    ]
    ax_b.grid(axis="y", linestyle=":", zorder=1)
    # Shaded separation bands between FP (upper) and TP (lower)
    ax_b.axhspan(505, 815, color="#fff1f2", alpha=0.32, zorder=0)
    ax_b.axhspan(390, 470, color="#f0fdfa", alpha=0.45, zorder=0)

    for cond, lbl, col, ls, mk in prof_specs:
        p4 = by_dc[("dblp_tvcg", cond)]["proj35_4dir"]
        fps = [float(p4[f"az{a}_fp"]["median"]) for a in azs]
        tps = [float(p4[f"az{a}_tp"]["median"]) for a in azs]
        is_ours = cond == "proj35_4dir_w10"
        ax_b.plot(
            x_az, fps, color=col, linestyle=ls, marker=mk,
            lw=1.8 if is_ours else 1.2, markersize=4.5 if is_ours else 3.6,
            label=lbl, zorder=4 if is_ours else 3,
        )
        ax_b.plot(
            x_az, tps, color=col, linestyle=ls, marker=mk,
            lw=1.2 if is_ours else 0.85, markersize=3.2 if is_ours else 2.6,
            alpha=0.72, zorder=3,
        )

    # Annotate Single-Az 225° spike vs 4-Dir flat worst-dir with zero text collision
    ax_b.annotate(
        "Single-Az 225°\nspike (737)",
        xy=(2.0, 737), xytext=(2.62, 770),
        ha="center", va="center",
        fontsize=FS_ANNOT, fontweight="bold", color="#b45309",
        arrowprops=dict(arrowstyle="->", color=COL_BASE_AMBER, lw=0.8),
        zorder=6,
    )
    ax_b.annotate(
        "Ours max_dir=629 (-15%)",
        xy=(2.0, 629), xytext=(1.65, 535),
        ha="center", va="center",
        fontsize=FS_ANNOT, fontweight="bold", color=COL_PROP_TEAL,
        arrowprops=dict(arrowstyle="->", color=COL_PROP_TEAL, lw=0.8),
        zorder=6,
    )
    ax_b.text(0.02, 0.96, "False Crossings FP (↓)", transform=ax_b.transAxes, fontsize=FS_ANNOT, fontweight="bold", color=COL_HUB_CRIMSON, va="top")
    ax_b.text(0.02, 0.34, "True Crossings TP (preserved ≈ 437)", transform=ax_b.transAxes, fontsize=FS_ANNOT, fontweight="bold", color=COL_PROP_TEAL, va="bottom")

    ax_b.set_xticks(x_az)
    ax_b.set_xticklabels([f"{a}°" for a in azs], fontsize=FS_TICK)
    ax_b.set_xlabel("Camera Azimuth (35° Elevation, DBLP TVCG)", fontsize=FS_LABEL)
    ax_b.set_ylabel("Projected Crossing Pairs", fontsize=FS_LABEL)
    ax_b.set_ylim(295, 830)
    ax_b.set_yticks([400, 500, 600, 700, 800])
    ax_b.set_title("(b) 4-Azimuth FP vs. TP Separation", loc="left", pad=5)
    ax_b.legend(loc="lower center", ncol=2, fontsize=6.5, columnspacing=0.65, handlelength=1.4, borderpad=0.22)

    # ---- Panel (c): Cross-Dataset 4-Dir Mean FP, Worst max_dir FP, and TP Ratio vs Base 3D ----
    ds_c = [
        ("dblp_tvcg", "TVCG"),
        ("cleaned_masuta_separated", "Masuta"),
        ("marseille_fixed", "Marseille"),
        ("dblp_thms_2023", "THMS"),
        ("dblp_tpami_2020", "TPAMI-20"),
    ]
    x_c = np.arange(len(ds_c))
    w_c = 0.25
    fp_mean_ours, fp_max_ours, fp_max_single, tp_mean_ours = [], [], [], []
    for ds, _ in ds_c:
        b = by_dc[(ds, "base_3d")]["proj35_4dir"]
        p = by_dc[(ds, "proj35_4dir_w10")]["proj35_4dir"]
        fp_mean_ours.append(float(p["mean_fp"]["median"]) / float(b["mean_fp"]["median"]) * 100.0)
        fp_max_ours.append(float(p["max_fp"]["median"]) / float(b["max_fp"]["median"]) * 100.0)
        tp_mean_ours.append(float(p["mean_tp"]["median"]) / float(b["mean_tp"]["median"]) * 100.0)
        if (ds, "proj35_single_w05") in by_dc:
            sg = by_dc[(ds, "proj35_single_w05")]["proj35_4dir"]
            fp_max_single.append(float(sg["max_fp"]["median"]) / float(b["max_fp"]["median"]) * 100.0)
        else:
            fp_max_single.append(np.nan)

    c_fp = ax_c.bar(x_c - w_c, fp_mean_ours, w_c, color=COL_PROP_TEAL, label="Ours Mean FP (↓)", zorder=3)
    c_mx = ax_c.bar(x_c, fp_max_ours, w_c, color=COL_PROP_BLUE, label="Ours max_dir FP (↓)", zorder=3)
    c_tp = ax_c.bar(x_c + w_c, tp_mean_ours, w_c, color=COL_BASE_SLATE_LT, edgecolor=COL_BASE_SLATE, lw=0.6, label="Ours Mean TP (≈100%)", zorder=3)

    # Overlay Single-Az worst-dir marker where measured
    for i, sv in enumerate(fp_max_single):
        if not np.isnan(sv):
            ax_c.scatter([x_c[i]], [sv], s=26, marker="^", color=COL_BASE_AMBER, edgecolors=COL_INK, linewidths=0.4, zorder=5,
                         label="Single-Az max_dir" if i == 0 else None)

    for i in range(len(ds_c)):
        ax_c.text(c_fp[i].get_x() + w_c / 2.0, fp_mean_ours[i] - 3.5, f"{fp_mean_ours[i]:.0f}", ha="center", va="top", fontsize=FS_ANNOT, fontweight="bold", color="#ffffff", zorder=4)
        ax_c.text(c_mx[i].get_x() + w_c / 2.0, fp_max_ours[i] - 10.5, f"{fp_max_ours[i]:.0f}", ha="center", va="top", fontsize=FS_ANNOT, fontweight="bold", color="#ffffff", zorder=4)

    ax_c.axhline(100.0, color=COL_BASE_SLATE, ls="--", lw=0.75, zorder=2)
    ax_c.grid(axis="y", linestyle=":", zorder=1)
    ax_c.set_xticks(x_c)
    ax_c.set_xticklabels([lbl for _, lbl in ds_c], fontsize=FS_TICK)
    ax_c.set_ylabel("% Relative to Base 3D", fontsize=FS_LABEL)
    ax_c.set_ylim(60, 126)
    ax_c.set_yticks([60, 75, 90, 100, 115])
    ax_c.set_title("(c) Cross-Dataset 4-Dir FP Cut & TP Safety", loc="left", pad=5)
    ax_c.legend(loc="upper right", ncol=2, fontsize=6.5, columnspacing=0.5, handlelength=1.0, handletextpad=0.25, borderpad=0.25)

    # ---- Panel (d): WP2 Shape Approaches Comparison (S0 vs S2 vs S2+S3 vs S4a Collapse) ----
    # From visnotes_visual_shape_study_01/run-02/summary.json on DBLP TVCG (primary public dataset)
    sh_dblp = shape["datasets"]["dblp_tvcg"]["variants"]
    sh_mas = shape["datasets"]["cleaned_masuta_separated"]["variants"]
    var_specs = [
        ("S0_raw", "S0\nRaw XY", COL_BASE_SLATE),
        ("S2_c2_repair", "S2\nC2 Safe", COL_PROP_TEAL),
        ("S2_S3_c2_fillet", "S2+S3\nC2+Fillet", COL_PROP_BLUE),
        ("S4a_unconstrained_env", "S4a\nUnconst.", COL_HUB_CRIMSON),
    ]
    x_d = np.arange(len(var_specs))
    w_d = 0.255

    # 3 normalized indices (% of S0_raw on DBLP TVCG):
    # 1) Isoperimetric Ratio (↓ better shape)
    # 2) 4-Dir Mean FP (↓ better projection)
    # 3) Total False Inclusions (↓ better topology)
    s0_iso = float(sh_dblp["S0_raw"]["metrics"]["mean_isoperimetric_ratio"])
    s0_fp = float(sh_dblp["S0_raw"]["metrics"]["proj35_4dir_fp_mean"])
    s0_fi = float(sh_dblp["S0_raw"]["metrics"]["total_false_inclusions"])

    iso_pct = [float(sh_dblp[k]["metrics"]["mean_isoperimetric_ratio"]) / s0_iso * 100.0 for k, _, _ in var_specs]
    fp_pct = [float(sh_dblp[k]["metrics"]["proj35_4dir_fp_mean"]) / s0_fp * 100.0 for k, _, _ in var_specs]
    fi_pct = [float(sh_dblp[k]["metrics"]["total_false_inclusions"]) / s0_fi * 100.0 for k, _, _ in var_specs]
    ov_cnt = [int(sh_dblp[k]["metrics"]["same_layer_overlaps"]) for k, _, _ in var_specs]
    voff = [float(sh_dblp[k]["metrics"]["max_vertex_offset_pct"]) for k, _, _ in var_specs]

    d1 = ax_d.bar(x_d - w_d, iso_pct, w_d, color=COL_PROP_BLUE, label="Isoperim. (↓ shape)", zorder=3)
    d2 = ax_d.bar(x_d, fp_pct, w_d, color=COL_PROP_TEAL, label="4-Dir FP (↓ proj.)", zorder=3)
    d3 = ax_d.bar(x_d + w_d, fi_pct, w_d, color=COL_HUB_CRIMSON, label="False Incl. (↓ topo.)", zorder=3)
    ax_d.axhline(100.0, color=COL_BASE_SLATE, ls="--", lw=0.75, zorder=2)
    ax_d.grid(axis="y", linestyle=":", zorder=1)
    ax_d.axvspan(0.55, 1.45, color="#f0fdfa", zorder=0)
    ax_d.axvspan(2.55, 3.45, color="#fff1f2", zorder=0)

    # Annotate exact percentages cleanly
    for i in range(len(var_specs)):
        ax_d.text(d1[i].get_x() + w_d / 2.0, iso_pct[i] + 5.0, f"{iso_pct[i]:.0f}%", ha="center", va="bottom", fontsize=FS_ANNOT, color=COL_PROP_BLUE)
        if i == 3:
            ax_d.text(d2[i].get_x() + w_d / 2.0 - 0.12, fp_pct[i] + 6.0, f"{fp_pct[i]:.0f}%", ha="center", va="bottom", fontsize=FS_ANNOT, fontweight="bold", color=COL_PROP_TEAL)
            ax_d.text(d3[i].get_x() + w_d / 2.0 + 0.14, fi_pct[i] + 6.0, f"{fi_pct[i]:.0f}%", ha="center", va="bottom", fontsize=FS_ANNOT, fontweight="bold", color=COL_HUB_CRIMSON)
        elif i in (1, 2):
            ax_d.text(d3[i].get_x() + w_d / 2.0 + 0.04, fi_pct[i] + 5.0, f"{fi_pct[i]:.0f}%", ha="center", va="bottom", fontsize=FS_ANNOT, color=COL_INK)

    # Safety status badges cleanly placed well above S2 bar (119.1%) with zero overlap between boxes
    ax_d.annotate(
        "0 overlaps · 0% offset\n(Adopted Base)",
        xy=(1.0, 122.0),
        xytext=(0.38, 174.0),
        ha="center", va="center", fontsize=FS_ANNOT, fontweight="bold", color=COL_PROP_TEAL,
        bbox=dict(boxstyle="round,pad=0.18", fc="#f0fdfa", ec="#5eead4", lw=0.7),
        arrowprops=dict(arrowstyle="->", color=COL_PROP_TEAL, lw=0.85, connectionstyle="arc3,rad=-0.12"),
        zorder=5,
    )
    ax_d.annotate(
        f"S4a Collapse:\n{ov_cnt[3]} overlaps\n+{sh_dblp['S4a_unconstrained_env']['metrics']['new_false_inclusions']:,} FI (DBLP)\n+{sh_mas['S4a_unconstrained_env']['metrics']['new_false_inclusions']:,} FI (Masuta)",
        xy=(2.76, 238),
        xytext=(1.88, 258),
        ha="center", va="center", fontsize=FS_ANNOT, fontweight="bold", color=COL_HUB_CRIMSON,
        bbox=dict(boxstyle="round,pad=0.20", fc="#fff1f2", ec="#fda4af", lw=0.7),
        arrowprops=dict(arrowstyle="->", color=COL_HUB_CRIMSON, lw=0.85),
        zorder=5,
    )

    ax_d.set_xticks(x_d)
    ax_d.set_xticklabels([lbl for _, lbl, _ in var_specs], fontsize=FS_TICK)
    ax_d.set_ylabel("% of S0 Raw XY (DBLP TVCG)", fontsize=FS_LABEL)
    ax_d.set_ylim(0, 365)
    ax_d.set_yticks([0, 100, 200, 300])
    ax_d.set_title("(d) WP2 Shape Study: Safe vs. S4a Collapse", loc="left", pad=5)
    ax_d.legend(loc="upper center", ncol=3, fontsize=6.5, columnspacing=0.45, handlelength=0.9, handletextpad=0.22, borderpad=0.22)

    meta = save_true_scale_figure(
        fig, out_dir, "fig3_paradox_shape_refreshed",
        "Fig. 3: XY-Z Paradox, Strict 4-Azimuth TP/FP Separation, and WP2 Shape Comparison",
    )
    meta["sources"] = [
        str(EXP05_PARADOX_PATH.relative_to(ROOT)).replace("\\", "/"),
        str(BENCH_SUMMARY_PATH.relative_to(ROOT)).replace("\\", "/"),
        str(SHAPE_STUDY_PATH.relative_to(ROOT)).replace("\\", "/"),
    ]
    meta["key_numbers"] = {
        "paradox_masuta": {
            "original_K": ks[0], "paper_K": ks[1],
            "original_ov0": ov0[0], "paper_ov0": ov0[1],
        },
        "dblp_4dir_fp_vs_single": {
            "single_az_max_fp": float(by_dc[("dblp_tvcg", "proj35_single_w05")]["proj35_4dir"]["max_fp"]["median"]),
            "ours_max_fp": float(by_dc[("dblp_tvcg", "proj35_4dir_w10")]["proj35_4dir"]["max_fp"]["median"]),
            "ours_mean_tp": float(by_dc[("dblp_tvcg", "proj35_4dir_w10")]["proj35_4dir"]["mean_tp"]["median"]),
        },
        "wp2_shape_dblp": {
            k: {
                "isoperim_pct": round(ip, 1),
                "fp_pct": round(fp, 1),
                "fi_pct": round(fi, 1),
                "same_layer_overlaps": ov,
                "max_vertex_offset_pct": vo,
            }
            for (k, _, _), ip, fp, fi, ov, vo in zip(var_specs, iso_pct, fp_pct, fi_pct, ov_cnt, voff)
        },
    }
    return meta


# ---------------------------------------------------------------------------
# Helpers for 1-hop selection (pad=0.02), 2D rendering, and Three.js batch capture
# ---------------------------------------------------------------------------
def edge_ring_coords(nodes_by_id: dict[int, dict], edge: dict) -> list[tuple[float, float]]:
    ring = [pt for pt, _ in groupby((float(nodes_by_id[u]["x"]), float(nodes_by_id[u]["y"])) for u in edge["nodes"])]
    if len(ring) > 1 and ring[-1] == ring[0]:
        ring.pop()
    return ring


def select_1hop_exact(
    payload: dict[str, Any],
    hub_id: int,
    pad_norm: float = 0.02,
) -> tuple[list[dict], list[dict], set[int], dict[int, str], tuple[float, float, float, float]]:
    """Select 1-hop focus + context edges at pad=0.02 with viewer_visnotes.js color order."""
    nodes_by_id = {int(n["id"]): n for n in payload["nodes"]}
    edges = payload["hyperedges"]
    focus_edges = [e for e in edges if hub_id in e["nodes"]]
    focus_ids = {e["id"] for e in focus_edges}
    nbr_verts = {int(u) for e in focus_edges for u in e["nodes"]}

    all_xs = [float(n["x"]) for n in nodes_by_id.values()]
    all_ys = [float(n["y"]) for n in nodes_by_id.values()]
    xy_span = max(max(all_xs) - min(all_xs), max(all_ys) - min(all_ys), 1e-6)
    pad = pad_norm * xy_span

    fxs = [float(nodes_by_id[u]["x"]) for u in nbr_verts]
    fys = [float(nodes_by_id[u]["y"]) for u in nbr_verts]
    f_minx, f_maxx = min(fxs), max(fxs)
    f_miny, f_maxy = min(fys), max(fys)

    ctx_edges = []
    for e in edges:
        if e["id"] in focus_ids:
            continue
        if any(int(u) in nbr_verts for u in e["nodes"]):
            ctx_edges.append(e)
            continue
        exs = [float(nodes_by_id[int(u)]["x"]) for u in e["nodes"]]
        eys = [float(nodes_by_id[int(u)]["y"]) for u in e["nodes"]]
        if max(exs) >= f_minx - pad and min(exs) <= f_maxx + pad and max(eys) >= f_miny - pad and min(eys) <= f_maxy + pad:
            ctx_edges.append(e)

    # Exact match with viewer_visnotes.js compareIncidentEdges:
    # descending unique member count, then ascending numeric edge id
    focus_sorted = sorted(focus_edges, key=lambda e: (-len(set(e["nodes"])), int(e["id"])))
    focus_colors = {e["id"]: OKABE_ITO_12[i % len(OKABE_ITO_12)] for i, e in enumerate(focus_sorted)}

    span_loc = max(f_maxx - f_minx, f_maxy - f_miny, 1e-3)
    margin = max(pad, span_loc * 0.08)
    local_box = (f_minx - margin, f_maxx + margin, f_miny - margin, f_maxy + margin)
    return focus_edges, ctx_edges, nbr_verts, focus_colors, local_box


def run_capture_batch(jobs: list[dict[str, Any]]) -> None:
    """Invoke capture_fig_shots.mjs in one headless Chrome session."""
    if not jobs:
        return
    with tempfile.TemporaryDirectory() as td:
        mpath = Path(td) / "jobs.json"
        mpath.write_text(json.dumps({"jobs": jobs}, indent=2), encoding="utf-8")
        subprocess.run(
            ["node", "--experimental-websocket", str(CAPTURE_MJS_PATH), "--manifest", str(mpath)],
            cwd=str(ROOT),
            check=True,
        )


def trim_uniform_border(img: Image.Image, bg_rgb: tuple[int, int, int] = (248, 250, 252), tol: int = 8, pad_px: int = 10) -> Image.Image:
    """Gently trim excess uniform background border while preserving aspect margin."""
    arr = np.asarray(img.convert("RGB"), dtype=np.int16)
    diff = np.abs(arr - np.array(bg_rgb, dtype=np.int16)).max(axis=2)
    mask = diff > tol
    if not np.any(mask):
        return img
    ys, xs = np.where(mask)
    y0 = max(0, int(ys.min()) - pad_px)
    y1 = min(arr.shape[0], int(ys.max()) + pad_px)
    x0 = max(0, int(xs.min()) - pad_px)
    x1 = min(arr.shape[1], int(xs.max()) + pad_px)
    return img.crop((x0, y0, x1, y1))


def fit_crop_aspect(img: Image.Image, target_aspect: float, bg_rgb: tuple[int, int, int] = (248, 250, 252)) -> Image.Image:
    """Pad or softly trim an image to match target_aspect (width/height) without clipping content."""
    w, h = img.size
    cur = w / max(h, 1)
    if abs(cur - target_aspect) < 0.02:
        return img
    if cur < target_aspect:
        new_w = int(round(h * target_aspect))
        canvas = Image.new("RGB", (new_w, h), bg_rgb)
        canvas.paste(img, ((new_w - w) // 2, 0))
        return canvas
    new_h = int(round(w / target_aspect))
    canvas = Image.new("RGB", (w, new_h), bg_rgb)
    canvas.paste(img, (0, (new_h - h) // 2))
    return canvas


def draw_panel_2d_with_overview(
    ax: plt.Axes,
    payload: dict[str, Any],
    hub_id: int,
    focus_edges: list[dict],
    ctx_edges: list[dict],
    focus_colors: dict[int, str],
    local_box: tuple[float, float, float, float],
) -> None:
    """Draw 1-hop Planar 2D (z=0) with a compact global overview inset in upper-left."""
    nodes_by_id = {int(n["id"]): n for n in payload["nodes"]}
    ax.set_facecolor(COL_STAGE)

    for e in ctx_edges:
        pts = edge_ring_coords(nodes_by_id, e)
        if len(pts) >= 3:
            ax.add_patch(MplPolygon(pts, closed=True, facecolor="#94a3b8", edgecolor="none", alpha=0.08, zorder=2))
            ax.add_patch(MplPolygon(pts, closed=True, facecolor="none", edgecolor="#64748b", alpha=0.35, lw=0.55, zorder=2))
        elif len(pts) == 2:
            ax.plot([pts[0][0], pts[1][0]], [pts[0][1], pts[1][1]], color="#64748b", alpha=0.35, lw=0.65, zorder=2)

    for e in focus_edges:
        col = focus_colors[e["id"]]
        pts = edge_ring_coords(nodes_by_id, e)
        if len(pts) >= 3:
            ax.add_patch(MplPolygon(pts, closed=True, facecolor=col, edgecolor="none", alpha=0.20, zorder=4))
            ax.add_patch(MplPolygon(pts, closed=True, facecolor="none", edgecolor=col, alpha=0.95, lw=1.15, zorder=5))
        elif len(pts) == 2:
            ax.plot([pts[0][0], pts[1][0]], [pts[0][1], pts[1][1]], color=col, alpha=0.95, lw=1.8, solid_capstyle="round", zorder=5)

    local_nodes = {int(u) for e in (focus_edges + ctx_edges) for u in e["nodes"]}
    ax.scatter(
        [float(nodes_by_id[u]["x"]) for u in local_nodes if u != hub_id],
        [float(nodes_by_id[u]["y"]) for u in local_nodes if u != hub_id],
        s=7, c="#475569", edgecolors="#ffffff", linewidths=0.3, zorder=6,
    )
    hx, hy = float(nodes_by_id[hub_id]["x"]), float(nodes_by_id[hub_id]["y"])
    ax.scatter([hx], [hy], s=46, c="#ffffff", zorder=8)
    ax.scatter([hx], [hy], s=26, c=COL_HUB_CRIMSON, zorder=9)
    ax.scatter([hx], [hy], s=7, c="#ffffff", zorder=10)

    xmin, xmax, ymin, ymax = local_box
    cx, cy = 0.5 * (xmin + xmax), 0.5 * (ymin + ymax)
    half = 0.5 * max(xmax - xmin, ymax - ymin)
    ax.set_xlim(cx - half, cx + half)
    ax.set_ylim(cy - half, cy + half)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_edgecolor("#cbd5e1")
        sp.set_linewidth(0.75)

    # Compact global 2D overview inset (bottom-left corner)
    ins = ax.inset_axes([0.03, 0.03, 0.36, 0.36])
    ins.set_facecolor("#ffffff")
    segs = []
    for e in payload["hyperedges"]:
        pts = edge_ring_coords(nodes_by_id, e)
        if len(pts) >= 2:
            for i in range(len(pts)):
                j = (i + 1) % len(pts)
                if len(pts) == 2 and i == 1:
                    break
                segs.append([pts[i], pts[j]])
    if segs:
        ins.add_collection(LineCollection(segs, colors="#cbd5e1", linewidths=0.3, alpha=0.85, zorder=1))
    all_x = [float(n["x"]) for n in nodes_by_id.values()]
    all_y = [float(n["y"]) for n in nodes_by_id.values()]
    ins.scatter(all_x, all_y, s=0.6, c="#94a3b8", alpha=0.6, linewidths=0, zorder=2)
    ins.add_patch(Rectangle((xmin, ymin), xmax - xmin, ymax - ymin, fc="#0369a1", alpha=0.14, ec=COL_PROP_BLUE, lw=0.9, zorder=3))
    ins.scatter([hx], [hy], s=10, c=COL_HUB_CRIMSON, edgecolors="#ffffff", linewidths=0.4, zorder=4)
    gspan = max(max(all_x) - min(all_x), max(all_y) - min(all_y), 1e-6)
    gpad = gspan * 0.05
    ins.set_xlim(min(all_x) - gpad, max(all_x) + gpad)
    ins.set_ylim(min(all_y) - gpad, max(all_y) + gpad)
    ins.set_aspect("equal", adjustable="box")
    ins.set_xticks([])
    ins.set_yticks([])
    for sp in ins.spines.values():
        sp.set_visible(True)
        sp.set_edgecolor("#64748b")
        sp.set_linewidth(0.7)


# ---------------------------------------------------------------------------
# Figure 1: Teaser (7.16" x 2.55")
# ---------------------------------------------------------------------------
def render_fig1_teaser(
    out_dir: Path = DEFAULT_OUT_DIR,
    extra_params: dict[str, Any] | None = None,
    skip_capture: bool = False,
) -> dict[str, Any]:
    """Generate Fig. 1 Teaser (7.16" x 2.55"):
       (a) 2D Overview + 1-hop -> (b) First-fit 2.5D (3x) -> (c) Proposed 2.5D (3x) -> (d) Expanded Focus Detail (3x)
    """
    apply_vgtc_style()
    sel = read_json(SELECTED_CASES_PATH)
    role = sel["recommended_roles"]["primary_public_c2_teaser"]
    ds_name = role["dataset"]
    hub_id = int(role["vertex_id"])
    hub_label = str(role["display_label"]).replace("_", " ")
    base_rel = role["sources"]["baseline"]["path"]
    prop_rel = role["sources"]["proposed"]["path"]

    base_payload = read_json(ROOT / base_rel)
    prop_payload = read_json(ROOT / prop_rel)
    focus_edges, ctx_edges, _, focus_colors, local_box = select_1hop_exact(prop_payload, hub_id, pad_norm=0.02)

    ff_layers = sorted({int(e["layer"]) for e in base_payload["hyperedges"] if hub_id in e["nodes"]})
    pr_layers = sorted({int(e["layer"]) for e in prop_payload["hyperedges"] if hub_id in e["nodes"]})
    k_val = len({int(e["layer"]) for e in prop_payload["hyperedges"]})

    # Capture 3x high-DPI Three.js panels for (b), (c), (d)
    shot_b = SHOT_CACHE_DIR / f"fig1_{ds_name}_v{hub_id}_firstfit_3x.png"
    shot_c = SHOT_CACHE_DIR / f"fig1_{ds_name}_v{hub_id}_proposed_3x.png"
    shot_d = SHOT_CACHE_DIR / f"fig1_{ds_name}_v{hub_id}_expanded_3x.png"

    expand_param = (extra_params or {}).get("expand_key", "expand")
    opaque_param = (extra_params or {}).get("opaque_key", "opaque")

    if not skip_capture:
        base_q = {
            "theme": "light",
            "style": "focus",
            "vertex": hub_id,
            "focuszoom": "1",
            "chromeless": "1",
            "cues": "1",
            "lang": "en",
            "az": "45",
            "el": "35",
        }
        jobs = [
            {
                "id": "fig1_b_firstfit",
                "a": base_rel,
                "out": str(shot_b),
                "width": 560,
                "height": 520,
                "dpr": 3,
                "query": {**base_q},
            },
            {
                "id": "fig1_c_proposed",
                "a": prop_rel,
                "out": str(shot_c),
                "width": 560,
                "height": 520,
                "dpr": 3,
                "query": {**base_q},
            },
            {
                "id": "fig1_d_expanded",
                "a": prop_rel,
                "out": str(shot_d),
                "width": 560,
                "height": 520,
                "dpr": 3,
                "query": {**base_q, expand_param: "2.3", opaque_param: "1", "el": "32"},
            },
        ]
        run_capture_batch(jobs)

    fig = plt.figure(figsize=(FIG_WIDTH_FULL, 2.55), dpi=PNG_DPI, facecolor=COL_BG)
    gs = fig.add_gridspec(
        1, 4,
        width_ratios=[1.0, 1.04, 1.04, 1.04],
        left=0.012, right=0.988, top=0.815, bottom=0.075,
        wspace=0.055,
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])
    ax_d = fig.add_subplot(gs[0, 3])

    draw_panel_2d_with_overview(ax_a, prop_payload, hub_id, focus_edges, ctx_edges, focus_colors, local_box)
    ax_a.set_title(f"(a) 2D Overview + 1-hop\n{len(focus_edges)} focus + {len(ctx_edges)} ctx (pad=0.02)", fontsize=7.1, fontweight="bold", color=COL_INK, pad=4)

    panel_specs = [
        (
            ax_b, shot_b,
            f"(b) First-Fit 2.5D (Baseline)\nSpan {role['span_baseline']} (L{ff_layers[0]}–L{ff_layers[-1]}) · $P_{{\\mathrm{{hub}}}}$={role['p_hub_baseline']}",
            COL_BASE_SLATE,
            f"$P_{{\\mathrm{{hub}}}}$ = {role['p_hub_baseline']} penetr.",
            COL_HUB_CRIMSON,
            "#fff1f2",
        ),
        (
            ax_c, shot_c,
            f"(c) Proposed 2.5D (4-Dir)\nSpan {role['span_proposed']} (L{pr_layers[0]}–L{pr_layers[-1]}) · $P_{{\\mathrm{{hub}}}}$={role['p_hub_proposed']}",
            COL_PROP_TEAL,
            f"Span -{role['span_reduction_pct']:.0f}% · $P_{{\\mathrm{{hub}}}}$ = 0",
            COL_PROP_TEAL,
            "#f0fdfa",
        ),
        (
            ax_d, shot_d,
            "(d) Expanded Focus Detail\nAccordion 2.3× · Opaque",
            COL_PROP_BLUE,
            "Local Z-stretch (order kept)",
            COL_PROP_BLUE,
            "#eff6ff",
        ),
    ]

    for ax, spath, title_txt, border_col, badge_txt, badge_col, badge_bg in panel_specs:
        im = Image.open(spath).convert("RGB")
        im = trim_uniform_border(im, pad_px=24)
        im = fit_crop_aspect(im, target_aspect=1.02)
        ax.imshow(im, interpolation="lanczos")
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_edgecolor(border_col if ax != ax_b else "#cbd5e1")
            sp.set_linewidth(1.0 if ax in (ax_c, ax_d) else 0.75)
        ax.set_title(title_txt, fontsize=7.1, fontweight="bold", color=border_col if ax in (ax_c, ax_d) else COL_INK, pad=4)
        ax.text(
            0.50, 0.035, badge_txt,
            transform=ax.transAxes, ha="center", va="bottom",
            fontsize=FS_ANNOT, fontweight="bold", color=badge_col,
            bbox=dict(boxstyle="round,pad=0.18", fc=badge_bg, ec=badge_col, lw=0.6, alpha=0.94),
        )

    # Top header banner using exact rendered seed-0 global metrics from selected_cases.json
    ds_entry = next(d for d in sel["datasets"] if d["dataset"] == ds_name)
    gm = ds_entry["global_metrics"]
    b_ff = int(gm["B_baseline"])
    b_pr = int(gm["B_proposed"])
    p_ff = int(gm["P_global_baseline"])
    p_pr = int(gm["P_global_proposed"])

    fig.text(
        0.5, 0.975,
        f"DBLP TVCG (C2, K={k_val}, seed-0) · Hub V{hub_id} (N. Henry Riche): "
        f"B {b_ff}→{b_pr} ({(b_pr-b_ff)/b_ff*100:+.0f}%), P(z) {p_ff}→{p_pr} ({(p_pr-p_ff)/p_ff*100:+.0f}%) · "
        f"Span {role['span_baseline']}→{role['span_proposed']} · $P_{{\\mathrm{{hub}}}}$ {role['p_hub_baseline']}→{role['p_hub_proposed']}",
        ha="center", va="top", fontsize=7.0, fontweight="bold", color=COL_INK,
    )

    meta = save_true_scale_figure(
        fig, out_dir, "fig1_teaser_refreshed",
        "Fig. 1: 1-hop Focus+Context Teaser (2D vs First-Fit vs Proposed vs Expanded Detail)",
    )
    meta["sources"] = [
        str(SELECTED_CASES_PATH.relative_to(ROOT)).replace("\\", "/"),
        base_rel,
        prop_rel,
        str(BENCH_SUMMARY_PATH.relative_to(ROOT)).replace("\\", "/"),
    ]
    meta["key_numbers"] = {
        "dataset": ds_name,
        "hub_id": hub_id,
        "hub_label": hub_label,
        "pad_norm": 0.02,
        "focus_edges": len(focus_edges),
        "context_edges": len(ctx_edges),
        "span_baseline": role["span_baseline"],
        "span_proposed": role["span_proposed"],
        "p_hub_baseline": role["p_hub_baseline"],
        "p_hub_proposed": role["p_hub_proposed"],
        "global_B": [b_ff, b_pr],
        "global_P": [p_ff, p_pr],
    }
    return meta


# ---------------------------------------------------------------------------
# Figure 4: Visual Ablation (Qu et al. Fig. 3 style) + Cross-Dataset Gallery
# ---------------------------------------------------------------------------
def render_fig4_ablation_gallery(
    out_dir: Path = DEFAULT_OUT_DIR,
    extra_params: dict[str, Any] | None = None,
    skip_capture: bool = False,
) -> dict[str, Any]:
    """Generate Fig. 4 (7.16" x 4.55"):
       Top row: 4-stage Visual Ablation (Legacy Flat -> Architectural Lit -> Opaque Slab -> Accordion Expand)
       Bottom row: 3-dataset Unified Gallery (Public DBLP TVCG, Organ Subgraph, High-Layer Masuta Adaptive)
    """
    apply_vgtc_style()
    sel = read_json(SELECTED_CASES_PATH)
    r_pub = sel["recommended_roles"]["primary_public_c2_teaser"]
    r_sec = sel["recommended_roles"]["secondary_public_dblp_tvcg"]
    r_org = sel["recommended_roles"]["best_organ_subgraph"]
    r_mas = sel["recommended_roles"]["high_layer_anonymized_c2"]

    expand_param = (extra_params or {}).get("expand_key", "expand")
    opaque_param = (extra_params or {}).get("opaque_key", "opaque")

    shots = {
        "ab1_legacy": SHOT_CACHE_DIR / "fig4_ab1_legacy.png",
        "ab2_arch": SHOT_CACHE_DIR / "fig4_ab2_arch_lit.png",
        "ab3_opaque": SHOT_CACHE_DIR / "fig4_ab3_opaque.png",
        "ab4_expand": SHOT_CACHE_DIR / "fig4_ab4_expand.png",
        "gal1_dblp": SHOT_CACHE_DIR / "fig4_gal1_dblp_v689.png",
        "gal2_organ": SHOT_CACHE_DIR / "fig4_gal2_organ_gyn_v32.png",
        "gal3_masuta": SHOT_CACHE_DIR / "fig4_gal3_masuta_v180.png",
    }

    if not skip_capture:
        base_q = {
            "theme": "light",
            "style": "focus",
            "focuszoom": "1",
            "chromeless": "1",
            "cues": "1",
            "lang": "en",
            "az": "45",
            "el": "35",
        }
        hide_legacy_chrome = """(() => {
            const hdr = document.querySelector('header'); if (hdr) hdr.style.display = 'none';
            const sb = document.querySelector('aside, .sidebar, #sidebar, #controls'); if (sb) sb.style.display = 'none';
            const top = document.querySelector('.pane-header'); if (top) top.style.display = 'none';
            const ov = document.querySelector('.overview-wrap, .overview'); if (ov) ov.style.display = 'none';
            window.dispatchEvent(new Event('resize'));
        })()"""
        jobs = [
            {
                "id": "fig4_ab1_legacy",
                "a": r_pub["sources"]["proposed"]["path"],
                "out": str(shots["ab1_legacy"]),
                "width": 720,
                "height": 620,
                "dpr": 2,
                "legacy": True,
                "cropSelector": "#pane-a canvas",
                "query": {"theme": "light", "style": "focus", "vertex": r_pub["vertex_id"], "focuszoom": "1", "cues": "1"},
            },
            {
                "id": "fig4_ab2_arch",
                "a": r_pub["sources"]["proposed"]["path"],
                "out": str(shots["ab2_arch"]),
                "width": 520,
                "height": 480,
                "dpr": 3,
                "query": {**base_q, "vertex": r_pub["vertex_id"]},
            },
            {
                "id": "fig4_ab3_opaque",
                "a": r_pub["sources"]["proposed"]["path"],
                "out": str(shots["ab3_opaque"]),
                "width": 520,
                "height": 480,
                "dpr": 3,
                "query": {**base_q, "vertex": r_pub["vertex_id"], opaque_param: "1"},
            },
            {
                "id": "fig4_ab4_expand",
                "a": r_pub["sources"]["proposed"]["path"],
                "out": str(shots["ab4_expand"]),
                "width": 520,
                "height": 480,
                "dpr": 3,
                "query": {**base_q, "vertex": r_pub["vertex_id"], expand_param: "2.3", opaque_param: "1"},
            },
            {
                "id": "fig4_gal1_dblp",
                "a": r_sec["sources"]["proposed"]["path"],
                "out": str(shots["gal1_dblp"]),
                "width": 640,
                "height": 500,
                "dpr": 3,
                "query": {**base_q, "vertex": r_sec["vertex_id"]},
            },
            {
                "id": "fig4_gal2_organ",
                "a": r_org["sources"]["proposed"]["path"],
                "out": str(shots["gal2_organ"]),
                "width": 640,
                "height": 500,
                "dpr": 3,
                "query": {**base_q, "vertex": r_org["vertex_id"], "anonymize": "1"},
            },
            {
                "id": "fig4_gal3_masuta",
                "a": r_mas["sources"]["proposed"]["path"],
                "out": str(shots["gal3_masuta"]),
                "width": 640,
                "height": 500,
                "dpr": 3,
                "query": {**base_q, "vertex": r_mas["vertex_id"], "anonymize": "1", expand_param: "1.8"},
            },
        ]
        run_capture_batch(jobs)

    fig = plt.figure(figsize=(FIG_WIDTH_FULL, 4.85), dpi=PNG_DPI, facecolor=COL_BG)
    gs_top = fig.add_gridspec(1, 4, left=0.012, right=0.988, top=0.885, bottom=0.550, wspace=0.055)
    gs_bot = fig.add_gridspec(1, 3, left=0.012, right=0.988, top=0.410, bottom=0.025, wspace=0.065)

    fig.text(0.012, 0.985, "Visual Ablation: Legacy Flat Renderer → Architectural 3D Model (DBLP TVCG C2, V68)", fontsize=FS_TITLE, fontweight="bold", color=COL_INK, va="top")
    fig.text(0.012, 0.515, "Cross-Dataset Three.js Architectural Gallery (Unified Style & Adaptive Plates)", fontsize=FS_TITLE, fontweight="bold", color=COL_INK, va="top")

    top_specs = [
        ("ab1_legacy", "(a1) Legacy Flat (Before)\nUnlit · 1px line · Blue frames", COL_BASE_SLATE),
        ("ab2_arch", "(a2) Lit 3D Slabs (WP3)\n3-pt light · Ribbons · Halo", COL_PROP_BLUE),
        ("ab3_opaque", "(a3) Opaque Slab Mode\nCrisp depth & occlusion", COL_PROP_BLUE),
        ("ab4_expand", "(a4) Accordion Expand (2.3×)\nLocal focus Z-stretch", COL_PROP_TEAL),
    ]
    for i, (k, title_txt, bcol) in enumerate(top_specs):
        ax = fig.add_subplot(gs_top[0, i])
        im = Image.open(shots[k]).convert("RGB")
        im = trim_uniform_border(im, pad_px=20)
        im = fit_crop_aspect(im, target_aspect=1.06)
        ax.imshow(im, interpolation="lanczos")
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_edgecolor(bcol if i == 3 else "#cbd5e1")
            sp.set_linewidth(1.0 if i == 3 else 0.75)
        ax.set_title(title_txt, fontsize=6.9, fontweight="bold", color=bcol if i >= 1 else COL_INK, pad=4)

    bot_specs = [
        (
            "gal1_dblp",
            f"(b1) DBLP TVCG (K=10, Public)\nV{r_sec['vertex_id']} · Span {r_sec['span_baseline']}→{r_sec['span_proposed']} · $P_{{\\mathrm{{hub}}}}$ {r_sec['p_hub_baseline']}→{r_sec['p_hub_proposed']}",
            "Public Co-Authorship",
            COL_PROP_BLUE,
        ),
        (
            "gal2_organ",
            f"(b2) Organ Gynecologic (K=14, Anon.)\nV_{r_org['vertex_id']} · Span {r_org['span_baseline']}→{r_org['span_proposed']} · $P_{{\\mathrm{{hub}}}}$ {r_org['p_hub_baseline']}→{r_org['p_hub_proposed']}",
            "Compact Organ Subgraph",
            COL_PROP_TEAL,
        ),
        (
            "gal3_masuta",
            f"(b3) Masuta C2 (K=40, Anon.)\nV_{r_mas['vertex_id']} · Span {r_mas['span_baseline']}→{r_mas['span_proposed']} (-95%) · $P_{{\\mathrm{{hub}}}}$ {r_mas['p_hub_baseline']}→{r_mas['p_hub_proposed']}",
            "Adaptive Plates (K > 25)",
            COL_HUB_CRIMSON,
        ),
    ]
    for i, (k, title_txt, badge, bcol) in enumerate(bot_specs):
        ax = fig.add_subplot(gs_bot[0, i])
        im = Image.open(shots[k]).convert("RGB")
        im = trim_uniform_border(im, pad_px=20)
        im = fit_crop_aspect(im, target_aspect=1.22)
        ax.imshow(im, interpolation="lanczos")
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_edgecolor("#cbd5e1")
            sp.set_linewidth(0.75)
        ax.set_title(title_txt, fontsize=6.9, fontweight="bold", color=COL_INK, pad=4)
        ax.text(
            0.03, 0.04, badge,
            transform=ax.transAxes, ha="left", va="bottom",
            fontsize=FS_ANNOT, fontweight="bold", color=bcol,
            bbox=dict(boxstyle="round,pad=0.16", fc="#ffffff", ec=bcol, lw=0.6, alpha=0.92),
        )

    meta = save_true_scale_figure(
        fig, out_dir, "fig4_ablation_gallery_refreshed",
        "Fig. 4: Visual Ablation and Cross-Dataset Architectural Gallery",
    )
    meta["sources"] = [
        str(SELECTED_CASES_PATH.relative_to(ROOT)).replace("\\", "/"),
        r_pub["sources"]["proposed"]["path"],
        r_sec["sources"]["proposed"]["path"],
        r_org["sources"]["proposed"]["path"],
        r_mas["sources"]["proposed"]["path"],
    ]
    meta["key_numbers"] = {
        "ablation_case": f"{r_pub['dataset']} V{r_pub['vertex_id']}",
        "gallery_cases": [
            f"{r_sec['dataset']} V{r_sec['vertex_id']} (Span {r_sec['span_baseline']}->{r_sec['span_proposed']}, P_hub {r_sec['p_hub_baseline']}->{r_sec['p_hub_proposed']})",
            f"{r_org['dataset']} V_{r_org['vertex_id']} (Span {r_org['span_baseline']}->{r_org['span_proposed']}, P_hub {r_org['p_hub_baseline']}->{r_org['p_hub_proposed']})",
            f"{r_mas['dataset']} V_{r_mas['vertex_id']} (Span {r_mas['span_baseline']}->{r_mas['span_proposed']}, P_hub {r_mas['p_hub_baseline']}->{r_mas['p_hub_proposed']})",
        ],
    }
    return meta


# ---------------------------------------------------------------------------
# Figure 5: Refreshed English UI Viewer Capture + 1-hop Mental Map Callouts
# ---------------------------------------------------------------------------
def render_fig5_viewer_case(
    out_dir: Path = DEFAULT_OUT_DIR,
    skip_capture: bool = False,
) -> dict[str, Any]:
    """Generate Fig. 5 (7.16" x 3.85"):
       (a) Live refreshed English UI (?lang=en) side-by-side capture with vector callouts
       (b) 1-hop Hub-Switch Mental Map Preservation (Global Z 100% vs Indep. 1-hop DSatur)
    """
    apply_vgtc_style()
    sel = read_json(SELECTED_CASES_PATH)
    c3 = read_json(C3_COUNTERFACTUAL_PATH)
    r_pub = sel["recommended_roles"]["primary_public_c2_teaser"]

    shot_ui = SHOT_CACHE_DIR / f"fig5_viewer_en_{r_pub['dataset']}_v{r_pub['vertex_id']}.png"
    if not skip_capture:
        jobs = [
            {
                "id": "fig5_viewer_en_ui",
                "a": r_pub["sources"]["baseline"]["path"],
                "b": r_pub["sources"]["proposed"]["path"],
                "out": str(shot_ui),
                "width": 1440,
                "height": 880,
                "dpr": 2,
                "query": {
                    "theme": "light",
                    "style": "focus",
                    "vertex": r_pub["vertex_id"],
                    "focuszoom": "1",
                    "cues": "1",
                    "lang": "en",
                    "az": "45",
                    "el": "35",
                },
            }
        ]
        run_capture_batch(jobs)

    fig = plt.figure(figsize=(FIG_WIDTH_FULL, 3.55), dpi=PNG_DPI, facecolor=COL_BG)
    gs = fig.add_gridspec(
        1, 2,
        width_ratios=[1.72, 0.88],
        left=0.010, right=0.985, top=0.905, bottom=0.135,
        wspace=0.175,
    )
    ax_ui = fig.add_subplot(gs[0, 0])
    ax_mm = fig.add_subplot(gs[0, 1])

    # ---- Panel (a): English UI Viewer Capture with external-margin callouts (ZERO UI occlusion) ----
    im = Image.open(shot_ui).convert("RGB")
    im_w, im_h = im.size
    ax_ui.imshow(im, extent=[0, im_w, im_h, 0], interpolation="lanczos", zorder=2)
    ax_ui.add_patch(Rectangle((0, 0), im_w, im_h, fc="none", ec="#94a3b8", lw=0.85, zorder=4))
    ax_ui.set_xlim(-0.01 * im_w, 1.01 * im_w)
    ax_ui.set_ylim(1.135 * im_h, -0.145 * im_h)
    ax_ui.set_aspect("equal", adjustable="box")
    ax_ui.axis("off")
    ax_ui.set_title(
        f"(a) Refreshed English UI (?lang=en) — DBLP TVCG (C2) V{r_pub['vertex_id']}",
        loc="left", fontsize=8.1, fontweight="bold", pad=4,
    )

    # All 3 callout pills sit cleanly in the white margins OUTSIDE the UI screenshot,
    # with arrows hitting exact targets without obscuring headers, dropdowns, or search inputs.
    callouts = [
        (
            (0.185 * im_w, 0.825 * im_h),
            (0.01 * im_w, 1.078 * im_h),
            "left",
            "1. English UI, View Presets & Focus Z-Expand",
            COL_PROP_BLUE,
            "arc3,rad=-0.10",
        ),
        (
            (0.409 * im_w, 0.355 * im_h),
            (0.00 * im_w, -0.078 * im_h),
            "left",
            "2. Baseline (Span 6, $P_{\\mathrm{hub}}$=3)",
            COL_HUB_CRIMSON,
            "arc3,rad=-0.12",
        ),
        (
            (0.785 * im_w, 0.285 * im_h),
            (1.00 * im_w, -0.078 * im_h),
            "right",
            "3. Proposed (Span 1, $P_{\\mathrm{hub}}$=0, matched)",
            COL_PROP_TEAL,
            "arc3,rad=0.08",
        ),
    ]
    for (tx, ty), (lx, ly), ha, label, col, conn in callouts:
        ax_ui.annotate(
            label,
            xy=(tx, ty), xycoords="data",
            xytext=(lx, ly), textcoords="data",
            ha=ha, va="center",
            fontsize=FS_ANNOT, fontweight="bold", color=col,
            bbox=dict(boxstyle="round,pad=0.18", fc="#ffffff", ec=col, lw=0.75, alpha=0.98),
            arrowprops=dict(arrowstyle="->", color=col, lw=1.05, connectionstyle=conn, shrinkA=2, shrinkB=2),
            zorder=8,
        )

    # ---- Panel (b): 1-hop Hub-Switch Mental Map Consistency ----
    ds_order = [
        ("dblp_tvcg", "DBLP TVCG\n(6 hubs)"),
        ("cleaned_masuta_separated", "Masuta-Sep\n(5 hubs)"),
    ]
    x_m = np.arange(len(ds_order))
    w_m = 0.255
    g_exact, i_exact, i_order, max_sh = [], [], [], []
    for ds_k, _ in ds_order:
        mm = c3["datasets"][ds_k]["mental_map_by_condition"]["proj35_4dir_w10"]["summary"]
        g_exact.append(float(mm["global_local_exact_z_match_rate"]) * 100.0)
        i_exact.append(float(mm["independent_local_mean_z_match_rate"]) * 100.0)
        i_order.append(float(mm["independent_pairwise_order_match_rate"]) * 100.0)
        max_sh.append(int(mm["independent_max_abs_z_shift"]))

    b1 = ax_mm.bar(x_m - w_m, g_exact, w_m, color=COL_PROP_TEAL, label="Global Z (Ours): Exact", zorder=3)
    b2 = ax_mm.bar(x_m, i_exact, w_m, color=COL_HUB_CRIMSON, label="Indep. 1-hop: Exact Z", zorder=3)
    b3 = ax_mm.bar(x_m + w_m, i_order, w_m, color=COL_BASE_AMBER, label="Indep. 1-hop: Order", zorder=3)
    ax_mm.grid(axis="y", linestyle=":", zorder=1)

    for bars, fmt, col in ((b1, "{:.0f}%", COL_PROP_TEAL), (b2, "{:.1f}%", COL_HUB_CRIMSON), (b3, "{:.1f}%", "#b45309")):
        for bar in bars:
            hv = bar.get_height()
            ax_mm.text(
                bar.get_x() + bar.get_width() / 2.0, hv + 2.2,
                fmt.format(hv),
                ha="center", va="bottom",
                fontsize=FS_ANNOT, fontweight="bold", color=col,
                bbox=dict(boxstyle="square,pad=0.05", fc="#ffffff", ec="none", alpha=0.82),
                zorder=5,
            )

    for xi, ms in zip(x_m, max_sh):
        ax_mm.text(
            xi + 0.05, 9.0,
            f"max|ΔZ|={ms}",
            ha="center", va="bottom",
            fontsize=FS_ANNOT, fontweight="bold", color="#9a3412",
            bbox=dict(boxstyle="round,pad=0.16", fc="#fff7ed", ec="#fdba74", lw=0.6),
            zorder=5,
        )

    ax_mm.set_xticks(x_m)
    ax_mm.set_xticklabels([lbl for _, lbl in ds_order], fontsize=FS_TICK)
    ax_mm.set_ylabel("Context Z Consistency (%)", fontsize=FS_LABEL)
    ax_mm.set_ylim(0, 152)
    ax_mm.set_yticks([0, 25, 50, 75, 100])
    ax_mm.set_title("(b) Mental Map on Hub Switch", loc="left", fontsize=8.1, pad=5)
    ax_mm.legend(loc="upper center", ncol=1, fontsize=6.5, handlelength=1.0, handletextpad=0.3, borderpad=0.22, labelspacing=0.2)

    meta = save_true_scale_figure(
        fig, out_dir, "fig5_viewer_case_refreshed",
        "Fig. 5: Interactive English Viewer Case Study and 1-hop Mental Map Preservation",
    )
    meta["sources"] = [
        str(SELECTED_CASES_PATH.relative_to(ROOT)).replace("\\", "/"),
        str(C3_COUNTERFACTUAL_PATH.relative_to(ROOT)).replace("\\", "/"),
        r_pub["sources"]["baseline"]["path"],
        r_pub["sources"]["proposed"]["path"],
    ]
    meta["key_numbers"] = {
        "viewer_case": f"{r_pub['dataset']} V{r_pub['vertex_id']}",
        "mental_map_global_exact_pct": 100.0,
        "mental_map_indep_exact_pct": {ds_k: round(v, 2) for (ds_k, _), v in zip(ds_order, i_exact)},
        "mental_map_indep_max_z_shift": {ds_k: s for (ds_k, _), s in zip(ds_order, max_sh)},
    }
    return meta


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Render refreshed IEEE VGTC 7.16-inch figures.")
    parser.add_argument("--figs", nargs="+", default=["all"], help="Which figure numbers to render (1..5 or all)")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--skip-capture", action="store_true", help="Reuse cached Three.js shots in _raw_shots/")
    parser.add_argument("--brain-dir", type=Path, default=None, help="Optional brain dir to copy Fig 1 & Fig 4 PNGs")
    args = parser.parse_args(argv)

    targets = {"1", "2", "3", "4", "5"} if "all" in args.figs else set(args.figs)
    results: list[dict[str, Any]] = []

    if "1" in targets:
        res1 = render_fig1_teaser(args.out_dir, skip_capture=args.skip_capture)
        results.append(res1)
        print("Rendered Fig. 1:", json.dumps(res1, ensure_ascii=False))
    if "2" in targets:
        res2 = render_fig2_benchmark(args.out_dir)
        results.append(res2)
        print("Rendered Fig. 2:", json.dumps(res2, ensure_ascii=False))
    if "3" in targets:
        res3 = render_fig3_paradox_shape(args.out_dir)
        results.append(res3)
        print("Rendered Fig. 3:", json.dumps(res3, ensure_ascii=False))
    if "4" in targets:
        res4 = render_fig4_ablation_gallery(args.out_dir, skip_capture=args.skip_capture)
        results.append(res4)
        print("Rendered Fig. 4:", json.dumps(res4, ensure_ascii=False))
    if "5" in targets:
        res5 = render_fig5_viewer_case(args.out_dir, skip_capture=args.skip_capture)
        results.append(res5)
        print("Rendered Fig. 5:", json.dumps(res5, ensure_ascii=False))

    if args.brain_dir is not None:
        args.brain_dir.mkdir(parents=True, exist_ok=True)
        for stem in ("fig1_teaser_refreshed", "fig4_ablation_gallery_refreshed"):
            src = args.out_dir / f"{stem}.png"
            if src.is_file():
                shutil.copy2(src, args.brain_dir / f"{stem}.png")

    manifest_path = args.out_dir / "figures_manifest.json"
    existing = read_json(manifest_path) if manifest_path.is_file() else {"figures": {}}
    for r in results:
        existing["figures"][r["stem"]] = r
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(json.dumps(existing, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
