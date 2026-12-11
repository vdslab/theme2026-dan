#!/usr/bin/env python3
"""Stage 2 Phase 2: Publication figures & Headless Chrome 3D viewer comparisons for `benchmark_v3`.

Generates under `results/experiments/coopt_v3_01/benchmark_v3/`:
  1. `figures/fig_v3_scale_fair_comparison.{pdf,png}`:
       9-dataset comparison across `A1_fixed_l0`, `B1_l05_l1`, `B0_sfdp_4dir`,
       `B0_fair`, `B2_coopt_mode_b`, and `CoOpt_v3_ScaleFair`.
  2. `figures/fig_v3_ablation.{pdf,png}`:
       4-dataset × 4-ablation impact breakdown (`CoOpt_v3_ScaleFair` vs
       `v3_no_stress`, `v3_no_area_energy`, `v3_no_multilevel_v2`, `v3_no_r1_gate`).
  3. `viewer_previews_v3/` (Headless Chrome 2x DPR, offline `viewer_visnotes.html`):
       - `viewer_v3_tpami20_b0fair_vs_v3.png`
       - `viewer_v3_masuta_b0fair_vs_v3_anon.png` (`anonymize=1` enforced)
       - `viewer_v3_overall_2x2.png`
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.coopt_v3_01.run_benchmark_v3 import DEFAULT_BENCH_OUT
from experiments.visnotes_ab_comparison_01.render_ab_gallery import NODE_BATCH_CAPTURE_MJS

METHOD_ORDER = (
    "A1_fixed_l0",
    "B1_l05_l1",
    "B0_sfdp_4dir",
    "B0_fair",
    "B2_coopt_mode_b",
    "CoOpt_v3_ScaleFair",
)
METHOD_LABELS = {
    "A1_fixed_l0": "A1 (Fixed-XY)",
    "B1_l05_l1": "B1 (L0.5+L1)",
    "B0_sfdp_4dir": "B0 (SFDP)",
    "B0_fair": "B0_fair (Scale-Fair)",
    "B2_coopt_mode_b": "B2 (CoOpt v2)",
    "CoOpt_v3_ScaleFair": "Co-Opt v3 (Ours)",
}
METHOD_COLORS = {
    "A1_fixed_l0": "#8d99ae",
    "B1_l05_l1": "#457b9d",
    "B0_sfdp_4dir": "#e9c46a",
    "B0_fair": "#f4a261",
    "B2_coopt_mode_b": "#9b5de5",
    "CoOpt_v3_ScaleFair": "#d62828",
}

DATASET_SHORT = {
    "dblp_tpami": "TPAMI\n(R1)",
    "dblp_tor_2020": "TOR20\n(R1)",
    "dblp_tvcg": "TVCG\n(R2)",
    "organ_urologic_from_csv": "Urol.\n(R2)",
    "organ_gynecologic_from_csv": "Gynec.\n(R2)",
    "marseille_fixed": "Marseille\n(R3)",
    "dblp_tpami_2020": "TPAMI20\n(R3)",
    "masuta_from_csv": "Masuta\n(R4)",
    "cleaned_masuta_separated": "Masuta-C\n(R4)",
}

ABLATION_ORDER = (
    "CoOpt_v3_ScaleFair",
    "v3_no_stress",
    "v3_no_area_energy",
    "v3_no_multilevel_v2",
    "v3_no_r1_gate",
)
ABLATION_LABELS = {
    "CoOpt_v3_ScaleFair": "Full v3",
    "v3_no_stress": "-Stress",
    "v3_no_area_energy": "-AreaE",
    "v3_no_multilevel_v2": "-MLv2",
    "v3_no_r1_gate": "-R1Gate",
}
ABLATION_COLORS = {
    "CoOpt_v3_ScaleFair": "#d62828",
    "v3_no_stress": "#2a9d8f",
    "v3_no_area_energy": "#e9c46a",
    "v3_no_multilevel_v2": "#457b9d",
    "v3_no_r1_gate": "#8d99ae",
}


def _setup_mpl() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 11.0,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.2,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.5,
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.8,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.dpi": 220,
        "pdf.fonttype": 42,
    })


def plot_scale_fair_comparison(summary: dict[str, Any], fig_dir: Path) -> tuple[Path, Path]:
    """Generate `fig_v3_scale_fair_comparison.{pdf,png}` across all 9 datasets."""
    _setup_mpl()
    datasets = summary["datasets"]
    by_dm = {(r["dataset"], r["method"]): r for r in summary["main_cases"]}

    x = np.arange(len(datasets), dtype=float)
    n_m = len(METHOD_ORDER)
    bar_w = 0.80 / n_m

    fig, axes = plt.subplots(2, 2, figsize=(15.5, 9.2), constrained_layout=False)
    fig.subplots_adjust(left=0.06, right=0.985, top=0.87, bottom=0.09, wspace=0.18, hspace=0.34)

    def _draw_grouped_bars(ax, metric_fn, ylabel: str, title: str, *, log_y: bool = False, annotate_v3: bool = True):
        for mi, m in enumerate(METHOD_ORDER):
            offset = (mi - (n_m - 1) / 2.0) * bar_w
            vals = []
            viols = []
            for ds in datasets:
                r = by_dm[(ds, m)]
                vals.append(float(metric_fn(r)))
                viols.append(int(r["scale_fair_metrics"]["min_visible_area_violations"]))
            plot_vals = [max(v, 0.8) if log_y else v for v in vals]
            bars = ax.bar(
                x + offset,
                plot_vals,
                width=bar_w * 0.92,
                color=METHOD_COLORS[m],
                edgecolor="#1e293b" if m == "CoOpt_v3_ScaleFair" else "white",
                linewidth=0.9 if m == "CoOpt_v3_ScaleFair" else 0.4,
                label=METHOD_LABELS[m],
                zorder=3,
            )
            # Mark area-shrinkage cheat bars (Viol > 0) with hatch on B0/B2
            for b_rect, v_cnt in zip(bars, viols):
                if v_cnt > 0 and m in ("B0_sfdp_4dir", "B2_coopt_mode_b"):
                    b_rect.set_hatch("///")
                    b_rect.set_edgecolor("#475569")
            if annotate_v3 and m == "CoOpt_v3_ScaleFair":
                for xi, v_raw, pv in zip(x + offset, vals, plot_vals):
                    txt = f"{int(round(v_raw))}" if v_raw >= 10 or abs(v_raw - round(v_raw)) < 1e-6 else f"{v_raw:.1f}"
                    y_txt = pv * 1.14 if log_y else pv + 0.02 * max(plot_vals + [1.0])
                    ax.text(xi, y_txt, txt, ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#991b1b")

        ax.set_xticks(x)
        ax.set_xticklabels([DATASET_SHORT.get(ds, ds) for ds in datasets])
        ax.set_ylabel(ylabel)
        ax.set_title(title, pad=8)
        ax.grid(axis="y", linestyle="--", alpha=0.35, zorder=0)
        if log_y:
            ax.set_yscale("log")
            ax.set_ylim(bottom=0.6)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    # Panel (a): Layer Count K
    _draw_grouped_bars(
        axes[0, 0],
        lambda r: r["metrics_3d"]["K"],
        ylabel="Layers K (lower is better)",
        title="(a) Layer Count K Across 9 Datasets (R1–R4)",
        log_y=False,
    )

    # Panel (b): 0-Shared Overlaps (log scale)
    _draw_grouped_bars(
        axes[0, 1],
        lambda r: r["metrics_3d"]["overlaps_0_shared"],
        ylabel="0-Shared Overlaps (log scale, +0.8 floor)",
        title="(b) 0-Shared Polygon Overlaps (Hatched = VisViol > 0)",
        log_y=True,
    )

    # Panel (c): 4-Dir Oblique Projection False Positives (FP4_core)
    _draw_grouped_bars(
        axes[1, 0],
        lambda r: r["metrics_3d"]["proj4_core_q5_95_mean_fp"],
        ylabel="4-Dir Projection FP (log scale, +0.8 floor)",
        title="(c) 4-Direction Oblique Projection Clutter (FP4_core)",
        log_y=True,
    )

    # Panel (d): Scale Fairness — VisViol (bars) + Fill Density annotations for R3/R4 & all datasets
    ax_d = axes[1, 1]
    for mi, m in enumerate(METHOD_ORDER):
        offset = (mi - (n_m - 1) / 2.0) * bar_w
        viols = [int(by_dm[(ds, m)]["scale_fair_metrics"]["min_visible_area_violations"]) for ds in datasets]
        fills = [float(by_dm[(ds, m)]["scale_fair_metrics"]["fill"]) for ds in datasets]
        ax_d.bar(
            x + offset,
            fills,
            width=bar_w * 0.92,
            color=METHOD_COLORS[m],
            edgecolor="#1e293b" if m == "CoOpt_v3_ScaleFair" else "white",
            linewidth=0.9 if m == "CoOpt_v3_ScaleFair" else 0.4,
            zorder=3,
        )
        for xi, fl, vc in zip(x + offset, fills, viols):
            if vc > 0:
                ax_d.scatter([xi], [fl + 0.14], marker="x", s=24, color="#0f172a", linewidths=1.1, zorder=5)
                if vc >= 50:
                    dx_off = -0.15 if m == "B0_sfdp_4dir" else 0.16
                    ax_d.text(
                        xi + dx_off,
                        fl + 0.34,
                        f"V={vc}",
                        ha="center",
                        va="bottom",
                        fontsize=6.8,
                        color="#0f172a",
                        fontweight="bold",
                        bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.82),
                    )
    ax_d.axhspan(0.8, 2.2, color="#dcfce7", alpha=0.35, zorder=1, label="Target R4 Fill Band [0.8, 2.2]")
    ax_d.axhline(2.5, color="#dc2626", linestyle=":", linewidth=1.0, alpha=0.75, zorder=2)
    ax_d.text(0.02, 2.62, "Overcrowding limit (fill = 2.5)", ha="left", va="bottom", fontsize=7.8, color="#b91c1c", fontweight="bold")
    ax_d.set_xticks(x)
    ax_d.set_xticklabels([DATASET_SHORT.get(ds, ds) for ds in datasets])
    ax_d.set_ylabel("Polygon Fill Density (sum Area / BBox Area)")
    ax_d.set_title("(d) Scale Fairness: Fill Density & Visibility Violations ('x' = Viol > 0)", pad=8)
    ax_d.set_ylim(0.0, max(3.6, max(r["scale_fair_metrics"]["fill"] for r in summary["main_cases"]) * 1.12))
    ax_d.grid(axis="y", linestyle="--", alpha=0.35, zorder=0)
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)

    # Shared figure title & legend
    handles = [Patch(facecolor=METHOD_COLORS[m], edgecolor="#1e293b" if m == "CoOpt_v3_ScaleFair" else "white", label=METHOD_LABELS[m]) for m in METHOD_ORDER]
    handles.append(Patch(facecolor="#e2e8f0", edgecolor="#475569", hatch="///", label="Hatched / 'x': VisViol > 0 (Shrinkage)"))
    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.945),
        ncol=4,
        frameon=True,
        facecolor="#f8fafc",
        edgecolor="#cbd5e1",
    )
    fig.suptitle(
        "Co-Opt v3 Scale-Fair Benchmark Across 9 Datasets (Uniform C1 4-Dir Z-SA, 20,000 iters, seed=0)",
        fontsize=13.0,
        fontweight="bold",
        y=0.985,
    )

    fig_dir.mkdir(parents=True, exist_ok=True)
    pdf_path = fig_dir / "fig_v3_scale_fair_comparison.pdf"
    png_path = fig_dir / "fig_v3_scale_fair_comparison.png"
    fig.savefig(pdf_path)
    fig.savefig(png_path, dpi=220)
    plt.close(fig)
    return pdf_path, png_path


def plot_ablation_figure(summary: dict[str, Any], fig_dir: Path) -> tuple[Path, Path]:
    """Generate `fig_v3_ablation.{pdf,png}` across the 4 ablation datasets."""
    _setup_mpl()
    abl_datasets = summary["ablation_datasets"]
    by_dm = {(r["dataset"], r["method"]): r for r in summary["main_cases"]}
    by_abl = {(r["dataset"], r["method"]): r for r in summary["ablation_cases"]}

    ds_titles = {
        "dblp_tpami": "dblp_tpami (R1: Sparse / Quasi-Planar)",
        "marseille_fixed": "marseille_fixed (R3: High-Clutter Spatial)",
        "dblp_tpami_2020": "dblp_tpami_2020 (R3: Large 947-Face Co-Authorship)",
        "masuta_from_csv": "masuta_from_csv (R4: High-Degree Giant Faces)",
    }

    fig, axes = plt.subplots(2, 2, figsize=(14.5, 8.8), constrained_layout=False)
    fig.subplots_adjust(left=0.065, right=0.975, top=0.86, bottom=0.09, wspace=0.22, hspace=0.38)

    for ax, ds in zip(axes.ravel(), abl_datasets):
        rows = []
        for var in ABLATION_ORDER:
            r = by_dm.get((ds, var)) if var == "CoOpt_v3_ScaleFair" else by_abl.get((ds, var))
            rows.append(r)

        x = np.arange(len(ABLATION_ORDER), dtype=float)
        width = 0.25

        # Normalize K, 0-Sh, FP4 relative to Full v3 (with safe denominator for zero values on R1)
        r_full = rows[0]
        k_vals = [int(r["metrics_3d"]["K"]) for r in rows]
        ov0_vals = [int(r["metrics_3d"]["overlaps_0_shared"]) for r in rows]
        fp4_vals = [float(r["metrics_3d"]["proj4_core_q5_95_mean_fp"]) for r in rows]
        viol_vals = [int(r["scale_fair_metrics"]["min_visible_area_violations"]) for r in rows]
        fill_vals = [float(r["scale_fair_metrics"]["fill"]) for r in rows]

        if ds == "dblp_tpami":
            # Plot absolute values directly because Full v3 has 0-Sh=0 and FP4=0
            b1 = ax.bar(x - width, k_vals, width=width, color="#2563eb", label="K (Layers)", zorder=3)
            b2 = ax.bar(x, ov0_vals, width=width, color="#d97706", label="0-Sh Overlaps", zorder=3)
            b3 = ax.bar(x + width, fp4_vals, width=width, color="#dc2626", label="FP4_core", zorder=3)
            ymax = max(max(k_vals), max(ov0_vals), max(fp4_vals), 4.0) * 1.38
            ax.set_ylim(0.0, ymax)
            ax.set_ylabel("Absolute Metric Value (lower is better)")
            for i in range(len(x)):
                ax.text(x[i] - width, k_vals[i] + 0.03 * ymax, f"{k_vals[i]}", ha="center", va="bottom", fontsize=7.5, color="#1d4ed8")
                ax.text(x[i], ov0_vals[i] + 0.03 * ymax, f"{ov0_vals[i]}", ha="center", va="bottom", fontsize=7.5, color="#b45309")
                ax.text(x[i] + width, fp4_vals[i] + 0.03 * ymax, f"{fp4_vals[i]:.1f}", ha="center", va="bottom", fontsize=7.5, color="#b91c1c")
                ax.text(
                    x[i],
                    ymax * 0.91,
                    f"Fill={fill_vals[i]:.2f}\nViol={viol_vals[i]}",
                    ha="center",
                    va="top",
                    fontsize=7.3,
                    bbox=dict(boxstyle="round,pad=0.22", facecolor="#fee2e2" if viol_vals[i] > 0 else "#f1f5f9", edgecolor="#94a3b8", lw=0.6),
                )
        else:
            k_rel = [v / max(k_vals[0], 1) for v in k_vals]
            ov0_rel = [v / max(ov0_vals[0], 1) for v in ov0_vals]
            fp4_rel = [v / max(fp4_vals[0], 1.0) for v in fp4_vals]
            ax.bar(x - width, k_rel, width=width, color="#2563eb", label="K / K(Full)", zorder=3)
            ax.bar(x, ov0_rel, width=width, color="#d97706", label="0-Sh / 0-Sh(Full)", zorder=3)
            ax.bar(x + width, fp4_rel, width=width, color="#dc2626", label="FP4 / FP4(Full)", zorder=3)
            ax.axhline(1.0, color="#0f172a", linestyle="--", linewidth=0.9, alpha=0.65, zorder=2)
            ymax = max(max(k_rel), max(ov0_rel), max(fp4_rel), 1.4) * 1.44
            ax.set_ylim(0.0, ymax)
            ax.set_ylabel("Ratio vs. Full Co-Opt v3 (1.0 = Full)")
            for i in range(len(x)):
                ax.text(x[i] - width, k_rel[i] + 0.045 * ymax, f"{k_vals[i]}", ha="center", va="bottom", fontsize=7.2, color="#1d4ed8", fontweight="bold")
                ax.text(x[i], ov0_rel[i] + 0.045 * ymax, f"{ov0_vals[i]}", ha="center", va="bottom", fontsize=7.0, color="#b45309")
                ax.text(x[i] + width, fp4_rel[i] + 0.045 * ymax, f"{fp4_vals[i]:.0f}", ha="center", va="bottom", fontsize=7.0, color="#b91c1c")
                badge_bg = "#fee2e2" if (viol_vals[i] > 0 or fill_vals[i] > 2.5) else "#f1f5f9"
                ax.text(
                    x[i],
                    ymax * 0.96,
                    f"Fill={fill_vals[i]:.2f}\nViol={viol_vals[i]}",
                    ha="center",
                    va="top",
                    fontsize=7.3,
                    bbox=dict(boxstyle="round,pad=0.22", facecolor=badge_bg, edgecolor="#94a3b8", lw=0.6),
                )

        ax.set_xticks(x)
        ax.set_xticklabels([ABLATION_LABELS[v] for v in ABLATION_ORDER])
        ax.set_title(ds_titles.get(ds, ds), pad=8)
        ax.grid(axis="y", linestyle="--", alpha=0.35, zorder=0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    legend_handles = [
        Patch(facecolor="#2563eb", label="Layer Count K (value annotated)"),
        Patch(facecolor="#d97706", label="0-Shared Overlaps (value annotated)"),
        Patch(facecolor="#dc2626", label="4-Dir Projection FP4_core (value annotated)"),
        Patch(facecolor="#fee2e2", edgecolor="#94a3b8", label="Red badge: VisViol > 0 or Fill > 2.5"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.935),
        ncol=4,
        frameon=True,
        facecolor="#f8fafc",
        edgecolor="#cbd5e1",
    )
    fig.suptitle(
        "Co-Opt v3 Ablation Study: Impact of Stress Majorization, Area Energy, Multilevel v2, and R1 Gate",
        fontsize=12.8,
        fontweight="bold",
        y=0.98,
    )

    fig_dir.mkdir(parents=True, exist_ok=True)
    pdf_path = fig_dir / "fig_v3_ablation.pdf"
    png_path = fig_dir / "fig_v3_ablation.png"
    fig.savefig(pdf_path)
    fig.savefig(png_path, dpi=220)
    plt.close(fig)
    return pdf_path, png_path


# ---------------------------------------------------------------------------
# Headless Chrome (2x DPR) 3D Viewer Side-by-Side Comparison Capture
# ---------------------------------------------------------------------------

def _load_font(size: int, bold: bool = False) -> ImageFont.ImageFont:
    candidates = [
        "C:/Windows/Fonts/segoeui" + ("b.ttf" if bold else ".ttf"),
        "C:/Windows/Fonts/arial" + ("bd.ttf" if bold else ".ttf"),
        "C:/Windows/Fonts/DejaVuSans" + ("-Bold.ttf" if bold else ".ttf"),
    ]
    for p in candidates:
        if Path(p).is_file():
            try:
                return ImageFont.truetype(p, size=size)
            except Exception:
                pass
    return ImageFont.load_default()


def _crop_dual_canvases(raw_img: Image.Image) -> Image.Image:
    """Extract only the symmetric left (#pane-a) and right (#pane-b) 3D viewport cards from the viewer screenshot."""
    w, h = raw_img.size
    x_left = int(round(w * 0.221))
    x_right = int(round(w * 0.973))
    y_top = int(round(h * 0.186))
    y_bot = int(round(h * 0.992))
    return raw_img.crop((x_left, y_top, x_right, y_bot))


def _annotate_pair_banner(
    raw_img: Image.Image,
    *,
    title: str,
    left_label: str,
    left_stats: str,
    right_label: str,
    right_stats: str,
) -> Image.Image:
    clean_view = _crop_dual_canvases(raw_img)
    w, h = clean_view.size
    header_h = 112
    canvas = Image.new("RGB", (w, h + header_h), (248, 250, 252))
    canvas.paste(clean_view, (0, header_h))
    draw = ImageDraw.Draw(canvas)

    f_title = _load_font(26, bold=True)
    f_sub = _load_font(20, bold=True)
    f_stat = _load_font(17, bold=False)

    # Top title bar
    draw.rectangle([0, 0, w, 46], fill=(15, 23, 42))
    draw.text((20, 9), title, fill=(248, 250, 252), font=f_title)

    # Left/Right sub-banners aligned with the symmetric dual viewport cards
    mid = w // 2
    draw.rectangle([0, 46, mid - 2, header_h], fill=(255, 247, 237))
    draw.rectangle([mid + 2, 46, w, header_h], fill=(254, 242, 242))
    draw.line([(mid, 46), (mid, h + header_h)], fill=(148, 163, 184), width=3)
    draw.line([(0, header_h - 1), (w, header_h - 1)], fill=(203, 213, 225), width=2)

    draw.text((18, 52), left_label, fill=(154, 52, 18), font=f_sub)
    draw.text((18, 82), left_stats, fill=(51, 65, 85), font=f_stat)

    draw.text((mid + 18, 52), right_label, fill=(153, 27, 27), font=f_sub)
    draw.text((mid + 18, 82), right_stats, fill=(51, 65, 85), font=f_stat)
    return canvas


def _fmt_case_stats(row: dict[str, Any]) -> str:
    sf = row["scale_fair_metrics"]
    m3 = row["metrics_3d"]
    m2 = row["metrics_2d_shape"]
    return (
        f"K={m3['K']} | B={float(m3['B']):.0f} | P={m3['P_inclusive']} | "
        f"0-Sh={m3['overlaps_0_shared']} | FP4={float(m3['proj4_core_q5_95_mean_fp']):.1f} | "
        f"Fill={sf['fill']:.2f} | Viol={sf['min_visible_area_violations']} | FI={m2['false_inclusion_contains']}"
    )


def capture_viewer_comparisons(summary: dict[str, Any], preview_dir: Path) -> list[Path]:
    """Capture 2x DPR Headless Chrome side-by-side 3D views (`B0_fair` vs `CoOpt_v3_ScaleFair`)."""
    preview_dir.mkdir(parents=True, exist_ok=True)
    by_dm = {(r["dataset"], r["method"]): r for r in summary["main_cases"]}

    pairs = [
        (
            "dblp_tpami_2020",
            "viewer_v3_tpami20_b0fair_vs_v3.png",
            "dblp_tpami_2020 (R3, 947 Faces): Scale-Fair B0_fair vs. Co-Opt v3 (az=45 deg, el=35 deg, 2x DPR)",
            False,
        ),
        (
            "masuta_from_csv",
            "viewer_v3_masuta_b0fair_vs_v3_anon.png",
            "masuta_from_csv (R4, Anonymized): Scale-Fair B0_fair vs. Co-Opt v3 (az=45 deg, el=35 deg, 2x DPR)",
            True,
        ),
    ]

    with tempfile.TemporaryDirectory(prefix="coopt_v3_viewer_") as tmpdir:
        tmp = Path(tmpdir)
        shots = []
        raw_paths: dict[str, Path] = {}
        for ds, out_name, _title, anonymize in pairs:
            r_b0 = by_dm[(ds, "B0_fair")]
            r_v3 = by_dm[(ds, "CoOpt_v3_ScaleFair")]
            p_b0 = (ROOT / r_b0["layout_path"]).resolve()
            p_v3 = (ROOT / r_v3["layout_path"]).resolve()
            n_edges_b0 = len(json.loads(p_b0.read_text(encoding="utf-8-sig"))["hyperedges"])
            n_edges_v3 = len(json.loads(p_v3.read_text(encoding="utf-8-sig"))["hyperedges"])
            raw_out = tmp / f"raw_{ds}.png"
            raw_paths[ds] = raw_out
            params: dict[str, Any] = {
                "az": 45,
                "el": 35,
                "pierce": 1,
                "hud": 0,
            }
            if anonymize:
                params["anonymize"] = 1
            shots.append({
                "id": f"v3_cmp_{ds}",
                "layout_a": str(p_b0),
                "layout_b": str(p_v3),
                "width": 1440,
                "height": 720,
                "dpr": 2,
                "params": params,
                "expected_edges_a": n_edges_b0,
                "expected_edges_b": n_edges_v3,
                "expect_vertex": False,
                "out": str(raw_out),
            })

        mjs_path = tmp / "batch_capture.mjs"
        cfg_path = tmp / "batch_cfg.json"
        mjs_path.write_text(NODE_BATCH_CAPTURE_MJS, encoding="utf-8")
        cfg_path.write_text(json.dumps({"root": str(ROOT), "shots": shots}, indent=2), encoding="utf-8")

        subprocess.run(["node", str(mjs_path), str(cfg_path)], cwd=str(ROOT), check=True)

        written: list[Path] = []
        annotated_imgs: list[Image.Image] = []
        for ds, out_name, title, _anon in pairs:
            r_b0 = by_dm[(ds, "B0_fair")]
            r_v3 = by_dm[(ds, "CoOpt_v3_ScaleFair")]
            raw_img = Image.open(raw_paths[ds]).convert("RGB")
            ann = _annotate_pair_banner(
                raw_img,
                title=title,
                left_label="LEFT: B0_fair (Scale-Fair SFDP + 4-Dir Z-SA)",
                left_stats=_fmt_case_stats(r_b0),
                right_label="RIGHT: Co-Opt v3 Scale-Fair (Stress + C++ L-BFGS + 4-Dir Z-SA)",
                right_stats=_fmt_case_stats(r_v3),
            )
            out_path = preview_dir / out_name
            ann.save(out_path, format="PNG")
            written.append(out_path)
            annotated_imgs.append(ann)

        # Compose 2x2 overall comparison (`viewer_v3_overall_2x2.png`)
        w_max = max(im.width for im in annotated_imgs)
        gap = 18
        h_total = sum(im.height for im in annotated_imgs) + gap
        overall = Image.new("RGB", (w_max, h_total), (226, 232, 240))
        y_cur = 0
        for im in annotated_imgs:
            overall.paste(im, (0, y_cur))
            y_cur += im.height + gap
        overall_path = preview_dir / "viewer_v3_overall_2x2.png"
        overall.save(overall_path, format="PNG")
        written.append(overall_path)
    return written


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bench-dir", type=Path, default=DEFAULT_BENCH_OUT)
    parser.add_argument("--skip-viewer", action="store_true", help="Only generate matplotlib figures")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    bench_dir = args.bench_dir.resolve()
    summary_path = bench_dir / "benchmark_v3_summary.json"
    if not summary_path.is_file():
        raise FileNotFoundError(f"Missing benchmark_v3_summary.json: {summary_path}")
    summary = json.loads(summary_path.read_text(encoding="utf-8-sig"))

    fig_dir = bench_dir / "figures"
    p1 = plot_scale_fair_comparison(summary, fig_dir)
    p2 = plot_ablation_figure(summary, fig_dir)
    print(f"[figures] wrote {p1[0].name}, {p1[1].name}, {p2[0].name}, {p2[1].name}", flush=True)

    if not args.skip_viewer:
        preview_dir = bench_dir / "viewer_previews_v3"
        v_paths = capture_viewer_comparisons(summary, preview_dir)
        print(f"[viewer] wrote {[p.name for p in v_paths]}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
