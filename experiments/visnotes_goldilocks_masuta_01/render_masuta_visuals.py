#!/usr/bin/env python3
"""Visual Comparison Renderer for visnotes_goldilocks_masuta_01 (Masuta Pathology Hypergraph).

Generates 3 publication-grade PNG figures strictly from saved verified outputs
(`results/experiments/visnotes_goldilocks_masuta_01/`), reusing the shared
depth-sorted subtle neutral-slate pillar helpers from `render_bench_visuals.py`:
  1. topdown_masuta_comparison.png
     - 2 datasets (masuta_cleaned, masuta_raw_full) x 5 methods unit-canvas [0, 1]^2
       2D top-down anti-clumping comparison (FixedXY / Qu2022 / Blind-2D / Anchored(0.25) / Free-2.5D).
  2. comparison_25d_masuta_pillars.png
     - 2 datasets x 5 columns fixed-step WYSIWYG 2.5D comparison with ALWAYS-ON
       depth-sorted fine translucent neutral-slate shared-vertex pillars + contact dots
       (Cols 1-3: FixedXY / Anchored(0.25) / Free-2.5D full stacks; Cols 4-5: densest 5-layer Z-slices).
  3. masuta_metrics_summary.png
     - 2 datasets x all 7 methods multi-seed (mean ± std) comparison across 6 key metrics:
       K (with omega_0 lower bound), X_2D (log), MVAR (+ MVAR_w5 markers, Qu2022 hatched FAIL),
       Canvas Coverage Cov, Median Radius r_med^pt (with 2.5pt threshold), and Angle Quality theta_p10.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import sys
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_goldilocks_bench_01.render_bench_visuals import (
    AMBER,
    BLUE,
    CRIMSON,
    GRID,
    INDIGO,
    INK,
    LAYER_MULTI_CMAP,
    LIGHT_GRID,
    LIGHT_MUTED,
    MUTED,
    SLATE,
    SLATE_PILLAR,
    SOFT_BG,
    TEAL,
    TITLE_BLACK,
    build_depth_sorted_pillar_layers,
    compute_shared_unit_25d_limits,
    extract_shared_vertex_pillars,
    load_json,
    load_tables,
    render_clean_25d_panel,
    render_clean_topdown_panel,
    setup_rcparams,
)
from experiments.visnotes_visibility import evaluate_z_slice_window_visibility


# ==============================================================================
# Figure 1: Unit-Canvas 2D Top-Down Comparison (2 Datasets x 5 Methods)
# ==============================================================================
def render_fig1_topdown_masuta(exp_dir: Path, out_path: Path) -> None:
    agg, s0 = load_tables(exp_dir)
    row_specs = [
        (
            "masuta_cleaned",
            "(a) masuta_cleaned — Official Cleaned Biomarkers [|V|=454, |E|=375, |F|=159, k_max=75, ω0=39, K_ref=40]",
        ),
        (
            "masuta_raw_full",
            "(b) masuta_raw_full — Raw CSV Full 381 Rows [|V|=609, |E|=381, |F|=162, k_max=156, ω0=40, K_ref=41]",
        ),
    ]
    col_specs = [
        ("proposed_fixedxy", "Initial 2D (FixedXY)", SLATE, TITLE_BLACK, False),
        ("qu2022_style_reg", "Qu2022-Style-Reg (FAIL)", CRIMSON, CRIMSON, True),
        ("blind_goldilocks_2d", "Blind-Goldilocks-2D", AMBER, AMBER, False),
        ("proposed_anchored_025", "Proposed Anchored (τ=0.25)", INDIGO, INDIGO, False),
        ("proposed_free", "Proposed Free-2.5D", BLUE, BLUE, False),
    ]

    fig = plt.figure(figsize=(19.2, 10.2), dpi=185, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        2,
        1,
        figure=fig,
        hspace=0.45,
        left=0.018,
        right=0.986,
        top=0.818,
        bottom=0.062,
    )

    fig.suptitle(
        "Masuta Pathology Hypergraph (masuta.csv): 2D Top-Down Anti-Clumping Comparison (Unit Canvas [0, 1]²)",
        fontsize=12.6,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.970,
    )
    fig.text(
        0.5,
        0.935,
        "Identical unit canvas [0, 1]² frame + convex-safe 14% filleted contours + vertex markers + layer_multi soft palette + subtle 16×16 density (panels: seed-0; banners: 3-seed mean±std).",
        ha="center",
        va="center",
        fontsize=8.7,
        color=MUTED,
    )

    legend_handles = [
        Patch(facecolor="#fcfdff", edgecolor="#475569", ls="--", lw=1.15, label="Unit canvas [0, 1]² frame"),
        Patch(facecolor="#8ec4f5", edgecolor="none", alpha=0.45, label="Subtle 16×16 face-centroid density"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.08), edgecolor="#064e3b", alpha=0.55, label="Lower layers (Teal)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.48), edgecolor="#1e3a8a", alpha=0.55, label="Middle layers (Blue/Indigo)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.95), edgecolor="#78350f", alpha=0.55, label="Upper layers (Amber)"),
        Line2D([0], [0], marker="o", ms=4.2, mfc="#1e293b", mec="#ffffff", ls="none", label="Vertex marker"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.900),
        ncol=6,
        frameon=False,
        fontsize=7.9,
        columnspacing=1.1,
    )

    for r_idx, (ds_key, ds_banner) in enumerate(row_specs):
        ldir = exp_dir / "layouts" / ds_key
        inner = gridspec.GridSpecFromSubplotSpec(1, 5, subplot_spec=outer[r_idx], wspace=0.055)
        axes_row: list[plt.Axes] = []

        for c_idx, (mkey, col_title, acc_col, t_col, is_paradox) in enumerate(col_specs):
            ax = fig.add_subplot(inner[0, c_idx])
            axes_row.append(ax)
            lay = load_json(ldir / f"{mkey}_seed0.json")
            row = s0[(ds_key, mkey)]

            k_cur = int(row["used_layers"])
            x2d = int(row["x2d"])
            x2d_red = float(row["x2d_reduction_pct"])
            si = int(row["self_intersections"])
            cov = float(row["cov_canvas"]) * 100.0
            r_pt = float(row["r_med_pt"])
            th10 = float(row["theta_p10_deg"])
            fair = row["fairness_passed"] == "True"

            line1 = (
                f"s0: K={k_cur} · X_2D={x2d:,} ({x2d_red:+.1f}%) · SI={si}"
                if c_idx > 0
                else f"s0: K={k_cur} (ref) · X_2D={x2d:,} · SI={si}"
            )
            fair_tag = "Fair:PASS" if fair else "Fair:FAIL"
            line2 = f"Cov={cov:.1f}% · r_pt={r_pt:.2f} · θ10={th10:.1f}° · {fair_tag}"

            render_clean_topdown_panel(
                ax,
                lay,
                show_density_bg=True,
                oob_warning=(is_paradox and not fair),
                title=col_title,
                title_color=t_col,
                subtitle=f"{line1}\n{line2}",
                accent_color=acc_col,
            )

        b0, b4 = axes_row[0].get_position(), axes_row[4].get_position()
        row_cx = 0.5 * (b0.x0 + b4.x1)
        row_top = max(b0.y1, b4.y1) + 0.023
        af = agg[(ds_key, "proposed_fixedxy")]
        aa = agg[(ds_key, "proposed_anchored_025")]
        ap = agg[(ds_key, "proposed_free")]
        aq = agg[(ds_key, "qu2022_style_reg")]
        summary_txt = (
            f"3-seed mean: Anchored K={float(aa['used_layers_mean']):.0f} (ω0) · X_2D {float(aa['x2d_mean']):,.0f} ({float(aa['x2d_reduction_pct_mean']):+.1f}%) · θ10={float(aa['theta_p10_deg_mean']):.1f}°  |  "
            f"Free Cov {float(af['cov_canvas_mean'])*100:.1f}%→{float(ap['cov_canvas_mean'])*100:.1f}%  |  "
            f"Qu2022 SI={int(round(float(aq['self_intersections_mean'])))} FAIL"
        )
        fig.text(
            row_cx,
            row_top,
            f"{ds_banner}   |   {summary_txt}",
            ha="center",
            va="bottom",
            fontsize=7.95,
            fontweight="bold",
            color=TITLE_BLACK,
            bbox=dict(boxstyle="round,pad=0.20", facecolor=SOFT_BG, edgecolor=GRID, linewidth=0.75),
        )

    fig.text(
        0.5,
        0.010,
        "High-arity pathology findings (k_max=75/156, 8–9 faces with k≥50): Qu2022 suffers severe self-intersections (115–116/159–162 faces, 0/3 FAIL), whereas Anchored(0.25) hits clique bound ω0 with minimal X_2D and zero SI, and Free-2.5D doubles canvas coverage cleanly.",
        ha="center",
        va="bottom",
        fontsize=7.7,
        color=MUTED,
        style="italic",
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=185, facecolor="#ffffff")
    plt.close(fig)


# ==============================================================================
# Figure 2: 2.5D Fixed-Step WYSIWYG Comparison with Always-On Slate Pillars + 5-Layer Z-Slice
# ==============================================================================
def render_fig2_25d_masuta_pillars(exp_dir: Path, out_path: Path) -> None:
    agg, s0 = load_tables(exp_dir)
    row_specs = [
        (
            "masuta_cleaned",
            "(Row 1) masuta_cleaned [Official Cleaned · |V|=454, |F|=159, k_max=75, ω0=39, K_ref=40, δ_vis=0.0192]",
        ),
        (
            "masuta_raw_full",
            "(Row 2) masuta_raw_full [Raw CSV Full 381 Rows · |V|=609, |F|=162, k_max=156, ω0=40, K_ref=41, δ_vis=0.0188]",
        ),
    ]

    fig = plt.figure(figsize=(19.2, 11.4), dpi=185, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        2,
        1,
        figure=fig,
        hspace=0.44,
        left=0.016,
        right=0.986,
        top=0.822,
        bottom=0.062,
    )

    fig.suptitle(
        "Masuta Pathology 2.5D Stack Comparison: Depth-Sorted Always-On Slate Shared-Vertex Pillars & 5-Layer Z-Slice (seed-0)",
        fontsize=12.2,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.972,
    )
    fig.text(
        0.5,
        0.937,
        "Identical fixed δ_vis(K_ref), el=35°, az=45° & shared axis bounds per row. All multi-layer shared vertices are linked via depth-sorted fine translucent slate pillars + layer-contact dots (zero foreground red birdcage).",
        ha="center",
        va="center",
        fontsize=8.55,
        color=MUTED,
    )

    legend_handles = [
        Patch(facecolor=LAYER_MULTI_CMAP(0.05), edgecolor="#064e3b", alpha=0.55, label="Lower layers (Teal)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.45), edgecolor="#1e3a8a", alpha=0.55, label="Middle layers (Blue/Indigo)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.95), edgecolor="#78350f", alpha=0.55, label="Upper layers (Amber)"),
        Line2D([0], [0], color=SLATE_PILLAR, lw=1.2, alpha=0.72, label="Shared-vertex pillar (depth-sorted slate)"),
        Line2D([0], [0], marker="o", ms=3.8, mfc="#334155", mec="none", ls="none", label="Layer contact / vertex dot"),
        Line2D([0], [0], color=AMBER, lw=2.4, label="Active 5-layer Z-slice rail band"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.905),
        ncol=6,
        frameon=False,
        fontsize=7.85,
        columnspacing=1.0,
    )

    for r_idx, (ds_key, ds_lbl) in enumerate(row_specs):
        ldir = exp_dir / "layouts" / ds_key
        fix_lay = load_json(ldir / "proposed_fixedxy_seed0.json")
        anc_lay = load_json(ldir / "proposed_anchored_025_seed0.json")
        fr_lay = load_json(ldir / "proposed_free_seed0.json")

        r_fix = s0[(ds_key, "proposed_fixedxy")]
        r_anc = s0[(ds_key, "proposed_anchored_025")]
        r_fr = s0[(ds_key, "proposed_free")]
        delta_vis = float(r_fix["delta_vis"])

        zsw_fix = evaluate_z_slice_window_visibility(
            fix_lay, layer_heights=fix_lay.get("layer_heights"), z_step_ratio=delta_vis, window_size=5
        )
        zsw_fr = evaluate_z_slice_window_visibility(
            fr_lay, layer_heights=fr_lay.get("layer_heights"), z_step_ratio=delta_vis, window_size=5
        )
        band_fix = (int(zsw_fix["densest_window_start"]), int(zsw_fix["densest_window_end"]))
        band_fr = (int(zsw_fr["densest_window_start"]), int(zsw_fr["densest_window_end"]))

        xlim_row, ylim_row = compute_shared_unit_25d_limits([fix_lay, anc_lay, fr_lay], delta_vis, include_z_rail=True)
        # Add generous shared right margin so right-side Z-rail labels never touch panel border
        dx_r = xlim_row[1] - xlim_row[0]
        xlim_row = (xlim_row[0], xlim_row[1] + 0.08 * dx_r)

        inner = gridspec.GridSpecFromSubplotSpec(1, 5, subplot_spec=outer[r_idx], wspace=0.055)
        axes = [fig.add_subplot(inner[0, c]) for c in range(5)]

        render_clean_25d_panel(
            axes[0],
            fix_lay,
            delta_vis=delta_vis,
            fixed_xlim=xlim_row,
            fixed_ylim=ylim_row,
            show_shared_pillars=True,
            title=f"(1) Proposed-FixedXY (K={r_fix['used_layers']})",
            title_color=TEAL,
            subtitle=(
                f"MVAR={float(r_fix['mvar']):.3f} (best) · CVR80={float(r_fix['cvr80']):.3f}\n"
                f"X2D={int(r_fix['x2d']):,} · X2.5D={float(r_fix['x25d']):,.0f} · Cov={float(r_fix['cov_canvas'])*100:.1f}%"
            ),
            accent_color=TEAL,
        )
        render_clean_25d_panel(
            axes[1],
            anc_lay,
            delta_vis=delta_vis,
            fixed_xlim=xlim_row,
            fixed_ylim=ylim_row,
            show_shared_pillars=True,
            title=f"(2) Anchored τ=0.25 (K={r_anc['used_layers']}=ω0)",
            title_color=INDIGO,
            subtitle=(
                f"MVAR={float(r_anc['mvar']):.3f} · X2D={int(r_anc['x2d']):,} (min)\n"
                f"X2.5D={float(r_anc['x25d']):,.0f} · θ10={float(r_anc['theta_p10_deg']):.1f}° · Cov={float(r_anc['cov_canvas'])*100:.1f}%"
            ),
            accent_color=INDIGO,
        )
        render_clean_25d_panel(
            axes[2],
            fr_lay,
            delta_vis=delta_vis,
            fixed_xlim=xlim_row,
            fixed_ylim=ylim_row,
            show_shared_pillars=True,
            title=f"(3) Proposed Free-2.5D (K={r_fr['used_layers']})",
            title_color=BLUE,
            subtitle=(
                f"MVAR={float(r_fr['mvar']):.3f} · MVARw5={float(r_fr['mvar_w5']):.3f}\n"
                f"X2D={int(r_fr['x2d']):,} · Cov={float(r_fr['cov_canvas'])*100:.1f}% · r_pt={float(r_fr['r_med_pt']):.2f}"
            ),
            accent_color=BLUE,
        )
        render_clean_25d_panel(
            axes[3],
            fix_lay,
            delta_vis=delta_vis,
            z_slice=band_fix,
            fixed_xlim=xlim_row,
            fixed_ylim=ylim_row,
            show_shared_pillars=True,
            title=f"(4) FixedXY 5-Layer Z-Slice (L{band_fix[0]}–L{band_fix[1]})",
            title_color=SLATE,
            subtitle=(
                f"MVAR_w5={float(r_fix['mvar_w5']):.3f} · X2.5D_w5={float(r_fix['x25d_w5']):,.0f}\n"
                f"Compact initial core (Cov={float(r_fix['cov_canvas'])*100:.1f}%, θ10={float(r_fix['theta_p10_deg']):.1f}°)"
            ),
            accent_color=SLATE,
        )
        render_clean_25d_panel(
            axes[4],
            fr_lay,
            delta_vis=delta_vis,
            z_slice=band_fr,
            fixed_xlim=xlim_row,
            fixed_ylim=ylim_row,
            show_shared_pillars=True,
            title=f"(5) Free-2.5D 5-Layer Z-Slice (L{band_fr[0]}–L{band_fr[1]})",
            title_color=BLUE,
            subtitle=(
                f"MVAR_w5={float(r_fr['mvar_w5']):.3f} · X2.5D_w5={float(r_fr['x25d_w5']):,.0f}\n"
                f"2× expanded slice faces (Cov={float(r_fr['cov_canvas'])*100:.1f}%, r_pt={float(r_fr['r_med_pt']):.2f}pt)"
            ),
            accent_color=BLUE,
        )

        b0, b4 = axes[0].get_position(), axes[4].get_position()
        row_cx = 0.5 * (b0.x0 + b4.x1)
        row_top = max(b0.y1, b4.y1) + 0.023
        af = agg[(ds_key, "proposed_fixedxy")]
        aa = agg[(ds_key, "proposed_anchored_025")]
        ap = agg[(ds_key, "proposed_free")]
        banner_note = (
            f"3-seed mean: FixedXY MVAR={float(af['mvar_mean']):.3f} (best) · "
            f"Anchored K={float(aa['used_layers_mean']):.0f} & X2D={float(aa['x2d_mean']):,.0f} (min) · "
            f"Free Cov={float(ap['cov_canvas_mean'])*100:.1f}% & MVARw5={float(ap['mvar_w5_mean']):.3f}"
        )
        fig.text(
            row_cx,
            row_top,
            f"{ds_lbl}   |   {banner_note}",
            ha="center",
            va="bottom",
            fontsize=8.1,
            fontweight="bold",
            color=TITLE_BLACK,
            bbox=dict(boxstyle="round,pad=0.20", facecolor=SOFT_BG, edgecolor=GRID, linewidth=0.75),
        )

    fig.text(
        0.5,
        0.010,
        "Complementary Regime II trade-off on ~40-layer pathology stacks (8–9 high-arity faces k=46–156): FixedXY maximizes global MVAR, Anchored(0.25) hits ω0 with minimum crossings & best θ10, and Free-2.5D doubles canvas spread while keeping 5-layer Z-slice MVARw5≈0.60.",
        ha="center",
        va="bottom",
        fontsize=7.65,
        color=MUTED,
        style="italic",
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=185, facecolor="#ffffff")
    plt.close(fig)


# ==============================================================================
# Figure 3: All-7-Method Multi-Seed Metrics Summary (2 Datasets x 6 Metrics)
# ==============================================================================
def render_fig3_masuta_metrics(exp_dir: Path, out_path: Path) -> None:
    agg, _ = load_tables(exp_dir)
    datasets = [
        ("masuta_cleaned", "masuta_cleaned\n(|F|=159, k_max=75, ω0=39)", 39),
        ("masuta_raw_full", "masuta_raw_full\n(|F|=162, k_max=156, ω0=40)", 40),
    ]
    methods = [
        ("greedy_firstfit", "Greedy-FF (n=1)", "#94a3b8", False),
        ("legacy_4dir", "Legacy-4Dir", "#64748b", False),
        ("proposed_fixedxy", "Proposed-FixedXY", TEAL, False),
        ("qu2022_style_reg", "Qu2022 (0/3 FAIL)", CRIMSON, True),
        ("blind_goldilocks_2d", "Blind-2D", AMBER, False),
        ("proposed_anchored_025", "Anchored (0.25)", INDIGO, False),
        ("proposed_free", "Proposed Free-2.5D", BLUE, False),
    ]

    fig = plt.figure(figsize=(17.6, 10.6), dpi=185, facecolor="#ffffff")
    gs = gridspec.GridSpec(
        2,
        3,
        figure=fig,
        wspace=0.26,
        hspace=0.38,
        left=0.058,
        right=0.975,
        top=0.835,
        bottom=0.090,
    )

    fig.suptitle(
        "Masuta Pathology Multi-Seed Quantitative Comparison: All 7 Methods Across 6 Key Metrics (mean ± std, 38/38 Verified)",
        fontsize=12.6,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.968,
    )
    fig.text(
        0.5,
        0.933,
        "Commit 13cb42c (git_dirty=false), single-thread BLAS, fixed δ_vis(K_ref), z_budget_final=8000 (n=3 seeds; Greedy n=1). Hatched crimson bars indicate Qu2022 fairness FAIL (115–116 self-intersections).",
        ha="center",
        va="center",
        fontsize=8.65,
        color=MUTED,
    )

    legend_handles = [
        Patch(
            facecolor=col,
            edgecolor="#7f1d1d" if is_fail else "none",
            hatch="///" if is_fail else None,
            alpha=0.84,
            label=lbl,
        )
        for _, lbl, col, is_fail in methods
    ] + [
        Line2D([0], [0], marker="D", ms=4.5, mfc="#ffffff", mec=INK, ls="none", label="MVARw5 (Panel c)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.897),
        ncol=4,
        frameon=False,
        fontsize=8.0,
        columnspacing=1.35,
    )

    x_ds = np.arange(len(datasets), dtype=np.float64)
    n_m = len(methods)
    bw = 0.108

    panel_specs = [
        ("(a) Used Layers $K$ (↓, lower is better)", "used_layers_mean", "used_layers_std", "Used Layers $K$ (↓)", False, 1.0, (0, 68), "k"),
        ("(b) 2D Crossings $X_{\\mathrm{2D}}$ (↓, log scale)", "x2d_mean", "x2d_std", "$X_{\\mathrm{2D}}$ (↓, log)", True, 1.0, (8e3, 4.5e5), "x2d"),
        ("(c) Full MVAR (bars) & 5-Layer MVARw5 (◇) (↑)", "mvar_mean", "mvar_std", "Visible Area Ratio (↑)", False, 1.0, (0.0, 0.78), "mvar"),
        ("(d) Canvas Coverage Cov (%) (↑)", "cov_canvas_mean", "cov_canvas_std", "Canvas Coverage (%) (↑)", False, 100.0, (0, 38), "cov"),
        ("(e) Median Face Radius $r_{\\mathrm{med}}^{\\mathrm{pt}}$ (pt) (↑)", "r_med_pt_mean", "r_med_pt_std", "$r_{\\mathrm{med}}^{\\mathrm{pt}}$ (pt) (↑)", False, 1.0, (0, 8.2), "rpt"),
        ("(f) Angle Quality $\\theta_{p10}$ (°) (↑)", "theta_p10_deg_mean", "theta_p10_deg_std", "$\\theta_{p10}$ (°) (↑)", False, 1.0, (0, 7.6), "theta"),
    ]

    for p_idx, (ptitle, mcol, scol, ylbl, is_log, scale_f, ylim_r, tag) in enumerate(panel_specs):
        ax = fig.add_subplot(gs[p_idx // 3, p_idx % 3])
        ax.grid(True, axis="y", color=LIGHT_GRID, ls="--", lw=0.55, zorder=0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        for mi, (mkey, _, col, is_fail) in enumerate(methods):
            offs = x_ds + (mi - (n_m - 1) / 2.0) * bw
            means = [float(agg[(dk, mkey)][mcol]) * scale_f for dk, _, _ in datasets]
            stds = [float(agg[(dk, mkey)][scol]) * scale_f for dk, _, _ in datasets]

            ax.bar(
                offs,
                means,
                yerr=stds if not is_log else None,
                capsize=1.8 if not is_log else 0.0,
                error_kw=dict(ecolor=INK, lw=0.70, alpha=0.75),
                width=bw * 0.88,
                color=col,
                edgecolor="#7f1d1d" if is_fail else "none",
                linewidth=0.75 if is_fail else 0.0,
                hatch="///" if is_fail else None,
                alpha=0.84,
                zorder=3,
            )

            # Value labels on key highlight methods + Qu2022 FAIL callout
            for di, (ox, mv, sv) in enumerate(zip(offs, means, stds)):
                if tag == "k" and mkey in ("proposed_fixedxy", "qu2022_style_reg", "proposed_anchored_025", "proposed_free"):
                    ax.text(
                        ox,
                        mv + sv + 1.3,
                        f"{mv:.0f}" if abs(mv - round(mv)) < 0.05 else f"{mv:.1f}",
                        ha="center",
                        va="bottom",
                        fontsize=6.3,
                        fontweight="bold",
                        color=CRIMSON if is_fail else col,
                        bbox=dict(boxstyle="square,pad=0.03", facecolor="#ffffff", edgecolor="none", alpha=0.82),
                        zorder=8,
                    )
                elif tag == "x2d" and mkey in ("qu2022_style_reg", "proposed_anchored_025"):
                    lbl_t = f"{mv/1000:.0f}k" if mv >= 1e5 else f"{mv/1000:.1f}k"
                    ax.text(
                        ox,
                        mv * 1.15,
                        lbl_t,
                        ha="center",
                        va="bottom",
                        fontsize=6.3,
                        fontweight="bold",
                        color=CRIMSON if is_fail else col,
                        bbox=dict(boxstyle="square,pad=0.03", facecolor="#ffffff", edgecolor="none", alpha=0.82),
                        zorder=8,
                    )
                elif tag == "mvar":
                    w5 = float(agg[(datasets[di][0], mkey)]["mvar_w5_mean"])
                    ax.scatter([ox], [w5], marker="D", s=16, facecolor="#ffffff", edgecolor=col, linewidth=1.0, zorder=7)
                    if mkey == "proposed_fixedxy":
                        ax.text(
                            ox,
                            mv + sv + 0.015,
                            f"{mv:.3f}",
                            ha="center",
                            va="bottom",
                            fontsize=6.0,
                            fontweight="bold",
                            color=TEAL,
                            bbox=dict(boxstyle="square,pad=0.03", facecolor="#ffffff", edgecolor="none", alpha=0.82),
                            zorder=8,
                        )
                    elif is_fail and di == 1:
                        ax.text(
                            ox,
                            mv + sv + 0.015,
                            "FAIL\n(SI=116)",
                            ha="center",
                            va="bottom",
                            fontsize=5.5,
                            fontweight="bold",
                            color=CRIMSON,
                            bbox=dict(boxstyle="square,pad=0.03", facecolor="#ffffff", edgecolor="none", alpha=0.85),
                            zorder=8,
                        )
                elif tag == "cov" and mkey in ("proposed_fixedxy", "proposed_anchored_025", "proposed_free"):
                    ax.text(
                        ox,
                        mv + sv + 0.7,
                        f"{mv:.1f}",
                        ha="center",
                        va="bottom",
                        fontsize=5.9,
                        fontweight="bold",
                        color=col,
                        bbox=dict(boxstyle="square,pad=0.03", facecolor="#ffffff", edgecolor="none", alpha=0.82),
                        zorder=8,
                    )
                elif tag == "rpt" and mkey in ("qu2022_style_reg", "proposed_anchored_025", "proposed_free"):
                    ax.text(
                        ox,
                        mv + sv + 0.16,
                        f"{mv:.2f}",
                        ha="center",
                        va="bottom",
                        fontsize=5.9,
                        fontweight="bold",
                        color=CRIMSON if is_fail else col,
                        bbox=dict(boxstyle="square,pad=0.03", facecolor="#ffffff", edgecolor="none", alpha=0.82),
                        zorder=8,
                    )
                elif tag == "theta" and mkey in ("proposed_fixedxy", "qu2022_style_reg", "proposed_anchored_025", "proposed_free"):
                    ax.text(
                        ox,
                        mv + sv + 0.16,
                        f"{mv:.1f}°",
                        ha="center",
                        va="bottom",
                        fontsize=5.9,
                        fontweight="bold",
                        color=CRIMSON if is_fail else col,
                        bbox=dict(boxstyle="square,pad=0.03", facecolor="#ffffff", edgecolor="none", alpha=0.82),
                        zorder=8,
                    )

        # Reference threshold lines where meaningful
        if tag == "k":
            for di, (_, _, w0) in enumerate(datasets):
                ax.plot([di - 0.42, di + 0.42], [w0, w0], color=INK, ls=":", lw=1.0, alpha=0.75, zorder=5)
                ax.text(
                    di - 0.49,
                    w0,
                    f"ω0={w0}",
                    ha="left",
                    va="center",
                    fontsize=6.1,
                    color=INK,
                    fontweight="bold",
                    bbox=dict(boxstyle="square,pad=0.05", facecolor="#ffffff", edgecolor="none", alpha=0.90),
                    zorder=9,
                )
        elif tag == "rpt":
            ax.axhline(2.5, color=CRIMSON, ls=":", lw=0.95, alpha=0.80, zorder=2)
            ax.text(
                0.50,
                2.64,
                "2.5pt min",
                ha="center",
                va="bottom",
                fontsize=6.3,
                color=CRIMSON,
                fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.10", facecolor="#ffffff", edgecolor="none", alpha=0.92),
                zorder=9,
            )

        if is_log:
            ax.set_yscale("log")
        ax.set_xlim(-0.50, 1.50)
        ax.set_ylim(*ylim_r)
        ax.set_xticks(x_ds)
        ax.set_xticklabels([dl for _, dl, _ in datasets], fontsize=7.6, fontweight="bold")
        ax.tick_params(axis="y", labelsize=7.4)
        ax.set_ylabel(ylbl, fontsize=8.0, fontweight="bold")
        ax.set_title(ptitle, fontsize=8.9, fontweight="bold", color=TITLE_BLACK, pad=7)

    fig.text(
        0.5,
        0.014,
        "Takeaway (38/38 verified, 0 overlap violations, max KKT=2.49e-14): Proposed-FixedXY achieves highest fair MVAR (0.416/0.412); Anchored(0.25) reaches ω0 (39/40) with lowest X_2D (-14.3%/-14.4%) and best θ10 (6.0°/4.3°); Free-2.5D doubles canvas spread (23.0%/25.6%) with MVARw5≈0.60.",
        ha="center",
        va="bottom",
        fontsize=7.75,
        color=MUTED,
        style="italic",
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=185, facecolor="#ffffff")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Render 3 visual comparison PNG figures for visnotes_goldilocks_masuta_01."
    )
    parser.add_argument(
        "--exp-dir",
        type=Path,
        default=ROOT / "results" / "experiments" / "visnotes_goldilocks_masuta_01",
        help="Experiment results directory.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="Output figures directory (default: <exp-dir>/figures).",
    )
    parser.add_argument(
        "--only",
        nargs="*",
        choices=("fig1", "fig2", "fig3"),
        default=None,
        help="Optional subset of figures to render.",
    )
    args = parser.parse_args()

    setup_rcparams()
    exp_dir = args.exp_dir.resolve()
    out_dir = (exp_dir / "figures") if args.out_dir is None else args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    selected = set(args.only) if args.only else {"fig1", "fig2", "fig3"}

    f1 = out_dir / "topdown_masuta_comparison.png"
    f2 = out_dir / "comparison_25d_masuta_pillars.png"
    f3 = out_dir / "masuta_metrics_summary.png"

    if "fig1" in selected:
        render_fig1_topdown_masuta(exp_dir, f1)
        print(f"[1/3] Generated {f1}")
    if "fig2" in selected:
        render_fig2_25d_masuta_pillars(exp_dir, f2)
        print(f"[2/3] Generated {f2}")
    if "fig3" in selected:
        render_fig3_masuta_metrics(exp_dir, f3)
        print(f"[3/3] Generated {f3}")


if __name__ == "__main__":
    main()
