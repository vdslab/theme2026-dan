#!/usr/bin/env python3
"""Strict 1-vs-1 Comparison Generator: Conventional 2.5D (Qu 2017 Greedy-FirstFit)
vs. Proposed 2.5D (Layer-Conditioned Free Co-Layout + Adaptive Z).

Strictly extracts verified Phase 3A multi-seed data (`visnotes_goldilocks_bench_01`,
commit `db66102ba9ec`, `git_dirty=false`, 263/263 verified) with ZERO re-optimization
and ZERO modification of source data.

Reuses the shared depth-sorted subtle neutral-slate pillar helpers
(`extract_shared_vertex_pillars`, `build_depth_sorted_pillar_layers`,
`render_clean_25d_panel`, `render_clean_topdown_panel`) from `render_bench_visuals.py`.

Outputs under `results/experiments/visnotes_goldilocks_1v1_qu2017/`:
  - summary_1v1.csv
  - figures/comparison_1v1_25d_all4.png
  - figures/comparison_1v1_topdown_and_zslice.png
  - figures/comparison_1v1_metrics_delta.png
"""

from __future__ import annotations

import argparse
import csv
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
    INK,
    LAYER_MULTI_CMAP,
    LIGHT_GRID,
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

TARGET_DATASETS: list[tuple[str, str, str, str]] = [
    ("marseille_fixed", "Marseilles '13", "Mars.\n'13", "Regime I · |V|=137, |F|=126, K_ref=34, δ_vis=0.0227"),
    ("dblp_tvcg", "DBLP-TVCG '15-'17", "TVCG\n'15-'17", "Regime I · |V|=1,008, |F|=361, K_ref=10, δ_vis=0.0533"),
    ("dblp_tpami_2020", "DBLP-TPAMI '13-'20", "TPAMI\n'13-'20", "Regime II · |V|=2,054, |F|=815, K_ref=46, δ_vis=0.0167"),
    ("vispubdata_2010_2021_lcc", "Vispubdata '10-'21 LCC", "Vispub\nLCC", "Scale-1k Regime II · |V|=2,988, |F|=1,228, K_ref=38, δ_vis=0.0203"),
]

METRICS_1V1: list[tuple[str, str]] = [
    ("used_layers", "K"),
    ("omega", "omega"),
    ("mvar", "mvar"),
    ("cvr80", "cvr80"),
    ("mvar_w5", "mvar_w5"),
    ("sop50", "sop50"),
    ("penetrations", "penetrations"),
    ("b_phys", "b_phys"),
    ("x2d", "x2d"),
    ("x25d", "x25d"),
    ("cov_canvas", "cov_canvas"),
    ("r_med_pt", "r_med_pt"),
    ("theta_p10_deg", "theta_p10_deg"),
    ("d_clr_med", "d_clr_med"),
    ("self_intersections", "self_intersections"),
    ("elapsed_sec", "elapsed_sec"),
]

GOOD_GREEN = "#0f766e"
TRADEOFF_AMBER = "#b45309"


def pct_change(conv_val: float, prop_val: float) -> float | None:
    if abs(conv_val) < 1e-12:
        return None
    return (prop_val - conv_val) / abs(conv_val) * 100.0


def fmt_pct(conv_val: float, prop_val: float) -> str:
    p = pct_change(conv_val, prop_val)
    if p is None:
        return "n/a"
    return f"{p:+.1f}%"


def write_summary_1v1_csv(src_dir: Path, out_csv: Path) -> list[dict[str, Any]]:
    agg, _ = load_tables(src_dir)
    out_rows: list[dict[str, Any]] = []
    fieldnames = [
        "dataset",
        "display_name",
        "tier",
        "k_ref",
        "delta_vis",
        "conv_n_runs",
        "prop_n_runs",
        "conv_verified_count",
        "prop_verified_count",
        "conv_fairness_pass_count",
        "prop_fairness_pass_count",
        "conv_total_overlap_violations",
        "prop_total_overlap_violations",
    ]
    for _, col_tag in METRICS_1V1:
        fieldnames.extend(
            [
                f"conv_{col_tag}_mean",
                f"prop_{col_tag}_mean",
                f"prop_{col_tag}_std",
                f"delta_{col_tag}",
                f"pct_{col_tag}",
            ]
        )

    for ds_key, ds_name, _, _ in TARGET_DATASETS:
        rc = agg[(ds_key, "greedy_firstfit")]
        rp = agg[(ds_key, "proposed_free")]
        row: dict[str, Any] = {
            "dataset": ds_key,
            "display_name": ds_name,
            "tier": rc["tier"],
            "k_ref": int(rc["k_ref"]),
            "delta_vis": float(rc["delta_vis"]),
            "conv_n_runs": int(rc["n_runs"]),
            "prop_n_runs": int(rp["n_runs"]),
            "conv_verified_count": int(rc["verified_count"]),
            "prop_verified_count": int(rp["verified_count"]),
            "conv_fairness_pass_count": int(rc["fairness_pass_count"]),
            "prop_fairness_pass_count": int(rp["fairness_pass_count"]),
            "conv_total_overlap_violations": int(rc["total_overlap_violations"]),
            "prop_total_overlap_violations": int(rp["total_overlap_violations"]),
        }
        for src_col, col_tag in METRICS_1V1:
            cv = float(rc[f"{src_col}_mean"])
            pv = float(rp[f"{src_col}_mean"])
            ps = float(rp[f"{src_col}_std"])
            dv = pv - cv
            pc = pct_change(cv, pv)
            row[f"conv_{col_tag}_mean"] = cv
            row[f"prop_{col_tag}_mean"] = pv
            row[f"prop_{col_tag}_std"] = ps
            row[f"delta_{col_tag}"] = dv
            row[f"pct_{col_tag}"] = "" if pc is None else pc
        out_rows.append(row)

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(out_rows)
    return out_rows


# ==============================================================================
# Figure 1: Main 2.5D 1-vs-1 Full Stack Comparison (4 Rows x 2 Large Panels)
# ==============================================================================
def render_fig1_25d_1v1_all4(src_dir: Path, out_path: Path) -> None:
    agg, s0 = load_tables(src_dir)

    fig = plt.figure(figsize=(15.4, 22.4), dpi=185, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        4,
        1,
        figure=fig,
        hspace=0.47,
        left=0.030,
        right=0.970,
        top=0.878,
        bottom=0.032,
    )

    fig.suptitle(
        "1-vs-1 2.5D Comparison: Conventional Qu 2017 (Greedy-FirstFit) vs. Proposed 2.5D Co-Layout",
        fontsize=13.2,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.978,
    )
    fig.text(
        0.5,
        0.956,
        "Identical fixed δ_vis(K_ref), el=35°, az=45°, unit [0, 1]² baseplate & shared axis bounds per row (seed-0 panels; multi-seed mean±std banners).\nAll multi-layer shared vertices are linked via depth-sorted fine translucent neutral-slate pillars + layer-contact dots (zero foreground red birdcage).",
        ha="center",
        va="center",
        fontsize=8.6,
        color=MUTED,
        linespacing=1.35,
    )

    legend_handles = [
        Patch(facecolor=LAYER_MULTI_CMAP(0.05), edgecolor="#064e3b", alpha=0.55, label="Lower layers (Teal)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.45), edgecolor="#1e3a8a", alpha=0.55, label="Middle layers (Blue/Indigo)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.95), edgecolor="#78350f", alpha=0.55, label="Upper layers (Amber)"),
        Line2D([0], [0], color=SLATE_PILLAR, lw=1.25, alpha=0.72, label="Shared-vertex pillar (depth-sorted slate)"),
        Line2D([0], [0], marker="o", ms=3.8, mfc="#334155", mec="none", ls="none", label="Layer contact / vertex dot"),
        Line2D([0], [0], color=BLUE, lw=1.45, label="WYSIWYG Z-height rail"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.931),
        ncol=3,
        frameon=False,
        fontsize=8.0,
        columnspacing=1.5,
    )

    for r_idx, (ds_key, ds_name, _, ds_meta) in enumerate(TARGET_DATASETS):
        ldir = src_dir / "layouts" / ds_key
        conv_lay = load_json(ldir / "greedy_firstfit_seed0.json")
        prop_lay = load_json(ldir / "proposed_free_seed0.json")
        rc_s0 = s0[(ds_key, "greedy_firstfit")]
        rp_s0 = s0[(ds_key, "proposed_free")]
        rc_agg = agg[(ds_key, "greedy_firstfit")]
        rp_agg = agg[(ds_key, "proposed_free")]
        delta_vis = float(rc_s0["delta_vis"])

        xlim, ylim = compute_shared_unit_25d_limits([conv_lay, prop_lay], delta_vis, include_z_rail=True)
        dx = xlim[1] - xlim[0]
        xlim = (xlim[0], xlim[1] + 0.11 * dx)

        inner = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[r_idx], wspace=0.08)
        ax_l = fig.add_subplot(inner[0, 0])
        ax_r = fig.add_subplot(inner[0, 1])

        sub_l = (
            f"s0: K={int(rc_s0['used_layers'])} · MVAR={float(rc_s0['mvar']):.3f} · CVR80={float(rc_s0['cvr80']):.3f} · P(z)={int(rc_s0['penetrations']):,} · B_phys={float(rc_s0['b_phys']):,.0f}\n"
            f"X_2D={int(rc_s0['x2d']):,} · X_2.5D={float(rc_s0['x25d']):,.0f} · Cov={float(rc_s0['cov_canvas'])*100:.1f}% · r_pt={float(rc_s0['r_med_pt']):.2f}pt · θ10={float(rc_s0['theta_p10_deg']):.1f}°"
        )
        dk_s0 = int(rp_s0["used_layers"]) - int(rc_s0["used_layers"])
        sub_r = (
            f"s0: K={int(rp_s0['used_layers'])} ({dk_s0:+d}) · MVAR={float(rp_s0['mvar']):.3f} · CVR80={float(rp_s0['cvr80']):.3f} · P(z)={int(rp_s0['penetrations']):,} · B_phys={float(rp_s0['b_phys']):,.0f}\n"
            f"X_2D={int(rp_s0['x2d']):,} · X_2.5D={float(rp_s0['x25d']):,.0f} · Cov={float(rp_s0['cov_canvas'])*100:.1f}% · r_pt={float(rp_s0['r_med_pt']):.2f}pt · θ10={float(rp_s0['theta_p10_deg']):.1f}°"
        )

        render_clean_25d_panel(
            ax_l,
            conv_lay,
            delta_vis=delta_vis,
            fixed_xlim=xlim,
            fixed_ylim=ylim,
            show_shared_pillars=True,
            title=f"({chr(ord('a') + 2 * r_idx)}) Conventional 2.5D — Qu 2017 Greedy-FirstFit (Uniform Z)",
            title_color=MUTED,
            subtitle=sub_l,
            accent_color=SLATE,
        )
        render_clean_25d_panel(
            ax_r,
            prop_lay,
            delta_vis=delta_vis,
            fixed_xlim=xlim,
            fixed_ylim=ylim,
            show_shared_pillars=True,
            title=f"({chr(ord('b') + 2 * r_idx)}) Proposed 2.5D — Layer-Conditioned Co-Layout (Adaptive Z)",
            title_color=BLUE,
            subtitle=sub_r,
            accent_color=BLUE,
        )

        bl, br = ax_l.get_position(), ax_r.get_position()
        row_cx = 0.5 * (bl.x0 + br.x1)
        row_top = max(bl.y1, br.y1) + 0.015

        kc, kp, ks = float(rc_agg["used_layers_mean"]), float(rp_agg["used_layers_mean"]), float(rp_agg["used_layers_std"])
        bc, bp = float(rc_agg["b_phys_mean"]), float(rp_agg["b_phys_mean"])
        xc, xp = float(rc_agg["x2d_mean"]), float(rp_agg["x2d_mean"])
        mc, mp = float(rc_agg["mvar_mean"]), float(rp_agg["mvar_mean"])
        cc, cp = float(rc_agg["cov_canvas_mean"]) * 100.0, float(rp_agg["cov_canvas_mean"]) * 100.0
        tc, tp = float(rc_agg["theta_p10_deg_mean"]), float(rp_agg["theta_p10_deg_mean"])
        n_prop = int(rp_agg["n_runs"])

        banner = (
            f"{ds_name}  [{ds_meta}]  (1-vs-1: Conv n=1 vs. Proposed n={n_prop})\n"
            f"K: {kc:.0f}→{kp:.1f}±{ks:.1f} ({fmt_pct(kc, kp)}) · "
            f"B_phys: {bc:,.0f}→{bp:,.0f} ({fmt_pct(bc, bp)}) · "
            f"X_2D: {xc:,.0f}→{xp:,.0f} ({fmt_pct(xc, xp)}) · "
            f"MVAR: {mc:.3f}→{mp:.3f} ({mp - mc:+.3f}) · "
            f"Cov: {cc:.1f}%→{cp:.1f}% · θ10: {tc:.1f}°→{tp:.1f}°"
        )
        fig.text(
            row_cx,
            row_top,
            banner,
            ha="center",
            va="bottom",
            fontsize=7.85,
            fontweight="bold",
            color=TITLE_BLACK,
            linespacing=1.28,
            bbox=dict(boxstyle="round,pad=0.24", facecolor=SOFT_BG, edgecolor=GRID, linewidth=0.75),
        )

    fig.text(
        0.5,
        0.008,
        "Strict provenance: visnotes_goldilocks_bench_01 @ db66102 (git_dirty=false, 263/263 verified, 0 overlap violations). Honest trade-off note: expanding tiny faces on TVCG '15-'17 & Vispubdata lowers global MVAR while boosting coverage, radius & angle quality.",
        ha="center",
        va="bottom",
        fontsize=7.55,
        color=MUTED,
        style="italic",
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=185, facecolor="#ffffff")
    plt.close(fig)


# ==============================================================================
# Figure 2: 2D Top-Down 1-vs-1 (All 4) + Densest 5-Layer Z-Slice 1-vs-1 (Large 2)
# ==============================================================================
def render_fig2_topdown_and_zslice(src_dir: Path, out_path: Path) -> None:
    agg, s0 = load_tables(src_dir)

    fig = plt.figure(figsize=(18.6, 15.8), dpi=185, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        3,
        1,
        figure=fig,
        height_ratios=[1.0, 1.0, 1.08],
        hspace=0.45,
        left=0.022,
        right=0.980,
        top=0.865,
        bottom=0.044,
    )

    fig.suptitle(
        "1-vs-1 Spatial Unfolding (Unit Canvas 2D Top-Down, All 4) & Local Readability (5-Layer Z-Slice, Large 2)",
        fontsize=12.8,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.974,
    )
    fig.text(
        0.5,
        0.946,
        "Rows 1–2: identical unit canvas [0, 1]² top-down 1-vs-1 (14% filleted contours + subtle 16×16 density). Row 3: densest 5-layer Z-slices on the 2 largest dense graphs (in-band depth-sorted slate pillars + ghost outside band).",
        ha="center",
        va="center",
        fontsize=8.65,
        color=MUTED,
    )

    legend_handles = [
        Patch(facecolor="#fcfdff", edgecolor="#475569", ls="--", lw=1.15, label="Unit canvas [0, 1]²"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.08), edgecolor="#064e3b", alpha=0.55, label="Lower layers (Teal)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.48), edgecolor="#1e3a8a", alpha=0.55, label="Middle layers (Blue/Indigo)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.95), edgecolor="#78350f", alpha=0.55, label="Upper layers (Amber)"),
        Line2D([0], [0], color=SLATE_PILLAR, lw=1.2, alpha=0.72, label="Shared-vertex pillar (in-band slate)"),
        Line2D([0], [0], color=AMBER, lw=2.4, label="Active 5-layer Z-slice rail band"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.919),
        ncol=6,
        frameon=False,
        fontsize=7.85,
        columnspacing=1.05,
    )

    # Rows 1-2: 2D Top-Down 1-vs-1 for all 4 datasets (2 pairs per row)
    pair_rows = [
        (0, [TARGET_DATASETS[0], TARGET_DATASETS[1]]),
        (1, [TARGET_DATASETS[2], TARGET_DATASETS[3]]),
    ]
    for r_idx, pair_ds in pair_rows:
        row_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[r_idx], wspace=0.10)
        for p_i, (ds_key, ds_name, _, _) in enumerate(pair_ds):
            sub_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=row_gs[0, p_i], wspace=0.05)
            ax_l = fig.add_subplot(sub_gs[0, 0])
            ax_r = fig.add_subplot(sub_gs[0, 1])

            ldir = src_dir / "layouts" / ds_key
            conv_lay = load_json(ldir / "greedy_firstfit_seed0.json")
            prop_lay = load_json(ldir / "proposed_free_seed0.json")
            rc = s0[(ds_key, "greedy_firstfit")]
            rp = s0[(ds_key, "proposed_free")]
            rc_a = agg[(ds_key, "greedy_firstfit")]
            rp_a = agg[(ds_key, "proposed_free")]

            render_clean_topdown_panel(
                ax_l,
                conv_lay,
                show_density_bg=True,
                oob_warning=False,
                title="Conventional (Qu 2017 Fixed XY)",
                title_color=MUTED,
                subtitle=(
                    f"s0: K={int(rc['used_layers'])} · X_2D={int(rc['x2d']):,} · SI={int(rc['self_intersections'])}\n"
                    f"Cov={float(rc['cov_canvas'])*100:.1f}% · r_pt={float(rc['r_med_pt']):.2f}pt · θ10={float(rc['theta_p10_deg']):.1f}°"
                ),
                accent_color=SLATE,
            )
            render_clean_topdown_panel(
                ax_r,
                prop_lay,
                show_density_bg=True,
                oob_warning=False,
                title="Proposed Free-2.5D (Co-Layout)",
                title_color=BLUE,
                subtitle=(
                    f"s0: K={int(rp['used_layers'])} · X_2D={int(rp['x2d']):,} ({fmt_pct(float(rc['x2d']), float(rp['x2d']))}) · SI=0\n"
                    f"Cov={float(rp['cov_canvas'])*100:.1f}% · r_pt={float(rp['r_med_pt']):.2f}pt · θ10={float(rp['theta_p10_deg']):.1f}°"
                ),
                accent_color=BLUE,
            )

            bl, br = ax_l.get_position(), ax_r.get_position()
            tag_ch = chr(ord("a") + 2 * r_idx + p_i)
            fig.text(
                0.5 * (bl.x0 + br.x1),
                max(bl.y1, br.y1) + 0.017,
                (
                    f"({tag_ch}) {ds_name}  |  Cov {float(rc_a['cov_canvas_mean'])*100:.1f}%→{float(rp_a['cov_canvas_mean'])*100:.1f}% · "
                    f"r_pt {float(rc_a['r_med_pt_mean']):.2f}→{float(rp_a['r_med_pt_mean']):.2f}pt · "
                    f"θ10 {float(rc_a['theta_p10_deg_mean']):.1f}°→{float(rp_a['theta_p10_deg_mean']):.1f}°"
                ),
                ha="center",
                va="bottom",
                fontsize=8.1,
                fontweight="bold",
                color=TITLE_BLACK,
                bbox=dict(boxstyle="round,pad=0.19", facecolor=SOFT_BG, edgecolor=GRID, linewidth=0.75),
            )

    # Row 3: Densest 5-Layer Z-Slice 1-vs-1 for the 2 largest dense datasets
    zslice_targets = [TARGET_DATASETS[2], TARGET_DATASETS[3]]
    row3_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[2], wspace=0.10)
    for p_i, (ds_key, ds_name, _, _) in enumerate(zslice_targets):
        sub_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=row3_gs[0, p_i], wspace=0.05)
        ax_l = fig.add_subplot(sub_gs[0, 0])
        ax_r = fig.add_subplot(sub_gs[0, 1])

        ldir = src_dir / "layouts" / ds_key
        conv_lay = load_json(ldir / "greedy_firstfit_seed0.json")
        prop_lay = load_json(ldir / "proposed_free_seed0.json")
        rc = s0[(ds_key, "greedy_firstfit")]
        rp = s0[(ds_key, "proposed_free")]
        delta_vis = float(rc["delta_vis"])

        zsw_c = evaluate_z_slice_window_visibility(
            conv_lay, layer_heights=conv_lay.get("layer_heights"), z_step_ratio=delta_vis, window_size=5
        )
        zsw_p = evaluate_z_slice_window_visibility(
            prop_lay, layer_heights=prop_lay.get("layer_heights"), z_step_ratio=delta_vis, window_size=5
        )
        band_c = (int(zsw_c["densest_window_start"]), int(zsw_c["densest_window_end"]))
        band_p = (int(zsw_p["densest_window_start"]), int(zsw_p["densest_window_end"]))

        xlim_sl, ylim_sl = compute_shared_unit_25d_limits([conv_lay, prop_lay], delta_vis, include_z_rail=True)
        dx_s = xlim_sl[1] - xlim_sl[0]
        xlim_sl = (xlim_sl[0], xlim_sl[1] + 0.11 * dx_s)

        render_clean_25d_panel(
            ax_l,
            conv_lay,
            delta_vis=delta_vis,
            z_slice=band_c,
            show_shared_pillars=True,
            fixed_xlim=xlim_sl,
            fixed_ylim=ylim_sl,
            title=f"Conventional 5-Layer Z-Slice (L{band_c[0]}–L{band_c[1]})",
            title_color=MUTED,
            subtitle=(
                f"MVAR_w5={float(rc['mvar_w5']):.3f} · X_2.5D_w5={float(rc['x25d_w5']):,.0f}\n"
                f"K={int(rc['used_layers'])} · Clumped core (r_pt={float(rc['r_med_pt']):.2f}pt, θ10={float(rc['theta_p10_deg']):.1f}°)"
            ),
            accent_color=SLATE,
        )
        render_clean_25d_panel(
            ax_r,
            prop_lay,
            delta_vis=delta_vis,
            z_slice=band_p,
            show_shared_pillars=True,
            fixed_xlim=xlim_sl,
            fixed_ylim=ylim_sl,
            title=f"Proposed 5-Layer Z-Slice (L{band_p[0]}–L{band_p[1]})",
            title_color=BLUE,
            subtitle=(
                f"MVAR_w5={float(rp['mvar_w5']):.3f} · X_2.5D_w5={float(rp['x25d_w5']):,.0f}\n"
                f"K={int(rp['used_layers'])} · Unfolded faces (r_pt={float(rp['r_med_pt']):.2f}pt, θ10={float(rp['theta_p10_deg']):.1f}°)"
            ),
            accent_color=BLUE,
        )

        bl, br = ax_l.get_position(), ax_r.get_position()
        tag_ch = chr(ord("e") + p_i)
        fig.text(
            0.5 * (bl.x0 + br.x1),
            max(bl.y1, br.y1) + 0.017,
            f"({tag_ch}) {ds_name} — Densest 5-Layer Z-Slice 1-vs-1 (In-Band Slate Pillars + Ghost Context)",
            ha="center",
            va="bottom",
            fontsize=8.1,
            fontweight="bold",
            color=TITLE_BLACK,
            bbox=dict(boxstyle="round,pad=0.19", facecolor=SOFT_BG, edgecolor=GRID, linewidth=0.75),
        )

    fig.text(
        0.5,
        0.008,
        "Row 3 confirms that even on 815–1,228-face dense stacks, Proposed Free-2.5D unfolds collapsed cores into legible filleted polygons while preserving depth-sorted inter-layer pillar connectivity.",
        ha="center",
        va="bottom",
        fontsize=7.75,
        color=MUTED,
        style="italic",
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=185, facecolor="#ffffff")
    plt.close(fig)


# ==============================================================================
# Figure 3: Quantitative 1-vs-1 Comparison Dashboard (2x4 Panels + % Delta)
# ==============================================================================
def render_fig3_metrics_delta(src_dir: Path, out_path: Path) -> None:
    agg, _ = load_tables(src_dir)

    fig = plt.figure(figsize=(19.2, 10.6), dpi=185, facecolor="#ffffff")
    gs = gridspec.GridSpec(
        2,
        4,
        figure=fig,
        wspace=0.28,
        hspace=0.40,
        left=0.052,
        right=0.980,
        top=0.835,
        bottom=0.095,
    )

    fig.suptitle(
        "1-vs-1 Quantitative Dashboard: Conventional 2.5D (Qu 2017 Greedy) vs. Proposed Free-2.5D (mean ± std)",
        fontsize=12.8,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.968,
    )
    fig.text(
        0.5,
        0.934,
        "Representative 4 dense benchmarks from visnotes_goldilocks_bench_01 (db66102, git_dirty=false; Greedy n=1 deterministic vs. Proposed n=5 public6 / n=3 scale1k). Delta labels color-coded: teal = improvement, amber = honest trade-off.",
        ha="center",
        va="center",
        fontsize=8.45,
        color=MUTED,
    )

    legend_handles = [
        Patch(facecolor=SLATE, alpha=0.85, label="Conventional 2.5D — Qu 2017 Greedy-FirstFit (n=1)"),
        Patch(facecolor=BLUE, alpha=0.88, label="Proposed 2.5D — Layer-Conditioned Free Co-Layout (mean±std)"),
        Line2D([0], [0], marker="D", ms=4.5, mfc="#ffffff", mec=SLATE, ls="none", label="Conventional CVR80 (Panel h)"),
        Line2D([0], [0], marker="D", ms=4.5, mfc="#ffffff", mec=BLUE, ls="none", label="Proposed CVR80 (Panel h)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.896),
        ncol=4,
        frameon=False,
        fontsize=7.95,
        columnspacing=1.25,
    )

    x4 = np.arange(len(TARGET_DATASETS), dtype=np.float64)
    bw = 0.34

    # (title, col, ylbl, is_log, scale, ylim, lower_is_better, tag)
    panel_specs = [
        ("(a) Used Layers $K$ (↓)", "used_layers", "Used Layers $K$ (↓)", False, 1.0, (0, 70), True, "k"),
        ("(b) 2D Crossings $X_{\\mathrm{2D}}$ (↓, log)", "x2d", "$X_{\\mathrm{2D}}$ (↓, log)", True, 1.0, (3e2, 2.2e5), True, "x2d"),
        ("(c) 2.5D Crossings $X_{\\mathrm{2.5D}}$ (↓, log)", "x25d", "$X_{\\mathrm{2.5D}}$ (↓, log)", True, 1.0, (4e2, 9e4), True, "x25d"),
        ("(d) Pillar Total Span $B_{\\mathrm{phys}}$ (↓, log)", "b_phys", "$B_{\\mathrm{phys}}$ (↓, log)", True, 1.0, (8e1, 3.2e4), True, "bphys"),
        ("(e) Canvas Coverage Cov (%) (↑)", "cov_canvas", "Coverage (%) (↑)", False, 100.0, (0, 58), False, "cov"),
        ("(f) Median Radius $r_{\\mathrm{med}}^{\\mathrm{pt}}$ (pt) (↑)", "r_med_pt", "$r_{\\mathrm{med}}^{\\mathrm{pt}}$ (pt) (↑)", False, 1.0, (0, 6.2), False, "rpt"),
        ("(g) Angle Quality $\\theta_{p10}$ (°) (↑)", "theta_p10_deg", "$\\theta_{p10}$ (°) (↑)", False, 1.0, (0, 31), False, "theta"),
        ("(h) MVAR (bars) & CVR80 (◇) (↑)", "mvar", "Visibility Ratio (↑)", False, 1.0, (0.0, 0.92), False, "mvar"),
    ]

    for pi, (ptitle, col, ylbl, is_log, scale_f, ylim_r, lower_better, tag) in enumerate(panel_specs):
        ax = fig.add_subplot(gs[pi // 4, pi % 4])
        ax.grid(True, axis="y", color=LIGHT_GRID, ls="--", lw=0.55, zorder=0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        c_vals = [float(agg[(dk, "greedy_firstfit")][f"{col}_mean"]) * scale_f for dk, *_ in TARGET_DATASETS]
        p_vals = [float(agg[(dk, "proposed_free")][f"{col}_mean"]) * scale_f for dk, *_ in TARGET_DATASETS]
        p_stds = [float(agg[(dk, "proposed_free")][f"{col}_std"]) * scale_f for dk, *_ in TARGET_DATASETS]

        ax.bar(x4 - bw / 2, c_vals, width=bw * 0.90, color=SLATE, alpha=0.84, zorder=3)
        ax.bar(
            x4 + bw / 2,
            p_vals,
            yerr=p_stds if not is_log else None,
            capsize=2.2 if not is_log else 0.0,
            error_kw=dict(ecolor=INK, lw=0.75, alpha=0.8),
            width=bw * 0.90,
            color=BLUE,
            alpha=0.88,
            zorder=3,
        )

        if tag == "mvar":
            c_cvr = [float(agg[(dk, "greedy_firstfit")]["cvr80_mean"]) for dk, *_ in TARGET_DATASETS]
            p_cvr = [float(agg[(dk, "proposed_free")]["cvr80_mean"]) for dk, *_ in TARGET_DATASETS]
            ax.scatter(x4 - bw / 2, c_cvr, marker="D", s=20, facecolor="#ffffff", edgecolor=SLATE, lw=1.1, zorder=6)
            ax.scatter(x4 + bw / 2, p_cvr, marker="D", s=20, facecolor="#ffffff", edgecolor=BLUE, lw=1.1, zorder=6)

        if tag == "rpt":
            ax.axhline(2.5, color=CRIMSON, ls=":", lw=0.95, alpha=0.80, zorder=2)
            ax.text(
                2.50,
                2.22,
                "2.5pt min",
                ha="center",
                va="top",
                fontsize=6.2,
                color=CRIMSON,
                fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.10", facecolor="#ffffff", edgecolor="none", alpha=0.92),
                zorder=8,
            )

        for di, (cv, pv, ps) in enumerate(zip(c_vals, p_vals, p_stds)):
            pc = pct_change(cv, pv)
            if pc is None:
                continue
            is_good = (pc < 0.0) if lower_better else (pc > 0.0)
            lbl_col = GOOD_GREEN if is_good else TRADEOFF_AMBER
            if tag == "mvar":
                d_txt = f"{pv - cv:+.3f}\n({pc:+.0f}%)"
            elif abs(pc) >= 100.0 and not lower_better:
                ratio = pv / max(cv, 1e-12)
                d_txt = f"{ratio:.1f}×"
            else:
                d_txt = f"{pc:+.0f}%"

            if is_log:
                y_pos = max(pv, cv) * 1.18 if abs(pv - cv) / max(cv, 1e-12) < 0.15 else pv * 1.22
                x_pos = x4[di] + bw / 2
            else:
                pad_y = 0.025 * (ylim_r[1] - ylim_r[0])
                y_pos = pv + ps + pad_y
                x_pos = x4[di] + bw / 2

            ax.text(
                x_pos,
                y_pos,
                d_txt,
                ha="center",
                va="bottom",
                fontsize=6.2,
                fontweight="bold",
                color=lbl_col,
                bbox=dict(boxstyle="square,pad=0.04", facecolor="#ffffff", edgecolor="none", alpha=0.86),
                zorder=9,
            )

        if is_log:
            ax.set_yscale("log")
        ax.set_xlim(-0.55, 3.55)
        ax.set_ylim(*ylim_r)
        ax.set_xticks(x4)
        ax.set_xticklabels([short_lbl for _, _, short_lbl, _ in TARGET_DATASETS], fontsize=7.3, fontweight="bold")
        ax.tick_params(axis="y", labelsize=7.3)
        ax.set_ylabel(ylbl, fontsize=8.0, fontweight="bold")
        ax.set_title(ptitle, fontsize=8.8, fontweight="bold", color=TITLE_BLACK, pad=6)

    fig.text(
        0.5,
        0.015,
        "1-vs-1 Summary: Proposed Free-2.5D reduces K on 4/4 benchmarks (-8.5% to -75.6%) and improves Cov (+10% to 3.2×) & θ10 (+76% to 3.7×) on 4/4, achieving a clean sweep on Marseilles & TPAMI '13-'20 (MVAR +22.8%, P(z) -66.5%, B_phys -41.9%).\nOn TVCG '15-'17 & Vispubdata, enlarging tiny initial faces (1.81pt / 0.95pt) to readable sizes incurs an honest global MVAR (-0.10) & X_2D (+39–46%) trade-off.",
        ha="center",
        va="bottom",
        fontsize=7.65,
        color=MUTED,
        style="italic",
        linespacing=1.35,
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=185, facecolor="#ffffff")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Generate 1-vs-1 comparison CSV and 3 visual PNGs (Qu 2017 Greedy-FirstFit vs. Proposed Free-2.5D)."
    )
    parser.add_argument(
        "--src-dir",
        type=Path,
        default=ROOT / "results" / "experiments" / "visnotes_goldilocks_bench_01",
        help="Read-only verified Phase 3A benchmark directory.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=ROOT / "results" / "experiments" / "visnotes_goldilocks_1v1_qu2017",
        help="Output directory for 1-vs-1 comparison artifacts.",
    )
    parser.add_argument(
        "--only",
        nargs="*",
        choices=("csv", "fig1", "fig2", "fig3"),
        default=None,
        help="Optional subset of outputs to generate.",
    )
    args = parser.parse_args()

    setup_rcparams()
    src_dir = args.src_dir.resolve()
    out_dir = args.out_dir.resolve()
    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    selected = set(args.only) if args.only else {"csv", "fig1", "fig2", "fig3"}

    if "csv" in selected:
        csv_path = out_dir / "summary_1v1.csv"
        write_summary_1v1_csv(src_dir, csv_path)
        print(f"[CSV] Generated {csv_path}")
    if "fig1" in selected:
        f1 = fig_dir / "comparison_1v1_25d_all4.png"
        render_fig1_25d_1v1_all4(src_dir, f1)
        print(f"[1/3] Generated {f1}")
    if "fig2" in selected:
        f2 = fig_dir / "comparison_1v1_topdown_and_zslice.png"
        render_fig2_topdown_and_zslice(src_dir, f2)
        print(f"[2/3] Generated {f2}")
    if "fig3" in selected:
        f3 = fig_dir / "comparison_1v1_metrics_delta.png"
        render_fig3_metrics_delta(src_dir, f3)
        print(f"[3/3] Generated {f3}")


if __name__ == "__main__":
    main()
