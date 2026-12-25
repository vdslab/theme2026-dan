#!/usr/bin/env python3
"""Publication-grade visual comparison generator for visnotes_fixed_height_gap_05.

Generates 2 figure pairs (PNG 300 dpi + PDF FontType-42) in
results/experiments/visnotes_fixed_height_gap_05/figures/:
  1. large2_multiseed_h_ref_gap05.{png,pdf}
     - Per-seed MVAR@35°, MVAR@18°, 0.20H_min, and X_2.5D for vispubdata & dblp_tvcg_2013_2020
       across {uniform, wf_ctrl, wf_best} (highlighting DLL drift seeds as hollow markers).
     - Complete 8/8-dataset, 36/36-seed fallback win-rate breakdown (gap_03 + gap_04 + gap_05).
  2. overall_25d_large2_seeds_gap05.{png,pdf}
     - Overall 2.5D visual comparison at shared az=45°, el=18°, wf_best, H_ref:
       vispubdata & dblp_tvcg_2013_2020 across greedy seed0, fixedxy seed0/1/2, free seed1.
     - Clean style: NO dotted box rails, NO left Z labels, shrunken contact dots (s=0.08, alpha=0.16),
       B_phys & ink_ratio_35 strictly excluded.
"""

from __future__ import annotations

import copy
import json
from pathlib import Path
import sys
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
from matplotlib.patches import FancyBboxPatch
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_fixed_height_gap_04.render_visuals_04 import (
    BG_WHITE,
    C_BLUE,
    C_GOLD,
    C_GREEN,
    C_RED,
    C_SLATE,
    C_TEAL,
    C_VERMILION,
    GRID_LIGHT,
    GRID_MID,
    INK,
    TEXT_MUTED,
    TEXT_SUBTLE,
    _compute_wf_u_for_layout,
    _f,
    add_bottom_colorbar_and_legend,
    compute_shared_frame,
    load_json,
    read_csv_rows,
    render_stack_panel,
    save_fig,
    setup_rcparams,
)

EXP_DIR = ROOT / "results" / "experiments" / "visnotes_fixed_height_gap_05"
FIG_DIR = EXP_DIR / "figures"
BENCH01_LAYOUTS = ROOT / "results" / "experiments" / "visnotes_goldilocks_bench_01" / "layouts"
GAP03_FB_CSV = ROOT / "results" / "experiments" / "visnotes_fixed_height_gap_03" / "wf_rob" / "fallback_guard_eval.csv"
GAP04_FB_CSV = ROOT / "results" / "experiments" / "visnotes_fixed_height_gap_04" / "sa_rob_missing" / "fallback_extra3.csv"

DS_ORDER = ("vispubdata_2010_2021_lcc", "dblp_tvcg_2013_2020")
DS_TITLE = {
    "vispubdata_2010_2021_lcc": "Vispubdata LCC (n=3)",
    "dblp_tvcg_2013_2020": "DBLP-TVCG '13–'20 (n=3)",
}
ALL8_ORDER = (
    "dblp_tpami",
    "dblp_tor_2020",
    "dblp_tvcg",
    "dblp_thms_2023",
    "marseille_fixed",
    "dblp_tpami_2020",
    "vispubdata_2010_2021_lcc",
    "dblp_tvcg_2013_2020",
)
ALL8_SHORT = {
    "dblp_tpami": "TPAMI\n'13–'15\nK=3,n=5",
    "dblp_tor_2020": "TOR\n'13–'20\nK=3,n=5",
    "dblp_tvcg": "TVCG\n'15–'17\nn=5",
    "dblp_thms_2023": "THMS+\n'13–'23\nn=5",
    "marseille_fixed": "Mars.\n'13\nn=5",
    "dblp_tpami_2020": "TPAMI\n'13–'20\nn=5",
    "vispubdata_2010_2021_lcc": "Vispub\nLCC\nn=3",
    "dblp_tvcg_2013_2020": "TVCG\n'13–'20\nn=3",
}
METHODS = ("greedy_firstfit", "proposed_fixedxy", "proposed_anchored_025", "proposed_free")
METHOD_LABEL = {
    "greedy_firstfit": "Greedy",
    "proposed_fixedxy": "FixedXY",
    "proposed_anchored_025": "Anch-0.25",
    "proposed_free": "Free",
}
METHOD_COLOR = {
    "greedy_firstfit": C_SLATE,
    "proposed_fixedxy": C_TEAL,
    "proposed_anchored_025": C_GOLD,
    "proposed_free": C_VERMILION,
}
SP_LABEL = {"uniform": "Uniform", "wf_ctrl": "WF ctrl", "wf_best": "WF best"}


def build_summary_fig() -> tuple[Path, Path]:
    setup_rcparams()
    rows = read_csv_rows(EXP_DIR / "multiseed_h_ref_large2.csv")

    fig = plt.figure(figsize=(15.0, 8.5), facecolor=BG_WHITE)
    gs = gridspec.GridSpec(
        2, 3,
        figure=fig,
        left=0.055, right=0.985, top=0.835, bottom=0.115,
        wspace=0.25, hspace=0.44,
        width_ratios=[1.10, 1.10, 1.18],
    )
    fig.text(
        0.5, 0.955,
        "Large-2 Multiseed Fixed-Height H_ref Robustness & Complete 8/8-Dataset (36-Seed) Fallback Summary",
        ha="center", va="center", fontsize=13.2, fontweight="bold", color=INK,
    )
    fig.text(
        0.5, 0.923,
        "Solid markers = exact gb/runs parity (0.00e+00); hollow markers = ABI v3 DLL drift (3e597f2d vs 91f7222e). Primary metrics only (B_phys, ink_ratio_35 excluded).",
        ha="center", va="center", fontsize=8.5, color=TEXT_MUTED,
    )

    rng_offsets = {0: -0.10, 1: 0.0, 2: 0.10}
    sp_offsets = {"uniform": -0.24, "wf_ctrl": 0.0, "wf_best": 0.24}
    sp_marker = {"uniform": "o", "wf_ctrl": "s", "wf_best": "^"}

    # Left 2 columns: MVAR@35° and 0.20H_min across spacings & methods
    for r_idx, ds in enumerate(DS_ORDER):
        for c_idx, (col, ylabel, title_sfx) in enumerate([
            ("mvar_35", "MVAR@35° (higher = better)", "MVAR@35° (seed 0/1/2)"),
            ("mvar_band_020h_min", "Full-width 0.20H_min (higher = better)", "0.20H_min (seed 0/1/2)"),
        ]):
            ax = fig.add_subplot(gs[r_idx, c_idx])
            ax.set_facecolor(BG_WHITE)
            ax.grid(axis="y", color=GRID_LIGHT, linewidth=0.6, zorder=0)
            for m_i, m in enumerate(METHODS):
                for sp in ("uniform", "wf_ctrl", "wf_best"):
                    sub = [r for r in rows if r["dataset"] == ds and r["method"] == m and r["spacing_tag"] == sp]
                    if not sub:
                        continue
                    xs = []
                    ys = []
                    for rr in sub:
                        sd = int(rr["seed"])
                        x = m_i + sp_offsets[sp] + (0.0 if m == "greedy_firstfit" else rng_offsets[sd] * 0.55)
                        y = _f(rr[col])
                        xs.append(x)
                        ys.append(y)
                        parity = str(rr["parity_ok"]).lower() == "true"
                        ax.scatter(
                            x, y,
                            s=36 if sp == "wf_best" else 28,
                            marker=sp_marker[sp],
                            facecolor=(METHOD_COLOR[m] if parity else BG_WHITE),
                            edgecolor=METHOD_COLOR[m],
                            linewidths=1.15,
                            zorder=4,
                        )
                    if len(ys) > 1:
                        med = float(np.median(ys))
                        xc = m_i + sp_offsets[sp]
                        ax.plot([xc - 0.09, xc + 0.09], [med, med], color=INK, linewidth=1.35, zorder=5)
            # Greedy wf_best reference horizontal line
            gr_wb = [r for r in rows if r["dataset"] == ds and r["method"] == "greedy_firstfit" and r["spacing_tag"] == "wf_best"]
            if gr_wb:
                ax.axhline(_f(gr_wb[0][col]), color=C_SLATE, ls="--", lw=0.85, alpha=0.65, zorder=1)
            ax.set_xticks(range(len(METHODS)))
            ax.set_xticklabels([METHOD_LABEL[m] for m in METHODS], fontsize=8.5, color=INK)
            ax.set_title(f"{DS_TITLE[ds]} — {title_sfx}", fontsize=8.8, fontweight="bold", color=INK, pad=6)
            ax.set_ylabel(ylabel, fontsize=8.2, color=TEXT_MUTED)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.spines["left"].set_color(GRID_MID)
            ax.spines["bottom"].set_color(GRID_MID)

    # Column 3 (spanning both rows): Complete 8/8-dataset, 36-seed fallback win rate
    r3 = [r for r in read_csv_rows(GAP03_FB_CSV) if r.get("eval_set") == "multiseed_3ds_seed0to4"]
    r4 = read_csv_rows(GAP04_FB_CSV)
    r5 = read_csv_rows(EXP_DIR / "fallback_large2.csv")
    fb_all = [r for r in (r3 + r4 + r5) if r["rule_id"] == "rule_a_mvar35_only"]

    ax_fb = fig.add_subplot(gs[0, 2])
    ax_fb.set_facecolor(BG_WHITE)
    ax_fb.grid(axis="y", color=GRID_LIGHT, linewidth=0.6, zorder=0)
    w_bar = 0.24
    x_pos = np.arange(len(ALL8_ORDER))
    sp_colors = {"uniform": C_SLATE, "wf_ctrl": C_BLUE, "wf_best": C_TEAL}
    for si, sp in enumerate(("uniform", "wf_ctrl", "wf_best")):
        rates = []
        for ds in ALL8_ORDER:
            grp = [r for r in fb_all if r["dataset"] == ds and r["spacing_tag"] == sp]
            win = sum(1 for r in grp if str(r["beats_greedy_mvar35"]).lower() == "true")
            rates.append(100.0 * win / max(1, len(grp)))
        ax_fb.bar(x_pos + (si - 1) * w_bar, rates, width=w_bar * 0.92, color=sp_colors[sp], label=SP_LABEL[sp], zorder=3)
    ax_fb.set_ylim(0, 118)
    ax_fb.axhline(100.0, color=GRID_MID, lw=0.7, ls=":", zorder=1)
    ax_fb.set_xticks(x_pos)
    ax_fb.set_xticklabels([ALL8_SHORT[d] for d in ALL8_ORDER], fontsize=6.0, color=INK)
    ax_fb.set_ylabel("MVAR@35° win rate vs Greedy (%)", fontsize=8.0, color=TEXT_MUTED)
    ax_fb.set_title("All 8/8 Datasets (36 Seeds): Fallback Win Rate\n26/36 all spacings | K>3: 26/26 (Unif & WF best)", fontsize=8.2, fontweight="bold", color=INK, pad=6)
    ax_fb.legend(loc="upper left", fontsize=7.0, frameon=False, ncol=3)
    ax_fb.spines["top"].set_visible(False)
    ax_fb.spines["right"].set_visible(False)
    ax_fb.spines["left"].set_color(GRID_MID)
    ax_fb.spines["bottom"].set_color(GRID_MID)

    # Bottom-right: X_2.5D & P(z) comparison for large-2 under wf_best
    ax_x = fig.add_subplot(gs[1, 2])
    ax_x.set_facecolor(BG_WHITE)
    ax_x.grid(axis="y", color=GRID_LIGHT, linewidth=0.6, zorder=0)
    labels_x = []
    vals_x = []
    cols_x = []
    for ds_i, ds in enumerate(DS_ORDER):
        tag = "Vispub" if "vispub" in ds else "TVCG'13"
        for m in METHODS:
            sub = [r for r in rows if r["dataset"] == ds and r["method"] == m and r["spacing_tag"] == "wf_best"]
            med_x = float(np.median([_f(r["x25d"]) for r in sub]))
            short_m = {"greedy_firstfit": "Greedy", "proposed_fixedxy": "Fixed\nXY", "proposed_anchored_025": "Anch\n0.25", "proposed_free": "Free"}[m]
            labels_x.append(f"{tag}\n{short_m}")
            vals_x.append(med_x / 1000.0)
            cols_x.append(METHOD_COLOR[m])
    bars = ax_x.bar(np.arange(len(vals_x)), vals_x, color=cols_x, width=0.68, zorder=3)
    ax_x.axvline(3.5, color=GRID_MID, lw=1.0, ls="--", zorder=2)
    for b, v in zip(bars, vals_x):
        ax_x.text(b.get_x() + b.get_width() / 2.0, v + 0.6, f"{v:.1f}k", ha="center", va="bottom", fontsize=6.7, color=INK)
    ax_x.set_xticks(np.arange(len(labels_x)))
    ax_x.set_xticklabels(labels_x, fontsize=6.1, color=INK)
    ax_x.set_ylim(0, max(vals_x) * 1.18)
    ax_x.set_ylabel("Median X_2.5D crossings (×1,000, lower = better)", fontsize=7.9, color=TEXT_MUTED)
    ax_x.set_title("Large-2 Median X_2.5D (WF best, H_ref)\nFixedXY beats Greedy 3/3 on both; Free loses 0/3", fontsize=8.4, fontweight="bold", color=INK, pad=6)
    ax_x.spines["top"].set_visible(False)
    ax_x.spines["right"].set_visible(False)
    ax_x.spines["left"].set_color(GRID_MID)
    ax_x.spines["bottom"].set_color(GRID_MID)

    # Bottom shared marker legend
    from matplotlib.lines import Line2D
    handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=C_DARK, markeredgecolor=C_DARK, markersize=6, label="Uniform"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor=C_DARK, markeredgecolor=C_DARK, markersize=6, label="WF ctrl (0.25, 0.0, 0.45)"),
        Line2D([0], [0], marker="^", color="none", markerfacecolor=C_DARK, markeredgecolor=C_DARK, markersize=6.5, label="WF best (0.25, 2.0, 0.45)"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=BG_WHITE, markeredgecolor=C_VERMILION, markeredgewidth=1.2, markersize=6, label="Hollow = DLL drift (3e597f2d vs 91f7222e)"),
        Line2D([0], [0], color=INK, lw=1.4, label="Median bar"),
        Line2D([0], [0], color=C_SLATE, lw=0.9, ls="--", label="Greedy WF best"),
    ]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.025), ncol=6, fontsize=7.6, frameon=False, columnspacing=1.5)

    return save_fig(fig, FIG_DIR / "large2_multiseed_h_ref_gap05", dpi=300)


C_DARK = "#1e293b"


def _prep_wf_best_layout(path: Path, *, h_ref: float, delta_ref: float) -> dict[str, Any]:
    raw = load_json(path)
    data = copy.deepcopy(raw)
    _, hs, _ = _compute_wf_u_for_layout(
        data, h_ref=h_ref, delta_ref=delta_ref, beta_pil=0.25, beta_reg=2.0, alpha_min=0.45, alpha_max=2.25
    )
    data["layer_heights"] = hs.tolist()
    zsp = dict(data.get("z_spacing") or {})
    zsp["delta_ref"] = float(delta_ref)
    data["z_spacing"] = zsp
    return data


def build_overall_25d() -> tuple[Path, Path]:
    setup_rcparams()
    rows = read_csv_rows(EXP_DIR / "multiseed_h_ref_large2.csv")
    idx = {
        (r["dataset"], r["method"], int(r["seed"])): r
        for r in rows
        if r["spacing_tag"] == "wf_best"
    }

    az, el = 45.0, 18.0
    panels_spec = [
        ("greedy_firstfit", 0, "greedy (seed0)", C_SLATE, False),
        ("proposed_fixedxy", 0, "fixedxy (seed0) ★", C_TEAL, True),
        ("proposed_fixedxy", 1, "fixedxy (seed1) ★", C_TEAL, True),
        ("proposed_fixedxy", 2, "fixedxy (seed2) ★", C_TEAL, True),
        ("proposed_free", 1, "free (seed1, drift)", C_VERMILION, False),
    ]

    fig = plt.figure(figsize=(16.5, 9.6), facecolor=BG_WHITE)
    gs = gridspec.GridSpec(
        2, 5,
        figure=fig,
        left=0.015, right=0.985, top=0.875, bottom=0.145,
        wspace=0.04, hspace=0.48,
    )
    fig.text(
        0.5, 0.955,
        "Overall 2.5D Visual Comparison — Large-2 Multiseed Consistency (visnotes_fixed_height_gap_05, az = 45°, el = 18°)",
        ha="center", va="center", fontsize=13.0, fontweight="bold", color=INK,
    )
    fig.text(
        0.5, 0.922,
        "All panels per row share identical H_ref = 0.750, wf_best spacing (0.25, 2.0, 0.45), and blue-free absolute z ramp. ★ = fallback selection. B_phys & ink_ratio_35 excluded.",
        ha="center", va="center", fontsize=8.3, color=TEXT_MUTED,
    )

    for r_i, ds in enumerate(DS_ORDER):
        sample_row = idx[(ds, "greedy_firstfit", 0)]
        delta_ref = _f(sample_row["delta_ref"])
        h_ref = _f(sample_row["target_height_phys"])
        k_ref = int(sample_row["k_ref"])

        loaded: list[dict[str, Any]] = []
        for m, sd, _, _, _ in panels_spec:
            if sd == 0:
                lp = BENCH01_LAYOUTS / ds / f"{m}_seed0.json"
            else:
                lp = EXP_DIR / "regen_bench_layouts" / ds / f"{m}_seed{sd}.json"
            loaded.append(_prep_wf_best_layout(lp, h_ref=h_ref, delta_ref=delta_ref))

        base_rect, xlim, ylim, _ = compute_shared_frame(
            loaded, azimuth=az, elevation=el, force_z_max=h_ref
        )
        row_label = (
            f"Vispubdata '10–'21 LCC  (H_ref = {h_ref:.3f}, K_ref = {k_ref}, wf_best)"
            if "vispub" in ds
            else f"DBLP-TVCG '13–'20  (H_ref = {h_ref:.3f}, K_ref = {k_ref}, wf_best)"
        )
        # Row header centered above top axes after positioning
        row_axes = []
        for c_i, ((m, sd, title, col, is_sel), d) in enumerate(zip(panels_spec, loaded)):
            ax = fig.add_subplot(gs[r_i, c_i])
            ax.set_facecolor(BG_WHITE)
            render_stack_panel(
                ax, d,
                azimuth=az, elevation=el,
                base_rect=base_rect, xlim=xlim, ylim=ylim,
                h_color_max=h_ref, h_ref_line=h_ref,
                fillet_frac=0.14, show_pillars=True,
            )
            rr = idx[(ds, m, sd)]
            ax.set_title(title, fontsize=9.0, fontweight="bold", color=(col if (is_sel or m == "proposed_free") else INK), pad=3.5)

            card_edge = C_TEAL if is_sel else (C_VERMILION if m == "proposed_free" else GRID_MID)
            card_lw = 1.45 if is_sel else 0.85
            box = FancyBboxPatch(
                (0.03, -0.255), 0.94, 0.235,
                boxstyle="round,pad=0.015,rounding_size=0.025",
                transform=ax.transAxes,
                facecolor=BG_WHITE,
                edgecolor=card_edge,
                linewidth=card_lw,
                clip_on=False,
                zorder=10,
            )
            ax.add_patch(box)
            k_val = int(rr["num_layers"])
            s_val = _f(rr["s_factor"])
            gr = _f(rr["gap_ratio_max_min"])
            m35 = _f(rr["mvar_35"])
            m18 = _f(rr["mvar_18"])
            cvr = _f(rr["cvr80_35"])
            bmin = _f(rr["mvar_band_020h_min"])
            x25 = int(round(_f(rr["x25d"])))
            pz = int(round(_f(rr["penetration_inclusive"])))
            ax.text(
                0.50, -0.080,
                f"K={k_val}  |  s={s_val:.2f}×  |  gr={gr:.2f}×",
                transform=ax.transAxes, ha="center", va="center",
                fontsize=6.8, fontweight="bold", color=INK, clip_on=False, zorder=11,
            )
            ax.text(
                0.50, -0.145,
                f"M35={m35:.3f}  |  M18={m18:.3f}  |  CVR={cvr:.3f}",
                transform=ax.transAxes, ha="center", va="center",
                fontsize=6.5, color=TEXT_MUTED, clip_on=False, zorder=11,
            )
            ax.text(
                0.50, -0.210,
                f"0.2H_min={bmin:.3f}  |  X_2.5D={x25:,}  |  P={pz}",
                transform=ax.transAxes, ha="center", va="center",
                fontsize=6.3, color=TEXT_SUBTLE, clip_on=False, zorder=11,
            )
            row_axes.append(ax)

        pos0 = row_axes[0].get_position()
        fig.text(
            pos0.x0 + 0.004, pos0.y1 + 0.030,
            row_label, ha="left", va="bottom",
            fontsize=9.6, fontweight="bold", color=INK,
        )

    add_bottom_colorbar_and_legend(fig, y_fig=0.020)
    return save_fig(fig, FIG_DIR / "overall_25d_large2_seeds_gap05", dpi=300)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    if "--only-25d" not in sys.argv:
        p1 = build_summary_fig()
        print("saved:", p1, flush=True)
    p2 = build_overall_25d()
    print("saved:", p2, flush=True)


if __name__ == "__main__":
    main()
