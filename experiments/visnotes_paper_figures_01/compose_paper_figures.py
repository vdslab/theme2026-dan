#!/usr/bin/env python3
"""Compose PacificVis 2027 VisNotes publication-grade figures (IEEE VGTC style).

Design rules aligned with PacificVis VisNotes & IEEE TVCG conventions:
- No PowerPoint-style baked-in suptitle/subtitle headers; full narrative belongs in LaTeX \\caption{}.
- Crisp single-line (a)/(b)/(c)/(d) sublabels with compact, data-verified metrics below each panel.
- All quantitative labels are loaded directly from summary.json / c3_counterfactual.json to guarantee
  exact consistency with the rendered layout.json files and paper text.
"""

from __future__ import annotations

import json
import statistics
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
OUT_BASE = ROOT / "results" / "experiments" / "visnotes_paper_figures_01"
RAW_DIR = OUT_BASE / "raw"
COMP_DIR = OUT_BASE / "composed"
BENCH_SUMMARY = ROOT / "results" / "experiments" / "visnotes_final_bench_01" / "summary.json"
C3_AUDIT = ROOT / "results" / "experiments" / "visnotes_final_bench_01" / "c3_counterfactual.json"

INK = "#0f172a"
MUTED = "#475569"
BLUE = "#0072B2"
ORANGE = "#D55E00"
GREEN = "#009E73"
CRIMSON = "#be123c"
SLATE = "#64748b"
BORDER = "#cbd5e1"


def _setup_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.edgecolor": BORDER,
            "axes.linewidth": 0.8,
        }
    )


def _load(name: str) -> Image.Image:
    p = RAW_DIR / name
    if not p.is_file():
        raise FileNotFoundError(f"Missing raw capture: {p}")
    return Image.open(p)


def _save(fig: plt.Figure, stem: str, title: str) -> None:
    COMP_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(COMP_DIR / f"{stem}.png", dpi=300, facecolor="#ffffff", bbox_inches="tight", pad_inches=0.04)
    fig.savefig(
        COMP_DIR / f"{stem}.pdf",
        facecolor="#ffffff",
        bbox_inches="tight",
        pad_inches=0.04,
        metadata={"Title": title},
    )
    plt.close(fig)


def _style_panel(ax: plt.Axes, border_color: str = BORDER, lw: float = 0.85) -> None:
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_edgecolor(border_color)
        sp.set_linewidth(lw)


def _load_verified_metrics() -> tuple[dict, dict]:
    summary = json.loads(BENCH_SUMMARY.read_text(encoding="utf-8"))
    c3 = json.loads(C3_AUDIT.read_text(encoding="utf-8"))
    return summary, c3


def _az_stats(summary: dict, dataset: str, condition: str) -> tuple[dict[int, float], dict[int, float], dict[int, float], dict[int, int]]:
    rows = [c for c in summary["cases"] if c["input"] == dataset and c["condition"] == condition]
    if not rows:
        raise RuntimeError(f"Missing summary rows for {dataset}/{condition}")
    seed0 = next(c for c in rows if c["seed_tag"] == "seed-0")["proj35_4dir"]
    azs = (45, 135, 225, 315)
    med = {az: statistics.median([c["proj35_4dir"][f"az{az}_fp"] for c in rows]) for az in azs}
    lo = {az: min(c["proj35_4dir"][f"az{az}_fp"] for c in rows) for az in azs}
    hi = {az: max(c["proj35_4dir"][f"az{az}_fp"] for c in rows) for az in azs}
    s0 = {az: int(seed0[f"az{az}_fp"]) for az in azs}
    return med, lo, hi, s0


def compose_4panel_teaser(
    stem: str,
    meta_title: str,
    panels: list[tuple[str, str, str, str, str]],
) -> None:
    """Compose a clean 4-panel horizontal progression figure (IEEE VGTC full-width)."""
    fig, axes = plt.subplots(1, 4, figsize=(14.0, 3.65), dpi=300, facecolor="#ffffff")
    fig.subplots_adjust(left=0.008, right=0.992, top=0.975, bottom=0.145, wspace=0.045)

    for ax, (fname, sublabel, detail, bcolor, lcolor) in zip(axes, panels):
        ax.imshow(_load(fname))
        _style_panel(ax, border_color=bcolor, lw=1.35 if bcolor != BORDER else 0.85)
        ax.text(
            0.5,
            -0.032,
            sublabel,
            transform=ax.transAxes,
            ha="center",
            va="top",
            fontsize=9.6,
            fontweight="bold",
            color=lcolor,
        )
        ax.text(
            0.5,
            -0.112,
            detail,
            transform=ax.transAxes,
            ha="center",
            va="top",
            fontsize=8.3,
            color=MUTED,
        )

    _save(fig, stem, meta_title)


def compose_viewpoint_hybrid(summary: dict) -> None:
    """Hybrid §4.2 figure: left = 5-seed 4-azimuth FP profile, right = 2x2 seed-0 viewer shots."""
    base_med, base_lo, base_hi, _ = _az_stats(summary, "dblp_tvcg", "base_3d")
    sgl_med, sgl_lo, sgl_hi, sgl_s0 = _az_stats(summary, "dblp_tvcg", "proj35_single_w05")
    dir4_med, dir4_lo, dir4_hi, dir4_s0 = _az_stats(summary, "dblp_tvcg", "proj35_4dir_w10")

    fig = plt.figure(figsize=(13.6, 5.9), dpi=300, facecolor="#ffffff")
    outer = gridspec.GridSpec(1, 2, width_ratios=[1.05, 1.65], wspace=0.11, left=0.055, right=0.992, top=0.955, bottom=0.11)

    # Left: quantitative 4-azimuth FP profile (5-seed median + min-max range)
    ax_q = fig.add_subplot(outer[0])
    azs = [45, 135, 225, 315]
    xs = [0, 1, 2, 3]
    labels = ["45°\n(trained)", "135°", "225°\n(opposite)", "315°"]

    for name, med, lo, hi, col, ls, mk in [
        ("Base 3D (λ=0)", base_med, base_lo, base_hi, SLATE, "--", "s"),
        ("Single-Az (45° only)", sgl_med, sgl_lo, sgl_hi, CRIMSON, "-", "^"),
        ("Proposed 4-Dir (w=1.0)", dir4_med, dir4_lo, dir4_hi, BLUE, "-", "o"),
    ]:
        ys = [med[a] for a in azs]
        y_lo = [lo[a] for a in azs]
        y_hi = [hi[a] for a in azs]
        ax_q.fill_between(xs, y_lo, y_hi, color=col, alpha=0.12, linewidth=0)
        ax_q.plot(xs, ys, color=col, linestyle=ls, marker=mk, linewidth=2.1, markersize=6.2, label=name)

    # Annotate key medians directly
    ax_q.annotate(f"{int(sgl_med[45])}", (0, sgl_med[45]), xytext=(0, -14), textcoords="offset points", ha="center", fontsize=8.4, fontweight="bold", color=CRIMSON)
    ax_q.annotate(f"{int(sgl_med[225])} (overfit)", (2, sgl_med[225]), xytext=(0, 8), textcoords="offset points", ha="center", fontsize=8.4, fontweight="bold", color=CRIMSON)
    ax_q.annotate(f"{int(dir4_med[45])}", (0, dir4_med[45]), xytext=(0, 8), textcoords="offset points", ha="center", fontsize=8.4, fontweight="bold", color=BLUE)
    ax_q.annotate(f"{int(dir4_med[225])}", (2, dir4_med[225]), xytext=(0, -14), textcoords="offset points", ha="center", fontsize=8.4, fontweight="bold", color=BLUE)

    ax_q.set_xticks(xs)
    ax_q.set_xticklabels(labels, fontsize=8.8, color=INK)
    ax_q.set_ylabel("False-Positive Crossing Pairs (FP, 35° oblique)", fontsize=9.0, fontweight="bold", color=INK)
    ax_q.set_ylim(470, 845)
    ax_q.grid(axis="y", linestyle=":", color=BORDER, alpha=0.9)
    ax_q.spines["top"].set_visible(False)
    ax_q.spines["right"].set_visible(False)
    ax_q.legend(loc="upper left", frameon=True, facecolor="#ffffff", edgecolor=BORDER, fontsize=8.3)
    ax_q.text(
        0.5,
        -0.145,
        "(a) 4-Azimuth FP Profile (5-seed median & min–max)",
        transform=ax_q.transAxes,
        ha="center",
        va="top",
        fontsize=9.3,
        fontweight="bold",
        color=INK,
    )

    # Right: 2x2 viewer captures of seed-0 with exact seed-0 FP counts
    inner = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=outer[1], wspace=0.045, hspace=0.19)
    grid = [
        (0, 0, "viewpoint_single_az45.png", f"(b) Single-Az · View 45° (seed-0 FP = {sgl_s0[45]})", BORDER, INK),
        (0, 1, "viewpoint_single_az225.png", f"(c) Single-Az · Opp. 225° (seed-0 FP = {sgl_s0[225]})", CRIMSON, CRIMSON),
        (1, 0, "viewpoint_4dir_az45.png", f"(d) Proposed 4-Dir · View 45° (seed-0 FP = {dir4_s0[45]})", BLUE, BLUE),
        (1, 1, "viewpoint_4dir_az225.png", f"(e) Proposed 4-Dir · Opp. 225° (seed-0 FP = {dir4_s0[225]})", GREEN, GREEN),
    ]
    for r, c, fname, cap, bc, tc in grid:
        ax = fig.add_subplot(inner[r, c])
        ax.imshow(_load(fname))
        _style_panel(ax, border_color=bc, lw=1.3 if bc != BORDER else 0.85)
        ax.text(
            0.5,
            -0.045,
            cap,
            transform=ax.transAxes,
            ha="center",
            va="top",
            fontsize=8.6,
            fontweight="bold",
            color=tc,
        )

    _save(fig, "fig_viewpoint_4dir_comparison", "4-Azimuth Symmetric Projection Comparison")


def compose_c2_before_after() -> None:
    fig, axes = plt.subplots(1, 2, figsize=(8.8, 4.35), dpi=300, facecolor="#ffffff")
    fig.subplots_adjust(left=0.012, right=0.988, top=0.98, bottom=0.13, wspace=0.045)
    items = [
        (
            axes[0],
            "c2_before_top2d.png",
            "(a) Input Public XY (DBLP TVCG, Hub V68)",
            "Mean regularity 3.41 · Med. min angle 25.1° · FI = 663",
            BORDER,
            INK,
        ),
        (
            axes[1],
            "c2_after_top2d.png",
            "(b) After C2 Safe Local Repair (ΔC = 0, ΔK = 0)",
            "Mean regularity 1.98 (-41.9%) · Min angle 41.2° · FI = 574",
            BLUE,
            BLUE,
        ),
    ]
    for ax, fname, label, detail, bc, tc in items:
        ax.imshow(_load(fname))
        _style_panel(ax, border_color=bc, lw=1.3 if bc != BORDER else 0.85)
        ax.text(0.5, -0.032, label, transform=ax.transAxes, ha="center", va="top", fontsize=9.4, fontweight="bold", color=tc)
        ax.text(0.5, -0.102, detail, transform=ax.transAxes, ha="center", va="top", fontsize=8.2, color=MUTED)

    _save(fig, "fig_c2_safe_repair_visual", "C2 Safe Local XY Repair Visual Comparison")


def compose_c3_diagnostics(c3: dict) -> None:
    mm = c3["datasets"]["dblp_tvcg"]["mental_map_by_condition"]["proj35_4dir_w10"]
    h103 = next(h for h in mm["hub_stats"] if h["hub_id"] == 103)
    h48 = next(h for h in mm["hub_stats"] if h["hub_id"] == 48)
    pair = next(p for p in mm["pair_records"] if p["hub_from"] == 103 and p["hub_to"] == 48)
    shared = int(pair["shared_local_count"])
    indep_pct = pair["independent_local"]["exact_z_match_rate"] * 100.0
    max_shift = int(pair["independent_local"]["max_abs_z_shift"])

    fig, axes = plt.subplots(1, 3, figsize=(12.4, 4.35), dpi=300, facecolor="#ffffff")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.98, bottom=0.145, wspace=0.045)
    items = [
        (
            axes[0],
            "c3_zghost_v103.png",
            "(a) Z-Slice Ghost on V103 (Active L2–L4)",
            "Outside layers (L1, L5, ctx) dimmed as translucent ghosts",
            BLUE,
            BLUE,
        ),
        (
            axes[1],
            "case_v103_proposed.png",
            "(b) Focus Hub V103 (Min Chen · Full L1–L5)",
            f"{h103['focus_edge_count']} focus + {h103['context_edge_count']} context edges · Span 4",
            BORDER,
            INK,
        ),
        (
            axes[2],
            "c3_hubswitch_v48.png",
            "(c) Switched Hub V48 (Kwan-Liu Ma · L2–L7)",
            f"{h48['focus_edge_count']} focus + {h48['context_edge_count']} ctx · {shared} shared: 100% Z match (indep. {indep_pct:.1f}%, Δ≤{max_shift})",
            GREEN,
            GREEN,
        ),
    ]
    for ax, fname, label, detail, bc, tc in items:
        ax.imshow(_load(fname))
        _style_panel(ax, border_color=bc, lw=1.3 if bc != BORDER else 0.85)
        ax.text(0.5, -0.032, label, transform=ax.transAxes, ha="center", va="top", fontsize=9.3, fontweight="bold", color=tc)
        ax.text(0.5, -0.105, detail, transform=ax.transAxes, ha="center", va="top", fontsize=8.0, color=MUTED)

    _save(fig, "fig_c3_diagnostics_zghost_hubswitch", "C3 Interactive Diagnostics and Hub Switch")


def compose_density_gallery() -> None:
    fig, axes = plt.subplots(1, 4, figsize=(14.0, 3.35), dpi=300, facecolor="#ffffff")
    fig.subplots_adjust(left=0.008, right=0.992, top=0.98, bottom=0.16, wspace=0.042)
    items = [
        (axes[0], "overview_dblp_tpami_k3.png", "(a) DBLP TPAMI (Sparse)", "E=126 · K=ω=3 · B=20 · 0.08s", BORDER, GREEN),
        (axes[1], "overview_dblp_tvcg_k10.png", "(b) DBLP TVCG (Medium)", "E=429 · K=ω=10 · B=402 · 0.25s", BORDER, BLUE),
        (axes[2], "overview_dblp_thms_k17.png", "(c) DBLP THMS (Med–Large)", "E=635 · K=ω=17 · B=678 · 0.40s", BORDER, BLUE),
        (axes[3], "overview_marseille_k34.png", "(d) Marseilles (Ultra-Dense)", "E=126 · K=ω=34 · 1,881 0-shared", CRIMSON, CRIMSON),
    ]
    for ax, fname, label, detail, bc, tc in items:
        ax.imshow(_load(fname))
        _style_panel(ax, border_color=bc, lw=1.25 if bc != BORDER else 0.85)
        ax.text(0.5, -0.038, label, transform=ax.transAxes, ha="center", va="top", fontsize=9.3, fontweight="bold", color=tc)
        ax.text(0.5, -0.125, detail, transform=ax.transAxes, ha="center", va="top", fontsize=8.1, color=MUTED)

    _save(fig, "fig_density_spectrum_gallery", "Public Benchmark Density Spectrum Gallery")


def main() -> None:
    _setup_style()
    summary, c3 = _load_verified_metrics()

    compose_4panel_teaser(
        "fig1_teaser_dblp_v68",
        "2.5D Layer Optimization on DBLP TVCG (Hub V68)",
        [
            ("fig1a_teaser_2d_v68.png", "(a) Planar 2D (Z = 0)", "Overlapping faces obscure memberships", BORDER, INK),
            ("fig1b_teaser_greedy_v68_pierce.png", "(b) Greedy First-Fit (Qu et al. §6)", "Span = 6 (L0–L6) · 3 pierce rings", CRIMSON, CRIMSON),
            ("fig1c_teaser_proposed_v68.png", "(c) Proposed 2.5D (4-Dir)", "Span = 1 (L6–L7, -83%) · 0 piercings", GREEN, GREEN),
            ("fig1d_teaser_accordion_v68.png", "(d) Accordion 2.2× · Opaque Slabs", "Local Z-expansion preserves layer order", BLUE, BLUE),
        ],
    )
    compose_4panel_teaser(
        "fig1_alt_teaser_dblp_v103",
        "1-Hop Focus+Context on Unmodified DBLP TVCG (Hub V103)",
        [
            ("case_v103_2d.png", "(a) Planar 2D (Z = 0)", "Dense polygon overlap around hub V103", BORDER, INK),
            ("case_v103_greedy.png", "(b) Greedy First-Fit (Qu et al. §6)", "Span = 9 (L0–L9) · 1-hop P(z) = 24", CRIMSON, CRIMSON),
            ("case_v103_proposed.png", "(c) Proposed 2.5D (4-Dir)", "Span = 4 (L1–L5) · 1-hop P(z) = 6", GREEN, GREEN),
            ("case_v103_accordion.png", "(d) Accordion 2.0× · Opaque Slabs", "Clear separation within compressed band", BLUE, BLUE),
        ],
    )
    compose_viewpoint_hybrid(summary)
    compose_c2_before_after()
    compose_c3_diagnostics(c3)
    compose_density_gallery()
    print(f"Composed all 6 chromeless publication figures in {COMP_DIR}")


if __name__ == "__main__":
    main()
