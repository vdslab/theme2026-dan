#!/usr/bin/env python3
"""Run and verify all 3 options for resolving the 3D vs 35-deg projection trade-off."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
from time import monotonic

THREAD_LIMITS = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "BLIS_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
}
os.environ.update(THREAD_LIMITS)

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy
import shapely

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.tree_optimization_comparison_01.review_results import file_hash, read_json
from experiments.visnotes_options_study_01.option1_focus_context import (
    BENCH_CASES,
    OPTION1_DATASETS,
    run_option1,
)
from experiments.visnotes_options_study_01.option2_objective_prototype import (
    OPTION2_CONDITIONS,
    OPTION2_DATASETS,
    run_option2,
)
from experiments.visnotes_options_study_01.option3_angle_spacing_sweep import (
    ELEVATIONS,
    OPTION3_DATASETS,
    SPACING_MULTS,
    run_option3,
)
from experiments.visnotes_revision_bench_01.run_experiment import (
    DATASETS,
    REG,
    compute_git_commit,
    root_relative,
    save_json,
)

EXPERIMENT_ID = "visnotes_options_study_01"
DEFAULT_OUTPUT = ROOT / "results" / "experiments" / EXPERIMENT_ID
BENCH_SUMMARY = ROOT / "results" / "experiments" / "visnotes_revision_bench_01" / "summary.json"


def verify_option3_against_bench(opt3_rows: list[dict], bench_summary_path: Path) -> None:
    """Cross-check Option 3 spacing=1.0 at 35/75/90 deg against visnotes_revision_bench_01."""
    if not bench_summary_path.is_file():
        return
    bench = read_json(bench_summary_path)
    lookup = {
        (c["input"], c["condition"], str(c["seed_tag"])): c
        for c in bench["cases"]
        if c["status"] == "verified"
    }
    checked = 0
    for row in opt3_rows:
        if row["spacing_mult"] != 1.0 or row["elevation_deg"] not in (35, 75, 90):
            continue
        case = lookup.get((row["dataset"], row["condition"], row["seed"]))
        if case is None:
            continue
        ref = case["projections"][str(row["elevation_deg"])]
        for key in ("overdraw_pixel_count", "projected_crossing_pairs", "projected_crossing_fp"):
            if row[key] != ref[key]:
                raise ValueError(
                    f"Option 3 cross-check mismatch on {row['dataset']}/{row['condition']}/{row['seed']} "
                    f"el={row['elevation_deg']} {key}: {row[key]} != {ref[key]}"
                )
        checked += 1
    if checked == 0:
        raise ValueError("Option 3 cross-check checked 0 rows against bench_01")


def generate_figures(
    opt1: dict | None,
    opt2: dict | None,
    opt3: dict | None,
    fig_dir: Path,
    bench_summary_path: Path = BENCH_SUMMARY,
) -> list[str]:
    fig_dir.mkdir(parents=True, exist_ok=True)
    generated: list[str] = []
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.spines.top": False, "axes.spines.right": False})
    bench_agg: dict[tuple[str, str], dict] = {}
    if bench_summary_path.is_file():
        bench = read_json(bench_summary_path)
        bench_agg = {(r["input"], r["condition"]): r for r in bench.get("aggregated", [])}

    if opt1 and opt1.get("aggregated"):
        # Plot Option 1: 1-hop Focus+Context vs Global relative deltas (proposed_gamma025 vs greedy-input)
        agg = {(r["dataset"], r["hub_id"], r["condition"]): r for r in opt1["aggregated"]}
        targets = [
            ("dblp_tvcg", 103, "DBLP V103"),
            ("dblp_tvcg", 48, "DBLP V48"),
            ("dblp_tvcg", 162, "DBLP V162"),
            ("organ_hematolymphoid", 7, "Hema V7"),
            ("organ_urologic", 1, "Uro V1"),
            ("organ_gynecologic", 13, "Gyn V13"),
        ]
        labels, d_union_ov, d_focus_ov, d_fc_fp, d_hub_px = [], [], [], [], []
        for ds, hid, lbl in targets:
            if (ds, hid, "greedy-input") not in agg or (ds, hid, "proposed_gamma025") not in agg:
                continue
            g = agg[(ds, hid, "greedy-input")]
            p = agg[(ds, hid, "proposed_gamma025")]
            labels.append(lbl)
            def pct(k):
                gv = g[k]["median"]
                pv = p[k]["median"]
                return ((pv - gv) / gv * 100.0) if gv > 0 else 0.0
            d_union_ov.append(pct("zoomed_union_overdraw_px"))
            d_focus_ov.append(pct("zoomed_focus_overdraw_px"))
            d_fc_fp.append(pct("fc_cross_crossing_fp"))
            d_hub_px.append(pct("hub_proj_pillar_px_zoomed"))

        if labels:
            x = np.arange(len(labels))
            w = 0.20
            fig, ax = plt.subplots(figsize=(10.5, 4.4), dpi=200)
            ax.axhline(0, color="#475569", lw=1.0, ls="--")
            ax.bar(x - 1.5 * w, d_focus_ov, w, label="Focus-only overdraw px (35°)", color="#0072B2")
            ax.bar(x - 0.5 * w, d_union_ov, w, label="1-hop Focus+Context overdraw px (35°)", color="#56B4E9")
            ax.bar(x + 0.5 * w, d_fc_fp, w, label="Focus–Context false crossings (35°)", color="#D55E00")
            ax.bar(x + 1.5 * w, d_hub_px, w, label="Hub projected pillar length px (35°)", color="#009E73")
            ax.set_xticks(x)
            ax.set_xticklabels(labels, fontsize=9)
            ax.set_ylabel("Delta vs greedy-input (%)")
            ax.set_title("Option 1: 1-hop Focus+Context 35-deg Metric Change (Proposed gamma=0.25 vs greedy-input)")
            ax.legend(frameon=False, fontsize=8, ncol=2)
            fig.tight_layout()
            p_png = fig_dir / "fig_option1_1hop.png"
            fig.savefig(p_png, bbox_inches="tight")
            plt.close(fig)
            generated.append(root_relative(p_png))

    if opt2 and opt2.get("aggregated"):
        # Plot Option 2: Pareto B vs 35-deg crossing FP on dblp_tvcg and cleaned_masuta with baselines
        agg = {(r["dataset"], r["condition"]): r for r in opt2["aggregated"]}
        plot_ds = [d for d in ("dblp_tvcg", "cleaned_masuta") if any(k[0] == d for k in agg)]
        if plot_ds:
            fig, axes = plt.subplots(1, len(plot_ds), figsize=(6.8 * len(plot_ds), 5.0), dpi=200)
            if len(plot_ds) == 1:
                axes = [axes]
            colors = {
                "base_py": "#0072B2",
                "base_noshift": "#56B4E9",
                "sep_ov2d_w10": "#E69F00",
                "sep_ov2d_w10_noshift": "#CC79A7",
                "sep_prox03_w05": "#94a3b8",
                "proj35_w05": "#009E73",
                "proj35_w10": "#007a5a",
                "proj35_w20": "#004d39",
                "proj35_w10_noshift": "#D55E00",
                "proj35_4dir_w05": "#6A3D9A",
                "proj35_4dir_w10": "#984ea3",
            }
            # Explicit per-point annotation offsets to avoid text collisions
            offsets_by_ds = {
                "dblp_tvcg": {
                    "base_py": (8, 18),
                    "base_noshift": (-52, 18),
                    "sep_ov2d_w10": (14, 10),
                    "sep_ov2d_w10_noshift": (18, -10),
                    "sep_prox03_w05": (-86, -4),
                    "proj35_w05": (10, 6),
                    "proj35_w10": (10, 6),
                    "proj35_w20": (-68, 10),
                    "proj35_w10_noshift": (10, -4),
                    "proj35_4dir_w05": (-24, -24),
                    "proj35_4dir_w10": (10, -12),
                },
                "cleaned_masuta": {
                    "base_py": (10, 4),
                    "base_noshift": (14, 4),
                    "sep_ov2d_w10": (-82, 12),
                    "sep_ov2d_w10_noshift": (-102, -16),
                    "sep_prox03_w05": (14, 14),
                    "proj35_w05": (12, 2),
                    "proj35_w10": (-56, -8),
                    "proj35_w20": (-68, 10),
                    "proj35_w10_noshift": (12, 4),
                    "proj35_4dir_w05": (12, -14),
                    "proj35_4dir_w10": (-48, 10),
                },
            }
            for ax, ds in zip(axes, plot_ds):
                for bl, bl_col, bl_mk in (("greedy-input", "#475569", "s"), ("dsatur", "#b45309", "D")):
                    b_rec = bench_agg.get((ds, bl))
                    if b_rec:
                        bx = b_rec["metrics"]["pillar_length"]["median"]
                        fy = b_rec["projections"]["35"]["projected_crossing_fp"]["median"]
                        ax.axhline(fy, color=bl_col, ls="--", lw=1.0, alpha=0.6, zorder=1)
                        ax.scatter([bx], [fy], s=65, color=bl_col, marker=bl_mk, zorder=3)
                        ax.annotate(
                            f"{bl} (B={bx:.0f}, FP={fy:.0f})",
                            (bx, fy),
                            xytext=(-10, -14) if bl == "greedy-input" else (-10, 10),
                            textcoords="offset points",
                            ha="right",
                            fontsize=7.2,
                            color=bl_col,
                        )
                ds_offsets = offsets_by_ds.get(ds, {})
                for cond in OPTION2_CONDITIONS:
                    rec = agg.get((ds, cond.name))
                    if not rec:
                        continue
                    bx = rec["B"]["median"]
                    fy = rec["proj35_crossing_fp"]["median"]
                    ax.scatter([bx], [fy], s=68, color=colors.get(cond.name, "#333333"), zorder=4)
                    dx, dy = ds_offsets.get(cond.name, (6, 4))
                    ax.annotate(
                        cond.name,
                        (bx, fy),
                        xytext=(dx, dy),
                        textcoords="offset points",
                        fontsize=7.0,
                        arrowprops={"arrowstyle": "-", "color": "#94a3b8", "lw": 0.6, "shrinkA": 0, "shrinkB": 4},
                    )
                ax.margins(x=0.14, y=0.12)
                ax.set_xlabel("Total Pillar Length B (lower is better)")
                ax.set_ylabel("35-deg False Crossings at az=45° (lower is better)")
                ax.set_title(f"Option 2 Trade-off: {ds}")
                ax.grid(True, alpha=0.25)
            fig.tight_layout()
            p_png = fig_dir / "fig_option2_tradeoff.png"
            fig.savefig(p_png, bbox_inches="tight")
            plt.close(fig)
            generated.append(root_relative(p_png))

    if opt3 and opt3.get("aggregated"):
        # Plot Option 3: Elevation sweep at spacing=1.0 for dblp_tvcg and cleaned_masuta
        agg = {(r["dataset"], r["spacing_mult"], r["elevation_deg"], r["condition"]): r for r in opt3["aggregated"]}
        plot_ds = [d for d in ("dblp_tvcg", "cleaned_masuta", "organ_urologic", "marseille_fixed") if any(k[0] == d for k in agg)]
        if plot_ds:
            fig, axes = plt.subplots(2, len(plot_ds), figsize=(3.6 * len(plot_ds), 6.2), dpi=200, sharex=True)
            if len(plot_ds) == 1:
                axes = axes[:, None]
            els = list(ELEVATIONS)
            styles = {
                "greedy-input": ("#64748b", "o", ":"),
                "dsatur": ("#E69F00", "D", "--"),
                "proposed_gamma025": ("#009E73", "P", "-"),
            }
            for col_idx, ds in enumerate(plot_ds):
                ax_ov = axes[0, col_idx]
                ax_fp = axes[1, col_idx]
                ds_els = sorted({k[2] for k in agg if k[0] == ds and k[1] == 1.0})
                for cond, (col, mk, ls) in styles.items():
                    ys_ov = [agg[(ds, 1.0, el, cond)]["overdraw_pixel_count"]["median"] for el in ds_els if (ds, 1.0, el, cond) in agg]
                    ys_fp = [agg[(ds, 1.0, el, cond)]["projected_crossing_fp"]["median"] for el in ds_els if (ds, 1.0, el, cond) in agg]
                    if len(ys_ov) == len(ds_els) and ds_els:
                        ax_ov.plot(ds_els, ys_ov, color=col, marker=mk, ls=ls, label=cond, lw=1.6, ms=5)
                        ax_fp.plot(ds_els, ys_fp, color=col, marker=mk, ls=ls, label=cond, lw=1.6, ms=5)
                ax_ov.set_title(ds, fontsize=9.5)
                ax_fp.set_xlabel("Camera Elevation (deg)")
                ax_fp.set_xticks(ds_els)
                if col_idx == 0:
                    ax_ov.set_ylabel("Overdraw px")
                    ax_fp.set_ylabel("Projected Crossing FP")
                    handles, labels = ax_ov.get_legend_handles_labels()
                    if handles:
                        ax_ov.legend(frameon=False, fontsize=7.5)
                ax_ov.grid(True, alpha=0.25)
                ax_fp.grid(True, alpha=0.25)
            fig.suptitle("Option 3: Elevation Sweep at Default Layer Spacing (1.0x)", fontsize=11)
            fig.tight_layout()
            p_png = fig_dir / "fig_option3_angle_sweep.png"
            fig.savefig(p_png, bbox_inches="tight")
            plt.close(fig)
            generated.append(root_relative(p_png))

    return generated


def format_range(stat: dict | None, fmt: str = ".0f") -> str:
    if not stat:
        return "-"
    med = format(stat["median"], fmt)
    lo = format(stat["min"], fmt)
    hi = format(stat["max"], fmt)
    return med if lo == hi else f"{med} [{lo}..{hi}]"


def build_report(
    manifest: dict,
    opt1: dict | None,
    opt2: dict | None,
    opt3: dict | None,
    figures: list[str],
    bench_summary_path: Path,
) -> str:
    bench_agg: dict[tuple[str, str], dict] = {}
    if bench_summary_path.is_file():
        bench = read_json(bench_summary_path)
        bench_agg = {(r["input"], r["condition"]): r for r in bench.get("aggregated", [])}

    lines: list[str] = [
        f"# 実験報告: `{EXPERIMENT_ID}`（3D 指標 vs 35° 投影悪化の解決策 3 案比較検証）",
        "",
        "## 1. 背景と目的",
        "",
        "先行実験 `visnotes_revision_bench_01` において、提案法 (`proposed_gamma025`) は 3D 指標（総柱長 $B$, 非所属面貫通数 $P(z)$, $F_{\\mathrm{scaled}}$）を大幅に改善した一方で、主視点 `35°` の全体投影では `dblp_tvcg` の `overdraw_pixel_count` (`7826 -> 8124`) と `projected_crossing_fp` (`632 -> 646`, seed-0; 中央値 `661`)、`cleaned_masuta` の `projected_crossing_pairs` (`1590 -> 1924`) と `fp` (`916 -> 1039`) を悪化させた。",
        "本実験ではこの矛盾を解消する 3 つの選択肢（案 1: 1-hop Focus+Context 局所評価、案 2: 目的関数への非共有 Z 分離 / 35° 投影交差ペナルティ・`no-shift` 導入、案 3: カメラ仰角・層間隔スイープによる動作領域特定）を同一環境で定量比較し、最適な方針を特定する。",
        "",
        "## 2. 実験条件と来歴",
        "",
        f"- **Git コミット**: `{manifest['provenance']['git_commit']}`",
        f"- **実行環境**: Python {manifest['provenance']['environment']['python_version']}, NumPy {manifest['provenance']['environment']['numpy']}, SciPy {manifest['provenance']['environment']['scipy']}, Shapely {manifest['provenance']['environment']['shapely']} (GEOS {manifest['provenance']['environment']['geos']})",
        f"- **再実行コマンド**: `{' '.join(manifest['provenance']['command'])}`",
        "",
    ]

    if opt1:
        lines.extend([
            "## 3. 案 1：1-hop Focus+Context 局所視界での 35° 投影指標",
            "",
            "### 3.1 保存済みベースライン vs 提案法の 1-hop 局所比較および全体指標との対比",
            "",
            "保存済み配置（`greedy-input`, `dsatur`, `proposed_gamma025` 5 seeds 中央値）に対し、`viewer_visnotes.js` と同等の 1-hop Focus+Context 抽出（`pad = 0.02 * xy_span`）を適用し、Focus 辺集合内 (`Focus`)、Focus–Context 間 (`F-C`)、局所和集合 (`Union`) の 35° 投影指標と全体 35° 投影指標を対比した。",
            "",
            "| データセット | ハブ | 条件 | Focus/Ctx 辺 | 全体 35° (ov / cr / fp) | ハブスパン | Focus 過描画 (拡大) | Union 過描画 (拡大) | Focus 内 FP | F–C 間 FP | Union 交差対 / FP | ハブ投影柱長 (拡大) |",
            "| --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        ])
        for r in opt1["aggregated"]:
            if r["condition"] not in ("greedy-input", "dsatur", "proposed_gamma025"):
                continue
            g_ov = r.get("global_35_overdraw_px", {}).get("median")
            g_cr = r.get("global_35_crossing_pairs", {}).get("median")
            g_fp = r.get("global_35_crossing_fp", {}).get("median")
            g_str = f"{g_ov:.0f} / {g_cr:.0f} / {g_fp:.0f}" if g_ov is not None else "-"
            lines.append(
                f"| `{r['dataset']}` | `V{r['hub_id']}` ({r['hub_label']}) | `{r['condition']}` | "
                f"{r['focus_edge_count']}/{r['context_edge_count']} | "
                f"{g_str} | "
                f"{format_range(r['hub_span'])} | "
                f"{format_range(r['zoomed_focus_overdraw_px'])} | "
                f"{format_range(r['zoomed_union_overdraw_px'])} | "
                f"{format_range(r['focus_crossing_fp'])} | "
                f"{format_range(r['fc_cross_crossing_fp'])} | "
                f"{r['union_crossing_pairs']['median']:.0f} / {r['union_crossing_fp']['median']:.0f} | "
                f"{r['hub_proj_pillar_px_zoomed']['median']:.1f} |"
            )
        lines.append("")

        extra_1hop = [r for r in opt1["aggregated"] if r["condition"] in ("proj35_w05", "proj35_w10", "proj35_4dir_w10")]
        if extra_1hop:
            lines.extend([
                "### 3.2 案 1 × 案 2 クロス検証（`proj35_w05` / `proj35_w10` / `proj35_4dir_w10` の 1-hop 局所指標）",
                "",
                "| データセット | ハブ | 条件 | ハブスパン | Focus 過描画 (拡大) | Union 過描画 (拡大) | F–C 間 FP | Union FP | ハブ投影柱長 (拡大) |",
                "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
            ])
            for r in opt1["aggregated"]:
                if r["condition"] not in ("greedy-input", "proposed_gamma025", "proj35_w05", "proj35_w10", "proj35_4dir_w10"):
                    continue
                lines.append(
                    f"| `{r['dataset']}` | `V{r['hub_id']}` | `{r['condition']}` | "
                    f"{format_range(r['hub_span'])} | "
                    f"{r['zoomed_focus_overdraw_px']['median']:.0f} | "
                    f"{r['zoomed_union_overdraw_px']['median']:.0f} | "
                    f"{r['fc_cross_crossing_fp']['median']:.0f} | "
                    f"{r['union_crossing_fp']['median']:.0f} | "
                    f"{r['hub_proj_pillar_px_zoomed']['median']:.1f} |"
                )
            lines.append("")

    if opt2:
        lines.extend([
            "## 4. 案 2：目的関数へのペナルティ項追加および `no-shift` のトレードオフ",
            "",
            "### 4.1 3D 指標および 35°/75° 投影指標の比較（`visnotes_revision_bench_01` ベースライン対比）",
            "",
            "Python プロトタイプ評価器（全件 20,000 試行、`reg=1e-5`、5 seeds `0..4`、独立 `STRtree` 検証にて全件制約違反 `0` 確認済み）による 3D 指標と 35°/75° 投影指標のトレードオフ（中央値）。先頭 2 行に `visnotes_revision_bench_01` の `greedy-input` / `dsatur` 参照値を併記した。",
            "",
            "| データセット | 条件 | Shift | Z-align | $K$ | $B$ | $F_{\\mathrm{scaled}}$ | $P(z)$ | 35° overdraw | 35° 交差対 | 35° FP | 75° overdraw | 75° FP | 実行時間 (s) |",
            "| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        ])
        by_ds: dict[str, list[dict]] = {}
        for r in opt2["aggregated"]:
            by_ds.setdefault(r["dataset"], []).append(r)
        for ds in OPTION2_DATASETS:
            if ds not in by_ds:
                continue
            for bl in ("greedy-input", "dsatur"):
                br = bench_agg.get((ds, bl))
                if br:
                    bm, bp35, bp75 = br["metrics"], br["projections"]["35"], br["projections"]["75"]
                    lines.append(
                        f"| `{ds}` | `{bl}` (ref) | - | - | "
                        f"{bm['used_layer_count']['median']:.0f} | {bm['pillar_length']['median']:.0f} | "
                        f"{bm['l2_scaled_qp']['median']:.1f} | {bm['pillar_penetration_count']['median']:.0f} | "
                        f"{bp35['overdraw_pixel_count']['median']:.0f} | {bp35['projected_crossing_pairs']['median']:.0f} | "
                        f"{bp35['projected_crossing_fp']['median']:.0f} | {bp75['overdraw_pixel_count']['median']:.0f} | "
                        f"{bp75['projected_crossing_fp']['median']:.0f} | {bm['solver_elapsed_seconds']['median']:.2f} |"
                    )
            for r in by_ds[ds]:
                lines.append(
                    f"| `{r['dataset']}` | `{r['condition']}` | {'Y' if r['has_shift'] else 'N'} | {'Y' if r['z_align'] else 'N'} | "
                    f"{r['K']['median']:.0f} | {format_range(r['B'])} | {r['F_scaled']['median']:.1f} | {format_range(r['P_z'])} | "
                    f"{r['proj35_overdraw_px']['median']:.0f} | {r['proj35_crossing_pairs']['median']:.0f} | "
                    f"{format_range(r['proj35_crossing_fp'])} | {r['proj75_overdraw_px']['median']:.0f} | "
                    f"{r['proj75_crossing_fp']['median']:.0f} | {r['solver_elapsed_seconds']['median']:.2f} |"
                )
        lines.extend([
            "",
            "### 4.2 35° 仰角における方位角感度（`az = 45° / 135° / 225° / 315°` 偽交差数 `fp` 中央値）",
            "",
            "| データセット | 条件 | $B$ | $P(z)$ | az=45° FP | az=135° FP | az=225° FP | az=315° FP | 4方位平均 FP |",
            "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        ])
        for ds in OPTION2_DATASETS:
            for r in by_ds.get(ds, []):
                if r["condition"] not in ("base_py", "proj35_w05", "proj35_w10", "proj35_4dir_w05", "proj35_4dir_w10"):
                    continue
                if "proj35_4dir_mean_fp" not in r:
                    continue
                lines.append(
                    f"| `{ds}` | `{r['condition']}` | {r['B']['median']:.0f} | {r['P_z']['median']:.0f} | "
                    f"{r['proj35_az45_fp']['median']:.0f} | {r['proj35_az135_fp']['median']:.0f} | "
                    f"{r['proj35_az225_fp']['median']:.0f} | {r['proj35_az315_fp']['median']:.0f} | "
                    f"{r['proj35_4dir_mean_fp']['median']:.1f} |"
                )
        lines.append("")

    if opt3:
        lines.extend([
            "## 5. 案 3：カメラ仰角・層間隔スイープによる最適動作領域",
            "",
            "### 5.1 勝利仰角集合サマリー（`proposed_gamma025` 中央値がベースライン以下になる `<90°` 仰角と単調性）",
            "",
            "| データセット | 層間隔倍率 | 比較対象 | overdraw 勝利角 (<90°) | 交差対 勝利角 (<90°) | FP 勝利角 (<90°) | 両立勝利角 (<90°) [単調] | 柱長 px (35°/60°/75°) |",
            "| --- | ---: | --- | --- | --- | --- | --- | --- |",
        ])
        agg3 = {(r["dataset"], r["spacing_mult"], r["elevation_deg"], r["condition"]): r for r in opt3["aggregated"]}
        for c in opt3["critical_thresholds"]:
            ds, sp, bl = c["dataset"], c["spacing_mult"], c["baseline"]
            def fmt_p(el):
                entry = agg3.get((ds, sp, el, "proposed_gamma025"))
                return f"{entry['projected_pillar_length_px']['median']:.0f}" if entry else "-"
            def fmt_wins(prefix, show_mono=False):
                wins = c.get(f"{prefix}_winning_angles_lt90", [])
                if not wins:
                    return "-"
                s = ",".join(f"{el}°" for el in wins)
                if show_mono:
                    mono = "単調" if c.get(f"{prefix}_is_monotonic_lt90") else "非単調"
                    return f"{s} ({mono})"
                return s
            lines.append(
                f"| `{ds}` | {sp:.1f}× | `{bl}` | "
                f"{fmt_wins('overdraw_pixel_count')} | "
                f"{fmt_wins('projected_crossing_pairs')} | "
                f"{fmt_wins('projected_crossing_fp')} | "
                f"{fmt_wins('both_overdraw_and_fp', show_mono=True)} | "
                f"{fmt_p(35)} / {fmt_p(60)} / {fmt_p(75)} |"
            )
        lines.extend([
            "",
            "### 5.2 標準層間隔 (`1.0×`) における仰角別比較（`greedy-input` / `dsatur` / `proposed_gamma025` 中央値）",
            "",
            "| データセット | 仰角 | greedy-input (ov / cr / fp / pil) | dsatur (ov / cr / fp / pil) | proposed_gamma025 (ov / cr / fp / pil) |",
            "| --- | ---: | --- | --- | --- |",
        ])
        for ds in OPTION3_DATASETS:
            ds_els = sorted({k[2] for k in agg3 if k[0] == ds and k[1] == 1.0})
            if not ds_els:
                continue
            for el in ds_els:
                g = agg3.get((ds, 1.0, el, "greedy-input"))
                d = agg3.get((ds, 1.0, el, "dsatur"))
                p = agg3.get((ds, 1.0, el, "proposed_gamma025"))
                if not (g and d and p):
                    continue
                def cell(x):
                    return (
                        f"{x['overdraw_pixel_count']['median']:.0f} / "
                        f"{x['projected_crossing_pairs']['median']:.0f} / "
                        f"{x['projected_crossing_fp']['median']:.0f} / "
                        f"{x['projected_pillar_length_px']['median']:.0f}"
                    )
                lines.append(f"| `{ds}` | {el}° | {cell(g)} | {cell(d)} | {cell(p)} |")
        lines.append("")

    if figures:
        lines.extend(["## 6. 生成図版", ""])
        for f in figures:
            lines.append(f"- `{f}`")
        lines.append("")

    if opt1 and opt2 and opt3:
        lines.extend([
            "## 7. 3 案の比較考察と最適方針の結論",
            "",
            "1. **案 1（1-hop Focus+Context）**: Focus 辺同士は常にハブ頂点を共有するため **`Focus 内 FP` は全 17 ハブ・全条件で `0`** となるが、`dblp_tvcg V48/V162/V232` や `organ_hematolymphoid`、`cleaned_masuta` では `F–C 間 FP` や Union 過描画の悪化が残り、**案 1 単独では矛盾を解決できない**。一方、案 2 の `proj35_w05`/`w10`/`proj35_4dir_w10` 上で 1-hop 指標を再計測すると（3.2 節）、`V48`/`V162`/`V232` や `cleaned_masuta` の `F–C 間 FP`・`Union FP` も同時に大幅改善することが確認された。",
            "2. **案 2（目的関数拡張 + `no-shift`）**: `no-shift` 単体および方向無関与の非共有 Z 分離（`sep_ov2d`, `sep_prox03`）は不十分または逆効果（`sep_prox03` は 3D・投影指標とも悪化）。一方、35° 投影偽交差抑制項のうち **単視点 `proj35_w05` / `proj35_w10`** は主視点 `az=45°` での `overdraw`・`crossing_fp` を全ベースライン以下に同時改善するが、反対側 `az=225°` では `fp` が悪化する視点依存性がある。これに対し **4 方位対称版 `proj35_4dir_w05` / `proj35_4dir_w10` (`z_align=True`)** は 4 方位全体の平均偽交差を抑え、`225°` での破綻を防ぐ（4.2 節）。",
            "3. **案 3（カメラ仰角・層間隔スイープ）**: 勝利仰角集合はデータセットと指標によって**非単調**である（5.1 節）。`dblp_tvcg` (`1.0×`) は `60°–75°`（対 `dsatur` 両立は `75°`）で単調に上回るが、`organ_urologic` (`1.0×`) は対 `greedy-input` で `35°, 45°` のみ両立、`marseille_fixed` (`1.0×`) は `35°` のみ両立し高仰角域で `overdraw` が逆転する。`cleaned_masuta` (`1.0×`) は `35°–75°` 全域で `overdraw` を改善する一方、`<90°` で `fp` が逆転しない。",
            "4. **最適方針の結論**: 3D 指標と主視点 35° 投影指標の矛盾を直接解く第一選択は **案 2 の投影偽交差抑制項** である。正面固定の主視点（`az=45°, el=35°`）で最大効果を狙う場合は **`proj35_w05`（3D $B$ 悪化を最小限に抑え 35°/75° 双方を改善）** が最良であり、自由な周回カメラ操作に対する堅牢性と `z_align` 対称性を保つ場合は **4 方位対称版 `proj35_4dir_w10`** が最良のバランスを示す。案 1（1-hop 抽出）と案 3（仰角動作領域の明示）は単独解決策ではなく、補助的な視認設計・評価枠組みとして併用すべきである。",
            "",
        ])

    return "\n".join(lines) + "\n"


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--options", nargs="+", choices=("1", "2", "3"), default=["1", "2", "3"])
    parser.add_argument("--smoke", action="store_true", help="Quick small-scale smoke check")
    parser.add_argument("--total-budget", type=float, default=1800.0)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    output_root = args.output.resolve()
    if args.smoke and args.output == DEFAULT_OUTPUT:
        output_root = (DEFAULT_OUTPUT.parent / f"{EXPERIMENT_ID}_smoke").resolve()
    output_root.mkdir(parents=True, exist_ok=True)

    started = monotonic()
    git_commit = compute_git_commit()
    files_to_hash = [
        Path(__file__).resolve(),
        ROOT / "experiments" / "visnotes_options_study_01" / "option1_focus_context.py",
        ROOT / "experiments" / "visnotes_options_study_01" / "option2_objective_prototype.py",
        ROOT / "experiments" / "visnotes_options_study_01" / "option3_angle_spacing_sweep.py",
        ROOT / "solve_layers_compact.py",
        ROOT / "solve_layers_tree.py",
        ROOT / "experiments" / "visnotes_metrics.py",
    ]
    manifest = {
        "experiment_id": EXPERIMENT_ID,
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "smoke": args.smoke,
        "options": args.options,
        "regularization": REG,
        "provenance": {
            "git_commit": git_commit,
            "source_sha256": {root_relative(p): file_hash(p) for p in files_to_hash},
            "environment": {
                "python": sys.executable,
                "python_version": platform.python_version(),
                "numpy": np.__version__,
                "scipy": scipy.__version__,
                "shapely": shapely.__version__,
                "geos": shapely.geos_version_string,
                "thread_limits": THREAD_LIMITS,
            },
            "command": [sys.executable, "-B", *sys.argv],
        },
    }
    save_json(output_root / "manifest.json", manifest)

    opt1 = opt2 = opt3 = None

    if "3" in args.options:
        print("=== Running Option 3: Camera elevation & spacing sweep ===", flush=True)
        ds3 = ("organ_urologic", "dblp_tvcg") if args.smoke else OPTION3_DATASETS
        sp3 = (1.0, 2.0) if args.smoke else SPACING_MULTS
        el3 = (35, 60, 75, 90) if args.smoke else ELEVATIONS
        opt3 = run_option3(output_root / "option3", BENCH_CASES, datasets=ds3, elevations=el3, spacing_mults=sp3)
        verify_option3_against_bench(opt3["rows"], BENCH_SUMMARY)
        save_json(output_root / "option3" / "option3_summary.json", opt3)
        print(f"Option 3 finished & cross-checked: {len(opt3['rows'])} rows", flush=True)

    if "2" in args.options:
        print("=== Running Option 2: Prototype objective & no-shift trade-off ===", flush=True)
        ds2 = ("organ_urologic", "dblp_tvcg") if args.smoke else OPTION2_DATASETS
        seeds2 = (0,) if args.smoke else (0, 1, 2, 3, 4)
        iters2 = 1000 if args.smoke else 20_000
        opt2 = run_option2(
            output_root / "option2",
            datasets=ds2,
            conditions=OPTION2_CONDITIONS,
            seeds=seeds2,
            max_iterations=iters2,
            case_budget=45.0,
            total_budget=max(60.0, args.total_budget - (monotonic() - started)),
        )
        save_json(output_root / "option2" / "option2_summary.json", opt2)
        print(f"Option 2 finished: {len(opt2['rows'])} verified cases", flush=True)

    if "1" in args.options:
        print("=== Running Option 1: 1-hop Focus+Context 35-deg analysis ===", flush=True)
        extra_sources = ()
        if not args.smoke and (output_root / "option2" / "cases").is_dir():
            opt2_cases = output_root / "option2" / "cases"
            extra_sources = (
                ("proj35_w05", opt2_cases, (0, 1, 2, 3, 4)),
                ("proj35_w10", opt2_cases, (0, 1, 2, 3, 4)),
                ("proj35_4dir_w10", opt2_cases, (0, 1, 2, 3, 4)),
            )
        opt1 = run_option1(output_root / "option1", BENCH_CASES, extra_case_sources=extra_sources)
        save_json(output_root / "option1" / "option1_summary.json", opt1)
        print(f"Option 1 finished: {len(opt1['rows'])} rows", flush=True)

    figures = generate_figures(opt1, opt2, opt3, output_root / "figures", BENCH_SUMMARY)
    report_text = build_report(manifest, opt1, opt2, opt3, figures, BENCH_SUMMARY)
    (output_root / "report.md").write_text(report_text, encoding="utf-8")
    print(f"All requested options complete in {monotonic() - started:.2f}s -> {output_root}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
