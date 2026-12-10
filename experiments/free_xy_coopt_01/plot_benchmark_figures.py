#!/usr/bin/env python3
"""Generate publication-quality PDF and PNG figures from Phase 3 benchmark results.

Reads:
  - `results/experiments/free_xy_coopt_01/benchmark/benchmark_summary.json`
  - Optional reference outputs from `pilot_v2/` and `sequential/sequential_summary.json`

Outputs (PDF + PNG at 300 DPI) into `results/experiments/free_xy_coopt_01/benchmark/figures/`:
  1. `fig_main_comparison.{pdf,png}`: K, B, unified 4-Dir FP (core/span), and FI across public & dense datasets
  2. `fig_pareto_mu_sweep.{pdf,png}`: Mode A mu-sweep Pareto tradeoff (k-NN(5) preservation vs 2.5D quality)
  3. `fig_ablation_and_scaling.{pdf,png}`: 5-ablation component contributions & synthetic scaling runtime curves
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

DEFAULT_SUMMARY = ROOT / "results" / "experiments" / "free_xy_coopt_01" / "benchmark" / "benchmark_summary.json"
DEFAULT_PILOT_DIR = ROOT / "results" / "experiments" / "free_xy_coopt_01" / "pilot_v2"
DEFAULT_SEQ_SUMMARY = ROOT / "results" / "experiments" / "free_xy_coopt_01" / "sequential" / "sequential_summary.json"
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / "free_xy_coopt_01" / "benchmark" / "figures"

DATASET_SHORT = {
    "dblp_tpami": "TPAMI",
    "dblp_tor_2020": "ToR-20",
    "dblp_tvcg": "TVCG",
    "dblp_thms_2023": "THMS-23",
    "dblp_tpami_2020": "TPAMI-20",
    "marseille_fixed": "Marseille",
    "cleaned_masuta_separated": "Masuta",
    "organ_hematolymphoid": "Organ-Hem",
    "organ_urologic": "Organ-Uro",
    "organ_gynecologic": "Organ-Gyn",
}

METHOD_STYLES = {
    "B1_sfdp_greedy": {"label": "B1 sfdp+Greedy", "color": "#8C8C8C", "hatch": "//"},
    "B2_published": {"label": "B2 Published", "color": "#56B4E9", "hatch": ""},
    "B2_scratch_scalable": {"label": "B2 Scratch-Scalable", "color": "#E69F00", "hatch": ".."},
    "B2_scratch_paper": {"label": "B2 Scratch-Paper", "color": "#F0E442", "hatch": "xx"},
    "B3_L0_c2": {"label": "B3 L0-C2", "color": "#CC79A7", "hatch": ""},
    "B3_L1_mono": {"label": "B3 L1-Mono", "color": "#999933", "hatch": ""},
    "CoOpt_v2_ModeA_mid": {"label": "Co-Opt v2 Mode A (mid)", "color": "#009E73", "hatch": ""},
    "CoOpt_v2_ModeA_low": {"label": "Co-Opt v2 Mode A (low)", "color": "#44AA99", "hatch": ""},
    "CoOpt_v2_ModeB": {"label": "Co-Opt v2 Mode B", "color": "#D55E00", "hatch": ""},
}


def _setup_rcparams() -> None:
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.0,
        "figure.titlesize": 12.0,
        "figure.titleweight": "bold",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linestyle": "--",
    })


def _save_fig(fig: plt.Figure, out_dir: Path, stem: str) -> list[Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    paths: list[Path] = []
    for ext in ("pdf", "png"):
        p = out_dir / f"{stem}.{ext}"
        kwargs = {"bbox_inches": "tight", "pad_inches": 0.08}
        if ext == "png":
            kwargs["dpi"] = 300
        fig.savefig(p, **kwargs)
        paths.append(p)
    plt.close(fig)
    return paths


def _load_pilot_and_seq_refs(pilot_dir: Path | None, seq_summary_path: Path | None) -> dict:
    refs: dict[str, dict] = {"pilot_v2": [], "sequential": []}
    if pilot_dir is not None and pilot_dir.is_dir():
        for rep in sorted(pilot_dir.glob("*/*/report.json")):
            try:
                data = json.loads(rep.read_text(encoding="utf-8-sig"))
                ds = data.get("dataset") or rep.parents[1].name
                lvl = data.get("level_id") or rep.parent.name
                m3 = data.get("metrics_3d", {})
                m2 = data.get("metrics_2d", {})
                mm = data.get("mental_map_vs_raw") or data.get("mental_map_vs_input") or {}
                refs["pilot_v2"].append({
                    "dataset": ds,
                    "level_id": lvl,
                    "mu": (data.get("settings") or {}).get("mu"),
                    "K": m3.get("K"),
                    "B": m3.get("B_pillar_length"),
                    "FP4_core": m3.get("proj4_core_q5_95_mean_fp") or m3.get("proj35_4dir_mean_fp"),
                    "FI": m2.get("false_inclusion_covers"),
                    "knn5": mm.get("knn_preservation_k5"),
                })
            except Exception:
                pass
    if seq_summary_path is not None and seq_summary_path.is_file():
        try:
            seq = json.loads(seq_summary_path.read_text(encoding="utf-8-sig"))
            for c in seq.get("cases", []):
                if c.get("status") == "ok" and "evaluation" in c:
                    ev = c["evaluation"]
                    refs["sequential"].append({
                        "dataset": c["dataset"],
                        "method_id": c["method_id"],
                        "K": ev["metrics_3d"]["K"],
                        "B": ev["metrics_3d"]["B"],
                        "FP4_core": ev["metrics_3d"]["proj4_core_q5_95_mean_fp"],
                        "FI": ev["metrics_2d_shape"]["false_inclusion_covers"],
                    })
        except Exception:
            pass
    return refs


def _aggregate_ok_rows(flat_rows: list[dict]) -> dict[tuple[str, str], dict]:
    """Aggregate multiple seeds per `(dataset, method_id)` using median for numeric metrics."""
    grouped: dict[tuple[str, str], list[dict]] = {}
    for r in flat_rows:
        grouped.setdefault((r["dataset"], r["method_id"]), []).append(r)

    agg: dict[tuple[str, str], dict] = {}
    num_keys = (
        "total_s", "solve_s", "xy_stage_s", "z_stage_s",
        "K", "B", "P_inclusive", "overlaps_total", "overlaps_0_shared",
        "combined_topo_lower_bound", "proj4_span_mean_fp",
        "proj4_median_edge_mean_fp", "proj4_core_q5_95_mean_fp",
        "regularity_mean", "false_inclusion_covers", "knn5_preservation", "mean_disp_norm",
    )
    for key, rows in grouped.items():
        ok_rows = [r for r in rows if r.get("status") == "ok"]
        if not ok_rows:
            agg[key] = {**rows[0], "status": rows[0].get("status", "failed")}
            continue
        rep = dict(ok_rows[0])
        for k in num_keys:
            vals = [float(r[k]) for r in ok_rows if r.get(k) is not None]
            if vals:
                rep[k] = float(np.median(vals))
                rep[f"{k}_iqr"] = float(np.percentile(vals, 75) - np.percentile(vals, 25)) if len(vals) > 1 else 0.0
        agg[key] = rep
    return agg


def plot_main_comparison(agg: dict[tuple[str, str], dict], out_dir: Path) -> list[Path]:
    preferred_datasets = [
        "dblp_tpami", "dblp_tor_2020", "dblp_tvcg", "dblp_thms_2023", "dblp_tpami_2020",
        "marseille_fixed", "cleaned_masuta_separated",
    ]
    present = [ds for ds in preferred_datasets if any(d == ds for (d, _) in agg)]
    if not present:
        present = sorted({d for (d, _) in agg if not d.startswith("synth_")})[:7]

    methods_order = [
        "B1_sfdp_greedy",
        "B2_published",
        "B2_scratch_scalable",
        "B3_L0_c2",
        "B3_L1_mono",
        "CoOpt_v2_ModeA_mid",
        "CoOpt_v2_ModeB",
    ]
    methods = [m for m in methods_order if any(mm == m and d in present for (d, mm) in agg)]
    if not methods:
        methods = sorted({m for (d, m) in agg if d in present and not m.startswith("ablation_")})[:7]

    fig, axes = plt.subplots(2, 2, figsize=(15.0, 9.0), sharex=True)
    panels = [
        (axes[0, 0], "K", r"Layer Count $K$ (lower is better)", False, "a"),
        (axes[0, 1], "B", r"Total Pillar Length $B$ (log scale)", True, "b"),
        (axes[1, 0], "proj4_core_q5_95_mean_fp", r"Unified 4-Dir FP ($\mathrm{core}_{5\text{--}95}$, log)", True, "c"),
        (axes[1, 1], "false_inclusion_covers", r"False Inclusions $FI_{\mathrm{cov}}$ (symlog)", "symlog", "d"),
    ]

    x = np.arange(len(present), dtype=float)
    n_m = max(1, len(methods))
    width = min(0.82 / n_m, 0.14)

    for ax, metric_key, title, log_mode, pid in panels:
        for idx_m, m_id in enumerate(methods):
            st = METHOD_STYLES.get(m_id, {"label": m_id, "color": f"C{idx_m}", "hatch": ""})
            offset = (idx_m - 0.5 * (n_m - 1)) * width
            vals = []
            xs = []
            to_xs = []
            for idx_d, ds in enumerate(present):
                row = agg.get((ds, m_id))
                if row and row.get("status") == "ok" and row.get(metric_key) is not None:
                    v = float(row[metric_key])
                    if log_mode is True and v <= 0:
                        v = 0.5
                    vals.append(v)
                    xs.append(x[idx_d] + offset)
                elif row and row.get("status") in ("timeout", "failed"):
                    to_xs.append(x[idx_d] + offset)

            if xs:
                ax.bar(
                    xs, vals, width=width * 0.92,
                    label=st["label"] if pid == "a" else None,
                    color=st["color"], edgecolor="#222222", linewidth=0.5,
                    hatch=st["hatch"], alpha=0.92,
                )
            for tx in to_xs:
                ax.text(tx, 1.0, "T/O", rotation=90, ha="center", va="bottom", fontsize=6.5, color="#882222")

        if metric_key == "K":
            # Plot topological lower bound markers
            lbs = []
            for ds in present:
                cand_lbs = [
                    float(agg[(ds, m)]["combined_topo_lower_bound"])
                    for m in methods
                    if (ds, m) in agg and agg[(ds, m)].get("combined_topo_lower_bound") is not None
                ]
                lbs.append(max(cand_lbs) if cand_lbs else np.nan)
            valid_lb = [(xi, yi) for xi, yi in zip(x, lbs) if not math.isnan(yi)]
            if valid_lb:
                ax.scatter(
                    [p[0] for p in valid_lb], [p[1] for p in valid_lb],
                    marker="_", s=260, linewidths=2.2, color="#111111", zorder=5,
                    label=r"Topo LB $\omega_{\mathrm{topo}}$",
                )

        if log_mode is True:
            ax.set_yscale("log")
        elif log_mode == "symlog":
            ax.set_yscale("symlog", linthresh=5.0)
            ax.set_ylim(bottom=0.0)
        ax.set_title(f"({pid}) {title}")
        ax.set_xticks(x)
        ax.set_xticklabels([DATASET_SHORT.get(d, d) for d in present], rotation=18, ha="right")

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=min(len(labels), 4), frameon=True, bbox_to_anchor=(0.5, 0.995))
    fig.suptitle("Main Benchmark Comparison Across Public & High-Density Polygon Hypergraphs", y=1.04)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    return _save_fig(fig, out_dir, "fig_main_comparison")


def plot_pareto_mu_sweep(
    agg: dict[tuple[str, str], dict],
    refs: dict,
    out_dir: Path,
) -> list[Path]:
    target_ds = ["marseille_fixed", "dblp_tvcg", "dblp_tpami"]
    present = [ds for ds in target_ds if any(d == ds for (d, _) in agg)]
    if not present:
        present = sorted({d for (d, m) in agg if m.startswith("CoOpt_v2_")})[:3]
    if not present:
        present = sorted({d for (d, _) in agg})[:1]

    mu_order = [
        ("CoOpt_v2_ModeA_high", 16.0, "μ=16"),
        ("CoOpt_v2_ModeA_mu6", 6.0, "μ=6"),
        ("CoOpt_v2_ModeA_mid", 2.5, "μ=2.5"),
        ("CoOpt_v2_ModeA_mu1", 1.0, "μ=1"),
        ("CoOpt_v2_ModeA_low", 0.25, "μ=0.25"),
        ("CoOpt_v2_ModeA_mu005", 0.05, "μ=0.05"),
        ("CoOpt_v2_ModeB", 0.0, "Mode B"),
    ]
    ref_methods = [
        ("B2_published", "B2 Published", "s", "#56B4E9"),
        ("B3_L1_mono", "B3 L1-Mono", "^", "#999933"),
        ("B3_L0_c2", "B3 L0-C2", "D", "#CC79A7"),
    ]

    ncols = len(present)
    fig, axes = plt.subplots(2, ncols, figsize=(4.8 * ncols + 0.8, 7.6), sharex="col", squeeze=False)

    for col, ds in enumerate(present):
        ax_fp = axes[0, col]
        ax_k = axes[1, col]

        pts_knn, pts_fp, pts_k, pts_lbl = [], [], [], []
        for m_id, _mu, lbl in mu_order:
            row = agg.get((ds, m_id))
            if row and row.get("status") == "ok" and row.get("knn5_preservation") is not None:
                pts_knn.append(float(row["knn5_preservation"]))
                pts_fp.append(float(row["proj4_core_q5_95_mean_fp"]))
                pts_k.append(float(row["K"]))
                pts_lbl.append(lbl)

        if pts_knn:
            ax_fp.plot(pts_knn[:-1] if len(pts_knn) > 1 else pts_knn,
                       pts_fp[:-1] if len(pts_fp) > 1 else pts_fp,
                       "-o", color="#009E73", lw=2.0, ms=6, label="Mode A μ-sweep" if col == 0 else None)
            ax_k.plot(pts_knn[:-1] if len(pts_knn) > 1 else pts_knn,
                      pts_k[:-1] if len(pts_k) > 1 else pts_k,
                      "-o", color="#009E73", lw=2.0, ms=6)
            if pts_lbl[-1] == "Mode B":
                ax_fp.scatter([pts_knn[-1]], [pts_fp[-1]], marker="*", s=160, color="#D55E00", zorder=6,
                              label="Mode B (μ=0, free)" if col == 0 else None)
                ax_k.scatter([pts_knn[-1]], [pts_k[-1]], marker="*", s=160, color="#D55E00", zorder=6)

            for xk, yf, yk, lb in zip(pts_knn, pts_fp, pts_k, pts_lbl):
                ax_fp.annotate(lb, (xk, yf), textcoords="offset points", xytext=(4, 4), fontsize=7.2)
                ax_k.annotate(lb, (xk, yk), textcoords="offset points", xytext=(4, 4), fontsize=7.2)

        for m_id, m_lbl, mk, col_c in ref_methods:
            row = agg.get((ds, m_id))
            if row and row.get("status") == "ok" and row.get("knn5_preservation") is not None:
                xk = float(row["knn5_preservation"])
                ax_fp.scatter([xk], [float(row["proj4_core_q5_95_mean_fp"])], marker=mk, s=55, color=col_c,
                              edgecolor="#222222", linewidth=0.6, zorder=5, label=m_lbl if col == 0 else None)
                ax_k.scatter([xk], [float(row["K"])], marker=mk, s=55, color=col_c,
                             edgecolor="#222222", linewidth=0.6, zorder=5)

        # Optional pilot_v2 overlay
        pilot_pts = [p for p in refs.get("pilot_v2", []) if p.get("dataset") == ds and p.get("knn5") is not None]
        if pilot_pts:
            ax_fp.scatter([p["knn5"] for p in pilot_pts], [p["FP4_core"] for p in pilot_pts],
                          marker="x", s=45, color="#555555", alpha=0.65, label="pilot_v2 ref" if col == 0 else None)

        ax_fp.set_title(DATASET_SHORT.get(ds, ds))
        if col == 0:
            ax_fp.set_ylabel(r"4-Dir FP ($\mathrm{core}_{5\text{--}95}$) (lower=better)")
            ax_k.set_ylabel("Layer Count $K$ (lower=better)")
        ax_k.set_xlabel("Mental-Map Preservation $k$-NN(5) (higher=better)")
        ax_fp.set_xlim(-0.02, 1.06)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels, loc="upper center", ncol=min(len(labels), 6), frameon=True, bbox_to_anchor=(0.5, 0.995))
    fig.suptitle("Mode A / Mode B Mental-Map Preservation vs. 2.5D Quality Pareto Frontier", y=1.04)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.93])
    return _save_fig(fig, out_dir, "fig_pareto_mu_sweep")


def plot_ablation_and_scaling(agg: dict[tuple[str, str], dict], out_dir: Path) -> list[Path]:
    abl_methods = [
        ("CoOpt_v2_ModeB", "Full Co-Opt v2"),
        ("ablation_no_multilevel", "w/o Multilevel"),
        ("ablation_no_selective_0sh", "w/o Selective 0-sh"),
        ("ablation_no_4dir_xy", "w/o 4-Dir XY"),
        ("ablation_no_fi_barrier", "w/o FI Barrier"),
        ("ablation_no_z_warmstart", "w/o Z Warmstart"),
    ]
    abl_ds = [d for d in ("marseille_fixed", "dblp_tvcg") if any((d, m) in agg for m, _ in abl_methods if m != "CoOpt_v2_ModeB")]
    if not abl_ds:
        abl_ds = sorted({d for (d, m) in agg if m.startswith("ablation_")})[:2]

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.2))

    # Panel (a) & (b): Ablations (relative change vs Full Co-Opt v2 or raw values)
    for idx_panel, ds_slot in enumerate((0, 1)):
        ax = axes[idx_panel]
        if ds_slot < len(abl_ds):
            ds = abl_ds[ds_slot]
            present_abl = [(m, lbl) for m, lbl in abl_methods if (ds, m) in agg and agg[(ds, m)].get("status") == "ok"]
            if present_abl:
                base_row = agg.get((ds, "CoOpt_v2_ModeB"))
                y = np.arange(len(present_abl), dtype=float)
                h = 0.26
                metrics = [
                    ("overlaps_0_shared", "0-Shared Ov", "#D55E00"),
                    ("proj4_core_q5_95_mean_fp", "4-Dir FP", "#0072B2"),
                    ("false_inclusion_covers", "FI (Cov)", "#009E73"),
                ]
                for idx_k, (mk, mlbl, mcol) in enumerate(metrics):
                    base_val = float(base_row[mk]) if (base_row and base_row.get(mk) is not None) else 1.0
                    denom = max(base_val, 1.0)
                    ratios = [float(agg[(ds, m)][mk]) / denom for m, _ in present_abl]
                    ax.barh(y + (idx_k - 1.0) * h, ratios, height=h * 0.92, color=mcol,
                            label=mlbl if idx_panel == 0 else None, alpha=0.9)
                ax.axvline(1.0, color="#222222", ls="--", lw=1.0)
                ax.set_yticks(y)
                ax.set_yticklabels([lbl for _, lbl in present_abl])
                ax.invert_yaxis()
                ax.set_xlabel("Relative Metric vs. Full Co-Opt v2 (1.0 = Full)")
                ax.set_title(f"({'ab'[idx_panel]}) Ablation on {DATASET_SHORT.get(ds, ds)}")
                if idx_panel == 0:
                    ax.legend(loc="lower right", frameon=True)
                continue
        ax.set_visible(False)

    # Panel (c): Synthetic scaling runtime curve
    ax_s = axes[2]
    synth_sizes = []
    for ds in sorted({d for (d, _) in agg if d.startswith("synth_e")}, key=lambda s: int(s.removeprefix("synth_e"))):
        synth_sizes.append((int(ds.removeprefix("synth_e")), ds))

    scale_methods = [
        ("B1_sfdp_greedy", "B1 sfdp+Greedy", "^", "#8C8C8C"),
        ("B2_published", "B2 Published", "s", "#56B4E9"),
        ("B2_scratch_scalable", "B2 Scratch-Scalable", "d", "#E69F00"),
        ("CoOpt_v2_ModeA_mid", "Co-Opt v2 Mode A (solve_s)", "o", "#009E73"),
        ("CoOpt_v2_ModeB", "Co-Opt v2 Mode B (solve_s)", "*", "#D55E00"),
    ]
    for m_id, lbl, mk, col in scale_methods:
        xs_e, ys_t = [], []
        for e_cnt, ds in synth_sizes:
            row = agg.get((ds, m_id))
            if row and row.get("status") == "ok":
                t_val = row.get("solve_s")
                if t_val is None:
                    xy_t = float(row.get("xy_stage_s") or 0.0)
                    z_t = float(row.get("z_stage_s") or 0.0)
                    t_val = xy_t + z_t if (xy_t + z_t) > 0 else float(row.get("total_s") or 0.0)
                xs_e.append(e_cnt)
                ys_t.append(float(t_val))
        if xs_e:
            ax_s.plot(xs_e, ys_t, marker=mk, lw=2.0, ms=7 if mk == "*" else 5.5, color=col, label=lbl)

    ax_s.set_title("(c) Synthetic Scaling Pure Solve Time (solve_s)")
    ax_s.set_xlabel("Hyperedges $E$")
    ax_s.set_ylabel("Pure Solve Time (solve_s, s)")
    if len(synth_sizes) >= 2:
        ax_s.set_xscale("log", base=2)
        ax_s.set_xticks([e for e, _ in synth_sizes])
        ax_s.set_xticklabels([str(e) for e, _ in synth_sizes])
    ax_s.legend(loc="upper left", frameon=True)

    fig.suptitle("Ablation Analysis & Synthetic Scaling Performance", y=1.02)
    fig.tight_layout()
    return _save_fig(fig, out_dir, "fig_ablation_and_scaling")


def generate_all_figures(
    summary_path: Path = DEFAULT_SUMMARY,
    *,
    pilot_dir: Path | None = DEFAULT_PILOT_DIR,
    seq_summary_path: Path | None = DEFAULT_SEQ_SUMMARY,
    out_dir: Path = DEFAULT_OUT_DIR,
) -> list[Path]:
    _setup_rcparams()
    summary = json.loads(summary_path.read_text(encoding="utf-8-sig"))
    agg = _aggregate_ok_rows(summary.get("flat_rows", []))
    refs = _load_pilot_and_seq_refs(pilot_dir, seq_summary_path)

    generated: list[Path] = []
    generated.extend(plot_main_comparison(agg, out_dir))
    generated.extend(plot_pareto_mu_sweep(agg, refs, out_dir))
    generated.extend(plot_ablation_and_scaling(agg, out_dir))
    return generated


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--summary",
        "--input",
        dest="summary",
        type=Path,
        default=DEFAULT_SUMMARY,
        help="Path to benchmark_summary.json (aliases: --summary, --input).",
    )
    p.add_argument("--pilot-dir", type=Path, default=DEFAULT_PILOT_DIR)
    p.add_argument("--seq-summary", type=Path, default=DEFAULT_SEQ_SUMMARY)
    p.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUT_DIR,
        help="Directory to write generated PDF/PNG figures.",
    )
    args = p.parse_args(argv)

    paths = generate_all_figures(
        args.summary,
        pilot_dir=args.pilot_dir,
        seq_summary_path=args.seq_summary,
        out_dir=args.output_dir,
    )
    for path in paths:
        print(f"Generated: {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
