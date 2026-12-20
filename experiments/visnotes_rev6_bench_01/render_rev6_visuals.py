#!/usr/bin/env python3
"""VGTC native-size Phase 6B visual comparison renderer (Rev. 6).

Generates publication-grade vector PDFs and 300 dpi PNGs at exact IEEE PacificVis
VGTC print widths (7.00 in double-column / 3.33 in single-column) strictly from
saved verified JSON layouts and CSV summaries (ZERO re-optimization, ZERO writes
to upstream experiment directories or raw data).

Compatible with both:
  - `results/experiments/visnotes_rev6_bench_01/` (multi-seed, 6-method schema)
  - `results/experiments/visnotes_selective_oblique_pilot_01/` (read-only dry-run)

Outputs (written to `--out-dir`):
  1. teaser-vertical-to-oblique-unfolding.{pdf,png}   (7.00 x 2.35 in)
  2. method-two-stage-oblique-pipeline.{pdf,png}      (7.00 x 2.15 in)
  3. visual-comparison-inset-and-slice.{pdf,png}      (7.00 x 4.20 in)
  4. anti-cobweb-and-pareto.{pdf,png}                 (7.00 x 2.55 in)
  5. ablation-delta-and-metrics.{pdf,png}             (7.00 x 2.25 in)
  6. ablation-delta-singlecol.{pdf,png}               (3.33 x 2.80 in)
  7. rev6-all4-3stage.{pdf,png}                       (7.00 x 5.30 in)
  8. rev6-all4-cobweb-fixedframe.{pdf,png}            (7.00 x 4.30 in)
  9. rev6-metrics-lollipop.{pdf,png}                  (7.00 x 2.35 in)
 10. rev6-cvd-check.{pdf,png}                         (7.00 x 1.95 in)
 11. rev6_render_audit.json                           (whitespace / CVD / seed audit)
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import statistics
import sys
from typing import Any

import matplotlib

matplotlib.use("Agg")
from matplotlib.colors import to_rgba
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch, Patch, Polygon as MplPolygon, Rectangle
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_rev6_bench_01.rev6_render_core import (
    ANATOMY_POLY_COLORS,
    BG_WHITE,
    COL_ANCHORED,
    COL_CONV,
    COL_FIXED_XY,
    COL_OOB_WARN,
    COL_STAGE1,
    COL_STAGE2,
    COL_UNCONSTR,
    GRID_LIGHT,
    GRID_MID,
    INK,
    OBLIQUE_BLUE_HIGH,
    OBLIQUE_BLUE_LOW,
    POLY_LAYER_CMAP,
    POLY_LAYER_STOPS,
    SLAB_EDGE,
    SLAB_FILL,
    TEXT_MUTED,
    TEXT_SUBTLE,
    VERTICAL_SLATE,
    VGTC_COL_WIDTH_IN,
    VGTC_FULL_WIDTH_IN,
    center_inset_box_on_vertex,
    compute_tight_25d_limits,
    compute_tight_projected_limits,
    draw_panel_connector_arrow,
    extract_layer_clean_rings,
    find_active_xy_bbox,
    find_densest_inset_box,
    find_densest_window,
    get_layer_heights,
    measure_panel_dead_whitespace_ratio,
    min_cvd_rgb_distance,
    pick_best_t2_hub_vertex,
    project_unit_pts,
    render_25d_panel_v6,
    render_topdown_mono_panel,
    save_pdf_and_png,
    setup_vgtc_rcparams,
    simulate_cvd_hex,
)
from experiments.visnotes_visibility import extract_layers


# ---------------------------------------------------------------------------
# Flexible Data Loader (supports Rev. 6 & Phase 5B pilot schemas read-only)
# ---------------------------------------------------------------------------
DATASET_LABELS: dict[str, str] = {
    "marseille_fixed": "Marseilles '13",
    "dblp_tvcg": "TVCG '15–'17",
    "dblp_tpami_2020": "TPAMI '13–'20",
    "vispubdata_2010_2021_lcc": "Vispub. LCC",
    "dblp_tpami": "TPAMI '13–'15",
    "dblp_tor_2020": "TOR '13–'20",
    "dblp_thms_2023": "THMS+ '13–'23",
    "dblp_tvcg_2020_primal": "TVCG '13–'20",
}

CORE4 = [
    "marseille_fixed",
    "dblp_tvcg",
    "dblp_tpami_2020",
    "vispubdata_2010_2021_lcc",
]

METHOD_DISPLAY: dict[str, tuple[str, str, str]] = {
    # key -> (short label, color, marker)
    "conventional_25d": ("Conv. 2.5D", COL_CONV, "s"),
    "proposed_fixedxy": ("Fixed-XY", COL_FIXED_XY, "P"),
    "proposed_fixed_xy": ("Fixed-XY", COL_FIXED_XY, "P"),
    "proposed_anchored_025": ("Anchored", COL_ANCHORED, "X"),
    "proposed_anchored_25d": ("Anchored", COL_ANCHORED, "X"),
    "proposed_vertical": ("Stage 1 Vert.", COL_STAGE1, "^"),
    "proposed_selective_oblique": ("Selective Obl.", COL_STAGE2, "o"),
    "unconstrained_oblique": ("Unconstrained", COL_UNCONSTR, "D"),
}


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8-sig"))


def _read_csv_if_exists(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def _row_float(row: dict[str, Any], *keys: str, default: float = float("nan")) -> float:
    for k in keys:
        if k in row and row[k] not in (None, ""):
            try:
                return float(row[k])
            except (TypeError, ValueError):
                pass
    return default


class ExperimentBundle:
    """Read-only adapter over Rev. 6 or Phase 5B experiment output directories."""

    def __init__(self, exp_dir: Path) -> None:
        self.exp_dir = exp_dir
        self.main_rows: list[dict[str, str]] = (
            _read_csv_if_exists(exp_dir / "main_summary_agg.csv")
            or _read_csv_if_exists(exp_dir / "rev6_6method_summary.csv")
            or _read_csv_if_exists(exp_dir / "pilot_4method_summary.csv")
        )
        if not self.main_rows:
            raise FileNotFoundError(f"No main summary CSV found in {exp_dir}")

        self.main_map: dict[tuple[str, str], dict[str, str]] = {}
        for row in self.main_rows:
            mkey = row.get("method") or row.get("variant_key") or ""
            self.main_map[(row["dataset"], mkey)] = row

        self.abl_rows: list[dict[str, str]] = (
            _read_csv_if_exists(exp_dir / "ablation_stage2.csv")
            or _read_csv_if_exists(exp_dir / "ablation_summary_agg.csv")
        )
        self.abl_map: dict[tuple[str, str], dict[str, str]] = {}
        for row in self.abl_rows:
            akey = row.get("ablation_key") or row.get("variant_key") or ""
            self.abl_map[(row["dataset"], akey)] = row

        self.par_rows: list[dict[str, str]] = (
            _read_csv_if_exists(exp_dir / "pareto_alpha_cap.csv")
            or _read_csv_if_exists(exp_dir / "pareto_summary_agg.csv")
        )
        self.par_map: dict[tuple[str, float], dict[str, str]] = {}
        for row in self.par_rows:
            self.par_map[(row["dataset"], float(row["alpha_cap_deg"]))] = row

        # Optional per-run CSV for individual seed points & objective median-seed selection
        self.per_run_rows: list[dict[str, str]] = (
            _read_csv_if_exists(exp_dir / "runs_per_seed.csv")
            or _read_csv_if_exists(exp_dir / "rev6_per_run.csv")
            or _read_csv_if_exists(exp_dir / "summary_per_run.csv")
        )
        self.seed_runs_main: dict[tuple[str, str], list[dict[str, str]]] = {}
        self.seed_runs_abl: dict[tuple[str, str], list[dict[str, str]]] = {}
        self.seed_runs_par: dict[tuple[str, float], list[dict[str, str]]] = {}
        for r in self.per_run_rows:
            blk = r.get("block", "main")
            ds = r.get("dataset", "")
            vk = r.get("variant_key") or r.get("method") or ""
            if blk == "main":
                self.seed_runs_main.setdefault((ds, vk), []).append(r)
            elif blk == "ablation":
                self.seed_runs_abl.setdefault((ds, vk), []).append(r)
            elif blk == "pareto":
                self.seed_runs_par.setdefault((ds, float(r.get("alpha_cap_deg", 0.0))), []).append(r)

        # Also inspect runs/ JSON directly if per-run CSV is absent
        self.run_json_index: dict[tuple[str, str, str], list[dict[str, Any]]] = {}
        runs_dir = exp_dir / "runs"
        if not self.per_run_rows and runs_dir.is_dir():
            for ds_dir in sorted(runs_dir.iterdir()):
                if not ds_dir.is_dir():
                    continue
                for jf in sorted(ds_dir.glob("*.json")):
                    try:
                        rec = load_json(jf)
                    except Exception:
                        continue
                    blk = str(rec.get("block", "main"))
                    ds = str(rec.get("dataset", ds_dir.name))
                    vk = str(rec.get("variant_key", ""))
                    self.run_json_index.setdefault((blk, ds, vk), []).append(rec)

    def pick_rep_seed(self, dataset: str, method: str = "proposed_selective_oblique") -> int:
        """Objectively pick the seed closest to the median MVAR (per §3.1.4)."""
        recs: list[tuple[int, float]] = []
        if (dataset, method) in self.seed_runs_main:
            for r in self.seed_runs_main[(dataset, method)]:
                try:
                    recs.append((int(r["seed"]), _row_float(r, "mvar")))
                except Exception:
                    pass
        elif ("main", dataset, method) in self.run_json_index:
            for rec in self.run_json_index[("main", dataset, method)]:
                m = rec.get("metrics", {})
                if "mvar" in m:
                    recs.append((int(rec.get("seed", 0)), float(m["mvar"])))
        if not recs:
            return 0
        med = statistics.median([v for _, v in recs])
        recs.sort(key=lambda pair: (abs(pair[1] - med), pair[0]))
        return recs[0][0]

    def load_layout(self, dataset: str, method: str, seed: int | None = None) -> dict[str, Any]:
        if seed is None:
            seed = self.pick_rep_seed(dataset, "proposed_selective_oblique")
        candidates = [
            self.exp_dir / "layouts" / dataset / f"{method}_seed{seed}.json",
            self.exp_dir / "layouts" / dataset / f"{method}_seed0.json",
        ]
        # Fallback alias for Stage 1 vertical layout
        if method == "proposed_vertical":
            candidates += [
                self.exp_dir / "layouts" / dataset / f"proposed_free_seed{seed}.json",
                self.exp_dir / "layouts" / dataset / "proposed_free_seed0.json",
            ]
        for p in candidates:
            if p.is_file():
                return load_json(p)
        raise FileNotFoundError(f"Layout not found for ({dataset}, {method}, seed={seed}) under {self.exp_dir}")

    def metric_values(self, dataset: str, method: str, col_agg: str, col_run: str | None = None) -> list[float]:
        """Return individual per-seed values if available, else [mean]."""
        col_r = col_run or col_agg.replace("_mean", "")
        vals: list[float] = []
        if (dataset, method) in self.seed_runs_main:
            for r in self.seed_runs_main[(dataset, method)]:
                v = _row_float(r, col_r)
                if math.isfinite(v):
                    vals.append(v)
        elif ("main", dataset, method) in self.run_json_index:
            for rec in self.run_json_index[("main", dataset, method)]:
                v = _row_float(rec.get("metrics", {}), col_r)
                if math.isfinite(v):
                    vals.append(v)
        if not vals and (dataset, method) in self.main_map:
            v = _row_float(self.main_map[(dataset, method)], col_agg, col_r)
            if math.isfinite(v):
                vals.append(v)
        return vals

    def abl_seed_map(self, dataset: str, variant_key: str, col_agg: str, col_run: str | None = None) -> dict[int, float]:
        """Return `{seed: value}` for paired same-seed ablation deltas."""
        col_r = col_run or col_agg.replace("_mean", "")
        out: dict[int, float] = {}
        # Note: ablation_full reuses main block proposed_selective_oblique in rev6_per_run.csv
        if (dataset, variant_key) in self.seed_runs_abl:
            for r in self.seed_runs_abl[(dataset, variant_key)]:
                v = _row_float(r, col_r)
                if math.isfinite(v):
                    out[int(r["seed"])] = v
        elif variant_key == "ablation_full" and (dataset, "proposed_selective_oblique") in self.seed_runs_main:
            for r in self.seed_runs_main[(dataset, "proposed_selective_oblique")]:
                v = _row_float(r, col_r)
                if math.isfinite(v):
                    out[int(r["seed"])] = v
        elif ("ablation", dataset, variant_key) in self.run_json_index:
            for rec in self.run_json_index[("ablation", dataset, variant_key)]:
                v = _row_float(rec.get("metrics", {}), col_r)
                if math.isfinite(v):
                    out[int(rec.get("seed", 0))] = v
        elif variant_key == "ablation_full" and ("main", dataset, "proposed_selective_oblique") in self.run_json_index:
            for rec in self.run_json_index[("main", dataset, "proposed_selective_oblique")]:
                v = _row_float(rec.get("metrics", {}), col_r)
                if math.isfinite(v):
                    out[int(rec.get("seed", 0))] = v
        if not out and (dataset, variant_key) in self.abl_map:
            v = _row_float(self.abl_map[(dataset, variant_key)], col_agg, col_r)
            if math.isfinite(v):
                out[0] = v
        return out

    def abl_seed_values(self, dataset: str, variant_key: str, col_agg: str, col_run: str | None = None) -> list[float]:
        return list(self.abl_seed_map(dataset, variant_key, col_agg, col_run).values())

    def par_seed_map(self, dataset: str, alpha_cap: float, col_agg: str, col_run: str | None = None) -> dict[int, float]:
        """Return `{seed: value}` for paired same-seed Pareto sweeps."""
        col_r = col_run or col_agg.replace("_mean", "")
        out: dict[int, float] = {}
        if (dataset, alpha_cap) in self.seed_runs_par:
            for r in self.seed_runs_par[(dataset, alpha_cap)]:
                v = _row_float(r, col_r)
                if math.isfinite(v):
                    out[int(r["seed"])] = v
        elif abs(alpha_cap - 0.0) < 1e-6 and (dataset, "proposed_vertical") in self.seed_runs_main:
            for r in self.seed_runs_main[(dataset, "proposed_vertical")]:
                v = _row_float(r, col_r)
                if math.isfinite(v):
                    out[int(r["seed"])] = v
        elif abs(alpha_cap - 35.0) < 1e-6 and (dataset, "proposed_selective_oblique") in self.seed_runs_main:
            for r in self.seed_runs_main[(dataset, "proposed_selective_oblique")]:
                v = _row_float(r, col_r)
                if math.isfinite(v):
                    out[int(r["seed"])] = v
        if not out:
            for (blk, ds, _), recs in self.run_json_index.items():
                if ds != dataset:
                    continue
                if blk == "pareto" or (blk == "main" and abs(alpha_cap - 35.0) < 1e-6):
                    for rec in recs:
                        if blk == "main" and rec.get("variant_key") != "proposed_selective_oblique":
                            continue
                        if abs(float(rec.get("alpha_cap_deg", -1.0)) - alpha_cap) < 1e-6:
                            v = _row_float(rec.get("metrics", {}), col_r)
                            if math.isfinite(v):
                                out[int(rec.get("seed", 0))] = v
        if not out and (dataset, alpha_cap) in self.par_map:
            v = _row_float(self.par_map[(dataset, alpha_cap)], col_agg, col_r)
            if math.isfinite(v):
                out[0] = v
        return out

    def par_seed_values(self, dataset: str, alpha_cap: float, col_agg: str, col_run: str | None = None) -> list[float]:
        return list(self.par_seed_map(dataset, alpha_cap, col_agg, col_run).values())

    def has_method(self, dataset: str, method: str) -> bool:
        return (dataset, method) in self.main_map

    def available_core_datasets(self) -> list[str]:
        return [d for d in CORE4 if self.has_method(d, "proposed_selective_oblique")]

    def available_ablation_datasets(self) -> list[str]:
        return [d for d in CORE4 if (d, "ablation_full") in self.abl_map]

    def available_pareto_datasets(self) -> list[str]:
        return [d for d in CORE4 if (d, 35.0) in self.par_map]

    def delta_vis(self, dataset: str) -> float:
        for m in ("proposed_selective_oblique", "proposed_vertical", "conventional_25d"):
            if (dataset, m) in self.main_map:
                return float(self.main_map[(dataset, m)]["delta_vis"])
        return 0.02


def _add_shared_layer_legend(fig: plt.Figure, *, y: float = 0.985, ncol: int = 6, include_oob: bool = False) -> None:
    handles = [
        Patch(facecolor=POLY_LAYER_CMAP(0.0), edgecolor="#335e52", alpha=0.45, linewidth=0.5, label="Low layers"),
        Patch(facecolor=POLY_LAYER_CMAP(0.45), edgecolor="#6d6f45", alpha=0.45, linewidth=0.5, label="Mid layers"),
        Patch(facecolor=POLY_LAYER_CMAP(1.0), edgecolor="#844e39", alpha=0.45, linewidth=0.5, label="High layers"),
        Line2D([0], [0], color=VERTICAL_SLATE, lw=0.75, alpha=0.65, label=r"Vertical ($\alpha \leq 0.5^\circ$)"),
        Line2D([0], [0], color=OBLIQUE_BLUE_HIGH, lw=1.15, alpha=0.95, label=r"Oblique ($\alpha > 0.5^\circ$, halo)"),
    ]
    if include_oob:
        handles.append(Line2D([0], [0], color=COL_OOB_WARN, lw=1.0, marker=">", ms=3.2, label="OOB clip"))
    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, y),
        ncol=min(ncol, len(handles)),
        frameon=False,
        fontsize=6.5,
        handlelength=1.45,
        handletextpad=0.45,
        columnspacing=1.0,
    )


# ---------------------------------------------------------------------------
# Figure 1: Teaser (7.00 x 2.35 in)
# ---------------------------------------------------------------------------
def plot_teaser_unfolding(
    bundle: ExperimentBundle,
    out_stem: Path,
    *,
    dataset: str = "dblp_tpami_2020",
    audit: dict[str, Any],
) -> None:
    seed = bundle.pick_rep_seed(dataset)
    delta_vis = bundle.delta_vis(dataset)
    lay_c = bundle.load_layout(dataset, "conventional_25d", seed)
    lay_1 = bundle.load_layout(dataset, "proposed_vertical", seed)
    lay_2 = bundle.load_layout(dataset, "proposed_selective_oblique", seed)

    r_c = bundle.main_map[(dataset, "conventional_25d")]
    r_1 = bundle.main_map[(dataset, "proposed_vertical")]
    r_2 = bundle.main_map[(dataset, "proposed_selective_oblique")]

    # Densest 5-layer window & T2 tracked hub centered right inside the inset zoom
    lvs_2 = extract_layers(lay_2)
    hs_2 = get_layer_heights(lay_2, lvs_2)
    _, _, rings_2 = extract_layer_clean_rings(lay_2, lvs_2)
    band = find_densest_window(rings_2, len(hs_2), width=5)
    core_box = find_densest_inset_box(lay_2, box_frac=0.34, z_slice=band)
    hub_nid = pick_best_t2_hub_vertex(lay_2, min_span=3, z_slice=band, xy_box=core_box) or pick_best_t2_hub_vertex(lay_2, min_span=3)
    inset_xy = center_inset_box_on_vertex(lay_2, hub_nid, box_frac=0.28, z_slice=band) if hub_nid else core_box

    # Full-stack shared limits for (a)(b)(c) — tighter framing boosts model size ~20% at 7.00 in
    xlim_full, ylim_full = compute_tight_25d_limits(
        [lay_c, lay_1, lay_2],
        delta_vis,
        xy_bbox=None,
        z_slice=None,
        include_slab_labels=True,
        pad_x_frac=0.018,
        pad_y_frac=0.022,
        right_label_frac=0.118,
    )
    xlim_in, ylim_in = compute_tight_25d_limits(
        [lay_2],
        delta_vis,
        xy_bbox=inset_xy,
        z_slice=band,
        include_slab_labels=True,
        pad_x_frac=0.022,
        pad_y_frac=0.022,
        right_label_frac=0.132,
    )

    fig = plt.figure(figsize=(VGTC_FULL_WIDTH_IN, 2.35), facecolor=BG_WHITE)
    gs = gridspec.GridSpec(
        1,
        4,
        figure=fig,
        width_ratios=[1.04, 1.0, 1.0, 1.20],
        wspace=0.025,
        left=0.008,
        right=0.992,
        top=0.80,
        bottom=0.025,
    )

    _add_shared_layer_legend(fig, y=0.985, ncol=5)

    p_c = int(round(_row_float(r_c, "pen_3d_inclusive_mean")))
    p_1 = int(round(_row_float(r_1, "pen_3d_inclusive_mean")))
    p_2 = int(round(_row_float(r_2, "pen_3d_inclusive_mean")))
    k_c = int(round(_row_float(r_c, "used_layers_mean")))
    k_1 = int(round(_row_float(r_1, "used_layers_mean")))
    k_2 = int(round(_row_float(r_2, "used_layers_mean")))
    vpr_2 = _row_float(r_2, "vpr_mean") * 100.0

    ax_a = fig.add_subplot(gs[0, 0])
    render_25d_panel_v6(
        ax_a,
        lay_c,
        delta_vis=delta_vis,
        fixed_xlim=xlim_full,
        fixed_ylim=ylim_full,
        show_slabs=True,
        title="(a) Conventional 2.5D",
        title_color=TEXT_MUTED,
        callout_text=f"K={k_c}, $P_{{3D}}$={p_c:,}",
        callout_pos=(0.04, 0.96),
    )

    ax_b = fig.add_subplot(gs[0, 1])
    render_25d_panel_v6(
        ax_b,
        lay_1,
        delta_vis=delta_vis,
        fixed_xlim=xlim_full,
        fixed_ylim=ylim_full,
        show_slabs=True,
        title="(b) Vertical Stage 1",
        title_color=COL_STAGE1,
        callout_text=f"K={k_1}, $P_{{3D}}$={p_1:,}",
        callout_pos=(0.04, 0.96),
    )

    ax_c = fig.add_subplot(gs[0, 2])
    render_25d_panel_v6(
        ax_c,
        lay_2,
        delta_vis=delta_vis,
        fixed_xlim=xlim_full,
        fixed_ylim=ylim_full,
        show_slabs=True,
        highlight_vertex=hub_nid,
        highlight_box_xy=inset_xy,
        highlight_box_color=COL_STAGE2,
        highlight_box_lw=1.25,
        highlight_box_height=float(hs_2[min(len(hs_2) - 1, band[1])]) if len(hs_2) else None,
        title="(c) Selective Oblique",
        title_color=COL_STAGE2,
        callout_text=f"$P_{{3D}}$={p_2:,}, VPR={vpr_2:.0f}%",
        callout_pos=(0.04, 0.96),
    )

    ax_d = fig.add_subplot(gs[0, 3])
    render_25d_panel_v6(
        ax_d,
        lay_2,
        delta_vis=delta_vis,
        z_slice=band,
        xy_bbox=inset_xy,
        fixed_xlim=xlim_in,
        fixed_ylim=ylim_in,
        show_slabs=True,
        highlight_vertex=hub_nid,
        emphasize_true_vertices=True,
        title=f"(d) Inset L{band[0]}–L{band[1]} & T2 Trace",
        title_color=COL_STAGE2,
        callout_text="1 hub chain traced",
        callout_pos=(0.03, 0.04),
        callout_ha="left",
        callout_va="bottom",
        spine_color=COL_STAGE2,
        spine_lw=0.75,
    )

    # Clean progression arrows placed in open upper whitespace (never touching L-labels)
    bb_a, bb_b, bb_c, bb_d = ax_a.get_position(), ax_b.get_position(), ax_c.get_position(), ax_d.get_position()
    y_arr = max(bb_a.y1, bb_b.y1, bb_c.y1) - 0.055
    draw_panel_connector_arrow(fig, bb_a.x1 - 0.004, y_arr, bb_b.x0 + 0.004, y_arr)
    draw_panel_connector_arrow(fig, bb_b.x1 - 0.004, y_arr, bb_c.x0 + 0.004, y_arr)
    draw_panel_connector_arrow(fig, bb_c.x1 - 0.004, y_arr, bb_d.x0 + 0.002, y_arr, color=COL_STAGE2)

    audit["teaser"] = {
        "dataset": dataset,
        "rep_seed": seed,
        "hub_vertex": hub_nid,
        "band": list(band),
        "inset_dead_ws": round(measure_panel_dead_whitespace_ratio(lay_2, delta_vis, xlim_in, ylim_in, z_slice=band), 4),
    }
    save_pdf_and_png(fig, out_stem.with_suffix(".pdf"), out_stem.with_suffix(".png"))


# ---------------------------------------------------------------------------
# Figure 2: Non-Duplicate Geometric Anatomy Diagram (7.00 x 2.15 in)
# ---------------------------------------------------------------------------
def _iso_toy(pts: np.ndarray, z: float, origin: tuple[float, float], sx: float = 0.43, sy: float = 0.19, sz: float = 0.34) -> np.ndarray:
    x, y = pts[:, 0], pts[:, 1]
    return np.column_stack([origin[0] + (x - y) * sx, origin[1] + (x + y) * sy + z * sz])


def _draw_toy_slab(ax: plt.Axes, z: float, origin: tuple[float, float], sx: float, sy: float, sz: float, label: str, *, alpha_f: float = 0.35) -> None:
    rect = np.array([[-1.0, -0.9], [1.0, -0.9], [1.0, 0.9], [-1.0, 0.9]])
    p = _iso_toy(rect, z, origin, sx, sy, sz)
    ax.add_patch(
        MplPolygon(
            p,
            closed=True,
            facecolor=SLAB_FILL if z == 0 else "#ffffff",
            edgecolor=SLAB_EDGE,
            alpha=alpha_f,
            linewidth=0.45,
            linestyle="-" if z == 0 else "--",
            zorder=1.0 + z * 2.0,
        )
    )
    rt = _iso_toy(np.array([[1.07, -0.88]]), z, origin, sx, sy, sz)[0]
    ax.text(rt[0], rt[1], label, fontsize=6.5, color=TEXT_MUTED, va="center", ha="left", zorder=15)


def plot_method_anatomy(out_stem: Path) -> None:
    """Four-stage geometric anatomy using 4-5 toy polygons (blue strictly reserved for oblique)."""
    fig, ax = plt.subplots(figsize=(VGTC_FULL_WIDTH_IN, 2.15), facecolor=BG_WHITE)
    fig.subplots_adjust(left=0.0, right=1.0, top=1.0, bottom=0.0)
    ax.set_xlim(0.0, VGTC_FULL_WIDTH_IN)
    ax.set_ylim(0.0, 2.15)
    ax.axis("off")

    c_p1, c_p2, c_p3, c_p4, c_p5 = ANATOMY_POLY_COLORS
    # Toy polygons on [-1,1]^2
    p1 = np.array([[-0.78, 0.36], [-0.10, 0.56], [0.14, 0.04], [-0.62, -0.34]])
    p2 = np.array([[-0.18, 0.04], [0.74, 0.24], [0.80, -0.46], [-0.10, -0.58]])
    p3 = np.array([[-0.60, -0.42], [0.14, 0.04], [0.64, -0.14], [0.16, -0.78]])
    p4 = np.array([[-0.68, 0.72], [0.06, 0.76], [0.22, 0.28], [-0.46, 0.22]])
    p5 = np.array([[0.32, 0.68], [0.90, 0.56], [0.82, 0.06], [0.24, 0.22]])

    # Panel centers
    xs = [0.86, 2.58, 4.38, 6.14]
    base_y = 0.74
    sx, sy, sz = 0.39, 0.17, 0.38

    # Inter-panel subtle arrows
    for x0, x1 in ((1.64, 1.82), (3.36, 3.55), (5.19, 5.36)):
        ax.add_patch(
            FancyArrowPatch(
                (x0, 1.08),
                (x1, 1.08),
                arrowstyle="-|>,head_length=3.5,head_width=2.0",
                lw=0.75,
                color=TEXT_SUBTLE,
                zorder=20,
            )
        )

    # ---- (a) Same-layer sharing & locked vertical chimneys ----
    ox, oy = xs[0], base_y
    for z, lbl in ((0, "L0"), (1, "L1"), (2, "L2")):
        _draw_toy_slab(ax, z, (ox, oy), sx, sy, sz, lbl, alpha_f=0.65 if z == 0 else 0.30)
    for pts, z, col in ((p1, 0, c_p1), (p2, 1, c_p2), (p3, 2, c_p3), (p4, 1, c_p4)):
        pp = _iso_toy(pts, z, (ox, oy), sx, sy, sz)
        ax.add_patch(MplPolygon(pp, closed=True, facecolor=col, edgecolor="none", alpha=0.28, zorder=2.0 + z * 2.0))
        ax.add_patch(MplPolygon(pp, closed=True, facecolor="none", edgecolor=col, linewidth=0.75, zorder=2.2 + z * 2.0))
        ax.scatter(pp[:, 0], pp[:, 1], s=7.0, color=INK, edgecolors="#ffffff", linewidths=0.35, zorder=2.5 + z * 2.0)
    # Vertical shared chimney v = (0.14, 0.04) across L0 -> L2 (pierces P2 at L1!)
    v_xy = np.array([[0.14, 0.04]])
    v0 = _iso_toy(v_xy, 0, (ox, oy), sx, sy, sz)[0]
    v1 = _iso_toy(v_xy, 1, (ox, oy), sx, sy, sz)[0]
    v2 = _iso_toy(v_xy, 2, (ox, oy), sx, sy, sz)[0]
    ax.plot([v0[0], v2[0]], [v0[1], v2[1]], color=VERTICAL_SLATE, lw=1.0, alpha=0.80, zorder=5.0)
    ax.scatter([v1[0]], [v1[1]], s=24, facecolors="none", edgecolors=COL_OOB_WARN, linewidths=0.95, zorder=10.0)
    ax.scatter([v0[0], v2[0]], [v0[1], v2[1]], s=11, color=INK, edgecolors="#ffffff", linewidths=0.45, zorder=10.0)
    ax.text(v1[0] + 0.06, v1[1] - 0.03, "pierce", fontsize=6.5, color=COL_OOB_WARN, va="top", ha="left", zorder=12)
    ax.text(ox, 1.98, "(a) Vertical Chimney", fontsize=7.0, fontweight="bold", ha="center", va="top", color=INK)
    ax.text(ox, 0.16, "Same-layer conflict-free\nNon-member piercing", fontsize=6.5, ha="center", va="bottom", color=TEXT_MUTED)

    # ---- (b) Congestion score & dual-budget clustering ----
    ox, oy = xs[1], 1.12
    sc_b = 0.50
    for pts, col, is_hot in ((p1, c_p1, True), (p2, c_p2, True), (p3, c_p3, True), (p4, c_p4, False), (p5, c_p5, False)):
        q = np.column_stack([ox + pts[:, 0] * sc_b, oy + pts[:, 1] * sc_b])
        if is_hot:
            ax.add_patch(MplPolygon(q, closed=True, facecolor=col, alpha=0.34, edgecolor=INK, lw=0.75, zorder=4))
        else:
            ax.add_patch(MplPolygon(q, closed=True, facecolor="#94a3b8", alpha=0.14, edgecolor=VERTICAL_SLATE, lw=0.55, ls="--", zorder=2))
    # Core cluster dashed envelope
    circ = Circle((ox - 0.02, oy - 0.08), 0.44, facecolor="none", edgecolor=OBLIQUE_BLUE_HIGH, lw=0.80, ls=":", zorder=6)
    ax.add_patch(circ)
    ax.text(ox - 0.44, oy - 0.54, "core", fontsize=6.5, color=OBLIQUE_BLUE_HIGH, fontweight="bold", ha="left", va="center")
    ax.annotate(
        "collar\n(VPR)",
        xy=(ox + 0.30, oy + 0.25),
        xytext=(ox + 0.56, oy + 0.45),
        fontsize=6.5,
        color=VERTICAL_SLATE,
        ha="center",
        va="center",
        arrowprops=dict(arrowstyle="-", color=TEXT_SUBTLE, lw=0.45),
    )
    ax.text(ox, 1.98, "(b) Dual-Budget Cluster", fontsize=7.0, fontweight="bold", ha="center", va="top", color=INK)
    ax.text(ox, 0.16, "Hot faces vs. sparse\nvertical anchors kept", fontsize=6.5, ha="center", va="bottom", color=TEXT_MUTED)

    # ---- (c) Empty-terrace cascade & parallel oblique bundle + white halo anatomy ----
    ox, oy = xs[2], base_y
    for z, lbl in ((0, "L0"), (1, "L1"), (2, "L2")):
        _draw_toy_slab(ax, z, (ox, oy), sx, sy, sz, lbl, alpha_f=0.65 if z == 0 else 0.30)
    shift1 = np.array([-0.22, 0.10])
    shift2 = np.array([-0.44, 0.20])
    # P1 fixed on L0, P2 shifted slightly, P3 shifted more -> parallel fan <= 25 deg
    q1 = _iso_toy(p1, 0, (ox, oy), sx, sy, sz)
    q2 = _iso_toy(p2 + shift1, 1, (ox, oy), sx, sy, sz)
    q3 = _iso_toy(p3 + shift2, 2, (ox, oy), sx, sy, sz)
    for pp, z, col in ((q1, 0, c_p1), (q2, 1, c_p2), (q3, 2, c_p3)):
        ax.add_patch(MplPolygon(pp, closed=True, facecolor=col, edgecolor="none", alpha=0.28, zorder=2.0 + z * 2.0))
        ax.add_patch(MplPolygon(pp, closed=True, facecolor="none", edgecolor=col, linewidth=0.75, zorder=2.2 + z * 2.0))
        ax.scatter(pp[:, 0], pp[:, 1], s=7.0, color=INK, edgecolors="#ffffff", linewidths=0.35, zorder=2.5 + z * 2.0)

    # Two parallel oblique pillars with WHITE CASING HALO crossing polygon contour!
    for base_pt in (np.array([[0.14, 0.04]]), np.array([[-0.30, -0.18]])):
        a0 = _iso_toy(base_pt, 0, (ox, oy), sx, sy, sz)[0]
        a1 = _iso_toy(base_pt + shift1, 1, (ox, oy), sx, sy, sz)[0]
        a2 = _iso_toy(base_pt + shift2, 2, (ox, oy), sx, sy, sz)[0]
        xs_l, ys_l = [a0[0], a1[0], a2[0]], [a0[1], a1[1], a2[1]]
        ax.plot(xs_l, ys_l, color="#ffffff", lw=2.5, alpha=0.88, solid_capstyle="round", zorder=8.0)
        ax.plot(xs_l, ys_l, color=OBLIQUE_BLUE_HIGH, lw=1.2, alpha=0.95, solid_capstyle="round", zorder=8.5)
        ax.scatter(xs_l, ys_l, s=11.0, color=OBLIQUE_BLUE_HIGH, edgecolors="#ffffff", linewidths=0.5, zorder=9.0)

    # Mini white-halo anatomy loupe
    lx, ly = ox + 0.42, 1.56
    ax.add_patch(Circle((lx, ly), 0.17, facecolor="#f8fafc", edgecolor=GRID_MID, lw=0.55, zorder=11))
    ax.plot([lx - 0.13, lx + 0.13], [ly - 0.04, ly + 0.05], color=c_p2, lw=1.0, zorder=11.5)
    ax.plot([lx - 0.08, lx + 0.08], [ly - 0.13, ly + 0.13], color="#ffffff", lw=3.2, alpha=0.92, zorder=12.0)
    ax.plot([lx - 0.08, lx + 0.08], [ly - 0.13, ly + 0.13], color=OBLIQUE_BLUE_HIGH, lw=1.35, zorder=12.5)
    ax.text(lx, ly - 0.21, "halo", fontsize=6.5, color=TEXT_MUTED, ha="center", va="top")

    ax.text(ox, 1.98, "(c) Parallel Bundle", fontsize=7.0, fontweight="bold", ha="center", va="top", color=INK)
    ax.text(ox, 0.16, r"Common axis ($\leq 25^\circ$ fan)" + "\n" + "White casing halo", fontsize=6.5, ha="center", va="bottom", color=TEXT_MUTED)

    # ---- (d) Strict piercing clearance & closure projection ----
    ox, oy = xs[3], base_y
    for z, lbl in ((0, "L0"), (1, "L1"), (2, "L2")):
        _draw_toy_slab(ax, z, (ox, oy), sx, sy, sz, lbl, alpha_f=0.65 if z == 0 else 0.30)
    q1 = _iso_toy(p1, 0, (ox, oy), sx, sy, sz)
    q2 = _iso_toy(p2 + np.array([0.28, -0.06]), 1, (ox, oy), sx, sy, sz)
    q3 = _iso_toy(p3 + np.array([-0.14, 0.12]), 2, (ox, oy), sx, sy, sz)
    for pp, z, col in ((q1, 0, c_p1), (q2, 1, c_p2), (q3, 2, c_p3)):
        ax.add_patch(MplPolygon(pp, closed=True, facecolor=col, edgecolor="none", alpha=0.28, zorder=2.0 + z * 2.0))
        ax.add_patch(MplPolygon(pp, closed=True, facecolor="none", edgecolor=col, linewidth=0.75, zorder=2.2 + z * 2.0))
    # Deflected straight oblique pillar cleanly outside P2!
    b0 = _iso_toy(np.array([[0.14, 0.04]]), 0, (ox, oy), sx, sy, sz)[0]
    b1_old = _iso_toy(np.array([[0.14, 0.04]]), 1, (ox, oy), sx, sy, sz)[0]
    b2 = _iso_toy(np.array([[0.14 - 0.14, 0.04 + 0.12]]), 2, (ox, oy), sx, sy, sz)[0]
    # Old vertical dashed ghost
    ax.plot([b0[0], b1_old[0]], [b0[1], b1_old[1]], color=COL_OOB_WARN, lw=0.75, ls=":", alpha=0.75, zorder=5.0)
    # New cleared oblique chain (white halo + reserved blue)
    ax.plot([b0[0], b2[0]], [b0[1], b2[1]], color="#ffffff", lw=2.5, alpha=0.90, solid_capstyle="round", zorder=8.0)
    ax.plot([b0[0], b2[0]], [b0[1], b2[1]], color=OBLIQUE_BLUE_HIGH, lw=1.25, alpha=0.95, solid_capstyle="round", zorder=8.5)
    ax.scatter([b0[0], b2[0]], [b0[1], b2[1]], s=11.0, color=OBLIQUE_BLUE_HIGH, edgecolors="#ffffff", linewidths=0.5, zorder=9.0)
    # Clearance indicator arc/angle label
    ax.text(b0[0] + 0.08, 0.5 * (b0[1] + b2[1]) + 0.06, r"$\alpha \leq 35^\circ$", fontsize=6.5, fontweight="bold", color=OBLIQUE_BLUE_HIGH, ha="left", va="center", zorder=12)
    ax.text(ox, 1.98, "(d) Clearance & Closure", fontsize=7.0, fontweight="bold", ha="center", va="top", color=INK)
    ax.text(ox, 0.16, "0 strict piercings\nLocal chain projection", fontsize=6.5, ha="center", va="bottom", color=TEXT_MUTED)

    save_pdf_and_png(fig, out_stem.with_suffix(".pdf"), out_stem.with_suffix(".png"))


# ---------------------------------------------------------------------------
# Figure 3: 1:1 Same-Scale Inset & Tight Absolute-Color Z-Slice (7.00 x 4.20 in)
# ---------------------------------------------------------------------------
def plot_inset_and_zslice_comparison(
    bundle: ExperimentBundle,
    out_stem: Path,
    *,
    audit: dict[str, Any],
) -> None:
    """Paradox A & B resolution figure:
    Top 2 rows: Conv full | Conv 1:1 zoom | Stage 2 full | Stage 2 1:1 zoom (same physical scale!).
    Bottom row: Densest 5-layer Z-slice (absolute global color, tight xy_bbox crop <= 12% WS).
    """
    inset_targets = [d for d in ("dblp_tvcg", "vispubdata_2010_2021_lcc") if bundle.has_method(d, "proposed_selective_oblique")]
    slice_targets = [d for d in ("dblp_tpami_2020", "vispubdata_2010_2021_lcc") if bundle.has_method(d, "proposed_selective_oblique")]

    fig = plt.figure(figsize=(VGTC_FULL_WIDTH_IN, 4.10), facecolor=BG_WHITE)
    outer = gridspec.GridSpec(
        3,
        1,
        figure=fig,
        height_ratios=[1.06, 1.06, 0.86],
        hspace=0.26,
        left=0.025,
        right=0.985,
        top=0.895,
        bottom=0.022,
    )
    _add_shared_layer_legend(fig, y=0.985, ncol=5)

    slice_ws_audit: dict[str, float] = {}

    # Top 2 rows: 1:1 magnification comparison (Conv vs Stage 2)
    for ri, ds in enumerate(inset_targets[:2]):
        seed = bundle.pick_rep_seed(ds)
        delta_vis = bundle.delta_vis(ds)
        lay_c = bundle.load_layout(ds, "conventional_25d", seed)
        lay_2 = bundle.load_layout(ds, "proposed_selective_oblique", seed)
        r_c = bundle.main_map[(ds, "conventional_25d")]
        r_2 = bundle.main_map[(ds, "proposed_selective_oblique")]

        # Pick same physical window span centered on each layout's densest core
        box_span = 0.22 if ds == "vispubdata_2010_2021_lcc" else 0.26
        lvs_2 = extract_layers(lay_2)
        hs_2 = get_layer_heights(lay_2, lvs_2)
        _, _, rings_2 = extract_layer_clean_rings(lay_2, lvs_2)
        band_2 = find_densest_window(rings_2, len(hs_2), width=5)
        lvs_c = extract_layers(lay_c)
        hs_c = get_layer_heights(lay_c, lvs_c)
        _, _, rings_c = extract_layer_clean_rings(lay_c, lvs_c)
        band_c = find_densest_window(rings_c, len(hs_c), width=5)

        # True 1:1 physical magnification: identical xy span AND identical 5-layer window height!
        zoom_c = find_densest_inset_box(lay_c, box_frac=box_span, z_slice=band_c)
        zoom_2 = find_densest_inset_box(lay_2, box_frac=box_span, z_slice=band_2)
        # Share exact projected width/height centered on each box
        xl_full, yl_full = compute_tight_25d_limits([lay_c, lay_2], delta_vis, include_slab_labels=True, pad_x_frac=0.04, pad_y_frac=0.04, right_label_frac=0.09)
        xl_zc, yl_zc = compute_tight_25d_limits([lay_c], delta_vis, xy_bbox=zoom_c, z_slice=band_c, include_slab_labels=False, pad_x_frac=0.04, pad_y_frac=0.04)
        xl_z2, yl_z2 = compute_tight_25d_limits([lay_2], delta_vis, xy_bbox=zoom_2, z_slice=band_2, include_slab_labels=False, pad_x_frac=0.04, pad_y_frac=0.04)
        half_w = 0.5 * max(xl_zc[1] - xl_zc[0], xl_z2[1] - xl_z2[0])
        half_h = 0.5 * max(yl_zc[1] - yl_zc[0], yl_z2[1] - yl_z2[0])
        xc, yc = 0.5 * (xl_zc[0] + xl_zc[1]), 0.5 * (yl_zc[0] + yl_zc[1])
        x2, y2 = 0.5 * (xl_z2[0] + xl_z2[1]), 0.5 * (yl_z2[0] + yl_z2[1])
        xl_zc_eq, yl_zc_eq = (xc - half_w, xc + half_w), (yc - half_h, yc + half_h)
        xl_z2_eq, yl_z2_eq = (x2 - half_w, x2 + half_w), (y2 - half_h, y2 + half_h)

        gs_row = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=outer[ri], width_ratios=[1.0, 1.0, 1.0, 1.0], wspace=0.06)

        rc_pt = _row_float(r_c, "r_med_pt_mean")
        r2_pt = _row_float(r_2, "r_med_pt_mean")
        ds_lbl = DATASET_LABELS.get(ds, ds)
        ch0 = chr(ord("a") + 4 * ri)

        ax0 = fig.add_subplot(gs_row[0, 0])
        render_25d_panel_v6(
            ax0, lay_c, delta_vis=delta_vis, fixed_xlim=xl_full, fixed_ylim=yl_full,
            highlight_box_xy=zoom_c, highlight_box_color=COL_CONV,
            title=f"({ch0}) Conv. Full" if ri == 0 else f"({ch0}) Conv. Full",
            title_color=TEXT_MUTED, callout_text=f"$r_{{med}}$={rc_pt:.2f} pt",
        )
        # Left row dataset label
        ax0.text(-0.04, 0.5, ds_lbl, transform=ax0.transAxes, rotation=90, va="center", ha="right", fontsize=6.9, fontweight="bold", color=INK)

        ax1 = fig.add_subplot(gs_row[0, 1])
        render_25d_panel_v6(
            ax1, lay_c, delta_vis=delta_vis, z_slice=band_c, xy_bbox=zoom_c,
            fixed_xlim=xl_zc_eq, fixed_ylim=yl_zc_eq, show_slab_labels=False,
            emphasize_true_vertices=True, inset_scale_bar_len=0.05,
            title=f"({chr(ord(ch0)+1)}) Conv. 1:1 (L{band_c[0]}–L{band_c[1]})",
            title_color=TEXT_MUTED, spine_color=COL_CONV, spine_lw=0.65,
        )

        ax2 = fig.add_subplot(gs_row[0, 2])
        render_25d_panel_v6(
            ax2, lay_2, delta_vis=delta_vis, fixed_xlim=xl_full, fixed_ylim=yl_full,
            highlight_box_xy=zoom_2, highlight_box_color=COL_STAGE2, highlight_box_lw=1.15,
            title=f"({chr(ord(ch0)+2)}) Selective Full",
            title_color=COL_STAGE2, callout_text=f"$r_{{med}}$={r2_pt:.2f} pt",
        )

        ax3 = fig.add_subplot(gs_row[0, 3])
        render_25d_panel_v6(
            ax3, lay_2, delta_vis=delta_vis, z_slice=band_2, xy_bbox=zoom_2,
            fixed_xlim=xl_z2_eq, fixed_ylim=yl_z2_eq, show_slab_labels=False,
            emphasize_true_vertices=True, inset_scale_bar_len=0.05,
            title=f"({chr(ord(ch0)+3)}) Selective 1:1 (L{band_2[0]}–L{band_2[1]})",
            title_color=COL_STAGE2, spine_color=COL_STAGE2, spine_lw=0.70,
        )

    # Bottom row: Tightly cropped absolute-layer-color 5-layer Z-slice comparison (Stage 1 vs Stage 2)
    gs_bot = gridspec.GridSpecFromSubplotSpec(1, len(slice_targets[:2]), subplot_spec=outer[2], wspace=0.10)
    for pi, ds in enumerate(slice_targets[:2]):
        seed = bundle.pick_rep_seed(ds)
        delta_vis = bundle.delta_vis(ds)
        s1_lay = bundle.load_layout(ds, "proposed_vertical", seed)
        s2_lay = bundle.load_layout(ds, "proposed_selective_oblique", seed)
        r1 = bundle.main_map[(ds, "proposed_vertical")]
        r2 = bundle.main_map[(ds, "proposed_selective_oblique")]

        lvs_1 = extract_layers(s1_lay)
        hs_1 = get_layer_heights(s1_lay, lvs_1)
        _, _, rings_1 = extract_layer_clean_rings(s1_lay, lvs_1)
        band = find_densest_window(rings_1, len(hs_1), width=5)

        # Tight active projected bounds for Z-slice (true dead whitespace <= 12%!)
        xl_s, yl_s = compute_tight_projected_limits(
            [s1_lay, s2_lay],
            delta_vis,
            z_slice=band,
            quantile_trim=0.0,
            pad_frac=0.012,
            right_label_frac=0.084,
        )
        # Keep xy_bbox matching active data range for thin slab corners
        xy_box = find_active_xy_bbox([s1_lay, s2_lay], z_slice=band, quantile_trim=0.01, pad_frac=0.02)

        sub_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_bot[0, pi], wspace=0.045)
        p1 = int(round(_row_float(r1, "pen_3d_inclusive_mean")))
        p2 = int(round(_row_float(r2, "pen_3d_inclusive_mean")))
        ch_l = chr(ord("i") + 2 * pi)
        ch_r = chr(ord("i") + 2 * pi + 1)

        ax_l = fig.add_subplot(sub_gs[0, 0])
        render_25d_panel_v6(
            ax_l, s1_lay, delta_vis=delta_vis, z_slice=band, xy_bbox=xy_box,
            fixed_xlim=xl_s, fixed_ylim=yl_s, show_slabs=True, show_slab_labels=True,
            title=f"({ch_l}) {DATASET_LABELS[ds]} Vert. L{band[0]}–L{band[1]}",
            title_color=COL_STAGE1, callout_text=f"$P_{{3D}}$={p1:,}",
            spine_color=COL_STAGE1, spine_lw=0.60,
        )

        ax_r = fig.add_subplot(sub_gs[0, 1])
        render_25d_panel_v6(
            ax_r, s2_lay, delta_vis=delta_vis, z_slice=band, xy_bbox=xy_box,
            fixed_xlim=xl_s, fixed_ylim=yl_s, show_slabs=True, show_slab_labels=True,
            title=f"({ch_r}) {DATASET_LABELS[ds]} Sel. L{band[0]}–L{band[1]}",
            title_color=COL_STAGE2, callout_text=f"$P_{{3D}}$={p2:,}",
            spine_color=COL_STAGE2, spine_lw=0.70,
        )

        ws1 = measure_panel_dead_whitespace_ratio(s1_lay, delta_vis, xl_s, yl_s, z_slice=band)
        ws2 = measure_panel_dead_whitespace_ratio(s2_lay, delta_vis, xl_s, yl_s, z_slice=band)
        slice_ws_audit[f"{ds}_s1"] = round(ws1, 4)
        slice_ws_audit[f"{ds}_s2"] = round(ws2, 4)

    audit["zslice_dead_whitespace"] = slice_ws_audit
    save_pdf_and_png(fig, out_stem.with_suffix(".pdf"), out_stem.with_suffix(".png"))


# ---------------------------------------------------------------------------
# Figure 4: Anti-Cobweb Fixed-Frame + twinx-FREE 2D Pareto Frontier (7.00 x 2.55 in)
# ---------------------------------------------------------------------------
def plot_anticobweb_and_pareto(
    bundle: ExperimentBundle,
    out_stem: Path,
    *,
    dataset: str = "dblp_tpami_2020",
    audit: dict[str, Any],
) -> None:
    seed = bundle.pick_rep_seed(dataset)
    delta_vis = bundle.delta_vis(dataset)
    s2_lay = bundle.load_layout(dataset, "proposed_selective_oblique", seed)
    uc_lay = bundle.load_layout(dataset, "unconstrained_oblique", seed)
    r2 = bundle.main_map[(dataset, "proposed_selective_oblique")]
    ru = bundle.main_map[(dataset, "unconstrained_oblique")]

    # Fixed identical [0,1]^2 camera bounds (Unconstrained NEVER gets auto-zoomout!)
    xl_f, yl_f = compute_tight_25d_limits([s2_lay], delta_vis, xy_bbox=None, include_slab_labels=True, pad_x_frac=0.04, pad_y_frac=0.04, right_label_frac=0.145)
    # Check if Unconstrained truly exceeds [0,1]^2
    _, _, uc_rings = extract_layer_clean_rings(uc_lay, extract_layers(uc_lay))
    has_oob = any((pts < 0.0).any() or (pts > 1.0).any() for _, _, _, pts in uc_rings)

    fig = plt.figure(figsize=(VGTC_FULL_WIDTH_IN, 2.72), facecolor=BG_WHITE)
    outer = gridspec.GridSpec(
        1,
        2,
        figure=fig,
        width_ratios=[1.16, 1.0],
        wspace=0.22,
        left=0.012,
        right=0.984,
        top=0.82,
        bottom=0.245,
    )
    _add_shared_layer_legend(fig, y=0.985, ncol=6, include_oob=has_oob)

    # Left: Selective vs Unconstrained (identical [0,1]^2 frame!)
    gs_l = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], wspace=0.05)
    xp2 = _row_float(r2, "x_pil_25d_mean")
    xpu = _row_float(ru, "x_pil_25d_mean")
    b2 = _row_float(r2, "beta_mean_deg_mean")
    bu = _row_float(ru, "beta_mean_deg_mean")
    rbu = _row_float(ru, "rho_b_mean")

    ax_l = fig.add_subplot(gs_l[0, 0])
    render_25d_panel_v6(
        ax_l, s2_lay, delta_vis=delta_vis, fixed_xlim=xl_f, fixed_ylim=yl_f,
        show_slabs=True, title="(a) Selective Oblique", title_color=COL_STAGE2,
        callout_text=f"$X_{{pil}}$={xp2:,.0f}, $\\beta$={b2:.1f}°",
        spine_color=COL_STAGE2, spine_lw=0.65,
    )

    ax_r = fig.add_subplot(gs_l[0, 1])
    oob_res = render_25d_panel_v6(
        ax_r, uc_lay, delta_vis=delta_vis, fixed_xlim=xl_f, fixed_ylim=yl_f,
        show_slabs=True, clip_to_unit_box=True,
        oob_callout_text=(f"stretch: $\\rho_B$={rbu:.2f}" if rbu > 1.05 else None),
        alpha_ref_deg=75.0,
        title="(b) Unconstrained", title_color=COL_UNCONSTR,
        callout_text=f"$X_{{pil}}$={xpu:,.0f}, $\\beta$={bu:.1f}°",
        spine_color=COL_UNCONSTR, spine_lw=0.65,
    )

    # Right: twinx-FREE 2D Pareto Frontier (2 stacked crisp scatter panels)
    gs_p = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[1], hspace=0.40)
    ax_p1 = fig.add_subplot(gs_p[0, 0])
    ax_p2 = fig.add_subplot(gs_p[1, 0])

    par_ds = bundle.available_pareto_datasets()
    caps = [0.0, 15.0, 25.0, 35.0, 45.0]
    cap_colors = {0.0: COL_STAGE1, 15.0: "#64748b", 25.0: "#0284c7", 35.0: COL_STAGE2, 45.0: COL_UNCONSTR}
    ds_markers = {
        "marseille_fixed": "o",
        "dblp_tvcg": "s",
        "dblp_tpami_2020": "^",
        "vispubdata_2010_2021_lcc": "D",
    }

    min_vpr_seen = 100.0
    for ds in par_ds:
        p0_map = bundle.par_seed_map(ds, 0.0, "pen_3d_inclusive_mean", "pen_3d_inclusive")
        m0_map = bundle.par_seed_map(ds, 0.0, "mvar_mean", "mvar")
        if not p0_map or not m0_map:
            continue
        p0_med = max(1.0, float(statistics.median(p0_map.values())))
        m0_med = float(statistics.median(m0_map.values()))
        mk = ds_markers.get(ds, "o")

        xs_m, ys_p, ys_dm = [], [], []
        for c in caps:
            vpr_map = bundle.par_seed_map(ds, c, "vpr_mean", "vpr")
            p_map = bundle.par_seed_map(ds, c, "pen_3d_inclusive_mean", "pen_3d_inclusive")
            m_map = bundle.par_seed_map(ds, c, "mvar_mean", "mvar")
            if not vpr_map or not p_map or not m_map:
                continue
            vprs = [100.0 * v for v in vpr_map.values()]
            ps = [100.0 * pv / max(1.0, p0_map.get(s, p0_med)) for s, pv in p_map.items()]
            dms = [mv - m0_map.get(s, m0_med) for s, mv in m_map.items()]
            min_vpr_seen = min(min_vpr_seen, min(vprs))
            # Paired same-seed faint dots when n > 1
            if len(vprs) > 1 and len(ps) == len(vprs) and len(dms) == len(vprs):
                ax_p1.scatter(vprs, ps, s=6, color=cap_colors[c], marker=mk, alpha=0.30, linewidths=0, zorder=2)
                ax_p2.scatter(vprs, dms, s=6, color=cap_colors[c], marker=mk, alpha=0.30, linewidths=0, zorder=2)
            vx, py, my = statistics.median(vprs), statistics.median(ps), statistics.median(dms)
            xs_m.append(vx)
            ys_p.append(py)
            ys_dm.append(my)
            ax_p1.scatter([vx], [py], s=22 if c == 35.0 else 14, color=cap_colors[c], marker=mk, edgecolor="#ffffff", lw=0.4, zorder=5)
            ax_p2.scatter([vx], [my], s=22 if c == 35.0 else 14, color=cap_colors[c], marker=mk, edgecolor="#ffffff", lw=0.4, zorder=5)
        ax_p1.plot(xs_m, ys_p, color=GRID_MID, lw=0.75, zorder=1)
        ax_p2.plot(xs_m, ys_dm, color=GRID_MID, lw=0.75, zorder=1)

    for ax_cur in (ax_p1, ax_p2):
        ax_cur.grid(True, color=GRID_LIGHT, ls="--", lw=0.45, zorder=0)
        ax_cur.spines["top"].set_visible(False)
        ax_cur.spines["right"].set_visible(False)
        ax_cur.axvline(60.0, color=TEXT_SUBTLE, ls=":", lw=0.65, zorder=1)
        ax_cur.tick_params(labelsize=6.5)

    x_lo_par = min(57.5, math.floor(min_vpr_seen - 2.5))
    ax_p1.set_title(r"(c) $\alpha_{\mathrm{cap}}$ Trade-off: $P_{\mathrm{3D}}$ vs. VPR", fontsize=7.0, fontweight="bold", pad=2.5)
    ax_p1.set_ylabel(r"$P_{\mathrm{3D}}$ (% of S1)", fontsize=6.6)
    ax_p1.set_ylim(-5, 112)
    ax_p1.set_xlim(x_lo_par, 102.5)
    ax_p1.set_xticklabels([])

    ax_p2.axhline(0.0, color=TEXT_SUBTLE, ls="--", lw=0.55, zorder=1)
    ax_p2.set_title(r"(d) $\alpha_{\mathrm{cap}}$ Trade-off: $\Delta$MVAR vs. VPR", fontsize=7.0, fontweight="bold", pad=2.5)
    ax_p2.set_ylabel(r"$\Delta$MVAR vs. S1", fontsize=6.6)
    ax_p2.set_xlabel("Vertical Pillar Retention VPR (%)", fontsize=6.6)
    ax_p2.set_xlim(x_lo_par, 102.5)

    # Zero-overlap legends cleanly in bottom margin beneath x-axis
    cap_handles = [Line2D([0], [0], color=cap_colors[c], marker="o", ls="none", ms=3.8, label=f"{int(c)}°") for c in caps]
    ds_handles = [Line2D([0], [0], color=TEXT_MUTED, marker=ds_markers.get(ds, "o"), ls="none", ms=3.6, label=DATASET_LABELS[ds].split(" ")[0]) for ds in par_ds]
    fig.legend(handles=cap_handles, ncol=5, frameon=False, fontsize=6.5, loc="lower center", bbox_to_anchor=(0.76, 0.048), handletextpad=0.15, columnspacing=0.65)
    fig.legend(handles=ds_handles, ncol=4, frameon=False, fontsize=6.5, loc="lower center", bbox_to_anchor=(0.76, 0.004), handletextpad=0.15, columnspacing=0.65)

    audit["anticobweb_oob"] = {"dataset": dataset, "max_oob": round(oob_res["max_oob"], 4), "rho_b": round(rbu, 4)}
    save_pdf_and_png(fig, out_stem.with_suffix(".pdf"), out_stem.with_suffix(".png"))


# ---------------------------------------------------------------------------
# Figure 5: Zero-Origin Ablation Δ Dot / Dumbbell Plot (7.00 in & 3.33 in)
# ---------------------------------------------------------------------------
ABL_VARIANTS = [
    ("ablation_wo_chimney_clustering", "w/o Clustering"),
    ("ablation_wo_terraced_init", "w/o Terraced Init"),
    ("ablation_wo_parallel_coherence", "w/o Parallel Coh."),
    ("ablation_wo_polyline_smoothness", "w/o Smoothness"),
    ("ablation_wo_3d_piercing", "w/o 3D Piercing"),
    ("ablation_wo_vertical_sparsity", "w/o Vert. Sparsity"),
]


def _plot_ablation_delta_impl(bundle: ExperimentBundle, out_stem: Path, *, single_col: bool) -> None:
    ds_list = bundle.available_ablation_datasets()
    ds_colors = {
        "marseille_fixed": "#a3a86b",
        "dblp_tvcg": "#4f8f7d",
        "dblp_tpami_2020": "#1d4ed8",
        "vispubdata_2010_2021_lcc": "#c97b5d",
    }
    ds_markers = {
        "marseille_fixed": "o",
        "dblp_tvcg": "s",
        "dblp_tpami_2020": "^",
        "vispubdata_2010_2021_lcc": "D",
    }

    if single_col:
        metrics = [
            ("mvar_mean", "mvar", r"$\Delta$MVAR", "abs"),
            ("pen_3d_inclusive_mean", "pen_3d_inclusive", r"$\Delta P_{\mathrm{3D}}$", "abs"),
        ]
        fig = plt.figure(figsize=(VGTC_COL_WIDTH_IN, 2.80), facecolor=BG_WHITE)
        gs = gridspec.GridSpec(1, 2, figure=fig, wspace=0.14, left=0.31, right=0.97, top=0.80, bottom=0.19)
    else:
        metrics = [
            ("mvar_mean", "mvar", r"$\Delta$MVAR (↓ worse)", "abs"),
            ("pen_3d_inclusive_mean", "pen_3d_inclusive", r"$\Delta P_{\mathrm{3D}}$ (↑ worse)", "abs"),
            ("x_pil_25d_mean", "x_pil_25d", r"$\Delta X_{\mathrm{pil}}$ (↑ worse)", "abs"),
            ("beta_mean_deg_mean", "beta_mean_deg", r"$\Delta \beta_{\mathrm{mean}}$ (°)", "abs"),
        ]
        fig = plt.figure(figsize=(VGTC_FULL_WIDTH_IN, 2.25), facecolor=BG_WHITE)
        gs = gridspec.GridSpec(1, 4, figure=fig, wspace=0.18, left=0.145, right=0.985, top=0.79, bottom=0.20)

    y_pos = np.arange(len(ABL_VARIANTS))[::-1].astype(np.float64)
    offsets = np.linspace(-0.20, 0.20, max(1, len(ds_list))) if len(ds_list) > 1 else [0.0]

    for mi, (col_agg, col_run, xlbl, _) in enumerate(metrics):
        ax = fig.add_subplot(gs[0, mi])
        ax.axvline(0.0, color=INK, lw=0.75, ls="--", zorder=2)
        ax.grid(True, axis="y", color=GRID_LIGHT, lw=0.45, zorder=0)
        ax.grid(True, axis="x", color=GRID_LIGHT, lw=0.40, ls=":", zorder=0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        for di, ds in enumerate(ds_list):
            f_map = bundle.abl_seed_map(ds, "ablation_full", col_agg, col_run)
            if not f_map:
                continue
            f_med = statistics.median(f_map.values())
            col = ds_colors.get(ds, COL_CONV)
            mk = ds_markers.get(ds, "o")
            off = float(offsets[di])

            for yi, (vk, _) in zip(y_pos, ABL_VARIANTS):
                v_map = bundle.abl_seed_map(ds, vk, col_agg, col_run)
                if not v_map:
                    continue
                common = sorted(set(v_map) & set(f_map))
                deltas = [v_map[s] - f_map[s] for s in common] if common else [v - f_med for v in v_map.values()]
                d_med = statistics.median(deltas)
                y_cur = yi + off
                # Dumbbell stem strictly from ZERO origin (paired same-seed deltas!)
                ax.plot([0.0, d_med], [y_cur, y_cur], color=col, lw=0.95, alpha=0.80, zorder=3)
                if len(deltas) > 1:
                    q_lo, q_hi = np.quantile(deltas, [0.25, 0.75])
                    ax.plot([q_lo, q_hi], [y_cur, y_cur], color=col, lw=2.0, alpha=0.35, zorder=3)
                    ax.scatter(deltas, [y_cur] * len(deltas), s=6, color=col, marker=mk, alpha=0.35, lw=0, zorder=4)
                ax.scatter([d_med], [y_cur], s=18, color=col, marker=mk, edgecolor="#ffffff", lw=0.35, zorder=5)

        ax.set_yticks(y_pos)
        if mi == 0:
            ax.set_yticklabels([vl for _, vl in ABL_VARIANTS], fontsize=6.6)
        else:
            ax.set_yticklabels([])
            ax.tick_params(axis="y", left=False)
        ax.set_xlabel(xlbl, fontsize=6.6)
        ax.tick_params(axis="x", labelsize=6.5)

    handles = [
        Line2D([0], [0], color=ds_colors.get(ds, COL_CONV), marker=ds_markers.get(ds, "o"), lw=1.0, ms=4.0, label=DATASET_LABELS.get(ds, ds))
        for ds in ds_list
    ]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.55 if single_col else 0.52, 0.965), ncol=len(handles), frameon=False, fontsize=6.5, columnspacing=1.0)
    save_pdf_and_png(fig, out_stem.with_suffix(".pdf"), out_stem.with_suffix(".png"))


# ---------------------------------------------------------------------------
# Audit Sheet A: All 4 Representative Datasets x 3 Stages (7.00 x 5.30 in)
# ---------------------------------------------------------------------------
def plot_all4_3stage_overview(bundle: ExperimentBundle, out_stem: Path) -> None:
    ds_list = bundle.available_core_datasets()
    cols = [
        ("conventional_25d", "Conv. 2.5D", TEXT_MUTED),
        ("proposed_vertical", "Stage 1 Vertical", COL_STAGE1),
        ("proposed_selective_oblique", "Stage 2 Selective Oblique", COL_STAGE2),
    ]
    # Individual height ratios per dataset (NO shared row ylim!)
    h_ratios = []
    row_lims: list[tuple[tuple[float, float], tuple[float, float]]] = []
    row_lays: list[list[dict[str, Any]]] = []
    for ds in ds_list:
        seed = bundle.pick_rep_seed(ds)
        dv = bundle.delta_vis(ds)
        lays = [bundle.load_layout(ds, m, seed) for m, _, _ in cols]
        xl, yl = compute_tight_25d_limits(lays, dv, include_slab_labels=True, pad_x_frac=0.018, pad_y_frac=0.022, right_label_frac=0.118)
        aspect = (yl[1] - yl[0]) / max(1e-6, xl[1] - xl[0])
        h_ratios.append(max(0.72, min(1.35, aspect)))
        row_lims.append((xl, yl))
        row_lays.append(lays)

    fig = plt.figure(figsize=(VGTC_FULL_WIDTH_IN, 5.30), facecolor=BG_WHITE)
    outer = gridspec.GridSpec(len(ds_list), 1, figure=fig, height_ratios=h_ratios, hspace=0.18, left=0.032, right=0.992, top=0.915, bottom=0.015)
    _add_shared_layer_legend(fig, y=0.988, ncol=5)

    for ri, ds in enumerate(ds_list):
        dv = bundle.delta_vis(ds)
        xl, yl = row_lims[ri]
        gs_r = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[ri], wspace=0.015)
        for ci, (mkey, clbl, tcol) in enumerate(cols):
            ax = fig.add_subplot(gs_r[0, ci])
            row = bundle.main_map[(ds, mkey)]
            p3d = int(round(_row_float(row, "pen_3d_inclusive_mean")))
            mv = _row_float(row, "mvar_mean")
            rmed = _row_float(row, "r_med_pt_mean")
            sub = f"MVAR={mv:.3f}, r={rmed:.2f}pt" if ci == 0 else f"$P_{{3D}}$={p3d:,}, MVAR={mv:.3f}"
            render_25d_panel_v6(
                ax, row_lays[ri][ci], delta_vis=dv, fixed_xlim=xl, fixed_ylim=yl,
                show_slabs=True, title=clbl if ri == 0 else "", title_color=tcol,
                callout_text=sub, callout_pos=(0.03, 0.96),
            )
            if ci == 0:
                ax.text(-0.04, 0.5, DATASET_LABELS.get(ds, ds), transform=ax.transAxes, rotation=90, va="center", ha="right", fontsize=6.9, fontweight="bold", color=INK)

    save_pdf_and_png(fig, out_stem.with_suffix(".pdf"), out_stem.with_suffix(".png"))


# ---------------------------------------------------------------------------
# Audit Sheet B: All 4 Datasets Fixed-Frame Anti-Cobweb Check (7.00 x 4.30 in)
# ---------------------------------------------------------------------------
def plot_all4_cobweb_fixedframe(bundle: ExperimentBundle, out_stem: Path) -> None:
    ds_list = [d for d in bundle.available_core_datasets() if bundle.has_method(d, "unconstrained_oblique")]
    any_oob = False
    for ds in ds_list[:4]:
        uc_chk = bundle.load_layout(ds, "unconstrained_oblique", bundle.pick_rep_seed(ds))
        _, _, uc_r = extract_layer_clean_rings(uc_chk, extract_layers(uc_chk))
        if any((pts < 0.0).any() or (pts > 1.0).any() for _, _, _, pts in uc_r):
            any_oob = True
            break

    fig = plt.figure(figsize=(VGTC_FULL_WIDTH_IN, 4.45), facecolor=BG_WHITE)
    outer = gridspec.GridSpec(2, 2, figure=fig, hspace=0.30, wspace=0.10, left=0.015, right=0.985, top=0.87, bottom=0.025)
    _add_shared_layer_legend(fig, y=0.988, ncol=6, include_oob=any_oob)

    for di, ds in enumerate(ds_list[:4]):
        seed = bundle.pick_rep_seed(ds)
        dv = bundle.delta_vis(ds)
        s2_lay = bundle.load_layout(ds, "proposed_selective_oblique", seed)
        uc_lay = bundle.load_layout(ds, "unconstrained_oblique", seed)
        r2 = bundle.main_map[(ds, "proposed_selective_oblique")]
        ru = bundle.main_map[(ds, "unconstrained_oblique")]
        xl_f, yl_f = compute_tight_25d_limits([s2_lay], dv, xy_bbox=None, include_slab_labels=True, pad_x_frac=0.04, pad_y_frac=0.04, right_label_frac=0.145)

        gs_c = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[di // 2, di % 2], wspace=0.04)
        ax_l = fig.add_subplot(gs_c[0, 0])
        render_25d_panel_v6(
            ax_l, s2_lay, delta_vis=dv, fixed_xlim=xl_f, fixed_ylim=yl_f,
            show_slabs=True, title="Selective Oblique",
            title_color=COL_STAGE2,
            callout_text=f"$X_{{pil}}$={_row_float(r2,'x_pil_25d_mean'):,.0f}, VPR={100*_row_float(r2,'vpr_mean'):.0f}%",
            spine_color=COL_STAGE2, spine_lw=0.60,
        )
        rbu = _row_float(ru, "rho_b_mean")
        ax_r = fig.add_subplot(gs_c[0, 1])
        render_25d_panel_v6(
            ax_r, uc_lay, delta_vis=dv, fixed_xlim=xl_f, fixed_ylim=yl_f,
            show_slabs=True, clip_to_unit_box=True,
            oob_callout_text=(f"stretch: $\\rho_B$={rbu:.2f}" if rbu > 1.05 else None),
            alpha_ref_deg=75.0, title="Unconstrained",
            title_color=COL_UNCONSTR,
            callout_text=f"$X_{{pil}}$={_row_float(ru,'x_pil_25d_mean'):,.0f}, VPR={100*_row_float(ru,'vpr_mean'):.0f}%",
            spine_color=COL_UNCONSTR, spine_lw=0.60,
        )
        bl, br = ax_l.get_position(), ax_r.get_position()
        fig.text(
            0.5 * (bl.x0 + br.x1),
            max(bl.y1, br.y1) + 0.036,
            DATASET_LABELS[ds],
            ha="center",
            va="bottom",
            fontsize=7.3,
            fontweight="bold",
            color=INK,
        )

    save_pdf_and_png(fig, out_stem.with_suffix(".pdf"), out_stem.with_suffix(".png"))


# ---------------------------------------------------------------------------
# Audit Sheet C: Zero-Origin & Log-Axis Dot/Lollipop Metrics (7.00 x 2.35 in)
# (NO symlog bars, NO truncated barh, NO twinx!)
# ---------------------------------------------------------------------------
def plot_metrics_lollipop(bundle: ExperimentBundle, out_stem: Path) -> None:
    ds_list = bundle.available_core_datasets()
    order = (
        "conventional_25d",
        "proposed_fixedxy",
        "proposed_fixed_xy",
        "proposed_anchored_025",
        "proposed_anchored_25d",
        "proposed_vertical",
        "proposed_selective_oblique",
        "unconstrained_oblique",
    )
    method_keys = [m for m in order if any(bundle.has_method(d, m) for d in ds_list)]

    fig = plt.figure(figsize=(VGTC_FULL_WIDTH_IN, 2.50 if len(method_keys) > 4 else 2.35), facecolor=BG_WHITE)
    top_pad = 0.74 if len(method_keys) > 4 else 0.78
    gs = gridspec.GridSpec(1, 4, figure=fig, wspace=0.31, left=0.068, right=0.985, top=top_pad, bottom=0.20)

    panels = [
        ("mvar_mean", "mvar", "(a) MVAR (↑)", False, (0.0, 1.0)),
        ("r_med_pt_mean", "r_med_pt", r"(b) $r_{\mathrm{med}}$ (pt, ↑)", False, (0.0, 5.8)),
        ("pen_3d_inclusive_mean", "pen_3d_inclusive", r"(c) $P_{\mathrm{3D}}$ (log, ↓)", True, None),
        ("x_pil_25d_mean", "x_pil_25d", r"(d) $X_{\mathrm{pil}}$ (log, ↓)", True, None),
    ]
    x_base = np.arange(len(ds_list), dtype=np.float64)
    offs = np.linspace(-0.30, 0.30, len(method_keys)) if len(method_keys) > 1 else [0.0]

    for pi, (col_agg, col_run, title, use_log, ylim_fix) in enumerate(panels):
        ax = fig.add_subplot(gs[0, pi])
        ax.grid(True, axis="y", color=GRID_LIGHT, lw=0.45, ls="--", zorder=0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        for mi, mkey in enumerate(method_keys):
            _, col, mk = METHOD_DISPLAY[mkey]
            for di, ds in enumerate(ds_list):
                vals = bundle.metric_values(ds, mkey, col_agg, col_run)
                if not vals:
                    continue
                x = float(x_base[di] + offs[mi])
                med = statistics.median(vals)
                if use_log:
                    y_draw = max(0.76, med)
                    if med > 0:
                        ax.plot([x, x], [0.76, y_draw], color=col, lw=0.75, alpha=0.55, zorder=2)
                    ax.scatter([x], [y_draw], s=18 if med > 0 else 12, color=col, marker=mk if med > 0 else "v", edgecolor="#ffffff", lw=0.35, zorder=4)
                else:
                    ax.plot([x, x], [0.0, med], color=col, lw=0.75, alpha=0.55, zorder=2)
                    if len(vals) > 1:
                        ax.scatter([x] * len(vals), vals, s=5, color=col, alpha=0.35, lw=0, zorder=3)
                    ax.scatter([x], [med], s=18, color=col, marker=mk, edgecolor="#ffffff", lw=0.35, zorder=4)

        if use_log:
            ax.set_yscale("log")
            ax.axhline(0.95, color=GRID_MID, lw=0.5, ls=":", zorder=1)
            ax.set_ylim(0.66, None)
            ax.set_title(title + " (▼=0)", fontsize=6.8, fontweight="bold", pad=4.0)
        elif ylim_fix is not None:
            ax.set_ylim(*ylim_fix)
            ax.set_title(title, fontsize=7.0, fontweight="bold", pad=4.0)
        else:
            ax.set_title(title, fontsize=7.0, fontweight="bold", pad=4.0)
        short_tick = {
            "marseille_fixed": "Mars.",
            "dblp_tvcg": "TVCG",
            "dblp_tpami_2020": "TPAMI",
            "vispubdata_2010_2021_lcc": "Vispub",
        }
        ax.set_xticks(x_base)
        ax.set_xticklabels([short_tick.get(d, DATASET_LABELS[d]) for d in ds_list], fontsize=6.5)
        ax.tick_params(axis="y", labelsize=6.5)

    handles = [Line2D([0], [0], color=METHOD_DISPLAY[m][1], marker=METHOD_DISPLAY[m][2], lw=1.0, ms=4.0, label=METHOD_DISPLAY[m][0]) for m in method_keys]
    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.52, 0.98),
        ncol=3 if len(handles) > 4 else len(handles),
        frameon=False,
        fontsize=6.5,
        columnspacing=1.15,
    )
    save_pdf_and_png(fig, out_stem.with_suffix(".pdf"), out_stem.with_suffix(".png"))


# ---------------------------------------------------------------------------
# Audit Sheet D: CVD Palette Orthogonality Proof (7.00 x 1.95 in)
# ---------------------------------------------------------------------------
def plot_cvd_check(out_stem: Path, *, audit: dict[str, Any]) -> None:
    dists = min_cvd_rgb_distance()
    audit["cvd_min_rgb_distance"] = {k: round(v, 4) for k, v in dists.items()}

    fig, axes = plt.subplots(1, 3, figsize=(VGTC_FULL_WIDTH_IN, 1.95), facecolor=BG_WHITE)
    fig.subplots_adjust(left=0.02, right=0.98, top=0.80, bottom=0.14, wspace=0.10)

    labels = ["Low\nSage", "Mid\nOlive", "Mid\nSand", "High\nTerra.", "Vert.\nSlate", "Obl.\nSky", "Obl.\nRoyal"]
    hexes = list(POLY_LAYER_STOPS) + [VERTICAL_SLATE, OBLIQUE_BLUE_LOW, OBLIQUE_BLUE_HIGH]

    for ax, mode, mtitle in zip(axes, ("normal", "deuteranopia", "protanopia"), ("Normal Vision", "Deuteranopia", "Protanopia")):
        ax.set_xlim(-0.5, len(hexes) - 0.5)
        ax.set_ylim(-0.3, 1.45)
        ax.axis("off")
        for i, (hx, lb) in enumerate(zip(hexes, labels)):
            rgb = to_rgba(hx)[:3] if mode == "normal" else simulate_cvd_hex(hx, mode)
            if i < 4:
                ax.add_patch(Rectangle((i - 0.38, 0.25), 0.76, 0.65, facecolor=(*rgb, 0.35), edgecolor=(rgb[0] * 0.62, rgb[1] * 0.62, rgb[2] * 0.62, 0.90), lw=0.85))
                # Draw crossing oblique royal blue with white halo right over polygon!
                o_rgb = to_rgba(OBLIQUE_BLUE_HIGH)[:3] if mode == "normal" else simulate_cvd_hex(OBLIQUE_BLUE_HIGH, mode)
                ax.plot([i - 0.30, i + 0.30], [0.30, 0.85], color="#ffffff", lw=2.3, alpha=0.85, solid_capstyle="round")
                ax.plot([i - 0.30, i + 0.30], [0.30, 0.85], color=o_rgb, lw=1.1, solid_capstyle="round")
            else:
                ax.add_patch(Rectangle((i - 0.38, 0.25), 0.76, 0.65, facecolor=rgb, edgecolor="#ffffff", lw=0.4))
            ax.text(i, 0.16, lb, ha="center", va="top", fontsize=6.5, color=INK)
        ax.set_title(f"{mtitle} (min d={dists[mode]:.2f})", fontsize=7.0, fontweight="bold", pad=3.0)

    save_pdf_and_png(fig, out_stem.with_suffix(".pdf"), out_stem.with_suffix(".png"))


# ---------------------------------------------------------------------------
# CLI Entry Point
# ---------------------------------------------------------------------------
def main() -> None:
    parser = argparse.ArgumentParser(description="Render VGTC-native Phase 6B visual figures (PDF + 300 dpi PNG).")
    parser.add_argument(
        "--exp-dir",
        type=Path,
        default=ROOT / "results" / "experiments" / "visnotes_rev6_bench_01",
        help="Input experiment results directory (read-only).",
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
        choices=("teaser", "method", "inset", "cobweb", "ablation", "all4", "all4cobweb", "lollipop", "cvd"),
        default=None,
        help="Optional subset of figures to render.",
    )
    parser.add_argument(
        "--teaser-dataset",
        type=str,
        default="dblp_tpami_2020",
        help="Dataset key for teaser figure.",
    )
    args = parser.parse_args()

    setup_vgtc_rcparams(base_pt=7.0)
    exp_dir = args.exp_dir.resolve()
    out_dir = (exp_dir / "figures") if args.out_dir is None else args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    selected = set(args.only) if args.only else {"teaser", "method", "inset", "cobweb", "ablation", "all4", "all4cobweb", "lollipop", "cvd"}
    bundle = ExperimentBundle(exp_dir)
    audit: dict[str, Any] = {"exp_dir": str(exp_dir), "out_dir": str(out_dir)}

    if "teaser" in selected and bundle.has_method(args.teaser_dataset, "proposed_selective_oblique"):
        plot_teaser_unfolding(bundle, out_dir / "teaser-vertical-to-oblique-unfolding", dataset=args.teaser_dataset, audit=audit)
        print("[ok] teaser-vertical-to-oblique-unfolding")
    if "method" in selected:
        plot_method_anatomy(out_dir / "method-two-stage-oblique-pipeline")
        print("[ok] method-two-stage-oblique-pipeline")
    if "inset" in selected:
        plot_inset_and_zslice_comparison(bundle, out_dir / "visual-comparison-inset-and-slice", audit=audit)
        print("[ok] visual-comparison-inset-and-slice")
    if "cobweb" in selected and bundle.has_method(args.teaser_dataset, "unconstrained_oblique"):
        plot_anticobweb_and_pareto(bundle, out_dir / "anti-cobweb-and-pareto", dataset=args.teaser_dataset, audit=audit)
        print("[ok] anti-cobweb-and-pareto")
    if "ablation" in selected and bundle.available_ablation_datasets():
        _plot_ablation_delta_impl(bundle, out_dir / "ablation-delta-and-metrics", single_col=False)
        _plot_ablation_delta_impl(bundle, out_dir / "ablation-delta-singlecol", single_col=True)
        print("[ok] ablation-delta-and-metrics + singlecol")
    if "all4" in selected:
        plot_all4_3stage_overview(bundle, out_dir / "rev6-all4-3stage")
        print("[ok] rev6-all4-3stage")
    if "all4cobweb" in selected:
        plot_all4_cobweb_fixedframe(bundle, out_dir / "rev6-all4-cobweb-fixedframe")
        print("[ok] rev6-all4-cobweb-fixedframe")
    if "lollipop" in selected:
        plot_metrics_lollipop(bundle, out_dir / "rev6-metrics-lollipop")
        print("[ok] rev6-metrics-lollipop")
    if "cvd" in selected:
        plot_cvd_check(out_dir / "rev6-cvd-check", audit=audit)
        print("[ok] rev6-cvd-check")

    audit_path = out_dir / "rev6_render_audit.json"
    if args.only and audit_path.is_file():
        try:
            merged = json.loads(audit_path.read_text(encoding="utf-8"))
            merged.update(audit)
            audit = merged
        except Exception:
            pass
    audit_path.write_text(json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[ok] wrote {audit_path}")


if __name__ == "__main__":
    main()
