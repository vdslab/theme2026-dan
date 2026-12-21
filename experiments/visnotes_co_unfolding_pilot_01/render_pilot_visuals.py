#!/usr/bin/env python3
"""Fixed-Step WYSIWYG & 2D Top-Down Visual Comparison Renderer for visnotes_co_unfolding_pilot_01.

Generates 4 publication-grade PNG figures strictly from saved verified Phase 2 pilot
data (`results/experiments/visnotes_co_unfolding_pilot_01/`):
  1. topdown_xy_unfolding_4datasets.png
     - 4 datasets x 4 columns on identical fixed padded canvas frame D_pad:
       Initial 2D (FixedXY, tau=0) vs Blind-XY-Unfold (Free) vs
       Proposed Bounded (tau=0.25) vs Proposed Free (tau=inf),
       with thinned displacement flow arrows and |C|, |C_W0|, K, MVAR, max|dp|, Span/medA annotations.
  2. comparison_25d_marseille_tvcg.png
     - 2 core active datasets (Marseilles '13, DBLP-TVCG '15-'17) x 5 stages:
       Legacy-4Dir -> FixedXY -> Blind Free -> Proposed Bounded (0.25) -> Proposed Free (inf)
       under identical fixed delta_vis(K_ref), identical camera (el=35, az=45),
       shared axis bounds, layer_multi soft multi-color (zero red flooding), and Z-height rails.
  3. comparison_25d_largescale_zslice.png
     - 2 large dense datasets (DBLP-TPAMI '13-'20, Vispubdata '10-'21 LCC) x 4 columns:
       FixedXY Full vs Proposed Full + FixedXY 5-Layer Z-Slice vs Proposed 5-Layer Z-Slice.
       For Vispubdata, shows best bounded operating point tau=0.40 (K=33, MVAR=0.6265, MVAR_w5=0.8004, B=5815)
       while explicitly documenting the tau=inf carry_prev_repaired regression.
  4. continuous_pareto_and_ablation.png
     - 6-point continuous tau in {0.00, 0.06, 0.15, 0.25, 0.40, inf} Pareto curves
       (Proposed vs non-strawman Blind-XY-Unfold: K & max|dp|, MVAR/CVR80/MVAR_w5)
       plus single-removal component ablation across 3 targets (paired K + MVAR/MVAR_w5 bars).
"""

from __future__ import annotations

import argparse
import csv
from itertools import groupby
import json
import math
from pathlib import Path
import sys
from typing import Any

import matplotlib

matplotlib.use("Agg")
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import LinearSegmentedColormap, to_rgba
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Patch, Polygon as MplPolygon, Rectangle
import matplotlib.pyplot as plt
import numpy as np
from shapely.geometry import Point, Polygon

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_co_unfolding_diag import DEFAULT_PAD_RATIO, compute_padded_canvas
from experiments.visnotes_visibility import (
    PROJ_ELEVATION,
    evaluate_z_slice_window_visibility,
    extract_layers,
    projection_matrix,
)

RENDER_AZIMUTH = 45.0
RENDER_ELEVATION = PROJ_ELEVATION

# Palette synchronized with viewer_visnotes.js (LAYER_MULTI_STOPS)
INK = "#0f172a"
TITLE_BLACK = "#000000"
MUTED = "#475569"
LIGHT_MUTED = "#64748b"
GRID = "#cbd5e1"
LIGHT_GRID = "#e2e8f0"
PLINTH_FILL = "#f8fafc"
PLINTH_EDGE = "#cbd5e1"

BLUE = "#0072B2"
TEAL = "#0d9488"
INDIGO = "#6366f1"
PURPLE = "#7c3aed"
AMBER = "#d97706"
CRIMSON = "#be123c"
PIERCE_COLOR = "#ea580c"
GHOST_VEC_COLOR = "#0284c7"
SLATE = "#64748b"
SOFT_BG = "#f1f5f9"

LAYER_MULTI_CMAP = LinearSegmentedColormap.from_list(
    "layer_soft_multi",
    ["#0d9488", "#0284c7", "#2563eb", "#6366f1", "#a855f7", "#d97706"],
)

RAW_INPUT_PATHS: dict[str, Path] = {
    "dblp_tvcg": ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tvcg.json",
    "marseille_fixed": ROOT / "experiments" / "visnotes_revision_01" / "data" / "marseille_fixed.json",
    "dblp_tpami_2020": ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami_2020.json",
    "vispubdata_2010_2021_lcc": ROOT / "experiments" / "visnotes_scale_1k_bench_01" / "data" / "vispubdata_2010_2021_lcc.json",
}


def setup_rcparams() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "mathtext.fontset": "dejavusans",
            "axes.edgecolor": GRID,
            "axes.linewidth": 0.8,
            "xtick.color": INK,
            "ytick.color": INK,
            "text.color": INK,
            "figure.facecolor": "#ffffff",
            "axes.facecolor": "#ffffff",
            "savefig.facecolor": "#ffffff",
        }
    )


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8-sig"))


def ref_norm_params(ref_data: dict[str, Any]) -> tuple[np.ndarray, float]:
    pts = np.asarray([(float(n["x"]), float(n["y"])) for n in ref_data["nodes"]], dtype=np.float64)
    center = (pts.max(axis=0) + pts.min(axis=0)) / 2.0
    span = float(max(np.ptp(pts, axis=0))) or 1.0
    return center, span


def padded_canvas_norm(ref_data: dict[str, Any], pad_ratio: float = DEFAULT_PAD_RATIO) -> tuple[float, float, float, float, float, float, float, float]:
    """Return normalized (pad_xmin, pad_xmax, pad_ymin, pad_ymax, init_xmin, init_xmax, init_ymin, init_ymax)."""
    pts = np.asarray([(float(n["x"]), float(n["y"])) for n in ref_data["nodes"]], dtype=np.float64)
    center, span = ref_norm_params(ref_data)
    cbox = compute_padded_canvas(pts, pad_ratio=pad_ratio)
    px0 = (cbox.xmin - float(center[0])) / span
    px1 = (cbox.xmax - float(center[0])) / span
    py0 = (cbox.ymin - float(center[1])) / span
    py1 = (cbox.ymax - float(center[1])) / span
    ix0 = (float(pts[:, 0].min()) - float(center[0])) / span
    ix1 = (float(pts[:, 0].max()) - float(center[0])) / span
    iy0 = (float(pts[:, 1].min()) - float(center[1])) / span
    iy1 = (float(pts[:, 1].max()) - float(center[1])) / span
    return px0, px1, py0, py1, ix0, ix1, iy0, iy1


def project_pts(
    xy_norm: np.ndarray,
    height_vals: np.ndarray | float,
    delta_vis: float,
    azimuth: float = RENDER_AZIMUTH,
    elevation: float = RENDER_ELEVATION,
) -> np.ndarray:
    a, b, d, e, z_step = projection_matrix(azimuth, elevation, delta_vis)
    px = a * xy_norm[:, 0] + b * xy_norm[:, 1]
    py = d * xy_norm[:, 0] + e * xy_norm[:, 1] + np.asarray(height_vals, dtype=np.float64) * z_step
    return np.column_stack([px, py])


def get_layer_heights(data: dict[str, Any], layers: np.ndarray) -> np.ndarray:
    k_count = int(layers.max()) + 1 if len(layers) else 0
    raw = data.get("layer_heights")
    if isinstance(raw, list) and len(raw) >= k_count and k_count > 0:
        return np.asarray(raw[:k_count], dtype=np.float64)
    return np.arange(k_count, dtype=np.float64)


def layer_multi_rgba(
    layer_val: int,
    k_count: int,
    *,
    fill_alpha: float,
    edge_alpha: float,
    z_slice: tuple[int, int] | None = None,
) -> tuple[tuple[float, float, float, float], tuple[float, float, float, float]]:
    if z_slice is not None and z_slice[1] > z_slice[0]:
        t = float(np.clip((layer_val - z_slice[0]) / float(z_slice[1] - z_slice[0]), 0.0, 1.0))
    else:
        t = (float(layer_val) / float(max(1, k_count - 1))) if k_count > 1 else 0.45
    fc = LAYER_MULTI_CMAP(t)
    ec = (max(0.0, fc[0] * 0.45), max(0.0, fc[1] * 0.45), max(0.0, fc[2] * 0.45), edge_alpha)
    return (fc[0], fc[1], fc[2], fill_alpha), ec


def extract_initial_xy_array(data: dict[str, Any], ref_data: dict[str, Any] | None) -> np.ndarray | None:
    nodes = data.get("nodes", ())
    init_nodes = data.get("initial_nodes")
    if isinstance(init_nodes, list) and len(init_nodes) == len(nodes):
        arr = []
        for item in init_nodes:
            if isinstance(item, (list, tuple)) and len(item) >= 2:
                arr.append((float(item[0]), float(item[1])))
            elif isinstance(item, dict) and "x" in item and "y" in item:
                arr.append((float(item["x"]), float(item["y"])))
        if len(arr) == len(nodes):
            return np.asarray(arr, dtype=np.float64)
    if ref_data is not None:
        ref_map = {n["id"]: (float(n["x"]), float(n["y"])) for n in ref_data["nodes"]}
        return np.asarray([ref_map[n["id"]] for n in nodes], dtype=np.float64)
    return None


def compute_shared_limits(
    layouts: list[dict[str, Any]],
    ref_data: dict[str, Any],
    delta_vis: float,
    *,
    z_slice: tuple[int, int] | None = None,
    include_z_rail: bool = True,
) -> tuple[tuple[float, float], tuple[float, float]]:
    """Compute shared 2.5D projected limits spanning D_pad and all provided layouts."""
    center, span = ref_norm_params(ref_data)
    px0, px1, py0, py1, *_ = padded_canvas_norm(ref_data)
    x0, x1, y0, y1 = px0, px1, py0, py1
    for data in layouts:
        xy = (np.asarray([(float(n["x"]), float(n["y"])) for n in data["nodes"]], dtype=np.float64) - center) / span
        x0 = min(x0, float(xy[:, 0].min()))
        x1 = max(x1, float(xy[:, 0].max()))
        y0 = min(y0, float(xy[:, 1].min()))
        y1 = max(y1, float(xy[:, 1].max()))

    pad_x = max(0.02, 0.03 * (x1 - x0))
    pad_y = max(0.02, 0.03 * (y1 - y0))
    rect_n = np.array(
        [[x0 - pad_x, y0 - pad_y], [x1 + pad_x, y0 - pad_y], [x1 + pad_x, y1 + pad_y], [x0 - pad_x, y1 + pad_y]],
        dtype=np.float64,
    )

    pts_all: list[np.ndarray] = []
    max_h = 0.0
    for data in layouts:
        layers = extract_layers(data) if all("layer" in e for e in data["hyperedges"]) else np.zeros(len(data["hyperedges"]), dtype=np.int64)
        heights = get_layer_heights(data, layers)
        if len(heights):
            max_h = max(max_h, float(heights[-1]))
        h_lo = float(heights[min(z_slice[0], len(heights) - 1)]) if (z_slice is not None and len(heights)) else 0.0
        h_hi = float(heights[min(z_slice[1], len(heights) - 1)]) if (z_slice is not None and len(heights)) else (float(heights[-1]) if len(heights) else 0.0)
        pts_all.append(project_pts(rect_n, 0.0, delta_vis))
        pts_all.append(project_pts(rect_n, h_lo, delta_vis))
        pts_all.append(project_pts(rect_n, h_hi, delta_vis))
        if z_slice is None and len(heights):
            pts_all.append(project_pts(rect_n, float(heights[-1]), delta_vis))

    merged = np.vstack(pts_all)
    xmin, xmax = float(merged[:, 0].min()), float(merged[:, 0].max())
    ymin, ymax = float(merged[:, 1].min()), float(merged[:, 1].max())
    dx = max(0.05, xmax - xmin)
    dy = max(0.05, ymax - ymin)
    rail_pad = 0.27 * dx if (include_z_rail and max_h > 0.0) else 0.04 * dx
    return (xmin - 0.035 * dx, xmax + rail_pad), (ymin - 0.035 * dy, ymax + 0.055 * dy)


def render_topdown_2d_panel(
    ax: plt.Axes,
    data: dict[str, Any],
    *,
    ref_data: dict[str, Any],
    show_flow: bool = False,
    max_flow_arrows: int = 85,
    title: str = "",
    title_color: str = TITLE_BLACK,
    subtitle: str = "",
    accent_color: str = GRID,
) -> None:
    """Render 2D top-down unfolding view inside identical fixed padded canvas frame D_pad."""
    center, span = ref_norm_params(ref_data)
    px0, px1, py0, py1, ix0, ix1, iy0, iy1 = padded_canvas_norm(ref_data)

    nodes = data["nodes"]
    edges = data["hyperedges"]
    node_idx = {n["id"]: i for i, n in enumerate(nodes)}
    xy_raw = np.asarray([(float(n["x"]), float(n["y"])) for n in nodes], dtype=np.float64)
    xy_norm = (xy_raw - center) / span
    layers = extract_layers(data) if all("layer" in e for e in edges) else np.zeros(len(edges), dtype=np.int64)
    k_count = int(layers.max()) + 1 if len(layers) else 1

    # Subtle canvas background & fixed D_pad frame
    ax.add_patch(
        Rectangle(
            (px0, py0),
            px1 - px0,
            py1 - py0,
            facecolor="#fcfdff",
            edgecolor="#475569",
            linewidth=1.15,
            linestyle="--",
            zorder=1.0,
        )
    )
    # Initial bounding box reference (very subtle dotted guide)
    ax.add_patch(
        Rectangle(
            (ix0, iy0),
            ix1 - ix0,
            iy1 - iy0,
            facecolor="none",
            edgecolor="#cbd5e1",
            linewidth=0.75,
            linestyle=":",
            zorder=1.2,
        )
    )
    # Subtle 4x4 internal grid inside D_pad
    grid_segs = []
    for t in (0.25, 0.5, 0.75):
        gx = px0 + t * (px1 - px0)
        gy = py0 + t * (py1 - py0)
        grid_segs.append(np.array([[gx, py0], [gx, py1]]))
        grid_segs.append(np.array([[px0, gy], [px1, gy]]))
    ax.add_collection(LineCollection(grid_segs, colors="#eef2f6", linewidths=0.55, zorder=1.1))

    # Extract polygons sorted by area descending so smaller faces stay legible on top
    face_records: list[tuple[float, int, np.ndarray]] = []
    for e_idx, edge in enumerate(edges):
        raw_ids = [node_idx[nid] for nid in edge.get("nodes", ()) if nid in node_idx]
        ring = [nid for nid, _ in groupby(raw_ids)]
        if ring and ring[-1] == ring[0]:
            ring.pop()
        if len(ring) < 3 or len(set(ring)) < 3:
            continue
        pts_n = xy_norm[ring]
        x = pts_n[:, 0]
        y = pts_n[:, 1]
        area_est = 0.5 * abs(float(np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y)))
        face_records.append((area_est, int(layers[e_idx]), pts_n))

    face_records.sort(key=lambda r: (-r[0], r[1]))
    n_faces = len(face_records)
    if n_faces <= 160:
        fill_alpha, edge_alpha, edge_lw = 0.24, 0.88, 0.85
    elif n_faces <= 450:
        fill_alpha, edge_alpha, edge_lw = 0.22, 0.82, 0.65
    else:
        fill_alpha, edge_alpha, edge_lw = 0.13, 0.55, 0.42

    verts: list[np.ndarray] = []
    fcs: list[tuple[float, float, float, float]] = []
    ecs: list[tuple[float, float, float, float]] = []
    for _, lv, pts_n in face_records:
        fc, ec = layer_multi_rgba(lv, k_count, fill_alpha=fill_alpha, edge_alpha=edge_alpha)
        verts.append(pts_n)
        fcs.append(fc)
        ecs.append(ec)

    if verts:
        ax.add_collection(
            PolyCollection(
                verts,
                facecolors=fcs,
                edgecolors=ecs,
                linewidths=edge_lw,
                antialiaseds=True,
                zorder=3.0,
            )
        )

    # Thinned displacement flow arrows from initial_nodes -> current nodes
    if show_flow:
        init_raw = extract_initial_xy_array(data, ref_data)
        if init_raw is not None:
            init_norm = (init_raw - center) / span
            deltas = xy_norm - init_norm
            mags = np.hypot(deltas[:, 0], deltas[:, 1])
            active = np.flatnonzero(mags > 0.008)
            if len(active) > 0:
                order = active[np.argsort(-mags[active])]
                # Spatial thinning so arrows remain readable and never clump
                chosen: list[int] = []
                min_sep = 0.035 if n_faces <= 450 else 0.045
                for idx in order:
                    p = xy_norm[idx]
                    if all(float(np.hypot(p[0] - xy_norm[c, 0], p[1] - xy_norm[c, 1])) >= min_sep for c in chosen):
                        chosen.append(int(idx))
                        if len(chosen) >= max_flow_arrows:
                            break
                if chosen:
                    ch_arr = np.asarray(chosen, dtype=np.int64)
                    ax.quiver(
                        init_norm[ch_arr, 0],
                        init_norm[ch_arr, 1],
                        deltas[ch_arr, 0],
                        deltas[ch_arr, 1],
                        angles="xy",
                        scale_units="xy",
                        scale=1.0,
                        color=to_rgba(GHOST_VEC_COLOR, 0.72),
                        width=0.0038,
                        headwidth=3.6,
                        headlength=4.2,
                        headaxislength=3.8,
                        zorder=5.2,
                    )
                    ax.scatter(
                        init_norm[ch_arr, 0],
                        init_norm[ch_arr, 1],
                        s=5.0,
                        c="#64748b",
                        alpha=0.55,
                        linewidths=0.0,
                        zorder=5.0,
                    )

    dx = max(0.05, px1 - px0)
    dy = max(0.05, py1 - py0)
    ax.set_xlim(px0 - 0.035 * dx, px1 + 0.035 * dx)
    ax.set_ylim(py0 - 0.035 * dy, py1 + 0.035 * dy)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor(accent_color)
        sp.set_linewidth(0.95)
    if title:
        ax.set_title(title, fontsize=8.8, fontweight="bold", color=title_color, pad=4.5)
    if subtitle:
        ax.text(
            0.5,
            -0.025,
            subtitle,
            transform=ax.transAxes,
            ha="center",
            va="top",
            fontsize=7.1,
            color=INK,
            bbox=dict(boxstyle="round,pad=0.22", facecolor="#f8fafc", edgecolor=accent_color, linewidth=0.75),
            zorder=10,
        )


def render_wysiwyg_panel(
    ax: plt.Axes,
    data: dict[str, Any],
    *,
    ref_data: dict[str, Any],
    delta_vis: float,
    z_slice: tuple[int, int] | None = None,
    show_pillars: bool = True,
    show_piercings: bool = True,
    show_disp_ghosts: bool = False,
    show_z_rail: bool = True,
    fixed_xlim: tuple[float, float] | None = None,
    fixed_ylim: tuple[float, float] | None = None,
    title: str = "",
    title_color: str = TITLE_BLACK,
    subtitle: str = "",
    accent_color: str = GRID,
) -> tuple[tuple[float, float], tuple[float, float]]:
    """Render a strict fixed-step WYSIWYG 2.5D view using layer_multi & zero red flooding."""
    center, span = ref_norm_params(ref_data)
    px0, px1, py0, py1, *_ = padded_canvas_norm(ref_data)
    nodes = data["nodes"]
    edges = data["hyperedges"]
    node_idx = {n["id"]: i for i, n in enumerate(nodes)}
    xy_raw = np.asarray([(float(n["x"]), float(n["y"])) for n in nodes], dtype=np.float64)
    xy_norm = (xy_raw - center) / span

    layers = extract_layers(data)
    heights = get_layer_heights(data, layers)
    k_count = max(1, len(heights))

    # Fixed D_pad baseplate across all compared methods
    rx0, rx1, ry0, ry1 = px0, px1, py0, py1
    rect_n = np.array([[rx0, ry0], [rx1, ry0], [rx1, ry1], [rx0, ry1]], dtype=np.float64)
    base_proj = project_pts(rect_n, 0.0, delta_vis)

    ax.add_patch(
        MplPolygon(
            base_proj,
            closed=True,
            facecolor=PLINTH_FILL,
            edgecolor=PLINTH_EDGE,
            linewidth=0.80,
            zorder=1.0,
        )
    )
    grid_segs = []
    for t in (0.25, 0.5, 0.75):
        gx = rx0 + t * (rx1 - rx0)
        gy = ry0 + t * (ry1 - ry0)
        grid_segs.append(project_pts(np.array([[gx, ry0], [gx, ry1]]), 0.0, delta_vis))
        grid_segs.append(project_pts(np.array([[rx0, gy], [rx1, gy]]), 0.0, delta_vis))
    ax.add_collection(LineCollection(grid_segs, colors=LIGHT_GRID, linewidths=0.45, zorder=1.1))

    if k_count >= 2:
        top_proj = project_pts(rect_n, float(heights[-1]), delta_vis)
        for ci in (0, 1, 3):
            ax.plot(
                [base_proj[ci, 0], top_proj[ci, 0]],
                [base_proj[ci, 1], top_proj[ci, 1]],
                color=LIGHT_GRID,
                lw=0.55,
                ls="--",
                zorder=1.2,
            )
        if z_slice is not None:
            ref_layers = sorted({z_slice[0], min(k_count - 1, z_slice[1])})
        else:
            step_l = max(1, (k_count - 1) // 4)
            ref_layers = sorted(set(list(range(0, k_count, step_l)) + [k_count - 1]))
        for rl in ref_layers:
            if rl == 0 or rl >= len(heights):
                continue
            fp = project_pts(rect_n, float(heights[rl]), delta_vis)
            is_slice = z_slice is not None and rl in (z_slice[0], z_slice[1])
            ax.plot(
                np.append(fp[:, 0], fp[0, 0]),
                np.append(fp[:, 1], fp[0, 1]),
                color="#94a3b8" if is_slice else "#e2e8f0",
                lw=0.85 if is_slice else 0.50,
                ls="--" if is_slice else ":",
                zorder=1.4,
            )

    face_records: list[tuple[int, int, np.ndarray, np.ndarray]] = []
    for e_idx, edge in enumerate(edges):
        raw_ids = [node_idx[nid] for nid in edge.get("nodes", ()) if nid in node_idx]
        ring = [nid for nid, _ in groupby(raw_ids)]
        if ring and ring[-1] == ring[0]:
            ring.pop()
        if len(ring) < 3 or len(set(ring)) < 3:
            continue
        pts_n = xy_norm[ring]
        lv = int(layers[e_idx])
        h_val = float(heights[lv]) if lv < len(heights) else float(lv)
        proj = project_pts(pts_n, h_val, delta_vis)
        face_records.append((e_idx, lv, pts_n, proj))

    face_records.sort(key=lambda r: (r[1], -float(r[3][:, 1].mean()), r[0]))

    ghost_verts: list[np.ndarray] = []
    active_verts: list[np.ndarray] = []
    active_fc: list[tuple[float, float, float, float]] = []
    active_ec: list[tuple[float, float, float, float]] = []

    dense = len(face_records) > 400 and z_slice is None
    fill_alpha = 0.15 if dense else (0.28 if z_slice is not None else 0.25)
    edge_alpha = 0.64 if dense else 0.90
    edge_lw = 0.50 if dense else (1.00 if z_slice is not None else 0.78)

    for _, lv, _, proj in face_records:
        if z_slice is not None and not (z_slice[0] <= lv <= z_slice[1]):
            ghost_verts.append(proj)
        else:
            fc, ec = layer_multi_rgba(lv, k_count, fill_alpha=fill_alpha, edge_alpha=edge_alpha, z_slice=z_slice)
            active_verts.append(proj)
            active_fc.append(fc)
            active_ec.append(ec)

    if ghost_verts:
        ax.add_collection(
            PolyCollection(
                ghost_verts,
                facecolors=[to_rgba("#94a3b8", 0.030)],
                edgecolors=[to_rgba("#94a3b8", 0.13)],
                linewidths=0.32,
                zorder=2.0,
            )
        )
    if active_verts:
        ax.add_collection(
            PolyCollection(
                active_verts,
                facecolors=active_fc,
                edgecolors=active_ec,
                linewidths=edge_lw,
                antialiaseds=True,
                zorder=4.0,
            )
        )

    if (show_pillars or show_piercings) and k_count >= 2:
        inc_by_v: list[list[int]] = [[] for _ in range(len(nodes))]
        for e_idx, edge in enumerate(edges):
            for nid in set(edge.get("nodes", ())):
                if nid in node_idx:
                    inc_by_v[node_idx[nid]].append(e_idx)

        pillar_segs: list[np.ndarray] = []
        active_node_pts: list[np.ndarray] = []
        for v_idx, inc in enumerate(inc_by_v):
            if len(inc) < 2:
                continue
            pt_n = xy_norm[v_idx]
            lvs = [int(layers[e]) for e in inc]
            lo, hi = min(lvs), max(lvs)
            if z_slice is not None:
                if hi < z_slice[0] or lo > z_slice[1]:
                    continue
                lo_draw, hi_draw = max(lo, z_slice[0]), min(hi, z_slice[1])
            else:
                lo_draw, hi_draw = lo, hi
            if lo_draw < hi_draw:
                p_lo = project_pts(pt_n[None, :], float(heights[lo_draw]), delta_vis)[0]
                p_hi = project_pts(pt_n[None, :], float(heights[hi_draw]), delta_vis)[0]
                pillar_segs.append(np.vstack([p_lo, p_hi]))
                active_node_pts.extend([p_lo, p_hi])

        if show_pillars and pillar_segs:
            p_alpha = 0.18 if dense else (0.50 if z_slice is not None else 0.30)
            p_lw = 0.40 if dense else (0.80 if z_slice is not None else 0.55)
            ax.add_collection(
                LineCollection(pillar_segs, colors=to_rgba(CRIMSON, p_alpha), linewidths=p_lw, zorder=5.0)
            )
        if active_node_pts and not dense:
            pts_arr = np.asarray(active_node_pts, dtype=np.float64)
            ax.scatter(
                pts_arr[:, 0],
                pts_arr[:, 1],
                s=4.5 if z_slice is not None else 2.6,
                c="#1e293b",
                alpha=0.58,
                linewidths=0.0,
                zorder=5.5,
            )

        if show_piercings and not dense:
            ring_pts: list[np.ndarray] = []
            act_polys: list[tuple[int, int, Polygon]] = []
            for e_idx, lv, pts_n, _ in face_records:
                if z_slice is not None and not (z_slice[0] <= lv <= z_slice[1]):
                    continue
                p = Polygon(pts_n)
                if p.is_valid and not p.is_empty:
                    act_polys.append((e_idx, lv, p))
            for v_idx, inc in enumerate(inc_by_v):
                if len(inc) < 2:
                    continue
                pt_n = xy_norm[v_idx]
                lvs = [int(layers[e]) for e in inc]
                lo, hi = min(lvs), max(lvs)
                if lo >= hi:
                    continue
                inc_set = set(inc)
                pt_geom = Point(float(pt_n[0]), float(pt_n[1]))
                for f_eid, f_lv, f_poly in act_polys:
                    if f_eid in inc_set or not (lo <= f_lv <= hi):
                        continue
                    if pt_geom.within(f_poly):
                        rp = project_pts(pt_n[None, :], float(heights[f_lv]), delta_vis)[0]
                        ring_pts.append(rp)
            if ring_pts and len(ring_pts) <= 60:
                rp_arr = np.asarray(ring_pts, dtype=np.float64)
                ax.scatter(
                    rp_arr[:, 0],
                    rp_arr[:, 1],
                    s=20.0 if len(ring_pts) <= 25 else 13.0,
                    facecolors="none",
                    edgecolors=PIERCE_COLOR,
                    linewidths=1.05 if len(ring_pts) <= 25 else 0.80,
                    alpha=0.88 if len(ring_pts) <= 25 else 0.70,
                    zorder=6.5,
                )

    # Delicate displacement ghost trails on z=0 baseplate
    if show_disp_ghosts:
        init_raw = extract_initial_xy_array(data, ref_data)
        if init_raw is not None:
            init_norm = (init_raw - center) / span
            ghost_segs: list[np.ndarray] = []
            mags = np.hypot(xy_norm[:, 0] - init_norm[:, 0], xy_norm[:, 1] - init_norm[:, 1])
            active = np.flatnonzero(mags > 0.004)
            if len(active) > 160:
                active = active[np.argsort(-mags[active])[:160]]
            for i in active:
                p0 = project_pts(init_norm[i : i + 1], 0.0, delta_vis)[0]
                p1 = project_pts(xy_norm[i : i + 1], 0.0, delta_vis)[0]
                ghost_segs.append(np.vstack([p0, p1]))
            if ghost_segs:
                ax.add_collection(
                    LineCollection(
                        ghost_segs,
                        colors=to_rgba(GHOST_VEC_COLOR, 0.52),
                        linewidths=0.62,
                        zorder=2.4,
                    )
                )
                ends = np.asarray([s[1] for s in ghost_segs])
                ax.scatter(ends[:, 0], ends[:, 1], s=1.6, c=GHOST_VEC_COLOR, alpha=0.55, linewidths=0, zorder=2.6)

    # Right-side vertical WYSIWYG Z-height rail
    if show_z_rail and k_count >= 2:
        right_pt = project_pts(np.array([[rx0, ry1]]), 0.0, delta_vis)[0]
        span_x = float(base_proj[:, 0].max() - base_proj[:, 0].min()) or 1.0
        rail_x = float(right_pt[0]) + 0.042 * span_x
        _, _, _, _, z_step = projection_matrix(RENDER_AZIMUTH, RENDER_ELEVATION, delta_vis)
        y0_rail = float(right_pt[1])
        y1_rail = y0_rail + float(heights[-1]) * z_step
        ax.plot([rail_x, rail_x], [y0_rail, y1_rail], color=LIGHT_MUTED, lw=0.9, zorder=6.0)
        tick_w = 0.022 * span_x
        for li, hv in enumerate(heights):
            is_end = li == 0 or li == k_count - 1
            in_band = (z_slice is None) or (z_slice[0] <= li <= z_slice[1])
            ty = y0_rail + float(hv) * z_step
            t_col = INK if is_end else (BLUE if in_band else LIGHT_GRID)
            ax.plot(
                [rail_x - tick_w * 0.45, rail_x + tick_w * (1.05 if is_end else 0.72)],
                [ty, ty],
                color=t_col,
                lw=0.95 if is_end else (0.50 if k_count > 20 else 0.75),
                zorder=6.1,
            )
        if z_slice is not None:
            ylo_s = y0_rail + float(heights[min(z_slice[0], k_count - 1)]) * z_step
            yhi_s = y0_rail + float(heights[min(z_slice[1], k_count - 1)]) * z_step
            ax.plot([rail_x, rail_x], [ylo_s, yhi_s], color=AMBER, lw=2.3, zorder=6.2)
        ax.text(rail_x + tick_w * 1.4, y0_rail, "L0", fontsize=6.3, color=MUTED, va="center", ha="left", zorder=6.5)
        ax.text(
            rail_x + tick_w * 1.4,
            y1_rail,
            f"L{k_count - 1}\n(K={k_count})",
            fontsize=6.3,
            color=INK,
            fontweight="bold",
            va="center",
            ha="left",
            zorder=6.5,
        )

    if fixed_xlim is not None and fixed_ylim is not None:
        ax.set_xlim(fixed_xlim)
        ax.set_ylim(fixed_ylim)
    else:
        xl, yl = compute_shared_limits([data], ref_data, delta_vis, z_slice=z_slice, include_z_rail=show_z_rail)
        ax.set_xlim(xl)
        ax.set_ylim(yl)

    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor(accent_color)
        sp.set_linewidth(0.85)
    if title:
        ax.set_title(title, fontsize=8.8, fontweight="bold", color=title_color, pad=4.5)
    if subtitle:
        ax.text(
            0.5,
            -0.025,
            subtitle,
            transform=ax.transAxes,
            ha="center",
            va="top",
            fontsize=7.0,
            color=INK,
            bbox=dict(boxstyle="round,pad=0.22", facecolor="#f8fafc", edgecolor=accent_color, linewidth=0.75),
            zorder=10,
        )
    return ax.get_xlim(), ax.get_ylim()


# ==============================================================================
# Figure 1: 2D Top-Down Global XY Unfolding Inside Identical Fixed Canvas D_pad
# ==============================================================================
def render_fig1_topdown_4datasets(exp_dir: Path, out_path: Path) -> None:
    row_specs = [
        (
            "marseille_fixed",
            "(a) Marseilles '13  [Regime A: Ultra-Dense · |V|=137, |F|=126, W0=83.9%]",
            "proposed_tau250",
            "Proposed Bounded (τ=0.25)",
            "proposed_tauinf",
            "Proposed Free (τ=∞)",
        ),
        (
            "dblp_tvcg",
            "(b) DBLP-TVCG '15–'17  [Regime A: Medium · |V|=1,008, |F|=361, W0=65.2%]",
            "proposed_tau250",
            "Proposed Bounded (τ=0.25)",
            "proposed_tauinf",
            "Proposed Free (τ=∞)",
        ),
        (
            "dblp_tpami_2020",
            "(c) DBLP-TPAMI '13–'20  [Regime B: Large-Dense, K_pack=2 · |V|=2,054, |F|=815, W0=94.0%]",
            "proposed_tau250",
            "Proposed Bounded (τ=0.25)",
            "proposed_tauinf",
            "Proposed Free (τ=∞)",
        ),
        (
            "vispubdata_2010_2021_lcc",
            "(d) Vispubdata '10–'21 LCC  [Scale-1k · |V|=2,988, |F|=1,228, W0=74.7%]",
            "proposed_tau400",
            "Proposed Bounded (τ=0.40, best)",
            "proposed_tauinf",
            "Proposed Free (τ=∞, carry_repaired)",
        ),
    ]

    fig = plt.figure(figsize=(16.8, 17.8), dpi=185, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        4,
        1,
        figure=fig,
        hspace=0.42,
        left=0.02,
        right=0.985,
        top=0.875,
        bottom=0.042,
    )

    fig.suptitle(
        "2D Top-Down Global XY Unfolding on Identical Fixed Padded Canvas D_pad (4 Representative Benchmarks, seed-0)",
        fontsize=12.8,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.978,
    )
    fig.text(
        0.5,
        0.953,
        "Every row shares the exact fixed padded canvas frame D_pad (dashed, span ≤ 1.10x). Layer-coded soft multi-color (zero red flooding) + thinned cyan displacement flow arrows.",
        ha="center",
        va="center",
        fontsize=9.1,
        color=MUTED,
    )

    legend_handles = [
        Patch(facecolor="#fcfdff", edgecolor="#475569", ls="--", lw=1.15, label="Fixed padded canvas D_pad (+5%, span ≤ 1.10x)"),
        Line2D([0], [0], color="#cbd5e1", ls=":", lw=1.0, label="Initial 2D bounding box"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.08), edgecolor="#064e3b", alpha=0.55, label="Lower layers (Teal)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.48), edgecolor="#1e3a8a", alpha=0.55, label="Middle layers (Blue/Indigo)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.95), edgecolor="#78350f", alpha=0.55, label="Upper layers (Amber)"),
        Line2D([0], [0], color=GHOST_VEC_COLOR, lw=1.5, marker=">", ms=4.5, label="Top-moved vertex displacement flow (init → unfolded)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.931),
        ncol=3,
        frameon=False,
        fontsize=8.1,
        columnspacing=1.5,
        handlelength=1.8,
    )

    for r_idx, (ds_key, ds_banner, bnd_tag, bnd_lbl, free_tag, free_lbl) in enumerate(row_specs):
        raw = load_json(RAW_INPUT_PATHS[ds_key])
        cdir = exp_dir / "cases" / ds_key
        col_specs = [
            ("proposed_tau000", "Initial 2D (FixedXY, τ=0)", False, SLATE, TITLE_BLACK),
            ("blind_tauinf", "Blind-XY-Unfold (Free, τ=∞)", True, CRIMSON, CRIMSON),
            (bnd_tag, bnd_lbl, True, TEAL, TEAL),
            (free_tag, free_lbl, True, BLUE, BLUE),
        ]

        inner = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=outer[r_idx], wspace=0.06)
        axes_row: list[plt.Axes] = []
        mets_row: list[dict[str, Any]] = []

        for c_idx, (case_tag, col_title, show_flow, acc_col, t_col) in enumerate(col_specs):
            ax = fig.add_subplot(inner[0, c_idx])
            axes_row.append(ax)
            lay = load_json(cdir / case_tag / "seed-0" / "layout.json")
            met = load_json(cdir / case_tag / "seed-0" / "metrics.json")
            mets_row.append(met)

            w0_init = int(met["init_nonsharing_overlaps"])
            w0_cur = int(met["nonsharing_overlaps"])
            w0_pct = (w0_cur - w0_init) / float(max(1, w0_init)) * 100.0
            k_init = int(met["k_ref"])
            k_cur = int(met["used_layers"])
            dk = k_cur - k_init

            line1 = (
                f"K={k_cur} ({dk:+d}) · |C|={int(met['total_overlaps']):,} · |C_W0|={w0_cur:,} ({w0_pct:+.1f}%)"
                if c_idx > 0
                else f"K={k_cur} (ref) · |C|={int(met['total_overlaps']):,} · |C_W0|={w0_cur:,}"
            )
            line2 = (
                f"MVAR={met['mvar']:.3f} · max|Δp|={met['max_disp']:.3f} · Span={met['span_ratio']:.2f} · medA={met['median_area_ratio']:.2f}"
            )
            render_topdown_2d_panel(
                ax,
                lay,
                ref_data=raw,
                show_flow=show_flow,
                max_flow_arrows=75 if ds_key == "marseille_fixed" else 85,
                title=col_title,
                title_color=t_col,
                subtitle=f"{line1}\n{line2}",
                accent_color=acc_col,
            )

        b0, b3 = axes_row[0].get_position(), axes_row[3].get_position()
        row_cx = 0.5 * (b0.x0 + b3.x1)
        row_top = max(b0.y1, b3.y1) + 0.017
        m_ref, m_bnd, m_free = mets_row[0], mets_row[2], mets_row[3]
        best_m = m_bnd if ds_key == "vispubdata_2010_2021_lcc" else m_free
        dk_best = int(best_m["used_layers"]) - int(m_ref["used_layers"])
        dk_pct = dk_best / float(max(1, int(m_ref["used_layers"]))) * 100.0
        dmvar = (float(best_m["mvar"]) - float(m_ref["mvar"])) * 100.0
        banner_suffix = (
            f"Best Bnd(0.40): K 38→33 (-13.2%), MVAR +1.50pt, B -32.5% | Note: Free(∞) carry_repaired MVAR -0.31pt"
            if ds_key == "vispubdata_2010_2021_lcc"
            else f"Proposed Free: K {m_ref['used_layers']}→{best_m['used_layers']} ({dk_pct:.1f}%), MVAR {dmvar:+.2f}pt, All Triple Fairness PASS"
        )
        fig.text(
            row_cx,
            row_top,
            f"{ds_banner}   |   {banner_suffix}",
            ha="center",
            va="bottom",
            fontsize=8.9,
            fontweight="bold",
            color=TITLE_BLACK,
            bbox=dict(boxstyle="round,pad=0.20", facecolor=SOFT_BG, edgecolor=GRID, linewidth=0.75),
        )

    fig.text(
        0.5,
        0.008,
        "Note: On Vispubdata LCC, Col 3 displays Proposed Bounded (τ=0.40, K=33, MVAR=0.6265, MVAR_w5=0.8004, B=5,815), whereas τ=0.25 carries τ=0.06 (K=33, MVAR=0.6053) and τ=∞ triggers carry_prev_repaired (MVAR=0.6084).",
        ha="center",
        va="bottom",
        fontsize=7.8,
        color=MUTED,
        style="italic",
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=185, facecolor="#ffffff")
    plt.close(fig)


# ==============================================================================
# Figure 2: 2.5D Fixed-Step 5-Stage Comparison (Marseilles '13 & DBLP-TVCG)
# ==============================================================================
def render_fig2_25d_marseille_tvcg(exp_dir: Path, out_path: Path) -> None:
    row_specs = [
        (
            "marseille_fixed",
            "(Row 1) Marseilles '13  [Regime A: Ultra-Dense · K_ref=34, δ_vis=0.0227]",
            "K: 34 → 16 (-52.9%) · MVAR: +13.16pt · CVR80: +13.49pt · SOP50: 41→15 (-63.4%) · vs Blind Free (K=26, -10 layers advantage)",
        ),
        (
            "dblp_tvcg",
            "(Row 2) DBLP-TVCG '15–'17  [Regime A: Medium · K_ref=10, δ_vis=0.0533]",
            "K: 10 → 7 (-30.0%) · MVAR: 0.764→0.818 (+5.41pt vs Legacy) · SOP50: 34→6 · B_phys: 462→408 · vs Blind Free (K=8, MVAR=0.838)",
        ),
    ]

    stage_specs = [
        ("legacy_4dir", "Legacy-4Dir (τ=0, Uniform Z)", False, SLATE, MUTED),
        ("proposed_tau000", "Proposed FixedXY (τ=0, Adapt Z)", False, TEAL, TEAL),
        ("blind_tauinf", "Blind-XY-Unfold (Free, τ=∞)", True, CRIMSON, CRIMSON),
        ("proposed_tau250", "Proposed Bounded (τ=0.25)", True, INDIGO, INDIGO),
        ("proposed_tauinf", "Proposed Free (τ=∞)", True, BLUE, BLUE),
    ]

    fig = plt.figure(figsize=(18.6, 10.6), dpi=185, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        2,
        1,
        figure=fig,
        hspace=0.44,
        left=0.018,
        right=0.986,
        top=0.822,
        bottom=0.055,
    )

    fig.suptitle(
        "Core Active Benchmarks: 5-Stage Fixed-Step WYSIWYG 2.5D Comparison (Marseilles '13 & DBLP-TVCG '15–'17, seed-0)",
        fontsize=12.8,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.972,
    )
    fig.text(
        0.5,
        0.935,
        "Strict fixed-step WYSIWYG (identical δ_vis(K_ref), el=35°, az=45°, identical D_pad baseplate & axis bounds): shorter vertical stack directly reflects true layer compression.",
        ha="center",
        va="center",
        fontsize=9.1,
        color=MUTED,
    )

    legend_handles = [
        Patch(facecolor=LAYER_MULTI_CMAP(0.05), edgecolor="#064e3b", alpha=0.55, label="Lower layers (Teal)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.45), edgecolor="#1e3a8a", alpha=0.55, label="Middle layers (Blue/Indigo)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.95), edgecolor="#78350f", alpha=0.55, label="Upper layers (Amber)"),
        Line2D([0], [0], color=CRIMSON, lw=1.35, label="Shared-vertex vertical pillar"),
        Line2D([0], [0], marker="o", ms=5.5, mfc="none", mec=PIERCE_COLOR, ls="none", mew=1.2, label="Non-member piercing ring"),
        Line2D([0], [0], color=GHOST_VEC_COLOR, lw=1.2, marker="o", ms=3.0, label="Baseplate XY displacement ghost"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.903),
        ncol=6,
        frameon=False,
        fontsize=8.1,
        columnspacing=1.2,
    )

    panel_idx = 0
    for r_idx, (ds_key, ds_lbl, ds_summary) in enumerate(row_specs):
        raw = load_json(RAW_INPUT_PATHS[ds_key])
        cdir = exp_dir / "cases" / ds_key
        lays = [load_json(cdir / tag / "seed-0" / "layout.json") for tag, *_ in stage_specs]
        mets = [load_json(cdir / tag / "seed-0" / "metrics.json") for tag, *_ in stage_specs]
        delta_vis = float(mets[1]["delta_vis"])
        xlim, ylim = compute_shared_limits(lays, raw, delta_vis, include_z_rail=True)

        inner = gridspec.GridSpecFromSubplotSpec(1, 5, subplot_spec=outer[r_idx], wspace=0.055)
        axes_row: list[plt.Axes] = []

        for c_idx, ((tag, st_lbl, show_ghost, acc_col, t_col), lay, met) in enumerate(zip(stage_specs, lays, mets)):
            ax = fig.add_subplot(inner[0, c_idx])
            axes_row.append(ax)
            letter = chr(ord("a") + panel_idx)
            panel_idx += 1

            k_cur = int(met["used_layers"])
            dk = k_cur - int(met["k_ref"])
            k_txt = f"K={k_cur}" if dk == 0 else f"K={k_cur} ({dk:+d})"
            sub = (
                f"{k_txt} · MVAR={met['mvar']:.3f} · CVR80={met['cvr80']:.3f}\n"
                f"SOP50={int(met['sop50'])} · P={int(met['penetrations'])} · B={met['b_phys']:.0f} · Δ={met['max_disp']:.3f}"
            )
            render_wysiwyg_panel(
                ax,
                lay,
                ref_data=raw,
                delta_vis=delta_vis,
                show_pillars=True,
                show_piercings=(int(met["penetrations"]) <= 35),
                show_disp_ghosts=show_ghost,
                show_z_rail=True,
                fixed_xlim=xlim,
                fixed_ylim=ylim,
                title=f"({letter}) {st_lbl}",
                title_color=t_col,
                subtitle=sub,
                accent_color=acc_col,
            )

        b0, b4 = axes_row[0].get_position(), axes_row[4].get_position()
        row_cx = 0.5 * (b0.x0 + b4.x1)
        row_top = max(b0.y1, b4.y1) + 0.025
        fig.text(
            row_cx,
            row_top,
            f"{ds_lbl}   |   {ds_summary}",
            ha="center",
            va="bottom",
            fontsize=8.9,
            fontweight="bold",
            color=TITLE_BLACK,
            bbox=dict(boxstyle="round,pad=0.22", facecolor=SOFT_BG, edgecolor=GRID, linewidth=0.75),
        )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=185, facecolor="#ffffff")
    plt.close(fig)


# ==============================================================================
# Figure 3: Large-Scale High-Density 2.5D Compression + Densest 5-Layer Z-Slice
# ==============================================================================
def render_fig3_largescale_zslice(exp_dir: Path, out_path: Path) -> None:
    row_specs = [
        (
            "dblp_tpami_2020",
            "(a) DBLP-TPAMI '13–'20  [Regime B: Large-Dense, K_pack=2 · K_ref=46, δ_vis=0.0167]",
            "proposed_tauinf",
            "Proposed Free (τ=∞)",
            "K: 46→44 (-4.3%) · MVAR: 0.4093→0.4535 (+4.42pt) · SOP50: 512→481 · B_phys: 3,939→3,623 (-8.0%)",
        ),
        (
            "vispubdata_2010_2021_lcc",
            "(b) Vispubdata '10–'21 LCC  [Scale-1k · K_ref=38, δ_vis=0.0203]",
            "proposed_tau400",
            "Proposed Bnd (τ=0.40, best)",
            "Best τ=0.40: K 38→33 (-13.2%) · MVAR +1.50pt · MVAR_w5 +3.44pt · P -18.6% · B -32.5%   [Note: τ=∞ carry_repaired regresses to MVAR 0.6084]",
        ),
    ]

    fig = plt.figure(figsize=(17.6, 10.9), dpi=185, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        2,
        1,
        figure=fig,
        hspace=0.42,
        left=0.02,
        right=0.985,
        top=0.822,
        bottom=0.062,
    )

    fig.suptitle(
        "Large-Scale High-Density Benchmarks (K = 33–46): Fixed-Step Stack Compression & Densest 5-Layer Z-Slice (seed-0)",
        fontsize=12.8,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.972,
    )
    fig.text(
        0.5,
        0.937,
        "Cols 1–2: Full stack under identical fixed δ_vis(K_ref) and axis bounds (40+ layers saturate static full views). Cols 3–4: Densest 5-layer Z-slice reveals clear polygon readability.",
        ha="center",
        va="center",
        fontsize=9.0,
        color=MUTED,
    )

    legend_handles = [
        Patch(facecolor=LAYER_MULTI_CMAP(0.05), edgecolor="#064e3b", alpha=0.55, label="Stack / slice bottom (Teal)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.45), edgecolor="#1e3a8a", alpha=0.55, label="Stack / slice middle (Blue/Indigo)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.95), edgecolor="#78350f", alpha=0.55, label="Stack / slice top (Amber)"),
        Patch(facecolor="#94a3b8", edgecolor="#94a3b8", alpha=0.18, label="Outside 5-layer Z-slice (ghost)"),
        Line2D([0], [0], color=AMBER, lw=2.4, label="Active 5-layer Z-slice rail band"),
        Line2D([0], [0], color=GHOST_VEC_COLOR, lw=1.2, marker="o", ms=3.0, label="Baseplate XY displacement ghost"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.905),
        ncol=6,
        frameon=False,
        fontsize=8.0,
        columnspacing=1.1,
    )

    for r_idx, (ds_key, ds_lbl, prop_tag, prop_lbl, banner_note) in enumerate(row_specs):
        raw = load_json(RAW_INPUT_PATHS[ds_key])
        cdir = exp_dir / "cases" / ds_key
        fix_lay = load_json(cdir / "proposed_tau000" / "seed-0" / "layout.json")
        fix_met = load_json(cdir / "proposed_tau000" / "seed-0" / "metrics.json")
        pro_lay = load_json(cdir / prop_tag / "seed-0" / "layout.json")
        pro_met = load_json(cdir / prop_tag / "seed-0" / "metrics.json")

        delta_vis = float(fix_met["delta_vis"])
        zsw_fix = evaluate_z_slice_window_visibility(
            fix_lay, layer_heights=fix_lay.get("layer_heights"), z_step_ratio=delta_vis, window_size=5
        )
        zsw_pro = evaluate_z_slice_window_visibility(
            pro_lay, layer_heights=pro_lay.get("layer_heights"), z_step_ratio=delta_vis, window_size=5
        )
        band_fix = (int(zsw_fix["densest_window_start"]), int(zsw_fix["densest_window_end"]))
        band_pro = (int(zsw_pro["densest_window_start"]), int(zsw_pro["densest_window_end"]))

        xlim_full, ylim_full = compute_shared_limits([fix_lay, pro_lay], raw, delta_vis, include_z_rail=True)

        inner = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=outer[r_idx], wspace=0.065)
        ax0 = fig.add_subplot(inner[0, 0])
        ax1 = fig.add_subplot(inner[0, 1])
        ax2 = fig.add_subplot(inner[0, 2])
        ax3 = fig.add_subplot(inner[0, 3])

        dk = int(pro_met["used_layers"]) - int(fix_met["used_layers"])
        dp = int(pro_met["penetrations"]) - int(fix_met["penetrations"])
        dmvar = float(pro_met["mvar"]) - float(fix_met["mvar"])
        dmw5 = float(pro_met["mvar_w5"]) - float(fix_met["mvar_w5"])

        render_wysiwyg_panel(
            ax0,
            fix_lay,
            ref_data=raw,
            delta_vis=delta_vis,
            fixed_xlim=xlim_full,
            fixed_ylim=ylim_full,
            show_piercings=False,
            title=f"FixedXY Full (K={fix_met['used_layers']})",
            subtitle=(
                f"MVAR={fix_met['mvar']:.4f} · CVR80={fix_met['cvr80']:.3f}\n"
                f"P={int(fix_met['penetrations']):,} · B={fix_met['b_phys']:,.0f}"
            ),
            accent_color=SLATE,
        )
        render_wysiwyg_panel(
            ax1,
            pro_lay,
            ref_data=raw,
            delta_vis=delta_vis,
            fixed_xlim=xlim_full,
            fixed_ylim=ylim_full,
            show_piercings=False,
            show_disp_ghosts=True,
            title=f"{prop_lbl} (K={pro_met['used_layers']}, {dk:+d})",
            title_color=BLUE,
            subtitle=(
                f"MVAR={pro_met['mvar']:.4f} ({dmvar:+.4f}) · CVR80={pro_met['cvr80']:.3f}\n"
                f"P={int(pro_met['penetrations']):,} ({dp:+d}) · B={pro_met['b_phys']:,.0f} · maxΔ={pro_met['max_disp']:.3f}"
            ),
            accent_color=BLUE,
        )
        # Suppress piercing rings (P > 50) on ultra-dense slices to avoid orange ring clutter
        render_wysiwyg_panel(
            ax2,
            fix_lay,
            ref_data=raw,
            delta_vis=delta_vis,
            z_slice=band_fix,
            show_piercings=False,
            fixed_xlim=xlim_full,
            fixed_ylim=ylim_full,
            title=f"FixedXY 5-Layer Z-Slice (L{band_fix[0]}–L{band_fix[1]})",
            subtitle=(
                f"MVAR_w5={fix_met['mvar_w5']:.4f} · CVR80_w5={fix_met['cvr80_w5']:.3f}\n"
                f"Static full view saturated; 5-layer band isolates faces"
            ),
            accent_color=TEAL,
        )
        render_wysiwyg_panel(
            ax3,
            pro_lay,
            ref_data=raw,
            delta_vis=delta_vis,
            z_slice=band_pro,
            show_piercings=False,
            show_disp_ghosts=True,
            fixed_xlim=xlim_full,
            fixed_ylim=ylim_full,
            title=f"{prop_lbl} Z-Slice (L{band_pro[0]}–L{band_pro[1]})",
            title_color=BLUE,
            subtitle=(
                f"MVAR_w5={pro_met['mvar_w5']:.4f} ({dmw5:+.4f}) · CVR80_w5={pro_met['cvr80_w5']:.3f}\n"
                f"k-NN={pro_met['knn_pres']:.3f} · Span={pro_met['span_ratio']:.2f} · medA={pro_met['median_area_ratio']:.2f}"
            ),
            accent_color=BLUE,
        )

        b0, b3 = ax0.get_position(), ax3.get_position()
        row_cx = 0.5 * (b0.x0 + b3.x1)
        row_top = max(b0.y1, b3.y1) + 0.024
        fig.text(
            row_cx,
            row_top,
            f"{ds_lbl}   |   {banner_note}",
            ha="center",
            va="bottom",
            fontsize=8.6,
            fontweight="bold",
            color=TITLE_BLACK,
            bbox=dict(boxstyle="round,pad=0.20", facecolor=SOFT_BG, edgecolor=GRID, linewidth=0.75),
        )

    fig.text(
        0.5,
        0.010,
        "Honest large-scale note: Piercing rings are suppressed in 5-layer Z-slices because P(z) > 600; Vispubdata τ=∞ carry_prev_repaired regression (MVAR 0.6084, MVAR_w5 0.7532, B 7,904) is plotted in Fig. 4.",
        ha="center",
        va="bottom",
        fontsize=7.9,
        color=MUTED,
        style="italic",
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=185, facecolor="#ffffff")
    plt.close(fig)


# ==============================================================================
# Figure 4: 6-Point Continuous tau Pareto Curves & Single-Removal Component Ablation
# ==============================================================================
def render_fig4_pareto_and_ablation(exp_dir: Path, out_path: Path) -> None:
    tau_order = ["0.00", "0.06", "0.15", "0.25", "0.40", "inf"]
    tau_idx_map = {t: i for i, t in enumerate(tau_order)}
    tau_xlabels = ["0.00\n(Fixed)", "0.06", "0.15", "0.25", "0.40", "∞\n(Free)"]

    pareto_rows: dict[tuple[str, str], dict[str, dict[str, Any]]] = {}
    with (exp_dir / "pareto_continuous.csv").open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            key = (row["dataset"], row["pareto_group"])
            pareto_rows.setdefault(key, {})[row["tau"].strip()] = row

    abl_rows: dict[str, dict[str, dict[str, Any]]] = {}
    with (exp_dir / "ablation_components.csv").open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            abl_rows.setdefault(row["ablation_target"], {})[row["ablation_variant"]] = row

    ds4 = [
        ("marseille_fixed", "Marseilles '13 (K_ref=34)"),
        ("dblp_tvcg", "DBLP-TVCG '15–'17 (K_ref=10)"),
        ("dblp_tpami_2020", "DBLP-TPAMI '13–'20 (K_ref=46)"),
        ("vispubdata_2010_2021_lcc", "Vispubdata '10–'21 LCC (K_ref=38)"),
    ]

    fig = plt.figure(figsize=(17.8, 13.6), dpi=185, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        3,
        1,
        figure=fig,
        height_ratios=[1.0, 1.0, 1.38],
        hspace=0.40,
        left=0.075,
        right=0.960,
        top=0.872,
        bottom=0.052,
    )
    gs_r1 = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=outer[0], wspace=0.33)
    gs_r2 = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=outer[1], wspace=0.24)
    gs_r3 = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[2], wspace=0.30)

    fig.suptitle(
        "6-Point Continuous-τ Pareto Frontiers (Proposed vs. Non-Strawman Blind-XY-Unfold) & Component Ablation (seed-0)",
        fontsize=12.8,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.974,
    )
    fig.text(
        0.5,
        0.943,
        "Row 1: Monotonic layer compression K (↓) & actual max|Δp|.  Row 2: Visibility (MVAR, CVR80, MVAR_w5).  Row 3: Standalone single-removal component ablation (paired K + visibility).",
        ha="center",
        va="center",
        fontsize=9.1,
        color=MUTED,
    )

    legend_handles = [
        Line2D([0], [0], color=BLUE, lw=2.2, marker="o", ms=5.0, label="Proposed K (Row 1) / MVAR (Row 2)"),
        Line2D([0], [0], color=CRIMSON, lw=1.6, ls="--", marker="x", ms=5.2, label="Blind-XY-Unfold K / MVAR (non-strawman)"),
        Line2D([0], [0], color=AMBER, lw=1.6, ls=":", marker="s", ms=4.0, label="Proposed max|Δp| (Row 1 right axis)"),
        Line2D([0], [0], color=TEAL, lw=1.7, ls="-.", marker="^", ms=4.5, label="Proposed MVAR_w5 (Row 2)"),
        Line2D([0], [0], color=PURPLE, lw=1.7, ls="-", marker="D", ms=4.0, label="Proposed CVR80 (Row 2)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.917),
        ncol=5,
        frameon=False,
        fontsize=8.0,
        columnspacing=1.2,
    )

    xs_all = np.arange(len(tau_order))
    xs_blind = np.arange(1, len(tau_order))

    for i, (ds_key, ds_title) in enumerate(ds4):
        pmap = pareto_rows[(ds_key, "proposed")]
        bmap = pareto_rows[(ds_key, "blind_xy_unfold")]

        p_k = [int(pmap[t]["used_layers"]) for t in tau_order]
        p_maxd = [float(pmap[t]["max_disp"]) for t in tau_order]
        p_mvar = [float(pmap[t]["mvar"]) for t in tau_order]
        p_cvr = [float(pmap[t]["cvr80"]) for t in tau_order]
        p_mw5 = [float(pmap[t]["mvar_w5"]) for t in tau_order]

        b_k = [int(bmap[t]["used_layers"]) for t in tau_order[1:]]
        b_mvar = [float(bmap[t]["mvar"]) for t in tau_order[1:]]

        # Row 1: K + max|Δp|
        ax1 = fig.add_subplot(gs_r1[0, i])
        ax1.grid(True, color=LIGHT_GRID, ls="--", lw=0.6, zorder=0)
        ax1.spines["top"].set_visible(False)

        ax1.plot(xs_blind, b_k, color=CRIMSON, ls="--", lw=1.6, marker="x", ms=5.5, zorder=3)
        ax1.plot(xs_all, p_k, color=BLUE, ls="-", lw=2.2, marker="o", ms=5.2, zorder=5)

        k_lo, k_hi = min(min(p_k), min(b_k)), max(max(p_k), max(b_k))
        k_pad = max(1.2, 0.25 * (k_hi - k_lo + 1))
        ax1.set_ylim(k_lo - k_pad * 0.85, k_hi + k_pad * 0.95)
        ax1.set_xticks(xs_all)
        ax1.set_xticklabels(tau_xlabels, fontsize=7.2)
        ax1.tick_params(axis="y", labelsize=7.7, colors=BLUE)
        if i == 0:
            ax1.set_ylabel("Used Layers $K$ (↓)", fontsize=8.4, fontweight="bold", color=BLUE)
        ax1.set_title(f"({chr(ord('a') + i)}) {ds_title}", fontsize=8.9, fontweight="bold", color=TITLE_BLACK, pad=6)

        # Annotate Proposed Free endpoint K & reduction %
        dk_pct = (p_k[-1] - p_k[0]) / float(max(1, p_k[0])) * 100.0
        ann_xytext = (
            (3.45, p_k[-1] - 0.95 * k_pad)
            if ds_key == "dblp_tpami_2020"
            else (3.65, p_k[-1] - 0.50 * k_pad)
        )
        ax1.annotate(
            f"K={p_k[-1]} ({dk_pct:.1f}%)",
            xy=(5, p_k[-1]),
            xytext=ann_xytext,
            fontsize=7.0,
            fontweight="bold",
            color=BLUE,
            ha="center",
            va="center",
            arrowprops=dict(arrowstyle="->", color=BLUE, lw=0.85),
            bbox=dict(boxstyle="round,pad=0.16", facecolor="#eff6ff", edgecolor=BLUE, lw=0.65),
            zorder=9,
        )

        ax1_r = ax1.twinx()
        ax1_r.spines["top"].set_visible(False)
        ax1_r.plot(xs_all, p_maxd, color=AMBER, ls=":", lw=1.6, marker="s", ms=3.8, zorder=4)
        md_hi = max(0.08, max(p_maxd) * 1.28)
        ax1_r.set_ylim(-0.02 * md_hi, md_hi)
        ax1_r.tick_params(axis="y", labelsize=7.4, colors=AMBER)
        if i == 3:
            ax1_r.set_ylabel("Actual max$|\\Delta\\mathbf{p}|$", fontsize=8.1, fontweight="bold", color=AMBER)

        # Row 2: MVAR, CVR80, MVAR_w5 vs Blind MVAR
        ax2 = fig.add_subplot(gs_r2[0, i])
        ax2.grid(True, color=LIGHT_GRID, ls="--", lw=0.6, zorder=0)
        ax2.spines["top"].set_visible(False)
        ax2.spines["right"].set_visible(False)

        ax2.plot(xs_all, p_mw5, color=TEAL, ls="-.", lw=1.75, marker="^", ms=4.3, zorder=4)
        ax2.plot(xs_all, p_mvar, color=BLUE, ls="-", lw=2.15, marker="o", ms=4.8, zorder=5)
        ax2.plot(xs_blind, b_mvar, color=CRIMSON, ls="--", lw=1.5, marker="x", ms=5.0, zorder=3)
        ax2.plot(xs_all, p_cvr, color=PURPLE, ls="-", lw=1.7, marker="D", ms=4.0, zorder=4)

        all_v = p_mvar + p_cvr + p_mw5 + b_mvar
        vlo, vhi = min(all_v), max(all_v)
        vpad = max(0.035, 0.16 * (vhi - vlo))
        ax2.set_ylim(max(0.0, vlo - vpad), min(1.0, vhi + vpad * 1.15))
        ax2.set_xticks(xs_all)
        ax2.set_xticklabels(tau_xlabels, fontsize=7.2)
        ax2.tick_params(axis="y", labelsize=7.7)
        if i == 0:
            ax2.set_ylabel("Visibility Ratio (↑)", fontsize=8.4, fontweight="bold")
        ax2.set_title(f"({chr(ord('e') + i)}) {ds_title.split(' (')[0]} — Visibility", fontsize=8.8, fontweight="bold", color=TITLE_BLACK, pad=5)

        if ds_key == "vispubdata_2010_2021_lcc":
            ax2.annotate(
                "τ=0.40 best\n(.627 / w5 .800)",
                xy=(4, p_mvar[4]),
                xytext=(2.2, p_mvar[4] + 0.085),
                fontsize=6.6,
                fontweight="bold",
                color=BLUE,
                ha="center",
                arrowprops=dict(arrowstyle="->", color=BLUE, lw=0.8),
                bbox=dict(boxstyle="round,pad=0.14", facecolor="#eff6ff", edgecolor=BLUE, lw=0.6),
                zorder=9,
            )
            ax2.annotate(
                "carry_repaired\ndrop (.608)",
                xy=(5, p_mvar[5]),
                xytext=(3.75, p_cvr[5] + 0.115),
                fontsize=6.5,
                color=CRIMSON,
                ha="center",
                arrowprops=dict(arrowstyle="->", color=CRIMSON, lw=0.8),
                bbox=dict(boxstyle="round,pad=0.14", facecolor="#fff1f2", edgecolor=CRIMSON, lw=0.6),
                zorder=9,
            )
        elif ds_key == "dblp_tpami_2020":
            ax2.annotate(
                "Blind osc.\n(P=1,083)",
                xy=(2, b_mvar[1]),
                xytext=(2.35, b_mvar[1] - 0.11),
                fontsize=6.5,
                color=CRIMSON,
                ha="center",
                arrowprops=dict(arrowstyle="->", color=CRIMSON, lw=0.8),
                bbox=dict(boxstyle="round,pad=0.14", facecolor="#fff1f2", edgecolor=CRIMSON, lw=0.6),
                zorder=9,
            )

    # Row 3: Single-Removal Component Ablation (3 Targets, paired horizontal K + Visibility subplots)
    abl_targets = [
        ("marseille_fixed_free_tauinf", "(i) Marseilles '13 (Free)", "mvar", "MVAR (↑)"),
        ("dblp_tvcg_bounded_tau250", "(j) DBLP-TVCG (Bnd 0.25)", "mvar", "MVAR (↑)"),
        ("vispubdata_2010_2021_lcc_free_tauinf", "(k) Vispubdata LCC (Free)", "mvar_w5", "MVAR_w5 (↑)"),
    ]
    variant_order = [
        ("ref_fixed_xy", "FixedXY (ref)", SLATE),
        ("ref_blind_xy_unfold", "Blind (ref)", CRIMSON),
        ("full", "Full (Co-Unfold)", BLUE),
        ("wo_cluster_detangler", "w/o Detangler", "#dc2626"),
        ("wo_layer_pressure", "w/o Pressure", "#ea580c"),
        ("wo_void_potential", "w/o Void Pot.", "#d97706"),
        ("wo_elastic_to_rigid", "w/o Elas→Rig", "#7c3aed"),
        ("wo_canopy_sep", "w/o Canopy Sep", "#0d9488"),
        ("wo_local_polish", "w/o Local Polish", "#6366f1"),
    ]
    y_pos = np.arange(len(variant_order))[::-1]

    for ti, (tkey, ttitle, vis_col, vis_lbl) in enumerate(abl_targets):
        vmap = abl_rows[tkey]
        sub_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_r3[0, ti], wspace=0.10, width_ratios=[1.0, 1.05])
        ax_k = fig.add_subplot(sub_gs[0, 0])
        ax_v = fig.add_subplot(sub_gs[0, 1], sharey=ax_k)

        ks = [int(vmap[vk]["used_layers"]) for vk, _, _ in variant_order]
        vs = [float(vmap[vk][vis_col]) for vk, _, _ in variant_order]
        cols = [vc for _, _, vc in variant_order]
        full_k = int(vmap["full"]["used_layers"])
        full_v = float(vmap["full"][vis_col])

        # Left mini-axis: Used Layers K (↓ better)
        ax_k.grid(True, axis="x", color=LIGHT_GRID, ls="--", lw=0.55, zorder=0)
        ax_k.spines["top"].set_visible(False)
        ax_k.spines["right"].set_visible(False)
        ax_k.axvline(full_k, color=BLUE, ls=":", lw=1.1, alpha=0.75, zorder=2)
        bars_k = ax_k.barh(y_pos, ks, height=0.64, color=cols, alpha=0.84, zorder=3)
        k_min_x = max(0, min(ks) - (4 if max(ks) > 15 else 2))
        k_max_x = max(ks) + (6.5 if max(ks) > 15 else 2.6)
        ax_k.set_xlim(k_min_x, k_max_x)
        ax_k.set_yticks(y_pos)
        ax_k.set_yticklabels([vl for _, vl, _ in variant_order], fontsize=7.2)
        for lbl_obj, (vk, _, _) in zip(ax_k.get_yticklabels(), variant_order):
            if vk == "full":
                lbl_obj.set_fontweight("bold")
                lbl_obj.set_color(BLUE)
        ax_k.tick_params(axis="x", labelsize=7.1)
        ax_k.set_xlabel("Layers $K$ (↓)", fontsize=7.6, fontweight="bold", color=INK)
        for yi, kv, (vk, _, _) in zip(y_pos, ks, variant_order):
            ax_k.text(
                kv + 0.025 * (k_max_x - k_min_x),
                yi,
                f"{kv}",
                va="center",
                ha="left",
                fontsize=6.9,
                fontweight="bold" if vk in ("full", "wo_cluster_detangler") else "normal",
                color=BLUE if vk == "full" else (CRIMSON if kv > full_k and vk.startswith("wo_") else INK),
                bbox=dict(boxstyle="square,pad=0.06", facecolor="#ffffff", edgecolor="none", alpha=0.85),
                zorder=6,
            )

        # Right mini-axis: Primary visibility metric (↑ better)
        ax_v.grid(True, axis="x", color=LIGHT_GRID, ls="--", lw=0.55, zorder=0)
        ax_v.spines["top"].set_visible(False)
        ax_v.spines["right"].set_visible(False)
        ax_v.axvline(full_v, color=BLUE, ls=":", lw=1.1, alpha=0.75, zorder=2)
        ax_v.barh(y_pos, vs, height=0.64, color=cols, alpha=0.78, zorder=3)
        v_min_x = max(0.0, min(vs) - 0.035)
        v_max_x = min(1.02, max(vs) + 0.068)
        ax_v.set_xlim(v_min_x, v_max_x)
        ax_v.tick_params(axis="y", left=False, labelleft=False)
        ax_v.tick_params(axis="x", labelsize=7.1)
        ax_v.set_xlabel(vis_lbl, fontsize=7.6, fontweight="bold", color=INK)
        for yi, vv, (vk, _, _) in zip(y_pos, vs, variant_order):
            ax_v.text(
                vv + 0.02 * (v_max_x - v_min_x),
                yi,
                f"{vv:.3f}",
                va="center",
                ha="left",
                fontsize=6.8,
                fontweight="bold" if vk == "full" else "normal",
                color=BLUE if vk == "full" else (CRIMSON if vv < full_v - 0.01 and vk.startswith("wo_") else INK),
                bbox=dict(boxstyle="square,pad=0.06", facecolor="#ffffff", edgecolor="none", alpha=0.85),
                zorder=6,
            )

        # Shared title centered across the paired K + Visibility subplots
        bk, bv = ax_k.get_position(), ax_v.get_position()
        fig.text(
            0.5 * (bk.x0 + bv.x1),
            max(bk.y1, bv.y1) + 0.008,
            ttitle,
            ha="center",
            va="bottom",
            fontsize=8.9,
            fontweight="bold",
            color=TITLE_BLACK,
        )

    fig.text(
        0.5,
        0.008,
        "Ablation highlights: Removing Cluster Detangler collapses Marseilles '13 (K: 20→28, max|Δp|: 1.04→0.07); removing Layer-Pressure or Canopy Sep degrades Vispubdata MVAR_w5 (-4.3 to -4.6pt) & B_phys (+1,750 to +1,800).",
        ha="center",
        va="bottom",
        fontsize=7.9,
        color=MUTED,
        style="italic",
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=185, facecolor="#ffffff")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Render 4 WYSIWYG & 2D top-down visual comparison PNG figures for visnotes_co_unfolding_pilot_01."
    )
    parser.add_argument(
        "--exp-dir",
        type=Path,
        default=ROOT / "results" / "experiments" / "visnotes_co_unfolding_pilot_01",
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
        choices=("fig1", "fig2", "fig3", "fig4"),
        default=None,
        help="Optional subset of figures to render.",
    )
    args = parser.parse_args()

    setup_rcparams()
    exp_dir = args.exp_dir.resolve()
    out_dir = (exp_dir / "figures") if args.out_dir is None else args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    selected = set(args.only) if args.only else {"fig1", "fig2", "fig3", "fig4"}

    f1 = out_dir / "topdown_xy_unfolding_4datasets.png"
    f2 = out_dir / "comparison_25d_marseille_tvcg.png"
    f3 = out_dir / "comparison_25d_largescale_zslice.png"
    f4 = out_dir / "continuous_pareto_and_ablation.png"

    if "fig1" in selected:
        render_fig1_topdown_4datasets(exp_dir, f1)
        print(f"[1/4] Generated {f1}")
    if "fig2" in selected:
        render_fig2_25d_marseille_tvcg(exp_dir, f2)
        print(f"[2/4] Generated {f2}")
    if "fig3" in selected:
        render_fig3_largescale_zslice(exp_dir, f3)
        print(f"[3/4] Generated {f3}")
    if "fig4" in selected:
        render_fig4_pareto_and_ablation(exp_dir, f4)
        print(f"[4/4] Generated {f4}")


if __name__ == "__main__":
    main()
