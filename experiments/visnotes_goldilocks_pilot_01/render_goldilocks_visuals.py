#!/usr/bin/env python3
"""Refreshed Clean 2D/2.5D Visual Comparison Renderer for visnotes_goldilocks_pilot_01.

Implements Rev. 4 §4.1 perceptual rendering refresh strictly from saved verified pilot
data (`results/experiments/visnotes_goldilocks_pilot_01/`):
  - Zero foreground crimson vertical-pillar birdcage on static full overviews
    (pillars omitted in static full views; subtle depth-sorted neutral slate pillars
    used ONLY inside 5-layer Z-slices).
  - Convex-safe interior rounded/filleted polygon contours (14% edge inset quadratic
    Bezier fillets; preserves simplicity without introducing self-intersections) +
    crisp vertex dot markers.
  - Controlled layer-coded soft multi-color (`layer_multi`, synchronized with
    viewer_visnotes.js LAYER_MULTI_STOPS) with depth-attenuated contour alpha & width
    (upper/front layers crisp, lower/back layers softer; zero full-polygon red flooding).
  - Identical unit-canvas [0, 1]^2 frame across all 2D panels (+ subtle 16x16 face-
    centroid density heatmap) and strict fixed-step WYSIWYG projection
    (`delta_vis(K_ref)`, el=35 deg, az=45 deg, shared axis bounds, right-side Z-rail).

Outputs under `results/experiments/visnotes_goldilocks_pilot_01/figures/`:
  1. topdown_goldilocks_4datasets.png
  2. comparison_25d_clean_core2.png
  3. comparison_25d_largescale_clean_zslice.png
  4. ablation_and_anti_clutter_metrics.png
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
from matplotlib.patches import Patch, Polygon as MplPolygon, Rectangle
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_visibility import (
    PROJ_ELEVATION,
    evaluate_z_slice_window_visibility,
    extract_layers,
    projection_matrix,
)

RENDER_AZIMUTH = 45.0
RENDER_ELEVATION = PROJ_ELEVATION

# Synchronized palette (viewer_visnotes.js LAYER_MULTI_STOPS, zero red flooding)
INK = "#0f172a"
TITLE_BLACK = "#000000"
MUTED = "#475569"
LIGHT_MUTED = "#64748b"
GRID = "#cbd5e1"
LIGHT_GRID = "#e2e8f0"
PLINTH_FILL = "#f8fafc"
PLINTH_EDGE = "#cbd5e1"
SOFT_BG = "#f1f5f9"

BLUE = "#0072B2"
TEAL = "#0d9488"
INDIGO = "#6366f1"
PURPLE = "#7c3aed"
AMBER = "#d97706"
CRIMSON = "#be123c"
SLATE = "#64748b"
SLATE_PILLAR = "#475569"

LAYER_MULTI_CMAP = LinearSegmentedColormap.from_list(
    "layer_soft_multi",
    ["#0d9488", "#0284c7", "#2563eb", "#6366f1", "#a855f7", "#d97706"],
)

DENSITY_CMAP = LinearSegmentedColormap.from_list(
    "subtle_density",
    [(1.0, 1.0, 1.0, 0.0), (0.86, 0.93, 0.99, 0.32), (0.56, 0.77, 0.96, 0.48), (0.22, 0.51, 0.82, 0.58)],
)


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


def fillet_polygon_ring(pts: np.ndarray, *, frac: float = 0.14) -> np.ndarray:
    """Convex-safe interior corner fillet using 3-point quadratic Bezier per vertex."""
    n = len(pts)
    if n < 3 or frac <= 0.0:
        return pts
    f = min(0.20, max(0.0, float(frac)))
    p_prev = np.roll(pts, 1, axis=0)
    p_next = np.roll(pts, -1, axis=0)
    q_in = pts + f * (p_prev - pts)
    q_out = pts + f * (p_next - pts)
    q_mid = 0.25 * q_in + 0.50 * pts + 0.25 * q_out
    out = np.empty((n * 3, 2), dtype=np.float64)
    out[0::3] = q_in
    out[1::3] = q_mid
    out[2::3] = q_out
    return out


def project_unit_pts(
    xy_unit: np.ndarray,
    height_vals: np.ndarray | float,
    delta_vis: float,
    azimuth: float = RENDER_AZIMUTH,
    elevation: float = RENDER_ELEVATION,
) -> np.ndarray:
    """Project unit-canvas [0, 1]^2 coordinates centered at (0.5, 0.5) with fixed delta_vis."""
    xy_c = xy_unit - 0.5
    a, b, d, e, z_step = projection_matrix(azimuth, elevation, delta_vis)
    px = a * xy_c[:, 0] + b * xy_c[:, 1]
    py = d * xy_c[:, 0] + e * xy_c[:, 1] + np.asarray(height_vals, dtype=np.float64) * z_step
    return np.column_stack([px, py])


def get_layer_heights(data: dict[str, Any], layers: np.ndarray) -> np.ndarray:
    k_count = int(layers.max()) + 1 if len(layers) else 0
    raw = data.get("layer_heights")
    if isinstance(raw, list) and len(raw) >= k_count and k_count > 0:
        return np.asarray(raw[:k_count], dtype=np.float64)
    return np.arange(k_count, dtype=np.float64)


def layer_multi_depth_style(
    layer_val: int,
    k_count: int,
    *,
    base_fill_alpha: float,
    base_edge_alpha: float,
    base_lw: float,
    z_slice: tuple[int, int] | None = None,
) -> tuple[tuple[float, float, float, float], tuple[float, float, float, float], float]:
    """Return (facecolor, edgecolor, linewidth) with depth-attenuated strokes."""
    if z_slice is not None and z_slice[1] > z_slice[0]:
        t = float(np.clip((layer_val - z_slice[0]) / float(z_slice[1] - z_slice[0]), 0.0, 1.0))
    else:
        t = (float(layer_val) / float(max(1, k_count - 1))) if k_count > 1 else 0.5
    fc_rgb = LAYER_MULTI_CMAP(t)
    depth_f = 0.52 + 0.48 * t
    fa = float(np.clip(base_fill_alpha * (0.78 + 0.30 * t), 0.04, 0.55))
    ea = float(np.clip(base_edge_alpha * depth_f, 0.22, 0.96))
    lw = float(base_lw * (0.72 + 0.42 * t))
    dark = 0.40 + 0.14 * (1.0 - t)
    ec = (max(0.0, fc_rgb[0] * dark), max(0.0, fc_rgb[1] * dark), max(0.0, fc_rgb[2] * dark), ea)
    fc = (fc_rgb[0], fc_rgb[1], fc_rgb[2], fa)
    return fc, ec, lw


def extract_clean_rings(data: dict[str, Any]) -> tuple[np.ndarray, dict[Any, int], list[tuple[int, list[int], np.ndarray]]]:
    nodes = data["nodes"]
    edges = data["hyperedges"]
    node_idx = {n["id"]: i for i, n in enumerate(nodes)}
    xy = np.asarray([(float(n["x"]), float(n["y"])) for n in nodes], dtype=np.float64)
    rings: list[tuple[int, list[int], np.ndarray]] = []
    for e_idx, edge in enumerate(edges):
        raw_ids = [node_idx[nid] for nid in edge.get("nodes", ()) if nid in node_idx]
        ring = [nid for nid, _ in groupby(raw_ids)]
        if ring and ring[-1] == ring[0]:
            ring.pop()
        if len(ring) < 3 or len(set(ring)) < 3:
            continue
        rings.append((e_idx, ring, xy[ring]))
    return xy, node_idx, rings


def smooth_density_grid(centroids: np.ndarray, grid_n: int = 16) -> np.ndarray:
    """Compute lightly smoothed 16x16 face-centroid density grid over [0, 1]^2."""
    grid = np.zeros((grid_n, grid_n), dtype=np.float64)
    if len(centroids) == 0:
        return grid
    ix = np.clip((centroids[:, 0] * grid_n).astype(np.int64), 0, grid_n - 1)
    iy = np.clip((centroids[:, 1] * grid_n).astype(np.int64), 0, grid_n - 1)
    np.add.at(grid, (iy, ix), 1.0)
    # 2 passes of separable [1, 2, 1] / 4 smoothing
    for _ in range(2):
        tmp = np.pad(grid, ((0, 0), (1, 1)), mode="edge")
        grid = 0.25 * tmp[:, :-2] + 0.50 * tmp[:, 1:-1] + 0.25 * tmp[:, 2:]
        tmp = np.pad(grid, ((1, 1), (0, 0)), mode="edge")
        grid = 0.25 * tmp[:-2, :] + 0.50 * tmp[1:-1, :] + 0.25 * tmp[2:, :]
    mx = float(grid.max())
    return (grid / mx) if mx > 0.0 else grid


def compute_shared_unit_25d_limits(
    layouts: list[dict[str, Any]],
    delta_vis: float,
    *,
    include_z_rail: bool = True,
) -> tuple[tuple[float, float], tuple[float, float]]:
    """Shared 2.5D projected limits spanning [0, 1]^2 and all layouts' heights."""
    rect_u = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], dtype=np.float64)
    pts_all: list[np.ndarray] = [project_unit_pts(rect_u, 0.0, delta_vis)]
    max_h = 0.0
    for data in layouts:
        layers = extract_layers(data)
        heights = get_layer_heights(data, layers)
        if len(heights):
            top_h = float(heights[-1])
            max_h = max(max_h, top_h)
            pts_all.append(project_unit_pts(rect_u, top_h, delta_vis))
    merged = np.vstack(pts_all)
    xmin, xmax = float(merged[:, 0].min()), float(merged[:, 0].max())
    ymin, ymax = float(merged[:, 1].min()), float(merged[:, 1].max())
    dx = max(0.05, xmax - xmin)
    dy = max(0.05, ymax - ymin)
    rail_pad = 0.27 * dx if (include_z_rail and max_h > 0.0) else 0.04 * dx
    return (xmin - 0.04 * dx, xmax + rail_pad), (ymin - 0.04 * dy, ymax + 0.055 * dy)


def render_clean_topdown_panel(
    ax: plt.Axes,
    data: dict[str, Any],
    *,
    show_density_bg: bool = True,
    oob_warning: bool = False,
    title: str = "",
    title_color: str = TITLE_BLACK,
    subtitle: str = "",
    accent_color: str = GRID,
) -> None:
    """Render clean 2D top-down view on identical unit canvas [0, 1]^2 with filleted faces."""
    xy, _, rings = extract_clean_rings(data)
    layers = extract_layers(data)
    k_count = int(layers.max()) + 1 if len(layers) else 1

    # Unit canvas [0, 1]^2 backdrop
    ax.add_patch(
        Rectangle(
            (0.0, 0.0),
            1.0,
            1.0,
            facecolor="#fcfdff",
            edgecolor="#475569",
            linewidth=1.15,
            linestyle="--",
            zorder=1.0,
        )
    )

    if show_density_bg and rings:
        cents = np.asarray([pts.mean(axis=0) for _, _, pts in rings], dtype=np.float64)
        dgrid = smooth_density_grid(cents, grid_n=16)
        ax.imshow(
            dgrid,
            origin="lower",
            extent=(0.0, 1.0, 0.0, 1.0),
            cmap=DENSITY_CMAP,
            interpolation="bilinear",
            vmin=0.0,
            vmax=1.0,
            zorder=1.1,
        )

    # Subtle 4x4 grid inside [0, 1]^2
    grid_segs = []
    for t in (0.25, 0.50, 0.75):
        grid_segs.append(np.array([[t, 0.0], [t, 1.0]]))
        grid_segs.append(np.array([[0.0, t], [1.0, t]]))
    ax.add_collection(LineCollection(grid_segs, colors="#e6edf5", linewidths=0.50, zorder=1.2))

    # Draw largest faces first so small faces remain legible on top
    face_records: list[tuple[float, int, np.ndarray]] = []
    for e_idx, _, pts in rings:
        x, y = pts[:, 0], pts[:, 1]
        area_est = 0.5 * abs(float(np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y)))
        face_records.append((area_est, int(layers[e_idx]), fillet_polygon_ring(pts, frac=0.14)))
    face_records.sort(key=lambda r: (-r[0], r[1]))

    n_faces = len(face_records)
    if n_faces <= 160:
        b_fa, b_ea, b_lw = 0.24, 0.90, 0.90
        dot_s, dot_a = 6.5, 0.78
    elif n_faces <= 450:
        b_fa, b_ea, b_lw = 0.20, 0.84, 0.68
        dot_s, dot_a = 3.2, 0.68
    else:
        b_fa, b_ea, b_lw = 0.13, 0.62, 0.44
        dot_s, dot_a = 1.4, 0.48

    verts, fcs, ecs, lws = [], [], [], []
    for _, lv, fpts in face_records:
        fc, ec, lw = layer_multi_depth_style(
            lv, k_count, base_fill_alpha=b_fa, base_edge_alpha=b_ea, base_lw=b_lw
        )
        verts.append(fpts)
        fcs.append(fc)
        ecs.append(ec)
        lws.append(lw)

    if verts:
        ax.add_collection(
            PolyCollection(
                verts,
                facecolors=fcs,
                edgecolors=ecs,
                linewidths=lws,
                antialiaseds=True,
                zorder=3.0,
            )
        )

    # Crisp vertex dot markers on active face vertices
    if len(xy) > 0:
        ax.scatter(
            xy[:, 0],
            xy[:, 1],
            s=dot_s,
            c="#1e293b",
            edgecolors="#ffffff" if n_faces <= 450 else "none",
            linewidths=0.30 if n_faces <= 450 else 0.0,
            alpha=dot_a,
            zorder=4.2,
        )

    if oob_warning:
        ax.text(
            0.97,
            0.96,
            "FAIL: OOB / SI",
            transform=ax.transAxes,
            ha="right",
            va="top",
            fontsize=6.5,
            fontweight="bold",
            color="#ffffff",
            bbox=dict(boxstyle="round,pad=0.18", facecolor=CRIMSON, edgecolor="none", alpha=0.90),
            zorder=8.0,
        )

    # Identical unit canvas window across all 4 columns (slightly padded to expose Qu2022 OOB)
    ax.set_xlim(-0.14, 1.15)
    ax.set_ylim(-0.14, 1.15)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor(accent_color)
        sp.set_linewidth(0.95)
    if title:
        ax.set_title(title, fontsize=8.6, fontweight="bold", color=title_color, pad=4.5)
    if subtitle:
        ax.text(
            0.5,
            -0.025,
            subtitle,
            transform=ax.transAxes,
            ha="center",
            va="top",
            fontsize=6.9,
            color=INK,
            bbox=dict(boxstyle="round,pad=0.22", facecolor="#f8fafc", edgecolor=accent_color, linewidth=0.75),
            zorder=10,
        )


def render_clean_25d_panel(
    ax: plt.Axes,
    data: dict[str, Any],
    *,
    delta_vis: float,
    z_slice: tuple[int, int] | None = None,
    show_slice_pillars: bool = False,
    show_z_rail: bool = True,
    fixed_xlim: tuple[float, float] | None = None,
    fixed_ylim: tuple[float, float] | None = None,
    title: str = "",
    title_color: str = TITLE_BLACK,
    subtitle: str = "",
    accent_color: str = GRID,
) -> None:
    """Render clean fixed-step WYSIWYG 2.5D view (NO red pillar birdcage, filleted contours)."""
    xy, node_idx, rings = extract_clean_rings(data)
    edges = data["hyperedges"]
    layers = extract_layers(data)
    heights = get_layer_heights(data, layers)
    k_count = max(1, len(heights))

    rect_u = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], dtype=np.float64)
    base_proj = project_unit_pts(rect_u, 0.0, delta_vis)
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
    for t in (0.25, 0.50, 0.75):
        grid_segs.append(project_unit_pts(np.array([[t, 0.0], [t, 1.0]]), 0.0, delta_vis))
        grid_segs.append(project_unit_pts(np.array([[0.0, t], [1.0, t]]), 0.0, delta_vis))
    ax.add_collection(LineCollection(grid_segs, colors=LIGHT_GRID, linewidths=0.45, zorder=1.1))

    if k_count >= 2:
        top_proj = project_unit_pts(rect_u, float(heights[-1]), delta_vis)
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
            fp = project_unit_pts(rect_u, float(heights[rl]), delta_vis)
            is_slice = z_slice is not None and rl in (z_slice[0], z_slice[1])
            ax.plot(
                np.append(fp[:, 0], fp[0, 0]),
                np.append(fp[:, 1], fp[0, 1]),
                color="#94a3b8" if is_slice else "#e2e8f0",
                lw=0.85 if is_slice else 0.50,
                ls="--" if is_slice else ":",
                zorder=1.4,
            )

    # Project filleted rings and sort strictly back-to-front (layer asc, screen-y desc)
    face_records: list[tuple[int, int, np.ndarray, np.ndarray]] = []
    for e_idx, _, pts in rings:
        lv = int(layers[e_idx])
        h_val = float(heights[lv]) if lv < len(heights) else float(lv)
        fpts = fillet_polygon_ring(pts, frac=0.14)
        proj = project_unit_pts(fpts, h_val, delta_vis)
        raw_proj = project_unit_pts(pts, h_val, delta_vis)
        face_records.append((e_idx, lv, proj, raw_proj))
    face_records.sort(key=lambda r: (r[1], -float(r[2][:, 1].mean()), r[0]))

    dense = len(face_records) > 400 and z_slice is None
    b_fa = 0.16 if dense else (0.26 if z_slice is not None else 0.24)
    b_ea = 0.62 if dense else (0.94 if z_slice is not None else 0.90)
    b_lw = 0.48 if dense else (1.02 if z_slice is not None else 0.80)

    ghost_verts: list[np.ndarray] = []
    active_verts: list[np.ndarray] = []
    active_fc: list[tuple[float, float, float, float]] = []
    active_ec: list[tuple[float, float, float, float]] = []
    active_lw: list[float] = []
    vertex_dots: list[np.ndarray] = []

    for _, lv, proj, raw_proj in face_records:
        if z_slice is not None and not (z_slice[0] <= lv <= z_slice[1]):
            ghost_verts.append(proj)
        else:
            fc, ec, lw = layer_multi_depth_style(
                lv, k_count, base_fill_alpha=b_fa, base_edge_alpha=b_ea, base_lw=b_lw, z_slice=z_slice
            )
            active_verts.append(proj)
            active_fc.append(fc)
            active_ec.append(ec)
            active_lw.append(lw)
            if not dense:
                vertex_dots.append(raw_proj)

    if ghost_verts:
        ax.add_collection(
            PolyCollection(
                ghost_verts,
                facecolors=[to_rgba("#94a3b8", 0.028)],
                edgecolors=[to_rgba("#94a3b8", 0.12)],
                linewidths=0.30,
                zorder=2.0,
            )
        )

    # Subtle neutral-slate pillars ONLY inside 5-layer Z-slices (NEVER crimson birdcage)
    if show_slice_pillars and z_slice is not None and k_count >= 2:
        inc_by_v: list[list[int]] = [[] for _ in range(len(xy))]
        for e_idx, edge in enumerate(edges):
            for nid in set(edge.get("nodes", ())):
                if nid in node_idx:
                    inc_by_v[node_idx[nid]].append(e_idx)
        pillar_segs: list[np.ndarray] = []
        for v_idx, inc in enumerate(inc_by_v):
            if len(inc) < 2:
                continue
            lvs = [int(layers[e]) for e in inc]
            lo, hi = min(lvs), max(lvs)
            if hi < z_slice[0] or lo > z_slice[1]:
                continue
            lo_d, hi_d = max(lo, z_slice[0]), min(hi, z_slice[1])
            if lo_d < hi_d:
                p_lo = project_unit_pts(xy[v_idx : v_idx + 1], float(heights[lo_d]), delta_vis)[0]
                p_hi = project_unit_pts(xy[v_idx : v_idx + 1], float(heights[hi_d]), delta_vis)[0]
                pillar_segs.append(np.vstack([p_lo, p_hi]))
        if pillar_segs:
            ax.add_collection(
                LineCollection(
                    pillar_segs,
                    colors=to_rgba(SLATE_PILLAR, 0.30),
                    linewidths=0.58,
                    zorder=3.2,
                )
            )

    if active_verts:
        ax.add_collection(
            PolyCollection(
                active_verts,
                facecolors=active_fc,
                edgecolors=active_ec,
                linewidths=active_lw,
                antialiaseds=True,
                zorder=4.0,
            )
        )

    if vertex_dots:
        v_arr = np.vstack(vertex_dots)
        # Deduplicate close screen dots for clean rendering
        if len(v_arr) > 0:
            dot_s = 3.6 if z_slice is not None else (3.4 if len(face_records) <= 160 else 1.8)
            ax.scatter(
                v_arr[:, 0],
                v_arr[:, 1],
                s=dot_s,
                c="#1e293b",
                alpha=0.55 if z_slice is not None else 0.48,
                linewidths=0.0,
                zorder=4.6,
            )

    # Right-side vertical WYSIWYG Z-height rail
    if show_z_rail and k_count >= 2:
        right_pt = project_unit_pts(np.array([[0.0, 1.0]]), 0.0, delta_vis)[0]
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
        xl, yl = compute_shared_unit_25d_limits([data], delta_vis, include_z_rail=show_z_rail)
        ax.set_xlim(xl)
        ax.set_ylim(yl)

    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor(accent_color)
        sp.set_linewidth(0.88)
    if title:
        ax.set_title(title, fontsize=8.6, fontweight="bold", color=title_color, pad=4.5)
    if subtitle:
        ax.text(
            0.5,
            -0.025,
            subtitle,
            transform=ax.transAxes,
            ha="center",
            va="top",
            fontsize=6.9,
            color=INK,
            bbox=dict(boxstyle="round,pad=0.22", facecolor="#f8fafc", edgecolor=accent_color, linewidth=0.75),
            zorder=10,
        )


def load_pilot_table(exp_dir: Path) -> dict[tuple[str, str], dict[str, Any]]:
    rows: dict[tuple[str, str], dict[str, Any]] = {}
    with (exp_dir / "pilot_summary.csv").open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            rows[(row["dataset"], row["method"])] = row
    return rows


# ==============================================================================
# Figure 1: 2D Top-Down Clean Comparison on Identical Unit Canvas [0, 1]^2
# ==============================================================================
def render_fig1_topdown_goldilocks(exp_dir: Path, out_path: Path) -> None:
    ptable = load_pilot_table(exp_dir)
    row_specs = [
        ("marseille_fixed", "(a) Marseilles '13  [Regime I · |V|=137, |F|=126, K_ref=34, K_ang=2]"),
        ("dblp_tvcg", "(b) DBLP-TVCG '15–'17  [Regime I · |V|=1,008, |F|=361, K_ref=10, K_ang=4]"),
        ("dblp_tpami_2020", "(c) DBLP-TPAMI '13–'20  [Regime II · |V|=2,054, |F|=815, K_ref=46, K_ang=6]"),
        ("vispubdata_2010_2021_lcc", "(d) Vispubdata '10–'21 LCC  [Regime II · |V|=2,988, |F|=1,228, K_ref=38, K_ang=12]"),
    ]
    col_specs = [
        ("proposed_fixedxy", "Initial 2D (FixedXY)", SLATE, TITLE_BLACK, False),
        ("qu2022_style_reg", "Qu2022-Style-Reg (Paradox)", CRIMSON, CRIMSON, True),
        ("blind_goldilocks_2d", "Blind-Goldilocks-2D (2D-First)", AMBER, AMBER, False),
        ("proposed_free", "Proposed Free-2.5D (Goldilocks)", BLUE, BLUE, False),
    ]

    fig = plt.figure(figsize=(16.8, 18.0), dpi=185, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        4,
        1,
        figure=fig,
        hspace=0.43,
        left=0.02,
        right=0.985,
        top=0.875,
        bottom=0.036,
    )

    fig.suptitle(
        "2D Top-Down Anti-Clumping Comparison on Identical Unit Canvas [0, 1]² (4 Representative Benchmarks, seed-0)",
        fontsize=12.8,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.978,
    )
    fig.text(
        0.5,
        0.953,
        "Refreshed clean rendering: convex-safe 14% filleted contours + vertex markers + layer_multi soft palette + subtle 16×16 face-density heatmap (zero red flooding).",
        ha="center",
        va="center",
        fontsize=9.1,
        color=MUTED,
    )

    legend_handles = [
        Patch(facecolor="#fcfdff", edgecolor="#475569", ls="--", lw=1.15, label="Identical unit canvas [0, 1]² (Qu2022 escapes bounds)"),
        Patch(facecolor="#8ec4f5", edgecolor="none", alpha=0.45, label="Subtle 16×16 face-centroid density"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.08), edgecolor="#064e3b", alpha=0.55, label="Lower layers (Teal)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.48), edgecolor="#1e3a8a", alpha=0.55, label="Middle layers (Blue/Indigo)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.95), edgecolor="#78350f", alpha=0.55, label="Upper layers (Amber)"),
        Line2D([0], [0], marker="o", ms=4.5, mfc="#1e293b", mec="#ffffff", ls="none", label="Vertex marker"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.931),
        ncol=3,
        frameon=False,
        fontsize=8.1,
        columnspacing=1.5,
    )

    for r_idx, (ds_key, ds_banner) in enumerate(row_specs):
        cdir = exp_dir / "cases" / ds_key
        inner = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=outer[r_idx], wspace=0.055)
        axes_row: list[plt.Axes] = []

        for c_idx, (mkey, col_title, acc_col, t_col, is_paradox) in enumerate(col_specs):
            ax = fig.add_subplot(inner[0, c_idx])
            axes_row.append(ax)
            lay = load_json(cdir / mkey / "seed-0" / "layout.json")
            row = ptable[(ds_key, mkey)]

            k_cur = int(row["used_layers"])
            x2d = int(row["x2d"])
            x2d_red = float(row["x2d_reduction_pct"])
            si = int(row["self_intersections"])
            cov = float(row["cov_canvas"]) * 100.0
            r_pt = float(row["r_med_pt"])
            th10 = float(row["theta_p10_deg"])
            fair = row["fairness_passed"] == "True"

            line1 = (
                f"K={k_cur} · X_2D={x2d:,} ({x2d_red:+.1f}%) · SI={si}"
                if c_idx > 0
                else f"K={k_cur} (ref) · X_2D={x2d:,} · SI={si}"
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

        b0, b3 = axes_row[0].get_position(), axes_row[3].get_position()
        row_cx = 0.5 * (b0.x0 + b3.x1)
        row_top = max(b0.y1, b3.y1) + 0.017
        r_fix = ptable[(ds_key, "proposed_fixedxy")]
        r_bl = ptable[(ds_key, "blind_goldilocks_2d")]
        r_fr = ptable[(ds_key, "proposed_free")]
        summary_txt = (
            f"Free-2.5D: K {r_fix['used_layers']}→{r_fr['used_layers']} (vs Blind {r_bl['used_layers']}) · "
            f"Cov {float(r_fix['cov_canvas'])*100:.1f}%→{float(r_fr['cov_canvas'])*100:.1f}% · "
            f"r_pt {float(r_fix['r_med_pt']):.2f}→{float(r_fr['r_med_pt']):.2f}pt · "
            f"θ10 {float(r_fix['theta_p10_deg']):.1f}°→{float(r_fr['theta_p10_deg']):.1f}°"
        )
        fig.text(
            row_cx,
            row_top,
            f"{ds_banner}   |   {summary_txt}",
            ha="center",
            va="bottom",
            fontsize=8.6,
            fontweight="bold",
            color=TITLE_BLACK,
            bbox=dict(boxstyle="round,pad=0.20", facecolor=SOFT_BG, edgecolor=GRID, linewidth=0.75),
        )

    fig.text(
        0.5,
        0.007,
        "Note: Initial FixedXY on DBLP-TVCG & DBLP-TPAMI reports Fair:FAIL solely due to legacy CW-oriented faces in the raw input (0 SI); all Blind-2D & Proposed layouts achieve 0 SI, 0 CW, and strict Fair:PASS.",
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
# Figure 2: Clean 2.5D Fixed-Step 5-Stage Comparison (Marseilles '13 & DBLP-TVCG)
# ==============================================================================
def render_fig2_clean_core2(exp_dir: Path, out_path: Path) -> None:
    ptable = load_pilot_table(exp_dir)
    row_specs = [
        (
            "marseille_fixed",
            "(Row 1) Marseilles '13  [Regime I · K_ref=34, δ_vis=0.0227]",
            "K: 34 → 10 (-70.6%, vs Blind 14) · X_2D: -91.7% · X_2.5D: 1,250→990 · Cov: 19.9%→39.2% · θ10: 4.2°→13.3°",
        ),
        (
            "dblp_tvcg",
            "(Row 2) DBLP-TVCG '15–'17  [Regime I · K_ref=10, δ_vis=0.0533]",
            "K: 10 → 9 (vs Blind 23, -14 layers!) · X_2D: -65% vs Blind · r_pt: 1.81→2.71pt · θ10: 9.7°→23.9° (5.0× vs Blind 4.8°)",
        ),
    ]
    stage_specs = [
        ("legacy_4dir", "Legacy-4Dir (Uniform Z)", SLATE, MUTED),
        ("proposed_fixedxy", "Proposed-FixedXY (Adapt Z)", TEAL, TEAL),
        ("blind_goldilocks_2d", "Blind-Goldilocks-2D (2D-First)", AMBER, AMBER),
        ("proposed_anchored_025", "Proposed Anchored (τ=0.25)", INDIGO, INDIGO),
        ("proposed_free", "Proposed Free-2.5D (Goldilocks)", BLUE, BLUE),
    ]

    fig = plt.figure(figsize=(18.8, 10.9), dpi=185, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        2,
        1,
        figure=fig,
        hspace=0.45,
        left=0.018,
        right=0.986,
        top=0.822,
        bottom=0.052,
    )

    fig.suptitle(
        "Core Active Benchmarks: Clean 5-Stage Fixed-Step WYSIWYG 2.5D Comparison (Zero Red Pillar Birdcage, seed-0)",
        fontsize=12.8,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.972,
    )
    fig.text(
        0.5,
        0.936,
        "Identical δ_vis(K_ref), el=35°, az=45°, unit [0, 1]² baseplate & axis bounds. Static foreground pillars removed; 14% filleted contours + depth-attenuated layer_multi.",
        ha="center",
        va="center",
        fontsize=9.0,
        color=MUTED,
    )

    legend_handles = [
        Patch(facecolor=LAYER_MULTI_CMAP(0.05), edgecolor="#064e3b", alpha=0.55, label="Lower layers (Teal, softer stroke)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.45), edgecolor="#1e3a8a", alpha=0.55, label="Middle layers (Blue/Indigo)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.95), edgecolor="#78350f", alpha=0.55, label="Upper layers (Amber, crisp stroke)"),
        Line2D([0], [0], marker="o", ms=4.2, mfc="#1e293b", mec="none", ls="none", label="Polygon vertex marker"),
        Line2D([0], [0], color=BLUE, lw=1.4, label="Right-side WYSIWYG Z-height rail (true stack height)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.903),
        ncol=5,
        frameon=False,
        fontsize=8.0,
        columnspacing=1.2,
    )

    p_idx = 0
    for r_idx, (ds_key, ds_lbl, ds_sum) in enumerate(row_specs):
        cdir = exp_dir / "cases" / ds_key
        lays = [load_json(cdir / mkey / "seed-0" / "layout.json") for mkey, *_ in stage_specs]
        rows = [ptable[(ds_key, mkey)] for mkey, *_ in stage_specs]
        delta_vis = float(rows[1]["delta_vis"])
        xlim, ylim = compute_shared_unit_25d_limits(lays, delta_vis, include_z_rail=True)

        inner = gridspec.GridSpecFromSubplotSpec(1, 5, subplot_spec=outer[r_idx], wspace=0.055)
        axes_row: list[plt.Axes] = []

        for c_idx, ((mkey, st_lbl, acc_col, t_col), lay, row) in enumerate(zip(stage_specs, lays, rows)):
            ax = fig.add_subplot(inner[0, c_idx])
            axes_row.append(ax)
            letter = chr(ord("a") + p_idx)
            p_idx += 1

            k_cur = int(row["used_layers"])
            dk = k_cur - int(row["k_ref"])
            k_txt = f"K={k_cur}" if dk == 0 else f"K={k_cur} ({dk:+d})"
            sub = (
                f"{k_txt} · MVAR={float(row['mvar']):.3f} · CVR80={float(row['cvr80']):.3f}\n"
                f"X2D={int(row['x2d']):,} · X2.5D={float(row['x25d']):,.0f} · θ10={float(row['theta_p10_deg']):.1f}°"
            )
            render_clean_25d_panel(
                ax,
                lay,
                delta_vis=delta_vis,
                show_slice_pillars=False,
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
            f"{ds_lbl}   |   {ds_sum}",
            ha="center",
            va="bottom",
            fontsize=8.8,
            fontweight="bold",
            color=TITLE_BLACK,
            bbox=dict(boxstyle="round,pad=0.22", facecolor=SOFT_BG, edgecolor=GRID, linewidth=0.75),
        )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=185, facecolor="#ffffff")
    plt.close(fig)


# ==============================================================================
# Figure 3: Large-Scale Clean Full View + Densest 5-Layer Z-Slice Comparison
# ==============================================================================
def render_fig3_largescale_clean_zslice(exp_dir: Path, out_path: Path) -> None:
    ptable = load_pilot_table(exp_dir)
    row_specs = [
        (
            "dblp_tpami_2020",
            "(a) DBLP-TPAMI '13–'20  [Regime II · |F|=815, K_ref=46, δ_vis=0.0167]",
            "Free-2.5D: K 45→32 (-28.9%, vs Blind 42) · MVAR 0.395→0.403 · X_2D -44.6% · X_2.5D -45.5% · θ10 8.3°→15.2°",
        ),
        (
            "vispubdata_2010_2021_lcc",
            "(b) Vispubdata '10–'21 LCC  [Regime II · |F|=1,228, K_ref=38, δ_vis=0.0203]",
            "Free-2.5D: Cov 14.8%→47.0% (3.2×) · r_pt 0.95→2.36pt · K=43 vs Blind 97 (-55.7%) · X_2D 77k vs Blind 172k (-55.2%)",
        ),
    ]

    fig = plt.figure(figsize=(17.6, 11.1), dpi=185, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        2,
        1,
        figure=fig,
        hspace=0.43,
        left=0.02,
        right=0.985,
        top=0.822,
        bottom=0.062,
    )

    fig.suptitle(
        "Large-Scale High-Density Benchmarks (Regime II): Clean Full Stack & Densest 5-Layer Z-Slice (seed-0)",
        fontsize=12.8,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.972,
    )
    fig.text(
        0.5,
        0.937,
        "Cols 1–2: Clean full stacks with zero red pillar birdcage (identical δ_vis & unit baseplate). Cols 3–4: Densest 5-layer Z-slice with subtle neutral-slate pillars.",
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
        Line2D([0], [0], color=SLATE_PILLAR, lw=1.1, alpha=0.55, label="Subtle slate pillar (Z-slice only)"),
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

    for r_idx, (ds_key, ds_lbl, banner_note) in enumerate(row_specs):
        cdir = exp_dir / "cases" / ds_key
        fix_lay = load_json(cdir / "proposed_fixedxy" / "seed-0" / "layout.json")
        pro_lay = load_json(cdir / "proposed_free" / "seed-0" / "layout.json")
        r_fix = ptable[(ds_key, "proposed_fixedxy")]
        r_pro = ptable[(ds_key, "proposed_free")]
        delta_vis = float(r_fix["delta_vis"])

        zsw_fix = evaluate_z_slice_window_visibility(
            fix_lay, layer_heights=fix_lay.get("layer_heights"), z_step_ratio=delta_vis, window_size=5
        )
        zsw_pro = evaluate_z_slice_window_visibility(
            pro_lay, layer_heights=pro_lay.get("layer_heights"), z_step_ratio=delta_vis, window_size=5
        )
        band_fix = (int(zsw_fix["densest_window_start"]), int(zsw_fix["densest_window_end"]))
        band_pro = (int(zsw_pro["densest_window_start"]), int(zsw_pro["densest_window_end"]))

        xlim_full, ylim_full = compute_shared_unit_25d_limits([fix_lay, pro_lay], delta_vis, include_z_rail=True)

        inner = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=outer[r_idx], wspace=0.065)
        ax0 = fig.add_subplot(inner[0, 0])
        ax1 = fig.add_subplot(inner[0, 1])
        ax2 = fig.add_subplot(inner[0, 2])
        ax3 = fig.add_subplot(inner[0, 3])

        dk = int(r_pro["used_layers"]) - int(r_fix["used_layers"])
        dmvar = float(r_pro["mvar"]) - float(r_fix["mvar"])
        dmw5 = float(r_pro["mvar_w5"]) - float(r_fix["mvar_w5"])

        render_clean_25d_panel(
            ax0,
            fix_lay,
            delta_vis=delta_vis,
            fixed_xlim=xlim_full,
            fixed_ylim=ylim_full,
            show_slice_pillars=False,
            title=f"FixedXY Clean Full (K={r_fix['used_layers']})",
            subtitle=(
                f"MVAR={float(r_fix['mvar']):.3f} · X2D={int(r_fix['x2d']):,} · X2.5D={float(r_fix['x25d']):,.0f}\n"
                f"Cov={float(r_fix['cov_canvas'])*100:.1f}% · r_pt={float(r_fix['r_med_pt']):.2f}pt · θ10={float(r_fix['theta_p10_deg']):.1f}°"
            ),
            accent_color=SLATE,
        )
        render_clean_25d_panel(
            ax1,
            pro_lay,
            delta_vis=delta_vis,
            fixed_xlim=xlim_full,
            fixed_ylim=ylim_full,
            show_slice_pillars=False,
            title=f"Proposed Free-2.5D Full (K={r_pro['used_layers']}, {dk:+d})",
            title_color=BLUE,
            subtitle=(
                f"MVAR={float(r_pro['mvar']):.3f} ({dmvar:+.3f}) · X2D={int(r_pro['x2d']):,} · X2.5D={float(r_pro['x25d']):,.0f}\n"
                f"Cov={float(r_pro['cov_canvas'])*100:.1f}% · r_pt={float(r_pro['r_med_pt']):.2f}pt · θ10={float(r_pro['theta_p10_deg']):.1f}°"
            ),
            accent_color=BLUE,
        )
        render_clean_25d_panel(
            ax2,
            fix_lay,
            delta_vis=delta_vis,
            z_slice=band_fix,
            show_slice_pillars=True,
            fixed_xlim=xlim_full,
            fixed_ylim=ylim_full,
            title=f"FixedXY 5-Layer Z-Slice (L{band_fix[0]}–L{band_fix[1]})",
            subtitle=(
                f"MVAR_w5={float(r_fix['mvar_w5']):.3f} · CVR80_w5={float(r_fix['cvr80_w5']):.3f}\n"
                f"X2.5D_w5={float(r_fix['x25d_w5']):,.0f} · d_clr={float(r_fix['d_clr_med']):.4f}"
            ),
            accent_color=TEAL,
        )
        render_clean_25d_panel(
            ax3,
            pro_lay,
            delta_vis=delta_vis,
            z_slice=band_pro,
            show_slice_pillars=True,
            fixed_xlim=xlim_full,
            fixed_ylim=ylim_full,
            title=f"Proposed Free-2.5D Z-Slice (L{band_pro[0]}–L{band_pro[1]})",
            title_color=BLUE,
            subtitle=(
                f"MVAR_w5={float(r_pro['mvar_w5']):.3f} ({dmw5:+.3f}) · CVR80_w5={float(r_pro['cvr80_w5']):.3f}\n"
                f"X2.5D_w5={float(r_pro['x25d_w5']):,.0f} · d_clr={float(r_pro['d_clr_med']):.4f}"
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
            fontsize=8.5,
            fontweight="bold",
            color=TITLE_BLACK,
            bbox=dict(boxstyle="round,pad=0.20", facecolor=SOFT_BG, edgecolor=GRID, linewidth=0.75),
        )

    fig.text(
        0.5,
        0.010,
        "Honest Regime II note: On Vispubdata LCC, expanding collapsed 0.95pt faces ~6× in area to readable 2.36pt causes a K: 39→43 & MVAR: 0.616→0.412 trade-off vs. FixedXY, yet beats Blind-Goldilocks-2D by -54 layers (43 vs 97) & -55% X_2D.",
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
# Figure 4: Anti-Clutter Readability Metrics & Component Single-Removal Ablation
# ==============================================================================
def render_fig4_ablation_and_metrics(exp_dir: Path, out_path: Path) -> None:
    ptable = load_pilot_table(exp_dir)
    abl_rows: dict[str, dict[str, dict[str, Any]]] = {}
    with (exp_dir / "ablation_components.csv").open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            abl_rows.setdefault(row["dataset"], {})[row["ablation_variant"]] = row

    ds_specs = [
        ("marseille_fixed", "Marseilles\n'13"),
        ("dblp_tvcg", "DBLP-TVCG\n'15–'17"),
        ("dblp_tpami_2020", "TPAMI\n'13–'20"),
        ("vispubdata_2010_2021_lcc", "Vispubdata\nLCC"),
    ]
    method_specs = [
        ("proposed_fixedxy", "FixedXY", SLATE),
        ("qu2022_style_reg", "Qu2022 (FAIL)", CRIMSON),
        ("blind_goldilocks_2d", "Blind-2D", AMBER),
        ("proposed_anchored_025", "Anchored (0.25)", INDIGO),
        ("proposed_free", "Proposed Free-2.5D", BLUE),
    ]

    fig = plt.figure(figsize=(18.4, 12.2), dpi=185, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        2,
        1,
        figure=fig,
        height_ratios=[1.0, 1.32],
        hspace=0.42,
        left=0.092,
        right=0.978,
        top=0.848,
        bottom=0.058,
    )
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=outer[0], wspace=0.25)
    gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], wspace=0.28)

    fig.suptitle(
        "Anti-Clutter Perceptual Metrics Across 4 Benchmarks & Component Single-Removal Ablation (seed-0)",
        fontsize=13.0,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.972,
    )
    fig.text(
        0.5,
        0.938,
        "Row 1: Used layers K vs. K_ang lower bound, 2D contour crossings X_2D (log), canvas coverage Cov%, and p10 interior angle θ_p10.  Row 2: Single-removal ablation (K, X_2D, θ_p10).",
        ha="center",
        va="center",
        fontsize=9.0,
        color=MUTED,
    )

    legend_handles = [
        Patch(facecolor=col, alpha=0.88, label=lbl) for _, lbl, col in method_specs
    ] + [
        Line2D([0], [0], color="#0f172a", lw=1.4, ls="--", marker="_", ms=7, label="Lower bound K_ang / §5.2 target"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.908),
        ncol=6,
        frameon=False,
        fontsize=8.1,
        columnspacing=1.2,
    )

    x_ds = np.arange(len(ds_specs))
    bw = 0.155

    # (a) Used Layers K (↓) + K_ang lower bound tick
    ax_a = fig.add_subplot(gs_top[0, 0])
    ax_a.grid(True, axis="y", color=LIGHT_GRID, ls="--", lw=0.6, zorder=0)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    for mi, (mkey, _, mcol) in enumerate(method_specs):
        vals = [int(ptable[(dk, mkey)]["used_layers"]) for dk, _ in ds_specs]
        offs = x_ds + (mi - 2.0) * bw
        bars = ax_a.bar(offs, vals, width=bw * 0.90, color=mcol, alpha=0.86, zorder=3)
        if mkey == "proposed_free":
            for b_obj, v in zip(bars, vals):
                ax_a.text(
                    b_obj.get_x() + b_obj.get_width() / 2.0,
                    v + 1.4,
                    f"{v}",
                    ha="center",
                    va="bottom",
                    fontsize=6.8,
                    fontweight="bold",
                    color=BLUE,
                    zorder=8,
                )
    for di, (dk, _) in enumerate(ds_specs):
        kang = int(ptable[(dk, "proposed_free")]["k_ang"])
        ax_a.plot([di - 0.36, di + 0.36], [kang, kang], color=INK, ls="--", lw=1.25, zorder=6)
    ax_a.set_xticks(x_ds)
    ax_a.set_xticklabels([dl for _, dl in ds_specs], fontsize=7.4)
    ax_a.set_ylim(0, 112)
    ax_a.set_ylabel("Used Layers $K$ (↓)", fontsize=8.4, fontweight="bold")
    ax_a.set_title("(a) Layer Count $K$ vs. $K_{\\mathrm{ang}}$", fontsize=9.0, fontweight="bold", color=TITLE_BLACK, pad=6)

    # (b) 2D Contour Crossings X_2D (↓, log scale)
    ax_b = fig.add_subplot(gs_top[0, 1])
    ax_b.grid(True, axis="y", color=LIGHT_GRID, ls="--", lw=0.6, zorder=0)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    for mi, (mkey, _, mcol) in enumerate(method_specs):
        vals = [max(1, int(ptable[(dk, mkey)]["x2d"])) for dk, _ in ds_specs]
        offs = x_ds + (mi - 2.0) * bw
        bars = ax_b.bar(offs, vals, width=bw * 0.90, color=mcol, alpha=0.86, zorder=3)
        if mkey == "proposed_free":
            for b_obj, v in zip(bars, vals):
                lbl_s = f"{v/1000:.1f}k" if v >= 1000 else f"{v}"
                ax_b.text(
                    b_obj.get_x() + b_obj.get_width() / 2.0 + 0.04,
                    v * 1.18,
                    lbl_s,
                    ha="center",
                    va="bottom",
                    fontsize=6.3,
                    fontweight="bold",
                    color=BLUE,
                    bbox=dict(boxstyle="square,pad=0.05", facecolor="#ffffff", edgecolor="none", alpha=0.85),
                    zorder=8,
                )
    ax_b.set_yscale("log")
    ax_b.set_ylim(200, 4.5e5)
    ax_b.set_xticks(x_ds)
    ax_b.set_xticklabels([dl for _, dl in ds_specs], fontsize=7.4)
    ax_b.set_ylabel("2D Crossings $X_{\\mathrm{2D}}$ (↓, log)", fontsize=8.4, fontweight="bold")
    ax_b.set_title("(b) 2D Contour Crossings $X_{\\mathrm{2D}}$", fontsize=9.0, fontweight="bold", color=TITLE_BLACK, pad=6)

    # (c) Canvas Coverage Cov% (↑) + 45% target
    ax_c = fig.add_subplot(gs_top[0, 2])
    ax_c.grid(True, axis="y", color=LIGHT_GRID, ls="--", lw=0.6, zorder=0)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    ax_c.axhline(45.0, color=INK, ls="--", lw=1.0, alpha=0.75, zorder=2)
    for mi, (mkey, _, mcol) in enumerate(method_specs):
        vals = [float(ptable[(dk, mkey)]["cov_canvas"]) * 100.0 for dk, _ in ds_specs]
        offs = x_ds + (mi - 2.0) * bw
        bars = ax_c.bar(offs, vals, width=bw * 0.90, color=mcol, alpha=0.86, zorder=3)
        if mkey == "proposed_free":
            for b_obj, v in zip(bars, vals):
                ax_c.text(
                    b_obj.get_x() + b_obj.get_width() / 2.0,
                    v + 1.2,
                    f"{v:.0f}%",
                    ha="center",
                    va="bottom",
                    fontsize=6.7,
                    fontweight="bold",
                    color=BLUE,
                    zorder=8,
                )
    ax_c.set_ylim(0, 68)
    ax_c.set_xticks(x_ds)
    ax_c.set_xticklabels([dl for _, dl in ds_specs], fontsize=7.4)
    ax_c.set_ylabel("Canvas Coverage Cov (%) (↑)", fontsize=8.4, fontweight="bold")
    ax_c.set_title("(c) Effective Canvas Coverage", fontsize=9.0, fontweight="bold", color=TITLE_BLACK, pad=6)

    # (d) p10 Minimum Interior Angle θ_p10 (↑) + 25° target
    ax_d = fig.add_subplot(gs_top[0, 3])
    ax_d.grid(True, axis="y", color=LIGHT_GRID, ls="--", lw=0.6, zorder=0)
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)
    ax_d.axhline(25.0, color=INK, ls="--", lw=1.0, alpha=0.75, zorder=2)
    for mi, (mkey, _, mcol) in enumerate(method_specs):
        vals = [float(ptable[(dk, mkey)]["theta_p10_deg"]) for dk, _ in ds_specs]
        offs = x_ds + (mi - 2.0) * bw
        bars = ax_d.bar(offs, vals, width=bw * 0.90, color=mcol, alpha=0.86, zorder=3)
        if mkey == "proposed_free":
            for b_obj, v in zip(bars, vals):
                ax_d.text(
                    b_obj.get_x() + b_obj.get_width() / 2.0,
                    v + 1.0,
                    f"{v:.1f}°",
                    ha="center",
                    va="bottom",
                    fontsize=6.5,
                    fontweight="bold",
                    color=BLUE,
                    bbox=dict(boxstyle="square,pad=0.05", facecolor="#ffffff", edgecolor="none", alpha=0.85),
                    zorder=8,
                )
    ax_d.set_ylim(0, 48)
    ax_d.set_xticks(x_ds)
    ax_d.set_xticklabels([dl for _, dl in ds_specs], fontsize=7.4)
    ax_d.set_ylabel("$p_{10}$ Min Angle $\\theta_{p10}$ (°) (↑)", fontsize=8.4, fontweight="bold")
    ax_d.set_title("(d) Polygon Angle Quality $\\theta_{p10}$", fontsize=9.0, fontweight="bold", color=TITLE_BLACK, pad=6)

    # Row 2: Component Single-Removal Ablation on Marseilles '13 & DBLP-TVCG (3 paired horizontal bars each)
    abl_targets = [
        ("marseille_fixed", "(e) Marseilles '13 (Free-2.5D) — Single-Removal Component Ablation"),
        ("dblp_tvcg", "(f) DBLP-TVCG '15–'17 (Free-2.5D) — Single-Removal Component Ablation"),
    ]
    variant_order = [
        ("ref_fixedxy", "FixedXY (ref)", SLATE),
        ("ref_blind", "Blind-2D (ref)", AMBER),
        ("full", "Full (Free-2.5D)", BLUE),
        ("wo_preconditioner", "w/o Preconditioner", "#dc2626"),
        ("wo_starrize", "w/o Dyn. Starrize", "#ea580c"),
        ("wo_hinge_unfolder", "w/o Z-Hinge Unf.", "#d97706"),
        ("wo_layer_masking", "w/o Layer-Masking", "#7c3aed"),
        ("wo_z_fixed_polish", "w/o Z-Fixed Polish", "#0d9488"),
        ("wo_crossing_z", "w/o Crossing-Z", "#6366f1"),
    ]
    y_pos = np.arange(len(variant_order))[::-1]

    for ti, (ds_key, ttitle) in enumerate(abl_targets):
        vmap = dict(abl_rows[ds_key])
        vmap["ref_fixedxy"] = ptable[(ds_key, "proposed_fixedxy")]
        vmap["ref_blind"] = ptable[(ds_key, "blind_goldilocks_2d")]

        sub_gs = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=gs_bot[0, ti], wspace=0.14)
        ax_k = fig.add_subplot(sub_gs[0, 0])
        ax_x = fig.add_subplot(sub_gs[0, 1], sharey=ax_k)
        ax_t = fig.add_subplot(sub_gs[0, 2], sharey=ax_k)

        ks = [int(vmap[vk]["used_layers"]) for vk, _, _ in variant_order]
        xs = [int(vmap[vk]["x2d"]) for vk, _, _ in variant_order]
        ts = [float(vmap[vk]["theta_p10_deg"]) for vk, _, _ in variant_order]
        cols = [vc for _, _, vc in variant_order]
        fk, fx, ft = int(vmap["full"]["used_layers"]), int(vmap["full"]["x2d"]), float(vmap["full"]["theta_p10_deg"])

        # Sub-axis 1: Layers K (↓)
        ax_k.grid(True, axis="x", color=LIGHT_GRID, ls="--", lw=0.55, zorder=0)
        ax_k.spines["top"].set_visible(False)
        ax_k.spines["right"].set_visible(False)
        ax_k.axvline(fk, color=BLUE, ls=":", lw=1.1, alpha=0.8, zorder=2)
        ax_k.barh(y_pos, ks, height=0.64, color=cols, alpha=0.84, zorder=3)
        kx_hi = max(ks) * 1.24 + 1.5
        ax_k.set_xlim(0, kx_hi)
        ax_k.set_yticks(y_pos)
        ax_k.set_yticklabels([vl for _, vl, _ in variant_order], fontsize=7.3)
        for lbl_obj, (vk, _, _) in zip(ax_k.get_yticklabels(), variant_order):
            if vk == "full":
                lbl_obj.set_fontweight("bold")
                lbl_obj.set_color(BLUE)
        ax_k.tick_params(axis="x", labelsize=7.1)
        ax_k.set_xlabel("Layers $K$ (↓)", fontsize=7.8, fontweight="bold")
        for yi, kv, (vk, _, _) in zip(y_pos, ks, variant_order):
            ax_k.text(
                kv + 0.025 * kx_hi,
                yi,
                f"{kv}",
                va="center",
                ha="left",
                fontsize=6.9,
                fontweight="bold" if vk == "full" or (kv > fk and vk.startswith("wo_")) else "normal",
                color=BLUE if vk == "full" else (CRIMSON if kv > fk and vk.startswith("wo_") else INK),
                bbox=dict(boxstyle="square,pad=0.05", facecolor="#ffffff", edgecolor="none", alpha=0.84),
                zorder=6,
            )

        # Sub-axis 2: X_2D (↓)
        ax_x.grid(True, axis="x", color=LIGHT_GRID, ls="--", lw=0.55, zorder=0)
        ax_x.spines["top"].set_visible(False)
        ax_x.spines["right"].set_visible(False)
        ax_x.axvline(fx, color=BLUE, ls=":", lw=1.1, alpha=0.8, zorder=2)
        ax_x.barh(y_pos, xs, height=0.64, color=cols, alpha=0.80, zorder=3)
        xx_hi = max(xs) * 1.28 + 200
        ax_x.set_xlim(0, xx_hi)
        ax_x.tick_params(axis="y", left=False, labelleft=False)
        ax_x.tick_params(axis="x", labelsize=7.1)
        ax_x.set_xlabel("Crossings $X_{\\mathrm{2D}}$ (↓)", fontsize=7.8, fontweight="bold")
        for yi, xv, (vk, _, _) in zip(y_pos, xs, variant_order):
            ax_x.text(
                xv + 0.025 * xx_hi,
                yi,
                f"{xv:,}",
                va="center",
                ha="left",
                fontsize=6.7,
                fontweight="bold" if vk == "full" or (xv > fx * 1.15 and vk.startswith("wo_")) else "normal",
                color=BLUE if vk == "full" else (CRIMSON if xv > fx * 1.15 and vk.startswith("wo_") else INK),
                bbox=dict(boxstyle="square,pad=0.05", facecolor="#ffffff", edgecolor="none", alpha=0.84),
                zorder=6,
            )

        # Sub-axis 3: θ_p10 (↑)
        ax_t.grid(True, axis="x", color=LIGHT_GRID, ls="--", lw=0.55, zorder=0)
        ax_t.spines["top"].set_visible(False)
        ax_t.spines["right"].set_visible(False)
        ax_t.axvline(ft, color=BLUE, ls=":", lw=1.1, alpha=0.8, zorder=2)
        ax_t.barh(y_pos, ts, height=0.64, color=cols, alpha=0.80, zorder=3)
        tx_hi = max(ts) * 1.28 + 2.5
        ax_t.set_xlim(0, tx_hi)
        ax_t.tick_params(axis="y", left=False, labelleft=False)
        ax_t.tick_params(axis="x", labelsize=7.1)
        ax_t.set_xlabel("$\\theta_{p10}$ (°) (↑)", fontsize=7.8, fontweight="bold")
        for yi, tv, (vk, _, _) in zip(y_pos, ts, variant_order):
            ax_t.text(
                tv + 0.025 * tx_hi,
                yi,
                f"{tv:.1f}°",
                va="center",
                ha="left",
                fontsize=6.7,
                fontweight="bold" if vk == "full" or (tv < ft * 0.80 and vk.startswith("wo_")) else "normal",
                color=BLUE if vk == "full" else (CRIMSON if tv < ft * 0.80 and vk.startswith("wo_") else INK),
                bbox=dict(boxstyle="square,pad=0.05", facecolor="#ffffff", edgecolor="none", alpha=0.84),
                zorder=6,
            )

        bk, bt = ax_k.get_position(), ax_t.get_position()
        fig.text(
            0.5 * (bk.x0 + bt.x1),
            max(bk.y1, bt.y1) + 0.012,
            ttitle,
            ha="center",
            va="bottom",
            fontsize=9.1,
            fontweight="bold",
            color=TITLE_BLACK,
        )

    fig.text(
        0.5,
        0.008,
        "Causal ablation highlights: Removing Preconditioner collapses Marseilles '13 (K 10→21, X_2D 729→3,735); removing Dynamic Starrize or Layer-Masking degrades DBLP-TVCG (K 9→13/12, θ10 23.9°→5.9°/7.6°). Qu2022 bars fail strict fairness (1–599 SI).",
        ha="center",
        va="bottom",
        fontsize=7.8,
        color=MUTED,
        style="italic",
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=185, facecolor="#ffffff")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Render 4 refreshed clean visual comparison PNG figures for visnotes_goldilocks_pilot_01."
    )
    parser.add_argument(
        "--exp-dir",
        type=Path,
        default=ROOT / "results" / "experiments" / "visnotes_goldilocks_pilot_01",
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

    f1 = out_dir / "topdown_goldilocks_4datasets.png"
    f2 = out_dir / "comparison_25d_clean_core2.png"
    f3 = out_dir / "comparison_25d_largescale_clean_zslice.png"
    f4 = out_dir / "ablation_and_anti_clutter_metrics.png"

    if "fig1" in selected:
        render_fig1_topdown_goldilocks(exp_dir, f1)
        print(f"[1/4] Generated {f1}")
    if "fig2" in selected:
        render_fig2_clean_core2(exp_dir, f2)
        print(f"[2/4] Generated {f2}")
    if "fig3" in selected:
        render_fig3_largescale_clean_zslice(exp_dir, f3)
        print(f"[3/4] Generated {f3}")
    if "fig4" in selected:
        render_fig4_ablation_and_metrics(exp_dir, f4)
        print(f"[4/4] Generated {f4}")


if __name__ == "__main__":
    main()
