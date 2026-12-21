#!/usr/bin/env python3
"""Refreshed Clean 2D/2.5D Visual Comparison Renderer for visnotes_goldilocks_bench_01 (Phase 3A).

Generates 5 publication-grade PNG figures strictly from saved verified Phase 3A
multi-seed data (`results/experiments/visnotes_goldilocks_bench_01/`), adhering to
perceptual rendering specifications:
  - Always-on depth-sorted shared-vertex vertical pillars for every multi-layer
    shared vertex (`z_min < z_max`), interleaved layer-by-layer with polygon faces
    in density-adapted fine translucent neutral slate (`#475569` / `#64748b`) plus
    layer-contact micro-dots — replacing opaque foreground crimson pillar birdcages.
  - Convex-safe interior 14% rounded/filleted polygon contours + crisp vertex markers.
  - Controlled layer-coded soft multi-color (`layer_multi`, synchronized with
    viewer_visnotes.js LAYER_MULTI_STOPS) with depth-attenuated strokes (zero red flooding).
  - Identical unit-canvas [0, 1]^2 frame across all 2D panels (+ subtle 16x16 face-
    centroid density heatmap) and strict fixed-step WYSIWYG 2.5D projection
    (`delta_vis(K_ref)`, el=35 deg, az=45 deg, right-side Z-height rail).

Outputs under `results/experiments/visnotes_goldilocks_bench_01/figures/`:
  1. topdown_goldilocks_core4.png
  2. topdown_goldilocks_extra4.png
  3. comparison_25d_clean_regimes.png
  4. comparison_25d_scale1k_zslice.png
  5. ablation_pareto_and_all8_metrics.png
"""

from __future__ import annotations

import argparse
import csv
from itertools import groupby
import json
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


def load_tables(exp_dir: Path) -> tuple[dict[tuple[str, str], dict[str, Any]], dict[tuple[str, str], dict[str, Any]]]:
    """Load agg (mean±std) and seed-0 per-run tables keyed by (dataset, method)."""
    agg: dict[tuple[str, str], dict[str, Any]] = {}
    with (exp_dir / "bench_summary_agg.csv").open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            agg[(row["dataset"], row["method"])] = row
    seed0: dict[tuple[str, str], dict[str, Any]] = {}
    with (exp_dir / "bench_summary_per_run.csv").open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            if str(row.get("seed", "")).strip() == "0":
                seed0[(row["dataset"], row["method"])] = row
    return agg, seed0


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
    grid = np.zeros((grid_n, grid_n), dtype=np.float64)
    if len(centroids) == 0:
        return grid
    ix = np.clip((centroids[:, 0] * grid_n).astype(np.int64), 0, grid_n - 1)
    iy = np.clip((centroids[:, 1] * grid_n).astype(np.int64), 0, grid_n - 1)
    np.add.at(grid, (iy, ix), 1.0)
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
    rail_pad = 0.28 * dx if (include_z_rail and max_h > 0.0) else 0.04 * dx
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
    xy, _, rings = extract_clean_rings(data)
    layers = extract_layers(data)
    k_count = int(layers.max()) + 1 if len(layers) else 1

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

    grid_segs = []
    for t in (0.25, 0.50, 0.75):
        grid_segs.append(np.array([[t, 0.0], [t, 1.0]]))
        grid_segs.append(np.array([[0.0, t], [1.0, t]]))
    ax.add_collection(LineCollection(grid_segs, colors="#e6edf5", linewidths=0.50, zorder=1.2))

    face_records: list[tuple[float, int, np.ndarray]] = []
    for e_idx, _, pts in rings:
        x, y = pts[:, 0], pts[:, 1]
        area_est = 0.5 * abs(float(np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y)))
        face_records.append((area_est, int(layers[e_idx]), fillet_polygon_ring(pts, frac=0.14)))
    face_records.sort(key=lambda r: (-r[0], r[1]))

    n_faces = len(face_records)
    if n_faces <= 180:
        b_fa, b_ea, b_lw = 0.25, 0.90, 0.90
        dot_s, dot_a = 6.0, 0.76
    elif n_faces <= 600:
        b_fa, b_ea, b_lw = 0.20, 0.84, 0.66
        dot_s, dot_a = 2.8, 0.65
    else:
        b_fa, b_ea, b_lw = 0.12, 0.60, 0.42
        dot_s, dot_a = 1.3, 0.45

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

    if len(xy) > 0:
        ax.scatter(
            xy[:, 0],
            xy[:, 1],
            s=dot_s,
            c="#1e293b",
            edgecolors="#ffffff" if n_faces <= 450 else "none",
            linewidths=0.28 if n_faces <= 450 else 0.0,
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
            fontsize=6.4,
            fontweight="bold",
            color="#ffffff",
            bbox=dict(boxstyle="round,pad=0.18", facecolor=CRIMSON, edgecolor="none", alpha=0.90),
            zorder=8.0,
        )

    ax.set_xlim(-0.14, 1.15)
    ax.set_ylim(-0.14, 1.15)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor(accent_color)
        sp.set_linewidth(0.95)
    if title:
        ax.set_title(title, fontsize=8.5, fontweight="bold", color=title_color, pad=4.5)
    if subtitle:
        ax.text(
            0.5,
            -0.025,
            subtitle,
            transform=ax.transAxes,
            ha="center",
            va="top",
            fontsize=6.85,
            color=INK,
            bbox=dict(boxstyle="round,pad=0.22", facecolor="#f8fafc", edgecolor=accent_color, linewidth=0.75),
            zorder=10,
        )


def extract_shared_vertex_pillars(
    data: dict[str, Any],
    node_idx: dict[Any, int],
    layers: list[int],
) -> list[tuple[int, list[int], int]]:
    """Extract all multi-layer shared vertices (`z_min < z_max`).

    Returns a list of `(v_idx, sorted_unique_layers, span)` tuples where
    `span = sorted_unique_layers[-1] - sorted_unique_layers[0] >= 1`.
    """
    edges = data.get("hyperedges", [])
    n_nodes = len(data.get("nodes", []))
    layer_sets: list[set[int]] = [set() for _ in range(n_nodes)]
    for e_idx, edge in enumerate(edges):
        if e_idx >= len(layers):
            continue
        lv = int(layers[e_idx])
        for nid in edge.get("nodes", ()):
            vi = node_idx.get(nid)
            if vi is not None:
                layer_sets[vi].add(lv)

    pillars: list[tuple[int, list[int], int]] = []
    for v_idx, lset in enumerate(layer_sets):
        if len(lset) >= 2:
            lvs = sorted(lset)
            span = lvs[-1] - lvs[0]
            if span >= 1:
                pillars.append((v_idx, lvs, span))
    return pillars


def build_depth_sorted_pillar_layers(
    pillars: list[tuple[int, list[int], int]],
    xy: np.ndarray,
    heights: list[float],
    delta_vis: float,
    *,
    z_slice: tuple[int, int] | None = None,
) -> tuple[
    dict[int, list[tuple[float, np.ndarray, tuple[float, float, float, float], float]]],
    dict[int, list[np.ndarray]],
    list[np.ndarray],
]:
    """Decompose shared-vertex pillars into per-layer depth-sorted segments and contact dots.

    Every shared vertex (`z_min < z_max`) is split across consecutive layer steps `[lv, lv+1]`
    so segments interleave cleanly between polygon layer `lv` and layer `lv+1` (no opaque
    foreground birdcage). Color, linewidth, and opacity adapt smoothly to shared-vertex count
    using neutral slate tones (`#475569` / `#64748b`), mildly emphasizing long-span hub pillars
    in dense Scale-1k stacks.

    Returns:
      - `active_segs_by_layer`: `lv -> [(depth_key, seg_2x2, rgba, lw), ...]`
      - `contact_dots_by_layer`: `lv -> [proj_pt_2, ...]` (contact dots at vertex's incident layers)
      - `ghost_segs`: segments outside `z_slice` rendered softly to match ghost layers
    """
    k_count = len(heights)
    active_segs_by_layer: dict[int, list[tuple[float, np.ndarray, tuple[float, float, float, float], float]]] = {}
    contact_dots_by_layer: dict[int, list[np.ndarray]] = {}
    ghost_segs: list[np.ndarray] = []

    if not pillars or k_count < 2:
        return active_segs_by_layer, contact_dots_by_layer, ghost_segs

    n_sh = len(pillars)
    spans = sorted(p[2] for p in pillars)
    # Top ~18% longest spans (and at least 3 layers) receive slightly crisper slate emphasis
    q_idx = min(len(spans) - 1, int(0.82 * len(spans)))
    hub_span_thresh = max(3, spans[q_idx])

    if z_slice is not None:
        base_col, hub_col = SLATE_PILLAR, "#334155"
        base_alpha, hub_alpha = 0.38, 0.48
        base_lw, hub_lw = 0.58, 0.72
    elif n_sh <= 160:
        base_col, hub_col = SLATE_PILLAR, "#334155"
        base_alpha, hub_alpha = 0.38, 0.48
        base_lw, hub_lw = 0.62, 0.76
    elif n_sh <= 480:
        base_col, hub_col = SLATE_PILLAR, "#334155"
        base_alpha, hub_alpha = 0.30, 0.42
        base_lw, hub_lw = 0.52, 0.68
    elif n_sh <= 950:
        base_col, hub_col = SLATE, SLATE_PILLAR
        base_alpha, hub_alpha = 0.25, 0.38
        base_lw, hub_lw = 0.46, 0.60
    else:
        # Scale-1k (>950 shared vertices): keep short/medium pillars delicate, long-span hubs crisp
        base_col, hub_col = SLATE, SLATE_PILLAR
        base_alpha, hub_alpha = 0.21, 0.36
        base_lw, hub_lw = 0.42, 0.56

    # Pre-project base (z=0) XY positions and z_step once for fast vectorized projection
    v_indices = np.array([p[0] for p in pillars], dtype=np.int64)
    base_pts = project_unit_pts(xy[v_indices], 0.0, delta_vis)
    _, _, _, _, z_step = projection_matrix(RENDER_AZIMUTH, RENDER_ELEVATION, delta_vis)

    for idx_in_list, (_, lvs, span) in enumerate(pillars):
        bx = float(base_pts[idx_in_list, 0])
        by = float(base_pts[idx_in_list, 1])
        # Back-to-front ordering key within the same layer (higher projected y = farther back)
        depth_key = -by
        is_hub = span >= hub_span_thresh
        rgba = to_rgba(hub_col, hub_alpha) if is_hub else to_rgba(base_col, base_alpha)
        lw = hub_lw if is_hub else base_lw

        lo, hi = lvs[0], min(lvs[-1], k_count - 1)
        for lv in lvs:
            if lv >= k_count:
                continue
            if z_slice is None or (z_slice[0] <= lv <= z_slice[1]):
                pt = np.array([bx, by + float(heights[lv]) * z_step], dtype=np.float64)
                contact_dots_by_layer.setdefault(lv, []).append(pt)

        for lv in range(lo, hi):
            y0 = by + float(heights[lv]) * z_step
            y1 = by + float(heights[lv + 1]) * z_step
            seg = np.array([[bx, y0], [bx, y1]], dtype=np.float64)
            if z_slice is not None:
                # Segment lies inside the active 5-layer Z-slice band if both endpoints are in band
                if z_slice[0] <= lv and (lv + 1) <= z_slice[1]:
                    active_segs_by_layer.setdefault(lv, []).append((depth_key, seg, rgba, lw))
                else:
                    ghost_segs.append(seg)
            else:
                active_segs_by_layer.setdefault(lv, []).append((depth_key, seg, rgba, lw))

    return active_segs_by_layer, contact_dots_by_layer, ghost_segs


def render_clean_25d_panel(
    ax: plt.Axes,
    data: dict[str, Any],
    *,
    delta_vis: float,
    z_slice: tuple[int, int] | None = None,
    show_shared_pillars: bool = True,
    show_slice_pillars: bool | None = None,
    show_z_rail: bool = True,
    fixed_xlim: tuple[float, float] | None = None,
    fixed_ylim: tuple[float, float] | None = None,
    title: str = "",
    title_color: str = TITLE_BLACK,
    subtitle: str = "",
    accent_color: str = GRID,
) -> None:
    if show_slice_pillars is not None and z_slice is not None:
        show_shared_pillars = bool(show_slice_pillars)

    xy, node_idx, rings = extract_clean_rings(data)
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
    b_fa = 0.15 if dense else (0.26 if z_slice is not None else 0.24)
    b_ea = 0.60 if dense else (0.94 if z_slice is not None else 0.90)
    b_lw = 0.45 if dense else (1.00 if z_slice is not None else 0.78)

    ghost_verts: list[np.ndarray] = []
    faces_by_layer: dict[int, list[tuple[np.ndarray, tuple[float, float, float, float], tuple[float, float, float, float], float]]] = {}
    vertex_dots_by_layer: dict[int, list[np.ndarray]] = {}

    for _, lv, proj, raw_proj in face_records:
        if z_slice is not None and not (z_slice[0] <= lv <= z_slice[1]):
            ghost_verts.append(proj)
        else:
            fc, ec, lw = layer_multi_depth_style(
                lv, k_count, base_fill_alpha=b_fa, base_edge_alpha=b_ea, base_lw=b_lw, z_slice=z_slice
            )
            faces_by_layer.setdefault(lv, []).append((proj, fc, ec, lw))
            if not dense:
                vertex_dots_by_layer.setdefault(lv, []).append(raw_proj)

    pillar_segs_by_layer: dict[int, list[tuple[float, np.ndarray, tuple[float, float, float, float], float]]] = {}
    pillar_contacts_by_layer: dict[int, list[np.ndarray]] = {}
    ghost_pillar_segs: list[np.ndarray] = []
    n_shared_pillars = 0
    if show_shared_pillars and k_count >= 2:
        pillars = extract_shared_vertex_pillars(data, node_idx, layers)
        n_shared_pillars = len(pillars)
        pillar_segs_by_layer, pillar_contacts_by_layer, ghost_pillar_segs = build_depth_sorted_pillar_layers(
            pillars, xy, heights, delta_vis, z_slice=z_slice
        )

    if ghost_pillar_segs:
        ax.add_collection(
            LineCollection(
                ghost_pillar_segs,
                colors=to_rgba("#94a3b8", 0.065),
                linewidths=0.26,
                zorder=1.9,
            )
        )

    if ghost_verts:
        ax.add_collection(
            PolyCollection(
                ghost_verts,
                facecolors=[to_rgba("#94a3b8", 0.026)],
                edgecolors=[to_rgba("#94a3b8", 0.11)],
                linewidths=0.28,
                zorder=2.0,
            )
        )

    # Interleave faces, contact dots, and pillar segments layer-by-layer (zorder 3.0 -> 5.2)
    # so pillars pass naturally between layer `lv` and layer `lv+1` with true depth ordering.
    z_span = 2.2 / max(1, k_count)
    contact_dot_s = (
        3.2 if z_slice is not None else (3.0 if n_shared_pillars <= 180 else (1.8 if n_shared_pillars <= 600 else 1.0))
    )
    contact_dot_alpha = (
        0.65 if z_slice is not None else (0.58 if n_shared_pillars <= 180 else (0.45 if n_shared_pillars <= 600 else 0.30))
    )
    vdot_s = 2.8 if z_slice is not None else (2.6 if len(face_records) <= 180 else 1.5)

    for lv in range(k_count):
        z_base = 3.0 + lv * z_span
        layer_faces = faces_by_layer.get(lv)
        if layer_faces:
            ax.add_collection(
                PolyCollection(
                    [f[0] for f in layer_faces],
                    facecolors=[f[1] for f in layer_faces],
                    edgecolors=[f[2] for f in layer_faces],
                    linewidths=[f[3] for f in layer_faces],
                    antialiaseds=True,
                    zorder=z_base,
                )
            )

        layer_vdots = vertex_dots_by_layer.get(lv)
        if layer_vdots:
            v_arr = np.vstack(layer_vdots)
            if len(v_arr) > 0:
                ax.scatter(
                    v_arr[:, 0],
                    v_arr[:, 1],
                    s=vdot_s,
                    c="#1e293b",
                    alpha=0.42 if z_slice is not None else 0.36,
                    linewidths=0.0,
                    zorder=z_base + 0.25 * z_span,
                )

        layer_contacts = pillar_contacts_by_layer.get(lv)
        if layer_contacts:
            c_arr = np.asarray(layer_contacts, dtype=np.float64)
            ax.scatter(
                c_arr[:, 0],
                c_arr[:, 1],
                s=contact_dot_s,
                c="#334155",
                alpha=contact_dot_alpha,
                linewidths=0.0,
                zorder=z_base + 0.42 * z_span,
            )

        layer_psegs = pillar_segs_by_layer.get(lv)
        if layer_psegs:
            layer_psegs.sort(key=lambda item: item[0])
            ax.add_collection(
                LineCollection(
                    [item[1] for item in layer_psegs],
                    colors=[item[2] for item in layer_psegs],
                    linewidths=[item[3] for item in layer_psegs],
                    capstyle="round",
                    zorder=z_base + 0.68 * z_span,
                )
            )

    if show_z_rail and k_count >= 2:
        right_pt = project_unit_pts(np.array([[0.0, 1.0]]), 0.0, delta_vis)[0]
        span_x = float(base_proj[:, 0].max() - base_proj[:, 0].min()) or 1.0
        rail_x = float(right_pt[0]) + 0.042 * span_x
        _, _, _, _, z_step = projection_matrix(RENDER_AZIMUTH, RENDER_ELEVATION, delta_vis)
        y0_rail = float(right_pt[1])
        y1_rail = y0_rail + float(heights[-1]) * z_step
        ax.plot([rail_x, rail_x], [y0_rail, y1_rail], color=LIGHT_MUTED, lw=0.88, zorder=6.0)
        tick_w = 0.022 * span_x
        tick_stride = 1 if k_count <= 55 else 2
        for li, hv in enumerate(heights):
            is_end = li == 0 or li == k_count - 1
            if not is_end and (li % tick_stride != 0):
                continue
            in_band = (z_slice is None) or (z_slice[0] <= li <= z_slice[1])
            ty = y0_rail + float(hv) * z_step
            t_col = INK if is_end else (BLUE if in_band else LIGHT_GRID)
            ax.plot(
                [rail_x - tick_w * 0.45, rail_x + tick_w * (1.05 if is_end else 0.72)],
                [ty, ty],
                color=t_col,
                lw=0.95 if is_end else (0.45 if k_count > 20 else 0.72),
                zorder=6.1,
            )
        if z_slice is not None:
            ylo_s = y0_rail + float(heights[min(z_slice[0], k_count - 1)]) * z_step
            yhi_s = y0_rail + float(heights[min(z_slice[1], k_count - 1)]) * z_step
            ax.plot([rail_x, rail_x], [ylo_s, yhi_s], color=AMBER, lw=2.3, zorder=6.2)
        ax.text(rail_x + tick_w * 1.4, y0_rail, "L0", fontsize=6.1, color=MUTED, va="center", ha="left", zorder=6.5)
        ax.text(
            rail_x + tick_w * 1.4,
            y1_rail,
            f"L{k_count - 1}\n(K={k_count})",
            fontsize=6.1,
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
        ax.set_title(title, fontsize=8.4, fontweight="bold", color=title_color, pad=4.5)
    if subtitle:
        ax.text(
            0.5,
            -0.025,
            subtitle,
            transform=ax.transAxes,
            ha="center",
            va="top",
            fontsize=6.75,
            color=INK,
            bbox=dict(boxstyle="round,pad=0.22", facecolor="#f8fafc", edgecolor=accent_color, linewidth=0.75),
            zorder=10,
        )


# ==============================================================================
# Helper for 2D 4x4 Top-Down Figures (Fig 1 Core4 & Fig 2 Extra4)
# ==============================================================================
def render_topdown_4rows(
    exp_dir: Path,
    out_path: Path,
    *,
    suptitle: str,
    row_specs: list[tuple[str, str]],
    footnote: str,
) -> None:
    agg, s0 = load_tables(exp_dir)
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

    fig.suptitle(suptitle, fontsize=12.6, fontweight="bold", color=TITLE_BLACK, y=0.978)
    fig.text(
        0.5,
        0.953,
        "Identical unit canvas [0, 1]² frame + convex-safe 14% filleted contours + vertex markers + layer_multi soft palette + subtle 16×16 density (panels: seed-0; banners: multi-seed mean±std).",
        ha="center",
        va="center",
        fontsize=8.9,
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
        fontsize=8.0,
        columnspacing=1.5,
    )

    for r_idx, (ds_key, ds_banner) in enumerate(row_specs):
        ldir = exp_dir / "layouts" / ds_key
        inner = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=outer[r_idx], wspace=0.055)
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

        b0, b3 = axes_row[0].get_position(), axes_row[3].get_position()
        row_cx = 0.5 * (b0.x0 + b3.x1)
        row_top = max(b0.y1, b3.y1) + 0.017
        af = agg[(ds_key, "proposed_fixedxy")]
        ab = agg[(ds_key, "blind_goldilocks_2d")]
        ap = agg[(ds_key, "proposed_free")]
        n_runs = int(ap["n_runs"])
        summary_txt = (
            f"n={n_runs} mean: K {float(af['used_layers_mean']):.1f}→{float(ap['used_layers_mean']):.1f}±{float(ap['used_layers_std']):.1f} "
            f"(vs Blind {float(ab['used_layers_mean']):.1f}) · "
            f"Cov {float(af['cov_canvas_mean'])*100:.1f}%→{float(ap['cov_canvas_mean'])*100:.1f}% · "
            f"r_pt {float(af['r_med_pt_mean']):.2f}→{float(ap['r_med_pt_mean']):.2f}pt · "
            f"θ10 {float(af['theta_p10_deg_mean']):.1f}°→{float(ap['theta_p10_deg_mean']):.1f}°"
        )
        fig.text(
            row_cx,
            row_top,
            f"{ds_banner}   |   {summary_txt}",
            ha="center",
            va="bottom",
            fontsize=8.35,
            fontweight="bold",
            color=TITLE_BLACK,
            bbox=dict(boxstyle="round,pad=0.20", facecolor=SOFT_BG, edgecolor=GRID, linewidth=0.75),
        )

    fig.text(0.5, 0.007, footnote, ha="center", va="bottom", fontsize=7.65, color=MUTED, style="italic")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=185, facecolor="#ffffff")
    plt.close(fig)


def render_fig1_topdown_core4(exp_dir: Path, out_path: Path) -> None:
    render_topdown_4rows(
        exp_dir,
        out_path,
        suptitle="Phase 3A 2D Top-Down Anti-Clumping Comparison (Core 4 Dense Benchmarks, Unit Canvas [0, 1]²)",
        row_specs=[
            ("marseille_fixed", "(a) Marseilles '13 [Regime I · |F|=126, K_ref=34]"),
            ("dblp_tvcg", "(b) DBLP-TVCG '15–'17 [Regime I · |F|=361, K_ref=10]"),
            ("dblp_tpami_2020", "(c) DBLP-TPAMI '13–'20 [Regime II · |F|=815, K_ref=46]"),
            ("dblp_tvcg_2013_2020", "(d) DBLP-TVCG '13–'20 Primal [Regime II · |F|=1,326, K_ref=42]"),
        ],
        footnote="Note: All Blind-2D & Proposed Free-2.5D runs pass strict 2-tier fairness (0 SI, 0 CW, within [0,1]²). FixedXY FAIL on TVCG/TPAMI/TVCG'13-'20 is solely due to legacy CW faces in raw inputs (0 SI).",
    )


def render_fig2_topdown_extra4(exp_dir: Path, out_path: Path) -> None:
    render_topdown_4rows(
        exp_dir,
        out_path,
        suptitle="Phase 3A 2D Top-Down Anti-Clumping Comparison (Remaining 4 Benchmarks: Regime II & III Full Disclosure)",
        row_specs=[
            ("vispubdata_2010_2021_lcc", "(e) Vispubdata '10–'21 LCC [Regime II · |F|=1,228, K_ref=38]"),
            ("dblp_thms_2023", "(f) DBLP-THMS+ '13–'23 [Regime II/III · |F|=571, K_ref=17]"),
            ("dblp_tor_2020", "(g) DBLP-TOR '13–'20 [Regime III Sparse · |F|=174, K_ref=3]"),
            ("dblp_tpami", "(h) DBLP-TPAMI '13–'15 [Regime III Sparse · |F|=106, K_ref=3]"),
        ],
        footnote="Honest Regime III disclosure: On already-sparse inputs (TOR & TPAMI '13-'15, K_ref=3), FixedXY is optimal for layer count, whereas Free-2.5D trades +2–5 layers to enlarge tiny 0.86–1.07pt faces to readable 3.8–4.8pt.",
    )


# ==============================================================================
# Figure 3: Clean 2.5D Fixed-Step 5-Stage Comparison (3 Representative Regimes)
# ==============================================================================
def render_fig3_25d_clean_regimes(exp_dir: Path, out_path: Path) -> None:
    agg, s0 = load_tables(exp_dir)
    row_specs = [
        ("marseille_fixed", "(Row 1) Marseilles '13 [Regime I · K_ref=34, δ_vis=0.0227]"),
        ("dblp_tvcg", "(Row 2) DBLP-TVCG '15–'17 [Regime I · K_ref=10, δ_vis=0.0533]"),
        ("dblp_tpami_2020", "(Row 3) DBLP-TPAMI '13–'20 [Regime II · K_ref=46, δ_vis=0.0167]"),
    ]
    stage_specs = [
        ("legacy_4dir", "Legacy-4Dir (Uniform Z)", SLATE, MUTED),
        ("proposed_fixedxy", "Proposed-FixedXY (Adapt Z)", TEAL, TEAL),
        ("blind_goldilocks_2d", "Blind-Goldilocks-2D (2D-First)", AMBER, AMBER),
        ("proposed_anchored_025", "Proposed Anchored (τ=0.25)", INDIGO, INDIGO),
        ("proposed_free", "Proposed Free-2.5D (Goldilocks)", BLUE, BLUE),
    ]

    fig = plt.figure(figsize=(18.8, 15.6), dpi=180, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        3,
        1,
        figure=fig,
        hspace=0.44,
        left=0.018,
        right=0.986,
        top=0.862,
        bottom=0.042,
    )

    fig.suptitle(
        "Phase 3A Representative Regimes: Depth-Sorted 2.5D Comparison with Shared-Vertex Slate Pillars (seed-0)",
        fontsize=12.6,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.974,
    )
    fig.text(
        0.5,
        0.946,
        "Identical δ_vis(K_ref), el=35°, az=45°, unit [0, 1]² baseplate & shared axis bounds per row. Depth-sorted subtle slate shared-vertex pillars (replacing opaque foreground red pillars) + 14% filleted contours.",
        ha="center",
        va="center",
        fontsize=8.75,
        color=MUTED,
    )

    legend_handles = [
        Patch(facecolor=LAYER_MULTI_CMAP(0.05), edgecolor="#064e3b", alpha=0.55, label="Lower layers (Teal)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.45), edgecolor="#1e3a8a", alpha=0.55, label="Middle layers (Blue/Indigo)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.95), edgecolor="#78350f", alpha=0.55, label="Upper layers (Amber)"),
        Line2D([0], [0], color=SLATE_PILLAR, lw=1.15, alpha=0.72, label="Shared-vertex pillar (depth-sorted slate)"),
        Line2D([0], [0], marker="o", ms=3.8, mfc="#334155", mec="none", ls="none", label="Layer contact / vertex dot"),
        Line2D([0], [0], color=BLUE, lw=1.4, label="WYSIWYG Z-height rail"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.922),
        ncol=6,
        frameon=False,
        fontsize=7.75,
        columnspacing=1.0,
    )

    p_idx = 0
    for r_idx, (ds_key, ds_lbl) in enumerate(row_specs):
        ldir = exp_dir / "layouts" / ds_key
        lays = [load_json(ldir / f"{mkey}_seed0.json") for mkey, *_ in stage_specs]
        rows_s0 = [s0[(ds_key, mkey)] for mkey, *_ in stage_specs]
        delta_vis = float(rows_s0[1]["delta_vis"])
        xlim, ylim = compute_shared_unit_25d_limits(lays, delta_vis, include_z_rail=True)

        inner = gridspec.GridSpecFromSubplotSpec(1, 5, subplot_spec=outer[r_idx], wspace=0.055)
        axes_row: list[plt.Axes] = []

        for c_idx, ((mkey, st_lbl, acc_col, t_col), lay, row) in enumerate(zip(stage_specs, lays, rows_s0)):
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
                show_shared_pillars=True,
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
        row_top = max(b0.y1, b4.y1) + 0.019
        af = agg[(ds_key, "proposed_fixedxy")]
        ab = agg[(ds_key, "blind_goldilocks_2d")]
        ap = agg[(ds_key, "proposed_free")]
        banner_sum = (
            f"5-seed mean: K {float(af['used_layers_mean']):.1f}→{float(ap['used_layers_mean']):.1f}±{float(ap['used_layers_std']):.1f} "
            f"(s0={int(rows_s0[4]['used_layers'])}, vs Blind {float(ab['used_layers_mean']):.1f}) · "
            f"X_2D {float(af['x2d_mean']):,.0f}→{float(ap['x2d_mean']):,.0f} · "
            f"θ10 {float(af['theta_p10_deg_mean']):.1f}°→{float(ap['theta_p10_deg_mean']):.1f}°"
        )
        fig.text(
            row_cx,
            row_top,
            f"{ds_lbl}   |   {banner_sum}",
            ha="center",
            va="bottom",
            fontsize=8.6,
            fontweight="bold",
            color=TITLE_BLACK,
            bbox=dict(boxstyle="round,pad=0.20", facecolor=SOFT_BG, edgecolor=GRID, linewidth=0.75),
        )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180, facecolor="#ffffff")
    plt.close(fig)


# ==============================================================================
# Figure 4: Scale-1k Clean Full Stack (FixedXY / Blind-2D / Free-2.5D) + 5-Layer Z-Slice
# ==============================================================================
def render_fig4_scale1k_zslice(exp_dir: Path, out_path: Path) -> None:
    agg, s0 = load_tables(exp_dir)
    row_specs = [
        ("dblp_tvcg_2013_2020", "(Row 1) DBLP-TVCG '13–'20 Primal  [Scale-1k · |E|=1,570, |F|=1,326, K_ref=42, δ_vis=0.0183]"),
        ("vispubdata_2010_2021_lcc", "(Row 2) Vispubdata '10–'21 LCC  [Scale-1k · |E|=1,419, |F|=1,228, K_ref=38, δ_vis=0.0203]"),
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
        "Scale-1k Large-Dense Benchmarks: Depth-Sorted 2.5D Full Stack & Densest 5-Layer Z-Slice with Slate Pillars (seed-0)",
        fontsize=12.2,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.972,
    )
    fig.text(
        0.5,
        0.937,
        "Cols 1–3 share exact fixed δ_vis & identical axis bounds (all shared vertices linked via depth-sorted subtle slate pillars, exposing Blind-2D's 97–135 layer explosion). Cols 4–5 zoom into densest 5-layer Z-slices.",
        ha="center",
        va="center",
        fontsize=8.55,
        color=MUTED,
    )

    legend_handles = [
        Patch(facecolor=LAYER_MULTI_CMAP(0.05), edgecolor="#064e3b", alpha=0.55, label="Stack / slice bottom (Teal)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.45), edgecolor="#1e3a8a", alpha=0.55, label="Stack / slice middle (Blue/Indigo)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.95), edgecolor="#78350f", alpha=0.55, label="Stack / slice top (Amber)"),
        Patch(facecolor="#94a3b8", edgecolor="#94a3b8", alpha=0.18, label="Outside 5-layer Z-slice (ghost)"),
        Line2D([0], [0], color=AMBER, lw=2.4, label="Active 5-layer Z-slice rail band"),
        Line2D([0], [0], color=SLATE_PILLAR, lw=1.15, alpha=0.72, label="Shared-vertex pillar (depth-sorted slate)"),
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

    for r_idx, (ds_key, ds_lbl) in enumerate(row_specs):
        ldir = exp_dir / "layouts" / ds_key
        fix_lay = load_json(ldir / "proposed_fixedxy_seed0.json")
        bl_lay = load_json(ldir / "blind_goldilocks_2d_seed0.json")
        fr_lay = load_json(ldir / "proposed_free_seed0.json")

        r_fix = s0[(ds_key, "proposed_fixedxy")]
        r_bl = s0[(ds_key, "blind_goldilocks_2d")]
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

        # Cols 1-3 share exact bounds spanning Blind-2D's tall tower to show true WYSIWYG stack ratio!
        xlim_full3, ylim_full3 = compute_shared_unit_25d_limits([fix_lay, bl_lay, fr_lay], delta_vis, include_z_rail=True)
        # Tall K=97..135 aspect narrows horizontal box width, so add shared right margin for "L134 (K=135)" label
        dx_f3 = xlim_full3[1] - xlim_full3[0]
        xlim_full3 = (xlim_full3[0], xlim_full3[1] + 0.24 * dx_f3)
        # Cols 4-5 share exact bounds spanning FixedXY & Free-2.5D so the 5-layer Z-slice is large and readable!
        xlim_sl2, ylim_sl2 = compute_shared_unit_25d_limits([fix_lay, fr_lay], delta_vis, include_z_rail=True)

        inner = gridspec.GridSpecFromSubplotSpec(
            1, 5, subplot_spec=outer[r_idx], wspace=0.055, width_ratios=[1.0, 1.0, 1.0, 1.15, 1.15]
        )
        axes = [fig.add_subplot(inner[0, c]) for c in range(5)]

        render_clean_25d_panel(
            axes[0],
            fix_lay,
            delta_vis=delta_vis,
            fixed_xlim=xlim_full3,
            fixed_ylim=ylim_full3,
            show_shared_pillars=True,
            title=f"FixedXY Full (K={r_fix['used_layers']})",
            subtitle=(
                f"MVAR={float(r_fix['mvar']):.3f} · X2D={int(r_fix['x2d']):,}\n"
                f"Cov={float(r_fix['cov_canvas'])*100:.1f}% · r_pt={float(r_fix['r_med_pt']):.2f} · θ10={float(r_fix['theta_p10_deg']):.1f}°"
            ),
            accent_color=SLATE,
        )
        render_clean_25d_panel(
            axes[1],
            bl_lay,
            delta_vis=delta_vis,
            fixed_xlim=xlim_full3,
            fixed_ylim=ylim_full3,
            show_shared_pillars=True,
            title=f"Blind-Goldilocks-2D (K={r_bl['used_layers']}!)",
            title_color=AMBER,
            subtitle=(
                f"K={r_bl['used_layers']} (tower!) · X2D={int(r_bl['x2d']):,}\n"
                f"Cov={float(r_bl['cov_canvas'])*100:.1f}% · r_pt={float(r_bl['r_med_pt']):.2f} · θ10={float(r_bl['theta_p10_deg']):.1f}°"
            ),
            accent_color=AMBER,
        )
        dk_bl = int(r_fr["used_layers"]) - int(r_bl["used_layers"])
        render_clean_25d_panel(
            axes[2],
            fr_lay,
            delta_vis=delta_vis,
            fixed_xlim=xlim_full3,
            fixed_ylim=ylim_full3,
            show_shared_pillars=True,
            title=f"Proposed Free-2.5D (K={r_fr['used_layers']}, {dk_bl:+d} vs Blind)",
            title_color=BLUE,
            subtitle=(
                f"MVAR={float(r_fr['mvar']):.3f} · X2D={int(r_fr['x2d']):,}\n"
                f"Cov={float(r_fr['cov_canvas'])*100:.1f}% · r_pt={float(r_fr['r_med_pt']):.2f} · θ10={float(r_fr['theta_p10_deg']):.1f}°"
            ),
            accent_color=BLUE,
        )
        render_clean_25d_panel(
            axes[3],
            fix_lay,
            delta_vis=delta_vis,
            z_slice=band_fix,
            show_shared_pillars=True,
            fixed_xlim=xlim_sl2,
            fixed_ylim=ylim_sl2,
            title=f"FixedXY 5-Layer Z-Slice (L{band_fix[0]}–L{band_fix[1]})",
            subtitle=(
                f"MVAR_w5={float(r_fix['mvar_w5']):.3f} · X2.5D_w5={float(r_fix['x25d_w5']):,.0f}\n"
                f"Collapsed faces (r_pt={float(r_fix['r_med_pt']):.2f}pt)"
            ),
            accent_color=TEAL,
        )
        render_clean_25d_panel(
            axes[4],
            fr_lay,
            delta_vis=delta_vis,
            z_slice=band_fr,
            show_shared_pillars=True,
            fixed_xlim=xlim_sl2,
            fixed_ylim=ylim_sl2,
            title=f"Free-2.5D 5-Layer Z-Slice (L{band_fr[0]}–L{band_fr[1]})",
            title_color=BLUE,
            subtitle=(
                f"MVAR_w5={float(r_fr['mvar_w5']):.3f} · X2.5D_w5={float(r_fr['x25d_w5']):,.0f}\n"
                f"Readable filleted faces (r_pt={float(r_fr['r_med_pt']):.2f}pt, θ10={float(r_fr['theta_p10_deg']):.1f}°)"
            ),
            accent_color=BLUE,
        )

        b0, b4 = axes[0].get_position(), axes[4].get_position()
        row_cx = 0.5 * (b0.x0 + b4.x1)
        row_top = max(b0.y1, b4.y1) + 0.023
        af = agg[(ds_key, "proposed_fixedxy")]
        ab = agg[(ds_key, "blind_goldilocks_2d")]
        ap = agg[(ds_key, "proposed_free")]
        banner_note = (
            f"3-seed mean: Free K={float(ap['used_layers_mean']):.0f} vs Blind {float(ab['used_layers_mean']):.0f} "
            f"({float(ap['used_layers_mean']) - float(ab['used_layers_mean']):+.0f} layers) · "
            f"X_2D {float(ap['x2d_mean'])/1000:.1f}k vs Blind {float(ab['x2d_mean'])/1000:.1f}k · "
            f"Cov {float(af['cov_canvas_mean'])*100:.1f}%→{float(ap['cov_canvas_mean'])*100:.1f}% · "
            f"θ10 {float(ap['theta_p10_deg_mean']):.1f}° vs Blind {float(ab['theta_p10_deg_mean']):.1f}°"
        )
        fig.text(
            row_cx,
            row_top,
            f"{ds_lbl}   |   {banner_note}",
            ha="center",
            va="bottom",
            fontsize=8.3,
            fontweight="bold",
            color=TITLE_BLACK,
            bbox=dict(boxstyle="round,pad=0.20", facecolor=SOFT_BG, edgecolor=GRID, linewidth=0.75),
        )

    fig.text(
        0.5,
        0.010,
        "Honest Scale-1k note: Expanding collapsed small faces to readable 2.29–2.36pt introduces an MVAR trade-off vs. FixedXY, yet Free-2.5D avoids Blind-2D's 97–135 layer tower explosion by 54–94 layers while keeping 5-layer Z-slices legible.",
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
# Figure 5: All-8 Multi-Seed Metrics + 3-Dataset Ablation + 3-Dataset tau Pareto
# ==============================================================================
def render_fig5_all8_ablation_pareto(exp_dir: Path, out_path: Path) -> None:
    agg, s0 = load_tables(exp_dir)

    abl_rows: dict[str, dict[str, dict[str, Any]]] = {}
    with (exp_dir / "ablation_components.csv").open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            abl_rows.setdefault(row["dataset"], {})[row["ablation_variant"]] = row

    pareto_rows: dict[str, dict[str, dict[str, Any]]] = {}
    with (exp_dir / "pareto_tau.csv").open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            pareto_rows.setdefault(row["dataset"], {})[row["pareto_tau_tag"]] = row

    # Ordered by Operating Regime: Regime I -> Regime II -> Regime III
    ds8 = [
        ("marseille_fixed", "Mars.\n(R-I)"),
        ("dblp_tvcg", "TVCG\n'15-'17"),
        ("dblp_tpami_2020", "TPAMI\n'13-'20"),
        ("dblp_tvcg_2013_2020", "TVCG\n'13-'20"),
        ("vispubdata_2010_2021_lcc", "Vispub\nLCC"),
        ("dblp_thms_2023", "THMS+\n'13-'23"),
        ("dblp_tor_2020", "TOR\n(R-III)"),
        ("dblp_tpami", "TPAMI\n'13-'15"),
    ]
    method_specs = [
        ("proposed_fixedxy", "FixedXY", SLATE),
        ("qu2022_style_reg", "Qu2022 (FAIL)", CRIMSON),
        ("blind_goldilocks_2d", "Blind-2D", AMBER),
        ("proposed_anchored_025", "Anchored (0.25)", INDIGO),
        ("proposed_free", "Proposed Free-2.5D", BLUE),
    ]

    fig = plt.figure(figsize=(19.2, 16.6), dpi=180, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        3,
        1,
        figure=fig,
        height_ratios=[1.05, 1.32, 0.98],
        hspace=0.45,
        left=0.078,
        right=0.955,
        top=0.892,
        bottom=0.048,
    )
    gs_r1 = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=outer[0], wspace=0.22)
    gs_r2 = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[1], wspace=0.32)
    gs_r3 = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[2], wspace=0.30)

    fig.suptitle(
        "Phase 3A Multi-Seed All-8 Benchmark Metrics (mean ± std), 3-Dataset Ablation & Anchored-to-Free τ Pareto",
        fontsize=13.2,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.976,
    )
    fig.text(
        0.5,
        0.949,
        "Row 1: All 8 public benchmarks (Public6 × 5 seeds, Scale-1k × 3 seeds; 263/263 verified).  Row 2: Single-removal component ablation (seed-0).  Row 3: Anchored-to-Free τ Pareto sweep (seed-0).",
        ha="center",
        va="center",
        fontsize=9.1,
        color=MUTED,
    )

    legend_handles = [
        Patch(facecolor=col, alpha=0.86, label=lbl) for _, lbl, col in method_specs
    ] + [
        Line2D([0], [0], color=BLUE, lw=2.0, marker="o", ms=4.5, label="Pareto K (Row 3 left)"),
        Line2D([0], [0], color=AMBER, lw=1.7, ls="--", marker="s", ms=4.0, label="Pareto X_2D (Row 3 right)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.925),
        ncol=7,
        frameon=False,
        fontsize=8.0,
        columnspacing=1.1,
    )

    x8 = np.arange(len(ds8))
    bw = 0.16

    # Row 1: All-8 Multi-Seed Bar Charts with mean ± std error bars
    r1_specs = [
        ("(a) Used Layers $K$ (↓, mean±std)", "used_layers_mean", "used_layers_std", "Used Layers $K$ (↓)", False, 1.0, (0, 152)),
        ("(b) 2D Crossings $X_{\\mathrm{2D}}$ (↓, log)", "x2d_mean", "x2d_std", "$X_{\\mathrm{2D}}$ (↓, log)", True, 1.0, (10, 5e5)),
        ("(c) Canvas Coverage Cov (%) (↑)", "cov_canvas_mean", "cov_canvas_std", "Coverage (%) (↑)", False, 100.0, (0, 66)),
        ("(d) Angle Quality $\\theta_{p10}$ (°) (↑)", "theta_p10_deg_mean", "theta_p10_deg_std", "$\\theta_{p10}$ (°) (↑)", False, 1.0, (0, 66)),
    ]
    for pi, (ptitle, mcol_name, scol_name, ylbl, is_log, scale_f, ylim_r) in enumerate(r1_specs):
        ax = fig.add_subplot(gs_r1[0, pi])
        ax.grid(True, axis="y", color=LIGHT_GRID, ls="--", lw=0.55, zorder=0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        # Subtle divider between Dense (Regimes I-II) and Sparse (Regime III)
        ax.axvline(5.5, color=LIGHT_MUTED, ls=":", lw=0.9, alpha=0.65, zorder=1)
        for mi, (mkey, _, col) in enumerate(method_specs):
            means = [max(1e-2 if is_log else 0.0, float(agg[(dk, mkey)][mcol_name]) * scale_f) for dk, _ in ds8]
            stds = [float(agg[(dk, mkey)][scol_name]) * scale_f for dk, _ in ds8]
            offs = x8 + (mi - 2.0) * bw
            ax.bar(
                offs,
                means,
                yerr=stds if not is_log else None,
                capsize=1.5 if not is_log else 0.0,
                error_kw=dict(ecolor=INK, lw=0.65, alpha=0.7),
                width=bw * 0.90,
                color=col,
                alpha=0.86,
                zorder=3,
            )
            if mkey == "proposed_free" and pi == 0:
                for ox, mv, sv in zip(offs, means, stds):
                    ax.text(
                        ox - 0.04,
                        mv + sv + 2.8,
                        f"{mv:.0f}" if mv >= 10 else f"{mv:.1f}",
                        ha="left",
                        va="bottom",
                        fontsize=5.8,
                        fontweight="bold",
                        color=BLUE,
                        bbox=dict(boxstyle="square,pad=0.04", facecolor="#ffffff", edgecolor="none", alpha=0.86),
                        zorder=8,
                    )
        if is_log:
            ax.set_yscale("log")
        ax.set_xlim(-0.55, len(ds8) - 0.30)
        ax.set_ylim(*ylim_r)
        ax.set_xticks(x8)
        ax.set_xticklabels([dl for _, dl in ds8], fontsize=6.4)
        ax.tick_params(axis="y", labelsize=7.2)
        ax.set_ylabel(ylbl, fontsize=8.0, fontweight="bold")
        ax.set_title(ptitle, fontsize=8.8, fontweight="bold", color=TITLE_BLACK, pad=6)

    # Row 2: 3-Dataset Component Single-Removal Ablation (Paired Horizontal K + X_2D)
    abl_targets = [
        ("marseille_fixed", "(e) Marseilles '13 — Component Ablation (s0)"),
        ("dblp_tvcg", "(f) DBLP-TVCG '15–'17 — Component Ablation (s0)"),
        ("dblp_tpami_2020", "(g) DBLP-TPAMI '13–'20 — Component Ablation (s0)"),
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
        vmap["ref_fixedxy"] = s0[(ds_key, "proposed_fixedxy")]
        vmap["ref_blind"] = s0[(ds_key, "blind_goldilocks_2d")]

        sub_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_r2[0, ti], wspace=0.14)
        ax_k = fig.add_subplot(sub_gs[0, 0])
        ax_x = fig.add_subplot(sub_gs[0, 1], sharey=ax_k)

        ks = [int(vmap[vk]["used_layers"]) for vk, _, _ in variant_order]
        xs = [int(vmap[vk]["x2d"]) for vk, _, _ in variant_order]
        cols = [vc for _, _, vc in variant_order]
        fk, fx = int(vmap["full"]["used_layers"]), int(vmap["full"]["x2d"])

        ax_k.grid(True, axis="x", color=LIGHT_GRID, ls="--", lw=0.55, zorder=0)
        ax_k.spines["top"].set_visible(False)
        ax_k.spines["right"].set_visible(False)
        ax_k.axvline(fk, color=BLUE, ls=":", lw=1.1, alpha=0.8, zorder=2)
        ax_k.barh(y_pos, ks, height=0.64, color=cols, alpha=0.85, zorder=3)
        kx_hi = max(ks) * 1.25 + 1.5
        ax_k.set_xlim(0, kx_hi)
        ax_k.set_yticks(y_pos)
        ax_k.set_yticklabels([vl for _, vl, _ in variant_order], fontsize=7.0)
        for lbl_obj, (vk, _, _) in zip(ax_k.get_yticklabels(), variant_order):
            if vk == "full":
                lbl_obj.set_fontweight("bold")
                lbl_obj.set_color(BLUE)
        ax_k.tick_params(axis="x", labelsize=7.0)
        ax_k.set_xlabel("Layers $K$ (↓)", fontsize=7.6, fontweight="bold")
        for yi, kv, (vk, _, _) in zip(y_pos, ks, variant_order):
            ax_k.text(
                kv + 0.025 * kx_hi,
                yi,
                f"{kv}",
                va="center",
                ha="left",
                fontsize=6.7,
                fontweight="bold" if vk == "full" or (kv > fk and vk.startswith("wo_")) else "normal",
                color=BLUE if vk == "full" else (CRIMSON if kv > fk and vk.startswith("wo_") else INK),
                bbox=dict(boxstyle="square,pad=0.05", facecolor="#ffffff", edgecolor="none", alpha=0.85),
                zorder=6,
            )

        ax_x.grid(True, axis="x", color=LIGHT_GRID, ls="--", lw=0.55, zorder=0)
        ax_x.spines["top"].set_visible(False)
        ax_x.spines["right"].set_visible(False)
        ax_x.axvline(fx, color=BLUE, ls=":", lw=1.1, alpha=0.8, zorder=2)
        ax_x.barh(y_pos, xs, height=0.64, color=cols, alpha=0.80, zorder=3)
        xx_hi = max(xs) * 1.30 + 200
        ax_x.set_xlim(0, xx_hi)
        ax_x.tick_params(axis="y", left=False, labelleft=False)
        ax_x.tick_params(axis="x", labelsize=7.0)
        ax_x.set_xlabel("Crossings $X_{\\mathrm{2D}}$ (↓)", fontsize=7.6, fontweight="bold")
        for yi, xv, (vk, _, _) in zip(y_pos, xs, variant_order):
            x_txt = f"{xv/1000:.1f}k" if xv >= 10000 else f"{xv:,}"
            ax_x.text(
                xv + 0.025 * xx_hi,
                yi,
                x_txt,
                va="center",
                ha="left",
                fontsize=6.6,
                fontweight="bold" if vk == "full" or (xv > fx * 1.15 and vk.startswith("wo_")) else "normal",
                color=BLUE if vk == "full" else (CRIMSON if xv > fx * 1.15 and vk.startswith("wo_") else INK),
                bbox=dict(boxstyle="square,pad=0.05", facecolor="#ffffff", edgecolor="none", alpha=0.85),
                zorder=6,
            )

        bk, bx = ax_k.get_position(), ax_x.get_position()
        fig.text(
            0.5 * (bk.x0 + bx.x1),
            max(bk.y1, bx.y1) + 0.010,
            ttitle,
            ha="center",
            va="bottom",
            fontsize=8.8,
            fontweight="bold",
            color=TITLE_BLACK,
        )

    # Row 3: 3-Dataset Anchored-to-Free tau Pareto Curves
    tau_tags = ["tau000", "tau010", "tau015", "tau025", "tau035", "tauinf"]
    tau_lbls = ["0.00\n(Fixed)", "0.10", "0.15", "0.25", "0.35", "∞\n(Free)"]
    xs_t = np.arange(len(tau_tags))
    pareto_specs = [
        ("marseille_fixed", "(h) Marseilles '13 — Anchored-to-Free τ Pareto"),
        ("dblp_tvcg", "(i) DBLP-TVCG '15–'17 — Anchored-to-Free τ Pareto"),
        ("dblp_tpami_2020", "(j) DBLP-TPAMI '13–'20 — Anchored-to-Free τ Pareto"),
    ]

    for pi, (ds_key, ptitle) in enumerate(pareto_specs):
        pmap = pareto_rows[ds_key]
        ks = [int(pmap[t]["used_layers"]) for t in tau_tags]
        x2ds = [int(pmap[t]["x2d"]) for t in tau_tags]
        th10s = [float(pmap[t]["theta_p10_deg"]) for t in tau_tags]

        ax_p = fig.add_subplot(gs_r3[0, pi])
        ax_p.grid(True, color=LIGHT_GRID, ls="--", lw=0.55, zorder=0)
        ax_p.spines["top"].set_visible(False)

        ax_p.plot(xs_t, ks, color=BLUE, lw=2.2, marker="o", ms=5.2, zorder=5)
        k_lo, k_hi = min(ks), max(ks)
        k_pad = max(1.2, 0.28 * (k_hi - k_lo + 1))
        ax_p.set_ylim(k_lo - k_pad * 0.85, k_hi + k_pad * 0.95)
        ax_p.set_xticks(xs_t)
        ax_p.set_xticklabels(tau_lbls, fontsize=7.2)
        ax_p.tick_params(axis="y", labelsize=7.5, colors=BLUE)
        ax_p.set_ylabel("Used Layers $K$ (↓)", fontsize=8.0, fontweight="bold", color=BLUE)
        ax_p.set_title(ptitle, fontsize=8.8, fontweight="bold", color=TITLE_BLACK, pad=6)

        # Annotate Free endpoint K & θ10 (placed in clean open space per dataset)
        if ds_key == "marseille_fixed":
            ann_xytext = (4.10, 22.5)
        elif ds_key == "dblp_tvcg":
            ann_xytext = (3.75, ks[-1] + 0.55 * k_pad)
        else:
            ann_xytext = (3.75, ks[-1] - 0.52 * k_pad)
        ax_p.annotate(
            f"Free: K={ks[-1]}\nθ10={th10s[-1]:.1f}°",
            xy=(5, ks[-1]),
            xytext=ann_xytext,
            fontsize=6.8,
            fontweight="bold",
            color=BLUE,
            ha="center",
            va="center",
            arrowprops=dict(arrowstyle="->", color=BLUE, lw=0.85),
            bbox=dict(boxstyle="round,pad=0.16", facecolor="#eff6ff", edgecolor=BLUE, lw=0.65),
            zorder=9,
        )

        ax_pr = ax_p.twinx()
        ax_pr.spines["top"].set_visible(False)
        x_scale = 1000.0 if max(x2ds) >= 10000 else 1.0
        x_plot = [v / x_scale for v in x2ds]
        ax_pr.plot(xs_t, x_plot, color=AMBER, ls="--", lw=1.75, marker="s", ms=4.2, zorder=4)
        x_lo, x_hi = min(x_plot), max(x_plot)
        x_pad = max(0.5 if x_scale > 1 else 200.0, 0.22 * (x_hi - x_lo + 1))
        ax_pr.set_ylim(max(0.0, x_lo - x_pad * 0.6), x_hi + x_pad * 0.9)
        ax_pr.tick_params(axis="y", labelsize=7.3, colors=AMBER)
        ax_pr.set_ylabel("$X_{\\mathrm{2D}}$ (×10³)" if x_scale > 1 else "$X_{\\mathrm{2D}}$", fontsize=7.9, fontweight="bold", color=AMBER)

    fig.text(
        0.5,
        0.008,
        "Phase 3A Highlights (263/263 verified, git_dirty=false): Free-2.5D beats Blind-2D in K on 7/8 datasets (-14 to -94 layers on dense graphs); TPAMI '13-'20 ablation confirms all 6 components (Full K=30 vs w/o Starrize 49, Mask 45, Precond 36, Hinge 35).",
        ha="center",
        va="bottom",
        fontsize=7.9,
        color=MUTED,
        style="italic",
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180, facecolor="#ffffff")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Render 5 refreshed clean visual comparison PNG figures for visnotes_goldilocks_bench_01."
    )
    parser.add_argument(
        "--exp-dir",
        type=Path,
        default=ROOT / "results" / "experiments" / "visnotes_goldilocks_bench_01",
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
        choices=("fig1", "fig2", "fig3", "fig4", "fig5"),
        default=None,
        help="Optional subset of figures to render.",
    )
    args = parser.parse_args()

    setup_rcparams()
    exp_dir = args.exp_dir.resolve()
    out_dir = (exp_dir / "figures") if args.out_dir is None else args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    selected = set(args.only) if args.only else {"fig1", "fig2", "fig3", "fig4", "fig5"}

    f1 = out_dir / "topdown_goldilocks_core4.png"
    f2 = out_dir / "topdown_goldilocks_extra4.png"
    f3 = out_dir / "comparison_25d_clean_regimes.png"
    f4 = out_dir / "comparison_25d_scale1k_zslice.png"
    f5 = out_dir / "ablation_pareto_and_all8_metrics.png"

    if "fig1" in selected:
        render_fig1_topdown_core4(exp_dir, f1)
        print(f"[1/5] Generated {f1}")
    if "fig2" in selected:
        render_fig2_topdown_extra4(exp_dir, f2)
        print(f"[2/5] Generated {f2}")
    if "fig3" in selected:
        render_fig3_25d_clean_regimes(exp_dir, f3)
        print(f"[3/5] Generated {f3}")
    if "fig4" in selected:
        render_fig4_scale1k_zslice(exp_dir, f4)
        print(f"[4/5] Generated {f4}")
    if "fig5" in selected:
        render_fig5_all8_ablation_pareto(exp_dir, f5)
        print(f"[5/5] Generated {f5}")


if __name__ == "__main__":
    main()
