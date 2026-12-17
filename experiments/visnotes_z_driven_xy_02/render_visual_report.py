#!/usr/bin/env python3
"""Fixed-Step WYSIWYG Visual Comparison Renderer for visnotes_z_driven_xy_02.

Generates 4 publication-grade PNG figures strictly from saved Phase 2 / Phase 3A
data (`results/experiments/visnotes_z_driven_xy_02/`), adhering to all WYSIWYG
visual readability principles:
  - Dataset-fixed vertical step delta_vis = canonical_z_step(K_ref) across ALL
    methods and tau values (zero K-confounding, 100% eval-to-render parity).
  - Controlled layer-coded soft multi-color (`layer_multi`, identical to
    viewer_visnotes.js LAYER_MULTI_STOPS) with high-contrast dark outlines and
    zero full-polygon red flooding.
  - Vertical Z-height rails showing true physical stack compression, thinned
    layer reference frames, vertical shared-vertex pillars, piercing warning
    rings, and bounded XY displacement ghost vectors (`initial_nodes` -> `nodes`).

Outputs under `results/experiments/visnotes_z_driven_xy_02/figures/`:
  1. overview_tvcg_4stage.png
  2. overview_highlayer_compression_zslice.png
  3. overview_all6_gallery.png
  4. pareto_and_xy_ablation.png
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
from matplotlib.patches import FancyBboxPatch, Patch, Polygon as MplPolygon
import matplotlib.pyplot as plt
import numpy as np
from shapely.geometry import Point, Polygon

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

LAYER_MULTI_CMAP = LinearSegmentedColormap.from_list(
    "layer_soft_multi",
    ["#0d9488", "#0284c7", "#2563eb", "#6366f1", "#a855f7", "#d97706"],
)

RAW_INPUT_PATHS: dict[str, Path] = {
    "dblp_tpami": ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami.json",
    "dblp_tor_2020": ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tor_2020.json",
    "dblp_tvcg": ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tvcg.json",
    "marseille_fixed": ROOT / "experiments" / "visnotes_revision_01" / "data" / "marseille_fixed.json",
    "dblp_thms_2023": ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_thms_2023.json",
    "dblp_tpami_2020": ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami_2020.json",
    "vispubdata_2010_2021_lcc": ROOT / "experiments" / "visnotes_scale_1k_bench_01" / "data" / "vispubdata_2010_2021_lcc.json",
    "dblp_tvcg_2013_2020": ROOT / "experiments" / "visnotes_scale_1k_bench_01" / "data" / "dblp_tvcg_2013_2020.json",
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
    framing: str = "full",
    crop_box_xy: tuple[float, float, float, float] | None = None,
    z_slice: tuple[int, int] | None = None,
    include_z_rail: bool = True,
) -> tuple[tuple[float, float], tuple[float, float]]:
    center, span = ref_norm_params(ref_data)
    pts_all: list[np.ndarray] = []
    ref_xy = (np.asarray([(float(n["x"]), float(n["y"])) for n in ref_data["nodes"]], dtype=np.float64) - center) / span
    if crop_box_xy is not None:
        x0, y0, x1, y1 = crop_box_xy
    elif framing == "core":
        x0, x1 = np.percentile(ref_xy[:, 0], [5, 95])
        y0, y1 = np.percentile(ref_xy[:, 1], [5, 95])
    else:
        x0, x1 = float(ref_xy[:, 0].min()), float(ref_xy[:, 0].max())
        y0, y1 = float(ref_xy[:, 1].min()), float(ref_xy[:, 1].max())
    pad_x = max(0.025, 0.04 * (x1 - x0))
    pad_y = max(0.025, 0.04 * (y1 - y0))
    rect_n = np.array(
        [[x0 - pad_x, y0 - pad_y], [x1 + pad_x, y0 - pad_y], [x1 + pad_x, y1 + pad_y], [x0 - pad_x, y1 + pad_y]],
        dtype=np.float64,
    )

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
    rail_pad = 0.22 * dx if (include_z_rail and max_h > 0.0) else 0.04 * dx
    return (xmin - 0.04 * dx, xmax + rail_pad), (ymin - 0.04 * dy, ymax + 0.06 * dy)


def render_wysiwyg_panel(
    ax: plt.Axes,
    data: dict[str, Any],
    *,
    ref_data: dict[str, Any],
    delta_vis: float,
    planar_2d: bool = False,
    z_slice: tuple[int, int] | None = None,
    framing: str = "full",
    crop_box_xy: tuple[float, float, float, float] | None = None,
    highlight_box_xy: tuple[float, float, float, float] | None = None,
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
    nodes = data["nodes"]
    edges = data["hyperedges"]
    node_idx = {n["id"]: i for i, n in enumerate(nodes)}
    xy_raw = np.asarray([(float(n["x"]), float(n["y"])) for n in nodes], dtype=np.float64)
    xy_norm = (xy_raw - center) / span

    ref_xy_raw = np.asarray([(float(n["x"]), float(n["y"])) for n in ref_data["nodes"]], dtype=np.float64)
    ref_xy_norm = (ref_xy_raw - center) / span

    if planar_2d:
        layers = np.zeros(len(edges), dtype=np.int64)
        heights = np.zeros(1, dtype=np.float64)
        k_count = 1
    else:
        layers = extract_layers(data)
        heights = get_layer_heights(data, layers)
        k_count = max(1, len(heights))

    # Determine baseplate XY rectangle from reference coordinates
    if crop_box_xy is not None:
        x0, y0, x1, y1 = crop_box_xy
    elif framing == "core":
        x0, x1 = np.percentile(ref_xy_norm[:, 0], [5, 95])
        y0, y1 = np.percentile(ref_xy_norm[:, 1], [5, 95])
    else:
        x0, x1 = float(ref_xy_norm[:, 0].min()), float(ref_xy_norm[:, 0].max())
        y0, y1 = float(ref_xy_norm[:, 1].min()), float(ref_xy_norm[:, 1].max())
    pad_x = max(0.025, 0.04 * (x1 - x0))
    pad_y = max(0.025, 0.04 * (y1 - y0))
    rx0, rx1, ry0, ry1 = x0 - pad_x, x1 + pad_x, y0 - pad_y, y1 + pad_y
    rect_n = np.array([[rx0, ry0], [rx1, ry0], [rx1, ry1], [rx0, ry1]], dtype=np.float64)
    base_proj = project_pts(rect_n, 0.0, delta_vis)

    ax.add_patch(
        MplPolygon(
            base_proj,
            closed=True,
            facecolor=PLINTH_FILL,
            edgecolor=PLINTH_EDGE,
            linewidth=0.75,
            zorder=1.0,
        )
    )
    # Subtle baseplate grid
    grid_segs = []
    for t in (0.25, 0.5, 0.75):
        gx = rx0 + t * (rx1 - rx0)
        gy = ry0 + t * (ry1 - ry0)
        grid_segs.append(project_pts(np.array([[gx, ry0], [gx, ry1]]), 0.0, delta_vis))
        grid_segs.append(project_pts(np.array([[rx0, gy], [rx1, gy]]), 0.0, delta_vis))
    ax.add_collection(LineCollection(grid_segs, colors=LIGHT_GRID, linewidths=0.45, zorder=1.1))

    # Thinned horizontal reference frames & back corner posts
    if not planar_2d and k_count >= 2:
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
                lw=0.85 if is_slice else 0.5,
                ls="--" if is_slice else ":",
                zorder=1.4,
            )

    # Extract polygon rings & filter by crop_box_xy (or core framing clip)
    face_records: list[tuple[int, int, np.ndarray, np.ndarray]] = []
    for e_idx, edge in enumerate(edges):
        raw_ids = [node_idx[nid] for nid in edge.get("nodes", ()) if nid in node_idx]
        ring = [nid for nid, _ in groupby(raw_ids)]
        if ring and ring[-1] == ring[0]:
            ring.pop()
        if len(ring) < 3 or len(set(ring)) < 3:
            continue
        pts_n = xy_norm[ring]
        if crop_box_xy is not None:
            bx0, by0, bx1, by1 = crop_box_xy
            cx, cy = float(pts_n[:, 0].mean()), float(pts_n[:, 1].mean())
            if not (bx0 <= cx <= bx1 and by0 <= cy <= by1):
                continue
        lv = int(layers[e_idx])
        h_val = float(heights[lv]) if lv < len(heights) else float(lv)
        proj = project_pts(pts_n, h_val, delta_vis)
        face_records.append((e_idx, lv, pts_n, proj))

    # Strict back-to-front painter's order (layer ascending, screen-y descending)
    face_records.sort(key=lambda r: (r[1], -float(r[3][:, 1].mean()), r[0]))

    ghost_verts: list[np.ndarray] = []
    active_verts: list[np.ndarray] = []
    active_fc: list[tuple[float, float, float, float]] = []
    active_ec: list[tuple[float, float, float, float]] = []

    dense = len(face_records) > 260 and z_slice is None and crop_box_xy is None
    if planar_2d:
        fill_alpha = 0.14 if dense else 0.22
        edge_alpha = 0.65 if dense else 0.80
        edge_lw = 0.45 if dense else 0.75
    else:
        fill_alpha = 0.16 if dense else (0.28 if z_slice is not None else 0.25)
        edge_alpha = 0.68 if dense else 0.92
        edge_lw = 0.55 if dense else (1.05 if (z_slice is not None or crop_box_xy is not None) else 0.82)

    for _, lv, _, proj in face_records:
        if z_slice is not None and not (z_slice[0] <= lv <= z_slice[1]):
            ghost_verts.append(proj)
        else:
            if planar_2d:
                fc = to_rgba("#2563eb", fill_alpha)
                ec = to_rgba("#1e3a8a", edge_alpha)
            else:
                fc, ec = layer_multi_rgba(lv, k_count, fill_alpha=fill_alpha, edge_alpha=edge_alpha, z_slice=z_slice)
            active_verts.append(proj)
            active_fc.append(fc)
            active_ec.append(ec)

    if ghost_verts:
        ax.add_collection(
            PolyCollection(
                ghost_verts,
                facecolors=[to_rgba("#94a3b8", 0.032)],
                edgecolors=[to_rgba("#94a3b8", 0.14)],
                linewidths=0.35,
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

    # Vertical shared-vertex pillars & piercing warning rings
    if (show_pillars or show_piercings) and not planar_2d and k_count >= 2:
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
            if crop_box_xy is not None:
                bx0, by0, bx1, by1 = crop_box_xy
                if not (bx0 <= pt_n[0] <= bx1 and by0 <= pt_n[1] <= by1):
                    continue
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
            p_alpha = 0.20 if dense else (0.55 if (z_slice is not None or crop_box_xy is not None) else 0.32)
            p_lw = 0.42 if dense else (0.85 if (z_slice is not None or crop_box_xy is not None) else 0.58)
            ax.add_collection(
                LineCollection(pillar_segs, colors=to_rgba(CRIMSON, p_alpha), linewidths=p_lw, zorder=5.0)
            )
        if active_node_pts and not dense:
            pts_arr = np.asarray(active_node_pts, dtype=np.float64)
            ax.scatter(
                pts_arr[:, 0],
                pts_arr[:, 1],
                s=5.5 if (z_slice is not None or crop_box_xy is not None) else 3.2,
                c="#1e293b",
                alpha=0.65,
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
                if crop_box_xy is not None:
                    bx0, by0, bx1, by1 = crop_box_xy
                    if not (bx0 <= pt_n[0] <= bx1 and by0 <= pt_n[1] <= by1):
                        continue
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
                    s=24.0 if len(ring_pts) <= 25 else 14.0,
                    facecolors="none",
                    edgecolors=PIERCE_COLOR,
                    linewidths=1.15 if len(ring_pts) <= 25 else 0.85,
                    alpha=0.90 if len(ring_pts) <= 25 else 0.72,
                    zorder=6.5,
                )

    # Bounded XY displacement ghost vectors on z=0 plinth (delicate, non-occluding)
    if show_disp_ghosts:
        init_raw = extract_initial_xy_array(data, ref_data)
        if init_raw is not None:
            init_norm = (init_raw - center) / span
            ghost_segs: list[np.ndarray] = []
            for i in range(len(nodes)):
                r_norm = init_norm[i]
                c_norm = xy_norm[i]
                if float(np.hypot(c_norm[0] - r_norm[0], c_norm[1] - r_norm[1])) < 1e-4:
                    continue
                if crop_box_xy is not None:
                    bx0, by0, bx1, by1 = crop_box_xy
                    if not (bx0 <= c_norm[0] <= bx1 and by0 <= c_norm[1] <= by1):
                        continue
                p0 = project_pts(r_norm[None, :], 0.0, delta_vis)[0]
                p1 = project_pts(c_norm[None, :], 0.0, delta_vis)[0]
                ghost_segs.append(np.vstack([p0, p1]))
            if ghost_segs:
                is_zoom = crop_box_xy is not None
                ax.add_collection(
                    LineCollection(
                        ghost_segs,
                        colors=to_rgba(GHOST_VEC_COLOR, 0.78 if is_zoom else 0.58),
                        linewidths=1.05 if is_zoom else 0.65,
                        zorder=2.4 if not is_zoom else 7.2,
                    )
                )
                starts = np.asarray([s[0] for s in ghost_segs])
                ends = np.asarray([s[1] for s in ghost_segs])
                sz = 4.5 if is_zoom else 1.6
                ax.scatter(starts[:, 0], starts[:, 1], s=sz * 0.7, c="#94a3b8", alpha=0.65, linewidths=0, zorder=2.5 if not is_zoom else 7.3)
                ax.scatter(ends[:, 0], ends[:, 1], s=sz, c=GHOST_VEC_COLOR, alpha=0.75 if is_zoom else 0.55, linewidths=0, zorder=2.6 if not is_zoom else 7.5)

    # Highlight zoom window on overview panels
    if highlight_box_xy is not None:
        hx0, hy0, hx1, hy1 = highlight_box_xy
        h_corners = np.array([[hx0, hy0], [hx1, hy0], [hx1, hy1], [hx0, hy1]], dtype=np.float64)
        hb_proj = project_pts(h_corners, 0.0, delta_vis)
        ax.add_patch(
            MplPolygon(hb_proj, closed=True, facecolor="none", edgecolor=AMBER, lw=1.35, ls="--", zorder=8.2)
        )
        if not planar_2d and k_count >= 2:
            ht_proj = project_pts(h_corners, float(heights[-1]), delta_vis)
            ax.add_patch(
                MplPolygon(ht_proj, closed=True, facecolor="none", edgecolor=AMBER, lw=1.05, ls="--", alpha=0.8, zorder=8.2)
            )

    # Right-side vertical WYSIWYG Z-height rail
    if show_z_rail and not planar_2d and k_count >= 2:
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
                lw=0.95 if is_end else (0.55 if k_count > 20 else 0.75),
                zorder=6.1,
            )
        if z_slice is not None:
            ylo_s = y0_rail + float(heights[min(z_slice[0], k_count - 1)]) * z_step
            yhi_s = y0_rail + float(heights[min(z_slice[1], k_count - 1)]) * z_step
            ax.plot([rail_x, rail_x], [ylo_s, yhi_s], color=AMBER, lw=2.3, zorder=6.2)
        ax.text(rail_x + tick_w * 1.4, y0_rail, "L0", fontsize=6.4, color=MUTED, va="center", ha="left", zorder=6.5)
        ax.text(
            rail_x + tick_w * 1.4,
            y1_rail,
            f"L{k_count - 1}\n(K={k_count})",
            fontsize=6.4,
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
        xl, yl = compute_shared_limits([data], ref_data, delta_vis, framing=framing, crop_box_xy=crop_box_xy, z_slice=z_slice, include_z_rail=show_z_rail)
        ax.set_xlim(xl)
        ax.set_ylim(yl)

    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor(accent_color)
        sp.set_linewidth(0.85)
    if title:
        ax.set_title(title, fontsize=9.1, fontweight="bold", color=title_color, pad=5)
    if subtitle:
        ax.text(
            0.5,
            -0.025,
            subtitle,
            transform=ax.transAxes,
            ha="center",
            va="top",
            fontsize=7.4,
            color=INK,
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#f8fafc", edgecolor=accent_color, linewidth=0.8),
            zorder=10,
        )
    return ax.get_xlim(), ax.get_ylim()


def find_tvcg_zoom_box(zxy_layout: dict[str, Any], ref_data: dict[str, Any]) -> tuple[float, float, float, float]:
    """Select the densest active displacement window in DBLP-TVCG for local zoom."""
    center, span = ref_norm_params(ref_data)
    init_raw = extract_initial_xy_array(zxy_layout, ref_data)
    curr_raw = np.asarray([(float(n["x"]), float(n["y"])) for n in zxy_layout["nodes"]], dtype=np.float64)
    xy = (curr_raw - center) / span
    if init_raw is not None:
        init_n = (init_raw - center) / span
        disps = np.hypot(xy[:, 0] - init_n[:, 0], xy[:, 1] - init_n[:, 1])
        moved = np.flatnonzero(disps > 1e-4)
        if len(moved) >= 10:
            # Weighted center of moved vertices
            w = disps[moved]
            cx = float(np.average(xy[moved, 0], weights=w))
            cy = float(np.average(xy[moved, 1], weights=w))
            return (cx - 0.17, cy - 0.17, cx + 0.17, cy + 0.17)
    return (-0.18, -0.18, 0.18, 0.18)


# ==============================================================================
# Figure 1: DBLP-TVCG 4-stage overview + local zoom & displacement ghosts
# ==============================================================================
def render_fig1_tvcg_4stage(exp_dir: Path, out_path: Path) -> None:
    ds_key = "dblp_tvcg"
    raw = load_json(RAW_INPUT_PATHS[ds_key])
    cdir = exp_dir / "cases" / ds_key
    leg_lay = load_json(cdir / "legacy_4dir" / "seed-0" / "layout.json")
    leg_met = load_json(cdir / "legacy_4dir" / "seed-0" / "metrics.json")
    fix_lay = load_json(cdir / "proposed_fixed_xy" / "seed-0" / "layout.json")
    fix_met = load_json(cdir / "proposed_fixed_xy" / "seed-0" / "metrics.json")
    zxy_lay = load_json(cdir / "proposed_z_bounded_xy" / "seed-0" / "layout.json")
    zxy_met = load_json(cdir / "proposed_z_bounded_xy" / "seed-0" / "metrics.json")

    # Load 5-seed median summary for panel (h)
    ds_summary: dict[str, dict[str, Any]] = {}
    with (exp_dir / "dataset_summary.csv").open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            if row["dataset"] == ds_key:
                ds_summary[row["method"]] = row

    delta_vis = float(fix_met["delta_vis"])
    zoom_box = find_tvcg_zoom_box(zxy_lay, raw)
    xlim_f, ylim_f = compute_shared_limits([leg_lay, fix_lay, zxy_lay], raw, delta_vis, include_z_rail=True)
    xlim_z, ylim_z = compute_shared_limits([leg_lay, fix_lay, zxy_lay], raw, delta_vis, crop_box_xy=zoom_box, include_z_rail=True)

    fig = plt.figure(figsize=(17.2, 10.6), dpi=190, facecolor="#ffffff")
    gs = gridspec.GridSpec(
        2,
        4,
        figure=fig,
        height_ratios=[1.05, 1.0],
        hspace=0.30,
        wspace=0.10,
        left=0.02,
        right=0.985,
        top=0.845,
        bottom=0.085,
    )

    fig.suptitle(
        f"DBLP-TVCG (2015–2017): 4-Stage Fixed-Step WYSIWYG Comparison & Bounded XY Displacement Ghosts (δ_vis={delta_vis:.4f}, el=35°, az=45°)",
        fontsize=12.4,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.972,
    )
    fig.text(
        0.5,
        0.937,
        "Layer-coded soft multi-color (Teal→Blue→Indigo→Amber) + high-contrast outlines (zero full-red flooding). Top: Full stack (seed-0). Bottom: Local active zoom + 5-seed median metrics.",
        ha="center",
        va="center",
        fontsize=9.1,
        color=MUTED,
    )

    legend_handles = [
        Patch(facecolor=LAYER_MULTI_CMAP(0.05), edgecolor="#064e3b", alpha=0.55, label="Lower layers (Teal)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.45), edgecolor="#1e3a8a", alpha=0.55, label="Middle layers (Blue/Indigo)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.95), edgecolor="#78350f", alpha=0.55, label="Upper layers (Amber)"),
        Line2D([0], [0], color=CRIMSON, lw=1.4, label="Shared-vertex vertical pillar"),
        Line2D([0], [0], marker="o", ms=6, mfc="none", mec=PIERCE_COLOR, ls="none", mew=1.3, label="Non-member piercing ring"),
        Line2D([0], [0], color=GHOST_VEC_COLOR, lw=1.4, marker="o", ms=3.5, label="Bounded XY displacement ghost"),
        Line2D([0], [0], color=AMBER, lw=1.3, ls="--", label="Local zoom window"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.908),
        ncol=4,
        frameon=False,
        fontsize=8.1,
        columnspacing=1.3,
        handlelength=1.7,
    )

    ax00 = fig.add_subplot(gs[0, 0])
    ax01 = fig.add_subplot(gs[0, 1])
    ax02 = fig.add_subplot(gs[0, 2])
    ax03 = fig.add_subplot(gs[0, 3])
    ax10 = fig.add_subplot(gs[1, 0])
    ax11 = fig.add_subplot(gs[1, 1])
    ax12 = fig.add_subplot(gs[1, 2])
    ax13 = fig.add_subplot(gs[1, 3])

    render_wysiwyg_panel(
        ax00, raw, ref_data=raw, delta_vis=delta_vis, planar_2d=True,
        highlight_box_xy=zoom_box, show_pillars=False, show_piercings=False, show_z_rail=False,
        fixed_xlim=xlim_f, fixed_ylim=ylim_f,
        title="(a) 2D Planar Input (z = 0)",
        subtitle="|F| = 361 · |C| = 973 (|C_W0| = 634, 65.2%)\nFlat planar clutter (K = 1)",
        accent_color=SLATE,
    )
    render_wysiwyg_panel(
        ax01, leg_lay, ref_data=raw, delta_vis=delta_vis,
        highlight_box_xy=zoom_box, fixed_xlim=xlim_f, fixed_ylim=ylim_f,
        title="(b) Legacy-4Dir (τ=0, Uniform Z)",
        subtitle=(
            f"K = {leg_met['used_layers']} · MVAR = {leg_met['mvar']:.3f} · CVR80 = {leg_met['cvr80']:.3f}\n"
            f"SOP50 = {leg_met['sop50']} · P(z) = {leg_met['penetrations']} · B = {leg_met['b_phys']:.1f}"
        ),
        accent_color=CRIMSON,
    )
    render_wysiwyg_panel(
        ax02, fix_lay, ref_data=raw, delta_vis=delta_vis,
        highlight_box_xy=zoom_box, fixed_xlim=xlim_f, fixed_ylim=ylim_f,
        title="(c) Proposed-FixedXY (τ=0, Adaptive Z)",
        subtitle=(
            f"K = {fix_met['used_layers']} · MVAR = {fix_met['mvar']:.3f} · CVR80 = {fix_met['cvr80']:.3f}\n"
            f"SOP50 = {fix_met['sop50']} · P(z) = {fix_met['penetrations']} · B = {fix_met['b_phys']:.1f}"
        ),
        accent_color=TEAL,
    )
    render_wysiwyg_panel(
        ax03, zxy_lay, ref_data=raw, delta_vis=delta_vis,
        highlight_box_xy=zoom_box, show_disp_ghosts=True, fixed_xlim=xlim_f, fixed_ylim=ylim_f,
        title=f"(d) Proposed-ZBoundedXY (τ*=0.06, eff {zxy_met['active_source_tau']:.2f})",
        title_color=BLUE,
        subtitle=(
            f"K = {zxy_met['used_layers']} (-1) · ω = {zxy_met['omega']} · MVAR = {zxy_met['mvar']:.3f} · P(z) = {zxy_met['penetrations']} (-4)\n"
            f"max|Δp| = {zxy_met['max_disp']:.4f} · k-NN = {zxy_met['knn_pres']:.3f} (same δ_vis)"
        ),
        accent_color=BLUE,
    )

    render_wysiwyg_panel(
        ax10, leg_lay, ref_data=raw, delta_vis=delta_vis,
        crop_box_xy=zoom_box, fixed_xlim=xlim_z, fixed_ylim=ylim_z,
        title="(e) Local Zoom: Legacy-4Dir",
        subtitle="Dense stack with crimson pillars & orange piercings",
        accent_color=CRIMSON,
    )
    render_wysiwyg_panel(
        ax11, fix_lay, ref_data=raw, delta_vis=delta_vis,
        crop_box_xy=zoom_box, fixed_xlim=xlim_z, fixed_ylim=ylim_z,
        title="(f) Local Zoom: Proposed-FixedXY (τ=0)",
        subtitle="Canopy-Free + Adaptive Z under frozen XY",
        accent_color=TEAL,
    )
    render_wysiwyg_panel(
        ax12, zxy_lay, ref_data=raw, delta_vis=delta_vis,
        crop_box_xy=zoom_box, show_disp_ghosts=True, fixed_xlim=xlim_z, fixed_ylim=ylim_z,
        title="(g) Local Zoom: Z-BoundedXY + Disp. Ghosts",
        title_color=BLUE,
        subtitle=f"Layer count 10→9 & P(z) 17→13 via ≤1.30% XY shift (RMS {zxy_met['rms_disp']:.4f})",
        accent_color=BLUE,
    )

    # Panel (h): 5-seed median comparison bar chart (DBLP-TVCG)
    metrics_labels = ["K / K_ref\n(↓ better)", "P(z) / 20\n(↓ better)", "MVAR\n(↑ better)", "CVR80\n(↑ better)", "MVAR_w5\n(↑ better)"]
    methods_plot = [
        ("legacy_4dir", "Legacy-4Dir", SLATE),
        ("proposed_fixed_xy", "FixedXY (τ=0)", TEAL),
        ("blind_xy_sep", "Blind-XY-Sep", AMBER),
        ("proposed_z_bounded_xy", "Z-BoundedXY (τ*)", BLUE),
    ]
    x = np.arange(len(metrics_labels))
    w = 0.19
    ax13.grid(True, axis="y", color=LIGHT_GRID, ls="--", lw=0.6, zorder=0)
    ax13.spines["top"].set_visible(False)
    ax13.spines["right"].set_visible(False)
    for mi, (mkey, mlbl, mcol) in enumerate(methods_plot):
        r = ds_summary[mkey]
        vals = [
            float(r["k_med"]) / 10.0,
            float(r["penetrations_med"]) / 20.0,
            float(r["mvar_med"]),
            float(r["cvr80_med"]),
            float(r["mvar_w5_med"]),
        ]
        offs = x + (mi - 1.5) * w
        bars = ax13.bar(offs, vals, width=w * 0.92, color=mcol, alpha=0.88, label=mlbl, zorder=3)
        if mkey == "proposed_z_bounded_xy":
            raw_lbls = [
                f"{int(round(float(r['k_med'])))}",
                f"{int(round(float(r['penetrations_med'])))}",
                f"{float(r['mvar_med']):.3f}",
                f"{float(r['cvr80_med']):.2f}",
                f"{float(r['mvar_w5_med']):.2f}",
            ]
            for b_obj, txt in zip(bars, raw_lbls):
                ax13.text(
                    b_obj.get_x() + b_obj.get_width() / 2.0,
                    b_obj.get_height() + 0.02,
                    txt,
                    ha="center",
                    va="bottom",
                    fontsize=6.6,
                    fontweight="bold",
                    color=BLUE,
                )
    ax13.set_xticks(x)
    ax13.set_xticklabels(metrics_labels, fontsize=7.2)
    ax13.set_ylim(0.0, 1.18)
    ax13.tick_params(axis="y", labelsize=7.5)
    ax13.set_title("(h) DBLP-TVCG 5-Seed Median Comparison", fontsize=9.1, fontweight="bold", color=TITLE_BLACK, pad=5)
    ax13.legend(loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False, fontsize=6.8, columnspacing=0.9)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=190, facecolor="#ffffff")
    plt.close(fig)


# ==============================================================================
# Figure 2: High-Layer Fixed-Step Compression + 5-Layer Z-Slice Comparison
# ==============================================================================
def render_fig2_highlayer_compression_zslice(exp_dir: Path, out_path: Path) -> None:
    row_specs = [
        (
            "marseille_fixed",
            "(a) Marseilles '13",
            "pareto_proposed_tau100",  # Shows K: 34 -> 29 (-5 layers) monotonic extension (note tau*=0.06 achieves K=31)
            "Z-BoundedXY (τ=0.10 Pareto; τ*=0.06: K=31)",
            "Regime I: Ultra-Dense (W0=83.9%)",
        ),
        (
            "dblp_tpami_2020",
            "(b) DBLP-TPAMI '13–'20",
            "proposed_z_bounded_xy",
            "Z-BoundedXY (τ*=0.06)",
            "Regime I: Large-Dense (W0=94.0%)",
        ),
        (
            "vispubdata_2010_2021_lcc",
            "(c) Vispubdata '10–'21 LCC",
            "proposed_z_bounded_xy",
            "Z-BoundedXY (τ*=0.06)",
            "Regime I: Scale-1k (W0=74.7%)",
        ),
        (
            "dblp_tvcg_2013_2020",
            "(d) DBLP-TVCG '13–'20 Primal",
            "proposed_z_bounded_xy",
            "Z-BoundedXY (τ*=0.06, Guard-Preserved)",
            "Regime II: Quasi-Rigid (seed-0)",
        ),
    ]

    fig = plt.figure(figsize=(17.2, 17.4), dpi=180, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        4,
        1,
        figure=fig,
        hspace=0.39,
        left=0.02,
        right=0.985,
        top=0.862,
        bottom=0.032,
    )

    fig.suptitle(
        "High-Layer Benchmarks (K = 29–46): Fixed-Step Layer Compression & Densest 5-Layer Z-Slice Inspection (seed-0, WYSIWYG)",
        fontsize=12.8,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.978,
    )
    fig.text(
        0.5,
        0.952,
        "Columns 1–2 share exact fixed δ_vis(K_ref) and identical axis bounds (shorter stack = true layer compression). Columns 3–4 isolate the densest 5-layer Z-slice (outer layers faint ghost, active band renormalized).",
        ha="center",
        va="center",
        fontsize=9.0,
        color=MUTED,
    )

    legend_handles = [
        Patch(facecolor=LAYER_MULTI_CMAP(0.05), edgecolor="#064e3b", alpha=0.55, label="Slice / stack bottom (Teal)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.45), edgecolor="#1e3a8a", alpha=0.55, label="Slice / stack middle (Blue/Indigo)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.95), edgecolor="#78350f", alpha=0.55, label="Slice / stack top (Amber)"),
        Patch(facecolor="#94a3b8", edgecolor="#94a3b8", alpha=0.18, label="Outside Z-slice (faint ghost)"),
        Line2D([0], [0], color=CRIMSON, lw=1.3, label="Vertical pillar"),
        Line2D([0], [0], color=GHOST_VEC_COLOR, lw=1.3, marker="o", ms=3.5, label="Bounded XY displacement ghost"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.929),
        ncol=6,
        frameon=False,
        fontsize=8.2,
        columnspacing=1.2,
    )

    for r_idx, (ds_key, ds_lbl, z_method_dir, z_label, regime_tag) in enumerate(row_specs):
        raw = load_json(RAW_INPUT_PATHS[ds_key])
        cdir = exp_dir / "cases" / ds_key
        fix_lay = load_json(cdir / "proposed_fixed_xy" / "seed-0" / "layout.json")
        fix_met = load_json(cdir / "proposed_fixed_xy" / "seed-0" / "metrics.json")
        zxy_lay = load_json(cdir / z_method_dir / "seed-0" / "layout.json")
        zxy_met = load_json(cdir / z_method_dir / "seed-0" / "metrics.json")

        delta_vis = float(fix_met["delta_vis"])
        zsw_fix = evaluate_z_slice_window_visibility(
            fix_lay, layer_heights=fix_lay.get("layer_heights"), z_step_ratio=delta_vis, window_size=5
        )
        zsw_zxy = evaluate_z_slice_window_visibility(
            zxy_lay, layer_heights=zxy_lay.get("layer_heights"), z_step_ratio=delta_vis, window_size=5
        )
        band_fix = (int(zsw_fix["densest_window_start"]), int(zsw_fix["densest_window_end"]))
        band_zxy = (int(zsw_zxy["densest_window_start"]), int(zsw_zxy["densest_window_end"]))

        xlim_full, ylim_full = compute_shared_limits([fix_lay, zxy_lay], raw, delta_vis, include_z_rail=True)
        # Share full vertical bounds on Z-slice too so the amber band position along the rail is directly comparable!
        xlim_sl, ylim_sl = xlim_full, ylim_full

        inner = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=outer[r_idx], wspace=0.07)
        ax0 = fig.add_subplot(inner[0, 0])
        ax1 = fig.add_subplot(inner[0, 1])
        ax2 = fig.add_subplot(inner[0, 2])
        ax3 = fig.add_subplot(inner[0, 3])

        render_wysiwyg_panel(
            ax0, fix_lay, ref_data=raw, delta_vis=delta_vis,
            fixed_xlim=xlim_full, fixed_ylim=ylim_full, show_piercings=False,
            title=f"FixedXY Full (K={fix_met['used_layers']})",
            subtitle=f"MVAR {fix_met['mvar']:.4f} · CVR80 {fix_met['cvr80']:.3f} · P {fix_met['penetrations']} · B {fix_met['b_phys']:.0f}",
            accent_color=SLATE,
        )
        dk = int(zxy_met["used_layers"]) - int(fix_met["used_layers"])
        dp = int(zxy_met["penetrations"]) - int(fix_met["penetrations"])
        render_wysiwyg_panel(
            ax1, zxy_lay, ref_data=raw, delta_vis=delta_vis,
            fixed_xlim=xlim_full, fixed_ylim=ylim_full, show_piercings=False, show_disp_ghosts=True,
            title=f"{z_label} (K={zxy_met['used_layers']}, {dk:+d})",
            title_color=BLUE if dk < 0 else MUTED,
            subtitle=(
                f"MVAR {zxy_met['mvar']:.4f} ({zxy_met['mvar'] - fix_met['mvar']:+.4f}) · P {zxy_met['penetrations']} ({dp:+d}) · max|Δp| {zxy_met['max_disp']:.3f}"
            ),
            accent_color=BLUE if dk < 0 else SLATE,
        )
        # Suppress piercing-ring clutter on ultra-high-piercing slices (P > 50) so polygons remain sharp
        show_slice_pierce = (int(fix_met["penetrations"]) <= 50)
        render_wysiwyg_panel(
            ax2, fix_lay, ref_data=raw, delta_vis=delta_vis,
            z_slice=band_fix, show_piercings=show_slice_pierce, fixed_xlim=xlim_sl, fixed_ylim=ylim_sl,
            title=f"FixedXY 5-Layer Z-Slice (L{band_fix[0]}–L{band_fix[1]})",
            subtitle=f"MVAR_w5 = {fix_met['mvar_w5']:.4f} · CVR80_w5 = {fix_met['cvr80_w5']:.3f}",
            accent_color=TEAL,
        )
        dmw5 = zxy_met["mvar_w5"] - fix_met["mvar_w5"]
        render_wysiwyg_panel(
            ax3, zxy_lay, ref_data=raw, delta_vis=delta_vis,
            z_slice=band_zxy, show_piercings=show_slice_pierce, show_disp_ghosts=True, fixed_xlim=xlim_sl, fixed_ylim=ylim_sl,
            title=f"Z-BoundedXY 5-Layer Z-Slice (L{band_zxy[0]}–L{band_zxy[1]})",
            title_color=BLUE if dk < 0 else MUTED,
            subtitle=f"MVAR_w5 = {zxy_met['mvar_w5']:.4f} ({dmw5:+.4f}) · CVR80_w5 = {zxy_met['cvr80_w5']:.3f} · k-NN {zxy_met['knn_pres']:.3f}",
            accent_color=BLUE if dk < 0 else TEAL,
        )

        b0, b3 = ax0.get_position(), ax3.get_position()
        row_cx = 0.5 * (b0.x0 + b3.x1)
        row_top = max(b0.y1, b3.y1) + 0.017
        fig.text(
            row_cx,
            row_top,
            f"{ds_lbl}  [{regime_tag} · δ_vis={delta_vis:.4f}]   |   K: {fix_met['used_layers']}→{zxy_met['used_layers']} ({dk:+d}), ω: {fix_met['omega']}→{zxy_met['omega']}, B_phys: {fix_met['b_phys']:.0f}→{zxy_met['b_phys']:.0f}",
            ha="center",
            va="bottom",
            fontsize=9.3,
            fontweight="bold",
            color=TITLE_BLACK,
            bbox=dict(boxstyle="round,pad=0.20", facecolor="#f1f5f9", edgecolor=GRID, linewidth=0.75),
        )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180, facecolor="#ffffff")
    plt.close(fig)


# ==============================================================================
# Figure 3: Public 6 Benchmarks Gallery (FixedXY vs Z-BoundedXY, THMS+ 90% Core)
# ==============================================================================
def render_fig3_all6_gallery(exp_dir: Path, out_path: Path) -> None:
    gallery_specs = [
        ("dblp_tpami", "(a) DBLP-TPAMI '13–'15", "Regime III: Sparse (W0=0%)", "full"),
        ("dblp_tor_2020", "(b) DBLP-TOR '13–'20", "Regime III: Sparse (W0=0%)", "full"),
        ("dblp_tvcg", "(c) DBLP-TVCG '15–'17", "Regime I: Medium (W0=65.2%)", "full"),
        ("dblp_thms_2023", "(d) DBLP-THMS+ '13–'23 [90% Core]", "Regime III: Shared-Dom. (W0=32.8%)", "core"),
        ("marseille_fixed", "(e) Marseilles '13", "Regime I: Ultra-Dense (W0=83.9%)", "full"),
        ("dblp_tpami_2020", "(f) DBLP-TPAMI '13–'20", "Regime I: Large-Dense (W0=94.0%)", "full"),
    ]

    fig = plt.figure(figsize=(16.8, 13.0), dpi=190, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        3,
        2,
        figure=fig,
        hspace=0.34,
        wspace=0.09,
        left=0.02,
        right=0.985,
        top=0.845,
        bottom=0.038,
    )

    fig.suptitle(
        "All 6 Public Benchmarks: Fixed-Step WYSIWYG Gallery — Proposed-FixedXY (τ=0) vs. Proposed-ZBoundedXY (τ*=0.06, seed-0)",
        fontsize=12.6,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.974,
    )
    fig.text(
        0.5,
        0.944,
        "Each dataset pair shares exact δ_vis(K_ref), camera angle (el=35°, az=45°), and axis limits; DBLP-THMS+ uses 90% core framing to avoid peripheral-branch shrinkage.",
        ha="center",
        va="center",
        fontsize=9.1,
        color=MUTED,
    )

    legend_handles = [
        Patch(facecolor=LAYER_MULTI_CMAP(0.05), edgecolor="#064e3b", alpha=0.55, label="Lower layers (Teal)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.45), edgecolor="#1e3a8a", alpha=0.55, label="Middle layers (Blue/Indigo)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.95), edgecolor="#78350f", alpha=0.55, label="Upper layers (Amber)"),
        Line2D([0], [0], color=CRIMSON, lw=1.2, label="Vertical pillar"),
        Line2D([0], [0], color=GHOST_VEC_COLOR, lw=1.2, marker="o", ms=3.5, label="Bounded XY displacement ghost"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.920),
        ncol=5,
        frameon=False,
        fontsize=8.4,
        columnspacing=1.4,
    )

    for idx, (ds_key, ds_lbl, regime_tag, framing) in enumerate(gallery_specs):
        raw = load_json(RAW_INPUT_PATHS[ds_key])
        cdir = exp_dir / "cases" / ds_key
        fix_lay = load_json(cdir / "proposed_fixed_xy" / "seed-0" / "layout.json")
        fix_met = load_json(cdir / "proposed_fixed_xy" / "seed-0" / "metrics.json")
        zxy_lay = load_json(cdir / "proposed_z_bounded_xy" / "seed-0" / "layout.json")
        zxy_met = load_json(cdir / "proposed_z_bounded_xy" / "seed-0" / "metrics.json")
        delta_vis = float(fix_met["delta_vis"])

        xlim, ylim = compute_shared_limits([fix_lay, zxy_lay], raw, delta_vis, framing=framing, include_z_rail=True)

        inner = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[idx // 2, idx % 2], wspace=0.05)
        ax_l = fig.add_subplot(inner[0, 0])
        ax_r = fig.add_subplot(inner[0, 1])

        dk = int(zxy_met["used_layers"]) - int(fix_met["used_layers"])
        dmvar = float(zxy_met["mvar"]) - float(fix_met["mvar"])
        dp = int(zxy_met["penetrations"]) - int(fix_met["penetrations"])

        render_wysiwyg_panel(
            ax_l, fix_lay, ref_data=raw, delta_vis=delta_vis, framing=framing,
            fixed_xlim=xlim, fixed_ylim=ylim, show_piercings=(fix_met["used_layers"] <= 17),
            title=f"FixedXY (τ=0, K={fix_met['used_layers']})",
            title_color=MUTED,
            subtitle=f"MVAR {fix_met['mvar']:.4f} · CVR80 {fix_met['cvr80']:.3f} · P {fix_met['penetrations']}",
            accent_color=LIGHT_GRID,
        )
        render_wysiwyg_panel(
            ax_r, zxy_lay, ref_data=raw, delta_vis=delta_vis, framing=framing,
            show_disp_ghosts=True, fixed_xlim=xlim, fixed_ylim=ylim, show_piercings=(zxy_met["used_layers"] <= 17),
            title=f"Z-BoundedXY (τ*=0.06, K={zxy_met['used_layers']}, {dk:+d})",
            title_color=BLUE if dk < 0 else TEAL,
            subtitle=f"MVAR {zxy_met['mvar']:.4f} ({dmvar:+.4f}) · P {zxy_met['penetrations']} ({dp:+d}) · maxΔ {zxy_met['max_disp']:.3f}",
            accent_color=BLUE if dk < 0 else LIGHT_GRID,
        )

        bl, br = ax_l.get_position(), ax_r.get_position()
        gcx = 0.5 * (bl.x0 + br.x1)
        gtop = max(bl.y1, br.y1) + 0.023
        fig.text(
            gcx,
            gtop,
            f"{ds_lbl}  [{regime_tag} · δ={delta_vis:.4f}]   |   K: {fix_met['used_layers']}→{zxy_met['used_layers']} ({dk:+d}), k-NN {zxy_met['knn_pres']:.3f}",
            ha="center",
            va="bottom",
            fontsize=8.9,
            fontweight="bold",
            color=TITLE_BLACK,
            bbox=dict(boxstyle="round,pad=0.20", facecolor="#f1f5f9", edgecolor=GRID, linewidth=0.75),
        )

        pad_x, pad_yb, pad_yt = 0.004, 0.026, 0.019
        rect = FancyBboxPatch(
            (bl.x0 - pad_x, min(bl.y0, br.y0) - pad_yb),
            (br.x1 - bl.x0) + 2 * pad_x,
            (max(bl.y1, br.y1) - min(bl.y0, br.y0)) + pad_yb + pad_yt,
            boxstyle="round,pad=0.003,rounding_size=0.007",
            facecolor="none",
            edgecolor=LIGHT_GRID,
            linewidth=0.85,
            transform=fig.transFigure,
            zorder=0.5,
        )
        fig.patches.append(rect)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=190, facecolor="#ffffff")
    plt.close(fig)


# ==============================================================================
# Figure 4: Monotonic tau Pareto Curves + Blind-XY-Sep & 3-Operator Ablation
# ==============================================================================
def render_fig4_pareto_and_ablation(exp_dir: Path, out_path: Path) -> None:
    pareto_rows: dict[tuple[str, str], list[dict[str, Any]]] = {}
    with (exp_dir / "tau_pareto.csv").open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            key = (row["dataset"], row["pareto_group"])
            pareto_rows.setdefault(key, []).append(row)
    for k in pareto_rows:
        pareto_rows[k].sort(key=lambda r: float(r["tau"]))

    abl_rows: dict[str, dict[str, dict[str, Any]]] = {}
    with (exp_dir / "ablation_xy_ops.csv").open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            abl_rows.setdefault(row["dataset"], {})[row["ablation_variant"]] = row

    rep4 = [
        ("dblp_tvcg", "DBLP-TVCG '15–'17 (K_ref=10)"),
        ("marseille_fixed", "Marseilles '13 (K_ref=34)"),
        ("dblp_tpami_2020", "DBLP-TPAMI '13–'20 (K_ref=46)"),
        ("dblp_tvcg_2013_2020", "DBLP-TVCG '13–'20 Primal (K_ref=42)"),
    ]

    fig = plt.figure(figsize=(16.6, 12.6), dpi=190, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        3,
        1,
        figure=fig,
        height_ratios=[1.05, 1.0, 1.15],
        hspace=0.38,
        left=0.055,
        right=0.955,
        top=0.870,
        bottom=0.062,
    )
    gs_r1 = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=outer[0], wspace=0.30)
    gs_r2 = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=outer[1], wspace=0.25)
    gs_r3 = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[2], wspace=0.26)

    fig.suptitle(
        "Phase 2 Monotonic Staged-τ Pareto Frontiers & XY 3-Operator Single-Removal Ablation (Fixed-Step WYSIWYG, seed-0)",
        fontsize=13.0,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.973,
    )
    fig.text(
        0.5,
        0.941,
        "Row 1: Monotonic layer compression K (↓) vs. Blind-XY-Sep & k-NN preservation.  Row 2: Visibility (MVAR, CVR80, MVAR_w5).  Row 3: Component ablation at τ*=0.06.",
        ha="center",
        va="center",
        fontsize=9.1,
        color=MUTED,
    )

    legend_handles = [
        Line2D([0], [0], color=BLUE, lw=2.2, marker="o", ms=5.0, label="Proposed K / MVAR"),
        Line2D([0], [0], color=CRIMSON, lw=1.6, ls="--", marker="x", ms=5.0, label="Blind-XY-Sep K / MVAR"),
        Line2D([0], [0], color=TEAL, lw=1.7, ls="-.", marker="^", ms=4.5, label="k-NN pres. (Row 1) / MVAR_w5 (Row 2)"),
        Line2D([0], [0], color=PURPLE, lw=1.7, ls="-", marker="D", ms=4.2, label="Proposed CVR80 (Row 2)"),
        Line2D([0], [0], color=AMBER, lw=1.2, ls=":", label="Selected τ* = 0.06"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.916),
        ncol=5,
        frameon=False,
        fontsize=8.3,
        columnspacing=1.3,
    )

    tau_ticks = [0.00, 0.02, 0.04, 0.06, 0.10]
    tau_labels = ["0.00", "0.02", "0.04", "0.06", "0.10"]

    for i, (ds_key, ds_title) in enumerate(rep4):
        prop_pts = pareto_rows[(ds_key, "proposed")]
        blind_pts = pareto_rows[(ds_key, "blind_xy_sep")]
        p_taus = [float(r["tau"]) for r in prop_pts]
        p_k = [int(r["used_layers"]) for r in prop_pts]
        p_knn = [float(r["knn_pres"]) for r in prop_pts]
        p_maxd = [float(r["max_disp"]) for r in prop_pts]
        b_taus = [float(r["tau"]) for r in blind_pts]
        b_k = [int(r["used_layers"]) for r in blind_pts]

        # Row 1: K + k-NN vs tau
        ax1 = fig.add_subplot(gs_r1[0, i])
        ax1.grid(True, color=LIGHT_GRID, ls="--", lw=0.6, zorder=0)
        ax1.spines["top"].set_visible(False)
        ax1.axvline(0.06, color=AMBER, ls=":", lw=1.25, zorder=2)

        ax1.plot(b_taus, b_k, color=CRIMSON, ls="--", lw=1.6, marker="x", ms=5.5, zorder=3)
        ax1.plot(p_taus, p_k, color=BLUE, ls="-", lw=2.2, marker="o", ms=5.2, zorder=5)

        k_lo, k_hi = min(min(p_k), min(b_k)), max(max(p_k), max(b_k))
        k_pad = max(1.0, 0.25 * (k_hi - k_lo + 1))
        ax1.set_ylim(k_lo - k_pad * 0.7, k_hi + k_pad * 0.95)
        ax1.set_xticks(tau_ticks)
        ax1.set_xticklabels(tau_labels, fontsize=7.8)
        ax1.tick_params(axis="y", labelsize=7.9, colors=BLUE)
        if i == 0:
            ax1.set_ylabel("Used Layers $K$ (↓)", fontsize=8.4, fontweight="bold", color=BLUE)
        ax1.set_title(f"({chr(ord('a') + i)}) {ds_title}", fontsize=9.0, fontweight="bold", color=TITLE_BLACK, pad=6)

        # Annotate actual max|Δp| at first compression point and tau=0.10 if changed
        last_k = p_k[0]
        for tx, kv, md in zip(p_taus[1:], p_k[1:], p_maxd[1:]):
            if kv < last_k:
                is_right_edge = (tx >= 0.095)
                ax1.annotate(
                    f"K={kv}\n(Δ={md*100:.1f}%)",
                    xy=(tx, kv),
                    xytext=(tx - 0.016 if is_right_edge else tx, kv + 0.35 * k_pad if is_right_edge else kv - 0.35 * k_pad),
                    fontsize=6.7,
                    fontweight="bold",
                    color=BLUE,
                    ha="center",
                    va="bottom" if is_right_edge else "top",
                    arrowprops=dict(arrowstyle="->", color=BLUE, lw=0.8) if is_right_edge else None,
                    bbox=dict(boxstyle="round,pad=0.14", facecolor="#eff6ff", edgecolor=BLUE, lw=0.6),
                    zorder=8,
                )
                last_k = kv
        if p_k[-1] == p_k[0]:
            ax1.text(
                0.50,
                0.15,
                "Quasi-rigid (seed-0)\nParadox Guard: 0 regress.",
                transform=ax1.transAxes,
                ha="center",
                va="bottom",
                fontsize=6.9,
                color=MUTED,
                bbox=dict(boxstyle="round,pad=0.18", facecolor="#f8fafc", edgecolor=GRID, lw=0.6),
            )

        ax1_r = ax1.twinx()
        ax1_r.spines["top"].set_visible(False)
        ax1_r.plot(p_taus, p_knn, color=TEAL, ls="-.", lw=1.5, marker="^", ms=4.0, zorder=4)
        ax1_r.set_ylim(0.90, 1.015)
        ax1_r.tick_params(axis="y", labelsize=7.5, colors=TEAL)
        if i == 3:
            ax1_r.set_ylabel("$k$-NN Pres. (↑)", fontsize=8.1, fontweight="bold", color=TEAL)

        # Row 2: MVAR, CVR80, MVAR_w5 vs tau
        ax2 = fig.add_subplot(gs_r2[0, i])
        ax2.grid(True, color=LIGHT_GRID, ls="--", lw=0.6, zorder=0)
        ax2.spines["top"].set_visible(False)
        ax2.spines["right"].set_visible(False)
        ax2.axvline(0.06, color=AMBER, ls=":", lw=1.25, zorder=2)

        p_mvar = [float(r["mvar"]) for r in prop_pts]
        p_cvr = [float(r["cvr80"]) for r in prop_pts]
        p_mw5 = [float(r["mvar_w5"]) for r in prop_pts]
        b_mvar = [float(r["mvar"]) for r in blind_pts]

        ax2.plot(p_taus, p_mw5, color=TEAL, ls="-.", lw=1.7, marker="^", ms=4.2, zorder=4)
        ax2.plot(p_taus, p_mvar, color=BLUE, ls="-", lw=2.1, marker="o", ms=4.8, zorder=5)
        ax2.plot(b_taus, b_mvar, color=CRIMSON, ls="--", lw=1.4, marker="x", ms=4.8, zorder=3)
        ax2.plot(p_taus, p_cvr, color=PURPLE, ls="-", lw=1.7, marker="D", ms=4.0, zorder=4)

        all_v = p_mvar + p_cvr + p_mw5 + b_mvar
        vlo, vhi = min(all_v), max(all_v)
        vpad = max(0.03, 0.14 * (vhi - vlo))
        ax2.set_ylim(max(0.0, vlo - vpad), min(1.0, vhi + vpad))
        ax2.set_xticks(tau_ticks)
        ax2.set_xticklabels(tau_labels, fontsize=7.8)
        ax2.tick_params(axis="y", labelsize=7.9)
        ax2.set_xlabel("Displacement Bound $\\tau$", fontsize=8.1)
        if i == 0:
            ax2.set_ylabel("Visibility Ratio (↑)", fontsize=8.4, fontweight="bold")
        ax2.set_title(f"({chr(ord('e') + i)}) {ds_title.split(' (')[0]} — Visibility", fontsize=8.9, fontweight="bold", color=TITLE_BLACK, pad=5)

    # Row 3: 3-Operator Single-Removal Ablation on the 3 active core datasets
    core3 = [
        ("dblp_tvcg", "(i) DBLP-TVCG '15–'17 — XY Op. Ablation (K_0=10)"),
        ("marseille_fixed", "(j) Marseilles '13 — XY Op. Ablation (K_0=34)"),
        ("dblp_tpami_2020", "(k) DBLP-TPAMI '13–'20 — XY Op. Ablation (K_0=46)"),
    ]
    variants = [
        ("fixed_xy", "FixedXY\n(τ=0)", SLATE),
        ("full", "Full\n(All 3)", BLUE),
        ("wo_clique_breaker", "w/o\nClique-Brk", CRIMSON),
        ("wo_piercing_pushout", "w/o\nPierce-Out", AMBER),
        ("wo_canopy_slide", "w/o\nCanopy-Sld", PURPLE),
    ]

    for ci, (ds_key, ctitle) in enumerate(core3):
        ax3 = fig.add_subplot(gs_r3[0, ci])
        ax3.grid(True, axis="y", color=LIGHT_GRID, ls="--", lw=0.6, zorder=0)
        ax3.spines["top"].set_visible(False)

        vmap = abl_rows[ds_key]
        k0 = int(vmap["fixed_xy"]["used_layers"])
        p0 = int(vmap["fixed_xy"]["penetrations"])
        x_pos = np.arange(len(variants))
        ks = [int(vmap[vk]["used_layers"]) for vk, _, _ in variants]
        dks = [k0 - kv for kv in ks]  # positive = layers saved!
        ps = [int(vmap[vk]["penetrations"]) for vk, _, _ in variants]
        mvars = [float(vmap[vk]["mvar"]) for vk, _, _ in variants]
        cols = [vc for _, _, vc in variants]

        bars = ax3.bar(x_pos, dks, width=0.52, color=cols, alpha=0.84, zorder=3)
        ymax_dk = max(1.6, max(dks) * 1.58)
        ax3.set_ylim(0.0, ymax_dk)
        ax3.set_xticks(x_pos)
        ax3.set_xticklabels([vl for _, vl, _ in variants], fontsize=7.6)
        ax3.tick_params(axis="y", labelsize=8.0)
        if ci == 0:
            ax3.set_ylabel("Layers Compressed $-\\Delta K$ (↑)", fontsize=8.3, fontweight="bold", color=BLUE)
        ax3.set_title(ctitle, fontsize=9.0, fontweight="bold", color=TITLE_BLACK, pad=7)

        # Overlay piercing count P(z) on twin axis first (lower zorder than text callouts)
        if max(ps) > 0:
            ax3_r = ax3.twinx()
            ax3_r.spines["top"].set_visible(False)
            ax3_r.plot(x_pos, ps, color=PIERCE_COLOR, ls="--", lw=1.55, marker="s", ms=4.5, alpha=0.85, zorder=4)
            ax3_r.set_ylim(0.0, max(ps) * 1.48)
            ax3_r.tick_params(axis="y", labelsize=7.8, colors=PIERCE_COLOR)
            if ci == 2:
                ax3_r.set_ylabel("Active Piercings $P(z)$ (↓)", fontsize=8.1, fontweight="bold", color=PIERCE_COLOR)
            # Keep ax3 above twin axis so bar-top labels stay crisp on top
            ax3.set_zorder(ax3_r.get_zorder() + 1)
            ax3.patch.set_visible(False)

        for xi, (b_obj, kv, dk_v, pv, mv) in enumerate(zip(bars, ks, dks, ps, mvars)):
            ax3.text(
                b_obj.get_x() + b_obj.get_width() / 2.0,
                dk_v + 0.045 * ymax_dk,
                f"K={kv} (-{dk_v})\nP={pv} · M={mv:.3f}",
                ha="center",
                va="bottom",
                fontsize=6.7,
                fontweight="bold" if xi == 1 else "normal",
                color=BLUE if xi == 1 else INK,
                bbox=dict(boxstyle="round,pad=0.16", facecolor="#ffffff", edgecolor=LIGHT_GRID, lw=0.5, alpha=0.96),
                zorder=12,
            )

    fig.text(
        0.5,
        0.012,
        "Note: On DBLP-TVCG '13–'20 Primal (seed-0, quasi-rigid regime), all 5 ablation variants retain FixedXY (K=42, P=1,213, MVAR=0.5061) with zero regression under Paradox Guard.",
        ha="center",
        va="bottom",
        fontsize=8.0,
        color=MUTED,
        style="italic",
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=190, facecolor="#ffffff")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Render 4 WYSIWYG visual comparison PNG figures for visnotes_z_driven_xy_02."
    )
    parser.add_argument(
        "--exp-dir",
        type=Path,
        default=ROOT / "results" / "experiments" / "visnotes_z_driven_xy_02",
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

    f1 = out_dir / "overview_tvcg_4stage.png"
    f2 = out_dir / "overview_highlayer_compression_zslice.png"
    f3 = out_dir / "overview_all6_gallery.png"
    f4 = out_dir / "pareto_and_xy_ablation.png"

    if "fig1" in selected:
        render_fig1_tvcg_4stage(exp_dir, f1)
        print(f"[1/4] Generated {f1}")
    if "fig2" in selected:
        render_fig2_highlayer_compression_zslice(exp_dir, f2)
        print(f"[2/4] Generated {f2}")
    if "fig3" in selected:
        render_fig3_all6_gallery(exp_dir, f3)
        print(f"[3/4] Generated {f3}")
    if "fig4" in selected:
        render_fig4_pareto_and_ablation(exp_dir, f4)
        print(f"[4/4] Generated {f4}")


if __name__ == "__main__":
    main()
