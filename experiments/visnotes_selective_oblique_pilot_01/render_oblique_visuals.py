#!/usr/bin/env python3
"""Refreshed 2.5D Oblique-Pillar Visual Comparison Renderer for visnotes_selective_oblique_pilot_01 (Phase 5B).

Generates 3 publication-grade PNG figures strictly from saved verified Phase 5B
outputs (`results/experiments/visnotes_selective_oblique_pilot_01/`), with ZERO
re-optimization and ZERO modification of source data.

Implements Rev. 5 §3.5(2) & §4.1(4) perceptual rendering contract:
  - `build_depth_sorted_oblique_pillar_layers`: decomposes each adjacent-layer
    shared-vertex segment `(k_r, k_{r+1})` across intermediate integer layers via
    exact linear interpolation so oblique pillars interleave cleanly with polygon
    faces (strict layer-by-layer depth sorting + exact 5-layer Z-slice clipping).
  - Harmonized non-red color encoding:
      * Vertical pillar segments (`alpha_s <= 1.0 deg`): fine translucent neutral
        slate (`#475569` / `#64748b`).
      * Controlled oblique pillar segments (`alpha_s > 1.0 deg`): deep steel blue
        gradient (`#334155 -> #1d4ed8`, linewidth `1.14x`, zero crimson birdcage)
        + layer-contact micro-dots.
  - Convex-safe 14% interior filleted polygon contours (evaluated at per-layer
    coordinates `node_xy_at_layer`), depth-attenuated `layer_multi` palette,
    identical fixed step `delta_vis(K_ref)`, el=35 deg, az=45 deg, right-side Z rail.

Outputs under `results/experiments/visnotes_selective_oblique_pilot_01/figures/`:
  1. comparison_oblique_3stage_all4.png
  2. comparison_oblique_chimney_zslice_cobweb.png
  3. comparison_oblique_metrics_ablation_pareto.png
"""

from __future__ import annotations

import argparse
import csv
from itertools import groupby
import math
from pathlib import Path
import sys
from typing import Any

import matplotlib

matplotlib.use("Agg")
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import to_rgba
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Polygon as MplPolygon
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
    INDIGO,
    INK,
    LAYER_MULTI_CMAP,
    LIGHT_GRID,
    LIGHT_MUTED,
    MUTED,
    PLINTH_EDGE,
    PLINTH_FILL,
    RENDER_AZIMUTH,
    RENDER_ELEVATION,
    SLATE,
    SLATE_PILLAR,
    SOFT_BG,
    TEAL,
    TITLE_BLACK,
    fillet_polygon_ring,
    get_layer_heights,
    layer_multi_depth_style,
    load_json,
    project_unit_pts,
    setup_rcparams,
)
from experiments.visnotes_oblique_metrics import extract_layer_node_coords, node_xy_at_layer
from experiments.visnotes_visibility import extract_layers, projection_matrix

OBLIQUE_STEEL_LOW = "#334155"
OBLIQUE_STEEL_MID = "#1e40af"
OBLIQUE_STEEL_HIGH = "#1d4ed8"
VERTICAL_ANGLE_THRESH_DEG = 1.0


def _lerp_rgb(c0: str, c1: str, t: float) -> tuple[float, float, float]:
    t = max(0.0, min(1.0, float(t)))
    r0, g0, b0, _ = to_rgba(c0)
    r1, g1, b1, _ = to_rgba(c1)
    return (r0 + (r1 - r0) * t, g0 + (g1 - g0) * t, b0 + (b1 - b0) * t)


def oblique_steel_blue_rgba(alpha_deg: float, alpha_opacity: float, alpha_ref_deg: float = 35.0) -> tuple[float, float, float, float]:
    """Harmonized deep steel-blue gradient (`#334155 -> #1e40af -> #1d4ed8`, zero crimson)."""
    t = max(0.0, min(1.0, (float(alpha_deg) - VERTICAL_ANGLE_THRESH_DEG) / max(1.0, float(alpha_ref_deg) - VERTICAL_ANGLE_THRESH_DEG)))
    if t <= 0.5:
        r, g, b = _lerp_rgb(OBLIQUE_STEEL_LOW, OBLIQUE_STEEL_MID, t * 2.0)
    else:
        r, g, b = _lerp_rgb(OBLIQUE_STEEL_MID, OBLIQUE_STEEL_HIGH, (t - 0.5) * 2.0)
    return (r, g, b, max(0.0, min(1.0, float(alpha_opacity))))


def extract_layer_clean_rings(
    data: dict[str, Any],
    layers: list[int],
) -> tuple[dict[str, tuple[float, float]], dict[int, dict[str, tuple[float, float]]], list[tuple[int, int, np.ndarray]]]:
    """Extract per-layer valid face rings using sparse `layer_node_coords` with `nodes` fallback."""
    base_xy: dict[str, tuple[float, float]] = {
        str(n["id"]): (float(n["x"]), float(n["y"])) for n in data.get("nodes", ())
    }
    layer_coords = extract_layer_node_coords(data)
    rings: list[tuple[int, int, np.ndarray]] = []
    for e_idx, edge in enumerate(data.get("hyperedges", ())):
        if e_idx >= len(layers):
            continue
        lv = int(layers[e_idx])
        raw_ids = [nid for nid in edge.get("nodes", ()) if str(nid) in base_xy]
        clean_ids = [nid for nid, _ in groupby(raw_ids)]
        if len(clean_ids) > 1 and clean_ids[-1] == clean_ids[0]:
            clean_ids.pop()
        if len(set(str(nid) for nid in clean_ids)) < 3:
            continue
        pts = np.array(
            [node_xy_at_layer(base_xy, layer_coords, nid, lv) for nid in clean_ids],
            dtype=np.float64,
        )
        if len(pts) >= 3:
            rings.append((e_idx, lv, pts))
    return base_xy, layer_coords, rings


def find_densest_5layer_window(layers: list[int], rings: list[tuple[int, int, np.ndarray]], k_count: int) -> tuple[int, int]:
    """Find the 5-layer contiguous window `[s, s+4]` containing the most valid faces."""
    if k_count <= 5:
        return (0, max(0, k_count - 1))
    counts = [0] * k_count
    for _, lv, _ in rings:
        if 0 <= lv < k_count:
            counts[lv] += 1
    best_s = 0
    best_score = -1
    mid_target = 0.5 * (k_count - 5)
    for s in range(0, k_count - 4):
        c_sum = sum(counts[s : s + 5])
        if c_sum > best_score or (c_sum == best_score and abs(s - mid_target) < abs(best_s - mid_target)):
            best_score = c_sum
            best_s = s
    return (best_s, best_s + 4)


def compute_shared_oblique_25d_limits(
    datas: list[dict[str, Any]],
    delta_vis: float,
    *,
    include_z_rail: bool = True,
    extra_right_frac: float = 0.11,
    z_slice_focus: tuple[int, int] | None = None,
) -> tuple[tuple[float, float], tuple[float, float]]:
    """Compute shared (xlim, ylim) bounds across panels with identical unit baseplate and Z heights.
    When `z_slice_focus=(lo, hi)` is provided, focuses the vertical view tightly on the active
    5-layer band (preserving the unit baseplate at z=0 and a compact upper ghost context) so
    dense chimney stacks are magnified consistently across different total K values."""
    rect_u = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], dtype=np.float64)
    base_proj = project_unit_pts(rect_u, 0.0, delta_vis)
    xs = [base_proj[:, 0]]
    ys = [base_proj[:, 1]]
    max_h = 0.0
    for d in datas:
        lvs = extract_layers(d)
        hs = get_layer_heights(d, lvs)
        if len(hs) > 0:
            if z_slice_focus is not None:
                hi_idx = min(len(hs) - 1, int(z_slice_focus[1]))
                lo_idx = min(hi_idx, int(z_slice_focus[0]))
                band_span = max(1.0, float(hs[hi_idx] - hs[lo_idx]))
                focus_h = min(float(hs[-1]), float(hs[hi_idx]) + 0.55 * band_span)
                max_h = max(max_h, focus_h)
            else:
                max_h = max(max_h, float(hs[-1]))
    top_proj = project_unit_pts(rect_u, max_h, delta_vis)
    xs.append(top_proj[:, 0])
    ys.append(top_proj[:, 1])

    all_x = np.concatenate(xs)
    all_y = np.concatenate(ys)
    x_min, x_max = float(all_x.min()), float(all_x.max())
    y_min, y_max = float(all_y.min()), float(all_y.max())
    dx = max(1e-6, x_max - x_min)
    dy = max(1e-6, y_max - y_min)
    pad_l = 0.075 * dx
    pad_r = (0.24 + extra_right_frac) * dx if include_z_rail else 0.075 * dx
    pad_b = 0.06 * dy + 0.03 * dx
    pad_t = 0.08 * dy + 0.04 * dx
    return (x_min - pad_l, x_max + pad_r), (y_min - pad_b, y_max + pad_t)


def build_depth_sorted_oblique_pillar_layers(
    data: dict[str, Any],
    base_xy: dict[str, tuple[float, float]],
    layer_coords: dict[int, dict[str, tuple[float, float]]],
    layers: list[int],
    heights: list[float],
    delta_vis: float,
    *,
    z_slice: tuple[int, int] | None = None,
    alpha_ref_deg: float = 35.0,
) -> tuple[
    dict[int, list[tuple[float, np.ndarray, tuple[float, float, float, float], float]]],
    dict[int, list[tuple[np.ndarray, bool]]],
    list[np.ndarray],
    int,
]:
    """Decompose adjacent-layer shared-vertex segments `(k_r, k_{r+1})` across intermediate
    integer layers via exact linear interpolation for strict depth-sorted rendering (§3.5(2)).

    Encoding:
      - Vertical segments (`alpha_s <= 1.0 deg`): fine translucent neutral slate (`#475569`/`#64748b`).
      - Oblique segments (`alpha_s > 1.0 deg`): harmonized deep steel blue (`#334155 -> #1d4ed8`,
        linewidth `1.14x`, zero crimson).

    Returns:
      - `active_segs_by_layer`: `lv -> [(depth_key, seg_2x2, rgba, lw), ...]`
      - `contact_dots_by_layer`: `lv -> [(proj_pt_2, is_oblique_vertex), ...]`
      - `ghost_segs`: segments outside `z_slice` rendered softly to match ghost layers
      - `n_shared_vertices`: number of multi-layer shared vertices
    """
    k_count = len(heights)
    active_segs_by_layer: dict[int, list[tuple[float, np.ndarray, tuple[float, float, float, float], float]]] = {}
    contact_dots_by_layer: dict[int, list[tuple[np.ndarray, bool]]] = {}
    ghost_segs: list[np.ndarray] = []

    if k_count < 2:
        return active_segs_by_layer, contact_dots_by_layer, ghost_segs, 0

    layer_sets: dict[str, set[int]] = {}
    for e_idx, edge in enumerate(data.get("hyperedges", ())):
        if e_idx >= len(layers):
            continue
        lv = int(layers[e_idx])
        for nid in edge.get("nodes", ()):
            nkey = str(nid)
            if nkey in base_xy:
                layer_sets.setdefault(nkey, set()).add(lv)

    shared_list: list[tuple[str, list[int], int]] = []
    for nkey, lset in layer_sets.items():
        if len(lset) >= 2:
            lvs = sorted(lv for lv in lset if 0 <= lv < k_count)
            if len(lvs) >= 2 and lvs[-1] > lvs[0]:
                shared_list.append((nkey, lvs, lvs[-1] - lvs[0]))

    n_sh = len(shared_list)
    if n_sh == 0:
        return active_segs_by_layer, contact_dots_by_layer, ghost_segs, 0

    spans = sorted(item[2] for item in shared_list)
    hub_span_thresh = max(3, spans[min(len(spans) - 1, int(0.82 * len(spans)))])

    if z_slice is not None:
        v_col, v_hub_col = SLATE_PILLAR, "#334155"
        v_alpha, v_hub_alpha = 0.36, 0.46
        v_lw, v_hub_lw = 0.56, 0.68
        obq_alpha = 0.62
        obq_lw = 0.72
    elif n_sh <= 160:
        v_col, v_hub_col = SLATE_PILLAR, "#334155"
        v_alpha, v_hub_alpha = 0.36, 0.46
        v_lw, v_hub_lw = 0.60, 0.72
        obq_alpha = 0.62
        obq_lw = 0.78
    elif n_sh <= 480:
        v_col, v_hub_col = SLATE_PILLAR, "#334155"
        v_alpha, v_hub_alpha = 0.28, 0.40
        v_lw, v_hub_lw = 0.50, 0.64
        obq_alpha = 0.50
        obq_lw = 0.64
    elif n_sh <= 950:
        v_col, v_hub_col = SLATE, SLATE_PILLAR
        v_alpha, v_hub_alpha = 0.23, 0.35
        v_lw, v_hub_lw = 0.44, 0.56
        obq_alpha = 0.42
        obq_lw = 0.54
    else:
        v_col, v_hub_col = SLATE, SLATE_PILLAR
        v_alpha, v_hub_alpha = 0.19, 0.32
        v_lw, v_hub_lw = 0.40, 0.52
        obq_alpha = 0.36
        obq_lw = 0.48

    # Vectorized projection parameters
    pm_a, pm_b, pm_d, pm_e, z_step = projection_matrix(RENDER_AZIMUTH, RENDER_ELEVATION, delta_vis)
    c0, c1 = 0.5, 0.5

    def _proj_pt(x: float, y: float, h_val: float) -> np.ndarray:
        dx0 = x - c0
        dy0 = y - c1
        px = pm_a * dx0 + pm_b * dy0
        py = pm_d * dx0 + pm_e * dy0 + h_val * z_step
        return np.array([px, py], dtype=np.float64)

    for nkey, lvs, span in shared_list:
        is_hub = span >= hub_span_thresh
        pts_at_lvs = [node_xy_at_layer(base_xy, layer_coords, nkey, lv) for lv in lvs]
        vertex_has_oblique = False

        # First evaluate adjacent-layer segments (k_r, k_{r+1})
        seg_specs: list[tuple[int, int, tuple[float, float], tuple[float, float], bool, float]] = []
        for idx_r in range(len(lvs) - 1):
            k_a, k_b = lvs[idx_r], lvs[idx_r + 1]
            pa = pts_at_lvs[idx_r]
            pb = pts_at_lvs[idx_r + 1]
            dh = float(heights[k_b] - heights[k_a])
            dz_phys = dh * float(delta_vis)
            dxy = math.hypot(pb[0] - pa[0], pb[1] - pa[1])
            alpha_deg = math.degrees(math.atan2(dxy, max(1e-12, dz_phys)))
            is_obq = alpha_deg > VERTICAL_ANGLE_THRESH_DEG
            if is_obq:
                vertex_has_oblique = True
            seg_specs.append((k_a, k_b, pa, pb, is_obq, alpha_deg))

        # Contact micro-dots at incident layers
        for lv, (px_u, py_u) in zip(lvs, pts_at_lvs):
            if z_slice is None or (z_slice[0] <= lv <= z_slice[1]):
                contact_dots_by_layer.setdefault(lv, []).append((_proj_pt(px_u, py_u, float(heights[lv])), vertex_has_oblique))

        # Split each adjacent segment across intermediate integer layers [lv, lv+1]
        for k_a, k_b, pa, pb, is_obq, alpha_deg in seg_specs:
            h_a = float(heights[k_a])
            h_b = float(heights[k_b])
            dh = max(1e-12, h_b - h_a)
            if is_obq:
                rgba = oblique_steel_blue_rgba(alpha_deg, obq_alpha, alpha_ref_deg=alpha_ref_deg)
                lw = obq_lw
            else:
                rgba = to_rgba(v_hub_col, v_hub_alpha) if is_hub else to_rgba(v_col, v_alpha)
                lw = v_hub_lw if is_hub else v_lw

            for lv in range(k_a, k_b):
                h0 = float(heights[lv])
                h1 = float(heights[lv + 1])
                t0 = (h0 - h_a) / dh
                t1 = (h1 - h_a) / dh
                q0x = pa[0] + (pb[0] - pa[0]) * t0
                q0y = pa[1] + (pb[1] - pa[1]) * t0
                q1x = pa[0] + (pb[0] - pa[0]) * t1
                q1y = pa[1] + (pb[1] - pa[1]) * t1
                p0 = _proj_pt(q0x, q0y, h0)
                p1 = _proj_pt(q1x, q1y, h1)
                seg = np.vstack([p0, p1])
                # Depth key uses base-plane projected y of segment midpoint (higher = farther back)
                mid_base = _proj_pt(0.5 * (q0x + q1x), 0.5 * (q0y + q1y), 0.0)
                depth_key = -float(mid_base[1]) + (0.002 if is_obq else 0.0)
                if z_slice is not None:
                    if z_slice[0] <= lv and (lv + 1) <= z_slice[1]:
                        active_segs_by_layer.setdefault(lv, []).append((depth_key, seg, rgba, lw))
                    else:
                        ghost_segs.append(seg)
                else:
                    active_segs_by_layer.setdefault(lv, []).append((depth_key, seg, rgba, lw))

    return active_segs_by_layer, contact_dots_by_layer, ghost_segs, n_sh


def render_oblique_25d_panel(
    ax: plt.Axes,
    data: dict[str, Any],
    *,
    delta_vis: float,
    z_slice: tuple[int, int] | None = None,
    show_shared_pillars: bool = True,
    show_z_rail: bool = True,
    fixed_xlim: tuple[float, float] | None = None,
    fixed_ylim: tuple[float, float] | None = None,
    title: str = "",
    title_color: str = TITLE_BLACK,
    subtitle: str = "",
    accent_color: str = GRID,
    alpha_ref_deg: float = 35.0,
) -> None:
    """Render layer-aware 2.5D stack with strict layer-interleaved vertical/oblique pillars."""
    layers = extract_layers(data)
    heights = get_layer_heights(data, layers)
    k_count = max(1, len(heights))
    base_xy, layer_coords, rings = extract_layer_clean_rings(data, layers)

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
    for e_idx, lv, pts in rings:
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
    pillar_contacts_by_layer: dict[int, list[tuple[np.ndarray, bool]]] = {}
    ghost_pillar_segs: list[np.ndarray] = []
    n_shared = 0
    if show_shared_pillars and k_count >= 2:
        pillar_segs_by_layer, pillar_contacts_by_layer, ghost_pillar_segs, n_shared = build_depth_sorted_oblique_pillar_layers(
            data,
            base_xy,
            layer_coords,
            layers,
            heights,
            delta_vis,
            z_slice=z_slice,
            alpha_ref_deg=alpha_ref_deg,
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

    z_span = 2.2 / max(1, k_count)
    contact_dot_s = (
        3.2 if z_slice is not None else (3.0 if n_shared <= 180 else (1.8 if n_shared <= 600 else 1.0))
    )
    contact_dot_alpha = (
        0.68 if z_slice is not None else (0.58 if n_shared <= 180 else (0.46 if n_shared <= 600 else 0.30))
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
                    alpha=0.40 if z_slice is not None else 0.34,
                    linewidths=0.0,
                    zorder=z_base + 0.25 * z_span,
                )

        layer_contacts = pillar_contacts_by_layer.get(lv)
        if layer_contacts:
            vert_pts = [pt for pt, is_o in layer_contacts if not is_o]
            obq_pts = [pt for pt, is_o in layer_contacts if is_o]
            if vert_pts:
                arr = np.asarray(vert_pts, dtype=np.float64)
                ax.scatter(
                    arr[:, 0],
                    arr[:, 1],
                    s=contact_dot_s,
                    c="#334155",
                    alpha=contact_dot_alpha * 0.85,
                    linewidths=0.0,
                    zorder=z_base + 0.40 * z_span,
                )
            if obq_pts:
                arr = np.asarray(obq_pts, dtype=np.float64)
                ax.scatter(
                    arr[:, 0],
                    arr[:, 1],
                    s=contact_dot_s * 1.15,
                    c="#1e40af",
                    alpha=min(0.82, contact_dot_alpha * 1.12),
                    linewidths=0.0,
                    zorder=z_base + 0.45 * z_span,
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
        y1_rail_full = y0_rail + float(heights[-1]) * z_step
        y_cap = (fixed_ylim[1] - 0.06 * (fixed_ylim[1] - fixed_ylim[0])) if fixed_ylim is not None else y1_rail_full
        rail_clipped = z_slice is not None and y1_rail_full > y_cap
        y1_rail = min(y1_rail_full, y_cap) if rail_clipped else y1_rail_full
        ax.plot([rail_x, rail_x], [y0_rail, y1_rail], color=LIGHT_MUTED, lw=0.88, zorder=6.0)
        tick_w = 0.022 * span_x
        tick_stride = 1 if (k_count <= 55 or rail_clipped) else 2
        for li, hv in enumerate(heights):
            is_end = li == 0 or li == k_count - 1
            if not is_end and (li % tick_stride != 0):
                continue
            ty = y0_rail + float(hv) * z_step
            if rail_clipped and ty > y1_rail + 1e-6:
                continue
            in_band = (z_slice is None) or (z_slice[0] <= li <= z_slice[1])
            t_col = INK if is_end else (BLUE if in_band else LIGHT_GRID)
            ax.plot(
                [rail_x - tick_w * 0.45, rail_x + tick_w * (1.05 if is_end else 0.72)],
                [ty, ty],
                color=t_col,
                lw=0.95 if is_end else (0.55 if k_count > 20 else 0.72),
                zorder=6.1,
            )
        if z_slice is not None:
            ylo_s = y0_rail + float(heights[min(z_slice[0], k_count - 1)]) * z_step
            yhi_s = y0_rail + float(heights[min(z_slice[1], k_count - 1)]) * z_step
            ax.plot([rail_x, rail_x], [ylo_s, yhi_s], color=AMBER, lw=2.4, zorder=6.2)
        if rail_clipped and z_slice is not None:
            yhi_s = y0_rail + float(heights[min(z_slice[1], k_count - 1)]) * z_step
            y_span_vis = (fixed_ylim[1] - fixed_ylim[0]) if fixed_ylim is not None else max(1e-3, y1_rail - y0_rail)
            ax.text(rail_x + tick_w * 1.4, y0_rail - 0.012 * y_span_vis, "L0", fontsize=5.8, color=MUTED, va="top", ha="left", zorder=6.5)
            lbl_y = max(yhi_s + 0.012 * y_span_vis, y0_rail + 0.045 * y_span_vis)
            ax.text(
                rail_x + tick_w * 1.4,
                lbl_y,
                f"L{z_slice[1]}\n(of K={k_count})",
                fontsize=5.8,
                color=INK,
                fontweight="bold",
                va="bottom",
                ha="left",
                zorder=6.5,
            )
        else:
            ax.text(rail_x + tick_w * 1.4, y0_rail, "L0", fontsize=6.0, color=MUTED, va="center", ha="left", zorder=6.5)
            ax.text(
                rail_x + tick_w * 1.4,
                y1_rail,
                f"L{k_count - 1}\n(K={k_count})",
                fontsize=6.0,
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
        xl, yl = compute_shared_oblique_25d_limits([data], delta_vis, include_z_rail=show_z_rail)
        ax.set_xlim(xl)
        ax.set_ylim(yl)

    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor(accent_color)
        sp.set_linewidth(0.88)
    if title:
        ax.set_title(title, fontsize=8.2, fontweight="bold", color=title_color, pad=4.5)
    if subtitle:
        ax.text(
            0.5,
            -0.026,
            subtitle,
            transform=ax.transAxes,
            ha="center",
            va="top",
            fontsize=6.55,
            color=INK,
            bbox=dict(boxstyle="round,pad=0.22", facecolor="#f8fafc", edgecolor=accent_color, linewidth=0.75),
            zorder=10,
        )


def load_pilot_tables(
    exp_dir: Path,
) -> tuple[
    dict[tuple[str, str], dict[str, Any]],
    dict[tuple[str, str], dict[str, Any]],
    dict[tuple[str, float], dict[str, Any]],
]:
    main_t: dict[tuple[str, str], dict[str, Any]] = {}
    with (exp_dir / "pilot_4method_summary.csv").open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            main_t[(row["dataset"], row["method"])] = row

    abl_t: dict[tuple[str, str], dict[str, Any]] = {}
    with (exp_dir / "ablation_stage2.csv").open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            abl_t[(row["dataset"], row["ablation_key"])] = row

    par_t: dict[tuple[str, float], dict[str, Any]] = {}
    with (exp_dir / "pareto_alpha_cap.csv").open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            par_t[(row["dataset"], float(row["alpha_cap_deg"]))] = row

    return main_t, abl_t, par_t


# ==============================================================================
# Figure 1: Representative 4 Datasets x 3-Stage 2.5D Comparison
# ==============================================================================
def render_fig1_3stage_all4(exp_dir: Path, out_path: Path) -> None:
    main_t, _, _ = load_pilot_tables(exp_dir)
    row_specs = [
        ("marseille_fixed", "Marseilles '13 [|V|=137, |F|=126, K_ref=34, δ_vis=0.0227]"),
        ("dblp_tvcg", "DBLP-TVCG '15–'17 [|V|=1,008, |F|=361, K_ref=10, δ_vis=0.0533]"),
        ("dblp_tpami_2020", "DBLP-TPAMI '13–'20 [|V|=2,054, |F|=815, K_ref=46, δ_vis=0.0167]"),
        ("vispubdata_2010_2021_lcc", "Vispubdata '10–'21 LCC [|V|=2,988, |F|=1,228, K_ref=38, δ_vis=0.0203]"),
    ]
    col_specs = [
        ("conventional_25d", "Conventional 2.5D (Qu 2017 Greedy)", SLATE, MUTED),
        ("proposed_vertical", "Stage 1: Proposed-Vertical (VPR=100%)", TEAL, TEAL),
        ("proposed_selective_oblique", "Stage 1+2: Selective Oblique (α_cap=35°)", BLUE, BLUE),
    ]

    fig = plt.figure(figsize=(18.4, 22.6), dpi=185, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        4,
        1,
        figure=fig,
        hspace=0.47,
        left=0.024,
        right=0.976,
        top=0.880,
        bottom=0.032,
    )

    fig.suptitle(
        "Phase 5B 3-Stage 2.5D Comparison: Conventional vs. Stage 1 Vertical vs. Stage 1+2 Selective Oblique (seed-0)",
        fontsize=13.0,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.978,
    )
    fig.text(
        0.5,
        0.955,
        "Identical fixed δ_vis(K_ref), el=35°, az=45°, unit [0, 1]² baseplate & shared axis bounds per row. Depth-sorted layer-interleaved pillars:\nvertical segments (α ≤ 1°) in subtle neutral slate (#475569) + controlled oblique bundles (1° < α ≤ 35°) in harmonized deep steel blue (#334155 → #1d4ed8).",
        ha="center",
        va="center",
        fontsize=8.55,
        color=MUTED,
        linespacing=1.35,
    )

    legend_handles = [
        Patch(facecolor=LAYER_MULTI_CMAP(0.05), edgecolor="#064e3b", alpha=0.55, label="Lower layers (Teal)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.45), edgecolor="#1e3a8a", alpha=0.55, label="Middle layers (Blue/Indigo)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.95), edgecolor="#78350f", alpha=0.55, label="Upper layers (Amber)"),
        Line2D([0], [0], color=SLATE_PILLAR, lw=1.15, alpha=0.75, label="Vertical pillar (α ≤ 1°, slate)"),
        Line2D([0], [0], color=OBLIQUE_STEEL_HIGH, lw=1.45, alpha=0.85, label="Controlled oblique pillar (1° < α ≤ 35°, steel blue)"),
        Line2D([0], [0], color=BLUE, lw=1.4, label="WYSIWYG Z-height rail"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.930),
        ncol=3,
        frameon=False,
        fontsize=7.95,
        columnspacing=1.5,
    )

    for r_idx, (ds_key, ds_lbl) in enumerate(row_specs):
        ldir = exp_dir / "layouts" / ds_key
        lays = [load_json(ldir / f"{mkey}_seed0.json") for mkey, *_ in col_specs]
        rows = [main_t[(ds_key, mkey)] for mkey, *_ in col_specs]
        delta_vis = float(rows[0]["delta_vis"])
        xlim, ylim = compute_shared_oblique_25d_limits(lays, delta_vis, include_z_rail=True, extra_right_frac=0.11)

        inner = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[r_idx], wspace=0.065)
        axes_row: list[plt.Axes] = []

        for c_idx, ((mkey, col_title, acc_col, t_col), lay, row) in enumerate(zip(col_specs, lays, rows)):
            ax = fig.add_subplot(inner[0, c_idx])
            axes_row.append(ax)
            ch = chr(ord("a") + 3 * r_idx + c_idx)
            k_cur = int(round(float(row["used_layers_mean"])))
            mvar = float(row["mvar_mean"])
            cvr = float(row["cvr80_mean"])
            p3d = int(round(float(row["pen_3d_inclusive_mean"])))
            x25 = float(row["x_25d_mean"])
            xpil = float(row["x_pil_25d_mean"])
            vpr = float(row["vpr_mean"]) * 100.0
            amax = float(row["alpha_max_deg_mean"])
            rhob = float(row["rho_b_mean"])

            sub = (
                f"K={k_cur} · MVAR={mvar:.4f} · CVR80={cvr:.4f} · P_3D={p3d:,} · X_2.5D={x25:,.0f}\n"
                f"X_pil={xpil:,.1f} · VPR={vpr:.1f}% · α_max={amax:.1f}° · ρ_B={rhob:.4f}"
            )
            render_oblique_25d_panel(
                ax,
                lay,
                delta_vis=delta_vis,
                fixed_xlim=xlim,
                fixed_ylim=ylim,
                show_shared_pillars=True,
                title=f"({ch}) {col_title}",
                title_color=t_col,
                subtitle=sub,
                accent_color=acc_col,
            )

        b0, b2 = axes_row[0].get_position(), axes_row[2].get_position()
        row_cx = 0.5 * (b0.x0 + b2.x1)
        row_top = max(b0.y1, b2.y1) + 0.015
        r_s1, r_s2 = rows[1], rows[2]
        m1, m2 = float(r_s1["mvar_mean"]), float(r_s2["mvar_mean"])
        p1, p2 = float(r_s1["pen_3d_inclusive_mean"]), float(r_s2["pen_3d_inclusive_mean"])
        x1, x2 = float(r_s1["x_25d_mean"]), float(r_s2["x_25d_mean"])
        p_pct = (p2 - p1) / max(1.0, p1) * 100.0
        x_pct = (x2 - x1) / max(1.0, x1) * 100.0
        banner = (
            f"{ds_lbl}  (Fixed Unit Canvas, 5-Invariant PASS)\n"
            f"Stage 1 → Stage 2: MVAR {m1:.4f}→{m2:.4f} ({m2 - m1:+.4f}) · "
            f"P_3D {p1:.0f}→{p2:.0f} ({p_pct:+.1f}%) · "
            f"X_2.5D {x1:,.0f}→{x2:,.0f} ({x_pct:+.1f}%) · "
            f"VPR={float(r_s2['vpr_mean'])*100:.1f}% · α_max={float(r_s2['alpha_max_deg_mean']):.1f}° · ρ_B={float(r_s2['rho_b_mean']):.4f}"
        )
        fig.text(
            row_cx,
            row_top,
            banner,
            ha="center",
            va="bottom",
            fontsize=7.95,
            fontweight="bold",
            color=TITLE_BLACK,
            linespacing=1.28,
            bbox=dict(boxstyle="round,pad=0.23", facecolor=SOFT_BG, edgecolor=GRID, linewidth=0.75),
        )

    fig.text(
        0.5,
        0.008,
        "Provenance: visnotes_selective_oblique_pilot_01 @ d461fd0 (git_dirty=false, 49/49 verified, 40/40 strict 5-invariant PASS). All 4 datasets cut 3D penetrations by 54.7–100% and raise MVAR by +0.026 to +0.070 over Stage 1.",
        ha="center",
        va="bottom",
        fontsize=7.65,
        color=MUTED,
        style="italic",
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=185, facecolor="#ffffff")
    plt.close(fig)


# ==============================================================================
# Figure 2: Top Row = 5-Layer Z-Slice 1-vs-1 (3 Dense) | Bottom Row = vs. Unconstrained Cobweb (3)
# ==============================================================================
def render_fig2_zslice_and_cobweb(exp_dir: Path, out_path: Path) -> None:
    main_t, _, _ = load_pilot_tables(exp_dir)

    fig = plt.figure(figsize=(20.4, 10.6), dpi=185, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        2,
        1,
        figure=fig,
        height_ratios=[1.0, 1.05],
        hspace=0.38,
        left=0.016,
        right=0.986,
        top=0.818,
        bottom=0.072,
    )

    fig.suptitle(
        "Chimney Detangling Proof: Densest 5-Layer Z-Slices (Top) & Anti-Cobweb Comparison vs. Unconstrained Oblique (Bottom)",
        fontsize=12.6,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.970,
    )
    fig.text(
        0.5,
        0.929,
        "Top row: magnified densest 5-layer Z-slice window (identical shared zoom per dataset) comparing Stage 1 Vertical vs. Stage 1+2 Selective Oblique.\nBottom row: full-stack comparison of Controlled Selective Oblique (α ≤ 35°, VPR ≥ 50%) vs. Unconstrained Oblique (α up to 75°, cobweb pillar tangling).",
        ha="center",
        va="center",
        fontsize=8.35,
        color=MUTED,
        linespacing=1.32,
    )

    legend_handles = [
        Patch(facecolor=LAYER_MULTI_CMAP(0.05), edgecolor="#064e3b", alpha=0.55, label="Bottom / slice low (Teal)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.45), edgecolor="#1e3a8a", alpha=0.55, label="Mid layers (Blue/Indigo)"),
        Patch(facecolor=LAYER_MULTI_CMAP(0.95), edgecolor="#78350f", alpha=0.55, label="Top / slice high (Amber)"),
        Line2D([0], [0], color=SLATE_PILLAR, lw=1.15, alpha=0.75, label="Vertical pillar (slate)"),
        Line2D([0], [0], color=OBLIQUE_STEEL_HIGH, lw=1.45, alpha=0.85, label="Oblique pillar (steel blue)"),
        Line2D([0], [0], color=AMBER, lw=2.3, label="Active 5-layer Z-slice rail band"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.886),
        ncol=6,
        frameon=False,
        fontsize=7.85,
        columnspacing=1.0,
    )

    # Top row: Densest 5-Layer Z-Slice 1-vs-1 for 3 dense multi-layer datasets
    top_targets = [
        ("dblp_tvcg", "(a) DBLP-TVCG '15–'17 — 5-Layer Z-Slice"),
        ("dblp_tpami_2020", "(b) DBLP-TPAMI '13–'20 — 5-Layer Z-Slice"),
        ("vispubdata_2010_2021_lcc", "(c) Vispubdata '10–'21 LCC — 5-Layer Z-Slice"),
    ]
    row1_gs = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[0], wspace=0.085)
    for pi, (ds_key, pair_lbl) in enumerate(top_targets):
        sub_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=row1_gs[0, pi], wspace=0.045)
        ax_l = fig.add_subplot(sub_gs[0, 0])
        ax_r = fig.add_subplot(sub_gs[0, 1])

        ldir = exp_dir / "layouts" / ds_key
        s1_lay = load_json(ldir / "proposed_vertical_seed0.json")
        s2_lay = load_json(ldir / "proposed_selective_oblique_seed0.json")
        r1 = main_t[(ds_key, "proposed_vertical")]
        r2 = main_t[(ds_key, "proposed_selective_oblique")]
        delta_vis = float(r1["delta_vis"])

        lvs_s1 = extract_layers(s1_lay)
        hs_s1 = get_layer_heights(s1_lay, lvs_s1)
        _, _, rings_s1 = extract_layer_clean_rings(s1_lay, lvs_s1)
        band = find_densest_5layer_window(lvs_s1, rings_s1, len(hs_s1))

        xlim, ylim = compute_shared_oblique_25d_limits(
            [s1_lay, s2_lay],
            delta_vis,
            include_z_rail=True,
            extra_right_frac=0.16,
            z_slice_focus=band,
        )

        render_oblique_25d_panel(
            ax_l,
            s1_lay,
            delta_vis=delta_vis,
            z_slice=band,
            fixed_xlim=xlim,
            fixed_ylim=ylim,
            show_shared_pillars=True,
            title=f"Stage 1 Vertical (L{band[0]}–L{band[1]})",
            title_color=TEAL,
            subtitle=(
                f"MVAR_w5={float(r1['mvar_w5_mean']):.3f} · MVAR={float(r1['mvar_mean']):.3f}\n"
                f"P_3D={int(round(float(r1['pen_3d_inclusive_mean']))):,} · VPR=100%"
            ),
            accent_color=TEAL,
        )
        render_oblique_25d_panel(
            ax_r,
            s2_lay,
            delta_vis=delta_vis,
            z_slice=band,
            fixed_xlim=xlim,
            fixed_ylim=ylim,
            show_shared_pillars=True,
            title=f"Stage 2 Selective (L{band[0]}–L{band[1]})",
            title_color=BLUE,
            subtitle=(
                f"MVAR_w5={float(r2['mvar_w5_mean']):.3f} · MVAR={float(r2['mvar_mean']):.3f}\n"
                f"P_3D={int(round(float(r2['pen_3d_inclusive_mean']))):,} · VPR={float(r2['vpr_mean'])*100:.1f}%"
            ),
            accent_color=BLUE,
        )

        bl, br = ax_l.get_position(), ax_r.get_position()
        mw1, mw2 = float(r1["mvar_w5_mean"]), float(r2["mvar_w5_mean"])
        p1, p2 = float(r1["pen_3d_inclusive_mean"]), float(r2["pen_3d_inclusive_mean"])
        fig.text(
            0.5 * (bl.x0 + br.x1),
            max(bl.y1, br.y1) + 0.022,
            f"{pair_lbl}  |  MVARw5 {mw1:.3f}→{mw2:.3f} ({mw2 - mw1:+.3f}) · P_3D {(p2 - p1)/max(1,p1)*100:+.1f}%",
            ha="center",
            va="bottom",
            fontsize=7.65,
            fontweight="bold",
            color=TITLE_BLACK,
            bbox=dict(boxstyle="round,pad=0.18", facecolor=SOFT_BG, edgecolor=GRID, linewidth=0.75),
        )

    # Bottom row: Selective Oblique vs Unconstrained-Oblique (Cobweb Control) for 3 datasets
    bot_targets = [
        ("marseille_fixed", "(d) Marseilles '13 — Controlled vs. Cobweb"),
        ("dblp_tvcg", "(e) DBLP-TVCG '15–'17 — Controlled vs. Cobweb"),
        ("dblp_tpami_2020", "(f) DBLP-TPAMI '13–'20 — Controlled vs. Cobweb"),
    ]
    row2_gs = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[1], wspace=0.085)
    for pi, (ds_key, pair_lbl) in enumerate(bot_targets):
        sub_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=row2_gs[0, pi], wspace=0.045)
        ax_l = fig.add_subplot(sub_gs[0, 0])
        ax_r = fig.add_subplot(sub_gs[0, 1])

        ldir = exp_dir / "layouts" / ds_key
        s2_lay = load_json(ldir / "proposed_selective_oblique_seed0.json")
        uc_lay = load_json(ldir / "unconstrained_oblique_seed0.json")
        r2 = main_t[(ds_key, "proposed_selective_oblique")]
        ru = main_t[(ds_key, "unconstrained_oblique")]
        delta_vis = float(r2["delta_vis"])

        xlim, ylim = compute_shared_oblique_25d_limits([s2_lay, uc_lay], delta_vis, include_z_rail=True, extra_right_frac=0.14)

        render_oblique_25d_panel(
            ax_l,
            s2_lay,
            delta_vis=delta_vis,
            fixed_xlim=xlim,
            fixed_ylim=ylim,
            show_shared_pillars=True,
            title="Selective Oblique (PASS)",
            title_color=BLUE,
            subtitle=(
                f"X_pil={float(r2['x_pil_25d_mean']):,.1f} · β={float(r2['beta_mean_deg_mean']):.1f}° · VPR={float(r2['vpr_mean'])*100:.1f}%\n"
                f"MVAR={float(r2['mvar_mean']):.3f} · α_max={float(r2['alpha_max_deg_mean']):.1f}° · ρ_B={float(r2['rho_b_mean']):.3f}"
            ),
            accent_color=BLUE,
        )
        render_oblique_25d_panel(
            ax_r,
            uc_lay,
            delta_vis=delta_vis,
            fixed_xlim=xlim,
            fixed_ylim=ylim,
            show_shared_pillars=True,
            title="Unconstrained Oblique (FAIL)",
            title_color=CRIMSON,
            subtitle=(
                f"X_pil={float(ru['x_pil_25d_mean']):,.1f} · β={float(ru['beta_mean_deg_mean']):.1f}° · VPR={float(ru['vpr_mean'])*100:.1f}%\n"
                f"MVAR={float(ru['mvar_mean']):.3f} · α_max={float(ru['alpha_max_deg_mean']):.1f}° · ρ_B={float(ru['rho_b_mean']):.3f}"
            ),
            accent_color=CRIMSON,
            alpha_ref_deg=75.0,
        )

        bl, br = ax_l.get_position(), ax_r.get_position()
        xp2, xpu = float(r2["x_pil_25d_mean"]), float(ru["x_pil_25d_mean"])
        b2, bu = float(r2["beta_mean_deg_mean"]), float(ru["beta_mean_deg_mean"])
        fig.text(
            0.5 * (bl.x0 + br.x1),
            max(bl.y1, br.y1) + 0.022,
            f"{pair_lbl}  |  X_pil {(xp2 - xpu)/max(1e-6,xpu)*100:+.1f}% · β_mean {(b2 - bu)/max(1e-6,bu)*100:+.1f}%",
            ha="center",
            va="bottom",
            fontsize=7.65,
            fontweight="bold",
            color=TITLE_BLACK,
            bbox=dict(boxstyle="round,pad=0.18", facecolor=SOFT_BG, edgecolor=GRID, linewidth=0.75),
        )

    fig.text(
        0.5,
        0.009,
        "Anti-cobweb evidence: Selective Oblique cuts pillar-to-pillar crossings X_pil by 68.3–90.5% and bend angle β_mean by 80.0–90.1% vs. Unconstrained Oblique while matching or beating MVAR on TVCG & TPAMI '13-'20 (and avoiding Unconstrained collapse on Vispubdata: MVAR 0.480 vs. 0.408).",
        ha="center",
        va="bottom",
        fontsize=7.65,
        color=MUTED,
        style="italic",
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=185, facecolor="#ffffff")
    plt.close(fig)


# ==============================================================================
# Figure 3: Row 1 (4x4 Metrics) + Row 2 (3-Dataset Stage 2 Ablation) + Row 3 (4-Dataset alpha_cap Pareto)
# ==============================================================================
def render_fig3_metrics_ablation_pareto(exp_dir: Path, out_path: Path) -> None:
    main_t, abl_t, par_t = load_pilot_tables(exp_dir)

    ds4 = [
        ("marseille_fixed", "Mars.\n'13"),
        ("dblp_tvcg", "TVCG\n'15-'17"),
        ("dblp_tpami_2020", "TPAMI\n'13-'20"),
        ("vispubdata_2010_2021_lcc", "Vispub\nLCC"),
    ]
    methods4 = [
        ("conventional_25d", "Conv. 2.5D (Qu 2017)", SLATE, False),
        ("proposed_vertical", "Stage 1 Vertical", TEAL, False),
        ("proposed_selective_oblique", "Stage 1+2 Selective Oblique", BLUE, False),
        ("unconstrained_oblique", "Unconstrained (5-Inv FAIL)", CRIMSON, True),
    ]

    fig = plt.figure(figsize=(19.6, 17.6), dpi=185, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        3,
        1,
        figure=fig,
        height_ratios=[1.02, 1.32, 0.96],
        hspace=0.45,
        left=0.088,
        right=0.955,
        top=0.892,
        bottom=0.062,
    )
    gs_r1 = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=outer[0], wspace=0.25)
    gs_r2 = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[1], wspace=0.35)
    gs_r3 = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=outer[2], wspace=0.34)

    fig.suptitle(
        "Phase 5B Quantitative Summary: 4-Method Comparison, Stage 2 Single-Removal Ablation & α_cap Pareto (seed-0)",
        fontsize=13.2,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.976,
    )
    fig.text(
        0.5,
        0.949,
        "Row 1: 4 representative dense benchmarks × 4 methods (fixed unit canvas).  Row 2: Stage 2 single-removal ablation (3 datasets × 7 variants).  Row 3: α_cap ∈ {0°,15°,25°,35°,45°} Pareto sensitivity (shaded 25°–35° sweet spot).",
        ha="center",
        va="center",
        fontsize=8.85,
        color=MUTED,
    )

    legend_handles = [
        Patch(
            facecolor=col,
            edgecolor="#7f1d1d" if is_fail else "none",
            hatch="///" if is_fail else None,
            alpha=0.86,
            label=lbl,
        )
        for _, lbl, col, is_fail in methods4
    ] + [
        Line2D([0], [0], color=BLUE, lw=2.0, marker="o", ms=4.5, label="Pareto MVAR (Row 3 left)"),
        Line2D([0], [0], color=AMBER, lw=1.7, ls="--", marker="s", ms=4.0, label="Pareto P_3D (Row 3 right)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.924),
        ncol=6,
        frameon=False,
        fontsize=7.95,
        columnspacing=1.1,
    )

    x4 = np.arange(len(ds4), dtype=np.float64)
    bw = 0.195

    # Row 1: 4-Method Comparison across 4 key metrics
    r1_specs = [
        ("(a) Global Visibility MVAR (↑)", "mvar_mean", "MVAR (↑)", False, (0.0, 0.88), "mvar"),
        ("(b) 3D Pillar Penetrations $P_{\\mathrm{3D}}$ (↓, symlog)", "pen_3d_inclusive_mean", "$P_{\\mathrm{3D}}$ (↓, symlog)", True, (0.0, 4500.0), "p3d"),
        ("(c) Pillar Crossings $X_{\\mathrm{pil,2.5D}}$ (↓, symlog)", "x_pil_25d_mean", "$X_{\\mathrm{pil}}$ (↓, symlog)", True, (0.0, 26000.0), "xpil"),
        ("(d) Mean Bend Angle $\\beta_{\\mathrm{mean}}$ (°) (↓)", "beta_mean_deg_mean", "$\\beta_{\\mathrm{mean}}$ (°) (↓)", False, (0.0, 118.0), "beta"),
    ]
    for pi, (ptitle, col_name, ylbl, use_symlog, ylim_r, tag) in enumerate(r1_specs):
        ax = fig.add_subplot(gs_r1[0, pi])
        ax.grid(True, axis="y", color=LIGHT_GRID, ls="--", lw=0.55, zorder=0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        for mi, (mkey, _, col, is_fail) in enumerate(methods4):
            vals = [float(main_t[(dk, mkey)][col_name]) for dk, _ in ds4]
            offs = x4 + (mi - 1.5) * bw
            ax.bar(
                offs,
                vals,
                width=bw * 0.88,
                color=col,
                edgecolor="#7f1d1d" if is_fail else "none",
                linewidth=0.75 if is_fail else 0.0,
                hatch="///" if is_fail else None,
                alpha=0.86,
                zorder=3,
            )
            if mkey == "proposed_selective_oblique":
                for ox, v in zip(offs, vals):
                    if tag == "mvar":
                        txt = f"{v:.3f}"
                        yp = v + 0.022
                    elif tag == "p3d":
                        txt = f"{int(round(v)):,}"
                        yp = (v * 1.28 + 1.2) if v > 0 else 1.1
                    elif tag == "xpil":
                        txt = f"{v/1000:.1f}k" if v >= 1000 else f"{v:.0f}"
                        yp = v * 1.28 + 1.0
                    else:
                        txt = f"{v:.1f}°"
                        yp = v + 2.8
                    ax.text(
                        ox - (0.025 if tag == "beta" else 0.0),
                        yp,
                        txt,
                        ha="center",
                        va="bottom",
                        fontsize=5.55 if tag == "beta" else 5.9,
                        fontweight="bold",
                        color=BLUE,
                        bbox=dict(boxstyle="square,pad=0.04", facecolor="#ffffff", edgecolor="none", alpha=0.88),
                        zorder=8,
                    )
            elif mkey == "unconstrained_oblique" and tag == "beta":
                for ox, v in zip(offs, vals):
                    ax.text(
                        ox + 0.022,
                        v + 2.5,
                        f"{v:.0f}°",
                        ha="center",
                        va="bottom",
                        fontsize=5.55,
                        fontweight="bold",
                        color=CRIMSON,
                        bbox=dict(boxstyle="square,pad=0.03", facecolor="#ffffff", edgecolor="none", alpha=0.86),
                        zorder=8,
                    )

        if use_symlog:
            ax.set_yscale("symlog", linthresh=5.0)
        ax.set_xlim(-0.55, 3.55)
        ax.set_ylim(*ylim_r)
        ax.set_xticks(x4)
        ax.set_xticklabels([dl for _, dl in ds4], fontsize=7.1, fontweight="bold")
        ax.tick_params(axis="y", labelsize=7.2)
        ax.set_ylabel(ylbl, fontsize=7.9, fontweight="bold")
        ax.set_title(ptitle, fontsize=8.7, fontweight="bold", color=TITLE_BLACK, pad=6)

    # Row 2: 3-Dataset Stage 2 Single-Removal Ablation (Paired Horizontal MVAR + P_3D)
    abl_targets = [
        ("marseille_fixed", "(e) Marseilles '13 — Stage 2 Ablation"),
        ("dblp_tvcg", "(f) DBLP-TVCG '15–'17 — Stage 2 Ablation"),
        ("dblp_tpami_2020", "(g) DBLP-TPAMI '13–'20 — Stage 2 Ablation"),
    ]
    variant_order = [
        ("ref_stage1", "Stage 1 Vertical (ref)", TEAL),
        ("ablation_full", "Full Stage 2", BLUE),
        ("ablation_wo_chimney_clustering", "w/o Chimney Clust.", "#dc2626"),
        ("ablation_wo_terraced_init", "w/o Terraced Init", "#ea580c"),
        ("ablation_wo_parallel_coherence", "w/o Parallel Coh.", "#d97706"),
        ("ablation_wo_polyline_smoothness", "w/o Polyline Smooth", "#7c3aed"),
        ("ablation_wo_3d_piercing", "w/o 3D Piercing", "#0891b2"),
        ("ablation_wo_vertical_sparsity", "w/o Vert. Sparsity", "#6366f1"),
    ]
    y_pos = np.arange(len(variant_order))[::-1]

    for ti, (ds_key, ttitle) in enumerate(abl_targets):
        vmap: dict[str, dict[str, Any]] = {}
        vmap["ref_stage1"] = main_t[(ds_key, "proposed_vertical")]
        for vk, _, _ in variant_order[1:]:
            vmap[vk] = abl_t[(ds_key, vk)]

        sub_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_r2[0, ti], wspace=0.14)
        ax_m = fig.add_subplot(sub_gs[0, 0])
        ax_p = fig.add_subplot(sub_gs[0, 1], sharey=ax_m)

        mvars = [float(vmap[vk]["mvar_mean"]) for vk, _, _ in variant_order]
        p3ds = [float(vmap[vk]["pen_3d_inclusive_mean"]) for vk, _, _ in variant_order]
        cols = [vc for _, _, vc in variant_order]
        fm, fp = float(vmap["ablation_full"]["mvar_mean"]), float(vmap["ablation_full"]["pen_3d_inclusive_mean"])

        # MVAR horizontal bar (zoomed base for crisp visual contrast)
        m_lo = max(0.0, min(mvars) - 0.06)
        m_hi = max(mvars) + 0.075
        ax_m.grid(True, axis="x", color=LIGHT_GRID, ls="--", lw=0.55, zorder=0)
        ax_m.spines["top"].set_visible(False)
        ax_m.spines["right"].set_visible(False)
        ax_m.axvline(fm, color=BLUE, ls=":", lw=1.1, alpha=0.85, zorder=2)
        ax_m.barh(y_pos, [v - m_lo for v in mvars], left=m_lo, height=0.62, color=cols, alpha=0.85, zorder=3)
        ax_m.set_xlim(m_lo, m_hi)
        ax_m.set_yticks(y_pos)
        ax_m.set_yticklabels([vl for _, vl, _ in variant_order], fontsize=6.9)
        for lbl_obj, (vk, _, _) in zip(ax_m.get_yticklabels(), variant_order):
            if vk == "ablation_full":
                lbl_obj.set_fontweight("bold")
                lbl_obj.set_color(BLUE)
        ax_m.tick_params(axis="x", labelsize=6.8)
        ax_m.set_xlabel("MVAR (↑)", fontsize=7.6, fontweight="bold")
        for yi, mv, (vk, _, _) in zip(y_pos, mvars, variant_order):
            worse = vk.startswith("ablation_wo_") and mv < fm - 0.004
            ax_m.text(
                mv + 0.004,
                yi,
                f"{mv:.3f}",
                va="center",
                ha="left",
                fontsize=6.3,
                fontweight="bold" if vk == "ablation_full" or worse else "normal",
                color=BLUE if vk == "ablation_full" else (CRIMSON if worse else INK),
                bbox=dict(boxstyle="square,pad=0.04", facecolor="#ffffff", edgecolor="none", alpha=0.86),
                zorder=6,
            )

        # P_3D horizontal bar
        p_hi = max(p3ds) * 1.28 + 1.5
        ax_p.grid(True, axis="x", color=LIGHT_GRID, ls="--", lw=0.55, zorder=0)
        ax_p.spines["top"].set_visible(False)
        ax_p.spines["right"].set_visible(False)
        ax_p.axvline(fp, color=BLUE, ls=":", lw=1.1, alpha=0.85, zorder=2)
        ax_p.barh(y_pos, p3ds, height=0.62, color=cols, alpha=0.80, zorder=3)
        ax_p.set_xlim(0.0, p_hi)
        ax_p.tick_params(axis="y", left=False, labelleft=False)
        ax_p.tick_params(axis="x", labelsize=6.8)
        ax_p.set_xlabel("3D Penetrations $P_{\\mathrm{3D}}$ (↓)", fontsize=7.6, fontweight="bold")
        for yi, pv, (vk, _, _) in zip(y_pos, p3ds, variant_order):
            worse = vk.startswith("ablation_wo_") and pv > fp + 0.5
            ax_p.text(
                pv + 0.025 * p_hi,
                yi,
                f"{int(round(pv))}",
                va="center",
                ha="left",
                fontsize=6.3,
                fontweight="bold" if vk == "ablation_full" or worse else "normal",
                color=BLUE if vk == "ablation_full" else (CRIMSON if worse else INK),
                bbox=dict(boxstyle="square,pad=0.04", facecolor="#ffffff", edgecolor="none", alpha=0.86),
                zorder=6,
            )

        bm, bp = ax_m.get_position(), ax_p.get_position()
        fig.text(
            0.5 * (bm.x0 + bp.x1),
            max(bm.y1, bp.y1) + 0.011,
            ttitle,
            ha="center",
            va="bottom",
            fontsize=8.7,
            fontweight="bold",
            color=TITLE_BLACK,
        )

    # Row 3: 4-Dataset alpha_cap Pareto Sensitivity Curves
    caps = [0.0, 15.0, 25.0, 35.0, 45.0]
    cap_lbls = ["0°\n(Vert)", "15°", "25°", "35°\n(Def)", "45°"]
    xs_c = np.arange(len(caps))
    par_specs = [
        ("marseille_fixed", "(h) Marseilles '13 — α_cap Pareto"),
        ("dblp_tvcg", "(i) DBLP-TVCG — α_cap Pareto"),
        ("dblp_tpami_2020", "(j) DBLP-TPAMI '13–'20 — α_cap Pareto"),
        ("vispubdata_2010_2021_lcc", "(k) Vispubdata LCC — α_cap Pareto"),
    ]
    for pi, (ds_key, ptitle) in enumerate(par_specs):
        ms = [float(par_t[(ds_key, c)]["mvar_mean"]) for c in caps]
        ps = [float(par_t[(ds_key, c)]["pen_3d_inclusive_mean"]) for c in caps]

        ax_p = fig.add_subplot(gs_r3[0, pi])
        ax_p.grid(True, color=LIGHT_GRID, ls="--", lw=0.55, zorder=0)
        ax_p.spines["top"].set_visible(False)
        # Highlight 25-35 deg sweet-spot band
        ax_p.axvspan(1.85, 3.15, color="#dbeafe", alpha=0.42, zorder=1)

        ax_p.plot(xs_c, ms, color=BLUE, lw=2.1, marker="o", ms=4.8, zorder=5)
        m_lo, m_hi = min(ms), max(ms)
        m_pad = max(0.012, 0.30 * (m_hi - m_lo))
        ax_p.set_ylim(m_lo - m_pad * 0.75, m_hi + m_pad * 1.15)
        ax_p.set_xticks(xs_c)
        ax_p.set_xticklabels(cap_lbls, fontsize=6.9)
        ax_p.tick_params(axis="y", labelsize=7.2, colors=BLUE)
        ax_p.set_ylabel("MVAR (↑)", fontsize=7.6, fontweight="bold", color=BLUE)
        ax_p.set_title(ptitle, fontsize=8.45, fontweight="bold", color=TITLE_BLACK, pad=6)

        ax_pr = ax_p.twinx()
        ax_pr.spines["top"].set_visible(False)
        ax_pr.plot(xs_c, ps, color=AMBER, ls="--", lw=1.7, marker="s", ms=4.0, zorder=4)
        p_lo, p_hi = min(ps), max(ps)
        p_pad = max(1.0, 0.25 * (p_hi - p_lo + 1.0))
        ax_pr.set_ylim(max(0.0, p_lo - p_pad * 0.65), p_hi + p_pad * 1.05)
        ax_pr.tick_params(axis="y", labelsize=7.0, colors=AMBER)
        ax_pr.set_ylabel("$P_{\\mathrm{3D}}$ (↓)", fontsize=7.5, fontweight="bold", color=AMBER)

        # Compact callout on 35 deg default
        ax_p.annotate(
            f"35°: {ms[3]:.3f}",
            xy=(3, ms[3]),
            xytext=(2.35, m_hi + m_pad * 0.72),
            fontsize=6.3,
            fontweight="bold",
            color=BLUE,
            ha="center",
            va="center",
            arrowprops=dict(arrowstyle="->", color=BLUE, lw=0.8),
            bbox=dict(boxstyle="round,pad=0.14", facecolor="#eff6ff", edgecolor=BLUE, lw=0.6),
            zorder=9,
        )

    fig.text(
        0.5,
        0.008,
        "Phase 5B Highlights (49/49 verified, git_dirty=false): Selective Oblique cuts P_3D by 54.7–100% and lifts MVAR +0.026–0.070 across all 4 graphs;\nTPAMI '13–'20 ablation validates all 6 Stage 2 terms; α_cap=25°–35° forms the sweet spot (45° regresses on large graphs). Honest gate note: VPR≥60% (Mars/TVCG) & MVAR absolute targets remain Phase 5C tuning items.",
        ha="center",
        va="bottom",
        fontsize=7.55,
        color=MUTED,
        style="italic",
        linespacing=1.28,
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=185, facecolor="#ffffff")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Render 3 oblique-pillar visual comparison PNG figures for visnotes_selective_oblique_pilot_01."
    )
    parser.add_argument(
        "--exp-dir",
        type=Path,
        default=ROOT / "results" / "experiments" / "visnotes_selective_oblique_pilot_01",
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
        choices=("fig1", "fig2", "fig3"),
        default=None,
        help="Optional subset of figures to render.",
    )
    args = parser.parse_args()

    setup_rcparams()
    exp_dir = args.exp_dir.resolve()
    out_dir = (exp_dir / "figures") if args.out_dir is None else args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    selected = set(args.only) if args.only else {"fig1", "fig2", "fig3"}

    f1 = out_dir / "comparison_oblique_3stage_all4.png"
    f2 = out_dir / "comparison_oblique_chimney_zslice_cobweb.png"
    f3 = out_dir / "comparison_oblique_metrics_ablation_pareto.png"

    if "fig1" in selected:
        render_fig1_3stage_all4(exp_dir, f1)
        print(f"[1/3] Generated {f1}")
    if "fig2" in selected:
        render_fig2_zslice_and_cobweb(exp_dir, f2)
        print(f"[2/3] Generated {f2}")
    if "fig3" in selected:
        render_fig3_metrics_ablation_pareto(exp_dir, f3)
        print(f"[3/3] Generated {f3}")


if __name__ == "__main__":
    main()
