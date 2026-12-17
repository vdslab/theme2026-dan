#!/usr/bin/env python3
"""Fixed-Step WYSIWYG Visual Comparison Renderer for visnotes_z_driven_xy_01.

Addresses all Priority 1-2 findings from visual_readability_audit_20261217.md
and directly evaluates monochrome-blue vs. controlled multi-color readability:
  - Strict WYSIWYG elevation scale: uses the exact dataset-fixed delta_vis(K_ref)
    for every panel of the same dataset (zero K-confounding, zero eval-vs-render mismatch).
  - Eliminates full-polygon coral-red flooding; emphasizes crisp high-contrast outlines,
    depth-cued fill, shared vertices, vertical pillars, piercing rings, and displacement ghosts.
  - Generates 4 publication-grade PNG figures:
      1. figures/color_readability_comparison.png
      2. figures/overview_tvcg_4stage.png
      3. figures/overview_highlayer_compression_and_zslice.png
      4. figures/overview_all_regimes_and_pareto.png
"""

from __future__ import annotations

import argparse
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
import matplotlib.pyplot as plt
import numpy as np
from shapely.geometry import Point, Polygon

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_visibility import (
    PROJ_ELEVATION,
    canonical_z_step,
    evaluate_z_slice_window_visibility,
    extract_layers,
    projection_matrix,
)

RENDER_AZIMUTH = 45.0
RENDER_ELEVATION = PROJ_ELEVATION

INK = "#0f172a"
MUTED = "#475569"
GRID = "#cbd5e1"
PILLAR_COLOR = "#be123c"
PIERCE_COLOR = "#ea580c"
GHOST_VEC_COLOR = "#0284c7"

MONO_BLUE_CMAP = LinearSegmentedColormap.from_list(
    "mono_blue_depth",
    ["#1e40af", "#2563eb", "#3b82f6", "#60a5fa", "#93c5fd"],
)
LAYER_MULTI_CMAP = LinearSegmentedColormap.from_list(
    "layer_soft_multi",
    ["#0d9488", "#0284c7", "#3b82f6", "#6366f1", "#a855f7", "#d97706"],
)
PASTEL_FILLS = (
    "#60a5fa",
    "#34d399",
    "#fbbf24",
    "#f472b6",
    "#a78bfa",
    "#22d3ee",
    "#fb923c",
    "#84cc16",
)
PASTEL_EDGES = (
    "#1e3a8a",
    "#065f46",
    "#92400e",
    "#9d174d",
    "#5b21b6",
    "#155e75",
    "#9a3412",
    "#3f6212",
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


def face_color_style(
    color_mode: str,
    edge_idx: int,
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
        t = (float(layer_val) / float(max(1, k_count - 1))) if k_count > 1 else 0.5
    if color_mode == "mono_blue":
        fc = MONO_BLUE_CMAP(0.12 + 0.78 * t)
        ec = to_rgba("#0f2a6b", edge_alpha)
        return (fc[0], fc[1], fc[2], fill_alpha), ec
    if color_mode == "layer_multi":
        fc = LAYER_MULTI_CMAP(t)
        ec = (max(0.0, fc[0] * 0.45), max(0.0, fc[1] * 0.45), max(0.0, fc[2] * 0.45), edge_alpha)
        return (fc[0], fc[1], fc[2], fill_alpha), ec
    # edge_pastel: distinct low-saturation pastel fills with crisp dark borders.
    slot = (edge_idx * 3 + layer_val) % len(PASTEL_FILLS)
    fc = to_rgba(PASTEL_FILLS[slot], fill_alpha)
    ec = to_rgba(PASTEL_EDGES[slot], edge_alpha)
    return fc, ec


def render_25d_panel(
    ax: plt.Axes,
    data: dict[str, Any],
    *,
    ref_data: dict[str, Any] | None = None,
    delta_vis: float,
    planar_2d: bool = False,
    color_mode: str = "mono_blue",
    z_slice: tuple[int, int] | None = None,
    framing: str = "full",
    crop_box_xy: tuple[float, float, float, float] | None = None,
    show_pillars: bool = True,
    show_piercings: bool = True,
    show_disp_ghosts: bool = False,
    fixed_xlim: tuple[float, float] | None = None,
    fixed_ylim: tuple[float, float] | None = None,
    title: str = "",
    subtitle: str = "",
) -> tuple[tuple[float, float], tuple[float, float]]:
    """Render a WYSIWYG 2.5D hypergraph panel using the exact fixed step delta_vis."""
    base_ref = ref_data if ref_data is not None else data
    center, span = ref_norm_params(base_ref)
    nodes = data["nodes"]
    edges = data["hyperedges"]
    node_idx = {n["id"]: i for i, n in enumerate(nodes)}
    xy_raw = np.asarray([(float(n["x"]), float(n["y"])) for n in nodes], dtype=np.float64)
    xy_norm = (xy_raw - center) / span

    if planar_2d:
        layers = np.zeros(len(edges), dtype=np.int64)
        heights = np.zeros(1, dtype=np.float64)
        k_count = 1
    else:
        layers = extract_layers(data)
        heights = get_layer_heights(data, layers)
        k_count = max(1, len(heights))

    # Extract rings and filter by crop_box_xy if provided.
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
            if pts_n[:, 0].max() < bx0 or pts_n[:, 0].min() > bx1 or pts_n[:, 1].max() < by0 or pts_n[:, 1].min() > by1:
                continue
        lv = int(layers[e_idx])
        h_val = float(heights[lv]) if lv < len(heights) else float(lv)
        proj = project_pts(pts_n, h_val, delta_vis)
        face_records.append((e_idx, lv, pts_n, proj))

    # Sort back-to-front by layer height, then by screen-y descending (back to front).
    face_records.sort(key=lambda r: (r[1], -float(r[3][:, 1].mean()), r[0]))

    # Draw subtle z=0 plinth footprint.
    if len(xy_norm) > 0:
        if framing == "core" and crop_box_xy is None:
            x0, x1 = np.percentile(xy_norm[:, 0], [5, 95])
            y0, y1 = np.percentile(xy_norm[:, 1], [5, 95])
        elif crop_box_xy is not None:
            x0, y0, x1, y1 = crop_box_xy
        else:
            x0, x1 = float(xy_norm[:, 0].min()), float(xy_norm[:, 0].max())
            y0, y1 = float(xy_norm[:, 1].min()), float(xy_norm[:, 1].max())
        pad_x = max(0.03, 0.04 * (x1 - x0))
        pad_y = max(0.03, 0.04 * (y1 - y0))
        rect_n = np.array(
            [[x0 - pad_x, y0 - pad_y], [x1 + pad_x, y0 - pad_y], [x1 + pad_x, y1 + pad_y], [x0 - pad_x, y1 + pad_y]],
            dtype=np.float64,
        )
        base_proj = project_pts(rect_n, 0.0, delta_vis)
        ax.add_patch(
            plt.Polygon(
                base_proj,
                closed=True,
                facecolor="#f1f5f9",
                edgecolor="#cbd5e1",
                linewidth=0.8,
                zorder=1,
            )
        )
        # Thinned horizontal layer reference frames for depth perception.
        if not planar_2d and k_count >= 2:
            if z_slice is not None:
                ref_layers = [z_slice[0], min(k_count - 1, z_slice[1])]
            else:
                step_l = max(1, (k_count - 1) // 4)
                ref_layers = sorted(set(list(range(0, k_count, step_l)) + [k_count - 1]))
            for rl in ref_layers:
                if rl == 0:
                    continue
                h_r = float(heights[rl])
                fp = project_pts(rect_n, h_r, delta_vis)
                is_slice_edge = z_slice is not None and rl in (z_slice[0], z_slice[1])
                ax.plot(
                    np.append(fp[:, 0], fp[0, 0]),
                    np.append(fp[:, 1], fp[0, 1]),
                    color="#94a3b8" if is_slice_edge else "#e2e8f0",
                    lw=0.85 if is_slice_edge else 0.55,
                    ls="--" if is_slice_edge else ":",
                    zorder=1.5,
                )

    # Separate ghost faces (outside z_slice) and active faces.
    ghost_verts: list[np.ndarray] = []
    active_verts: list[np.ndarray] = []
    active_fc: list[tuple[float, float, float, float]] = []
    active_ec: list[tuple[float, float, float, float]] = []

    dense = len(face_records) > 250 and z_slice is None and crop_box_xy is None
    fill_alpha = 0.16 if dense else (0.28 if z_slice is not None else 0.24)
    edge_alpha = 0.72 if dense else 0.92
    edge_lw = 0.65 if dense else (1.10 if (z_slice is not None or crop_box_xy is not None) else 0.85)

    for e_idx, lv, _, proj in face_records:
        if z_slice is not None and not (z_slice[0] <= lv <= z_slice[1]):
            ghost_verts.append(proj)
        else:
            fc, ec = face_color_style(
                color_mode, e_idx, lv, k_count,
                fill_alpha=fill_alpha, edge_alpha=edge_alpha, z_slice=z_slice,
            )
            active_verts.append(proj)
            active_fc.append(fc)
            active_ec.append(ec)

    if ghost_verts:
        ax.add_collection(
            PolyCollection(
                ghost_verts,
                facecolors=[to_rgba("#94a3b8", 0.035)],
                edgecolors=[to_rgba("#94a3b8", 0.14)],
                linewidths=0.35,
                zorder=2,
            )
        )
    if active_verts:
        ax.add_collection(
            PolyCollection(
                active_verts,
                facecolors=active_fc,
                edgecolors=active_ec,
                linewidths=edge_lw,
                zorder=4,
            )
        )

    # Vertical pillars for shared vertices and piercing warning rings.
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
                # Only show pillars intersecting the active Z-slice band.
                if hi < z_slice[0] or lo > z_slice[1]:
                    continue
                lo_draw = max(lo, z_slice[0])
                hi_draw = min(hi, z_slice[1])
            else:
                lo_draw, hi_draw = lo, hi
            if lo_draw < hi_draw:
                p_lo = project_pts(pt_n[None, :], float(heights[lo_draw]), delta_vis)[0]
                p_hi = project_pts(pt_n[None, :], float(heights[hi_draw]), delta_vis)[0]
                pillar_segs.append(np.vstack([p_lo, p_hi]))
                active_node_pts.append(p_lo)
                active_node_pts.append(p_hi)

        if show_pillars and pillar_segs:
            p_alpha = 0.22 if dense else (0.55 if z_slice is not None or crop_box_xy is not None else 0.32)
            p_lw = 0.45 if dense else (0.85 if z_slice is not None or crop_box_xy is not None else 0.60)
            ax.add_collection(
                LineCollection(
                    pillar_segs,
                    colors=to_rgba(PILLAR_COLOR, p_alpha),
                    linewidths=p_lw,
                    zorder=5,
                )
            )
        if active_node_pts and not dense:
            pts_arr = np.asarray(active_node_pts, dtype=np.float64)
            ax.scatter(
                pts_arr[:, 0], pts_arr[:, 1],
                s=6.0 if (z_slice is not None or crop_box_xy is not None) else 3.5,
                c="#1e293b", alpha=0.65, linewidths=0.0, zorder=6,
            )

        # Piercing warning rings on active faces.
        if show_piercings and not dense:
            ring_pts: list[np.ndarray] = []
            # Build polygons in normalized XY for active faces.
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
            if ring_pts:
                rp_arr = np.asarray(ring_pts, dtype=np.float64)
                ax.scatter(
                    rp_arr[:, 0], rp_arr[:, 1],
                    s=26.0, facecolors="none", edgecolors=PIERCE_COLOR, linewidths=1.2, zorder=7,
                )

    # Optional bounded displacement ghost vectors from ref_data -> data.
    if show_disp_ghosts and ref_data is not None:
        ref_map = {n["id"]: (float(n["x"]), float(n["y"])) for n in ref_data["nodes"]}
        ghost_segs: list[np.ndarray] = []
        for i, n in enumerate(nodes):
            rx, ry = ref_map[n["id"]]
            r_norm = np.array([(rx - center[0]) / span, (ry - center[1]) / span], dtype=np.float64)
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
            ax.add_collection(
                LineCollection(
                    ghost_segs,
                    colors=to_rgba(GHOST_VEC_COLOR, 0.85),
                    linewidths=1.25,
                    zorder=8,
                )
            )
            starts = np.asarray([s[0] for s in ghost_segs])
            ends = np.asarray([s[1] for s in ghost_segs])
            ax.scatter(starts[:, 0], starts[:, 1], s=10.0, c="#94a3b8", zorder=8.2)
            ax.scatter(ends[:, 0], ends[:, 1], s=14.0, c=GHOST_VEC_COLOR, zorder=8.5)

    # Compute consistent viewport limits.
    if fixed_xlim is not None and fixed_ylim is not None:
        ax.set_xlim(fixed_xlim)
        ax.set_ylim(fixed_ylim)
    else:
        all_pts_list = [base_proj] + [r[3] for r in face_records if (z_slice is None or z_slice[0] <= r[1] <= z_slice[1])]
        if not all_pts_list:
            all_pts_list = [np.zeros((1, 2))]
        all_pts = np.vstack(all_pts_list)
        xmin, xmax = float(all_pts[:, 0].min()), float(all_pts[:, 0].max())
        ymin, ymax = float(all_pts[:, 1].min()), float(all_pts[:, 1].max())
        dx = max(0.05, xmax - xmin)
        dy = max(0.05, ymax - ymin)
        ax.set_xlim(xmin - 0.05 * dx, xmax + 0.05 * dx)
        ax.set_ylim(ymin - 0.05 * dy, ymax + 0.06 * dy)

    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor("#e2e8f0")
        sp.set_linewidth(0.8)
    if title:
        ax.set_title(title, fontsize=9.8, fontweight="bold", color=INK, pad=6)
    if subtitle:
        ax.text(
            0.02, 0.02, subtitle, transform=ax.transAxes,
            fontsize=7.6, color=INK, va="bottom", ha="left",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#ffffff", edgecolor="#cbd5e1", alpha=0.92),
            zorder=10,
        )
    return ax.get_xlim(), ax.get_ylim()


def _shared_limits(
    layouts: list[dict[str, Any]],
    ref_data: dict[str, Any],
    delta_vis: float,
    *,
    framing: str = "full",
    crop_box_xy: tuple[float, float, float, float] | None = None,
    z_slice: tuple[int, int] | None = None,
) -> tuple[tuple[float, float], tuple[float, float]]:
    center, span = ref_norm_params(ref_data)
    pts_all: list[np.ndarray] = []
    for data in layouts:
        xy = (np.asarray([(float(n["x"]), float(n["y"])) for n in data["nodes"]], dtype=np.float64) - center) / span
        if crop_box_xy is not None:
            bx0, by0, bx1, by1 = crop_box_xy
            mask = (xy[:, 0] >= bx0) & (xy[:, 0] <= bx1) & (xy[:, 1] >= by0) & (xy[:, 1] <= by1)
            xy_use = xy[mask] if np.any(mask) else np.array([[bx0, by0], [bx1, by1]])
        elif framing == "core":
            x0, x1 = np.percentile(xy[:, 0], [5, 95])
            y0, y1 = np.percentile(xy[:, 1], [5, 95])
            xy_use = np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1]])
        else:
            xy_use = xy
        layers = extract_layers(data) if all("layer" in e for e in data["hyperedges"]) else np.zeros(len(data["hyperedges"]), dtype=np.int64)
        heights = get_layer_heights(data, layers)
        h_lo = float(heights[min(z_slice[0], len(heights) - 1)]) if z_slice is not None and len(heights) else 0.0
        h_hi = float(heights[min(z_slice[1], len(heights) - 1)]) if z_slice is not None and len(heights) else (float(heights[-1]) if len(heights) else 0.0)
        pts_all.append(project_pts(xy_use, h_lo, delta_vis))
        pts_all.append(project_pts(xy_use, h_hi, delta_vis))
    merged = np.vstack(pts_all)
    xmin, xmax = float(merged[:, 0].min()), float(merged[:, 0].max())
    ymin, ymax = float(merged[:, 1].min()), float(merged[:, 1].max())
    dx = max(0.05, xmax - xmin)
    dy = max(0.05, ymax - ymin)
    return (xmin - 0.05 * dx, xmax + 0.05 * dx), (ymin - 0.05 * dy, ymax + 0.07 * dy)


def _find_tvcg_zoom_box(data: dict[str, Any]) -> tuple[float, float, float, float]:
    """Select the densest central 35% XY window for local inspection."""
    center, span = ref_norm_params(data)
    node_idx = {n["id"]: i for i, n in enumerate(data["nodes"])}
    xy = (np.asarray([(float(n["x"]), float(n["y"])) for n in data["nodes"]], dtype=np.float64) - center) / span
    centroids = []
    for edge in data["hyperedges"]:
        ids = [node_idx[nid] for nid in edge["nodes"] if nid in node_idx]
        if len(set(ids)) >= 3:
            centroids.append(xy[ids].mean(axis=0))
    if not centroids:
        return (-0.25, -0.25, 0.25, 0.25)
    c_arr = np.asarray(centroids)
    cx, cy = float(np.median(c_arr[:, 0])), float(np.median(c_arr[:, 1]))
    return (cx - 0.18, cy - 0.18, cx + 0.18, cy + 0.18)


def render_fig1_color_comparison(res_dir: Path, fig_dir: Path) -> Path:
    """Compare Monochrome Blue vs. Layer-Coded Soft Multi-Color vs. Edge Pastel Multi-Color."""
    tvcg_raw = load_json(ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tvcg.json")
    tvcg_lay = load_json(res_dir / "cases" / "dblp_tvcg" / "proposed_z_xy_tau005" / "layout.json")
    tvcg_met = load_json(res_dir / "cases" / "dblp_tvcg" / "proposed_z_xy_tau005" / "metrics.json")

    mars_raw = load_json(ROOT / "experiments" / "visnotes_revision_01" / "data" / "marseille_fixed.json")
    mars_lay = load_json(res_dir / "cases" / "marseille_fixed" / "proposed_z_xy_tau005" / "layout.json")
    mars_met = load_json(res_dir / "cases" / "marseille_fixed" / "proposed_z_xy_tau005" / "metrics.json")

    tvcg_delta = float(tvcg_met["delta_vis"])
    mars_delta = float(mars_met["delta_vis"])
    z_crop = _find_tvcg_zoom_box(tvcg_raw)
    mars_zsw = evaluate_z_slice_window_visibility(mars_lay, layer_heights=mars_lay.get("layer_heights"), z_step_ratio=mars_delta, window_size=5)
    mars_band = (int(mars_zsw["densest_window_start"]), int(mars_zsw["densest_window_end"]))

    modes = (
        ("mono_blue", "Mode A: Monochrome Blue\n(Depth Luminance + Dark Navy Outline)"),
        ("layer_multi", "Mode B: Layer-Coded Soft Multi-Color\n(Teal→Blue→Indigo→Amber + Dark Outline)"),
        ("edge_pastel", "Mode C: Edge-Coded Pastel Multi-Color\n(8 Soft Pastels + High-Contrast Borders)"),
    )

    fig, axes = plt.subplots(3, 3, figsize=(15.5, 13.5), dpi=180)
    xlim_t, ylim_t = _shared_limits([tvcg_lay], tvcg_raw, tvcg_delta)
    xlim_tz, ylim_tz = _shared_limits([tvcg_lay], tvcg_raw, tvcg_delta, crop_box_xy=z_crop)
    xlim_m, ylim_m = _shared_limits([mars_lay], mars_raw, mars_delta, z_slice=mars_band)

    for col, (cmode, col_title) in enumerate(modes):
        render_25d_panel(
            axes[0, col], tvcg_lay, ref_data=tvcg_raw, delta_vis=tvcg_delta, color_mode=cmode,
            fixed_xlim=xlim_t, fixed_ylim=ylim_t,
            title=col_title,
            subtitle=f"DBLP-TVCG Full (K={tvcg_met['adaptive']['used_layer_count']}, δ={tvcg_delta:.4f})",
        )
        render_25d_panel(
            axes[1, col], tvcg_lay, ref_data=tvcg_raw, delta_vis=tvcg_delta, color_mode=cmode,
            crop_box_xy=z_crop, fixed_xlim=xlim_tz, fixed_ylim=ylim_tz,
            title=f"DBLP-TVCG Local Zoom ({cmode})",
            subtitle="Same XY window + pillars & pierce rings",
        )
        render_25d_panel(
            axes[2, col], mars_lay, ref_data=mars_raw, delta_vis=mars_delta, color_mode=cmode,
            z_slice=mars_band, fixed_xlim=xlim_m, fixed_ylim=ylim_m,
            title=f"Marseilles '13 Densest 5-Layer Z-Slice L{mars_band[0]}–L{mars_band[1]}",
            subtitle=f"WYSIWYG δ={mars_delta:.4f} | Window MVAR={mars_zsw['densest_window_mvar']:.3f}",
        )

    fig.suptitle(
        "Polygon Color Encoding Readability Comparison (Fixed-Step WYSIWYG, Zero Red Flooding)",
        fontsize=13, fontweight="bold", y=0.992,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.975])
    out = fig_dir / "color_readability_comparison.png"
    fig.savefig(out, dpi=180)
    plt.close(fig)
    return out


def render_fig2_tvcg_4stage(res_dir: Path, fig_dir: Path, color_mode: str = "mono_blue") -> Path:
    """DBLP-TVCG 4-stage comparison (2D, Legacy, Fixed-XY tau=0, Z-BoundedXY tau>0) + local zoom + ghosts."""
    raw = load_json(ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tvcg.json")
    leg_lay = load_json(res_dir / "cases" / "dblp_tvcg" / "legacy_4dir" / "layout.json")
    leg_met = load_json(res_dir / "cases" / "dblp_tvcg" / "legacy_4dir" / "metrics.json")
    fix_lay = load_json(res_dir / "cases" / "dblp_tvcg" / "proposed_fixed_xy" / "layout.json")
    fix_met = load_json(res_dir / "cases" / "dblp_tvcg" / "proposed_fixed_xy" / "metrics.json")
    # Pick best between tau=0.05 and tau=0.08 if available.
    z_tag = "proposed_z_xy_tau008" if (res_dir / "cases" / "dblp_tvcg" / "proposed_z_xy_tau008" / "layout.json").is_file() else "proposed_z_xy_tau005"
    zxy_lay = load_json(res_dir / "cases" / "dblp_tvcg" / z_tag / "layout.json")
    zxy_met = load_json(res_dir / "cases" / "dblp_tvcg" / z_tag / "metrics.json")

    delta_vis = float(fix_met["delta_vis"])
    z_crop = _find_tvcg_zoom_box(raw)
    xlim_f, ylim_f = _shared_limits([leg_lay, fix_lay, zxy_lay], raw, delta_vis)
    xlim_z, ylim_z = _shared_limits([leg_lay, fix_lay, zxy_lay], raw, delta_vis, crop_box_xy=z_crop)

    fig = plt.figure(figsize=(17.0, 9.2), dpi=180)
    gs = gridspec.GridSpec(2, 4, height_ratios=[1.05, 1.0], hspace=0.22, wspace=0.12)

    ax00 = fig.add_subplot(gs[0, 0])
    ax01 = fig.add_subplot(gs[0, 1])
    ax02 = fig.add_subplot(gs[0, 2])
    ax03 = fig.add_subplot(gs[0, 3])
    ax10 = fig.add_subplot(gs[1, 0])
    ax11 = fig.add_subplot(gs[1, 1])
    ax12 = fig.add_subplot(gs[1, 2])
    ax13 = fig.add_subplot(gs[1, 3])

    render_25d_panel(
        ax00, raw, ref_data=raw, delta_vis=delta_vis, planar_2d=True, color_mode=color_mode,
        fixed_xlim=xlim_f, fixed_ylim=ylim_f, show_pillars=False, show_piercings=False,
        title="(a) 2D Planar Input (z=0)",
        subtitle=f"|F|=361, |C|=973 (|C_W0|=634, 65.2%)",
    )
    render_25d_panel(
        ax01, leg_lay, ref_data=raw, delta_vis=delta_vis, color_mode=color_mode,
        fixed_xlim=xlim_f, fixed_ylim=ylim_f,
        title="(b) Legacy-4Dir (τ=0, Uniform Z)",
        subtitle=(
            f"K={leg_met['adaptive']['used_layer_count']} | MVAR={leg_met['adaptive']['mvar']:.3f} "
            f"CVR80={leg_met['adaptive']['cvr80']:.3f} SOP50={leg_met['adaptive']['sop50']} P={leg_met['adaptive']['penetration_count']}"
        ),
    )
    render_25d_panel(
        ax02, fix_lay, ref_data=raw, delta_vis=delta_vis, color_mode=color_mode,
        fixed_xlim=xlim_f, fixed_ylim=ylim_f,
        title="(c) Proposed-FixedXY (τ=0, Adaptive Z)",
        subtitle=(
            f"K={fix_met['adaptive']['used_layer_count']} | MVAR={fix_met['adaptive']['mvar']:.3f} "
            f"CVR80={fix_met['adaptive']['cvr80']:.3f} SOP50={fix_met['adaptive']['sop50']} P={fix_met['adaptive']['penetration_count']}"
        ),
    )
    render_25d_panel(
        ax03, zxy_lay, ref_data=raw, delta_vis=delta_vis, color_mode=color_mode,
        fixed_xlim=xlim_f, fixed_ylim=ylim_f,
        title=f"(d) Proposed-ZBoundedXY (τ={zxy_met['tau']:.2f})",
        subtitle=(
            f"K={zxy_met['adaptive']['used_layer_count']} (ω={zxy_met['omega']}) | MVAR={zxy_met['adaptive']['mvar']:.3f} "
            f"CVR80={zxy_met['adaptive']['cvr80']:.3f} SOP50={zxy_met['adaptive']['sop50']} P={zxy_met['adaptive']['penetration_count']}"
        ),
    )

    # Bottom row: local zooms + displacement ghost + bar summary.
    render_25d_panel(
        ax10, leg_lay, ref_data=raw, delta_vis=delta_vis, color_mode=color_mode,
        crop_box_xy=z_crop, fixed_xlim=xlim_z, fixed_ylim=ylim_z,
        title="(e) Local Zoom: Legacy-4Dir",
        subtitle="Pillars (crimson) & piercings (orange rings)",
    )
    render_25d_panel(
        ax11, fix_lay, ref_data=raw, delta_vis=delta_vis, color_mode=color_mode,
        crop_box_xy=z_crop, fixed_xlim=xlim_z, fixed_ylim=ylim_z,
        title="(f) Local Zoom: Proposed-FixedXY (τ=0)",
        subtitle="Canopy-Free ordering under frozen XY",
    )
    render_25d_panel(
        ax12, zxy_lay, ref_data=raw, delta_vis=delta_vis, color_mode=color_mode,
        crop_box_xy=z_crop, fixed_xlim=xlim_z, fixed_ylim=ylim_z,
        show_disp_ghosts=True,
        title=f"(g) Local Zoom: Z-BoundedXY (τ={zxy_met['tau']:.2f}) + Ghosts",
        subtitle=(
            f"max|Δp|={zxy_met['mental_map']['max_disp_norm']:.3f} "
            f"RMS={zxy_met['mental_map']['rms_disp_norm']:.4f} kNN={zxy_met['mental_map']['knn_preservation']:.3f}"
        ),
    )

    # Quantitative bar comparison panel (h).
    labels = ["MVAR\n(↑)", "CVR80\n(↑)", "MVAR_w5\n(↑)", "1-SOP50%\n(↑)", "K_norm\n(↓)"]
    k_ref = float(fix_met["k_ref"])
    vals_leg = [
        leg_met["adaptive"]["mvar"],
        leg_met["adaptive"]["cvr80"],
        leg_met["z_slice_adaptive"]["mvar_w"],
        1.0 - leg_met["adaptive"]["sop50_ratio"],
        leg_met["adaptive"]["used_layer_count"] / k_ref,
    ]
    vals_fix = [
        fix_met["adaptive"]["mvar"],
        fix_met["adaptive"]["cvr80"],
        fix_met["z_slice_adaptive"]["mvar_w"],
        1.0 - fix_met["adaptive"]["sop50_ratio"],
        fix_met["adaptive"]["used_layer_count"] / k_ref,
    ]
    vals_zxy = [
        zxy_met["adaptive"]["mvar"],
        zxy_met["adaptive"]["cvr80"],
        zxy_met["z_slice_adaptive"]["mvar_w"],
        1.0 - zxy_met["adaptive"]["sop50_ratio"],
        zxy_met["adaptive"]["used_layer_count"] / k_ref,
    ]
    x = np.arange(len(labels))
    w = 0.25
    ax13.bar(x - w, vals_leg, w, label="Legacy-4Dir", color="#94a3b8")
    ax13.bar(x, vals_fix, w, label="FixedXY (τ=0)", color="#3b82f6")
    ax13.bar(x + w, vals_zxy, w, label=f"Z-BoundedXY (τ={zxy_met['tau']:.2f})", color="#0f766e")
    ax13.set_xticks(x)
    ax13.set_xticklabels(labels, fontsize=8)
    ax13.set_ylim(0.0, 1.15)
    ax13.grid(axis="y", color="#e2e8f0", linestyle="--", linewidth=0.7)
    ax13.legend(fontsize=7.5, loc="lower right", framealpha=0.92)
    ax13.set_title("(h) WYSIWYG Metrics Summary", fontsize=9.8, fontweight="bold", pad=6)
    for xi, v in zip(x + w, vals_zxy):
        ax13.text(xi, v + 0.02, f"{v:.2f}", ha="center", va="bottom", fontsize=7.0, color="#0f766e", fontweight="bold")

    fig.suptitle(
        f"DBLP-TVCG '15–'17 Four-Stage Comparison (Fixed-Step WYSIWYG δ_vis={delta_vis:.4f}, color={color_mode})",
        fontsize=12.5, fontweight="bold", y=0.985,
    )
    fig.subplots_adjust(left=0.02, right=0.98, top=0.92, bottom=0.05)
    out = fig_dir / "overview_tvcg_4stage.png"
    fig.savefig(out, dpi=180)
    plt.close(fig)
    return out


def render_fig3_highlayer_compression(res_dir: Path, fig_dir: Path, color_mode: str = "mono_blue") -> Path:
    """High-layer clique compression (same delta_vis) + densest 5-layer Z-slice for Marseilles & TPAMI-2020."""
    fig, axes = plt.subplots(2, 4, figsize=(17.0, 9.6), dpi=180)

    specs = [
        ("marseille_fixed", "Marseilles '13 (|C_W0|=83.9%)"),
        ("dblp_tpami_2020", "DBLP-TPAMI '13–'20 (|C_W0|=94.0%)"),
    ]
    for row_i, (ds_key, ds_title) in enumerate(specs):
        raw = load_json(ROOT / "experiments" / "visnotes_revision_01" / "data" / f"{ds_key}.json")
        fix_lay = load_json(res_dir / "cases" / ds_key / "proposed_fixed_xy" / "layout.json")
        fix_met = load_json(res_dir / "cases" / ds_key / "proposed_fixed_xy" / "metrics.json")
        bld_lay = load_json(res_dir / "cases" / ds_key / "blind_xy_sep" / "layout.json")
        bld_met = load_json(res_dir / "cases" / ds_key / "blind_xy_sep" / "metrics.json")
        # Select best compressed verified Z-BoundedXY case (lowest K, tie-break by highest MVAR).
        cand_tags = [
            t for t in ("proposed_z_xy_tau002", "proposed_z_xy_tau005", "proposed_z_xy_tau008")
            if (res_dir / "cases" / ds_key / t / "metrics.json").is_file()
        ]
        best_tag = min(
            cand_tags,
            key=lambda t: (
                int(load_json(res_dir / "cases" / ds_key / t / "metrics.json")["adaptive"]["used_layer_count"]),
                -float(load_json(res_dir / "cases" / ds_key / t / "metrics.json")["adaptive"]["mvar"]),
            ),
        )
        zxy_lay = load_json(res_dir / "cases" / ds_key / best_tag / "layout.json")
        zxy_met = load_json(res_dir / "cases" / ds_key / best_tag / "metrics.json")

        delta_vis = float(fix_met["delta_vis"])
        # Identical viewport limits across FixedXY / Blind-XY / Z-BoundedXY so physical height compression is 100% honest!
        xlim_s, ylim_s = _shared_limits([fix_lay, bld_lay, zxy_lay], raw, delta_vis)

        render_25d_panel(
            axes[row_i, 0], fix_lay, ref_data=raw, delta_vis=delta_vis, color_mode=color_mode,
            fixed_xlim=xlim_s, fixed_ylim=ylim_s, show_pillars=False, show_piercings=False,
            title=f"{ds_title}\nFixedXY (τ=0)",
            subtitle=f"K={fix_met['adaptive']['used_layer_count']} (ω={fix_met['omega']}) | MVAR={fix_met['adaptive']['mvar']:.3f} CVR80={fix_met['adaptive']['cvr80']:.3f}",
        )
        render_25d_panel(
            axes[row_i, 1], bld_lay, ref_data=raw, delta_vis=delta_vis, color_mode=color_mode,
            fixed_xlim=xlim_s, fixed_ylim=ylim_s, show_pillars=False, show_piercings=False,
            title=f"Blind-XY-Sep (τ={bld_met['tau']:.2f}, No Z-Diag)",
            subtitle=f"K={bld_met['adaptive']['used_layer_count']} (ω={bld_met['omega']}) | MVAR={bld_met['adaptive']['mvar']:.3f} CVR80={bld_met['adaptive']['cvr80']:.3f}",
        )
        render_25d_panel(
            axes[row_i, 2], zxy_lay, ref_data=raw, delta_vis=delta_vis, color_mode=color_mode,
            fixed_xlim=xlim_s, fixed_ylim=ylim_s, show_pillars=False, show_piercings=False,
            title=f"Proposed-ZBoundedXY (τ={zxy_met['tau']:.2f})",
            subtitle=(
                f"K={zxy_met['adaptive']['used_layer_count']} (ω={zxy_met['omega']}, ΔK={zxy_met['adaptive']['used_layer_count']-fix_met['adaptive']['used_layer_count']:+d}) | "
                f"MVAR={zxy_met['adaptive']['mvar']:.3f} CVR80={zxy_met['adaptive']['cvr80']:.3f}"
            ),
        )
        # Column 4: Densest 5-layer Z-slice of Proposed-ZBoundedXY.
        zsw = evaluate_z_slice_window_visibility(
            zxy_lay, layer_heights=zxy_lay.get("layer_heights"), z_step_ratio=delta_vis, window_size=5,
        )
        band = (int(zsw["densest_window_start"]), int(zsw["densest_window_end"]))
        render_25d_panel(
            axes[row_i, 3], zxy_lay, ref_data=raw, delta_vis=delta_vis, color_mode=color_mode,
            z_slice=band, show_pillars=True, show_piercings=(ds_key == "marseille_fixed"),
            title=f"Z-BoundedXY 5-Layer Z-Slice (L{band[0]}–L{band[1]})",
            subtitle=f"Window MVAR={zsw['densest_window_mvar']:.3f} | Mean MVAR_w5={zsw['mvar_w']:.3f} | Faces={zsw['densest_window_face_count']}",
        )

    fig.suptitle(
        f"High-Layer Clique Compression (Identical Fixed Step δ_vis(K_ref)) & 5-Layer Z-Slice Inspection (color={color_mode})",
        fontsize=12.5, fontweight="bold", y=0.985,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    out = fig_dir / "overview_highlayer_compression_and_zslice.png"
    fig.savefig(out, dpi=180)
    plt.close(fig)
    return out


def render_fig4_regimes_and_pareto(res_dir: Path, fig_dir: Path, color_mode: str = "mono_blue") -> Path:
    """DBLP-THMS+ 90% core framing + Mental-Map vs 2.5D Visibility Pareto curves across tau."""
    summary = load_json(res_dir / "pilot_summary.json")
    rows = summary["rows"]

    fig = plt.figure(figsize=(16.5, 8.2), dpi=180)
    gs = gridspec.GridSpec(2, 3, width_ratios=[1.1, 1.1, 1.25], hspace=0.30, wspace=0.22)

    # Left top & bottom: DBLP-THMS+ 90% core framing (Legacy vs Proposed-ZBoundedXY).
    thms_raw = load_json(ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_thms_2023.json")
    thms_leg = load_json(res_dir / "cases" / "dblp_thms_2023" / "legacy_4dir" / "layout.json")
    thms_leg_m = load_json(res_dir / "cases" / "dblp_thms_2023" / "legacy_4dir" / "metrics.json")
    thms_zxy = load_json(res_dir / "cases" / "dblp_thms_2023" / "proposed_z_xy_tau005" / "layout.json")
    thms_zxy_m = load_json(res_dir / "cases" / "dblp_thms_2023" / "proposed_z_xy_tau005" / "metrics.json")
    thms_delta = float(thms_zxy_m["delta_vis"])
    xl_c, yl_c = _shared_limits([thms_leg, thms_zxy], thms_raw, thms_delta, framing="core")

    ax_tl = fig.add_subplot(gs[0, 0])
    ax_bl = fig.add_subplot(gs[1, 0])
    render_25d_panel(
        ax_tl, thms_leg, ref_data=thms_raw, delta_vis=thms_delta, color_mode=color_mode,
        framing="core", fixed_xlim=xl_c, fixed_ylim=yl_c, show_pillars=True, show_piercings=False,
        title="DBLP-THMS+ 90% Core Framing: Legacy-4Dir",
        subtitle=f"K={thms_leg_m['adaptive']['used_layer_count']} | MVAR={thms_leg_m['adaptive']['mvar']:.3f} P={thms_leg_m['adaptive']['penetration_count']} B={thms_leg_m['adaptive']['b_phys']:.0f}",
    )
    render_25d_panel(
        ax_bl, thms_zxy, ref_data=thms_raw, delta_vis=thms_delta, color_mode=color_mode,
        framing="core", fixed_xlim=xl_c, fixed_ylim=yl_c, show_pillars=True, show_piercings=False,
        title="DBLP-THMS+ 90% Core Framing: Z-BoundedXY (τ=0.05)",
        subtitle=f"K={thms_zxy_m['adaptive']['used_layer_count']} | MVAR={thms_zxy_m['adaptive']['mvar']:.3f} P={thms_zxy_m['adaptive']['penetration_count']} B={thms_zxy_m['adaptive']['b_phys']:.0f}",
    )

    # Middle & right: Pareto curves (tau vs Layer Count K, MVAR, CVR_80, k-NN preservation).
    ax_k = fig.add_subplot(gs[0, 1])
    ax_m = fig.add_subplot(gs[0, 2])
    ax_c = fig.add_subplot(gs[1, 1])
    ax_p = fig.add_subplot(gs[1, 2])

    ds_styles = {
        "dblp_tvcg": ("DBLP-TVCG '15–'17", "#2563eb", "o"),
        "marseille_fixed": ("Marseilles '13", "#0d9488", "s"),
        "dblp_tpami_2020": ("DBLP-TPAMI '13–'20", "#7c3aed", "^"),
    }
    for ds_key, (lbl, col, mk) in ds_styles.items():
        pts = [r for r in rows if r["dataset"] == ds_key and r["method"].startswith("proposed_")]
        pts.sort(key=lambda r: float(r["tau"]))
        if not pts:
            continue
        taus = [float(r["tau"]) for r in pts]
        ks = [int(r["used_layers"]) for r in pts]
        mvars = [float(r["mvar"]) for r in pts]
        cvrs = [float(r["cvr80"]) for r in pts]
        knns = [float(r["knn_pres"]) for r in pts]
        rms = [float(r["rms_disp"]) for r in pts]

        ax_k.plot(taus, ks, color=col, marker=mk, lw=2.0, ms=6, label=lbl)
        ax_m.plot(taus, mvars, color=col, marker=mk, lw=2.0, ms=6, label=lbl)
        ax_c.plot(taus, cvrs, color=col, marker=mk, lw=2.0, ms=6, label=lbl)
        ax_p.plot(rms, mvars, color=col, marker=mk, lw=2.0, ms=6, label=f"{lbl} (min kNN={min(knns):.2f})")

        # Overlay Blind-XY-Sep marker at tau=0.05.
        bld = [r for r in rows if r["dataset"] == ds_key and r["method"] == "blind_xy_sep"]
        if bld:
            br = bld[0]
            ax_k.scatter([br["tau"]], [br["used_layers"]], color=col, marker="x", s=70, linewidths=2.0, zorder=6)
            ax_m.scatter([br["tau"]], [br["mvar"]], color=col, marker="x", s=70, linewidths=2.0, zorder=6)
            ax_c.scatter([br["tau"]], [br["cvr80"]], color=col, marker="x", s=70, linewidths=2.0, zorder=6)
            ax_p.scatter([br["rms_disp"]], [br["mvar"]], color=col, marker="x", s=70, linewidths=2.0, zorder=6)

    for ax_cur, xlabel, ylabel, title in (
        (ax_k, "Displacement Budget τ", "Used Layers K (↓)", "(a) Layer Compression vs τ (× = Blind-XY)"),
        (ax_m, "Displacement Budget τ", "WYSIWYG MVAR (↑)", "(b) Exact Union MVAR vs τ (× = Blind-XY)"),
        (ax_c, "Displacement Budget τ", "Clean Visibility CVR80 (↑)", "(c) Non-Fragmented CVR80 vs τ (× = Blind-XY)"),
        (ax_p, "Actual RMS Displacement / S_ref (↓)", "WYSIWYG MVAR (↑)", "(d) Mental-Map Pareto Frontier"),
    ):
        ax_cur.set_xlabel(xlabel, fontsize=8.5)
        ax_cur.set_ylabel(ylabel, fontsize=8.5)
        ax_cur.set_title(title, fontsize=9.5, fontweight="bold")
        ax_cur.grid(True, color="#e2e8f0", linestyle="--", linewidth=0.7)
        ax_cur.legend(fontsize=7.3, framealpha=0.92)

    fig.suptitle(
        "Core-Framing Regime (DBLP-THMS+) & Bounded-Displacement Mental-Map Pareto Analysis",
        fontsize=12.5, fontweight="bold", y=0.98,
    )
    fig.subplots_adjust(left=0.03, right=0.98, top=0.91, bottom=0.07)
    out = fig_dir / "overview_all_regimes_and_pareto.png"
    fig.savefig(out, dpi=180)
    plt.close(fig)
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Render WYSIWYG comparison figures for visnotes_z_driven_xy_01.")
    parser.add_argument(
        "--results-dir",
        type=Path,
        default=ROOT / "results" / "experiments" / "visnotes_z_driven_xy_01",
    )
    parser.add_argument(
        "--color-mode",
        choices=("mono_blue", "layer_multi", "edge_pastel"),
        default="mono_blue",
        help="Primary color mode for overview figures 2-4 (fig 1 always compares all 3).",
    )
    args = parser.parse_args(argv)

    setup_rcparams()
    fig_dir = args.results_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    outputs = [
        render_fig1_color_comparison(args.results_dir, fig_dir),
        render_fig2_tvcg_4stage(args.results_dir, fig_dir, color_mode=args.color_mode),
        render_fig3_highlayer_compression(args.results_dir, fig_dir, color_mode=args.color_mode),
        render_fig4_regimes_and_pareto(args.results_dir, fig_dir, color_mode=args.color_mode),
    ]
    for p in outputs:
        print(f"Rendered: {p}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
