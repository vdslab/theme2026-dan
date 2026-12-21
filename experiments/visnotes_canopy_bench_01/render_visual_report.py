#!/usr/bin/env python3
"""Render the 4 overview visual comparison figures for Phase 3A (visnotes_canopy_bench_01).

Generates publication-grade, white-background PNG figures strictly from saved
Phase 3A definitive data (`results/experiments/visnotes_canopy_bench_01/`):
  1. figures/overview_tvcg_3stage.png
     DBLP-TVCG (2015-2017) 3-stage comparison:
     (a) 2D Planar (z=0) vs. (b) Legacy-4Dir (0/1, Uniform Z) vs.
     (c) Proposed-Full (Canopy-Free + Adaptive Z-Spacing), plus a lower row
     zooming into the representative local canopy-clearing region.
  2. figures/overview_all6_gallery.png
     All 6 public benchmarks side-by-side (Legacy-4Dir vs. Proposed-Full),
     same camera (el=35 deg, az=45 deg), same total height H = K - 1,
     annotated with MVAR, SOP50, B_phys, and deltas.
  3. figures/convergence_2x2.png
     2x2 Constructive x Search ablation convergence curves from
     convergence_jvis.csv (all 6 benchmarks, 5-seed median + IQR) and
     convergence_mvar.csv (representative 3 benchmarks, seed-0).
  4. figures/adaptive_z_profiles.png
     Stage-2 Water-Filling adaptive Z-spacing profiles (Delta h_k,
     normalized congestion C_k, passing pillars T_k, and fixed-height
     uniform-vs-adaptive height rail) across all 6 benchmarks.
"""

from __future__ import annotations

import argparse
import csv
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
from shapely import STRtree
from shapely.ops import unary_union

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_visibility import (
    PROJ_ELEVATION,
    Z_STEP_RATIO,
    extract_layers,
    extract_normalized_faces,
    project_polygon,
    projection_matrix,
)

# Color palette harmonizing with pacificvis2027-visnotes-dan scripts and viewer_visnotes.js
INK = "#0f172a"
TITLE_BLACK = "#000000"
MUTED = "#475569"
LIGHT_MUTED = "#64748b"
GRID = "#cbd5e1"
LIGHT_GRID = "#e2e8f0"
PLINTH_FILL = "#f8fafc"
PLINTH_EDGE = "#cbd5e1"

BLUE = "#0072B2"
TEAL = "#009E73"
AMBER = "#D97706"
CRIMSON = "#BE123C"
CORAL_FILL = "#EF4444"
CORAL_EDGE = "#991B1B"
SLATE = "#64748B"
INDIGO = "#4F46E5"

LAYER_CMAP = LinearSegmentedColormap.from_list(
    "visnotes_layer_cool",
    ["#0f766e", "#0284c7", "#2563eb", "#60a5fa"],
)

RENDER_AZIMUTH = 45.0
RENDER_ELEVATION = 35.0

DATASET_ORDER: tuple[tuple[str, str, str], ...] = (
    ("dblp_tpami", "DBLP-TPAMI '13–'15", "Sparse"),
    ("dblp_tor_2020", "DBLP-TOR '13–'20", "Sparse"),
    ("dblp_tvcg", "DBLP-TVCG '15–'17", "Medium"),
    ("dblp_thms_2023", "DBLP-THMS+ '13–'23", "Medium-Large"),
    ("marseille_fixed", "Marseilles '13", "Ultra-Dense"),
    ("dblp_tpami_2020", "DBLP-TPAMI '13–'20", "Large-Dense"),
)

CONVERGENCE_ORDER: tuple[tuple[str, str], ...] = (
    ("dblp_tpami", "DBLP-TPAMI '13–'15 (K=3)"),
    ("dblp_tor_2020", "DBLP-TOR '13–'20 (K=3)"),
    ("dblp_tvcg", "DBLP-TVCG '15–'17 (K=10)"),
    ("marseille_fixed", "Marseilles '13 (K=34)"),
    ("dblp_thms_2023", "DBLP-THMS+ '13–'23 (K=17)"),
    ("dblp_tpami_2020", "DBLP-TPAMI '13–'20 (K=46)"),
)

REP3_CONVERGENCE: tuple[tuple[str, str], ...] = (
    ("dblp_tvcg", "DBLP-TVCG '15–'17"),
    ("marseille_fixed", "Marseilles '13"),
    ("dblp_tpami_2020", "DBLP-TPAMI '13–'20"),
)

HIGH_LAYER_DATASETS: tuple[tuple[str, str], ...] = (
    ("dblp_tvcg", "(a) DBLP-TVCG '15–'17"),
    ("dblp_thms_2023", "(b) DBLP-THMS+ '13–'23"),
    ("marseille_fixed", "(c) Marseilles '13"),
    ("dblp_tpami_2020", "(d) DBLP-TPAMI '13–'20"),
)

LOW_LAYER_DATASETS: tuple[tuple[str, str], ...] = (
    ("dblp_tpami", "(e) DBLP-TPAMI '13–'15 (Sparse, K=3)"),
    ("dblp_tor_2020", "(f) DBLP-TOR '13–'20 (Sparse, K=3)"),
)

CELL_STYLES: dict[str, dict[str, Any]] = {
    "dsatur_uniform": {
        "label": "DSATUR + Uniform SA",
        "color": SLATE,
        "ls": "--",
        "lw": 1.6,
        "marker": "s",
        "ms": 4.2,
        "zorder": 3,
    },
    "dsatur_guided": {
        "label": "DSATUR + Guided SA",
        "color": AMBER,
        "ls": "-.",
        "lw": 1.8,
        "marker": "^",
        "ms": 4.8,
        "zorder": 4,
    },
    "ccs_uniform": {
        "label": "CCS + Uniform SA",
        "color": TEAL,
        "ls": "--",
        "lw": 1.8,
        "marker": "D",
        "ms": 4.2,
        "zorder": 5,
    },
    "ccs_guided": {
        "label": "CCS + Guided SA (Proposed)",
        "color": BLUE,
        "ls": "-",
        "lw": 2.3,
        "marker": "o",
        "ms": 5.0,
        "zorder": 6,
    },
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
    return json.loads(path.read_text(encoding="utf-8"))


def normalize_nodes(data: dict[str, Any]) -> dict[Any, tuple[float, float]]:
    nodes = data.get("nodes", ())
    xy = {node["id"]: (float(node["x"]), float(node["y"])) for node in nodes}
    pts = np.asarray(list(xy.values()), dtype=np.float64)
    center = (pts.max(axis=0) + pts.min(axis=0)) / 2.0
    span = float(max(np.ptp(pts, axis=0))) or 1.0
    return {
        nid: ((x - center[0]) / span, (y - center[1]) / span)
        for nid, (x, y) in xy.items()
    }


def visual_total_lift(num_layers: int) -> float:
    """Choose a visually clear, balanced total screen-Z lift for a given K."""
    if num_layers <= 1:
        return 0.0
    if num_layers <= 4:
        return 0.24
    if num_layers <= 12:
        return 0.42
    if num_layers <= 20:
        return 0.48
    if num_layers <= 38:
        return 0.56
    return 0.62


def project_xy_array(
    pts: np.ndarray,
    height_val: float,
    z_vis_step: float,
    azimuth: float = RENDER_AZIMUTH,
    elevation: float = RENDER_ELEVATION,
) -> np.ndarray:
    a, b, d, e, _ = projection_matrix(azimuth, elevation, Z_STEP_RATIO)
    px = a * pts[:, 0] + b * pts[:, 1]
    py = d * pts[:, 0] + e * pts[:, 1] + float(height_val) * float(z_vis_step)
    return np.column_stack([px, py])


def extract_poly_rings(geom: Any) -> list[np.ndarray]:
    rings: list[np.ndarray] = []
    if geom is None or geom.is_empty:
        return rings
    gtype = geom.geom_type
    if gtype == "Polygon":
        coords = np.asarray(geom.exterior.coords, dtype=np.float64)
        if len(coords) >= 4:
            rings.append(coords[:-1])
    elif gtype == "MultiPolygon":
        for sub in geom.geoms:
            coords = np.asarray(sub.exterior.coords, dtype=np.float64)
            if len(coords) >= 4:
                rings.append(coords[:-1])
    elif gtype == "GeometryCollection":
        for sub in geom.geoms:
            rings.extend(extract_poly_rings(sub))
    return rings


def compute_single_azimuth_visibility(
    data: dict[str, Any],
    *,
    azimuth: float = RENDER_AZIMUTH,
    elevation: float = RENDER_ELEVATION,
) -> dict[int, float]:
    """Compute exact 2.5D union visibility ratio per face at the rendered viewpoint.

    Uses the exact Z_STEP_RATIO=0.01 and Jacobian normalization sin(elevation)
    matching experiments/visnotes_visibility.py so coral highlights match the
    exact mathematical occlusion definition.
    """
    faces = extract_normalized_faces(data)
    if not faces:
        return {}
    layers = extract_layers(data)
    raw_heights = data.get("layer_heights")
    if raw_heights is not None:
        heights = np.asarray(raw_heights, dtype=np.float64)
    else:
        heights = np.arange(int(layers.max()) + 1, dtype=np.float64)

    face_eids = [eid for eid, _, _ in faces]
    face_heights = [float(heights[int(layers[eid])]) for eid in face_eids]
    face_proj = [
        project_polygon(poly, h, azimuth, elevation=elevation, z_step_ratio=Z_STEP_RATIO)
        for (_, poly, _), h in zip(faces, face_heights)
    ]
    jacobian = math.sin(math.radians(elevation))
    denom_areas = [float(area) * jacobian for _, _, area in faces]

    tree = STRtree(face_proj)
    vis_map: dict[int, float] = {}
    for idx, (eid, proj_poly, h_v, denom) in enumerate(
        zip(face_eids, face_proj, face_heights, denom_areas)
    ):
        if denom <= 0.0 or proj_poly.is_empty:
            vis_map[eid] = 1.0
            continue
        cand_indices = tree.query(proj_poly, predicate="intersects")
        upper_polys = [
            face_proj[int(c)]
            for c in cand_indices
            if int(c) != idx and face_heights[int(c)] > h_v + 1e-12
        ]
        if not upper_polys:
            vis_map[eid] = 1.0
            continue
        occ_union = unary_union(upper_polys)
        inter_area = float(proj_poly.intersection(occ_union).area)
        vis_map[eid] = min(1.0, max(0.0, 1.0 - inter_area / denom))
    return vis_map


def render_hypergraph_25d(
    ax: plt.Axes,
    data: dict[str, Any],
    *,
    planar: bool = False,
    vis_map: dict[int, float] | None = None,
    total_lift: float | None = None,
    xy_bounds: tuple[float, float, float, float] | None = None,
    zoom_box_xy: tuple[float, float, float, float] | None = None,
    highlight_box_xy: tuple[float, float, float, float] | None = None,
    show_pillars: bool = False,
    show_z_rail: bool = True,
    dense_mode: bool = False,
    view_limits: tuple[float, float, float, float] | None = None,
) -> tuple[float, float, float, float]:
    """Render a 2.5D orthographic view (el=35 deg, az=45 deg) into `ax`."""
    norm_xy = normalize_nodes(data)
    pts_all = np.asarray(list(norm_xy.values()), dtype=np.float64)
    if xy_bounds is None:
        xmin, ymin = pts_all.min(axis=0)
        xmax, ymax = pts_all.max(axis=0)
        pad = 0.035
        xy_bounds = (xmin - pad, xmax + pad, ymin - pad, ymax + pad)
    bxmin, bxmax, bymin, bymax = xy_bounds

    layers = extract_layers(data)
    num_layers = 1 if planar else (int(layers.max()) + 1 if len(layers) else 1)
    if planar:
        heights = np.zeros(max(1, int(layers.max()) + 1 if len(layers) else 1), dtype=np.float64)
        z_vis_step = 0.0
        eff_lift = 0.0
    else:
        raw_heights = data.get("layer_heights")
        if raw_heights is not None:
            heights = np.asarray(raw_heights, dtype=np.float64)
            num_layers = len(heights)
        else:
            heights = np.arange(num_layers, dtype=np.float64)
        eff_lift = visual_total_lift(num_layers) if total_lift is None else float(total_lift)
        h_span = float(heights[-1] - heights[0]) if num_layers > 1 else 1.0
        z_vis_step = eff_lift / h_span if h_span > 1e-12 else 0.0

    # Baseplate corners in XY
    if zoom_box_xy is not None:
        px0, px1, py0, py1 = zoom_box_xy
    else:
        px0, px1, py0, py1 = bxmin, bxmax, bymin, bymax
    base_corners = np.array([[px0, py0], [px1, py0], [px1, py1], [px0, py1]], dtype=np.float64)
    proj_base = project_xy_array(base_corners, 0.0, z_vis_step)

    ax.add_patch(
        MplPolygon(
            proj_base,
            closed=True,
            facecolor=PLINTH_FILL,
            edgecolor=PLINTH_EDGE,
            linewidth=0.75,
            zorder=1,
        )
    )

    # Subtle ground grid on baseplate
    grid_segs = []
    for t in (0.25, 0.5, 0.75):
        gx = px0 + t * (px1 - px0)
        gy = py0 + t * (py1 - py0)
        grid_segs.append(project_xy_array(np.array([[gx, py0], [gx, py1]]), 0.0, z_vis_step))
        grid_segs.append(project_xy_array(np.array([[px0, gy], [px1, gy]]), 0.0, z_vis_step))
    ax.add_collection(
        LineCollection(grid_segs, colors=LIGHT_GRID, linewidths=0.45, linestyles="-", zorder=1.2)
    )

    # Back vertical guide posts and upper frame outline (when 2.5D layered)
    if not planar and eff_lift > 0.0:
        top_corners = project_xy_array(base_corners, float(heights[-1]), z_vis_step)
        # Back corner is the one with smallest projected y? Actually at az=45,
        # (px1, py1) projects lowest in py (front) and (px0, py0) projects highest in py (back).
        # Let's draw subtle dashed vertical posts at left, back, and right corners.
        for ci in (0, 1, 3):
            ax.plot(
                [proj_base[ci, 0], top_corners[ci, 0]],
                [proj_base[ci, 1], top_corners[ci, 1]],
                color=LIGHT_GRID,
                linewidth=0.65,
                linestyle="--",
                zorder=1.3,
            )
        # Faint top back edges
        for c_a, c_b in ((0, 1), (0, 3)):
            ax.plot(
                [top_corners[c_a, 0], top_corners[c_b, 0]],
                [top_corners[c_a, 1], top_corners[c_b, 1]],
                color=LIGHT_GRID,
                linewidth=0.6,
                linestyle=":",
                zorder=1.3,
            )

    # Prepare faces & optional 2-node segments
    faces = extract_normalized_faces(data)
    yaw = math.radians(RENDER_AZIMUTH)
    cy, sy = math.cos(yaw), math.sin(yaw)

    # Filter for zoom box if requested
    def poly_in_zoom(poly: Any) -> bool:
        if zoom_box_xy is None:
            return True
        zx0, zx1, zy0, zy1 = zoom_box_xy
        c = poly.centroid
        # Include any polygon whose centroid is inside or intersects the zoom box generously
        minx, miny, maxx, maxy = poly.bounds
        return not (maxx < zx0 or minx > zx1 or maxy < zy0 or miny > zy1) and (
            (zx0 - 0.08 <= c.x <= zx1 + 0.08) and (zy0 - 0.08 <= c.y <= zy1 + 0.08)
        )

    draw_items: list[tuple[float, float, int, list[np.ndarray]]] = []
    included_eids: set[int] = set()
    for eid, poly, _ in faces:
        if not poly_in_zoom(poly):
            continue
        included_eids.add(eid)
        h_val = 0.0 if planar else float(heights[int(layers[eid])])
        cent = poly.centroid
        depth = cy * cent.x + sy * cent.y  # smaller = farther back
        rings = extract_poly_rings(poly)
        if rings:
            draw_items.append((h_val, depth, eid, rings))

    # Strict painter's order: lowest layer first, back-to-front within layer
    draw_items.sort(key=lambda item: (item[0], item[1], item[2]))

    # Optional vertical member pillars for zoomed views
    if show_pillars and not planar and included_eids:
        node_layers: dict[Any, list[int]] = {}
        for eid, edge in enumerate(data.get("hyperedges", ())):
            if eid not in included_eids:
                continue
            l_val = int(layers[eid])
            for nid in set(edge.get("nodes", ())):
                node_layers.setdefault(nid, []).append(l_val)
        pillar_segs = []
        pillar_cols = []
        for nid, ls in node_layers.items():
            if len(ls) < 2:
                continue
            lo, hi = min(ls), max(ls)
            if lo == hi:
                continue
            nx, ny = norm_xy[nid]
            if zoom_box_xy is not None:
                zx0, zx1, zy0, zy1 = zoom_box_xy
                if not (zx0 <= nx <= zx1 and zy0 <= ny <= zy1):
                    continue
            p0 = project_xy_array(np.array([[nx, ny]]), float(heights[lo]), z_vis_step)[0]
            p1 = project_xy_array(np.array([[nx, ny]]), float(heights[hi]), z_vis_step)[0]
            pillar_segs.append(np.vstack([p0, p1]))
            span = hi - lo
            pillar_cols.append(to_rgba(CRIMSON, 0.55) if span >= 4 else to_rgba(SLATE, 0.35))
        if pillar_segs:
            ax.add_collection(
                LineCollection(pillar_segs, colors=pillar_cols, linewidths=0.85, zorder=2.2)
            )

    # Build projected polygons
    verts_list: list[np.ndarray] = []
    face_colors: list[tuple[float, float, float, float]] = []
    edge_colors: list[tuple[float, float, float, float]] = []
    line_widths: list[float] = []

    h_denom = float(heights[-1] - heights[0]) if (not planar and num_layers > 1) else 1.0
    if planar:
        base_alpha = 0.18 if dense_mode else 0.24
        edge_lw = 0.32 if dense_mode else 0.48
    else:
        base_alpha = 0.44 if dense_mode else 0.66
        edge_lw = 0.28 if dense_mode else 0.48

    for h_val, _, eid, rings in draw_items:
        h_norm = (h_val - float(heights[0])) / h_denom if not planar else 0.35
        is_occluded = (not planar) and (vis_map is not None) and (vis_map.get(eid, 1.0) < 0.50)

        for ring in rings:
            proj_ring = project_xy_array(ring, h_val, z_vis_step)
            verts_list.append(proj_ring)
            if planar:
                face_colors.append(to_rgba("#2563eb", base_alpha))
                edge_colors.append(to_rgba("#1e3a8a", 0.58))
                line_widths.append(edge_lw)
            elif is_occluded:
                # Highlight severely occluded (<50% visible) faces clearly in coral/crimson
                face_colors.append(to_rgba(CORAL_FILL, min(0.84, base_alpha + 0.16)))
                edge_colors.append(to_rgba(CORAL_EDGE, 0.85))
                line_widths.append(edge_lw * 1.25)
            else:
                rgba = LAYER_CMAP(0.10 + 0.82 * h_norm)
                face_colors.append((rgba[0], rgba[1], rgba[2], base_alpha))
                edge_colors.append(to_rgba("#0f172a", 0.42 if dense_mode else 0.52))
                line_widths.append(edge_lw)

    if verts_list:
        coll = PolyCollection(
            verts_list,
            facecolors=face_colors,
            edgecolors=edge_colors,
            linewidths=line_widths,
            antialiaseds=True,
            zorder=3.0,
        )
        ax.add_collection(coll)

    # Optional 2-node hyperedges (drawn subtly so sparse structures stay complete)
    if not dense_mode:
        seg2_list = []
        seg2_cols = []
        for eid, edge in enumerate(data.get("hyperedges", ())):
            uniq = list(dict.fromkeys(edge.get("nodes", ())))
            if len(uniq) != 2:
                continue
            p_a = norm_xy[uniq[0]]
            p_b = norm_xy[uniq[1]]
            if zoom_box_xy is not None:
                zx0, zx1, zy0, zy1 = zoom_box_xy
                if not (
                    (zx0 <= p_a[0] <= zx1 and zy0 <= p_a[1] <= zy1)
                    or (zx0 <= p_b[0] <= zx1 and zy0 <= p_b[1] <= zy1)
                ):
                    continue
            h_val = 0.0 if planar else float(heights[int(layers[eid])])
            pts2 = project_xy_array(np.array([p_a, p_b]), h_val, z_vis_step)
            seg2_list.append(pts2)
            seg2_cols.append(to_rgba(SLATE, 0.38))
        if seg2_list:
            ax.add_collection(
                LineCollection(seg2_list, colors=seg2_cols, linewidths=0.55, zorder=2.6)
            )

    # Highlight zoom region on global overview if requested
    if highlight_box_xy is not None:
        hx0, hx1, hy0, hy1 = highlight_box_xy
        h_corners = np.array([[hx0, hy0], [hx1, hy0], [hx1, hy1], [hx0, hy1]], dtype=np.float64)
        # Draw footprint on z=0 and top box on z=max
        hb_proj = project_xy_array(h_corners, 0.0, z_vis_step)
        ax.add_patch(
            MplPolygon(
                hb_proj,
                closed=True,
                facecolor="none",
                edgecolor=AMBER,
                linewidth=1.35,
                linestyle="--",
                zorder=5.5,
            )
        )
        if not planar and eff_lift > 0.0:
            ht_proj = project_xy_array(h_corners, float(heights[-1]), z_vis_step)
            ax.add_patch(
                MplPolygon(
                    ht_proj,
                    closed=True,
                    facecolor="none",
                    edgecolor=AMBER,
                    linewidth=1.1,
                    linestyle="--",
                    alpha=0.85,
                    zorder=5.5,
                )
            )

    # Right-side vertical Z-height rail showing layer positions (uniform vs adaptive)
    rail_extra_x = 0.0
    if show_z_rail and not planar and num_layers > 1 and eff_lift > 0.0:
        # Corner (px0, py1) is the rightmost corner at az=45 deg!
        # Let's check: px = -sin(45)*x + cos(45)*y -> max at x=px0, y=py1.
        right_pt = project_xy_array(np.array([[px0, py1]]), 0.0, z_vis_step)[0]
        span_x = float(proj_base[:, 0].max() - proj_base[:, 0].min()) or 1.0
        rail_x = float(right_pt[0]) + 0.045 * span_x
        y0_rail = float(right_pt[1])
        y1_rail = y0_rail + eff_lift
        ax.plot([rail_x, rail_x], [y0_rail, y1_rail], color=LIGHT_MUTED, linewidth=0.95, zorder=5.0)
        tick_w = 0.022 * span_x
        for idx_l, hv in enumerate(heights):
            ty = y0_rail + float(hv) * z_vis_step
            is_end = idx_l == 0 or idx_l == num_layers - 1
            ax.plot(
                [rail_x - tick_w * 0.5, rail_x + tick_w * (1.1 if is_end else 0.75)],
                [ty, ty],
                color=INK if is_end else BLUE,
                linewidth=0.95 if is_end else (0.55 if num_layers > 20 else 0.75),
                alpha=0.95 if is_end else 0.85,
                zorder=5.1,
            )
        fs_rail = 6.6 if zoom_box_xy is None else 6.8
        ax.text(
            rail_x + tick_w * 1.45,
            y0_rail,
            "L0",
            fontsize=fs_rail,
            color=MUTED,
            va="center",
            ha="left",
            zorder=6.0,
        )
        ax.text(
            rail_x + tick_w * 1.45,
            y1_rail,
            f"L{num_layers - 1}\n(H={num_layers - 1})",
            fontsize=fs_rail,
            color=INK,
            fontweight="bold",
            va="center",
            ha="left",
            zorder=6.0,
        )
        rail_extra_x = 0.16 * span_x

    # Compute crisp tight view limits
    if view_limits is None:
        all_x = list(proj_base[:, 0])
        all_y = list(proj_base[:, 1])
        if not planar and eff_lift > 0.0:
            top_base = project_xy_array(base_corners, float(heights[-1]), z_vis_step)
            all_x.extend(top_base[:, 0])
            all_y.extend(top_base[:, 1])
        if verts_list:
            stacked = np.vstack(verts_list)
            all_x.extend([float(stacked[:, 0].min()), float(stacked[:, 0].max())])
            all_y.extend([float(stacked[:, 1].min()), float(stacked[:, 1].max())])
        vx0, vx1 = min(all_x), max(all_x) + rail_extra_x
        vy0, vy1 = min(all_y), max(all_y)
        dx = max(1e-3, vx1 - vx0)
        dy = max(1e-3, vy1 - vy0)
        view_limits = (vx0 - 0.03 * dx, vx1 + 0.03 * dx, vy0 - 0.04 * dy, vy1 + 0.04 * dy)

    ax.set_xlim(view_limits[0], view_limits[1])
    ax.set_ylim(view_limits[2], view_limits[3])
    ax.set_aspect("equal", adjustable="box")
    ax.axis("off")
    return view_limits


def select_best_canopy_zoom_region(
    data_legacy: dict[str, Any],
    vis_legacy: dict[int, float],
    vis_prop: dict[int, float],
    *,
    half_width: float = 0.145,
) -> tuple[tuple[float, float, float, float], dict[str, Any]]:
    """Select the local spatial window in DBLP-TVCG with strongest canopy-clearing gain."""
    faces = extract_normalized_faces(data_legacy)
    centroids = {eid: (float(poly.centroid.x), float(poly.centroid.y)) for eid, poly, _ in faces}

    best_score = -1.0
    best_box = (-half_width, half_width, -half_width, half_width)
    best_stats: dict[str, Any] = {}

    for cand_eid, _, _ in faces:
        cx, cy = centroids[cand_eid]
        x0, x1 = cx - half_width, cx + half_width
        y0, y1 = cy - half_width, cy + half_width
        in_win = [
            eid
            for eid, (px, py) in centroids.items()
            if (x0 <= px <= x1 and y0 <= py <= y1)
        ]
        if len(in_win) < 12 or len(in_win) > 55:
            continue
        leg_vals = [vis_legacy.get(eid, 1.0) for eid in in_win]
        prop_vals = [vis_prop.get(eid, 1.0) for eid in in_win]
        leg_occ = sum(1 for v in leg_vals if v < 0.50)
        prop_occ = sum(1 for v in prop_vals if v < 0.50)
        gain_sum = sum(p - l for l, p in zip(leg_vals, prop_vals))
        occ_drop = leg_occ - prop_occ
        score = gain_sum + 0.35 * occ_drop
        if score > best_score and occ_drop >= 3:
            best_score = score
            best_box = (x0, x1, y0, y1)
            best_stats = {
                "count": len(in_win),
                "leg_mean_vis": float(np.mean(leg_vals)),
                "prop_mean_vis": float(np.mean(prop_vals)),
                "leg_occ": int(leg_occ),
                "prop_occ": int(prop_occ),
                "center": (cx, cy),
            }
    return best_box, best_stats


# ==============================================================================
# Figure 1: DBLP-TVCG 3-stage overview + local canopy-clearing zoom
# ==============================================================================
def render_fig1_tvcg_3stage(exp_dir: Path, out_path: Path) -> dict[str, Any]:
    ds_dir = exp_dir / "cases" / "dblp_tvcg"
    leg_layout = load_json(ds_dir / "legacy_4dir" / "seed-0" / "layout.json")
    leg_metrics = load_json(ds_dir / "legacy_4dir" / "seed-0" / "metrics.json")
    prop_layout = load_json(ds_dir / "proposed_full" / "seed-0" / "layout.json")
    prop_metrics = load_json(ds_dir / "proposed_full" / "seed-0" / "metrics.json")

    vis_leg = compute_single_azimuth_visibility(leg_layout)
    vis_prop = compute_single_azimuth_visibility(prop_layout)

    zoom_box, zoom_stats = select_best_canopy_zoom_region(leg_layout, vis_leg, vis_prop)

    # Shared XY bounds & visual Z lift (same K-1 = 9.0)
    norm_xy = normalize_nodes(prop_layout)
    pts_all = np.asarray(list(norm_xy.values()), dtype=np.float64)
    xmin, ymin = pts_all.min(axis=0)
    xmax, ymax = pts_all.max(axis=0)
    xy_bounds = (xmin - 0.03, xmax + 0.03, ymin - 0.03, ymax + 0.03)
    k_val = int(prop_metrics["K"])
    t_lift = visual_total_lift(k_val)

    fig = plt.figure(figsize=(15.6, 10.6), dpi=200, facecolor="#ffffff")
    gs = gridspec.GridSpec(
        2,
        3,
        figure=fig,
        height_ratios=[1.12, 1.0],
        hspace=0.27,
        wspace=0.06,
        left=0.02,
        right=0.985,
        top=0.835,
        bottom=0.075,
    )

    fig.suptitle(
        "DBLP-TVCG (2015–2017): 3-Stage Visual Comparison & Canopy-Occlusion Resolution (el=35°, az=45°, H_total=K-1=9.0, seed-0)",
        fontsize=12.8,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.972,
    )
    fig.text(
        0.5,
        0.935,
        "Top: Full hypergraph (|V|=1,008, |E|=429, |C|=973 overlaps).  Bottom: Local zoom into highest-gain region (amber dashed frame) showing canopy occlusion resolved.",
        ha="center",
        va="center",
        fontsize=9.3,
        color=MUTED,
    )

    # Legend strip cleanly separated above top panel titles
    legend_handles = [
        Patch(facecolor=LAYER_CMAP(0.20), edgecolor="#0f172a", alpha=0.72, label="Lower layers (visible >=50%)"),
        Patch(facecolor=LAYER_CMAP(0.85), edgecolor="#0f172a", alpha=0.72, label="Upper layers (visible >=50%)"),
        Patch(facecolor=CORAL_FILL, edgecolor=CORAL_EDGE, alpha=0.82, label="Severely occluded face (<50% visible at 45°)"),
        Line2D([0], [0], color=AMBER, lw=1.4, ls="--", label="Local zoom window (bottom row)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.908),
        ncol=4,
        frameon=False,
        fontsize=8.6,
        columnspacing=1.6,
        handlelength=1.8,
    )

    # Determine identical global view limits from Proposed-Full (largest extent with Z rail)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])

    # First render (c) to lock shared 2.5D view_limits for (b) and (c)
    shared_vlim = render_hypergraph_25d(
        ax_c,
        prop_layout,
        planar=False,
        vis_map=vis_prop,
        total_lift=t_lift,
        xy_bounds=xy_bounds,
        highlight_box_xy=zoom_box,
        show_z_rail=True,
    )
    render_hypergraph_25d(
        ax_b,
        leg_layout,
        planar=False,
        vis_map=vis_leg,
        total_lift=t_lift,
        xy_bounds=xy_bounds,
        highlight_box_xy=zoom_box,
        show_z_rail=True,
        view_limits=shared_vlim,
    )
    render_hypergraph_25d(
        ax_a,
        prop_layout,
        planar=True,
        xy_bounds=xy_bounds,
        highlight_box_xy=zoom_box,
        show_z_rail=False,
        view_limits=shared_vlim,
    )

    # Top panel headers & quantitative callouts
    top_specs = [
        (
            ax_a,
            "(a) 2D Planar Input (z = 0)",
            "K = 1 (flat)  |  973 overlapping polygon pairs\nSevere planar clutter (no vertical separation)",
            SLATE,
        ),
        (
            ax_b,
            "(b) Legacy-4Dir (0/1, Uniform Z)",
            f"MVAR = {leg_metrics['mvar']:.4f}  |  SOP50 = {leg_metrics['sop50']}  |  B_phys = {leg_metrics['b_phys']:.1f}  |  P(z) = {leg_metrics['penetration_count']}\nUniform gaps Δh = 1.00 (H = 9.0)",
            CRIMSON,
        ),
        (
            ax_c,
            "(c) Proposed-Full (Canopy-Free + Adaptive Z)",
            f"MVAR = {prop_metrics['mvar']:.4f} (+{prop_metrics['mvar'] - leg_metrics['mvar']:.4f})  |  SOP50 = {prop_metrics['sop50']} ({prop_metrics['sop50'] - leg_metrics['sop50']:+d})  |  B_phys = {prop_metrics['b_phys']:.1f}  |  P(z) = {prop_metrics['penetration_count']}\nAdaptive gaps Δh ∈ [{prop_metrics['dh_min']:.2f}, {prop_metrics['dh_max']:.2f}] (same H = 9.0)",
            BLUE,
        ),
    ]
    for ax_p, title_s, sub_s, accent in top_specs:
        ax_p.set_title(title_s, fontsize=10.4, fontweight="bold", color=TITLE_BLACK, pad=4)
        ax_p.text(
            0.5,
            -0.02,
            sub_s,
            transform=ax_p.transAxes,
            ha="center",
            va="top",
            fontsize=8.0,
            color=INK,
            bbox=dict(
                boxstyle="round,pad=0.35",
                facecolor="#f8fafc",
                edgecolor=accent,
                linewidth=0.9,
            ),
        )

    # Bottom row: Local zoom comparison
    ax_d = fig.add_subplot(gs[1, 0])
    ax_e = fig.add_subplot(gs[1, 1])
    ax_f = fig.add_subplot(gs[1, 2])

    zoom_lift = 0.24  # clear local separation proportional to zoom window (~0.29 width)
    zoom_vlim = render_hypergraph_25d(
        ax_f,
        prop_layout,
        planar=False,
        vis_map=vis_prop,
        total_lift=zoom_lift,
        zoom_box_xy=zoom_box,
        show_pillars=True,
        show_z_rail=True,
    )
    render_hypergraph_25d(
        ax_e,
        leg_layout,
        planar=False,
        vis_map=vis_leg,
        total_lift=zoom_lift,
        zoom_box_xy=zoom_box,
        show_pillars=True,
        show_z_rail=True,
        view_limits=zoom_vlim,
    )
    render_hypergraph_25d(
        ax_d,
        prop_layout,
        planar=True,
        zoom_box_xy=zoom_box,
        show_pillars=False,
        show_z_rail=False,
        view_limits=zoom_vlim,
    )

    n_loc = zoom_stats["count"]
    l_vis = zoom_stats["leg_mean_vis"]
    p_vis = zoom_stats["prop_mean_vis"]
    l_occ = zoom_stats["leg_occ"]
    p_occ = zoom_stats["prop_occ"]

    bot_specs = [
        (
            ax_d,
            "(d) Local Zoom: 2D Planar Cluster",
            f"{n_loc} faces densely piled on z = 0",
            SLATE,
        ),
        (
            ax_e,
            "(e) Local Zoom: Legacy-4Dir (Canopy Occlusion)",
            f"Local mean vis (45°) = {l_vis:.3f}  |  Occluded (<50%) = {l_occ} faces",
            CRIMSON,
        ),
        (
            ax_f,
            "(f) Local Zoom: Proposed-Full (Canopy Cleared)",
            f"Local mean vis (45°) = {p_vis:.3f} (+{p_vis - l_vis:.3f})  |  Occluded (<50%) = {p_occ} ({p_occ - l_occ:+d})",
            TEAL,
        ),
    ]
    for ax_p, title_s, sub_s, accent in bot_specs:
        ax_p.set_title(title_s, fontsize=9.8, fontweight="bold", color=TITLE_BLACK, pad=3)
        ax_p.text(
            0.5,
            -0.02,
            sub_s,
            transform=ax_p.transAxes,
            ha="center",
            va="top",
            fontsize=8.0,
            color=INK,
            bbox=dict(
                boxstyle="round,pad=0.30",
                facecolor="#f8fafc",
                edgecolor=accent,
                linewidth=0.85,
            ),
        )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=200, facecolor="#ffffff")
    plt.close(fig)
    return {
        "zoom_stats": zoom_stats,
        "legacy_mvar": leg_metrics["mvar"],
        "prop_mvar": prop_metrics["mvar"],
    }


# ==============================================================================
# Figure 2: All 6 Public Benchmarks Side-by-Side Gallery
# ==============================================================================
def render_fig2_all6_gallery(exp_dir: Path, out_path: Path) -> None:
    fig = plt.figure(figsize=(16.8, 12.8), dpi=200, facecolor="#ffffff")
    # 3 rows x 2 dataset groups; each dataset group has 2 panels [Legacy | Proposed]
    outer = gridspec.GridSpec(
        3,
        2,
        figure=fig,
        hspace=0.33,
        wspace=0.09,
        left=0.02,
        right=0.985,
        top=0.845,
        bottom=0.038,
    )

    fig.suptitle(
        "All 6 Public Benchmarks: Global Visual Comparison — Legacy-4Dir vs. Proposed-Full (el=35°, az=45°, H_total=K-1, seed-0)",
        fontsize=13.0,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.974,
    )
    fig.text(
        0.5,
        0.944,
        "Each dataset pair shares identical camera angle, XY bounding frame, and total vertical stack height H = K - 1. Coral faces indicate severe occlusion (<50% visible at 45°).",
        ha="center",
        va="center",
        fontsize=9.2,
        color=MUTED,
    )

    legend_handles = [
        Patch(facecolor=LAYER_CMAP(0.20), edgecolor="#0f172a", alpha=0.68, label="Lower layers (visible >=50%)"),
        Patch(facecolor=LAYER_CMAP(0.85), edgecolor="#0f172a", alpha=0.68, label="Upper layers (visible >=50%)"),
        Patch(facecolor=CORAL_FILL, edgecolor=CORAL_EDGE, alpha=0.80, label="Severely occluded (<50% visible at 45°)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.922),
        ncol=3,
        frameon=False,
        fontsize=8.7,
        columnspacing=1.8,
    )

    for idx, (ds_key, ds_label, regime) in enumerate(DATASET_ORDER):
        row = idx // 2
        col = idx % 2
        ds_dir = exp_dir / "cases" / ds_key
        leg_layout = load_json(ds_dir / "legacy_4dir" / "seed-0" / "layout.json")
        leg_metrics = load_json(ds_dir / "legacy_4dir" / "seed-0" / "metrics.json")
        prop_layout = load_json(ds_dir / "proposed_full" / "seed-0" / "layout.json")
        prop_metrics = load_json(ds_dir / "proposed_full" / "seed-0" / "metrics.json")

        vis_leg = compute_single_azimuth_visibility(leg_layout)
        vis_prop = compute_single_azimuth_visibility(prop_layout)

        k_val = int(prop_metrics["K"])
        t_lift = visual_total_lift(k_val)
        dense = k_val >= 25

        norm_xy = normalize_nodes(prop_layout)
        pts_all = np.asarray(list(norm_xy.values()), dtype=np.float64)
        xmin, ymin = pts_all.min(axis=0)
        xmax, ymax = pts_all.max(axis=0)
        xy_bounds = (xmin - 0.03, xmax + 0.03, ymin - 0.03, ymax + 0.03)

        inner = gridspec.GridSpecFromSubplotSpec(
            1, 2, subplot_spec=outer[row, col], wspace=0.04
        )
        ax_l = fig.add_subplot(inner[0, 0])
        ax_r = fig.add_subplot(inner[0, 1])

        shared_vlim = render_hypergraph_25d(
            ax_r,
            prop_layout,
            planar=False,
            vis_map=vis_prop,
            total_lift=t_lift,
            xy_bounds=xy_bounds,
            show_z_rail=True,
            dense_mode=dense,
        )
        render_hypergraph_25d(
            ax_l,
            leg_layout,
            planar=False,
            vis_map=vis_leg,
            total_lift=t_lift,
            xy_bounds=xy_bounds,
            show_z_rail=True,
            dense_mode=dense,
            view_limits=shared_vlim,
        )

        # Group header centered above the pair
        dmvar = prop_metrics["mvar"] - leg_metrics["mvar"]
        dsop = int(prop_metrics["sop50"]) - int(leg_metrics["sop50"])
        dbphys = prop_metrics["b_phys"] - leg_metrics["b_phys"]
        box_l = ax_l.get_position()
        box_r = ax_r.get_position()
        group_cx = 0.5 * (box_l.x0 + box_r.x1)
        group_top = max(box_l.y1, box_r.y1) + 0.023

        panel_letter = chr(ord("a") + idx)
        n_edges = len(prop_layout["hyperedges"])
        fig.text(
            group_cx,
            group_top,
            f"({panel_letter}) {ds_label}  [{regime} · |E|={n_edges}, K={k_val}, H={k_val - 1}]   |   ΔMVAR {dmvar:+.4f}, ΔSOP50 {dsop:+d}",
            ha="center",
            va="bottom",
            fontsize=9.4,
            fontweight="bold",
            color=TITLE_BLACK,
            bbox=dict(
                boxstyle="round,pad=0.22",
                facecolor="#f1f5f9",
                edgecolor=GRID,
                linewidth=0.75,
            ),
        )

        ax_l.set_title("Legacy-4Dir (Uniform Z)", fontsize=8.5, fontweight="bold", color=MUTED, pad=2)
        ax_r.set_title("Proposed-Full (Canopy-Free + Adaptive Z)", fontsize=8.5, fontweight="bold", color=BLUE, pad=2)

        ax_l.text(
            0.5,
            -0.015,
            f"MVAR {leg_metrics['mvar']:.4f} · SOP50 {leg_metrics['sop50']} · B {leg_metrics['b_phys']:.1f}",
            transform=ax_l.transAxes,
            ha="center",
            va="top",
            fontsize=7.6,
            color=INK,
        )
        ax_r.text(
            0.5,
            -0.015,
            f"MVAR {prop_metrics['mvar']:.4f} ({dmvar:+.4f}) · SOP50 {prop_metrics['sop50']} ({dsop:+d}) · B {prop_metrics['b_phys']:.1f} ({dbphys:+.1f})",
            transform=ax_r.transAxes,
            ha="center",
            va="top",
            fontsize=7.6,
            fontweight="bold",
            color=BLUE if dmvar >= 0 else INK,
        )

        # Subtle outer group border
        pad_x = 0.004
        pad_y_bot = 0.024
        pad_y_top = 0.019
        rect = FancyBboxPatch(
            (box_l.x0 - pad_x, min(box_l.y0, box_r.y0) - pad_y_bot),
            (box_r.x1 - box_l.x0) + 2 * pad_x,
            (max(box_l.y1, box_r.y1) - min(box_l.y0, box_r.y0)) + pad_y_bot + pad_y_top,
            boxstyle="round,pad=0.004,rounding_size=0.008",
            facecolor="none",
            edgecolor=LIGHT_GRID,
            linewidth=0.9,
            transform=fig.transFigure,
            zorder=0.5,
        )
        fig.patches.append(rect)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=200, facecolor="#ffffff")
    plt.close(fig)


# ==============================================================================
# Figure 3: 2x2 Constructive x Search Ablation Convergence Curves
# ==============================================================================
def render_fig3_convergence_2x2(exp_dir: Path, out_path: Path) -> None:
    # Load convergence_jvis.csv
    jvis_rows: dict[tuple[str, str], list[tuple[int, float, float]]] = {}
    with (exp_dir / "convergence_jvis.csv").open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            key = (row["dataset"], row["cell"])
            jvis_rows.setdefault(key, []).append(
                (int(row["iteration"]), float(row["j_vis_median"]), float(row["j_vis_iqr"]))
            )
    for k in jvis_rows:
        jvis_rows[k].sort(key=lambda x: x[0])

    # Load convergence_mvar.csv
    mvar_rows: dict[tuple[str, str], list[tuple[int, float, int]]] = {}
    with (exp_dir / "convergence_mvar.csv").open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            key = (row["dataset"], row["cell"])
            mvar_rows.setdefault(key, []).append(
                (int(row["budget"]), float(row["mvar"]), int(row["sop50"]))
            )
    for k in mvar_rows:
        mvar_rows[k].sort(key=lambda x: x[0])

    # Legacy seed-0 MVAR baselines for bottom row
    legacy_mvar_s0: dict[str, float] = {}
    for ds_key, _ in REP3_CONVERGENCE:
        m = load_json(exp_dir / "cases" / ds_key / "legacy_4dir" / "seed-0" / "metrics.json")
        legacy_mvar_s0[ds_key] = float(m["mvar"])

    fig = plt.figure(figsize=(15.4, 11.4), dpi=200, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        2,
        1,
        figure=fig,
        height_ratios=[2.05, 1.05],
        hspace=0.27,
        left=0.06,
        right=0.975,
        top=0.875,
        bottom=0.06,
    )
    top_gs = gridspec.GridSpecFromSubplotSpec(2, 3, subplot_spec=outer[0], hspace=0.36, wspace=0.24)
    bot_gs = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[1], wspace=0.24)

    fig.suptitle(
        "2×2 Constructive × Search Ablation Convergence (Phase 3A, 20,000 SA Iterations)",
        fontsize=13.2,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.972,
    )
    fig.text(
        0.5,
        0.938,
        "Top (a–f): Objective J_vis (↓) across all 6 public benchmarks (5-seed median ± IQR/2).   Bottom (g–i): Independent exact 2.5D MVAR (↑) vs. budget (seed-0).",
        ha="center",
        va="center",
        fontsize=9.3,
        color=MUTED,
    )

    cell_order = ("dsatur_uniform", "dsatur_guided", "ccs_uniform", "ccs_guided")
    xticks = [0, 5000, 10000, 15000, 20000]
    xtick_labels = ["0", "5k", "10k", "15k", "20k"]

    # Top 6 panels: J_vis convergence
    for idx, (ds_key, ds_title) in enumerate(CONVERGENCE_ORDER):
        ax = fig.add_subplot(top_gs[idx // 3, idx % 3])
        ax.grid(True, color=LIGHT_GRID, linestyle="--", linewidth=0.65, alpha=0.9, zorder=0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        ds_init = jvis_rows[(ds_key, "dsatur_uniform")][0][1]
        ccs_init = jvis_rows[(ds_key, "ccs_guided")][0][1]
        du_final = jvis_rows[(ds_key, "dsatur_uniform")][-1][1]
        cg_final = jvis_rows[(ds_key, "ccs_guided")][-1][1]
        init_drop_pct = (ds_init - ccs_init) / ds_init * 100.0

        all_y_vals = []
        for cell in cell_order:
            pts = jvis_rows[(ds_key, cell)]
            xs = np.array([p[0] for p in pts], dtype=np.float64)
            ys = np.array([p[1] for p in pts], dtype=np.float64)
            iqr = np.array([p[2] for p in pts], dtype=np.float64)
            st = CELL_STYLES[cell]
            ax.fill_between(
                xs,
                ys - 0.5 * iqr,
                ys + 0.5 * iqr,
                color=st["color"],
                alpha=0.12,
                linewidth=0,
                zorder=st["zorder"] - 1,
            )
            ax.plot(
                xs,
                ys,
                color=st["color"],
                linestyle=st["ls"],
                linewidth=st["lw"],
                marker=st["marker"],
                markersize=st["ms"],
                markevery=[0, 3, 5, 7, 10],
                zorder=st["zorder"],
            )
            all_y_vals.extend(list(ys - 0.5 * iqr))
            all_y_vals.extend(list(ys + 0.5 * iqr))

        ymin, ymax = min(all_y_vals), max(all_y_vals)
        yrange = max(1e-3, ymax - ymin)
        ax.set_ylim(ymin - 0.08 * yrange, ymax + 0.14 * yrange)
        ax.set_xlim(-600, 20800)
        ax.set_xticks(xticks)
        ax.set_xticklabels(xtick_labels, fontsize=8.3)
        ax.tick_params(axis="y", labelsize=8.3)

        # Annotate iter=0 CCS drop cleanly (avoid curve collision on TVCG)
        ann_x = 8000 if ds_key == "dblp_tvcg" else 4400
        ann_y = (
            ds_init - 0.15 * (ds_init - ccs_init)
            if ds_key == "dblp_tvcg"
            else ccs_init + 0.56 * (ds_init - ccs_init)
        )
        ax.annotate(
            f"CCS iter 0:\n-{init_drop_pct:.1f}%",
            xy=(200, ccs_init),
            xytext=(ann_x, ann_y),
            fontsize=7.7,
            fontweight="bold",
            color=BLUE,
            ha="left",
            va="center",
            arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.0, connectionstyle="arc3,rad=0.14"),
            bbox=dict(boxstyle="round,pad=0.22", facecolor="#eff6ff", edgecolor=BLUE, lw=0.7),
            zorder=8,
        )

        # Highlight datasets where CCS iter=0 substantially beats DSATUR+Uniform at 20k
        if (du_final - ccs_init) > 0.01 * yrange:
            ax.axhline(ccs_init, color=TEAL, linestyle=":", linewidth=1.15, alpha=0.9, zorder=2)
            ax.text(
                19700,
                ccs_init + 0.028 * yrange,
                "CCS iter 0 < DSATUR+Unif 20k",
                fontsize=7.2,
                fontweight="bold",
                color=TEAL,
                ha="right",
                va="bottom",
                bbox=dict(boxstyle="round,pad=0.15", facecolor="#ffffff", edgecolor="none", alpha=0.9),
                zorder=8,
            )

        letter = chr(ord("a") + idx)
        ax.set_title(f"({letter}) {ds_title}", fontsize=9.8, fontweight="bold", color=TITLE_BLACK, pad=6)
        if idx % 3 == 0:
            ax.set_ylabel("Objective $J_{\\mathrm{vis}}$ (↓)", fontsize=8.8, fontweight="bold")
        if idx >= 3:
            ax.set_xlabel("SA Iterations", fontsize=8.6)

        # Compact final value tag in upper right
        ax.text(
            0.98,
            0.96,
            f"20k: {cg_final:,.1f} vs. {du_final:,.1f}",
            transform=ax.transAxes,
            ha="right",
            va="top",
            fontsize=7.4,
            color=MUTED,
            bbox=dict(boxstyle="round,pad=0.18", facecolor="#f8fafc", edgecolor=LIGHT_GRID, lw=0.6),
        )

    # Bottom 3 panels: Independent MVAR vs budget
    for idx, (ds_key, ds_title) in enumerate(REP3_CONVERGENCE):
        ax = fig.add_subplot(bot_gs[0, idx])
        ax.grid(True, color=LIGHT_GRID, linestyle="--", linewidth=0.65, alpha=0.9, zorder=0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        all_y = [legacy_mvar_s0[ds_key]]
        for cell in cell_order:
            pts = mvar_rows[(ds_key, cell)]
            xs = np.array([p[0] for p in pts], dtype=np.float64)
            ys = np.array([p[1] for p in pts], dtype=np.float64)
            st = CELL_STYLES[cell]
            ax.plot(
                xs,
                ys,
                color=st["color"],
                linestyle=st["ls"],
                linewidth=st["lw"],
                marker=st["marker"],
                markersize=st["ms"] + 0.3,
                zorder=st["zorder"],
            )
            all_y.extend(list(ys))

        leg_v = legacy_mvar_s0[ds_key]
        ax.axhline(leg_v, color=CRIMSON, linestyle=":", linewidth=1.4, zorder=2.5)
        ymin, ymax = min(all_y), max(all_y)
        yrange = max(1e-3, ymax - ymin)
        ax.set_ylim(ymin - 0.12 * yrange, ymax + 0.14 * yrange)
        ax.set_xlim(-600, 20800)
        ax.set_xticks(xticks)
        ax.set_xticklabels(xtick_labels, fontsize=8.3)
        ax.tick_params(axis="y", labelsize=8.3)

        leg_below = ds_key == "dblp_tpami_2020"
        ax.text(
            19700,
            leg_v - 0.035 * yrange if leg_below else leg_v + 0.03 * yrange,
            f"Legacy-4Dir (20k) = {leg_v:.4f}",
            fontsize=7.6,
            fontweight="bold",
            color=CRIMSON,
            ha="right",
            va="top" if leg_below else "bottom",
            bbox=dict(boxstyle="round,pad=0.15", facecolor="#ffffff", edgecolor="none", alpha=0.88),
            zorder=8,
        )

        letter = chr(ord("g") + idx)
        ax.set_title(f"({letter}) {ds_title} — Independent MVAR (↑)", fontsize=9.8, fontweight="bold", color=TITLE_BLACK, pad=6)
        ax.set_xlabel("SA Iteration Budget", fontsize=8.6)
        if idx == 0:
            ax.set_ylabel("Exact 2.5D MVAR (↑)", fontsize=8.8, fontweight="bold")

    # Shared top legend
    handles = [
        Line2D(
            [0],
            [0],
            color=CELL_STYLES[c]["color"],
            ls=CELL_STYLES[c]["ls"],
            lw=CELL_STYLES[c]["lw"],
            marker=CELL_STYLES[c]["marker"],
            ms=CELL_STYLES[c]["ms"] + 0.5,
            label=CELL_STYLES[c]["label"],
        )
        for c in cell_order
    ]
    handles.append(
        Line2D([0], [0], color=CRIMSON, ls=":", lw=1.5, label="Legacy-4Dir baseline (20k, seed-0)")
    )
    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.916),
        ncol=5,
        frameon=False,
        fontsize=8.6,
        columnspacing=1.35,
        handlelength=2.1,
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=200, facecolor="#ffffff")
    plt.close(fig)


# ==============================================================================
# Figure 4: Stage-2 Water-Filling Adaptive Z-Spacing Profiles
# ==============================================================================
def render_fig4_adaptive_z_profiles(exp_dir: Path, out_path: Path) -> None:
    fig = plt.figure(figsize=(16.0, 12.4), dpi=200, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        2,
        1,
        figure=fig,
        height_ratios=[3.35, 1.0],
        hspace=0.25,
        left=0.055,
        right=0.975,
        top=0.840,
        bottom=0.052,
    )
    top_grid = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=outer[0], hspace=0.38, wspace=0.22)
    bot_grid = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], wspace=0.24)

    fig.suptitle(
        "Stage-2 Water-Filling Adaptive Z-Spacing Profiles Under Fixed Total Height (H_total = K - 1, seed-0)",
        fontsize=13.2,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.972,
    )
    fig.text(
        0.5,
        0.940,
        "Non-uniform gap allocation Δh_k widens congested middle gaps (high C_k) while compressing sparse boundary gaps to keep ∑Δh_k = K - 1 strictly fixed and control passing pillars T_k.",
        ha="center",
        va="center",
        fontsize=9.1,
        color=MUTED,
    )

    legend_handles = [
        Patch(facecolor=BLUE, alpha=0.82, label="Expanded gap (Δh_k ≥ 1.0)"),
        Patch(facecolor="#94a3b8", alpha=0.78, label="Compressed gap (Δh_k < 1.0)"),
        Line2D([0], [0], color=INK, ls="--", lw=1.1, label="Uniform spacing (Δh = 1.0)"),
        Line2D([0], [0], color=CRIMSON, lw=1.9, marker="o", ms=4.0, label="Normalized congestion pressure C_k"),
        Patch(facecolor=INDIGO, alpha=0.45, label="Passing vertex pillars T_k"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.912),
        ncol=5,
        frameon=False,
        fontsize=8.5,
        columnspacing=1.4,
    )

    # Top 2x2: K >= 10 benchmarks
    for idx, (ds_key, ds_title) in enumerate(HIGH_LAYER_DATASETS):
        layout = load_json(exp_dir / "cases" / ds_key / "proposed_full" / "seed-0" / "layout.json")
        metrics = load_json(exp_dir / "cases" / ds_key / "proposed_full" / "seed-0" / "metrics.json")
        zs = layout["z_spacing"]
        dh = np.asarray(zs["delta_h"], dtype=np.float64)
        cong = np.asarray(zs["congestion"], dtype=np.float64)
        pillars = np.asarray(zs["pillars"], dtype=np.float64)
        heights = np.asarray(layout["layer_heights"], dtype=np.float64)
        k_val = int(metrics["K"])
        n_gaps = len(dh)
        ks = np.arange(n_gaps)

        sub = gridspec.GridSpecFromSubplotSpec(
            2,
            2,
            subplot_spec=top_grid[idx // 2, idx % 2],
            height_ratios=[1.75, 1.0],
            width_ratios=[1.0, 0.19],
            hspace=0.14,
            wspace=0.22,
        )
        ax_top = fig.add_subplot(sub[0, 0])
        ax_bot = fig.add_subplot(sub[1, 0], sharex=ax_top)
        ax_rail = fig.add_subplot(sub[:, 1])

        # Upper plot: Delta h_k bars + C_k curve on twin axis
        bar_cols = [BLUE if v >= 1.0 else "#94a3b8" for v in dh]
        ax_top.bar(ks, dh, width=0.76, color=bar_cols, alpha=0.84, edgecolor="none", zorder=3)
        ax_top.axhline(1.0, color=INK, linestyle="--", linewidth=1.05, zorder=4)
        ax_top.axhline(zs["delta_min"], color=LIGHT_MUTED, linestyle=":", linewidth=0.8, zorder=2)
        ax_top.grid(True, axis="y", color=LIGHT_GRID, linestyle="--", linewidth=0.6, zorder=0)
        ax_top.spines["top"].set_visible(False)
        ax_top.set_ylabel("Gap $\\Delta h_k$", fontsize=8.4, fontweight="bold", color=BLUE)
        ax_top.set_ylim(0.0, max(1.42, float(dh.max()) * 1.18))
        ax_top.tick_params(axis="x", labelbottom=False)
        ax_top.tick_params(axis="y", labelsize=8.0)

        ax_c = ax_top.twinx()
        ax_c.spines["top"].set_visible(False)
        ms_c = 4.0 if n_gaps <= 18 else 2.4
        ax_c.plot(
            ks,
            cong,
            color=CRIMSON,
            linewidth=1.8,
            marker="o",
            markersize=ms_c,
            zorder=5,
        )
        ax_c.set_ylabel("Congestion $C_k$", fontsize=8.2, fontweight="bold", color=CRIMSON)
        ax_c.set_ylim(0.0, max(1.5, float(cong.max()) * 1.18))
        ax_c.tick_params(axis="y", labelsize=8.0, colors=CRIMSON)

        # Lower plot: Passing pillars T_k
        ax_bot.bar(ks, pillars, width=0.76, color=INDIGO, alpha=0.48, edgecolor=INDIGO, linewidth=0.4, zorder=3)
        ax_bot.grid(True, axis="y", color=LIGHT_GRID, linestyle="--", linewidth=0.6, zorder=0)
        ax_bot.spines["top"].set_visible(False)
        ax_bot.spines["right"].set_visible(False)
        ax_bot.set_ylabel("Pillars $T_k$", fontsize=8.2, fontweight="bold", color=INDIGO)
        ax_bot.set_xlabel("Gap index $k$ (between $L_k$ and $L_{k+1}$)", fontsize=8.1)
        ax_bot.set_ylim(0.0, max(1.0, float(pillars.max()) * 1.22))
        ax_bot.tick_params(axis="both", labelsize=8.0)
        if n_gaps <= 16:
            ax_bot.set_xticks(ks)
        else:
            step = 5 if n_gaps <= 36 else 10
            ax_bot.set_xticks(list(range(0, n_gaps, step)) + [n_gaps - 1])

        # Right vertical height-rail comparison (Uniform vs Adaptive, H_total = K-1 fixed)
        ax_rail.set_xlim(-0.15, 1.15)
        ax_rail.set_ylim(-0.04 * (k_val - 1), (k_val - 1) * 1.06)
        ax_rail.axis("off")
        u_h = np.arange(k_val, dtype=np.float64)
        ax_rail.plot([0.12, 0.12], [0, k_val - 1], color=SLATE, lw=1.1, zorder=2)
        ax_rail.plot([0.88, 0.88], [0, k_val - 1], color=BLUE, lw=1.3, zorder=2)
        for li in range(k_val):
            shift = heights[li] - u_h[li]
            col_link = BLUE if abs(shift) > 0.12 else LIGHT_GRID
            alpha_link = 0.72 if abs(shift) > 0.12 else 0.75
            ax_rail.plot(
                [0.12, 0.88],
                [u_h[li], heights[li]],
                color=col_link,
                lw=0.75 if k_val <= 20 else 0.55,
                alpha=alpha_link,
                zorder=3,
            )
            ax_rail.scatter([0.12], [u_h[li]], s=7 if k_val <= 20 else 3.5, color=SLATE, zorder=4)
            ax_rail.scatter([0.88], [heights[li]], s=8 if k_val <= 20 else 4.0, color=BLUE, zorder=4)
        ax_rail.text(0.12, (k_val - 1) * 1.03, "Unif.", fontsize=7.0, ha="center", va="bottom", color=MUTED, fontweight="bold")
        ax_rail.text(0.88, (k_val - 1) * 1.03, "Adap.", fontsize=7.0, ha="center", va="bottom", color=BLUE, fontweight="bold")
        ax_rail.text(0.50, -0.025 * (k_val - 1), f"H={k_val - 1}", fontsize=7.2, ha="center", va="top", color=INK, fontweight="bold")

        # Panel title spanning top axis
        tz_ms = float(zs["solve_seconds"]) * 1000.0
        kkt = float(zs["kkt_residual"]["max_residual"])
        ax_top.set_title(
            f"{ds_title}  (K={k_val}, ∑Δh={dh.sum():.1f})   |   Δh∈[{dh.min():.2f}, {dh.max():.2f}] · t_z={tz_ms:.2f}ms · KKT={kkt:.1e}",
            fontsize=9.1,
            fontweight="bold",
            color=TITLE_BLACK,
            loc="left",
            pad=7,
        )

    # Bottom row: K=3 sparse datasets (compact complete coverage of all 6 benchmarks)
    for idx, (ds_key, ds_title) in enumerate(LOW_LAYER_DATASETS):
        layout = load_json(exp_dir / "cases" / ds_key / "proposed_full" / "seed-0" / "layout.json")
        zs = layout["z_spacing"]
        dh = np.asarray(zs["delta_h"], dtype=np.float64)
        cong = np.asarray(zs["congestion"], dtype=np.float64)
        pillars = np.asarray(zs["pillars"], dtype=np.float64)
        tz_ms = float(zs["solve_seconds"]) * 1000.0
        kkt = float(zs["kkt_residual"]["max_residual"])

        ax = fig.add_subplot(bot_grid[0, idx])
        x_pos = np.arange(len(dh))
        width = 0.25
        ax.bar(x_pos - width, dh, width=width, color=BLUE, alpha=0.85, label="Δh_k")
        ax.bar(x_pos, cong, width=width, color=CRIMSON, alpha=0.78, label="C_k")
        # Plot normalized pillars on same scale, annotate raw T_k above bar
        p_norm = np.asarray(zs["normalized_pillars"], dtype=np.float64)
        ax.bar(x_pos + width, p_norm, width=width, color=INDIGO, alpha=0.55, label="T_k / mean(T)")
        ax.axhline(1.0, color=INK, linestyle="--", linewidth=0.95)
        ax.grid(True, axis="y", color=LIGHT_GRID, linestyle="--", linewidth=0.6)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        ymax_b = max(float(dh.max()), float(cong.max()), float(p_norm.max()), 1.2) * 1.32
        ax.set_ylim(0.0, ymax_b)
        ax.set_xticks(x_pos)
        ax.set_xticklabels([f"Gap k={k} (L{k}–L{k+1})" for k in range(len(dh))], fontsize=8.3)
        ax.set_ylabel("Value / Norm.", fontsize=8.2, fontweight="bold")
        ax.tick_params(axis="y", labelsize=8.0)

        label_bg = dict(facecolor="#ffffff", edgecolor="none", alpha=0.88, pad=0.7)
        for k_i in range(len(dh)):
            ax.text(x_pos[k_i] - width, dh[k_i] + 0.03 * ymax_b, f"Δh={dh[k_i]:.3f}", ha="center", va="bottom", fontsize=7.5, color=BLUE, fontweight="bold", bbox=label_bg, zorder=6)
            ax.text(x_pos[k_i], cong[k_i] + 0.03 * ymax_b, f"C={cong[k_i]:.2f}", ha="center", va="bottom", fontsize=7.5, color=CRIMSON, bbox=label_bg, zorder=6)
            ax.text(x_pos[k_i] + width, p_norm[k_i] + 0.03 * ymax_b, f"T={int(pillars[k_i])}", ha="center", va="bottom", fontsize=7.5, color=INDIGO, bbox=label_bg, zorder=6)

        ax.set_title(
            f"{ds_title}  |  ∑Δh = {dh.sum():.3f} (H=2.0) · t_z={tz_ms:.2f}ms · KKT={kkt:.1e}",
            fontsize=9.1,
            fontweight="bold",
            color=TITLE_BLACK,
            loc="left",
            pad=6,
        )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=200, facecolor="#ffffff")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Render 4 Phase 3A visual comparison PNG figures for visnotes_canopy_bench_01."
    )
    parser.add_argument(
        "--exp-dir",
        type=Path,
        default=ROOT / "results" / "experiments" / "visnotes_canopy_bench_01",
        help="Path to Phase 3A experiment results directory.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="Output figures directory (default: <exp-dir>/figures).",
    )
    args = parser.parse_args()

    setup_rcparams()
    exp_dir = args.exp_dir.resolve()
    out_dir = (exp_dir / "figures") if args.out_dir is None else args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    fig1_path = out_dir / "overview_tvcg_3stage.png"
    fig2_path = out_dir / "overview_all6_gallery.png"
    fig3_path = out_dir / "convergence_2x2.png"
    fig4_path = out_dir / "adaptive_z_profiles.png"

    info1 = render_fig1_tvcg_3stage(exp_dir, fig1_path)
    print(f"[1/4] Generated {fig1_path}  (zoom_stats={info1['zoom_stats']})")

    render_fig2_all6_gallery(exp_dir, fig2_path)
    print(f"[2/4] Generated {fig2_path}")

    render_fig3_convergence_2x2(exp_dir, fig3_path)
    print(f"[3/4] Generated {fig3_path}")

    render_fig4_adaptive_z_profiles(exp_dir, fig4_path)
    print(f"[4/4] Generated {fig4_path}")


if __name__ == "__main__":
    main()
