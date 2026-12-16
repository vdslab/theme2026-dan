#!/usr/bin/env python3
"""Render the 4 overview visual comparison figures for visnotes_scale_1k_bench_01 (|E| >= 1,000).

Generates publication-grade, white-background PNG figures strictly from saved
definitive benchmark data (`results/experiments/visnotes_scale_1k_bench_01/`):
  1. figures/overview_all7_gallery.png
     All 7 large-scale public benchmarks side-by-side:
     2D Planar (z=0) vs. Legacy-4Dir (Uniform Z) vs. Proposed-Full (Canopy-Free + Adaptive Z),
     using each method's median-MVAR seed at identical camera (el=35 deg, az=45 deg).
  2. figures/overview_rep_3stage.png
     Representative 3-stage comparison + local canopy-clearing zoom on
     IEEE TVCG (2013-2020) Primal (Oliver et al. 2025, |E|=1,570, K=42, real published 2D XY).
  3. figures/convergence_2x2.png
     2x2 Constructive x Search ablation convergence curves from
     convergence_jvis.csv (all 7 benchmarks, median +/- IQR/2) and
     convergence_mvar.csv (representative 3 benchmarks, seed-0).
  4. figures/adaptive_z_profiles.png
     Stage-2 Water-Filling adaptive Z-spacing profiles (Delta h_k,
     normalized congestion C_k, passing pillars T_k, and fixed-height
     uniform-vs-adaptive height rail) across all 7 large-scale benchmarks
     (full-width bottom row dedicated to K=85 email-Enron).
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
from matplotlib.patches import FancyBboxPatch, Patch, Polygon as MplPolygon
import matplotlib.pyplot as plt
import numpy as np
from shapely import STRtree
from shapely.ops import unary_union

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_visibility import (
    Z_STEP_RATIO,
    extract_layers,
    extract_normalized_faces,
    project_polygon,
    projection_matrix,
)

# Color palette matching Phase 3A & pacificvis2027-visnotes-dan scripts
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

DATASET_SPECS: tuple[tuple[str, str, str], ...] = (
    ("dblp_tvcg_2015_2017_dual", "TVCG '15–'17 Dual", "HGPolyVis Pub-2D"),
    ("dblp_tpami_2013_2020_dual", "TPAMI '13–'20 Dual", "HGPolyVis Pub-2D"),
    ("dblp_tvcg_2013_2020_dual", "TVCG '13–'20 Dual", "HGPolyVis Pub-2D"),
    ("vispubdata_2010_2021_lcc", "Vispubdata '10–'21 LCC", "IEEE VIS Co-auth."),
    ("cornell_contact_high_school_top1050", "Contact-HS Top-1050", "Cornell ScHoLP"),
    ("dblp_tvcg_2013_2020", "TVCG '13–'20 Primal", "Oliver '25 Pub-2D"),
    ("cornell_email_enron_full", "email-Enron (Full, 3s)", "Cornell ScHoLP"),
)

REP_DATASET_KEY = "dblp_tvcg_2013_2020"
REP_DATASET_TITLE = "IEEE TVCG (2013–2020) Primal — Oliver et al. 2025 Published 2D"

REP3_MVAR_SPECS: tuple[tuple[str, str], ...] = (
    ("dblp_tvcg_2013_2020", "TVCG '13–'20 Primal (K=42)"),
    ("vispubdata_2010_2021_lcc", "Vispubdata '10–'21 LCC (K=38)"),
    ("cornell_contact_high_school_top1050", "Contact-HS Top-1050 (K=36)"),
)

ADAPTIVE_GRID_TOP6: tuple[tuple[str, str], ...] = (
    ("dblp_tvcg_2015_2017_dual", "(a) TVCG '15–'17 Dual"),
    ("dblp_tpami_2013_2020_dual", "(b) TPAMI '13–'20 Dual"),
    ("dblp_tvcg_2013_2020_dual", "(c) TVCG '13–'20 Dual"),
    ("cornell_contact_high_school_top1050", "(d) Contact-HS Top-1050"),
    ("vispubdata_2010_2021_lcc", "(e) Vispubdata '10–'21 LCC"),
    ("dblp_tvcg_2013_2020", "(f) TVCG '13–'20 Primal"),
)

ADAPTIVE_BOTTOM_KEY = "cornell_email_enron_full"
ADAPTIVE_BOTTOM_TITLE = "(g) Cornell email-Enron (Full Unique, 3s)"

CELL_STYLES: dict[str, dict[str, Any]] = {
    "dsatur_uniform": {
        "label": "DSATUR + Uniform SA",
        "color": SLATE,
        "ls": "--",
        "lw": 1.6,
        "marker": "s",
        "ms": 4.0,
        "zorder": 3,
    },
    "dsatur_guided": {
        "label": "DSATUR + Guided SA",
        "color": AMBER,
        "ls": "-.",
        "lw": 1.8,
        "marker": "^",
        "ms": 4.6,
        "zorder": 4,
    },
    "ccs_uniform": {
        "label": "CCS + Uniform SA",
        "color": TEAL,
        "ls": "--",
        "lw": 1.8,
        "marker": "D",
        "ms": 4.0,
        "zorder": 5,
    },
    "ccs_guided": {
        "label": "CCS + Guided SA (Proposed)",
        "color": BLUE,
        "ls": "-",
        "lw": 2.3,
        "marker": "o",
        "ms": 4.8,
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


def select_median_seed(summary: dict[str, Any], ds_key: str, method: str) -> int:
    """Return the seed whose MVAR equals (or is closest to) the method's median."""
    runs = summary["datasets"][ds_key]["methods"][method]["runs"]
    med = float(summary["datasets"][ds_key]["methods"][method]["agg"]["mvar"]["median"])
    best = min(runs, key=lambda r: (abs(float(r["mvar"]) - med), int(r["seed"])))
    return int(best["seed"])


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
    if num_layers <= 1:
        return 0.0
    if num_layers <= 10:
        return 0.38
    if num_layers <= 25:
        return 0.50
    if num_layers <= 45:
        return 0.62
    return 0.72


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
    """Compute exact 2.5D union visibility ratio per face at the rendered viewpoint."""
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
    z_vis_step: float | None = None,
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
        eff_step = 0.0
        eff_lift = 0.0
    else:
        raw_heights = data.get("layer_heights")
        if raw_heights is not None:
            heights = np.asarray(raw_heights, dtype=np.float64)
            num_layers = len(heights)
        else:
            heights = np.arange(num_layers, dtype=np.float64)
        h_span = float(heights[-1] - heights[0]) if num_layers > 1 else 1.0
        if z_vis_step is not None:
            eff_step = float(z_vis_step)
            eff_lift = h_span * eff_step
        else:
            eff_lift = visual_total_lift(num_layers)
            eff_step = eff_lift / h_span if h_span > 1e-12 else 0.0

    if zoom_box_xy is not None:
        px0, px1, py0, py1 = zoom_box_xy
    else:
        px0, px1, py0, py1 = bxmin, bxmax, bymin, bymax
    base_corners = np.array([[px0, py0], [px1, py0], [px1, py1], [px0, py1]], dtype=np.float64)
    proj_base = project_xy_array(base_corners, 0.0, eff_step)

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

    grid_segs = []
    for t in (0.25, 0.5, 0.75):
        gx = px0 + t * (px1 - px0)
        gy = py0 + t * (py1 - py0)
        grid_segs.append(project_xy_array(np.array([[gx, py0], [gx, py1]]), 0.0, eff_step))
        grid_segs.append(project_xy_array(np.array([[px0, gy], [px1, gy]]), 0.0, eff_step))
    ax.add_collection(
        LineCollection(grid_segs, colors=LIGHT_GRID, linewidths=0.45, linestyles="-", zorder=1.2)
    )

    if not planar and eff_lift > 0.0:
        top_corners = project_xy_array(base_corners, float(heights[-1]), eff_step)
        for ci in (0, 1, 3):
            ax.plot(
                [proj_base[ci, 0], top_corners[ci, 0]],
                [proj_base[ci, 1], top_corners[ci, 1]],
                color=LIGHT_GRID,
                linewidth=0.6,
                linestyle="--",
                zorder=1.3,
            )
        for c_a, c_b in ((0, 1), (0, 3)):
            ax.plot(
                [top_corners[c_a, 0], top_corners[c_b, 0]],
                [top_corners[c_a, 1], top_corners[c_b, 1]],
                color=LIGHT_GRID,
                linewidth=0.55,
                linestyle=":",
                zorder=1.3,
            )

    faces = extract_normalized_faces(data)
    yaw = math.radians(RENDER_AZIMUTH)
    cy, sy = math.cos(yaw), math.sin(yaw)

    def poly_in_zoom(poly: Any) -> bool:
        if zoom_box_xy is None:
            return True
        zx0, zx1, zy0, zy1 = zoom_box_xy
        c = poly.centroid
        return (zx0 <= c.x <= zx1) and (zy0 <= c.y <= zy1)

    draw_items: list[tuple[float, float, int, list[np.ndarray]]] = []
    included_eids: set[int] = set()
    for eid, poly, _ in faces:
        if not poly_in_zoom(poly):
            continue
        included_eids.add(eid)
        h_val = 0.0 if planar else float(heights[int(layers[eid])])
        cent = poly.centroid
        depth = cy * cent.x + sy * cent.y
        rings = extract_poly_rings(poly)
        if rings:
            draw_items.append((h_val, depth, eid, rings))

    draw_items.sort(key=lambda item: (item[0], item[1], item[2]))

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
            p0 = project_xy_array(np.array([[nx, ny]]), float(heights[lo]), eff_step)[0]
            p1 = project_xy_array(np.array([[nx, ny]]), float(heights[hi]), eff_step)[0]
            pillar_segs.append(np.vstack([p0, p1]))
            span = hi - lo
            pillar_cols.append(to_rgba(CRIMSON, 0.45) if span >= 8 else to_rgba(SLATE, 0.30))
        if pillar_segs:
            ax.add_collection(
                LineCollection(pillar_segs, colors=pillar_cols, linewidths=0.75, zorder=2.2)
            )

    verts_list: list[np.ndarray] = []
    face_colors: list[tuple[float, float, float, float]] = []
    edge_colors: list[tuple[float, float, float, float]] = []
    line_widths: list[float] = []

    h_denom = float(heights[-1] - heights[0]) if (not planar and num_layers > 1) else 1.0
    if planar:
        base_alpha = 0.14 if dense_mode else 0.22
        edge_lw = 0.26 if dense_mode else 0.44
    else:
        base_alpha = 0.38 if dense_mode else 0.62
        edge_lw = 0.24 if dense_mode else 0.44

    for h_val, _, eid, rings in draw_items:
        h_norm = (h_val - float(heights[0])) / h_denom if not planar else 0.35
        is_occluded = (not planar) and (vis_map is not None) and (vis_map.get(eid, 1.0) < 0.50)

        for ring in rings:
            proj_ring = project_xy_array(ring, h_val, eff_step)
            verts_list.append(proj_ring)
            if planar:
                face_colors.append(to_rgba("#2563eb", base_alpha))
                edge_colors.append(to_rgba("#1e3a8a", 0.52))
                line_widths.append(edge_lw)
            elif is_occluded:
                face_colors.append(to_rgba(CORAL_FILL, min(0.76, base_alpha + 0.14)))
                edge_colors.append(to_rgba(CORAL_EDGE, 0.78))
                line_widths.append(edge_lw * 1.18)
            else:
                rgba = LAYER_CMAP(0.10 + 0.82 * h_norm)
                face_colors.append((rgba[0], rgba[1], rgba[2], base_alpha))
                edge_colors.append(to_rgba("#0f172a", 0.38 if dense_mode else 0.48))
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

    if highlight_box_xy is not None:
        hx0, hx1, hy0, hy1 = highlight_box_xy
        h_corners = np.array([[hx0, hy0], [hx1, hy0], [hx1, hy1], [hx0, hy1]], dtype=np.float64)
        hb_proj = project_xy_array(h_corners, 0.0, eff_step)
        ax.add_patch(
            MplPolygon(
                hb_proj,
                closed=True,
                facecolor="none",
                edgecolor=AMBER,
                linewidth=1.4,
                linestyle="--",
                zorder=5.5,
            )
        )
        if not planar and eff_lift > 0.0:
            ht_proj = project_xy_array(h_corners, float(heights[-1]), eff_step)
            ax.add_patch(
                MplPolygon(
                    ht_proj,
                    closed=True,
                    facecolor="none",
                    edgecolor=AMBER,
                    linewidth=1.15,
                    linestyle="--",
                    alpha=0.85,
                    zorder=5.5,
                )
            )

    rail_extra_x = 0.0
    if show_z_rail and not planar and num_layers > 1 and eff_lift > 0.0:
        right_pt = project_xy_array(np.array([[px0, py1]]), 0.0, eff_step)[0]
        span_x = float(proj_base[:, 0].max() - proj_base[:, 0].min()) or 1.0
        rail_x = float(right_pt[0]) + 0.045 * span_x
        y0_rail = float(right_pt[1])
        y1_rail = y0_rail + eff_lift
        ax.plot([rail_x, rail_x], [y0_rail, y1_rail], color=LIGHT_MUTED, linewidth=0.9, zorder=5.0)
        tick_w = 0.022 * span_x
        tick_stride = 2 if num_layers > 60 else 1
        for idx_l, hv in enumerate(heights):
            is_end = idx_l == 0 or idx_l == num_layers - 1
            if not is_end and (idx_l % tick_stride != 0):
                continue
            ty = y0_rail + float(hv) * eff_step
            ax.plot(
                [rail_x - tick_w * 0.5, rail_x + tick_w * (1.1 if is_end else 0.72)],
                [ty, ty],
                color=INK if is_end else BLUE,
                linewidth=0.9 if is_end else (0.45 if num_layers > 25 else 0.7),
                alpha=0.95 if is_end else 0.82,
                zorder=5.1,
            )
        fs_rail = 6.5 if zoom_box_xy is None else 6.8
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
        rail_extra_x = 0.17 * span_x

    if view_limits is None:
        all_x = list(proj_base[:, 0])
        all_y = list(proj_base[:, 1])
        if not planar and eff_lift > 0.0:
            top_base = project_xy_array(base_corners, float(heights[-1]), eff_step)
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
    half_width: float = 0.11,
) -> tuple[tuple[float, float, float, float], dict[str, Any]]:
    """Select the local spatial cluster with strongest canopy-clearing visibility gain."""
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
        if len(in_win) < 18 or len(in_win) > 85:
            continue
        leg_vals = [vis_legacy.get(eid, 1.0) for eid in in_win]
        prop_vals = [vis_prop.get(eid, 1.0) for eid in in_win]
        leg_occ = sum(1 for v in leg_vals if v < 0.50)
        prop_occ = sum(1 for v in prop_vals if v < 0.50)
        gain_sum = sum(p - l for l, p in zip(leg_vals, prop_vals))
        occ_drop = leg_occ - prop_occ
        score = gain_sum + 0.45 * occ_drop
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
# Figure 1: All 7 Large-Scale Public Benchmarks — 2D vs Legacy-4Dir vs Proposed-Full
# ==============================================================================
def render_fig1_all7_gallery(exp_dir: Path, summary: dict[str, Any], out_path: Path) -> dict[str, Any]:
    fig = plt.figure(figsize=(15.6, 22.8), dpi=175, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        7,
        1,
        figure=fig,
        hspace=0.33,
        left=0.025,
        right=0.98,
        top=0.918,
        bottom=0.018,
    )

    fig.suptitle(
        "All 7 Large-Scale Public Benchmarks (|E| ≥ 1,000): 2D Planar vs. Legacy-4Dir vs. Proposed-Full",
        fontsize=14.2,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.981,
    )
    fig.text(
        0.5,
        0.963,
        "Identical viewpoint (el=35°, az=45°) & per-layer vertical unit scale; each method displays its exact median-MVAR seed. Coral faces = severely occluded (<50% visible at 45°).",
        ha="center",
        va="center",
        fontsize=9.4,
        color=MUTED,
    )

    legend_handles = [
        Patch(facecolor="#2563eb", edgecolor="#1e3a8a", alpha=0.30, label="2D planar overlap (z = 0)"),
        Patch(facecolor=LAYER_CMAP(0.20), edgecolor="#0f172a", alpha=0.65, label="Lower layers (visible ≥50%)"),
        Patch(facecolor=LAYER_CMAP(0.85), edgecolor="#0f172a", alpha=0.65, label="Upper layers (visible ≥50%)"),
        Patch(facecolor=CORAL_FILL, edgecolor=CORAL_EDGE, alpha=0.76, label="Severely occluded (<50% visible at 45°)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.948),
        ncol=4,
        frameon=False,
        fontsize=8.9,
        columnspacing=1.6,
    )

    chosen_seeds: dict[str, dict[str, int]] = {}
    for row_idx, (ds_key, ds_label, src_tag) in enumerate(DATASET_SPECS):
        leg_seed = select_median_seed(summary, ds_key, "legacy_4dir")
        prop_seed = select_median_seed(summary, ds_key, "proposed_full")
        chosen_seeds[ds_key] = {"legacy": leg_seed, "proposed": prop_seed}

        ds_dir = exp_dir / "cases" / ds_key
        leg_layout = load_json(ds_dir / "legacy_4dir" / f"seed-{leg_seed}" / "layout.json")
        leg_metrics = load_json(ds_dir / "legacy_4dir" / f"seed-{leg_seed}" / "metrics.json")
        prop_layout = load_json(ds_dir / "proposed_full" / f"seed-{prop_seed}" / "layout.json")
        prop_metrics = load_json(ds_dir / "proposed_full" / f"seed-{prop_seed}" / "metrics.json")
        meta = summary["datasets"][ds_key]["meta"]

        vis_leg = compute_single_azimuth_visibility(leg_layout)
        vis_prop = compute_single_azimuth_visibility(prop_layout)

        k_leg = int(leg_metrics["K"])
        k_prop = int(prop_metrics["K"])
        k_ref = max(k_leg, k_prop)
        shared_step = visual_total_lift(k_ref) / max(1, k_ref - 1)
        dense = (int(meta["faces"]) >= 450) or (k_ref >= 30)

        norm_xy = normalize_nodes(prop_layout)
        pts_all = np.asarray(list(norm_xy.values()), dtype=np.float64)
        xmin, ymin = pts_all.min(axis=0)
        xmax, ymax = pts_all.max(axis=0)
        xy_bounds = (xmin - 0.03, xmax + 0.03, ymin - 0.03, ymax + 0.03)

        inner = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[row_idx], wspace=0.05)
        ax_2d = fig.add_subplot(inner[0, 0])
        ax_leg = fig.add_subplot(inner[0, 1])
        ax_pro = fig.add_subplot(inner[0, 2])

        shared_vlim = render_hypergraph_25d(
            ax_pro,
            prop_layout,
            planar=False,
            vis_map=vis_prop,
            z_vis_step=shared_step,
            xy_bounds=xy_bounds,
            show_z_rail=True,
            dense_mode=dense,
        )
        render_hypergraph_25d(
            ax_leg,
            leg_layout,
            planar=False,
            vis_map=vis_leg,
            z_vis_step=shared_step,
            xy_bounds=xy_bounds,
            show_z_rail=True,
            dense_mode=dense,
            view_limits=shared_vlim,
        )
        render_hypergraph_25d(
            ax_2d,
            prop_layout,
            planar=True,
            xy_bounds=xy_bounds,
            show_z_rail=False,
            dense_mode=dense,
            view_limits=shared_vlim,
        )

        dmvar = prop_metrics["mvar"] - leg_metrics["mvar"]
        dsop = int(prop_metrics["sop50"]) - int(leg_metrics["sop50"])
        dbphys = prop_metrics["b_phys"] - leg_metrics["b_phys"]
        dpz = int(prop_metrics["penetration_count"]) - int(leg_metrics["penetration_count"])

        box_l = ax_2d.get_position()
        box_r = ax_pro.get_position()
        row_cx = 0.5 * (box_l.x0 + box_r.x1)
        row_top = max(box_l.y1, box_r.y1) + 0.011

        letter = chr(ord("a") + row_idx)
        k_str = f"K={k_prop}" if k_leg == k_prop else f"K={k_leg}/{k_prop}"
        fig.text(
            row_cx,
            row_top,
            f"({letter}) {ds_label}  [{src_tag} · |V|={meta['vertex_count']:,}, |E|={meta['hyperedge_count']:,}, |C|={meta['overlap_count']:,}, {k_str}]   |   ΔMVAR {dmvar:+.4f}, ΔSOP50 {dsop:+d}, ΔB {dbphys:+.1f}, ΔP {dpz:+d}",
            ha="center",
            va="bottom",
            fontsize=9.2,
            fontweight="bold",
            color=TITLE_BLACK,
            bbox=dict(
                boxstyle="round,pad=0.20",
                facecolor="#f1f5f9",
                edgecolor=GRID,
                linewidth=0.75,
            ),
        )

        ax_2d.set_title("2D Planar Input (z = 0)", fontsize=8.4, fontweight="bold", color=MUTED, pad=2)
        ax_leg.set_title(f"Legacy-4Dir (Uniform Z, seed-{leg_seed})", fontsize=8.4, fontweight="bold", color=CRIMSON, pad=2)
        ax_pro.set_title(f"Proposed-Full (Canopy-Free + Adaptive Z, seed-{prop_seed})", fontsize=8.4, fontweight="bold", color=BLUE, pad=2)

        ax_2d.text(
            0.5,
            -0.012,
            f"K = 1 (flat) · {meta['faces']:,} faces · {meta['overlap_count']:,} overlapping pairs",
            transform=ax_2d.transAxes,
            ha="center",
            va="top",
            fontsize=7.6,
            color=MUTED,
        )
        ax_leg.text(
            0.5,
            -0.012,
            f"MVAR {leg_metrics['mvar']:.4f} · SOP50 {leg_metrics['sop50']} · B {leg_metrics['b_phys']:.1f} · P(z) {leg_metrics['penetration_count']}",
            transform=ax_leg.transAxes,
            ha="center",
            va="top",
            fontsize=7.6,
            color=INK,
        )
        ax_pro.text(
            0.5,
            -0.012,
            f"MVAR {prop_metrics['mvar']:.4f} ({dmvar:+.4f}) · SOP50 {prop_metrics['sop50']} ({dsop:+d}) · B {prop_metrics['b_phys']:.1f} · P(z) {prop_metrics['penetration_count']}",
            transform=ax_pro.transAxes,
            ha="center",
            va="top",
            fontsize=7.6,
            fontweight="bold",
            color=BLUE,
        )

        pad_x = 0.005
        pad_yb = 0.013
        pad_yt = 0.010
        rect = FancyBboxPatch(
            (box_l.x0 - pad_x, min(box_l.y0, box_r.y0) - pad_yb),
            (box_r.x1 - box_l.x0) + 2 * pad_x,
            (max(box_l.y1, box_r.y1) - min(box_l.y0, box_r.y0)) + pad_yb + pad_yt,
            boxstyle="round,pad=0.003,rounding_size=0.005",
            facecolor="none",
            edgecolor=LIGHT_GRID,
            linewidth=0.85,
            transform=fig.transFigure,
            zorder=0.5,
        )
        fig.patches.append(rect)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=175, facecolor="#ffffff")
    plt.close(fig)
    return chosen_seeds


# ==============================================================================
# Figure 2: Representative Large-Scale 3-Stage + Local Zoom (TVCG '13-'20 Primal)
# ==============================================================================
def render_fig2_rep_3stage(exp_dir: Path, summary: dict[str, Any], out_path: Path) -> dict[str, Any]:
    leg_seed = select_median_seed(summary, REP_DATASET_KEY, "legacy_4dir")
    prop_seed = select_median_seed(summary, REP_DATASET_KEY, "proposed_full")

    ds_dir = exp_dir / "cases" / REP_DATASET_KEY
    leg_layout = load_json(ds_dir / "legacy_4dir" / f"seed-{leg_seed}" / "layout.json")
    leg_metrics = load_json(ds_dir / "legacy_4dir" / f"seed-{leg_seed}" / "metrics.json")
    prop_layout = load_json(ds_dir / "proposed_full" / f"seed-{prop_seed}" / "layout.json")
    prop_metrics = load_json(ds_dir / "proposed_full" / f"seed-{prop_seed}" / "metrics.json")
    meta = summary["datasets"][REP_DATASET_KEY]["meta"]

    vis_leg = compute_single_azimuth_visibility(leg_layout)
    vis_prop = compute_single_azimuth_visibility(prop_layout)
    zoom_box, zoom_stats = select_best_canopy_zoom_region(leg_layout, vis_leg, vis_prop, half_width=0.115)

    norm_xy = normalize_nodes(prop_layout)
    pts_all = np.asarray(list(norm_xy.values()), dtype=np.float64)
    xmin, ymin = pts_all.min(axis=0)
    xmax, ymax = pts_all.max(axis=0)
    xy_bounds = (xmin - 0.03, xmax + 0.03, ymin - 0.03, ymax + 0.03)
    k_val = int(prop_metrics["K"])
    global_step = visual_total_lift(k_val) / max(1, k_val - 1)

    fig = plt.figure(figsize=(15.6, 10.7), dpi=200, facecolor="#ffffff")
    gs = gridspec.GridSpec(
        2,
        3,
        figure=fig,
        height_ratios=[1.12, 1.0],
        hspace=0.28,
        wspace=0.06,
        left=0.02,
        right=0.985,
        top=0.835,
        bottom=0.075,
    )

    fig.suptitle(
        f"{REP_DATASET_TITLE}: 3-Stage Visual Comparison & Canopy-Occlusion Resolution (el=35°, az=45°, H=K-1={k_val - 1})",
        fontsize=12.2,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.972,
    )
    fig.text(
        0.5,
        0.935,
        f"Top: Full hypergraph (|V|={meta['vertex_count']:,}, |E|={meta['hyperedge_count']:,}, |C|={meta['overlap_count']:,}, median-MVAR seeds).  Bottom: Local zoom (amber dashed frame) showing canopy occlusion resolved.",
        ha="center",
        va="center",
        fontsize=9.1,
        color=MUTED,
    )

    legend_handles = [
        Patch(facecolor=LAYER_CMAP(0.20), edgecolor="#0f172a", alpha=0.68, label="Lower layers (visible ≥50%)"),
        Patch(facecolor=LAYER_CMAP(0.85), edgecolor="#0f172a", alpha=0.68, label="Upper layers (visible ≥50%)"),
        Patch(facecolor=CORAL_FILL, edgecolor=CORAL_EDGE, alpha=0.78, label="Severely occluded face (<50% visible at 45°)"),
        Line2D([0], [0], color=AMBER, lw=1.4, ls="--", label="Local zoom window (bottom row)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.907),
        ncol=4,
        frameon=False,
        fontsize=8.6,
        columnspacing=1.6,
        handlelength=1.8,
    )

    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])

    shared_vlim = render_hypergraph_25d(
        ax_c,
        prop_layout,
        planar=False,
        vis_map=vis_prop,
        z_vis_step=global_step,
        xy_bounds=xy_bounds,
        highlight_box_xy=zoom_box,
        show_z_rail=True,
        dense_mode=True,
    )
    render_hypergraph_25d(
        ax_b,
        leg_layout,
        planar=False,
        vis_map=vis_leg,
        z_vis_step=global_step,
        xy_bounds=xy_bounds,
        highlight_box_xy=zoom_box,
        show_z_rail=True,
        dense_mode=True,
        view_limits=shared_vlim,
    )
    render_hypergraph_25d(
        ax_a,
        prop_layout,
        planar=True,
        xy_bounds=xy_bounds,
        highlight_box_xy=zoom_box,
        show_z_rail=False,
        dense_mode=True,
        view_limits=shared_vlim,
    )

    dmvar = prop_metrics["mvar"] - leg_metrics["mvar"]
    dsop = int(prop_metrics["sop50"]) - int(leg_metrics["sop50"])
    dbphys = prop_metrics["b_phys"] - leg_metrics["b_phys"]
    dpz = int(prop_metrics["penetration_count"]) - int(leg_metrics["penetration_count"])

    top_specs = [
        (
            ax_a,
            "(a) 2D Planar Input (z = 0)",
            f"K = 1 (flat)  |  {meta['faces']:,} faces · {meta['overlap_count']:,} overlapping pairs\nPublished 2D layout with severe planar overlap clutter",
            SLATE,
        ),
        (
            ax_b,
            f"(b) Legacy-4Dir (Uniform Z, seed-{leg_seed})",
            f"MVAR = {leg_metrics['mvar']:.4f}  |  SOP50 = {leg_metrics['sop50']}  |  B_phys = {leg_metrics['b_phys']:.1f}  |  P(z) = {leg_metrics['penetration_count']}\nUniform gaps Δh = 1.00 (H = {k_val - 1})",
            CRIMSON,
        ),
        (
            ax_c,
            f"(c) Proposed-Full (Canopy-Free + Adaptive Z, seed-{prop_seed})",
            f"MVAR = {prop_metrics['mvar']:.4f} ({dmvar:+.4f})  |  SOP50 = {prop_metrics['sop50']} ({dsop:+d})  |  B = {prop_metrics['b_phys']:.1f} ({dbphys:+.1f})  |  P(z) = {prop_metrics['penetration_count']} ({dpz:+d})\nAdaptive gaps Δh ∈ [{prop_metrics['dh_min']:.2f}, {prop_metrics['dh_max']:.2f}] (Stage-2 ΔMVAR {prop_metrics['d_mvar_vs_stage1']:+.4f}, same H = {k_val - 1})",
            BLUE,
        ),
    ]
    for ax_p, title_s, sub_s, accent in top_specs:
        ax_p.set_title(title_s, fontsize=10.0, fontweight="bold", color=TITLE_BLACK, pad=4)
        ax_p.text(
            0.5,
            -0.02,
            sub_s,
            transform=ax_p.transAxes,
            ha="center",
            va="top",
            fontsize=7.7,
            color=INK,
            bbox=dict(
                boxstyle="round,pad=0.33",
                facecolor="#f8fafc",
                edgecolor=accent,
                linewidth=0.9,
            ),
        )

    ax_d = fig.add_subplot(gs[1, 0])
    ax_e = fig.add_subplot(gs[1, 1])
    ax_f = fig.add_subplot(gs[1, 2])

    zoom_step = 0.24 / max(1, k_val - 1)
    zoom_vlim = render_hypergraph_25d(
        ax_f,
        prop_layout,
        planar=False,
        vis_map=vis_prop,
        z_vis_step=zoom_step,
        zoom_box_xy=zoom_box,
        show_pillars=True,
        show_z_rail=True,
        dense_mode=False,
    )
    render_hypergraph_25d(
        ax_e,
        leg_layout,
        planar=False,
        vis_map=vis_leg,
        z_vis_step=zoom_step,
        zoom_box_xy=zoom_box,
        show_pillars=True,
        show_z_rail=True,
        dense_mode=False,
        view_limits=zoom_vlim,
    )
    render_hypergraph_25d(
        ax_d,
        prop_layout,
        planar=True,
        zoom_box_xy=zoom_box,
        show_pillars=False,
        show_z_rail=False,
        dense_mode=False,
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
            f"Local mean vis (45°) = {p_vis:.3f} ({p_vis - l_vis:+.3f})  |  Occluded (<50%) = {p_occ} ({p_occ - l_occ:+d})",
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
        "leg_seed": leg_seed,
        "prop_seed": prop_seed,
        "zoom_stats": zoom_stats,
        "leg_metrics": leg_metrics,
        "prop_metrics": prop_metrics,
    }


# ==============================================================================
# Figure 3: 2x2 Constructive x Search Ablation Convergence Curves (7 J_vis + 3 MVAR)
# ==============================================================================
def render_fig3_convergence_2x2(exp_dir: Path, summary: dict[str, Any], out_path: Path) -> None:
    jvis_rows: dict[tuple[str, str], list[tuple[int, float, float]]] = {}
    with (exp_dir / "convergence_jvis.csv").open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            key = (row["dataset"], row["cell"])
            jvis_rows.setdefault(key, []).append(
                (int(row["iteration"]), float(row["j_vis_median"]), float(row["j_vis_iqr"]))
            )
    for k in jvis_rows:
        jvis_rows[k].sort(key=lambda x: x[0])

    mvar_rows: dict[tuple[str, str], list[tuple[int, float, int]]] = {}
    with (exp_dir / "convergence_mvar.csv").open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            key = (row["dataset"], row["cell"])
            mvar_rows.setdefault(key, []).append(
                (int(row["budget"]), float(row["mvar"]), int(row["sop50"]))
            )
    for k in mvar_rows:
        mvar_rows[k].sort(key=lambda x: x[0])

    legacy_mvar_s0: dict[str, float] = {}
    for ds_key, _ in REP3_MVAR_SPECS:
        m = load_json(exp_dir / "cases" / ds_key / "legacy_4dir" / "seed-0" / "metrics.json")
        legacy_mvar_s0[ds_key] = float(m["mvar"])

    fig = plt.figure(figsize=(16.0, 12.0), dpi=200, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        3,
        1,
        figure=fig,
        height_ratios=[1.0, 1.0, 1.05],
        hspace=0.35,
        left=0.055,
        right=0.98,
        top=0.875,
        bottom=0.055,
    )
    row1_gs = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=outer[0], wspace=0.26)
    row2_gs = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[1], wspace=0.22)
    row3_gs = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[2], wspace=0.22)

    fig.suptitle(
        "Large-Scale (|E| ≥ 1,000) 2×2 Constructive × Search Ablation Convergence (20,000 SA Iterations)",
        fontsize=13.2,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.972,
    )
    fig.text(
        0.5,
        0.939,
        "Rows 1–2 (a–g): Objective J_vis (↓) across all 7 benchmarks (median ± IQR/2).   Row 3 (h–j): Independent exact 2.5D MVAR (↑) vs. budget (seed-0).",
        ha="center",
        va="center",
        fontsize=9.3,
        color=MUTED,
    )

    cell_order = ("dsatur_uniform", "dsatur_guided", "ccs_uniform", "ccs_guided")
    xticks = [0, 5000, 10000, 15000, 20000]
    xtick_labels = ["0", "5k", "10k", "15k", "20k"]

    def plot_jvis_panel(ax: plt.Axes, ds_key: str, title_str: str, show_ylabel: bool, show_xlabel: bool) -> None:
        ax.grid(True, color=LIGHT_GRID, linestyle="--", linewidth=0.65, alpha=0.9, zorder=0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        ds_init = jvis_rows[(ds_key, "dsatur_uniform")][0][1]
        ccs_init = jvis_rows[(ds_key, "ccs_guided")][0][1]
        du_final = jvis_rows[(ds_key, "dsatur_uniform")][-1][1]
        dg_final = jvis_rows[(ds_key, "dsatur_guided")][-1][1]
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
        ax.set_ylim(ymin - 0.08 * yrange, ymax + 0.16 * yrange)
        ax.set_xlim(-600, 20800)
        ax.set_xticks(xticks)
        ax.set_xticklabels(xtick_labels, fontsize=8.0)
        ax.tick_params(axis="y", labelsize=8.0)

        if ds_key == "vispubdata_2010_2021_lcc":
            ann_x, ann_y = 2600, ccs_init + 0.28 * (ds_init - ccs_init)
        elif ds_key == "dblp_tvcg_2013_2020":
            ann_x, ann_y = 11200, ccs_init + 0.78 * (ds_init - ccs_init)
        elif ds_key == "cornell_contact_high_school_top1050":
            ann_x, ann_y = 6500, ccs_init + 0.58 * (ds_init - ccs_init)
        else:
            ann_x, ann_y = 4600, ccs_init + 0.58 * (ds_init - ccs_init)
        ax.annotate(
            f"CCS iter 0:\n-{init_drop_pct:.1f}%",
            xy=(200, ccs_init),
            xytext=(ann_x, ann_y),
            fontsize=7.3,
            fontweight="bold",
            color=BLUE,
            ha="left",
            va="center",
            arrowprops=dict(arrowstyle="->", color=BLUE, lw=0.95, connectionstyle="arc3,rad=0.14"),
            bbox=dict(boxstyle="round,pad=0.20", facecolor="#eff6ff", edgecolor=BLUE, lw=0.65),
            zorder=8,
        )

        # Highlight when CCS iter=0 already beats 20k DSATUR+Guided (stronger than Uniform!)
        if (dg_final - ccs_init) > 0.01 * yrange:
            ax.axhline(ccs_init, color=TEAL, linestyle=":", linewidth=1.15, alpha=0.9, zorder=2)
            # Place badge cleanly in open gap without touching 20k markers
            badge_x = 11500 if ds_key in ("dblp_tpami_2013_2020_dual", "dblp_tvcg_2013_2020_dual") else 19500
            badge_ha = "center" if ds_key in ("dblp_tpami_2013_2020_dual", "dblp_tvcg_2013_2020_dual") else "right"
            badge_y = ccs_init - 0.045 * yrange if ds_key in ("dblp_tpami_2013_2020_dual", "dblp_tvcg_2013_2020_dual") else ccs_init + 0.025 * yrange
            badge_va = "top" if ds_key in ("dblp_tpami_2013_2020_dual", "dblp_tvcg_2013_2020_dual") else "bottom"
            ax.text(
                badge_x,
                badge_y,
                "CCS iter 0 < DSATUR+Guid 20k",
                fontsize=6.6,
                fontweight="bold",
                color=TEAL,
                ha=badge_ha,
                va=badge_va,
                bbox=dict(boxstyle="round,pad=0.14", facecolor="#ffffff", edgecolor="none", alpha=0.92),
                zorder=8,
            )

        ax.set_title(title_str, fontsize=9.2, fontweight="bold", color=TITLE_BLACK, pad=6)
        if show_ylabel:
            ax.set_ylabel("Objective $J_{\\mathrm{vis}}$ (↓)", fontsize=8.5, fontweight="bold")
        if show_xlabel:
            ax.set_xlabel("SA Iterations", fontsize=8.3)

        ax.text(
            0.98,
            0.96,
            f"20k: {cg_final:,.0f} vs. {du_final:,.0f}",
            transform=ax.transAxes,
            ha="right",
            va="top",
            fontsize=7.1,
            color=MUTED,
            bbox=dict(boxstyle="round,pad=0.16", facecolor="#f8fafc", edgecolor=LIGHT_GRID, lw=0.6),
        )

    # Row 1: first 4 datasets
    for i in range(4):
        ds_key, ds_lbl, _ = DATASET_SPECS[i]
        k_val = int(summary["datasets"][ds_key]["methods"]["proposed_full"]["agg"]["K"]["median"])
        ax = fig.add_subplot(row1_gs[0, i])
        plot_jvis_panel(ax, ds_key, f"({chr(ord('a') + i)}) {ds_lbl} (K={k_val})", show_ylabel=(i == 0), show_xlabel=False)

    # Row 2: remaining 3 datasets
    for j in range(3):
        idx = 4 + j
        ds_key, ds_lbl, _ = DATASET_SPECS[idx]
        k_val = int(summary["datasets"][ds_key]["methods"]["proposed_full"]["agg"]["K"]["median"])
        ax = fig.add_subplot(row2_gs[0, j])
        plot_jvis_panel(ax, ds_key, f"({chr(ord('a') + idx)}) {ds_lbl} (K={k_val})", show_ylabel=(j == 0), show_xlabel=True)

    # Row 3: representative 3 MVAR(budget)
    for idx, (ds_key, ds_title) in enumerate(REP3_MVAR_SPECS):
        ax = fig.add_subplot(row3_gs[0, idx])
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
        ax.axhline(leg_v, color=CRIMSON, linestyle=":", linewidth=1.45, zorder=2.5)
        ymin, ymax = min(all_y), max(all_y)
        yrange = max(1e-3, ymax - ymin)
        ax.set_ylim(ymin - 0.14 * yrange, ymax + 0.14 * yrange)
        ax.set_xlim(-600, 20800)
        ax.set_xticks(xticks)
        ax.set_xticklabels(xtick_labels, fontsize=8.2)
        ax.tick_params(axis="y", labelsize=8.2)

        # Put Legacy label cleanly below crimson line where curves sit above it
        place_below = ds_key in ("vispubdata_2010_2021_lcc", "dblp_tvcg_2013_2020")
        ax.text(
            19700,
            leg_v - 0.03 * yrange if place_below else leg_v + 0.03 * yrange,
            f"Legacy-4Dir (20k) = {leg_v:.4f}",
            fontsize=7.5,
            fontweight="bold",
            color=CRIMSON,
            ha="right",
            va="top" if place_below else "bottom",
            bbox=dict(boxstyle="round,pad=0.14", facecolor="#ffffff", edgecolor="none", alpha=0.88),
            zorder=8,
        )

        letter = chr(ord("h") + idx)
        ax.set_title(f"({letter}) {ds_title} — Independent MVAR (↑)", fontsize=9.4, fontweight="bold", color=TITLE_BLACK, pad=6)
        ax.set_xlabel("SA Iteration Budget", fontsize=8.5)
        if idx == 0:
            ax.set_ylabel("Exact 2.5D MVAR (↑)", fontsize=8.6, fontweight="bold")

    handles = [
        Line2D(
            [0],
            [0],
            color=CELL_STYLES[c]["color"],
            ls=CELL_STYLES[c]["ls"],
            lw=CELL_STYLES[c]["lw"],
            marker=CELL_STYLES[c]["marker"],
            ms=CELL_STYLES[c]["ms"] + 0.4,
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
# Figure 4: Stage-2 Water-Filling Adaptive Z-Spacing Profiles (All 7 Benchmarks)
# ==============================================================================
def render_fig4_adaptive_z_profiles(exp_dir: Path, summary: dict[str, Any], out_path: Path) -> None:
    fig = plt.figure(figsize=(16.2, 15.2), dpi=190, facecolor="#ffffff")
    outer = gridspec.GridSpec(
        4,
        2,
        figure=fig,
        height_ratios=[1.0, 1.0, 1.0, 1.08],
        hspace=0.40,
        wspace=0.22,
        left=0.052,
        right=0.978,
        top=0.885,
        bottom=0.042,
    )

    fig.suptitle(
        "Stage-2 Water-Filling Adaptive Z-Spacing Profiles Across All 7 Large-Scale Benchmarks (H_total = K - 1, median-MVAR seed)",
        fontsize=13.0,
        fontweight="bold",
        color=TITLE_BLACK,
        y=0.976,
    )
    fig.text(
        0.5,
        0.950,
        "Every benchmark achieves strict MVAR & MVAR_aw gains via Stage-2 non-uniform gap allocation Δh_k under fixed ∑Δh_k = K - 1, widening congested gaps (high C_k) while controlling pillars T_k.",
        ha="center",
        va="center",
        fontsize=9.1,
        color=MUTED,
    )

    legend_handles = [
        Patch(facecolor=BLUE, alpha=0.82, label="Expanded gap (Δh_k ≥ 1.0)"),
        Patch(facecolor="#94a3b8", alpha=0.78, label="Compressed gap (Δh_k < 1.0)"),
        Line2D([0], [0], color=INK, ls="--", lw=1.1, label="Uniform spacing (Δh = 1.0)"),
        Line2D([0], [0], color=CRIMSON, lw=1.9, marker="o", ms=3.6, label="Normalized congestion pressure C_k"),
        Patch(facecolor=INDIGO, alpha=0.45, label="Passing vertex pillars T_k"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.928),
        ncol=5,
        frameon=False,
        fontsize=8.6,
        columnspacing=1.4,
    )

    def draw_z_profile_block(sub_spec: Any, ds_key: str, ds_title: str, wide: bool = False) -> None:
        prop_seed = select_median_seed(summary, ds_key, "proposed_full")
        layout = load_json(exp_dir / "cases" / ds_key / "proposed_full" / f"seed-{prop_seed}" / "layout.json")
        metrics = load_json(exp_dir / "cases" / ds_key / "proposed_full" / f"seed-{prop_seed}" / "metrics.json")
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
            subplot_spec=sub_spec,
            height_ratios=[1.7, 1.0],
            width_ratios=[1.0, 0.085 if wide else 0.175],
            hspace=0.14,
            wspace=0.12 if wide else 0.22,
        )
        ax_top = fig.add_subplot(sub[0, 0])
        ax_bot = fig.add_subplot(sub[1, 0], sharex=ax_top)
        ax_rail = fig.add_subplot(sub[:, 1])

        bar_cols = [BLUE if v >= 1.0 else "#94a3b8" for v in dh]
        ax_top.bar(ks, dh, width=0.76, color=bar_cols, alpha=0.84, edgecolor="none", zorder=3)
        ax_top.axhline(1.0, color=INK, linestyle="--", linewidth=1.05, zorder=4)
        ax_top.axhline(zs["delta_min"], color=LIGHT_MUTED, linestyle=":", linewidth=0.8, zorder=2)
        ax_top.grid(True, axis="y", color=LIGHT_GRID, linestyle="--", linewidth=0.6, zorder=0)
        ax_top.spines["top"].set_visible(False)
        ax_top.set_ylabel("Gap $\\Delta h_k$", fontsize=8.2, fontweight="bold", color=BLUE)
        ax_top.set_ylim(0.0, max(1.40, float(dh.max()) * 1.18))
        ax_top.tick_params(axis="x", labelbottom=False)
        ax_top.tick_params(axis="y", labelsize=7.9)

        ax_c = ax_top.twinx()
        ax_c.spines["top"].set_visible(False)
        ms_c = 3.8 if n_gaps <= 18 else (2.2 if n_gaps <= 45 else 1.8)
        ax_c.plot(ks, cong, color=CRIMSON, linewidth=1.7, marker="o", markersize=ms_c, zorder=5)
        ax_c.set_ylabel("Congestion $C_k$", fontsize=8.0, fontweight="bold", color=CRIMSON)
        ax_c.set_ylim(0.0, max(1.5, float(cong.max()) * 1.18))
        ax_c.tick_params(axis="y", labelsize=7.9, colors=CRIMSON)

        ax_bot.bar(ks, pillars, width=0.76, color=INDIGO, alpha=0.48, edgecolor=INDIGO, linewidth=0.35, zorder=3)
        ax_bot.grid(True, axis="y", color=LIGHT_GRID, linestyle="--", linewidth=0.6, zorder=0)
        ax_bot.spines["top"].set_visible(False)
        ax_bot.spines["right"].set_visible(False)
        ax_bot.set_ylabel("Pillars $T_k$", fontsize=8.0, fontweight="bold", color=INDIGO)
        ax_bot.set_xlabel("Gap index $k$ (between $L_k$ and $L_{k+1}$)", fontsize=8.0)
        ax_bot.set_ylim(0.0, max(1.0, float(pillars.max()) * 1.22))
        ax_bot.tick_params(axis="both", labelsize=7.9)
        if n_gaps <= 12:
            ax_bot.set_xticks(ks)
        else:
            step = 5 if n_gaps <= 42 else 10
            ticks = list(range(0, n_gaps, step))
            if (n_gaps - 1) - ticks[-1] >= max(2, step // 2):
                ticks.append(n_gaps - 1)
            elif ticks[-1] != n_gaps - 1:
                ticks[-1] = n_gaps - 1
            ax_bot.set_xticks(ticks)

        # Height rail (Uniform vs Adaptive, strictly fixed H = K - 1)
        ax_rail.set_xlim(-0.15, 1.15)
        ax_rail.set_ylim(-0.04 * (k_val - 1), (k_val - 1) * 1.06)
        ax_rail.axis("off")
        u_h = np.arange(k_val, dtype=np.float64)
        ax_rail.plot([0.14, 0.14], [0, k_val - 1], color=SLATE, lw=1.1, zorder=2)
        ax_rail.plot([0.86, 0.86], [0, k_val - 1], color=BLUE, lw=1.3, zorder=2)
        stride = 2 if k_val > 60 else 1
        for li in range(k_val):
            is_end = li == 0 or li == k_val - 1
            if not is_end and (li % stride != 0):
                continue
            shift = heights[li] - u_h[li]
            col_link = BLUE if abs(shift) > 0.15 else LIGHT_GRID
            ax_rail.plot(
                [0.14, 0.86],
                [u_h[li], heights[li]],
                color=col_link,
                lw=0.75 if k_val <= 20 else 0.5,
                alpha=0.72,
                zorder=3,
            )
            ax_rail.scatter([0.14], [u_h[li]], s=7 if k_val <= 20 else 3.0, color=SLATE, zorder=4)
            ax_rail.scatter([0.86], [heights[li]], s=8 if k_val <= 20 else 3.5, color=BLUE, zorder=4)
        ax_rail.text(0.14, (k_val - 1) * 1.03, "Unif.", fontsize=6.9, ha="center", va="bottom", color=MUTED, fontweight="bold")
        ax_rail.text(0.86, (k_val - 1) * 1.03, "Adap.", fontsize=6.9, ha="center", va="bottom", color=BLUE, fontweight="bold")
        ax_rail.text(0.50, -0.025 * (k_val - 1), f"H={k_val - 1}", fontsize=7.1, ha="center", va="top", color=INK, fontweight="bold")

        tz_ms = float(zs["solve_seconds"]) * 1000.0
        kkt = float(zs["kkt_residual"]["max_residual"])
        dmvar_s1 = float(metrics["d_mvar_vs_stage1"])
        ax_top.set_title(
            f"{ds_title} (K={k_val}, s{prop_seed})  |  Δh∈[{dh.min():.2f},{dh.max():.2f}] · dS1 {dmvar_s1:+.4f} · {tz_ms:.1f}ms · KKT {kkt:.1e}",
            fontsize=8.2,
            fontweight="bold",
            color=TITLE_BLACK,
            loc="left",
            pad=7,
        )

    for idx, (ds_key, ds_title) in enumerate(ADAPTIVE_GRID_TOP6):
        draw_z_profile_block(outer[idx // 2, idx % 2], ds_key, ds_title, wide=False)

    # Full-width bottom row for K=85 email-Enron
    draw_z_profile_block(outer[3, :], ADAPTIVE_BOTTOM_KEY, ADAPTIVE_BOTTOM_TITLE, wide=True)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=190, facecolor="#ffffff")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Render 4 large-scale (|E|>=1,000) visual comparison PNG figures."
    )
    parser.add_argument(
        "--exp-dir",
        type=Path,
        default=ROOT / "results" / "experiments" / "visnotes_scale_1k_bench_01",
        help="Path to visnotes_scale_1k_bench_01 results directory.",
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
        help="Optional subset of figures to render (default: all four).",
    )
    args = parser.parse_args()

    setup_rcparams()
    exp_dir = args.exp_dir.resolve()
    summary = load_json(exp_dir / "summary.json")
    out_dir = (exp_dir / "figures") if args.out_dir is None else args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    selected = set(args.only) if args.only else {"fig1", "fig2", "fig3", "fig4"}

    fig1_path = out_dir / "overview_all7_gallery.png"
    fig2_path = out_dir / "overview_rep_3stage.png"
    fig3_path = out_dir / "convergence_2x2.png"
    fig4_path = out_dir / "adaptive_z_profiles.png"

    if "fig1" in selected:
        seeds_used = render_fig1_all7_gallery(exp_dir, summary, fig1_path)
        print(f"[1/4] Generated {fig1_path} (median_seeds={seeds_used})")

    if "fig2" in selected:
        info2 = render_fig2_rep_3stage(exp_dir, summary, fig2_path)
        print(
            f"[2/4] Generated {fig2_path} "
            f"(leg_seed={info2['leg_seed']}, prop_seed={info2['prop_seed']}, zoom={info2['zoom_stats']})"
        )

    if "fig3" in selected:
        render_fig3_convergence_2x2(exp_dir, summary, fig3_path)
        print(f"[3/4] Generated {fig3_path}")

    if "fig4" in selected:
        render_fig4_adaptive_z_profiles(exp_dir, summary, fig4_path)
        print(f"[4/4] Generated {fig4_path}")


if __name__ == "__main__":
    main()
