#!/usr/bin/env python3
"""Shared perceptual rendering primitives for Rev. 6 Phase 6B / VGTC figures.

Implements the complete visual redesign contract in `research_plan_revision.md` §3:
  - Hue-orthogonal CVD-safe polygon ramp (blue-free):
      Soft Sage (#4f8f7d) -> Olive Sand (#a3a86b) -> Warm Sand (#d4a25e)
      -> Soft Apricot / Terracotta (#c97b5d)
    Pure white background, crisp mid-lightness thin strokes (dark=0.58-0.70,
    lw=0.35-0.65 pt), controlled fill opacity (0.22-0.38).
  - Reserved blue hue strictly for oblique shared pillars (#0284c7 -> #1d4ed8)
    with mandatory white casing halo (lw + 0.8-1.2 pt, alpha=0.72-0.85),
    obq_lw >= 0.75 pt and obq_alpha >= 0.55 even on dense graphs.
  - Vertical shared pillars in neutral slate (#64748b, alpha=0.22-0.38).
  - Unified tilt threshold `0.5 deg` (matches `visnotes_oblique_metrics`).
  - Paradox B eliminated: absolute layer color `t = layer / (K - 1)` always
    (never re-normalized inside Z-slices). Local slice separation uses opacity,
    stroke width, thin glass slabs, and `L{k}` corner tags.
  - Tight `xy_bbox` cropping for Z-slices (dead whitespace <= 12%).
  - Density-adaptive vertex micro-dots retained even for >400 faces; corner
    fillet kept at 0.06-0.08 (true vertices emphasized on 1:1 insets).
  - Zero `twinx`, zero `symlog` bars, zero truncated `barh`, TrueType PDF fonts
    (fonttype=42), all text strictly 6.5-8.5 pt at native VGTC print width.
"""

from __future__ import annotations

from itertools import groupby
import math
from typing import Any, Mapping, Sequence

import matplotlib

matplotlib.use("Agg")
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import LinearSegmentedColormap, to_rgba
from matplotlib.patches import FancyArrowPatch, Polygon as MplPolygon
import matplotlib.pyplot as plt
import numpy as np

from experiments.visnotes_oblique_metrics import (
    DEFAULT_VERTICAL_ANGLE_DEG,
    extract_layer_node_coords,
    node_xy_at_layer,
)
from experiments.visnotes_visibility import PROJ_ELEVATION, extract_layers, projection_matrix

# ---------------------------------------------------------------------------
# Camera & Geometry Constants (Single Source of Truth)
# ---------------------------------------------------------------------------
RENDER_AZIMUTH: float = 45.0
RENDER_ELEVATION: float = float(PROJ_ELEVATION)  # 35.0 deg
VERTICAL_ANGLE_THRESH_DEG: float = float(DEFAULT_VERTICAL_ANGLE_DEG)  # 0.5 deg
DEFAULT_FILLET_FRAC: float = 0.07  # 0.06-0.08 range

# VGTC print dimensions (inches)
VGTC_FULL_WIDTH_IN: float = 7.00
VGTC_COL_WIDTH_IN: float = 3.33

# ---------------------------------------------------------------------------
# Hue-Orthogonal CVD-Safe Palette
# ---------------------------------------------------------------------------
BG_WHITE = "#ffffff"
INK = "#0f172a"
TEXT_MUTED = "#475569"
TEXT_SUBTLE = "#64748b"
GRID_LIGHT = "#e2e8f0"
GRID_MID = "#cbd5e1"
SLAB_FILL = "#f8fafc"
SLAB_EDGE = "#cbd5e1"

# Blue-free 4-stop absolute layer colormap for 2.5D polygon faces
POLY_LAYER_STOPS: tuple[str, ...] = (
    "#4f8f7d",  # Soft Sage (low layers)
    "#a3a86b",  # Olive Sand
    "#d4a25e",  # Warm Sand
    "#c97b5d",  # Soft Apricot / Terracotta (high layers)
)
POLY_LAYER_CMAP = LinearSegmentedColormap.from_list("rev6_blue_free_layers", list(POLY_LAYER_STOPS))

# Reserved blue exclusively for oblique shared-vertex pillars
OBLIQUE_BLUE_LOW = "#0284c7"
OBLIQUE_BLUE_HIGH = "#1d4ed8"

# Neutral slate for vertical shared-vertex pillars
VERTICAL_SLATE = "#64748b"
VERTICAL_SLATE_HUB = "#475569"

# Method colors for quantitative charts (CVD-safe, orthogonal semantics)
COL_CONV = "#64748b"          # neutral slate
COL_FIXED_XY = "#7c7a57"      # warm olive-gray
COL_ANCHORED = "#b5893a"      # muted ochre
COL_STAGE1 = "#4f8f7d"        # soft sage (matches lower polygons / vertical stage)
COL_STAGE2 = "#1d4ed8"        # reserved royal blue (matches oblique pillars)
COL_UNCONSTR = "#c2410c"      # burnt orange-red (clearly distinct from royal blue in CVD)
COL_OOB_WARN = "#b91c1c"      # out-of-bounds warning arrow

# Monochrome / density palette strictly for 2D top-down views (never reuses Z-layer colors)
TOPDOWN_FACE_FILL = "#64748b"
TOPDOWN_FACE_EDGE = "#334155"
TOPDOWN_DENSITY_CMAP = LinearSegmentedColormap.from_list(
    "rev6_mono_density",
    [(1.0, 1.0, 1.0, 0.0), (0.89, 0.91, 0.94, 0.38), (0.68, 0.72, 0.78, 0.52), (0.39, 0.45, 0.55, 0.64)],
)

# Discrete blue-free CVD-safe palette for single-layer slices / anatomy toy polygons
# (keeps blue strictly reserved for oblique pillars even in method anatomy!)
ANATOMY_POLY_COLORS: tuple[str, ...] = (
    "#009E73",  # bluish green (Okabe-Ito)
    "#E69F00",  # orange (Okabe-Ito)
    "#CC79A7",  # reddish purple (Okabe-Ito)
    "#8C7A5B",  # warm taupe
    "#D55E00",  # vermilion (Okabe-Ito)
)


def setup_vgtc_rcparams(base_pt: float = 7.0) -> None:
    """Configure Matplotlib for native-size IEEE VGTC vector PDF & 300 dpi PNG output."""
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": base_pt,
            "axes.titlesize": max(6.8, base_pt + 0.5),
            "axes.labelsize": base_pt,
            "xtick.labelsize": max(6.5, base_pt - 0.3),
            "ytick.labelsize": max(6.5, base_pt - 0.3),
            "legend.fontsize": max(6.5, base_pt - 0.3),
            "mathtext.fontset": "dejavusans",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "axes.edgecolor": GRID_MID,
            "axes.linewidth": 0.55,
            "xtick.color": INK,
            "ytick.color": INK,
            "xtick.major.width": 0.55,
            "ytick.major.width": 0.55,
            "xtick.major.size": 2.6,
            "ytick.major.size": 2.6,
            "text.color": INK,
            "figure.facecolor": BG_WHITE,
            "axes.facecolor": BG_WHITE,
            "savefig.facecolor": BG_WHITE,
            "savefig.pad_inches": 0.02,
        }
    )


def save_pdf_and_png(fig: plt.Figure, pdf_path, png_path=None, *, png_dpi: int = 300) -> None:
    """Save identical native-size figure as vector PDF and 300 dpi PNG."""
    pdf_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(pdf_path, format="pdf", facecolor=BG_WHITE)
    if png_path is not None:
        png_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(png_path, format="png", dpi=png_dpi, facecolor=BG_WHITE)
    plt.close(fig)


# ---------------------------------------------------------------------------
# CVD Simulation (Machado et al. 2009 sRGB approximation, severity=1.0)
# ---------------------------------------------------------------------------
_CVD_MATRICES: dict[str, np.ndarray] = {
    "deuteranopia": np.array(
        [
            [0.367322, 0.860646, -0.227968],
            [0.280085, 0.672501, 0.047413],
            [-0.011820, 0.042940, 0.968881],
        ],
        dtype=np.float64,
    ),
    "protanopia": np.array(
        [
            [0.152286, 1.052583, -0.204868],
            [0.114503, 0.786281, 0.099216],
            [-0.003882, -0.048116, 1.051998],
        ],
        dtype=np.float64,
    ),
}


def _srgb_to_linear(rgb: np.ndarray) -> np.ndarray:
    return np.where(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4)


def _linear_to_srgb(rgb: np.ndarray) -> np.ndarray:
    rgb_c = np.clip(rgb, 0.0, 1.0)
    return np.where(rgb_c <= 0.0031308, rgb_c * 12.92, 1.055 * (rgb_c ** (1.0 / 2.4)) - 0.055)


def simulate_cvd_hex(hex_color: str, mode: str) -> tuple[float, float, float]:
    """Simulate deuteranopia or protanopia for a hex color (returns sRGB tuple)."""
    mat = _CVD_MATRICES[mode]
    srgb = np.asarray(to_rgba(hex_color)[:3], dtype=np.float64)
    lin = _srgb_to_linear(srgb)
    sim_lin = np.clip(mat @ lin, 0.0, 1.0)
    sim_srgb = _linear_to_srgb(sim_lin)
    return (float(sim_srgb[0]), float(sim_srgb[1]), float(sim_srgb[2]))


def min_cvd_rgb_distance(
    poly_stops: Sequence[str] = POLY_LAYER_STOPS,
    oblique_colors: Sequence[str] = (OBLIQUE_BLUE_LOW, OBLIQUE_BLUE_HIGH),
) -> dict[str, float]:
    """Measure Euclidean sRGB separation between polygon stops and oblique blue under normal/CVD."""
    out: dict[str, float] = {}
    for mode in ("normal", "deuteranopia", "protanopia"):
        dists = []
        for pc in poly_stops:
            p_rgb = np.asarray(to_rgba(pc)[:3] if mode == "normal" else simulate_cvd_hex(pc, mode))
            for oc in oblique_colors:
                o_rgb = np.asarray(to_rgba(oc)[:3] if mode == "normal" else simulate_cvd_hex(oc, mode))
                dists.append(float(np.linalg.norm(p_rgb - o_rgb)))
        out[mode] = min(dists) if dists else 0.0
    return out


# ---------------------------------------------------------------------------
# Color Interpolation & Layer Styling (Absolute Global Layer Color!)
# ---------------------------------------------------------------------------
def _lerp_rgb(c0: str, c1: str, t: float) -> tuple[float, float, float]:
    t = max(0.0, min(1.0, float(t)))
    r0, g0, b0, _ = to_rgba(c0)
    r1, g1, b1, _ = to_rgba(c1)
    return (r0 + (r1 - r0) * t, g0 + (g1 - g0) * t, b0 + (b1 - b0) * t)


def oblique_blue_rgba(
    alpha_deg: float,
    opacity: float,
    *,
    alpha_ref_deg: float = 35.0,
) -> tuple[float, float, float, float]:
    """Reserved oblique-pillar blue ramp (`#0284c7 -> #1d4ed8`)."""
    t = max(
        0.0,
        min(
            1.0,
            (float(alpha_deg) - VERTICAL_ANGLE_THRESH_DEG)
            / max(1.0, float(alpha_ref_deg) - VERTICAL_ANGLE_THRESH_DEG),
        ),
    )
    r, g, b = _lerp_rgb(OBLIQUE_BLUE_LOW, OBLIQUE_BLUE_HIGH, t)
    return (r, g, b, max(0.0, min(1.0, float(opacity))))


def absolute_layer_poly_style(
    layer_val: int,
    k_count: int,
    *,
    z_slice: tuple[int, int] | None = None,
    dense: bool = False,
) -> tuple[tuple[float, float, float, float], tuple[float, float, float, float], float]:
    """Return `(facecolor_rgba, edgecolor_rgba, lw_pt)` using ABSOLUTE layer color.

    Paradox B fix: `t = layer_val / max(1, k_count - 1)` is NEVER re-normalized
    inside `z_slice`. Local vertical position inside a slice is communicated via
    subtle opacity, edge stroke width, glass slabs, and `L{k}` corner tags.
    """
    t_abs = (float(layer_val) / float(max(1, k_count - 1))) if k_count > 1 else 0.5
    rgb = POLY_LAYER_CMAP(t_abs)

    if z_slice is not None and z_slice[1] > z_slice[0]:
        t_local = float(np.clip((layer_val - z_slice[0]) / float(z_slice[1] - z_slice[0]), 0.0, 1.0))
        fill_alpha = 0.24 + 0.14 * t_local  # 0.24 .. 0.38
        edge_alpha = 0.62 + 0.26 * t_local  # 0.62 .. 0.88
        lw = 0.42 + 0.22 * t_local          # 0.42 .. 0.64 pt
        dark = 0.68 - 0.10 * t_local        # 0.58 .. 0.68
    elif dense:
        fill_alpha = 0.22 + 0.08 * t_abs    # 0.22 .. 0.30
        edge_alpha = 0.46 + 0.22 * t_abs    # 0.46 .. 0.68
        lw = 0.35 + 0.14 * t_abs            # 0.35 .. 0.49 pt
        dark = 0.68 - 0.08 * t_abs          # 0.60 .. 0.68
    else:
        fill_alpha = 0.24 + 0.12 * t_abs    # 0.24 .. 0.36
        edge_alpha = 0.56 + 0.24 * t_abs    # 0.56 .. 0.80
        lw = 0.40 + 0.22 * t_abs            # 0.40 .. 0.62 pt
        dark = 0.70 - 0.12 * t_abs          # 0.58 .. 0.70

    fc = (rgb[0], rgb[1], rgb[2], float(np.clip(fill_alpha, 0.22, 0.38)))
    ec = (
        max(0.0, rgb[0] * dark),
        max(0.0, rgb[1] * dark),
        max(0.0, rgb[2] * dark),
        float(np.clip(edge_alpha, 0.40, 0.92)),
    )
    return fc, ec, float(np.clip(lw, 0.35, 0.65))


# ---------------------------------------------------------------------------
# Geometry & Projection Helpers
# ---------------------------------------------------------------------------
def get_layer_heights(data: Mapping[str, Any], layers: np.ndarray) -> np.ndarray:
    k_count = int(layers.max()) + 1 if len(layers) else 0
    raw = data.get("layer_heights")
    if isinstance(raw, list) and len(raw) >= k_count and k_count > 0:
        return np.asarray(raw[:k_count], dtype=np.float64)
    return np.arange(k_count, dtype=np.float64)


def project_unit_pts(
    xy_unit: np.ndarray,
    height_vals: np.ndarray | float,
    delta_vis: float,
    *,
    azimuth: float = RENDER_AZIMUTH,
    elevation: float = RENDER_ELEVATION,
) -> np.ndarray:
    xy_c = xy_unit - 0.5
    a, b, d, e, z_step = projection_matrix(azimuth, elevation, delta_vis)
    px = a * xy_c[:, 0] + b * xy_c[:, 1]
    py = d * xy_c[:, 0] + e * xy_c[:, 1] + np.asarray(height_vals, dtype=np.float64) * z_step
    return np.column_stack([px, py])


def fillet_polygon_ring(pts: np.ndarray, *, frac: float = DEFAULT_FILLET_FRAC) -> np.ndarray:
    """Convex-safe interior corner fillet using 3-point quadratic Bezier per vertex."""
    n = len(pts)
    if n < 3 or frac <= 0.0:
        return pts
    f = min(0.12, max(0.0, float(frac)))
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


def extract_layer_clean_rings(
    data: Mapping[str, Any],
    layers: Sequence[int] | np.ndarray,
) -> tuple[
    dict[str, tuple[float, float]],
    dict[int, dict[str, tuple[float, float]]],
    list[tuple[int, int, list[str], np.ndarray]],
]:
    """Extract valid per-layer face rings using sparse `layer_node_coords` with `nodes` fallback."""
    base_xy: dict[str, tuple[float, float]] = {
        str(n["id"]): (float(n["x"]), float(n["y"])) for n in data.get("nodes", ())
    }
    layer_coords = extract_layer_node_coords(data)
    rings: list[tuple[int, int, list[str], np.ndarray]] = []
    for e_idx, edge in enumerate(data.get("hyperedges", ())):
        if e_idx >= len(layers):
            continue
        lv = int(layers[e_idx])
        raw_ids = [str(nid) for nid in edge.get("nodes", ()) if str(nid) in base_xy]
        clean_ids = [nid for nid, _ in groupby(raw_ids)]
        if len(clean_ids) > 1 and clean_ids[-1] == clean_ids[0]:
            clean_ids.pop()
        if len(set(clean_ids)) < 3:
            continue
        pts = np.asarray(
            [node_xy_at_layer(base_xy, layer_coords, nid, lv) for nid in clean_ids],
            dtype=np.float64,
        )
        if len(pts) >= 3:
            rings.append((e_idx, lv, clean_ids, pts))
    return base_xy, layer_coords, rings


def find_densest_window(
    rings: Sequence[tuple[int, int, list[str], np.ndarray]],
    k_count: int,
    *,
    width: int = 5,
) -> tuple[int, int]:
    """Find contiguous layer window `[s, s+width-1]` with highest valid face count."""
    if k_count <= width:
        return (0, max(0, k_count - 1))
    counts = [0] * k_count
    for _, lv, _, _ in rings:
        if 0 <= lv < k_count:
            counts[lv] += 1
    best_s = 0
    best_score = -1
    mid_target = 0.5 * (k_count - width)
    for s in range(0, k_count - width + 1):
        c_sum = sum(counts[s : s + width])
        if c_sum > best_score or (c_sum == best_score and abs(s - mid_target) < abs(best_s - mid_target)):
            best_score = c_sum
            best_s = s
    return (best_s, best_s + width - 1)


def find_active_xy_bbox(
    datas: Sequence[Mapping[str, Any]],
    *,
    z_slice: tuple[int, int] | None = None,
    quantile_trim: float = 0.015,
    pad_frac: float = 0.06,
) -> tuple[float, float, float, float]:
    """Compute tight `(xmin, xmax, ymin, ymax)` over active vertices (for Z-slice / inset crop)."""
    pts_list: list[np.ndarray] = []
    for d in datas:
        lvs = extract_layers(d)
        _, _, rings = extract_layer_clean_rings(d, lvs)
        for _, lv, _, pts in rings:
            if z_slice is None or (z_slice[0] <= lv <= z_slice[1]):
                pts_list.append(pts)
    if not pts_list:
        return (0.0, 1.0, 0.0, 1.0)
    all_pts = np.vstack(pts_list)
    if quantile_trim > 0.0 and len(all_pts) >= 40:
        x0, x1 = np.quantile(all_pts[:, 0], [quantile_trim, 1.0 - quantile_trim])
        y0, y1 = np.quantile(all_pts[:, 1], [quantile_trim, 1.0 - quantile_trim])
    else:
        x0, x1 = float(all_pts[:, 0].min()), float(all_pts[:, 0].max())
        y0, y1 = float(all_pts[:, 1].min()), float(all_pts[:, 1].max())
    dx = max(0.05, float(x1 - x0))
    dy = max(0.05, float(y1 - y0))
    return (
        max(0.0, float(x0) - pad_frac * dx),
        min(1.0, float(x1) + pad_frac * dx),
        max(0.0, float(y0) - pad_frac * dy),
        min(1.0, float(y1) + pad_frac * dy),
    )


def find_densest_inset_box(
    data: Mapping[str, Any],
    *,
    box_frac: float = 0.24,
    grid_n: int = 24,
    z_slice: tuple[int, int] | None = None,
) -> tuple[float, float, float, float]:
    """Find a tight square `(x0, x1, y0, y1)` in unit `[0,1]^2` centered on the densest cluster core."""
    lvs = extract_layers(data)
    _, _, rings = extract_layer_clean_rings(data, lvs)
    cents = []
    for _, lv, _, pts in rings:
        if z_slice is None or (z_slice[0] <= lv <= z_slice[1]):
            cents.append(pts.mean(axis=0))
    if not cents:
        half = 0.5 * box_frac
        return (0.5 - half, 0.5 + half, 0.5 - half, 0.5 + half)
    c_arr = np.asarray(cents, dtype=np.float64)
    # 2D histogram smoothed slightly to avoid single-point outliers
    hist, xe, ye = np.histogram2d(c_arr[:, 0], c_arr[:, 1], bins=grid_n, range=[[0.0, 1.0], [0.0, 1.0]])
    w = max(2, int(round(box_frac * grid_n)))
    best = (-1.0, 0.5, 0.5)
    for ix in range(0, grid_n - w + 1):
        for iy in range(0, grid_n - w + 1):
            sc = float(hist[ix : ix + w, iy : iy + w].sum())
            if sc > best[0]:
                cx = 0.5 * (xe[ix] + xe[ix + w])
                cy = 0.5 * (ye[iy] + ye[iy + w])
                best = (sc, float(cx), float(cy))
    half = 0.5 * box_frac
    cx = min(max(best[1], half), 1.0 - half)
    cy = min(max(best[2], half), 1.0 - half)
    return (cx - half, cx + half, cy - half, cy + half)


def _rightmost_corner(
    x0: float, x1: float, y0: float, y1: float, delta_vis: float,
) -> np.ndarray:
    """Return the `(x, y)` unit corner that projects to the largest screen X."""
    corners = np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1]], dtype=np.float64)
    proj = project_unit_pts(corners, 0.0, delta_vis)
    return corners[int(np.argmax(proj[:, 0]))]


def pick_best_t2_hub_vertex(
    data: Mapping[str, Any],
    *,
    min_span: int = 3,
    z_slice: tuple[int, int] | None = None,
    xy_box: tuple[float, float, float, float] | None = None,
) -> str | None:
    """Select one prominent multi-layer shared vertex with clear oblique displacement for T2 tracing."""
    lvs = extract_layers(data)
    heights = get_layer_heights(data, lvs)
    base_xy, layer_coords, rings = extract_layer_clean_rings(data, lvs)
    incident: dict[str, set[int]] = {}
    for _, lv, ids, _ in rings:
        for nid in ids:
            incident.setdefault(nid, set()).add(lv)
    best_key: tuple[float, int, str] | None = None
    best_nid: str | None = None
    for nid, lset in incident.items():
        sl = sorted(lv for lv in lset if 0 <= lv < len(heights))
        if z_slice is not None:
            sl_in = [lv for lv in sl if z_slice[0] <= lv <= z_slice[1]]
            if len(sl_in) < 3:
                continue
        else:
            sl_in = sl
            if len(sl_in) < 3:
                continue
        span = sl_in[-1] - sl_in[0]
        if span < min_span:
            continue
        pts = [node_xy_at_layer(base_xy, layer_coords, nid, lv) for lv in sl_in]
        if xy_box is not None:
            bx0, bx1, by0, by1 = xy_box
            if not any(bx0 <= px <= bx1 and by0 <= py <= by1 for px, py in pts):
                continue
        disp = sum(math.hypot(pts[i + 1][0] - pts[i][0], pts[i + 1][1] - pts[i][1]) for i in range(len(pts) - 1))
        if disp <= 1e-4:
            continue
        bx, by = base_xy[nid]
        center_bonus = 1.0 - 0.5 * math.hypot(bx - 0.5, by - 0.5)
        score = disp * 5.0 + 0.14 * min(span, 18) + 0.08 * len(sl_in) + 0.12 * center_bonus
        cand = (score, len(sl_in), nid)
        if best_key is None or cand > best_key:
            best_key = cand
            best_nid = nid
    return best_nid


def center_inset_box_on_vertex(
    data: Mapping[str, Any],
    node_id: str,
    *,
    box_frac: float = 0.28,
    z_slice: tuple[int, int] | None = None,
) -> tuple[float, float, float, float]:
    """Center a square XY crop window on a vertex's mean position across `z_slice`."""
    lvs = extract_layers(data)
    base_xy, layer_coords, rings = extract_layer_clean_rings(data, lvs)
    pts = []
    for _, lv, ids, _ in rings:
        if node_id in ids and (z_slice is None or (z_slice[0] <= lv <= z_slice[1])):
            pts.append(node_xy_at_layer(base_xy, layer_coords, node_id, lv))
    if not pts and node_id in base_xy:
        pts = [base_xy[node_id]]
    if not pts:
        return find_densest_inset_box(data, box_frac=box_frac, z_slice=z_slice)
    arr = np.asarray(pts, dtype=np.float64)
    cx, cy = float(arr[:, 0].mean()), float(arr[:, 1].mean())
    half = 0.5 * box_frac
    cx = min(max(cx, half), 1.0 - half)
    cy = min(max(cy, half), 1.0 - half)
    return (cx - half, cx + half, cy - half, cy + half)


def compute_tight_projected_limits(
    datas: Sequence[Mapping[str, Any]],
    delta_vis: float,
    *,
    z_slice: tuple[int, int] | None = None,
    quantile_trim: float = 0.0,
    pad_frac: float = 0.025,
    right_label_frac: float = 0.085,
) -> tuple[tuple[float, float], tuple[float, float]]:
    """Compute tight `(xlim, ylim)` directly from projected active geometry (true dead WS <= 12%)."""
    pts_p: list[np.ndarray] = []
    for d in datas:
        lvs = extract_layers(d)
        hs = get_layer_heights(d, lvs)
        _, _, rings = extract_layer_clean_rings(d, lvs)
        for _, lv, _, pts in rings:
            if z_slice is None or (z_slice[0] <= lv <= z_slice[1]):
                h = float(hs[lv]) if lv < len(hs) else float(lv)
                pts_p.append(project_unit_pts(pts, h, delta_vis))
    if not pts_p:
        return compute_tight_25d_limits(datas, delta_vis, z_slice=z_slice)
    arr = np.vstack(pts_p)
    if quantile_trim > 0.0 and len(arr) >= 60:
        xmin, xmax = np.quantile(arr[:, 0], [quantile_trim, 1.0 - quantile_trim])
        ymin, ymax = np.quantile(arr[:, 1], [quantile_trim, 1.0 - quantile_trim])
    else:
        xmin, xmax = float(arr[:, 0].min()), float(arr[:, 0].max())
        ymin, ymax = float(arr[:, 1].min()), float(arr[:, 1].max())
    dx = max(1e-6, float(xmax - xmin))
    dy = max(1e-6, float(ymax - ymin))
    return (
        (float(xmin) - pad_frac * dx, float(xmax) + right_label_frac * dx),
        (float(ymin) - pad_frac * dy, float(ymax) + pad_frac * dy),
    )


def compute_tight_25d_limits(
    datas: Sequence[Mapping[str, Any]],
    delta_vis: float,
    *,
    xy_bbox: tuple[float, float, float, float] | None = None,
    z_slice: tuple[int, int] | None = None,
    include_slab_labels: bool = True,
    pad_x_frac: float = 0.045,
    pad_y_frac: float = 0.045,
    right_label_frac: float = 0.085,
) -> tuple[tuple[float, float], tuple[float, float]]:
    """Compute tight `(xlim, ylim)` with dead whitespace targeted at <= 12%.

    When `xy_bbox=(x0,x1,y0,y1)` is provided, crops strictly to that XY box
    (instead of forcing the entire `[0,1]^2` unit square).
    """
    if xy_bbox is None:
        x0, x1, y0, y1 = (0.0, 1.0, 0.0, 1.0)
    else:
        x0, x1, y0, y1 = xy_bbox
    rect = np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1]], dtype=np.float64)

    lo_h = 0.0
    hi_h = 0.0
    found = False
    for d in datas:
        lvs = extract_layers(d)
        hs = get_layer_heights(d, lvs)
        if len(hs) == 0:
            continue
        if z_slice is not None:
            l_i = max(0, min(len(hs) - 1, int(z_slice[0])))
            h_i = max(l_i, min(len(hs) - 1, int(z_slice[1])))
            cur_lo, cur_hi = float(hs[l_i]), float(hs[h_i])
        else:
            cur_lo, cur_hi = float(hs[0]), float(hs[-1])
        if not found:
            lo_h, hi_h = cur_lo, cur_hi
            found = True
        else:
            lo_h = min(lo_h, cur_lo)
            hi_h = max(hi_h, cur_hi)

    p_lo = project_unit_pts(rect, lo_h, delta_vis)
    p_hi = project_unit_pts(rect, hi_h, delta_vis)
    pts = np.vstack([p_lo, p_hi])
    xmin, xmax = float(pts[:, 0].min()), float(pts[:, 0].max())
    ymin, ymax = float(pts[:, 1].min()), float(pts[:, 1].max())
    dx = max(1e-6, xmax - xmin)
    dy = max(1e-6, ymax - ymin)
    pr = (right_label_frac if include_slab_labels else pad_x_frac) * dx
    return (xmin - pad_x_frac * dx, xmax + pr), (ymin - pad_y_frac * dy, ymax + pad_y_frac * dy)


# ---------------------------------------------------------------------------
# Depth-Sorted Pillar Decomposition (0.5 deg threshold, white casing halo)
# ---------------------------------------------------------------------------
def build_depth_sorted_pillars_v6(
    data: Mapping[str, Any],
    base_xy: Mapping[str, tuple[float, float]],
    layer_coords: Mapping[int, Mapping[str, tuple[float, float]]],
    layers: Sequence[int] | np.ndarray,
    heights: np.ndarray,
    delta_vis: float,
    *,
    z_slice: tuple[int, int] | None = None,
    alpha_ref_deg: float = 35.0,
    highlight_vertex: str | None = None,
    obq_lw_override: float | None = None,
    obq_alpha_override: float | None = None,
) -> tuple[
    dict[int, list[tuple[float, np.ndarray, tuple[float, float, float, float], float, bool, str]]],
    dict[int, list[tuple[np.ndarray, bool, bool]]],
    list[tuple[np.ndarray, bool]],
    int,
    dict[str, float],
]:
    """Decompose adjacent-layer shared-vertex segments across intermediate integer layers.

    Returns:
      - `segs_by_layer[lv]`: list of `(depth_key, seg_2x2, rgba, lw_pt, is_obq, nkey)`
      - `contacts_by_layer[lv]`: list of `(proj_pt, is_obq_vertex, is_highlight)`
      - `ghost_segs`: list of `(seg_2x2, is_obq)` outside `z_slice`
      - `n_shared`: count of multi-layer shared vertices
      - `oob_stats`: out-of-bounds `[0,1]^2` summary (for fixed-frame arrow callouts)
    """
    k_count = len(heights)
    segs_by_layer: dict[int, list[tuple[float, np.ndarray, tuple[float, float, float, float], float, bool, str]]] = {}
    contacts_by_layer: dict[int, list[tuple[np.ndarray, bool, bool]]] = {}
    ghost_segs: list[tuple[np.ndarray, bool]] = []
    oob_stats = {"oob_count": 0.0, "max_x": 1.0, "min_x": 0.0, "max_y": 1.0, "min_y": 0.0}

    if k_count < 2:
        return segs_by_layer, contacts_by_layer, ghost_segs, 0, oob_stats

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
        return segs_by_layer, contacts_by_layer, ghost_segs, 0, oob_stats

    spans = sorted(item[2] for item in shared_list)
    hub_span_thresh = max(3, spans[min(len(spans) - 1, int(0.82 * len(spans)))])

    # Guaranteed lower bounds from §3.1:
    #   obq_lw >= 0.75 pt, obq_alpha >= 0.55 even on massive dense graphs.
    #   vertical slate alpha in [0.22, 0.38].
    if z_slice is not None:
        v_alpha, v_hub_alpha = 0.28, 0.38
        v_lw, v_hub_lw = 0.44, 0.56
        obq_alpha = 0.78
        obq_lw = 0.92
    elif n_sh <= 160:
        v_alpha, v_hub_alpha = 0.28, 0.38
        v_lw, v_hub_lw = 0.44, 0.56
        obq_alpha = 0.80
        obq_lw = 0.95
    elif n_sh <= 500:
        v_alpha, v_hub_alpha = 0.25, 0.34
        v_lw, v_hub_lw = 0.40, 0.50
        obq_alpha = 0.68
        obq_lw = 0.84
    else:
        v_alpha, v_hub_alpha = 0.22, 0.30
        v_lw, v_hub_lw = 0.36, 0.46
        obq_alpha = 0.58
        obq_lw = 0.76

    if obq_lw_override is not None:
        obq_lw = max(0.75, float(obq_lw_override))
    if obq_alpha_override is not None:
        obq_alpha = max(0.55, float(obq_alpha_override))

    pm_a, pm_b, pm_d, pm_e, z_step = projection_matrix(RENDER_AZIMUTH, RENDER_ELEVATION, delta_vis)

    def _proj(x: float, y: float, h_val: float) -> np.ndarray:
        dx0 = x - 0.5
        dy0 = y - 0.5
        return np.array([pm_a * dx0 + pm_b * dy0, pm_d * dx0 + pm_e * dy0 + h_val * z_step], dtype=np.float64)

    for nkey, lvs, span in shared_list:
        is_hub = span >= hub_span_thresh
        is_hl = highlight_vertex is not None and nkey == str(highlight_vertex)
        pts_at_lvs = [node_xy_at_layer(base_xy, layer_coords, nkey, lv) for lv in lvs]

        for px_u, py_u in pts_at_lvs:
            if px_u < 0.0 or px_u > 1.0 or py_u < 0.0 or py_u > 1.0:
                oob_stats["oob_count"] += 1.0
            oob_stats["min_x"] = min(oob_stats["min_x"], px_u)
            oob_stats["max_x"] = max(oob_stats["max_x"], px_u)
            oob_stats["min_y"] = min(oob_stats["min_y"], py_u)
            oob_stats["max_y"] = max(oob_stats["max_y"], py_u)

        vertex_has_obq = False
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
                vertex_has_obq = True
            seg_specs.append((k_a, k_b, pa, pb, is_obq, alpha_deg))

        for lv, (px_u, py_u) in zip(lvs, pts_at_lvs):
            if z_slice is None or (z_slice[0] <= lv <= z_slice[1]):
                contacts_by_layer.setdefault(lv, []).append((_proj(px_u, py_u, float(heights[lv])), vertex_has_obq, is_hl))

        dim_factor = 0.22 if (highlight_vertex is not None and not is_hl) else 1.0

        for k_a, k_b, pa, pb, is_obq, alpha_deg in seg_specs:
            h_a = float(heights[k_a])
            h_b = float(heights[k_b])
            dh = max(1e-12, h_b - h_a)
            if is_hl:
                rgba = to_rgba(OBLIQUE_BLUE_HIGH if is_obq else "#0f172a", 1.0)
                lw = 1.90 if is_obq else 1.45
            elif is_obq:
                rgba = oblique_blue_rgba(alpha_deg, max(0.55, obq_alpha) if highlight_vertex is None else obq_alpha * dim_factor, alpha_ref_deg=alpha_ref_deg)
                lw = obq_lw if highlight_vertex is None else max(0.50, obq_lw * 0.70)
            else:
                base_a = v_hub_alpha if is_hub else v_alpha
                rgba = to_rgba(VERTICAL_SLATE_HUB if is_hub else VERTICAL_SLATE, base_a * dim_factor)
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
                p0 = _proj(q0x, q0y, h0)
                p1 = _proj(q1x, q1y, h1)
                seg = np.vstack([p0, p1])
                mid_base = _proj(0.5 * (q0x + q1x), 0.5 * (q0y + q1y), 0.0)
                depth_key = -float(mid_base[1]) + (0.002 if is_obq else 0.0) + (1.0 if is_hl else 0.0)
                if z_slice is not None:
                    if z_slice[0] <= lv and (lv + 1) <= z_slice[1]:
                        segs_by_layer.setdefault(lv, []).append((depth_key, seg, rgba, lw, is_obq, nkey))
                    else:
                        ghost_segs.append((seg, is_obq))
                else:
                    segs_by_layer.setdefault(lv, []).append((depth_key, seg, rgba, lw, is_obq, nkey))

    return segs_by_layer, contacts_by_layer, ghost_segs, n_sh, oob_stats


def _choose_slab_layers(k_count: int, z_slice: tuple[int, int] | None) -> list[int]:
    """Select layers to receive thin glass-plane slabs and `L{k}` corner labels."""
    if k_count <= 0:
        return []
    if z_slice is not None:
        return list(range(max(0, z_slice[0]), min(k_count, z_slice[1] + 1)))
    if k_count <= 10:
        step = 2 if k_count > 6 else 1
        out = list(range(0, k_count, step))
    elif k_count <= 12:
        out = [0, 4, 8, k_count - 1]
    else:
        out = list(range(0, k_count, 5))
    if (k_count - 1) not in out:
        out.append(k_count - 1)
    return sorted(set(out))


# ---------------------------------------------------------------------------
# Main 2.5D Panel Renderer (VGTC Print-Ready)
# ---------------------------------------------------------------------------
def render_25d_panel_v6(
    ax: plt.Axes,
    data: Mapping[str, Any],
    *,
    delta_vis: float,
    z_slice: tuple[int, int] | None = None,
    xy_bbox: tuple[float, float, float, float] | None = None,
    fixed_xlim: tuple[float, float] | None = None,
    fixed_ylim: tuple[float, float] | None = None,
    show_shared_pillars: bool = True,
    show_slabs: bool = True,
    show_slab_labels: bool = True,
    show_ghost: bool = False,
    highlight_vertex: str | None = None,
    highlight_box_xy: tuple[float, float, float, float] | None = None,
    highlight_box_color: str = "#0f172a",
    highlight_box_lw: float = 0.85,
    highlight_box_height: float | None = None,
    fillet_frac: float = DEFAULT_FILLET_FRAC,
    emphasize_true_vertices: bool = False,
    inset_scale_bar_len: float | None = None,
    clip_to_unit_box: bool = False,
    oob_callout_text: str | None = None,
    alpha_ref_deg: float = 35.0,
    title: str = "",
    title_color: str = INK,
    callout_text: str = "",
    callout_pos: tuple[float, float] = (0.03, 0.96),
    callout_ha: str = "left",
    callout_va: str = "top",
    spine_color: str | None = None,
    spine_lw: float = 0.55,
    discrete_slice_palette: bool = False,
) -> dict[str, Any]:
    """Render one clean VGTC-ready 2.5D panel with white-halo oblique pillars & absolute colors."""
    layers = extract_layers(data)
    heights = get_layer_heights(data, layers)
    k_count = max(1, len(heights))
    base_xy, layer_coords, rings = extract_layer_clean_rings(data, layers)

    # Check OOB across all face vertices (for fixed [0,1]^2 Unconstrained warning arrows)
    oob_dirs = {"left": 0, "right": 0, "top": 0, "bottom": 0}
    max_oob = 0.0
    for _, _, _, pts in rings:
        if (pts[:, 0] < 0.0).any():
            oob_dirs["left"] += 1
            max_oob = max(max_oob, float(-pts[:, 0].min()))
        if (pts[:, 0] > 1.0).any():
            oob_dirs["right"] += 1
            max_oob = max(max_oob, float(pts[:, 0].max() - 1.0))
        if (pts[:, 1] < 0.0).any():
            oob_dirs["bottom"] += 1
            max_oob = max(max_oob, float(-pts[:, 1].min()))
        if (pts[:, 1] > 1.0).any():
            oob_dirs["top"] += 1
            max_oob = max(max_oob, float(pts[:, 1].max() - 1.0))

    slab_x0, slab_x1, slab_y0, slab_y1 = xy_bbox if xy_bbox is not None else (0.0, 1.0, 0.0, 1.0)
    rect_u = np.array(
        [[slab_x0, slab_y0], [slab_x1, slab_y0], [slab_x1, slab_y1], [slab_x0, slab_y1]],
        dtype=np.float64,
    )
    lo_lv = int(z_slice[0]) if z_slice is not None else 0
    hi_lv = min(k_count - 1, int(z_slice[1])) if z_slice is not None else (k_count - 1)
    h_base = float(heights[lo_lv]) if len(heights) > lo_lv else 0.0
    h_top = float(heights[hi_lv]) if len(heights) > hi_lv else 0.0

    # Subtle base slab + hairline grid
    base_proj = project_unit_pts(rect_u, h_base, delta_vis)
    ax.add_patch(
        MplPolygon(
            base_proj,
            closed=True,
            facecolor=SLAB_FILL,
            edgecolor=SLAB_EDGE,
            linewidth=0.55,
            zorder=1.0,
        )
    )
    grid_segs = []
    for t in (0.25, 0.50, 0.75):
        gx = slab_x0 + t * (slab_x1 - slab_x0)
        gy = slab_y0 + t * (slab_y1 - slab_y0)
        grid_segs.append(project_unit_pts(np.array([[gx, slab_y0], [gx, slab_y1]]), h_base, delta_vis))
        grid_segs.append(project_unit_pts(np.array([[slab_x0, gy], [slab_x1, gy]]), h_base, delta_vis))
    ax.add_collection(LineCollection(grid_segs, colors=GRID_LIGHT, linewidths=0.32, zorder=1.05))

    # Subtle corner guide rails between lo_lv and hi_lv
    if hi_lv > lo_lv:
        top_proj = project_unit_pts(rect_u, h_top, delta_vis)
        for ci in (0, 1, 3):
            ax.plot(
                [base_proj[ci, 0], top_proj[ci, 0]],
                [base_proj[ci, 1], top_proj[ci, 1]],
                color=GRID_LIGHT,
                lw=0.40,
                ls=":",
                zorder=1.1,
            )

    slab_layers = _choose_slab_layers(k_count, z_slice) if show_slabs else []
    z_span = 2.4 / max(1, k_count)

    # Filter rings by xy_bbox when doing tight inset zoom (keep intersecting rings only)
    face_records: list[tuple[int, int, np.ndarray, np.ndarray]] = []
    for e_idx, lv, _, pts in rings:
        if xy_bbox is not None and not emphasize_true_vertices:
            # Keep if ring bbox overlaps crop box
            if (
                pts[:, 0].max() < slab_x0
                or pts[:, 0].min() > slab_x1
                or pts[:, 1].max() < slab_y0
                or pts[:, 1].min() > slab_y1
            ):
                continue
        elif emphasize_true_vertices and xy_bbox is not None:
            if (
                pts[:, 0].max() < slab_x0
                or pts[:, 0].min() > slab_x1
                or pts[:, 1].max() < slab_y0
                or pts[:, 1].min() > slab_y1
            ):
                continue
        if clip_to_unit_box:
            pts_draw = np.column_stack([np.clip(pts[:, 0], 0.0, 1.0), np.clip(pts[:, 1], 0.0, 1.0)])
        else:
            pts_draw = pts
        h_val = float(heights[lv]) if lv < len(heights) else float(lv)
        fpts = fillet_polygon_ring(pts_draw, frac=0.0 if emphasize_true_vertices else fillet_frac)
        proj = project_unit_pts(fpts, h_val, delta_vis)
        raw_proj = project_unit_pts(pts_draw, h_val, delta_vis)
        face_records.append((e_idx, lv, proj, raw_proj))
    face_records.sort(key=lambda r: (r[1], -float(r[2][:, 1].mean()), r[0]))

    dense = len(face_records) > 400 and z_slice is None and not emphasize_true_vertices
    ghost_verts: list[np.ndarray] = []
    faces_by_layer: dict[int, list[tuple[np.ndarray, tuple[float, float, float, float], tuple[float, float, float, float], float]]] = {}
    vdots_by_layer: dict[int, list[np.ndarray]] = {}

    for e_idx, lv, proj, raw_proj in face_records:
        if z_slice is not None and not (z_slice[0] <= lv <= z_slice[1]):
            if show_ghost:
                ghost_verts.append(proj)
            continue
        if discrete_slice_palette and z_slice is not None:
            c_hex = ANATOMY_POLY_COLORS[e_idx % len(ANATOMY_POLY_COLORS)]
            rgb = to_rgba(c_hex)[:3]
            fc = (rgb[0], rgb[1], rgb[2], 0.28)
            ec = (rgb[0] * 0.65, rgb[1] * 0.65, rgb[2] * 0.65, 0.78)
            lw = 0.56
        else:
            fc, ec, lw = absolute_layer_poly_style(lv, k_count, z_slice=z_slice, dense=dense)
        if emphasize_true_vertices:
            fc = (fc[0], fc[1], fc[2], min(0.38, fc[3] + 0.08))
            ec = (ec[0], ec[1], ec[2], min(0.92, ec[3] + 0.14))
            lw = max(lw, 0.62)
        faces_by_layer.setdefault(lv, []).append((proj, fc, ec, lw))
        # §3.1.3: NEVER drop vertex dots even when >400 faces!
        vdots_by_layer.setdefault(lv, []).append(raw_proj)

    pillar_segs_by_layer: dict[int, list[tuple[float, np.ndarray, tuple[float, float, float, float], float, bool, str]]] = {}
    pillar_contacts_by_layer: dict[int, list[tuple[np.ndarray, bool, bool]]] = {}
    ghost_p_segs: list[tuple[np.ndarray, bool]] = []
    n_shared = 0
    if show_shared_pillars and k_count >= 2:
        pillar_segs_by_layer, pillar_contacts_by_layer, ghost_p_segs, n_shared, _ = build_depth_sorted_pillars_v6(
            data,
            base_xy,
            layer_coords,
            layers,
            heights,
            delta_vis,
            z_slice=z_slice,
            alpha_ref_deg=alpha_ref_deg,
            highlight_vertex=highlight_vertex,
        )

    if show_ghost and ghost_p_segs:
        ax.add_collection(
            LineCollection(
                [s for s, _ in ghost_p_segs],
                colors=to_rgba("#94a3b8", 0.06),
                linewidths=0.25,
                zorder=1.7,
            )
        )
    if show_ghost and ghost_verts:
        ax.add_collection(
            PolyCollection(
                ghost_verts,
                facecolors=[to_rgba("#94a3b8", 0.025)],
                edgecolors=[to_rgba("#94a3b8", 0.10)],
                linewidths=0.22,
                zorder=1.8,
            )
        )

    # Density-adaptive vertex micro-dots (retained even on >400 faces, never bead-blobbing!)
    total_raw_verts = sum(sum(len(arr) for arr in lst) for lst in vdots_by_layer.values())
    if emphasize_true_vertices:
        if total_raw_verts <= 55:
            vdot_s, vdot_alpha, vdot_edge, vdot_lw = 6.0, 0.90, "#ffffff", 0.35
        elif total_raw_verts <= 160:
            vdot_s, vdot_alpha, vdot_edge, vdot_lw = 2.8, 0.80, "#ffffff", 0.22
        elif total_raw_verts <= 420:
            vdot_s, vdot_alpha, vdot_edge, vdot_lw = 1.35, 0.65, "none", 0.0
        else:
            vdot_s, vdot_alpha, vdot_edge, vdot_lw = 0.72, 0.50, "none", 0.0
    elif z_slice is not None:
        vdot_s = 1.6 if total_raw_verts <= 400 else (0.90 if total_raw_verts <= 1200 else 0.55)
        vdot_alpha, vdot_edge, vdot_lw = 0.52, "none", 0.0
    elif len(face_records) <= 180:
        vdot_s, vdot_alpha, vdot_edge, vdot_lw = 1.6, 0.56, "none", 0.0
    elif len(face_records) <= 450:
        vdot_s, vdot_alpha, vdot_edge, vdot_lw = 1.05, 0.46, "none", 0.0
    else:
        vdot_s, vdot_alpha, vdot_edge, vdot_lw = 0.60, 0.38, "none", 0.0

    contact_s = (
        min(4.0, max(1.0, 220.0 / max(40.0, float(total_raw_verts))))
        if emphasize_true_vertices
        else (1.8 if z_slice is not None else (1.5 if n_shared <= 300 else 0.90))
    )
    dot_dim = 0.28 if highlight_vertex is not None else 1.0

    active_lo = lo_lv if z_slice is not None else 0
    active_hi = hi_lv if z_slice is not None else (k_count - 1)
    slab_set = set(slab_layers)

    for lv in range(active_lo, active_hi + 1):
        z_base = 3.0 + lv * z_span

        # Thin glass layer slab interleaved cleanly at layer height
        if lv in slab_set and lv > active_lo:
            sp = project_unit_pts(rect_u, float(heights[lv]), delta_vis)
            is_bnd = z_slice is not None and lv in (active_lo, active_hi)
            ax.add_patch(
                MplPolygon(
                    sp,
                    closed=True,
                    facecolor="#f8fafc",
                    edgecolor="#94a3b8" if is_bnd else "#cbd5e1",
                    alpha=0.14 if not is_bnd else 0.20,
                    linewidth=0.45 if is_bnd else 0.30,
                    linestyle="-" if is_bnd else "--",
                    zorder=z_base - 0.12 * z_span,
                )
            )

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

        layer_vdots = vdots_by_layer.get(lv)
        if layer_vdots:
            v_arr = np.vstack(layer_vdots)
            if len(v_arr) > 0:
                ax.scatter(
                    v_arr[:, 0],
                    v_arr[:, 1],
                    s=vdot_s,
                    c="#1e293b",
                    alpha=vdot_alpha * (0.55 if highlight_vertex is not None else 1.0),
                    edgecolors=vdot_edge,
                    linewidths=vdot_lw,
                    zorder=z_base + 0.22 * z_span,
                )

        # Contact dots with white rim for layer-incident clarity
        layer_contacts = pillar_contacts_by_layer.get(lv)
        if layer_contacts:
            v_pts = [pt for pt, is_o, is_h in layer_contacts if not is_o and not is_h]
            o_pts = [pt for pt, is_o, is_h in layer_contacts if is_o and not is_h]
            h_pts = [pt for pt, _, is_h in layer_contacts if is_h]
            if v_pts:
                arr = np.asarray(v_pts, dtype=np.float64)
                ax.scatter(
                    arr[:, 0],
                    arr[:, 1],
                    s=contact_s,
                    c=VERTICAL_SLATE_HUB,
                    alpha=0.52 * dot_dim,
                    edgecolors="#ffffff" if contact_s >= 1.5 else "none",
                    linewidths=0.18 if contact_s >= 1.5 else 0.0,
                    zorder=z_base + 0.36 * z_span,
                )
            if o_pts:
                arr = np.asarray(o_pts, dtype=np.float64)
                ax.scatter(
                    arr[:, 0],
                    arr[:, 1],
                    s=contact_s * 1.15,
                    c=OBLIQUE_BLUE_HIGH,
                    alpha=0.84 * dot_dim,
                    edgecolors="#ffffff" if contact_s >= 1.5 else "none",
                    linewidths=0.22 if contact_s >= 1.5 else 0.0,
                    zorder=z_base + 0.42 * z_span,
                )
            if h_pts:
                arr = np.asarray(h_pts, dtype=np.float64)
                ax.scatter(
                    arr[:, 0],
                    arr[:, 1],
                    s=20.0,
                    c="#f59e0b",
                    alpha=1.0,
                    edgecolors="#0f172a",
                    linewidths=0.75,
                    zorder=z_base + 0.90 * z_span,
                )

        # Depth-sorted pillar segments with mandatory WHITE CASING HALO on oblique & highlighted!
        layer_psegs = pillar_segs_by_layer.get(lv)
        if layer_psegs:
            layer_psegs.sort(key=lambda item: item[0])
            vert_items = [it for it in layer_psegs if not it[4] and (highlight_vertex is None or it[5] != str(highlight_vertex))]
            obq_items = [it for it in layer_psegs if it[4] and (highlight_vertex is None or it[5] != str(highlight_vertex))]
            hl_items = [it for it in layer_psegs if highlight_vertex is not None and it[5] == str(highlight_vertex)]

            if vert_items:
                ax.add_collection(
                    LineCollection(
                        [it[1] for it in vert_items],
                        colors=[it[2] for it in vert_items],
                        linewidths=[it[3] for it in vert_items],
                        capstyle="round",
                        zorder=z_base + 0.50 * z_span,
                    )
                )
            if obq_items:
                # White casing halo: lw + 0.90 pt normally; refined 0.72x inside dense 1:1 insets
                if emphasize_true_vertices and highlight_vertex is None:
                    lw_scale = 0.72
                    halo_pad = 0.56
                    halo_alpha = 0.72
                elif highlight_vertex is not None:
                    lw_scale = 1.0
                    halo_pad = 0.35
                    halo_alpha = 0.25
                else:
                    lw_scale = 1.0
                    halo_pad = 0.90
                    halo_alpha = 0.78
                ax.add_collection(
                    LineCollection(
                        [it[1] for it in obq_items],
                        colors=[to_rgba("#ffffff", halo_alpha) for _ in obq_items],
                        linewidths=[it[3] * lw_scale + halo_pad for it in obq_items],
                        capstyle="round",
                        zorder=z_base + 0.62 * z_span,
                    )
                )
                ax.add_collection(
                    LineCollection(
                        [it[1] for it in obq_items],
                        colors=[it[2] for it in obq_items],
                        linewidths=[it[3] * lw_scale for it in obq_items],
                        capstyle="round",
                        zorder=z_base + 0.66 * z_span,
                    )
                )
            if hl_items:
                # Unmistakable T2 tracked hub chain: extra-thick white casing + bold royal blue/slate
                ax.add_collection(
                    LineCollection(
                        [it[1] for it in hl_items],
                        colors=[to_rgba("#ffffff", 0.96) for _ in hl_items],
                        linewidths=[it[3] + 1.8 for it in hl_items],
                        capstyle="round",
                        zorder=z_base + 0.85 * z_span,
                    )
                )
                ax.add_collection(
                    LineCollection(
                        [it[1] for it in hl_items],
                        colors=[it[2] for it in hl_items],
                        linewidths=[it[3] for it in hl_items],
                        capstyle="round",
                        zorder=z_base + 0.88 * z_span,
                    )
                )

    # Set tight limits
    if fixed_xlim is not None and fixed_ylim is not None:
        ax.set_xlim(fixed_xlim)
        ax.set_ylim(fixed_ylim)
    else:
        xl, yl = compute_tight_25d_limits(
            [data],
            delta_vis,
            xy_bbox=xy_bbox,
            z_slice=z_slice,
            include_slab_labels=show_slab_labels,
        )
        ax.set_xlim(xl)
        ax.set_ylim(yl)

    ax.set_aspect("equal", adjustable="box")

    # Slab corner labels (`L0, L5, ...`) anchored at TRUE rightmost projected corner!
    if show_slab_labels and slab_layers:
        rc_u = _rightmost_corner(slab_x0, slab_x1, slab_y0, slab_y1, delta_vis)
        right_corner = project_unit_pts(rc_u.reshape(1, 2), 0.0, delta_vis)[0]
        xlim_cur = ax.get_xlim()
        ylim_cur = ax.get_ylim()
        x_span_vis = max(1e-6, xlim_cur[1] - xlim_cur[0])
        y_span_vis = max(1e-6, ylim_cur[1] - ylim_cur[0])
        _, _, _, _, z_step = projection_matrix(RENDER_AZIMUTH, RENDER_ELEVATION, delta_vis)
        # Keep tick & text cleanly inside the visible right gutter even on tight projected crops
        gutter_frac = 0.088 if (z_slice is not None and max(slab_layers) < 10) else 0.118
        rail_x = min(float(right_corner[0]) + 0.010 * x_span_vis, xlim_cur[1] - gutter_frac * x_span_vis)
        if z_slice is None and rail_x < float(right_corner[0]):
            rail_x = float(right_corner[0])
        min_dy = 0.088 * y_span_vis
        last_y = -1e18
        endpoints = {slab_layers[0], slab_layers[-1]}
        # Pre-check vertical anchor (clamp inside visible Y if slab corner fell outside crop)
        y_lo = float(right_corner[1]) + float(heights[slab_layers[0]]) * z_step
        y_hi = float(right_corner[1]) + float(heights[slab_layers[-1]]) * z_step
        if z_slice is not None and (y_lo < ylim_cur[0] or y_hi > ylim_cur[1]):
            y_lo = ylim_cur[0] + 0.16 * y_span_vis
            y_hi = ylim_cur[1] - 0.16 * y_span_vis
            use_clamped_y = True
        else:
            use_clamped_y = False
        ax.plot([rail_x, rail_x], [y_lo, y_hi], color=GRID_MID, lw=0.45, zorder=8.8)
        h_lo_raw = float(heights[slab_layers[0]])
        h_hi_raw = float(heights[slab_layers[-1]])
        h_span_raw = max(1e-9, h_hi_raw - h_lo_raw)
        min_end_gap = 0.20 * y_span_vis if (z_slice is not None and len(slab_layers) >= 2) else 0.78 * min_dy
        for li in slab_layers:
            if li >= len(heights):
                continue
            if use_clamped_y:
                ly = y_lo + ((float(heights[li]) - h_lo_raw) / h_span_raw) * (y_hi - y_lo)
            else:
                ly = float(right_corner[1]) + float(heights[li]) * z_step
            if li not in endpoints and ((ly - last_y) < min_dy or (y_hi - ly) < 0.85 * min_dy):
                continue
            if li == slab_layers[-1] and li != slab_layers[0] and (ly - last_y) < min_end_gap:
                ly_txt = last_y + min_end_gap
            else:
                ly_txt = ly
            ax.plot(
                [rail_x - 0.004 * x_span_vis, rail_x + 0.014 * x_span_vis],
                [ly, ly],
                color=INK if li in endpoints else TEXT_SUBTLE,
                lw=0.55 if li in endpoints else 0.40,
                zorder=9.0,
            )
            ax.text(
                rail_x + 0.020 * x_span_vis,
                ly_txt,
                f"L{li}",
                fontsize=6.5,
                color=INK if li in endpoints else TEXT_MUTED,
                fontweight="bold" if li in endpoints else "normal",
                va="center",
                ha="left",
                bbox=dict(boxstyle="square,pad=0.02", facecolor="#ffffff", edgecolor="none", alpha=0.72),
                zorder=9.5,
            )
            last_y = ly_txt

    # Dedicated crisp X-ray polyline overlay for the single T2 tracked hub chain
    # (prevents translucent upper faces from veiling the traced segment!)
    if highlight_vertex is not None:
        hl_pts_all: list[tuple[int, np.ndarray]] = []
        for lv_h in range(active_lo, active_hi + 1):
            lc_h = pillar_contacts_by_layer.get(lv_h)
            if not lc_h:
                continue
            for pt_h, _, is_h in lc_h:
                if is_h:
                    hl_pts_all.append((lv_h, pt_h))
        hl_pts_all.sort(key=lambda pair: pair[0])
        if len(hl_pts_all) >= 2:
            arr_hl = np.asarray([p for _, p in hl_pts_all], dtype=np.float64)
            # Bold black-edged orange T2 chain (white outer glow -> obsidian edge -> bright amber core)
            ax.plot(
                arr_hl[:, 0],
                arr_hl[:, 1],
                color="#ffffff",
                lw=4.0,
                alpha=0.88,
                solid_capstyle="round",
                solid_joinstyle="round",
                zorder=10.1,
            )
            ax.plot(
                arr_hl[:, 0],
                arr_hl[:, 1],
                color="#0f172a",
                lw=2.8,
                alpha=0.98,
                solid_capstyle="round",
                solid_joinstyle="round",
                zorder=10.3,
            )
            ax.plot(
                arr_hl[:, 0],
                arr_hl[:, 1],
                color="#f59e0b",
                lw=1.6,
                alpha=1.0,
                solid_capstyle="round",
                solid_joinstyle="round",
                zorder=10.5,
            )
            ax.scatter(
                arr_hl[:, 0],
                arr_hl[:, 1],
                s=22.0,
                c="#f59e0b",
                alpha=1.0,
                edgecolors="#0f172a",
                linewidths=0.78,
                zorder=10.7,
            )

    # Optional identical-world-scale bar for 1:1 magnification insets
    if inset_scale_bar_len is not None and inset_scale_bar_len > 0.0:
        xlim_cur = ax.get_xlim()
        ylim_cur = ax.get_ylim()
        # Exact projected horizontal length of Δx = inset_scale_bar_len along unit axis
        pm_a, pm_b, pm_d, pm_e, _ = projection_matrix(RENDER_AZIMUTH, RENDER_ELEVATION, delta_vis)
        bar_w = math.hypot(pm_a, pm_d) * float(inset_scale_bar_len)
        bx0 = xlim_cur[0] + 0.06 * (xlim_cur[1] - xlim_cur[0])
        by0 = ylim_cur[0] + 0.08 * (ylim_cur[1] - ylim_cur[0])
        ax.plot([bx0, bx0 + bar_w], [by0, by0], color="#ffffff", lw=2.6, alpha=0.88, solid_capstyle="butt", zorder=11.8)
        ax.plot([bx0, bx0 + bar_w], [by0, by0], color=INK, lw=1.15, solid_capstyle="butt", zorder=12.0)
        tick_h = 0.025 * (ylim_cur[1] - ylim_cur[0])
        ax.plot([bx0, bx0], [by0 - tick_h, by0 + tick_h], color=INK, lw=0.85, zorder=12.0)
        ax.plot([bx0 + bar_w, bx0 + bar_w], [by0 - tick_h, by0 + tick_h], color=INK, lw=0.85, zorder=12.0)
        ax.text(
            bx0 + 0.5 * bar_w,
            by0 + 1.45 * tick_h,
            f"Δ={inset_scale_bar_len:.2f}",
            ha="center",
            va="bottom",
            fontsize=6.5,
            color=INK,
            bbox=dict(boxstyle="square,pad=0.06", facecolor="#ffffff", edgecolor="none", alpha=0.82),
            zorder=12.2,
        )

    # Optional inset locator frame on overview panel (height synced to band top when supplied)
    if highlight_box_xy is not None:
        bx0, bx1, by0, by1 = highlight_box_xy
        box_u = np.array([[bx0, by0], [bx1, by0], [bx1, by1], [bx0, by1]], dtype=np.float64)
        mid_h = float(highlight_box_height) if highlight_box_height is not None else 0.5 * (h_base + h_top)
        bp = project_unit_pts(box_u, mid_h, delta_vis)
        ax.add_patch(
            MplPolygon(
                bp,
                closed=True,
                facecolor="none",
                edgecolor=highlight_box_color,
                linewidth=highlight_box_lw,
                linestyle="--",
                zorder=11.0,
            )
        )

    # Optional out-of-bounds warning arrow callouts when clipping Unconstrained into [0,1]^2
    if clip_to_unit_box and (max_oob > 1e-4 or oob_callout_text):
        xlim_cur = ax.get_xlim()
        ylim_cur = ax.get_ylim()
        xspan = xlim_cur[1] - xlim_cur[0]
        yspan = ylim_cur[1] - ylim_cur[0]
        if max_oob > 1e-4:
            if oob_dirs["right"] > 0 or oob_dirs["top"] > 0:
                ax.annotate(
                    "",
                    xy=(xlim_cur[1] - 0.02 * xspan, ylim_cur[1] - 0.14 * yspan),
                    xytext=(xlim_cur[1] - 0.16 * xspan, ylim_cur[1] - 0.24 * yspan),
                    arrowprops=dict(arrowstyle="-|>,head_length=0.45,head_width=0.28", color=COL_OOB_WARN, lw=1.1),
                    zorder=12.0,
                )
            if oob_dirs["left"] > 0 or oob_dirs["bottom"] > 0:
                ax.annotate(
                    "",
                    xy=(xlim_cur[0] + 0.02 * xspan, ylim_cur[0] + 0.14 * yspan),
                    xytext=(xlim_cur[0] + 0.16 * xspan, ylim_cur[0] + 0.24 * yspan),
                    arrowprops=dict(arrowstyle="-|>,head_length=0.45,head_width=0.28", color=COL_OOB_WARN, lw=1.1),
                    zorder=12.0,
                )
        if oob_callout_text:
            ax.text(
                0.03,
                0.04,
                oob_callout_text,
                transform=ax.transAxes,
                ha="left",
                va="bottom",
                fontsize=6.5,
                fontweight="bold",
                color=COL_OOB_WARN,
                bbox=dict(boxstyle="square,pad=0.14", facecolor="#fff7ed", edgecolor=COL_OOB_WARN, lw=0.45),
                zorder=13.0,
            )

    ax.set_xticks([])
    ax.set_yticks([])
    if spine_color is None:
        for sp in ax.spines.values():
            sp.set_visible(False)
    else:
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_edgecolor(spine_color)
            sp.set_linewidth(spine_lw)

    if title:
        ax.set_title(title, fontsize=7.2, fontweight="bold", color=title_color, pad=3.0)

    # Minimal 1-2 metric key callout (no rounded card box, no 10-metric dump!)
    if callout_text:
        ax.text(
            callout_pos[0],
            callout_pos[1],
            callout_text,
            transform=ax.transAxes,
            ha=callout_ha,
            va=callout_va,
            fontsize=6.5,
            color=INK,
            bbox=dict(boxstyle="square,pad=0.10", facecolor="#ffffff", edgecolor="none", alpha=0.80),
            zorder=12.0,
        )

    return {"oob_dirs": oob_dirs, "max_oob": max_oob, "n_faces": len(face_records), "n_shared": n_shared}


# ---------------------------------------------------------------------------
# 2D Monochrome / Density Panel (Never Reuses Z-Layer Colors!)
# ---------------------------------------------------------------------------
def render_topdown_mono_panel(
    ax: plt.Axes,
    data: Mapping[str, Any],
    *,
    highlight_box_xy: tuple[float, float, float, float] | None = None,
    title: str = "",
) -> None:
    """Render a 2D top-down overview using monochrome slate + density (no Z-layer hues)."""
    lvs = extract_layers(data)
    _, _, rings = extract_layer_clean_rings(data, lvs)
    polys = [pts for _, _, _, pts in rings]
    if polys:
        cents = np.asarray([pts.mean(axis=0) for pts in polys], dtype=np.float64)
        grid_n = 18
        grid = np.zeros((grid_n, grid_n), dtype=np.float64)
        ix = np.clip((cents[:, 0] * grid_n).astype(np.int64), 0, grid_n - 1)
        iy = np.clip((cents[:, 1] * grid_n).astype(np.int64), 0, grid_n - 1)
        np.add.at(grid, (iy, ix), 1.0)
        for _ in range(2):
            tmp = np.pad(grid, ((0, 0), (1, 1)), mode="edge")
            grid = 0.25 * tmp[:, :-2] + 0.50 * tmp[:, 1:-1] + 0.25 * tmp[:, 2:]
            tmp = np.pad(grid, ((1, 1), (0, 0)), mode="edge")
            grid = 0.25 * tmp[:-2, :] + 0.50 * tmp[1:-1, :] + 0.25 * tmp[2:, :]
        if grid.max() > 0:
            grid /= grid.max()
        ax.imshow(
            grid,
            extent=(0.0, 1.0, 0.0, 1.0),
            origin="lower",
            cmap=TOPDOWN_DENSITY_CMAP,
            interpolation="bilinear",
            zorder=1.0,
        )
        ax.add_collection(
            PolyCollection(
                polys,
                facecolors=[to_rgba(TOPDOWN_FACE_FILL, 0.07)],
                edgecolors=[to_rgba(TOPDOWN_FACE_EDGE, 0.36)],
                linewidths=0.32,
                zorder=2.0,
            )
        )
    if highlight_box_xy is not None:
        bx0, bx1, by0, by1 = highlight_box_xy
        ax.add_patch(
            MplPolygon(
                [[bx0, by0], [bx1, by0], [bx1, by1], [bx0, by1]],
                closed=True,
                facecolor="none",
                edgecolor=INK,
                linewidth=0.85,
                linestyle="--",
                zorder=4.0,
            )
        )
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor(GRID_MID)
        sp.set_linewidth(0.5)
    if title:
        ax.set_title(title, fontsize=6.7, color=TEXT_MUTED, pad=2.0)


# ---------------------------------------------------------------------------
# Dead-Whitespace Measurement Helper (targets <= 12% on Z-slice crops)
# ---------------------------------------------------------------------------
def measure_panel_dead_whitespace_ratio(
    data: Mapping[str, Any],
    delta_vis: float,
    xlim: tuple[float, float],
    ylim: tuple[float, float],
    *,
    z_slice: tuple[int, int] | None = None,
) -> float:
    """Estimate fraction of empty vertical/horizontal margin outside projected active geometry."""
    lvs = extract_layers(data)
    heights = get_layer_heights(data, lvs)
    _, _, rings = extract_layer_clean_rings(data, lvs)
    pts_p = []
    for _, lv, _, pts in rings:
        if z_slice is None or (z_slice[0] <= lv <= z_slice[1]):
            h = float(heights[lv]) if lv < len(heights) else float(lv)
            pts_p.append(project_unit_pts(pts, h, delta_vis))
    if not pts_p:
        return 1.0
    arr = np.vstack(pts_p)
    x0, x1 = max(xlim[0], float(arr[:, 0].min())), min(xlim[1], float(arr[:, 0].max()))
    y0, y1 = max(ylim[0], float(arr[:, 1].min())), min(ylim[1], float(arr[:, 1].max()))
    bbox_area = max(0.0, x1 - x0) * max(0.0, y1 - y0)
    panel_area = max(1e-12, (xlim[1] - xlim[0]) * (ylim[1] - ylim[0]))
    return float(max(0.0, 1.0 - bbox_area / panel_area))


def draw_panel_connector_arrow(fig: plt.Figure, x0: float, y0: float, x1: float, y1: float, *, color: str = TEXT_SUBTLE) -> None:
    arr = FancyArrowPatch(
        (x0, y0),
        (x1, y1),
        transform=fig.transFigure,
        arrowstyle="-|>,head_length=3.2,head_width=1.8",
        linewidth=0.65,
        color=color,
        zorder=20,
    )
    fig.add_artist(arr)
