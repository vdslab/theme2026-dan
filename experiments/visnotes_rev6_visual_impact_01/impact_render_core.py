#!/usr/bin/env python3
"""Studio-quality 2.5D rendering engine for Visual Impact experiments (Rev. 6).

Strictly isolated inside `experiments/visnotes_rev6_visual_impact_01/`.
Never modifies existing scripts, raw data, display JSONs, or past results.

Key visual breakthroughs over uniform-halo Rev. 6:
  1. Subtraction Aesthetics (Focus+Context):
     - Background oblique pillars render as slender muted sky-slate threads
       (lw=0.28-0.40 pt, alpha=0.18-0.30, NO white halo) -> eliminates blue sandstorm!
     - Only top hero oblique bundles / tracked chains receive reserved royal blue
       (#1d4ed8 / #0284c7) or amber (#f59e0b) + crisp white casing halo + contact rings.
  2. Studio Depth & Glass Slabs (Qu 2017/2022 & Arena3D feel):
     - Soft ambient drop shadow beneath the base slab.
     - Thin frosted glass layer slabs with crisp back-edge separation.
     - Back-to-front atmospheric depth fade (clean bright whites, zero mud).
  3. Optimal Camera `(azimuth, elevation)`:
     - Arbitrary camera angles so hero oblique bundles fan wide horizontally
       instead of projecting into degenerate vertical stacks.
  4. Paper-Ghost Matched-Bundle Mode (Anti-Cobweb):
     - Polygons drop to pale hairline paper silhouettes (alpha=0.07-0.10) while
       identical matched high-span hub vertices render bold in both Selective
       (clean parallel ribbons) and Unconstrained (chaotic tangled cobweb).
  5. Exact Piercing Highlight (Stage 1 -> Stage 2):
     - Optional crimson hollow rings mark vertical non-member piercing sites in
       Stage 1, disappearing when Stage 2 deflects those pillars obliquely.
  6. Preserved Scientific Honesty & CVD Safety:
     - Blue-free 4-stop absolute layer ramp (#4f8f7d -> #a3a86b -> #d4a25e -> #c97b5d).
     - Unified 0.5 deg vertical threshold; never re-normalizes Z-slice colors.
     - FontType 42 TrueType PDFs, 6.5-8.5 pt labels at native VGTC widths.
"""

from __future__ import annotations

from itertools import groupby
import math
from pathlib import Path
from typing import Any, Mapping, Sequence

import matplotlib

matplotlib.use("Agg")
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import LinearSegmentedColormap, to_rgba
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, Patch, Polygon as MplPolygon
import matplotlib.pyplot as plt
import numpy as np

from experiments.visnotes_oblique_metrics import (
    DEFAULT_VERTICAL_ANGLE_DEG,
    extract_layer_node_coords,
    node_xy_at_layer,
)
from experiments.visnotes_visibility import extract_layers, projection_matrix

# ---------------------------------------------------------------------------
# Constants & Studio Palette (Blue-Free Faces, Reserved Blue Oblique)
# ---------------------------------------------------------------------------
VERTICAL_ANGLE_THRESH_DEG: float = float(DEFAULT_VERTICAL_ANGLE_DEG)  # 0.5 deg
DEFAULT_FILLET_FRAC: float = 0.065
VGTC_FULL_WIDTH_IN: float = 7.00
VGTC_COL_WIDTH_IN: float = 3.33

BG_WHITE = "#ffffff"
INK = "#0f172a"
TEXT_MUTED = "#475569"
TEXT_SUBTLE = "#64748b"
GRID_LIGHT = "#e8edf3"
GRID_MID = "#cbd5e1"
SLAB_FILL = "#f4f7fa"
SLAB_EDGE = "#cbd5e1"
SHADOW_SLATE = "#94a3b8"

# Blue-free CVD-safe 4-stop absolute layer palette
POLY_LAYER_STOPS: tuple[str, ...] = (
    "#4f8f7d",  # Soft Sage (low)
    "#a3a86b",  # Olive Sand
    "#d4a25e",  # Warm Sand
    "#c97b5d",  # Soft Terracotta (high)
)
POLY_LAYER_CMAP = LinearSegmentedColormap.from_list("impact_blue_free_layers", list(POLY_LAYER_STOPS))

# Reserved blue family for oblique pillars
OBLIQUE_HERO_LOW = "#0284c7"
OBLIQUE_HERO_HIGH = "#1d4ed8"
OBLIQUE_CTX_MUTED = "#6d94c4"   # calm muted context blue-slate (NO halo)

# Neutral slate for vertical pillars
VERTICAL_CTX_SLATE = "#94a3b8"
VERTICAL_HERO_SLATE = "#475569"

# Accents
COL_STAGE1 = "#4f8f7d"
COL_STAGE2 = "#1d4ed8"
COL_UNCONSTR = "#c2410c"
COL_CONV = "#64748b"
COL_PIERCE_RED = "#dc2626"
COL_TRACE_AMBER = "#f59e0b"

# Palette for matched hub bundle comparison (up to 8 distinct CVD-safe accents inside paper ghost!)
BUNDLE_PALETTE: tuple[str, ...] = (
    "#1d4ed8",  # royal blue
    "#0284c7",  # cerulean
    "#0369a1",  # deep cyan-blue
    "#2563eb",  # bright cobalt
    "#0f766e",  # deep teal
    "#b45309",  # warm amber-brown
    "#be123c",  # crisp crimson
    "#4338ca",  # deep indigo
)

# Warm-vs-cool contrast for Unconstrained cobweb (still CVD safe)
COBWEB_PALETTE_SEL = ("#1d4ed8", "#0284c7", "#0369a1", "#2563eb")
COBWEB_PALETTE_UNC = ("#c2410c", "#ea580c", "#b91c1c", "#9a3412")


def setup_studio_rcparams(base_pt: float = 7.0) -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": base_pt,
            "axes.titlesize": max(6.8, base_pt + 0.4),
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
            "text.color": INK,
            "figure.facecolor": BG_WHITE,
            "axes.facecolor": BG_WHITE,
            "savefig.facecolor": BG_WHITE,
            "savefig.pad_inches": 0.02,
        }
    )


def save_pdf_and_png(fig: plt.Figure, pdf_path: Path, png_path: Path | None = None, *, png_dpi: int = 300) -> None:
    pdf_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(pdf_path, format="pdf", facecolor=BG_WHITE)
    if png_path is not None:
        png_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(png_path, format="png", dpi=png_dpi, facecolor=BG_WHITE)
    plt.close(fig)


# ---------------------------------------------------------------------------
# CVD Simulation (for verification)
# ---------------------------------------------------------------------------
_CVD_MATRICES: dict[str, np.ndarray] = {
    "deuteranopia": np.array([[0.367322, 0.860646, -0.227968], [0.280085, 0.672501, 0.047413], [-0.011820, 0.042940, 0.968881]]),
    "protanopia": np.array([[0.152286, 1.052583, -0.204868], [0.114503, 0.786281, 0.099216], [-0.003882, -0.048116, 1.051998]]),
}


def simulate_cvd_hex(hex_color: str, mode: str) -> tuple[float, float, float]:
    srgb = np.asarray(to_rgba(hex_color)[:3], dtype=np.float64)
    lin = np.where(srgb <= 0.04045, srgb / 12.92, ((srgb + 0.055) / 1.055) ** 2.4)
    sim = np.clip(_CVD_MATRICES[mode] @ lin, 0.0, 1.0)
    out = np.where(sim <= 0.0031308, sim * 12.92, 1.055 * (sim ** (1.0 / 2.4)) - 0.055)
    return (float(out[0]), float(out[1]), float(out[2]))


# ---------------------------------------------------------------------------
# Projection & Geometry Helpers (Variable Azimuth & Elevation!)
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
    azimuth: float = 45.0,
    elevation: float = 35.0,
) -> np.ndarray:
    xy_c = xy_unit - 0.5
    a, b, d, e, z_step = projection_matrix(azimuth, elevation, delta_vis)
    px = a * xy_c[:, 0] + b * xy_c[:, 1]
    py = d * xy_c[:, 0] + e * xy_c[:, 1] + np.asarray(height_vals, dtype=np.float64) * z_step
    return np.column_stack([px, py])


def fillet_polygon_ring(pts: np.ndarray, *, frac: float = DEFAULT_FILLET_FRAC) -> np.ndarray:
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
    out[0::3], out[1::3], out[2::3] = q_in, q_mid, q_out
    return out


def extract_layer_clean_rings(
    data: Mapping[str, Any],
    layers: Sequence[int] | np.ndarray,
) -> tuple[
    dict[str, tuple[float, float]],
    dict[int, dict[str, tuple[float, float]]],
    list[tuple[int, int, list[str], np.ndarray]],
]:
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


def _rightmost_corner(x0: float, x1: float, y0: float, y1: float, delta_vis: float, azimuth: float, elevation: float) -> np.ndarray:
    corners = np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1]], dtype=np.float64)
    proj = project_unit_pts(corners, 0.0, delta_vis, azimuth=azimuth, elevation=elevation)
    return corners[int(np.argmax(proj[:, 0]))]


def find_densest_window(rings: Sequence[tuple[int, int, list[str], np.ndarray]], k_count: int, *, width: int = 5) -> tuple[int, int]:
    if k_count <= width:
        return (0, max(0, k_count - 1))
    counts = [0] * k_count
    for _, lv, _, _ in rings:
        if 0 <= lv < k_count:
            counts[lv] += 1
    best_s, best_sc = 0, -1
    mid_t = 0.5 * (k_count - width)
    for s in range(0, k_count - width + 1):
        c_sum = sum(counts[s : s + width])
        if c_sum > best_sc or (c_sum == best_sc and abs(s - mid_t) < abs(best_s - mid_t)):
            best_s, best_sc = s, c_sum
    return (best_s, best_s + width - 1)


def find_active_xy_bbox(
    datas: Sequence[Mapping[str, Any]],
    *,
    z_slice: tuple[int, int] | None = None,
    quantile_trim: float = 0.01,
    pad_frac: float = 0.02,
) -> tuple[float, float, float, float]:
    pts_list = []
    for d in datas:
        lvs = extract_layers(d)
        _, _, rings = extract_layer_clean_rings(d, lvs)
        for _, lv, _, pts in rings:
            if z_slice is None or (z_slice[0] <= lv <= z_slice[1]):
                pts_list.append(pts)
    if not pts_list:
        return (0.0, 1.0, 0.0, 1.0)
    arr = np.vstack(pts_list)
    if quantile_trim > 0.0 and len(arr) >= 40:
        x0, x1 = np.quantile(arr[:, 0], [quantile_trim, 1.0 - quantile_trim])
        y0, y1 = np.quantile(arr[:, 1], [quantile_trim, 1.0 - quantile_trim])
    else:
        x0, x1 = float(arr[:, 0].min()), float(arr[:, 0].max())
        y0, y1 = float(arr[:, 1].min()), float(arr[:, 1].max())
    dx, dy = max(0.05, float(x1 - x0)), max(0.05, float(y1 - y0))
    return (max(0.0, float(x0) - pad_frac * dx), min(1.0, float(x1) + pad_frac * dx), max(0.0, float(y0) - pad_frac * dy), min(1.0, float(y1) + pad_frac * dy))


def compute_tight_25d_limits(
    datas: Sequence[Mapping[str, Any]],
    delta_vis: float,
    *,
    azimuth: float = 45.0,
    elevation: float = 35.0,
    xy_bbox: tuple[float, float, float, float] | None = None,
    z_slice: tuple[int, int] | None = None,
    include_slab_labels: bool = True,
    pad_x_frac: float = 0.03,
    pad_y_frac: float = 0.03,
    right_label_frac: float = 0.11,
) -> tuple[tuple[float, float], tuple[float, float]]:
    x0, x1, y0, y1 = xy_bbox if xy_bbox is not None else (0.0, 1.0, 0.0, 1.0)
    rect = np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1]], dtype=np.float64)
    lo_h, hi_h, found = 0.0, 0.0, False
    for d in datas:
        lvs = extract_layers(d)
        hs = get_layer_heights(d, lvs)
        if len(hs) == 0:
            continue
        if z_slice is not None:
            li = max(0, min(len(hs) - 1, int(z_slice[0])))
            hi = max(li, min(len(hs) - 1, int(z_slice[1])))
            cur_lo, cur_hi = float(hs[li]), float(hs[hi])
        else:
            cur_lo, cur_hi = float(hs[0]), float(hs[-1])
        if not found:
            lo_h, hi_h, found = cur_lo, cur_hi, True
        else:
            lo_h, hi_h = min(lo_h, cur_lo), max(hi_h, cur_hi)
    pts = np.vstack([
        project_unit_pts(rect, lo_h, delta_vis, azimuth=azimuth, elevation=elevation),
        project_unit_pts(rect, hi_h, delta_vis, azimuth=azimuth, elevation=elevation),
    ])
    xmin, xmax = float(pts[:, 0].min()), float(pts[:, 0].max())
    ymin, ymax = float(pts[:, 1].min()), float(pts[:, 1].max())
    dx, dy = max(1e-6, xmax - xmin), max(1e-6, ymax - ymin)
    pr = (right_label_frac if include_slab_labels else pad_x_frac) * dx
    return (xmin - pad_x_frac * dx, xmax + pr), (ymin - pad_y_frac * dy, ymax + pad_y_frac * dy)


def compute_tight_projected_limits(
    datas: Sequence[Mapping[str, Any]],
    delta_vis: float,
    *,
    azimuth: float = 45.0,
    elevation: float = 35.0,
    z_slice: tuple[int, int] | None = None,
    pad_frac: float = 0.015,
    right_label_frac: float = 0.088,
) -> tuple[tuple[float, float], tuple[float, float]]:
    pts_p = []
    for d in datas:
        lvs = extract_layers(d)
        hs = get_layer_heights(d, lvs)
        _, _, rings = extract_layer_clean_rings(d, lvs)
        for _, lv, _, pts in rings:
            if z_slice is None or (z_slice[0] <= lv <= z_slice[1]):
                h = float(hs[lv]) if lv < len(hs) else float(lv)
                pts_p.append(project_unit_pts(pts, h, delta_vis, azimuth=azimuth, elevation=elevation))
    if not pts_p:
        return compute_tight_25d_limits(datas, delta_vis, azimuth=azimuth, elevation=elevation, z_slice=z_slice)
    arr = np.vstack(pts_p)
    xmin, xmax = float(arr[:, 0].min()), float(arr[:, 0].max())
    ymin, ymax = float(arr[:, 1].min()), float(arr[:, 1].max())
    dx, dy = max(1e-6, xmax - xmin), max(1e-6, ymax - ymin)
    return (xmin - pad_frac * dx, xmax + right_label_frac * dx), (ymin - pad_frac * dy, ymax + pad_frac * dy)


def measure_dead_whitespace(
    data: Mapping[str, Any],
    delta_vis: float,
    xlim: tuple[float, float],
    ylim: tuple[float, float],
    *,
    azimuth: float = 45.0,
    elevation: float = 35.0,
    z_slice: tuple[int, int] | None = None,
) -> float:
    lvs = extract_layers(data)
    hs = get_layer_heights(data, lvs)
    _, _, rings = extract_layer_clean_rings(data, lvs)
    pts_p = [
        project_unit_pts(pts, float(hs[lv]) if lv < len(hs) else float(lv), delta_vis, azimuth=azimuth, elevation=elevation)
        for _, lv, _, pts in rings
        if z_slice is None or (z_slice[0] <= lv <= z_slice[1])
    ]
    if not pts_p:
        return 1.0
    arr = np.vstack(pts_p)
    x0, x1 = max(xlim[0], float(arr[:, 0].min())), min(xlim[1], float(arr[:, 0].max()))
    y0, y1 = max(ylim[0], float(arr[:, 1].min())), min(ylim[1], float(arr[:, 1].max()))
    bbox_area = max(0.0, x1 - x0) * max(0.0, y1 - y0)
    panel_area = max(1e-12, (xlim[1] - xlim[0]) * (ylim[1] - ylim[0]))
    return float(max(0.0, 1.0 - bbox_area / panel_area))


# ---------------------------------------------------------------------------
# Automatic Hero Bundle & Optimal Camera Fallback (if hero_bundles.json lacks entry)
# ---------------------------------------------------------------------------
def auto_select_hero_oblique_vertices(
    data: Mapping[str, Any],
    delta_vis: float,
    *,
    top_k: int = 8,
    min_alpha_deg: float = 12.0,
    z_slice: tuple[int, int] | None = None,
) -> list[str]:
    """Select top-k coherent high-displacement oblique hub chains for Focus+Context."""
    lvs = extract_layers(data)
    hs = get_layer_heights(data, lvs)
    k_count = len(hs)
    base_xy, layer_coords, rings = extract_layer_clean_rings(data, lvs)
    layer_sets: dict[str, set[int]] = {}
    for _, lv, ids, _ in rings:
        if z_slice is None or (z_slice[0] <= lv <= z_slice[1]):
            for nid in ids:
                layer_sets.setdefault(nid, set()).add(lv)

    cands: list[tuple[float, str, np.ndarray]] = []
    for nid, lset in layer_sets.items():
        sl = sorted(lv for lv in lset if 0 <= lv < k_count)
        if len(sl) < 2:
            continue
        pts = [node_xy_at_layer(base_xy, layer_coords, nid, lv) for lv in sl]
        max_alpha = 0.0
        tot_disp = 0.0
        vec_sum = np.zeros(2, dtype=np.float64)
        for i in range(len(sl) - 1):
            pa, pb = pts[i], pts[i + 1]
            dz = float(hs[sl[i + 1]] - hs[sl[i]]) * float(delta_vis)
            dx, dy = pb[0] - pa[0], pb[1] - pa[1]
            dxy = math.hypot(dx, dy)
            ang = math.degrees(math.atan2(dxy, max(1e-12, dz)))
            max_alpha = max(max_alpha, ang)
            tot_disp += dxy
            vec_sum += np.array([dx, dy])
        if max_alpha < min_alpha_deg or tot_disp <= 1e-4:
            continue
        dir_n = np.linalg.norm(vec_sum)
        if dir_n <= 1e-6:
            continue
        # Coherence: straight oblique ribbons score higher than zigzag chains
        straightness = dir_n / max(1e-6, tot_disp)
        score = tot_disp * (0.45 + 0.55 * straightness) * (1.0 + 0.15 * min(len(sl), 8))
        cands.append((score, nid, vec_sum / dir_n))

    cands.sort(key=lambda t: t[0], reverse=True)
    if not cands:
        return []
    # Greedily favor parallel coherence around the top seed vector
    seed_dir = cands[0][2]
    rescored = []
    for sc, nid, uvec in cands[: max(60, top_k * 8)]:
        align = abs(float(np.dot(uvec, seed_dir)))
        rescored.append((sc * (0.55 + 0.45 * align), nid))
    rescored.sort(key=lambda t: t[0], reverse=True)
    return [nid for _, nid in rescored[:top_k]]


def find_optimal_azimuth(
    data: Mapping[str, Any],
    delta_vis: float,
    hero_vertices: Sequence[str],
    *,
    elevation: float = 28.0,
) -> float:
    """Search azimuth in [0, 355] maximizing horizontal projected spread of hero oblique segments."""
    if not hero_vertices:
        return 45.0
    lvs = extract_layers(data)
    hs = get_layer_heights(data, lvs)
    base_xy, layer_coords, rings = extract_layer_clean_rings(data, lvs)
    hset = set(hero_vertices)
    layer_sets: dict[str, set[int]] = {}
    for _, lv, ids, _ in rings:
        for nid in ids:
            if nid in hset:
                layer_sets.setdefault(nid, set()).add(lv)

    vecs = []
    for nid, lset in layer_sets.items():
        sl = sorted(lv for lv in lset if 0 <= lv < len(hs))
        for i in range(len(sl) - 1):
            pa = node_xy_at_layer(base_xy, layer_coords, nid, sl[i])
            pb = node_xy_at_layer(base_xy, layer_coords, nid, sl[i + 1])
            dx, dy = pb[0] - pa[0], pb[1] - pa[1]
            if math.hypot(dx, dy) > 1e-4:
                vecs.append((dx, dy))
    if not vecs:
        return 45.0

    best_az, best_val = 45.0, -1.0
    for az in range(0, 360, 5):
        a, b, _, _, _ = projection_matrix(float(az), elevation, delta_vis)
        spread = sum(abs(a * dx + b * dy) for dx, dy in vecs)
        if spread > best_val:
            best_val = spread
            best_az = float(az)
    return best_az


def _lerp_rgb(c0: str, c1: str, t: float) -> tuple[float, float, float]:
    t = max(0.0, min(1.0, float(t)))
    r0, g0, b0, _ = to_rgba(c0)
    r1, g1, b1, _ = to_rgba(c1)
    return (r0 + (r1 - r0) * t, g0 + (g1 - g0) * t, b0 + (b1 - b0) * t)


def _blend_toward_white(rgb: Sequence[float], amount: float) -> tuple[float, float, float]:
    a = max(0.0, min(1.0, float(amount)))
    return (rgb[0] + (1.0 - rgb[0]) * a, rgb[1] + (1.0 - rgb[1]) * a, rgb[2] + (1.0 - rgb[2]) * a)


def _face_style_studio(
    layer_val: int,
    k_count: int,
    *,
    style_mode: str,
    z_slice: tuple[int, int] | None,
    dense: bool,
    depth_norm: float,
) -> tuple[tuple[float, float, float, float], tuple[float, float, float, float], float]:
    t_abs = (float(layer_val) / float(max(1, k_count - 1))) if k_count > 1 else 0.5
    rgb = POLY_LAYER_CMAP(t_abs)[:3]

    if style_mode == "paper_ghost":
        # Ultra-clean whisper silhouettes so matched hub ribbons dominate completely
        fade = 0.40 + 0.16 * depth_norm  # gentle lift toward white
        fc_rgb = _blend_toward_white(rgb, fade)
        ec_rgb = _blend_toward_white(rgb, 0.25)
        return (*fc_rgb, 0.085), (*ec_rgb, 0.22), 0.26

    if style_mode == "legacy_rev6":
        if z_slice is not None and z_slice[1] > z_slice[0]:
            tl = float(np.clip((layer_val - z_slice[0]) / float(z_slice[1] - z_slice[0]), 0.0, 1.0))
            fa, ea, lw, dark = 0.24 + 0.14 * tl, 0.62 + 0.26 * tl, 0.42 + 0.22 * tl, 0.68 - 0.10 * tl
        elif dense:
            fa, ea, lw, dark = 0.22 + 0.08 * t_abs, 0.46 + 0.22 * t_abs, 0.35 + 0.14 * t_abs, 0.68 - 0.08 * t_abs
        else:
            fa, ea, lw, dark = 0.24 + 0.12 * t_abs, 0.56 + 0.24 * t_abs, 0.40 + 0.22 * t_abs, 0.70 - 0.12 * t_abs
        return (*rgb, fa), (rgb[0] * dark, rgb[1] * dark, rgb[2] * dark, ea), lw

    # "focus_context" or "studio_glass": crisp luminous fills, ZERO muddy dark edge soup!
    # depth_norm: 0=back (slightly lifted/airier), 1=front (crisper)
    if z_slice is not None and z_slice[1] > z_slice[0]:
        tl = float(np.clip((layer_val - z_slice[0]) / float(z_slice[1] - z_slice[0]), 0.0, 1.0))
        fill_lift = 0.10 if style_mode == "studio_glass" else 0.03
        back_fade = 0.18 if style_mode == "studio_glass" else 0.07
        fc_rgb = _blend_toward_white(rgb, fill_lift + back_fade * (1.0 - depth_norm))
        fa = (0.18 + 0.13 * tl + 0.04 * depth_norm) if style_mode == "studio_glass" else (0.20 + 0.14 * tl)
        ea = (0.40 + 0.24 * tl + 0.10 * depth_norm) if style_mode == "studio_glass" else (0.46 + 0.26 * tl)
        lw = 0.36 + 0.20 * tl
        dark = 0.72 - 0.10 * tl
    elif dense:
        back_fade = 0.28 if style_mode == "studio_glass" else 0.10
        base_lift = 0.14 if style_mode == "studio_glass" else 0.08
        fc_rgb = _blend_toward_white(rgb, base_lift + back_fade * (1.0 - depth_norm))
        fa = 0.15 + 0.07 * t_abs + (0.09 if style_mode == "studio_glass" else 0.03) * depth_norm
        ea = 0.20 + 0.15 * t_abs + (0.18 if style_mode == "studio_glass" else 0.06) * depth_norm
        lw = 0.22 + (0.18 if style_mode == "studio_glass" else 0.12) * depth_norm
        dark = 0.74 - 0.10 * depth_norm
    else:
        back_fade = 0.24 if style_mode == "studio_glass" else 0.08
        base_lift = 0.09 if style_mode == "studio_glass" else 0.04
        fc_rgb = _blend_toward_white(rgb, base_lift + back_fade * (1.0 - depth_norm))
        fa = 0.17 + 0.10 * t_abs + (0.08 if style_mode == "studio_glass" else 0.03) * depth_norm
        ea = 0.28 + 0.18 * t_abs + (0.18 if style_mode == "studio_glass" else 0.06) * depth_norm
        lw = 0.28 + (0.20 if style_mode == "studio_glass" else 0.14) * depth_norm
        dark = 0.74 - 0.12 * depth_norm
    return (*fc_rgb, float(np.clip(fa, 0.12, 0.36))), (rgb[0] * dark, rgb[1] * dark, rgb[2] * dark, float(np.clip(ea, 0.18, 0.80))), float(np.clip(lw, 0.20, 0.58))


def _choose_slab_layers(k_count: int, z_slice: tuple[int, int] | None, *, max_slabs: int = 6) -> list[int]:
    if k_count <= 0:
        return []
    if z_slice is not None:
        return list(range(max(0, z_slice[0]), min(k_count, z_slice[1] + 1)))
    if k_count <= 8:
        out = [0, k_count - 1] if k_count <= 5 else [0, k_count // 2, k_count - 1]
    elif k_count <= 14:
        out = [0, k_count // 2, k_count - 1]
    else:
        step = max(5, int(math.ceil((k_count - 1) / float(max_slabs - 1))))
        out = list(range(0, k_count, step))
    if (k_count - 1) not in out:
        out.append(k_count - 1)
    return sorted(set(out))


# ---------------------------------------------------------------------------
# Main Studio 2.5D Renderer
# ---------------------------------------------------------------------------
def render_studio_panel(
    ax: plt.Axes,
    data: Mapping[str, Any],
    *,
    delta_vis: float,
    azimuth: float = 45.0,
    elevation: float = 35.0,
    style_mode: str = "studio_glass",  # "legacy_rev6" | "focus_context" | "studio_glass" | "paper_ghost"
    z_slice: tuple[int, int] | None = None,
    xy_bbox: tuple[float, float, float, float] | None = None,
    fixed_xlim: tuple[float, float] | None = None,
    fixed_ylim: tuple[float, float] | None = None,
    hero_vertices: Sequence[str] | None = None,
    hero_color_map: Mapping[str, str] | None = None,
    hero_lw: float = 1.32,
    hero_halo_pad: float = 0.82,
    hero_contact_size: float = 3.8,
    pierce_ring_size: float = 56.0,
    ctx_obq_alpha: float | None = None,
    ctx_obq_lw: float | None = None,
    ctx_vert_alpha: float | None = None,
    trace_vertex: str | None = None,
    trace_color: str = COL_TRACE_AMBER,
    pierce_sites: Sequence[Mapping[str, Any]] | None = None,  # [{"layer": int, "node_id": str, "edge_idx": int}]
    highlight_edge_indices: set[int] | None = None,
    highlight_box_xy: tuple[float, float, float, float] | None = None,
    highlight_box_height: float | None = None,
    highlight_box_z_range: tuple[int, int] | None = None,
    highlight_box_color: str = COL_STAGE2,
    highlight_box_lw: float = 1.2,
    highlight_box_halo: bool = True,
    bg_face_alpha_scale: float = 1.0,
    show_slabs: bool = True,
    show_slab_labels: bool = True,
    emphasize_true_vertices: bool = False,
    inset_scale_bar_len: float | None = None,
    scale_bar_corner: str = "left",
    clip_to_unit_box: bool = False,
    alpha_ref_deg: float = 35.0,
    badge_text: str = "",
    badge_color: str = COL_UNCONSTR,
    badge_pos: tuple[float, float] = (0.03, 0.04),
    title: str = "",
    title_color: str = INK,
    callout_text: str = "",
    callout_pos: tuple[float, float] = (0.03, 0.96),
    callout_ha: str = "left",
    callout_va: str = "top",
    spine_color: str | None = None,
    spine_lw: float = 0.55,
    show_drop_shadow: bool = True,
) -> dict[str, Any]:
    """Render one studio-grade 2.5D panel with Subtraction Aesthetics & Focus+Context."""
    layers = extract_layers(data)
    heights = get_layer_heights(data, layers)
    k_count = max(1, len(heights))
    base_xy, layer_coords, rings = extract_layer_clean_rings(data, layers)

    slab_x0, slab_x1, slab_y0, slab_y1 = xy_bbox if xy_bbox is not None else (0.0, 1.0, 0.0, 1.0)
    rect_u = np.array([[slab_x0, slab_y0], [slab_x1, slab_y0], [slab_x1, slab_y1], [slab_x0, slab_y1]], dtype=np.float64)
    lo_lv = int(z_slice[0]) if z_slice is not None else 0
    hi_lv = min(k_count - 1, int(z_slice[1])) if z_slice is not None else (k_count - 1)
    h_base = float(heights[lo_lv]) if len(heights) > lo_lv else 0.0
    h_top = float(heights[hi_lv]) if len(heights) > hi_lv else 0.0

    # 1. Soft studio drop shadow beneath base slab
    base_proj = project_unit_pts(rect_u, h_base, delta_vis, azimuth=azimuth, elevation=elevation)
    if show_drop_shadow and style_mode in ("studio_glass", "paper_ghost"):
        span_est = max(1e-6, float(base_proj[:, 1].max() - base_proj[:, 1].min()))
        sh_levels = ((0.046, 0.055), (0.025, 0.085), (0.011, 0.115)) if style_mode == "studio_glass" else ((0.036, 0.035), (0.020, 0.055), (0.009, 0.075))
        for si, (dy_sh, a_sh) in enumerate(sh_levels):
            sh = base_proj.copy()
            sh[:, 1] -= dy_sh * span_est
            ax.add_patch(MplPolygon(sh, closed=True, facecolor=SHADOW_SLATE, edgecolor="none", alpha=a_sh, zorder=0.5 + si * 0.05))

    # 2. Base frosted glass slab + minimal crisp grid
    ax.add_patch(
        MplPolygon(
            base_proj, closed=True,
            facecolor="#f9fbfd" if style_mode == "paper_ghost" else (SLAB_FILL if style_mode != "legacy_rev6" else "#f8fafc"),
            edgecolor="#dce3ec" if style_mode == "paper_ghost" else SLAB_EDGE,
            linewidth=0.50 if style_mode != "studio_glass" else 0.65,
            zorder=1.0,
        )
    )
    if style_mode != "paper_ghost":
        grid_segs = []
        for t in (0.25, 0.50, 0.75):
            gx = slab_x0 + t * (slab_x1 - slab_x0)
            gy = slab_y0 + t * (slab_y1 - slab_y0)
            grid_segs.append(project_unit_pts(np.array([[gx, slab_y0], [gx, slab_y1]]), h_base, delta_vis, azimuth=azimuth, elevation=elevation))
            grid_segs.append(project_unit_pts(np.array([[slab_x0, gy], [slab_x1, gy]]), h_base, delta_vis, azimuth=azimuth, elevation=elevation))
        ax.add_collection(LineCollection(grid_segs, colors=GRID_LIGHT, linewidths=0.28, zorder=1.05))

    if hi_lv > lo_lv:
        top_proj = project_unit_pts(rect_u, h_top, delta_vis, azimuth=azimuth, elevation=elevation)
        back_idx = int(np.argmin(base_proj[:, 1]))
        side_idxs = sorted(range(4), key=lambda i: base_proj[i, 0])
        guide_set = {back_idx, side_idxs[0], side_idxs[-1]}
        for ci in guide_set:
            ax.plot([base_proj[ci, 0], top_proj[ci, 0]], [base_proj[ci, 1], top_proj[ci, 1]], color=GRID_MID if style_mode == "studio_glass" else GRID_LIGHT, lw=0.36, ls=":" if style_mode != "studio_glass" else "-", alpha=0.45, zorder=1.1)

    slab_layers = _choose_slab_layers(k_count, z_slice) if show_slabs else []
    z_span = 2.4 / max(1, k_count)

    # 3. Collect faces inside xy_bbox & compute depth normalization
    face_records = []
    for e_idx, lv, _, pts in rings:
        if xy_bbox is not None and (
            pts[:, 0].max() < slab_x0 or pts[:, 0].min() > slab_x1 or pts[:, 1].max() < slab_y0 or pts[:, 1].min() > slab_y1
        ):
            continue
        pts_draw = np.column_stack([np.clip(pts[:, 0], 0.0, 1.0), np.clip(pts[:, 1], 0.0, 1.0)]) if clip_to_unit_box else pts
        h_val = float(heights[lv]) if lv < len(heights) else float(lv)
        fpts = fillet_polygon_ring(pts_draw, frac=0.0 if emphasize_true_vertices else DEFAULT_FILLET_FRAC)
        proj = project_unit_pts(fpts, h_val, delta_vis, azimuth=azimuth, elevation=elevation)
        raw_proj = project_unit_pts(pts_draw, h_val, delta_vis, azimuth=azimuth, elevation=elevation)
        base_cent_y = float(project_unit_pts(pts_draw.mean(axis=0, keepdims=True), 0.0, delta_vis, azimuth=azimuth, elevation=elevation)[0, 1])
        face_records.append((e_idx, lv, proj, raw_proj, base_cent_y))

    if face_records:
        b_ys = [r[4] for r in face_records]
        by_min, by_max = min(b_ys), max(b_ys)
        by_span = max(1e-6, by_max - by_min)
    else:
        by_min, by_span = 0.0, 1.0

    face_records.sort(key=lambda r: (r[1], -r[4], r[0]))
    dense = len(face_records) > 400 and z_slice is None and not emphasize_true_vertices

    faces_by_layer: dict[int, list[Any]] = {}
    vdots_by_layer: dict[int, list[np.ndarray]] = {}
    hl_edge_set = highlight_edge_indices or set()

    for e_idx, lv, proj, raw_proj, bcy in face_records:
        if z_slice is not None and not (z_slice[0] <= lv <= z_slice[1]):
            continue
        # Smaller base projected Y sits visually closer to the viewer (front=1.0, back=0.0)
        depth_norm = float(np.clip(1.0 - (bcy - by_min) / by_span, 0.0, 1.0))
        fc, ec, lw = _face_style_studio(lv, k_count, style_mode=style_mode, z_slice=z_slice, dense=dense, depth_norm=depth_norm)
        if e_idx in hl_edge_set:
            # Pierced non-member polygon highlighted crisply!
            fc = (0.99, 0.89, 0.89, 0.42)
            ec = (*to_rgba(COL_PIERCE_RED)[:3], 0.92)
            lw = 0.95
        elif emphasize_true_vertices and style_mode != "paper_ghost":
            fc = (fc[0], fc[1], fc[2], min(0.38, fc[3] + 0.08))
            ec = (ec[0], ec[1], ec[2], min(0.92, ec[3] + 0.14))
            lw = max(lw, 0.56)
        if e_idx not in hl_edge_set and bg_face_alpha_scale < 0.999 and style_mode != "paper_ghost":
            fc = (fc[0], fc[1], fc[2], fc[3] * bg_face_alpha_scale)
            ec = (ec[0], ec[1], ec[2], ec[3] * (0.45 + 0.55 * bg_face_alpha_scale))
            lw = lw * (0.68 + 0.32 * bg_face_alpha_scale)
        faces_by_layer.setdefault(lv, []).append((proj, fc, ec, lw))
        if style_mode != "paper_ghost":
            vdots_by_layer.setdefault(lv, []).append(raw_proj)

    # 4. Pillar segmentation with Focus+Context Subtraction!
    hero_set = set(str(x) for x in hero_vertices) if hero_vertices is not None else set()
    if trace_vertex is not None:
        hero_set.add(str(trace_vertex))

    layer_sets: dict[str, set[int]] = {}
    for _, lv, ids, _ in rings:
        for nid in ids:
            if nid in base_xy:
                layer_sets.setdefault(nid, set()).add(lv)

    shared_list = [(nkey, sorted(lv for lv in ls if 0 <= lv < k_count)) for nkey, ls in layer_sets.items() if len(ls) >= 2]
    shared_list = [(nk, ls) for nk, ls in shared_list if len(ls) >= 2 and ls[-1] > ls[0]]
    n_sh = len(shared_list)

    # Subtraction Aesthetics parameter defaults (NO blue sandstorm!)
    if style_mode == "legacy_rev6":
        v_a = 0.22 if n_sh > 500 else (0.25 if n_sh > 160 else 0.28)
        v_lw = 0.36 if n_sh > 500 else 0.42
        o_a = 0.58 if n_sh > 500 else (0.68 if n_sh > 160 else 0.80)
        o_lw = 0.76 if n_sh > 500 else (0.84 if n_sh > 160 else 0.95)
    elif style_mode == "paper_ghost":
        v_a, v_lw, o_a, o_lw = 0.0, 0.0, 0.0, 0.0  # pure matched-bundle signal!
    else:
        v_a = 0.14 if n_sh > 500 else (0.18 if n_sh > 160 else 0.24)
        v_lw = 0.24 if n_sh > 500 else 0.32
        o_a = 0.22 if n_sh > 500 else (0.26 if n_sh > 160 else 0.36)
        o_lw = 0.30 if n_sh > 500 else (0.36 if n_sh > 160 else 0.44)
    if ctx_vert_alpha is not None:
        v_a = float(ctx_vert_alpha)
    if ctx_obq_alpha is not None:
        o_a = float(ctx_obq_alpha)
    if ctx_obq_lw is not None:
        o_lw = float(ctx_obq_lw)

    pm_a, pm_b, pm_d, pm_e, z_step = projection_matrix(azimuth, elevation, delta_vis)

    def _proj(x: float, y: float, h_val: float) -> np.ndarray:
        dx0, dy0 = x - 0.5, y - 0.5
        return np.array([pm_a * dx0 + pm_b * dy0, pm_d * dx0 + pm_e * dy0 + h_val * z_step], dtype=np.float64)

    ctx_v_by_lv: dict[int, list[np.ndarray]] = {}
    ctx_o_by_lv: dict[int, list[tuple[np.ndarray, tuple[float, float, float, float], float]]] = {}
    hero_segs: list[tuple[int, np.ndarray, str, float, bool]] = []  # (lv, seg, hex_col, lw, is_trace)
    hero_contacts: list[tuple[int, np.ndarray, str, bool]] = []      # (lv, pt, hex_col, is_trace)
    ctx_contacts_o: dict[int, list[np.ndarray]] = {}

    for nkey, lvs in shared_list:
        is_trace = trace_vertex is not None and nkey == str(trace_vertex)
        is_hero = is_trace or (nkey in hero_set)
        if style_mode == "paper_ghost" and not is_hero:
            continue
        pts_at_lvs = [node_xy_at_layer(base_xy, layer_coords, nkey, lv) for lv in lvs]

        # Determine bundle color
        if is_trace:
            h_col = trace_color
        elif hero_color_map and nkey in hero_color_map:
            h_col = hero_color_map[nkey]
        else:
            h_col = OBLIQUE_HERO_HIGH

        if is_hero:
            for lv, (px_u, py_u) in zip(lvs, pts_at_lvs):
                if z_slice is None or (z_slice[0] <= lv <= z_slice[1]):
                    hero_contacts.append((lv, _proj(px_u, py_u, float(heights[lv])), h_col, is_trace))

        for i_r in range(len(lvs) - 1):
            k_a, k_b = lvs[i_r], lvs[i_r + 1]
            pa, pb = pts_at_lvs[i_r], pts_at_lvs[i_r + 1]
            h_a, h_b = float(heights[k_a]), float(heights[k_b])
            dz_phys = (h_b - h_a) * float(delta_vis)
            dxy = math.hypot(pb[0] - pa[0], pb[1] - pa[1])
            alpha_deg = math.degrees(math.atan2(dxy, max(1e-12, dz_phys)))
            is_obq = alpha_deg > VERTICAL_ANGLE_THRESH_DEG

            dh = max(1e-12, h_b - h_a)
            for lv in range(k_a, k_b):
                if z_slice is not None and not (z_slice[0] <= lv and (lv + 1) <= z_slice[1]):
                    continue
                h0, h1 = float(heights[lv]), float(heights[lv + 1])
                t0, t1 = (h0 - h_a) / dh, (h1 - h_a) / dh
                q0x, q0y = pa[0] + (pb[0] - pa[0]) * t0, pa[1] + (pb[1] - pa[1]) * t0
                q1x, q1y = pa[0] + (pb[0] - pa[0]) * t1, pa[1] + (pb[1] - pa[1]) * t1
                seg = np.vstack([_proj(q0x, q0y, h0), _proj(q1x, q1y, h1)])
                if is_hero:
                    hero_segs.append((lv, seg, h_col, hero_lw * (1.18 if is_trace else 1.0), is_trace))
                elif is_obq:
                    if style_mode == "legacy_rev6":
                        t_ang = max(0.0, min(1.0, (alpha_deg - 0.5) / max(1.0, alpha_ref_deg - 0.5)))
                        rgba = (*_lerp_rgb(OBLIQUE_HERO_LOW, OBLIQUE_HERO_HIGH, t_ang), o_a)
                    else:
                        t_ang = max(0.0, min(1.0, (alpha_deg - 0.5) / max(1.0, alpha_ref_deg - 0.5)))
                        rgba = (*_lerp_rgb(OBLIQUE_CTX_MUTED, OBLIQUE_HERO_LOW, 0.35 * t_ang), o_a)
                    ctx_o_by_lv.setdefault(lv, []).append((seg, rgba, o_lw))
                    if lv == k_a or lv + 1 == k_b:
                        ctx_contacts_o.setdefault(k_a if lv == k_a else k_b, []).append(_proj(pa[0], pa[1], h_a) if lv == k_a else _proj(pb[0], pb[1], h_b))
                elif v_a > 0.0:
                    ctx_v_by_lv.setdefault(lv, []).append(seg)

    # Vertex micro-dot sizing (retained on dense layers!)
    total_raw_verts = sum(sum(len(arr) for arr in lst) for lst in vdots_by_layer.values())
    if emphasize_true_vertices:
        vdot_s = 4.2 if total_raw_verts <= 70 else (2.0 if total_raw_verts <= 200 else (1.05 if total_raw_verts <= 500 else 0.58))
        vdot_alpha = 0.72 if total_raw_verts <= 200 else 0.48
    elif z_slice is not None:
        vdot_s, vdot_alpha = (1.3 if total_raw_verts <= 450 else 0.65), 0.42
    else:
        vdot_s = 1.2 if len(face_records) <= 200 else (0.72 if len(face_records) <= 450 else 0.44)
        vdot_alpha = 0.44 if len(face_records) <= 200 else 0.30

    active_lo = lo_lv if z_slice is not None else 0
    active_hi = hi_lv if z_slice is not None else (k_count - 1)
    slab_set = set(slab_layers)

    # 5. Depth-interleaved layer rendering
    for lv in range(active_lo, active_hi + 1):
        z_base = 3.0 + lv * z_span
        if lv in slab_set and lv > active_lo:
            sp = project_unit_pts(rect_u, float(heights[lv]), delta_vis, azimuth=azimuth, elevation=elevation)
            is_bnd = z_slice is not None and lv in (active_lo, active_hi)
            if style_mode == "studio_glass":
                ax.add_patch(MplPolygon(sp, closed=True, facecolor="#edf3fa", edgecolor="#94a3b8" if is_bnd else "#b6c4d4", alpha=0.22 if is_bnd else 0.15, linewidth=0.55 if is_bnd else 0.36, linestyle="-" if is_bnd else "--", zorder=z_base - 0.14 * z_span))
                if not is_bnd:
                    # Crisp white rim highlight on frosted glass slab
                    ax.add_patch(MplPolygon(sp, closed=True, facecolor="none", edgecolor=BG_WHITE, alpha=0.45, linewidth=0.80, linestyle="-", zorder=z_base - 0.16 * z_span))
            elif style_mode != "paper_ghost":
                ax.add_patch(MplPolygon(sp, closed=True, facecolor="#f8fafc", edgecolor="#cbd5e1", alpha=0.13, linewidth=0.30, linestyle="--", zorder=z_base - 0.12 * z_span))

        if lv in faces_by_layer:
            lf = faces_by_layer[lv]
            ax.add_collection(PolyCollection([f[0] for f in lf], facecolors=[f[1] for f in lf], edgecolors=[f[2] for f in lf], linewidths=[f[3] for f in lf], antialiaseds=True, zorder=z_base))

        if lv in vdots_by_layer:
            va = np.vstack(vdots_by_layer[lv])
            if len(va) > 0:
                ax.scatter(va[:, 0], va[:, 1], s=vdot_s, c="#334155", alpha=vdot_alpha, edgecolors="none", zorder=z_base + 0.20 * z_span)

        if lv in ctx_v_by_lv:
            ax.add_collection(LineCollection(ctx_v_by_lv[lv], colors=to_rgba(VERTICAL_CTX_SLATE, v_a), linewidths=v_lw, capstyle="round", zorder=z_base + 0.42 * z_span))

        if lv in ctx_o_by_lv:
            items = ctx_o_by_lv[lv]
            if style_mode == "legacy_rev6":
                # Old uniform white halo (strictly kept ONLY for A/B comparison panel a!)
                ax.add_collection(LineCollection([it[0] for it in items], colors=[to_rgba(BG_WHITE, 0.78) for _ in items], linewidths=[it[2] + 0.90 for it in items], capstyle="round", zorder=z_base + 0.56 * z_span))
            # Subtraction modes: NO white halo on background oblique context threads!
            ax.add_collection(LineCollection([it[0] for it in items], colors=[it[1] for it in items], linewidths=[it[2] for it in items], capstyle="round", zorder=z_base + 0.60 * z_span))

        if style_mode == "legacy_rev6" and lv in ctx_contacts_o:
            arr = np.asarray(ctx_contacts_o[lv], dtype=np.float64)
            ax.scatter(arr[:, 0], arr[:, 1], s=1.3, c=OBLIQUE_HERO_HIGH, alpha=0.80, edgecolors="none", zorder=z_base + 0.64 * z_span)

    # 6. Hero oblique bundle & trace chain ON TOP (unmistakable X-ray clarity!)
    if hero_segs:
        for is_tr_pass in (False, True):
            sub = [it for it in hero_segs if it[4] == is_tr_pass]
            if not sub:
                continue
            z_h = 10.6 if is_tr_pass else 9.8
            ax.add_collection(LineCollection([it[1] for it in sub], colors=[to_rgba(BG_WHITE, 0.94) for _ in sub], linewidths=[it[3] + hero_halo_pad * (1.35 if is_tr_pass else 1.0) for it in sub], capstyle="round", zorder=z_h))
            if is_tr_pass:
                ax.add_collection(LineCollection([it[1] for it in sub], colors=[to_rgba(INK, 0.95) for _ in sub], linewidths=[it[3] + 0.65 for it in sub], capstyle="round", zorder=z_h + 0.1))
            ax.add_collection(LineCollection([it[1] for it in sub], colors=[to_rgba(it[2], 0.98) for it in sub], linewidths=[it[3] for it in sub], capstyle="round", zorder=z_h + 0.2))

    if hero_contacts:
        for is_tr_pass in (False, True):
            sub = [it for it in hero_contacts if it[3] == is_tr_pass]
            if not sub:
                continue
            arr = np.asarray([it[1] for it in sub], dtype=np.float64)
            cols = [it[2] for it in sub]
            if is_tr_pass:
                ax.scatter(arr[:, 0], arr[:, 1], s=14.5, c=cols, edgecolors=INK, linewidths=0.68, alpha=1.0, zorder=11.0)
            elif hero_contact_size > 0.0:
                ax.scatter(arr[:, 0], arr[:, 1], s=hero_contact_size, c=cols, edgecolors=BG_WHITE if hero_contact_size >= 4.0 else "none", linewidths=0.26 if hero_contact_size >= 4.0 else 0.0, alpha=0.95, zorder=10.4)

    # 7. Crimson hollow piercing rings (Stage 1 non-member polygon pierce sites!)
    if pierce_sites:
        p_pts = []
        for ps in pierce_sites:
            lv_p = int(ps["layer"])
            if z_slice is not None and not (z_slice[0] <= lv_p <= z_slice[1]):
                continue
            nid_p = str(ps["node_id"])
            if nid_p not in base_xy or lv_p >= len(heights):
                continue
            px_u, py_u = node_xy_at_layer(base_xy, layer_coords, nid_p, lv_p)
            p_pts.append(_proj(px_u, py_u, float(heights[lv_p])))
        if p_pts:
            arr_p = np.asarray(p_pts, dtype=np.float64)
            rw_o = 2.1 if pierce_ring_size >= 35.0 else 1.5
            rw_i = 1.25 if pierce_ring_size >= 35.0 else 0.95
            ax.scatter(arr_p[:, 0], arr_p[:, 1], s=pierce_ring_size, facecolors="none", edgecolors=BG_WHITE, linewidths=rw_o, zorder=11.6)
            ax.scatter(arr_p[:, 0], arr_p[:, 1], s=pierce_ring_size, facecolors="none", edgecolors=COL_PIERCE_RED, linewidths=rw_i, zorder=11.8)

    # 8. Limits & aspect
    if fixed_xlim is not None and fixed_ylim is not None:
        ax.set_xlim(fixed_xlim)
        ax.set_ylim(fixed_ylim)
    else:
        xl, yl = compute_tight_25d_limits([data], delta_vis, azimuth=azimuth, elevation=elevation, xy_bbox=xy_bbox, z_slice=z_slice, include_slab_labels=show_slab_labels)
        ax.set_xlim(xl)
        ax.set_ylim(yl)
    ax.set_aspect("equal", adjustable="box")

    # 9. Slab corner axis labels
    if show_slab_labels and slab_layers:
        rc_u = _rightmost_corner(slab_x0, slab_x1, slab_y0, slab_y1, delta_vis, azimuth, elevation)
        right_corner = project_unit_pts(rc_u.reshape(1, 2), 0.0, delta_vis, azimuth=azimuth, elevation=elevation)[0]
        xlim_cur, ylim_cur = ax.get_xlim(), ax.get_ylim()
        x_span_vis, y_span_vis = max(1e-6, xlim_cur[1] - xlim_cur[0]), max(1e-6, ylim_cur[1] - ylim_cur[0])
        gutter = 0.092 if (z_slice is not None and max(slab_layers) < 10) else 0.118
        rail_x = min(float(right_corner[0]) + 0.012 * x_span_vis, xlim_cur[1] - gutter * x_span_vis)
        if z_slice is None and rail_x < float(right_corner[0]):
            rail_x = float(right_corner[0])
        y_lo = float(right_corner[1]) + float(heights[slab_layers[0]]) * z_step
        y_hi = float(right_corner[1]) + float(heights[slab_layers[-1]]) * z_step
        use_clamp = z_slice is not None and (y_lo < ylim_cur[0] or y_hi > ylim_cur[1])
        if use_clamp:
            y_lo, y_hi = ylim_cur[0] + 0.16 * y_span_vis, ylim_cur[1] - 0.16 * y_span_vis
        ax.plot([rail_x, rail_x], [y_lo, y_hi], color=GRID_MID, lw=0.45, zorder=8.8)
        h_lo_raw, h_hi_raw = float(heights[slab_layers[0]]), float(heights[slab_layers[-1]])
        h_span_raw = max(1e-9, h_hi_raw - h_lo_raw)
        min_dy = 0.095 * y_span_vis
        last_y = -1e18
        endpoints = {slab_layers[0], slab_layers[-1]}
        min_end_gap = 0.20 * y_span_vis if (z_slice is not None and len(slab_layers) >= 2) else 0.78 * min_dy
        for li in slab_layers:
            if li >= len(heights):
                continue
            ly = (y_lo + ((float(heights[li]) - h_lo_raw) / h_span_raw) * (y_hi - y_lo)) if use_clamp else (float(right_corner[1]) + float(heights[li]) * z_step)
            if li not in endpoints and ((ly - last_y) < min_dy or (y_hi - ly) < 0.85 * min_dy):
                continue
            ly_txt = (last_y + min_end_gap) if (li == slab_layers[-1] and li != slab_layers[0] and (ly - last_y) < min_end_gap) else ly
            ax.plot([rail_x - 0.004 * x_span_vis, rail_x + 0.014 * x_span_vis], [ly, ly], color=INK if li in endpoints else TEXT_SUBTLE, lw=0.55 if li in endpoints else 0.40, zorder=9.0)
            ax.text(rail_x + 0.020 * x_span_vis, ly_txt, f"L{li}", fontsize=6.5, color=INK if li in endpoints else TEXT_MUTED, fontweight="bold" if li in endpoints else "normal", va="center", ha="left", bbox=dict(boxstyle="square,pad=0.02", facecolor=BG_WHITE, edgecolor="none", alpha=0.72), zorder=9.5)
            last_y = ly_txt

    # 10. Optional 1:1 world-scale bar
    if inset_scale_bar_len is not None and inset_scale_bar_len > 0.0:
        xlim_cur, ylim_cur = ax.get_xlim(), ax.get_ylim()
        pm_a2, _, pm_d2, _, _ = projection_matrix(azimuth, elevation, delta_vis)
        bar_w = math.hypot(pm_a2, pm_d2) * float(inset_scale_bar_len)
        x_w = xlim_cur[1] - xlim_cur[0]
        if scale_bar_corner == "right":
            bx0 = xlim_cur[1] - 0.06 * x_w - bar_w
        else:
            bx0 = xlim_cur[0] + 0.06 * x_w
        by0 = ylim_cur[0] + 0.08 * (ylim_cur[1] - ylim_cur[0])
        ax.plot([bx0, bx0 + bar_w], [by0, by0], color=BG_WHITE, lw=2.6, alpha=0.90, solid_capstyle="butt", zorder=12.0)
        ax.plot([bx0, bx0 + bar_w], [by0, by0], color=INK, lw=1.15, solid_capstyle="butt", zorder=12.2)
        th = 0.025 * (ylim_cur[1] - ylim_cur[0])
        ax.plot([bx0, bx0], [by0 - th, by0 + th], color=INK, lw=0.85, zorder=12.2)
        ax.plot([bx0 + bar_w, bx0 + bar_w], [by0 - th, by0 + th], color=INK, lw=0.85, zorder=12.2)
        ax.text(bx0 + 0.5 * bar_w, by0 + 1.45 * th, f"Δ={inset_scale_bar_len:.2f}", ha="center", va="bottom", fontsize=6.5, color=INK, bbox=dict(boxstyle="square,pad=0.06", facecolor=BG_WHITE, edgecolor="none", alpha=0.86), zorder=12.4)

    # 11. Optional inset locator box (3D prism when highlight_box_z_range is given!)
    if highlight_box_xy is not None:
        bx0, bx1, by0, by1 = highlight_box_xy
        box_u = np.array([[bx0, by0], [bx1, by0], [bx1, by1], [bx0, by1]], dtype=np.float64)
        if highlight_box_z_range is not None and len(heights) > 0:
            z_lo = max(0, min(len(heights) - 1, int(highlight_box_z_range[0])))
            z_hi = max(z_lo, min(len(heights) - 1, int(highlight_box_z_range[1])))
            b_lo = project_unit_pts(box_u, float(heights[z_lo]), delta_vis, azimuth=azimuth, elevation=elevation)
            b_hi = project_unit_pts(box_u, float(heights[z_hi]), delta_vis, azimuth=azimuth, elevation=elevation)
            if highlight_box_halo:
                ax.add_patch(MplPolygon(b_lo, closed=True, facecolor="none", edgecolor=BG_WHITE, linewidth=highlight_box_lw + 0.9, alpha=0.78, zorder=11.35))
                ax.add_patch(MplPolygon(b_hi, closed=True, facecolor="none", edgecolor=BG_WHITE, linewidth=highlight_box_lw + 0.9, alpha=0.78, zorder=11.35))
            ax.add_patch(MplPolygon(b_lo, closed=True, facecolor=highlight_box_color, edgecolor=highlight_box_color, alpha=0.08, linewidth=highlight_box_lw * 0.85, linestyle="--", zorder=11.40))
            ax.add_patch(MplPolygon(b_hi, closed=True, facecolor="none", edgecolor=highlight_box_color, linewidth=highlight_box_lw, linestyle="--", zorder=11.55))
            for ci in range(4):
                if highlight_box_halo:
                    ax.plot([b_lo[ci, 0], b_hi[ci, 0]], [b_lo[ci, 1], b_hi[ci, 1]], color=BG_WHITE, lw=highlight_box_lw + 0.7, alpha=0.70, zorder=11.42)
                ax.plot([b_lo[ci, 0], b_hi[ci, 0]], [b_lo[ci, 1], b_hi[ci, 1]], color=highlight_box_color, lw=highlight_box_lw * 0.80, ls="--", alpha=0.92, zorder=11.48)
        else:
            mid_h = float(highlight_box_height) if highlight_box_height is not None else 0.5 * (h_base + h_top)
            bp = project_unit_pts(box_u, mid_h, delta_vis, azimuth=azimuth, elevation=elevation)
            if highlight_box_halo:
                ax.add_patch(MplPolygon(bp, closed=True, facecolor="none", edgecolor=BG_WHITE, linewidth=highlight_box_lw + 1.0, alpha=0.82, zorder=11.4))
            ax.add_patch(MplPolygon(bp, closed=True, facecolor="none", edgecolor=highlight_box_color, linewidth=highlight_box_lw, linestyle="--", zorder=11.5))

    if badge_text:
        ax.text(badge_pos[0], badge_pos[1], badge_text, transform=ax.transAxes, ha="left", va="bottom", fontsize=6.5, fontweight="bold", color=badge_color, bbox=dict(boxstyle="square,pad=0.14", facecolor="#fff7ed", edgecolor=badge_color, lw=0.45), zorder=13.0)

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
        ax.set_title(title, fontsize=7.1, fontweight="bold", color=title_color, pad=3.0)
    if callout_text:
        ax.text(callout_pos[0], callout_pos[1], callout_text, transform=ax.transAxes, ha=callout_ha, va=callout_va, fontsize=6.5, color=INK, bbox=dict(boxstyle="square,pad=0.10", facecolor=BG_WHITE, edgecolor="none", alpha=0.82), zorder=12.5)

    return {"n_faces": len(face_records), "n_shared": n_sh, "n_hero": len(hero_set)}


def add_impact_legend(fig: plt.Figure, *, y: float = 0.985, include_pierce: bool = False, include_ctx_obq: bool = True, include_trace: bool = False) -> None:
    handles = [
        Patch(facecolor=POLY_LAYER_CMAP(0.0), edgecolor="#335e52", alpha=0.42, lw=0.45, label="Low"),
        Patch(facecolor=POLY_LAYER_CMAP(0.45), edgecolor="#6d6f45", alpha=0.42, lw=0.45, label="Mid"),
        Patch(facecolor=POLY_LAYER_CMAP(1.0), edgecolor="#844e39", alpha=0.42, lw=0.45, label="High"),
        Line2D([0], [0], color=VERTICAL_CTX_SLATE, lw=0.70, alpha=0.55, label=r"Vertical ($\leq 0.5^\circ$)"),
    ]
    if include_ctx_obq:
        handles.append(Line2D([0], [0], color=OBLIQUE_CTX_MUTED, lw=0.75, alpha=0.70, label="Context oblique"))
    handles.append(Line2D([0], [0], color=OBLIQUE_HERO_HIGH, lw=1.65, label="Hero oblique bundle"))
    if include_trace:
        handles.append(Line2D([0], [0], color=COL_TRACE_AMBER, lw=1.65, marker="o", ms=3.5, mec=INK, mew=0.5, label="Traced hub"))
    if include_pierce:
        handles.append(Line2D([0], [0], color=COL_PIERCE_RED, marker="o", mfc="none", mew=1.2, ls="none", ms=4.8, label="Non-member pierce"))
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, y), ncol=len(handles), frameon=False, fontsize=6.5, handlelength=1.4, handletextpad=0.35, columnspacing=0.85)


def draw_connector_arrow(fig: plt.Figure, x0: float, y0: float, x1: float, y1: float, *, color: str = TEXT_SUBTLE) -> None:
    fig.add_artist(FancyArrowPatch((x0, y0), (x1, y1), transform=fig.transFigure, arrowstyle="-|>,head_length=3.2,head_width=1.8", lw=0.70, color=color, zorder=20))
