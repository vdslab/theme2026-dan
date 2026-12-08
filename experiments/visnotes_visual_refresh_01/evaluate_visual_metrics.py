#!/usr/bin/env python3
"""Quantitative visual & perceptual proxy evaluation for VisNotes visual refresh.

Evaluates Before (`git show HEAD:viewer_visnotes.*`) vs. After (refreshed WP3/WP4
`viewer_visnotes.*`) under identical camera and identical layouts across 4 metric suites:

  1. 4-Direction Projection FP/TP Separation Statistics (elevation 35 deg, azimuths
     45/135/225/315 deg): Baseline (greedy-input) vs. Proposed (proj35_4dir_w10/seed-0),
     plus fixed Z=0.01 vs. adaptive Z-step comparison.
  2. Focus Visibility Ratio (occlusion improvement proxy):
     Focus-Only ground-truth vs. Full Focus+Context identical-camera WebGL renders,
     measuring pixel retention ratio, chromatic visibility, edge sharpness (Sobel),
     and context clutter fraction.
  3. WCAG 2.1 Relative Luminance Contrast Ratio:
     Both palette-level (SC 1.4.11 >= 3:1 / AA >= 4.5:1) and empirical rendered
     Figure-Ground contrast separation ratio on captured PNGs.
  4. CVD (Deuteranopia / Protanopia via Vienot-Brettel 1999) and Grayscale
     minimum pairwise perceptual color difference (CIEDE2000 & CIE76) across the
     Focus 12-color palette (and 7-color core subset vs. legacy HEAD 7-color wraparound).

Outputs:
  - results/experiments/visnotes_visual_refresh_01/visual_metrics.json
  - results/experiments/visnotes_visual_refresh_01/visual_metrics.md
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
from itertools import combinations, groupby
import json
import math
from pathlib import Path
import sys
import tempfile

import numpy as np
from PIL import Image
from shapely import STRtree
from shapely.affinity import affine_transform
from shapely.geometry import Polygon
import shapely

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_visual_refresh_01.build_overall_visual_comparison import (
    BENCH_CASES_DIR,
    DEFAULT_OUT_DIR,
    capture_batch,
)

PROJ_AREA_EPS = 1e-12
AZIMUTHS_4DIR = (45, 135, 225, 315)

HEAD_OKABE_ITO_7 = [
    "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#009ADE", "#6A3D9A",
]

AFTER_OKABE_ITO_12 = [
    "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#6A3D9A",
    "#B2182B", "#1B9E77", "#7570B3", "#A6761D", "#33A02C",
]

BG_LIGHT_HEX = "#f8fafc"
CONTEXT_HEX = "#94a3b8"
PILLAR_HEX = "#be123c"
WHITE_HEX = "#ffffff"


# =============================================================================
# 1. Exact Color Science: sRGB, WCAG 2.1, Vienot/Brettel CVD, CIE Lab, CIEDE2000
# =============================================================================

def hex_to_srgb(hex_color: str) -> np.ndarray:
    h = hex_color.lstrip("#")
    return np.array([int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)], dtype=np.float64) / 255.0


def srgb_to_linear(c: np.ndarray) -> np.ndarray:
    return np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)


def linear_to_srgb(c: np.ndarray) -> np.ndarray:
    c = np.clip(c, 0.0, 1.0)
    return np.where(c <= 0.0031308, 12.92 * c, 1.055 * (c ** (1.0 / 2.4)) - 0.055)


def relative_luminance_srgb(rgb: np.ndarray) -> np.ndarray:
    """WCAG 2.1 relative luminance for sRGB in [0, 1], last axis length 3."""
    lin = srgb_to_linear(rgb)
    return 0.2126 * lin[..., 0] + 0.7152 * lin[..., 1] + 0.0722 * lin[..., 2]


def wcag_contrast_ratio(lum1: float | np.ndarray, lum2: float | np.ndarray) -> float | np.ndarray:
    hi = np.maximum(lum1, lum2)
    lo = np.minimum(lum1, lum2)
    return (hi + 0.05) / (lo + 0.05)


def alpha_composite_srgb(fg_hex: str, bg_hex: str, alpha: float) -> np.ndarray:
    fg = hex_to_srgb(fg_hex)
    bg = hex_to_srgb(bg_hex)
    return alpha * fg + (1.0 - alpha) * bg


# Vienot, Brettel, & Mollon (1999) exact linear-RGB -> LMS -> CVD -> linear-RGB matrices
# Reference: Color Research & Application 24(4):243-252 (1999), Table 1 & sRGB D65 basis.
M_SRGB_TO_LMS = np.array(
    [
        [0.31399022, 0.63951294, 0.04649755],
        [0.15537241, 0.75789446, 0.08670142],
        [0.01775239, 0.10944209, 0.87256922],
    ],
    dtype=np.float64,
)
M_LMS_TO_SRGB = np.linalg.inv(M_SRGB_TO_LMS)

M_LMS_PROTANOPIA = np.array(
    [
        [0.0, 1.05118294, -0.05116099],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ],
    dtype=np.float64,
)

M_LMS_DEUTERANOPIA = np.array(
    [
        [1.0, 0.0, 0.0],
        [0.9513092, 0.0, 0.04866992],
        [0.0, 0.0, 1.0],
    ],
    dtype=np.float64,
)

# Brettel (1997) / Vienot-style tritanopia linear approximation (D65)
M_LMS_TRITANOPIA = np.array(
    [
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [-0.86744736, 1.86727089, 0.0],
    ],
    dtype=np.float64,
)


def simulate_cvd_srgb(rgb: np.ndarray, mode: str) -> np.ndarray:
    """Simulate color vision deficiency or BT.709 grayscale on sRGB color in [0, 1]."""
    if mode == "normal":
        return np.clip(rgb, 0.0, 1.0)
    lin = srgb_to_linear(rgb)
    if mode == "grayscale":
        y = 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2]
        return linear_to_srgb(np.array([y, y, y], dtype=np.float64))
    lms = M_SRGB_TO_LMS @ lin
    if mode == "deuteranopia":
        lms_sim = M_LMS_DEUTERANOPIA @ lms
    elif mode == "protanopia":
        lms_sim = M_LMS_PROTANOPIA @ lms
    elif mode == "tritanopia":
        lms_sim = M_LMS_TRITANOPIA @ lms
    else:
        raise ValueError(f"Unknown vision mode: {mode}")
    lin_sim = M_LMS_TO_SRGB @ lms_sim
    return linear_to_srgb(lin_sim)


def srgb_to_lab(rgb: np.ndarray) -> np.ndarray:
    """Convert sRGB in [0, 1] to CIE L*a*b* (D65)."""
    lin = srgb_to_linear(rgb)
    # sRGB (D65) -> XYZ
    x = 0.4124564 * lin[0] + 0.3575761 * lin[1] + 0.1804375 * lin[2]
    y = 0.2126729 * lin[0] + 0.7151522 * lin[1] + 0.0721750 * lin[2]
    z = 0.0193339 * lin[0] + 0.1191920 * lin[1] + 0.9503041 * lin[2]

    xn, yn, zn = 0.95047, 1.00000, 1.08883
    eps = 216.0 / 24389.0
    kappa = 24389.0 / 27.0

    def f(t: float) -> float:
        return t ** (1.0 / 3.0) if t > eps else (kappa * t + 16.0) / 116.0

    fx, fy, fz = f(x / xn), f(y / yn), f(z / zn)
    L = 116.0 * fy - 16.0
    a = 500.0 * (fx - fy)
    b = 200.0 * (fy - fz)
    return np.array([L, a, b], dtype=np.float64)


def delta_e_76(lab1: np.ndarray, lab2: np.ndarray) -> float:
    return float(np.linalg.norm(lab1 - lab2))


def delta_e_2000(lab1: np.ndarray, lab2: np.ndarray) -> float:
    """Exact CIEDE2000 (Sharma et al. 2005)."""
    L1, a1, b1 = float(lab1[0]), float(lab1[1]), float(lab1[2])
    L2, a2, b2 = float(lab2[0]), float(lab2[1]), float(lab2[2])

    C1 = math.hypot(a1, b1)
    C2 = math.hypot(a2, b2)
    C_bar = 0.5 * (C1 + C2)
    C_bar7 = C_bar ** 7
    G = 0.5 * (1.0 - math.sqrt(C_bar7 / (C_bar7 + 25.0 ** 7)))

    a1p = (1.0 + G) * a1
    a2p = (1.0 + G) * a2
    C1p = math.hypot(a1p, b1)
    C2p = math.hypot(a2p, b2)

    def hp_fn(b: float, ap: float) -> float:
        if b == 0.0 and ap == 0.0:
            return 0.0
        ang = math.degrees(math.atan2(b, ap))
        return ang + 360.0 if ang < 0.0 else ang

    h1p = hp_fn(b1, a1p)
    h2p = hp_fn(b2, a2p)

    dLp = L2 - L1
    dCp = C2p - C1p
    if C1p * C2p == 0.0:
        dhp = 0.0
    else:
        diff = h2p - h1p
        if abs(diff) <= 180.0:
            dhp = diff
        elif diff > 180.0:
            dhp = diff - 360.0
        else:
            dhp = diff + 360.0
    dHp = 2.0 * math.sqrt(C1p * C2p) * math.sin(math.radians(dhp / 2.0))

    L_barp = 0.5 * (L1 + L2)
    C_barp = 0.5 * (C1p + C2p)
    if C1p * C2p == 0.0:
        h_barp = h1p + h2p
    else:
        if abs(h1p - h2p) <= 180.0:
            h_barp = 0.5 * (h1p + h2p)
        elif h1p + h2p < 360.0:
            h_barp = 0.5 * (h1p + h2p + 360.0)
        else:
            h_barp = 0.5 * (h1p + h2p - 360.0)

    T = (
        1.0
        - 0.17 * math.cos(math.radians(h_barp - 30.0))
        + 0.24 * math.cos(math.radians(2.0 * h_barp))
        + 0.32 * math.cos(math.radians(3.0 * h_barp + 6.0))
        - 0.20 * math.cos(math.radians(4.0 * h_barp - 63.0))
    )
    d_theta = 30.0 * math.exp(-(((h_barp - 275.0) / 25.0) ** 2))
    RC = 2.0 * math.sqrt((C_barp ** 7) / (C_barp ** 7 + 25.0 ** 7))
    SL = 1.0 + (0.015 * ((L_barp - 50.0) ** 2)) / math.sqrt(20.0 + ((L_barp - 50.0) ** 2))
    SC = 1.0 + 0.045 * C_barp
    SH = 1.0 + 0.015 * C_barp * T
    RT = -math.sin(math.radians(2.0 * d_theta)) * RC

    termL = dLp / SL
    termC = dCp / SC
    termH = dHp / SH
    return math.sqrt(termL ** 2 + termC ** 2 + termH ** 2 + RT * termC * termH)


def evaluate_palette_cvd_and_wcag() -> dict:
    """Compute WCAG 2.1 contrast and CVD/Grayscale pairwise delta-E statistics."""
    bg_lum = float(relative_luminance_srgb(hex_to_srgb(BG_LIGHT_HEX)))
    white_lum = float(relative_luminance_srgb(hex_to_srgb(WHITE_HEX)))
    ctx_lum = float(relative_luminance_srgb(hex_to_srgb(CONTEXT_HEX)))
    pillar_lum = float(relative_luminance_srgb(hex_to_srgb(PILLAR_HEX)))

    def palette_wcag(colors: list[str], fill_alpha: float) -> dict:
        solid_crs = []
        fill_crs = []
        per_color = []
        for hx in colors:
            l_solid = float(relative_luminance_srgb(hex_to_srgb(hx)))
            l_fill = float(relative_luminance_srgb(alpha_composite_srgb(hx, BG_LIGHT_HEX, fill_alpha)))
            cr_s = float(wcag_contrast_ratio(l_solid, bg_lum))
            cr_f = float(wcag_contrast_ratio(l_fill, bg_lum))
            solid_crs.append(cr_s)
            fill_crs.append(cr_f)
            per_color.append({"hex": hx, "cr_solid_vs_bg": round(cr_s, 3), "cr_fill_vs_bg": round(cr_f, 3)})
        return {
            "count": len(colors),
            "fill_alpha": fill_alpha,
            "solid_min_cr": round(min(solid_crs), 3),
            "solid_median_cr": round(float(np.median(solid_crs)), 3),
            "solid_ge_3_0_count": sum(c >= 3.0 for c in solid_crs),
            "solid_ge_4_5_count": sum(c >= 4.5 for c in solid_crs),
            "fill_min_cr": round(min(fill_crs), 3),
            "fill_median_cr": round(float(np.median(fill_crs)), 3),
            "per_color": per_color,
        }

    def palette_cvd(colors: list[str]) -> dict:
        modes = ("normal", "deuteranopia", "protanopia", "tritanopia", "grayscale")
        out = {}
        for mode in modes:
            labs = [srgb_to_lab(simulate_cvd_srgb(hex_to_srgb(hx), mode)) for hx in colors]
            d00_list = []
            d76_list = []
            min_pair = None
            min_val = float("inf")
            for (i, l1), (j, l2) in combinations(enumerate(labs), 2):
                e00 = delta_e_2000(l1, l2)
                e76 = delta_e_76(l1, l2)
                d00_list.append(e00)
                d76_list.append(e76)
                if e00 < min_val:
                    min_val = e00
                    min_pair = [colors[i], colors[j]]
            out[mode] = {
                "pair_count": len(d00_list),
                "min_delta_e2000": round(min(d00_list), 3),
                "median_delta_e2000": round(float(np.median(d00_list)), 3),
                "mean_delta_e2000": round(float(np.mean(d00_list)), 3),
                "min_delta_e76": round(min(d76_list), 3),
                "closest_pair": min_pair,
            }
        return out

    # Simulate HEAD's 7-color wraparound when rendering 12 incident edges
    head_12_wrapped = [HEAD_OKABE_ITO_7[i % len(HEAD_OKABE_ITO_7)] for i in range(12)]

    return {
        "wcag_palette": {
            "background_hex": BG_LIGHT_HEX,
            "pillar_vs_bg_cr": round(float(wcag_contrast_ratio(pillar_lum, bg_lum)), 3),
            "pillar_vs_white_halo_cr": round(float(wcag_contrast_ratio(pillar_lum, white_lum)), 3),
            "context_solid_vs_bg_cr": round(float(wcag_contrast_ratio(ctx_lum, bg_lum)), 3),
            "context_alpha007_vs_bg_cr": round(
                float(wcag_contrast_ratio(float(relative_luminance_srgb(alpha_composite_srgb(CONTEXT_HEX, BG_LIGHT_HEX, 0.07))), bg_lum)),
                3,
            ),
            "before_head_7_translucent_018": palette_wcag(HEAD_OKABE_ITO_7, fill_alpha=0.18),
            "after_12_translucent_045": palette_wcag(AFTER_OKABE_ITO_12, fill_alpha=0.45),
            "after_12_opaque_095": palette_wcag(AFTER_OKABE_ITO_12, fill_alpha=0.95),
        },
        "cvd_and_grayscale": {
            "before_head_12_edges_wrapped": palette_cvd(head_12_wrapped),
            "before_head_7_colors": palette_cvd(HEAD_OKABE_ITO_7),
            "after_core_7_colors": palette_cvd(AFTER_OKABE_ITO_12[:7]),
            "after_full_12_colors": palette_cvd(AFTER_OKABE_ITO_12),
        },
    }


# =============================================================================
# 2. Exact 4-Direction Projection FP/TP Separation Statistics
# =============================================================================

def adaptive_layer_step(max_height: float) -> float:
    if not math.isfinite(max_height) or max_height <= 0:
        return 0.03
    if max_height <= 15:
        return min(0.055, max(0.024, 0.48 / max_height))
    return min(0.032, max(0.016, 0.75 / max_height))


def compute_4dir_fp_tp(payload: dict, z_step_mode: str = "paper_001", elevation: float = 35.0) -> dict:
    """Exact 4-direction orthographic projection FP/TP separation (az=45,135,225,315)."""
    nodes = payload["nodes"]
    edges = payload["hyperedges"]
    xy = {n["id"]: (float(n["x"]), float(n["y"])) for n in nodes}
    pts = np.asarray(list(xy.values()), dtype=float)
    center = (pts.max(axis=0) + pts.min(axis=0)) / 2.0
    span = float(max(np.ptp(pts, axis=0))) or 1.0
    norm_xy = {nid: ((x - center[0]) / span, (y - center[1]) / span) for nid, (x, y) in xy.items()}

    levels = [int(e["layer"]) for e in edges]
    bottom = min(levels) if levels else 0
    max_h = (max(levels) - bottom) if levels else 0

    if z_step_mode == "paper_001":
        z_step_world = 0.01
    elif z_step_mode == "adaptive":
        z_step_world = adaptive_layer_step(max_h)
    else:
        raise ValueError(f"Unknown z_step_mode: {z_step_mode}")

    faces: list[tuple[int, Polygon]] = []
    member_sets: list[set] = []
    for idx, edge in enumerate(edges):
        mset = set(edge["nodes"])
        member_sets.append(mset)
        if len(mset) < 3:
            continue
        ring = [pt for pt, _ in groupby(norm_xy[nid] for nid in edge["nodes"])]
        if ring and ring[-1] == ring[0]:
            ring.pop()
        if len(set(ring)) < 3:
            continue
        poly = Polygon(ring)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly is not None and not poly.is_empty and poly.area > 0.0:
            faces.append((idx, poly))

    n_faces = len(faces)
    if n_faces < 2:
        return {"z_step_world": z_step_world, "faces_measured": n_faces, "mean_fp": 0.0, "max_fp": 0, "mean_tp": 0.0}

    a_idx, b_idx = np.triu_indices(n_faces, k=1)
    truth = np.array(
        [bool(member_sets[faces[i][0]] & member_sets[faces[j][0]]) for i, j in zip(a_idx, b_idx)],
        dtype=bool,
    )

    pitch = math.radians(elevation)
    z_step_proj = math.cos(pitch) * z_step_world
    per_dir = {}
    fps, tps = [], []
    for az in AZIMUTHS_4DIR:
        yaw = math.radians(float(az))
        a = -math.sin(yaw)
        b = math.cos(yaw)
        d = -math.cos(yaw) * math.sin(pitch)
        e = -math.sin(yaw) * math.sin(pitch)
        projected = [
            affine_transform(poly, [a, b, d, e, 0.0, (levels[idx] - bottom) * z_step_proj])
            for idx, poly in faces
        ]
        shapes = np.asarray(projected, dtype=object)
        overlap = np.zeros((n_faces, n_faces), dtype=bool)
        left, right = STRtree(shapes).query(shapes, predicate="intersects")
        keep = left < right
        left, right = left[keep], right[keep]
        if len(left):
            inter = shapely.intersection(shapes[left], shapes[right])
            overlap[left, right] = shapely.area(inter) > PROJ_AREA_EPS
        hit = overlap[a_idx, b_idx]
        tp = int(np.count_nonzero(hit & truth))
        fp = int(np.count_nonzero(hit & ~truth))
        per_dir[f"az{az}"] = {"fp": fp, "tp": tp, "total": tp + fp}
        fps.append(fp)
        tps.append(tp)

    return {
        "z_step_mode": z_step_mode,
        "z_step_world": round(z_step_world, 5),
        "faces_measured": n_faces,
        "mean_fp": round(float(np.mean(fps)), 2),
        "max_fp": int(np.max(fps)),
        "min_fp": int(np.min(fps)),
        "std_fp": round(float(np.std(fps, ddof=0)), 2),
        "mean_tp": round(float(np.mean(tps)), 2),
        "per_direction": per_dir,
    }


def evaluate_4dir_datasets(datasets: tuple[str, ...]) -> list[dict]:
    out = []
    for ds in datasets:
        base_p = BENCH_CASES_DIR / ds / "greedy-input" / "deterministic" / "layout.json"
        prop_p = BENCH_CASES_DIR / ds / "proj35_4dir_w10" / "seed-0" / "layout.json"
        base_d = json.loads(base_p.read_text(encoding="utf-8-sig"))
        prop_d = json.loads(prop_p.read_text(encoding="utf-8-sig"))

        b_001 = compute_4dir_fp_tp(base_d, "paper_001")
        p_001 = compute_4dir_fp_tp(prop_d, "paper_001")
        p_adp = compute_4dir_fp_tp(prop_d, "adaptive")

        mean_fp_red = (
            round((b_001["mean_fp"] - p_001["mean_fp"]) / b_001["mean_fp"] * 100.0, 2)
            if b_001["mean_fp"] > 0 else 0.0
        )
        max_fp_red = (
            round((b_001["max_fp"] - p_001["max_fp"]) / b_001["max_fp"] * 100.0, 2)
            if b_001["max_fp"] > 0 else 0.0
        )
        adp_vs_001_fp_delta = (
            round((p_adp["mean_fp"] - p_001["mean_fp"]) / p_001["mean_fp"] * 100.0, 2)
            if p_001["mean_fp"] > 0 else 0.0
        )

        out.append(
            {
                "dataset": ds,
                "baseline_z001": b_001,
                "proposed_z001": p_001,
                "proposed_adaptive_z": p_adp,
                "solver_mean_fp_reduction_pct": mean_fp_red,
                "solver_max_fp_reduction_pct": max_fp_red,
                "adaptive_z_vs_z001_mean_fp_delta_pct": adp_vs_001_fp_delta,
            }
        )
    return out


# =============================================================================
# 3. Empirical Image Metrics: Focus Visibility Ratio & Rendered WCAG Contrast
# =============================================================================

def make_focus_only_layout(payload: dict, hub_id: int) -> dict:
    """Keep all nodes (preserving XY bbox) + incident focus edges + far corner Z-range sentinels.

    The far-corner 1-node sentinels sit outside the 1-hop focuszoom camera frustum while keeping
    global `bounds.height` and `adaptiveLayerStep(bounds.height)` 100% identical to the full layout.
    """
    nodes = payload["nodes"]
    edges = payload["hyperedges"]
    hub = next(n for n in nodes if n["id"] == hub_id)
    hx, hy = float(hub["x"]), float(hub["y"])

    # Pick vertex farthest from hub so any Z-sentinel is completely outside the 1-hop frustum
    far_node = max(nodes, key=lambda n: (float(n["x"]) - hx) ** 2 + (float(n["y"]) - hy) ** 2)

    all_layers = [int(e["layer"]) for e in edges]
    g_min, g_max = min(all_layers), max(all_layers)

    focus_edges = [e for e in edges if hub_id in e["nodes"]]
    f_layers = [int(e["layer"]) for e in focus_edges]
    f_min, f_max = min(f_layers), max(f_layers)

    kept = list(focus_edges)
    if f_min > g_min:
        kept.append({"id": "__sentinel_min__", "label": "S_min", "nodes": [far_node["id"]], "layer": g_min})
    if f_max < g_max:
        kept.append({"id": "__sentinel_max__", "label": "S_max", "nodes": [far_node["id"]], "layer": g_max})

    return {"nodes": nodes, "hyperedges": kept}


def analyze_visibility_and_contrast(focus_only_png: Path, full_png: Path) -> dict:
    """Compute Focus Visibility Ratio, Sobel edge sharpness, and empirical WCAG Figure-Ground CR."""
    bg_rgb = np.array([248.0, 250.0, 252.0], dtype=np.float64)
    bg_lum = float(relative_luminance_srgb(bg_rgb / 255.0))

    im_fo = np.asarray(Image.open(focus_only_png).convert("RGB"), dtype=np.float64)
    im_fu = np.asarray(Image.open(full_png).convert("RGB"), dtype=np.float64)
    if im_fo.shape != im_fu.shape:
        raise ValueError(f"Image shape mismatch: {im_fo.shape} vs {im_fu.shape}")

    # Pixel masks relative to light background #f8fafc
    diff_fo_bg = np.max(np.abs(im_fo - bg_rgb), axis=-1)
    diff_fu_bg = np.max(np.abs(im_fu - bg_rgb), axis=-1)
    chroma_fo = np.max(im_fo, axis=-1) - np.min(im_fo, axis=-1)
    chroma_fu = np.max(im_fu, axis=-1) - np.min(im_fu, axis=-1)

    # Chromatic focus elements in Focus-Only (excluding neutral pedestal/axis lines)
    focus_chromatic_mask = (diff_fo_bg > 12.0) & (chroma_fo >= 18.0)
    focus_any_mask = diff_fo_bg > 12.0

    # Pixel-wise preservation between Focus-Only and Full Focus+Context
    rgb_shift = np.linalg.norm(im_fu - im_fo, axis=-1)
    # A focus pixel is unoccluded/visible if its color shift under Context is modest OR it keeps vivid Focus chroma
    unoccluded_strict = focus_chromatic_mask & (rgb_shift <= 28.0)
    unoccluded_chromatic = focus_chromatic_mask & ((rgb_shift <= 32.0) | (chroma_fu >= 24.0))

    n_fc = int(np.count_nonzero(focus_chromatic_mask))
    n_fa = int(np.count_nonzero(focus_any_mask))
    vis_strict = float(np.count_nonzero(unoccluded_strict) / n_fc) if n_fc > 0 else 0.0
    vis_chromatic = float(np.count_nonzero(unoccluded_chromatic) / n_fc) if n_fc > 0 else 0.0

    # Context-only pixels in Full render (non-bg pixels outside Focus chromatic mask)
    context_mask = (diff_fu_bg > 8.0) & (~focus_any_mask)
    total_px = im_fu.shape[0] * im_fu.shape[1]

    # Empirical WCAG luminance contrast ratios on Full Focus+Context image
    lum_fu = relative_luminance_srgb(im_fu / 255.0)
    cr_fu = wcag_contrast_ratio(lum_fu, bg_lum)

    focus_crs = cr_fu[focus_chromatic_mask] if n_fc > 0 else np.array([1.0])
    ctx_crs = cr_fu[context_mask] if np.count_nonzero(context_mask) > 0 else np.array([1.0])
    focus_med_cr = float(np.median(focus_crs))
    focus_p90_cr = float(np.percentile(focus_crs, 90))
    ctx_med_cr = float(np.median(ctx_crs))
    fg_sep = focus_med_cr / ctx_med_cr if ctx_med_cr > 0 else 0.0

    # Sobel edge sharpness on Focus chromatic region in Full render
    gray = 0.2126 * im_fu[..., 0] + 0.7152 * im_fu[..., 1] + 0.0722 * im_fu[..., 2]
    gx = (
        -gray[:-2, :-2] + gray[:-2, 2:]
        - 2.0 * gray[1:-1, :-2] + 2.0 * gray[1:-1, 2:]
        - gray[2:, :-2] + gray[2:, 2:]
    ) / 4.0
    gy = (
        -gray[:-2, :-2] - 2.0 * gray[:-2, 1:-1] - gray[:-2, 2:]
        + gray[2:, :-2] + 2.0 * gray[2:, 1:-1] + gray[2:, 2:]
    ) / 4.0
    grad = np.hypot(gx, gy)
    inner_mask = focus_chromatic_mask[1:-1, 1:-1]
    mean_grad = float(np.mean(grad[inner_mask])) if np.any(inner_mask) else 0.0

    return {
        "image_size_px": [int(im_fu.shape[1]), int(im_fu.shape[0])],
        "focus_chromatic_pixels": n_fc,
        "focus_canvas_coverage_pct": round(n_fc / total_px * 100.0, 3),
        "context_clutter_coverage_pct": round(int(np.count_nonzero(context_mask)) / total_px * 100.0, 3),
        "visibility_ratio_strict": round(vis_strict, 4),
        "visibility_ratio_chromatic": round(vis_chromatic, 4),
        "focus_mean_sobel_sharpness": round(mean_grad, 3),
        "empirical_wcag_focus_median_cr": round(focus_med_cr, 3),
        "empirical_wcag_focus_p90_cr": round(focus_p90_cr, 3),
        "empirical_wcag_context_median_cr": round(ctx_med_cr, 3),
        "empirical_figure_ground_cr_ratio": round(fg_sep, 3),
    }


def evaluate_empirical_visibility(cap_dir: Path, include_after: bool = True) -> dict:
    """Run Focus-Only vs Full Focus+Context captures for Before vs After on key hubs."""
    cases = [
        {
            "key": "dblp_tvcg_c2_V68",
            "dataset": "dblp_tvcg_c2_repaired",
            "hub_id": 68,
            "anonymize": False,
        },
        {
            "key": "masuta_c2_V256",
            "dataset": "cleaned_masuta_separated_c2_repaired",
            "hub_id": 256,
            "anonymize": True,
        },
    ]

    eval_dir = cap_dir / "metrics_eval"
    eval_dir.mkdir(parents=True, exist_ok=True)
    results: dict[str, dict] = {}

    with tempfile.TemporaryDirectory(prefix="visnotes_vis_") as td:
        td_path = Path(td)
        shots: list[dict] = []
        pairs: list[tuple[str, str, Path, Path]] = []

        for c in cases:
            full_path = BENCH_CASES_DIR / c["dataset"] / "proj35_4dir_w10" / "seed-0" / "layout.json"
            full_payload = json.loads(full_path.read_text(encoding="utf-8-sig"))
            fo_payload = make_focus_only_layout(full_payload, c["hub_id"])
            fo_path = td_path / f"{c['key']}_focus_only.json"
            fo_path.write_text(json.dumps(fo_payload, ensure_ascii=False), encoding="utf-8")

            variants = [
                ("before_head", "before", {}),
            ]
            if include_after:
                variants.extend(
                    [
                        ("after_default", "after", {"az": "45", "el": "35", "lang": "en"}),
                        ("after_opaque_expand", "after", {"az": "45", "el": "35", "lang": "en", "opaque": "1", "expand": "2.2"}),
                    ]
                )

            for vname, version, extra_params in variants:
                base_params = {
                    "theme": "light",
                    "style": "focus",
                    "vertex": str(c["hub_id"]),
                    "focuszoom": "1",
                    "chromeless": "1",
                    "cues": "1",
                    **extra_params,
                }
                if c["anonymize"]:
                    base_params["anonymize"] = "1"

                out_fo = eval_dir / f"{c['key']}_{vname}_focus_only.png"
                out_fu = eval_dir / f"{c['key']}_{vname}_full.png"
                shots.append(
                    {
                        "id": f"{c['key']}_{vname}_focus_only",
                        "version": version,
                        "layout_a": fo_path,
                        "anonymize_json": c["anonymize"] and version == "before",
                        "params": base_params,
                        "width": 760,
                        "height": 600,
                        "dpr": 2,
                        "out": out_fo,
                    }
                )
                shots.append(
                    {
                        "id": f"{c['key']}_{vname}_full",
                        "version": version,
                        "layout_a": full_path,
                        "anonymize_json": c["anonymize"] and version == "before",
                        "params": base_params,
                        "width": 760,
                        "height": 600,
                        "dpr": 2,
                        "out": out_fu,
                    }
                )
                pairs.append((c["key"], vname, out_fo, out_fu))

        capture_batch(shots)

        for case_key, vname, out_fo, out_fu in pairs:
            results.setdefault(case_key, {})[vname] = analyze_visibility_and_contrast(out_fo, out_fu)

    return results


def render_markdown(payload: dict) -> str:
    lines: list[str] = []
    lines.append("# VisNotes Visual Refresh — Quantitative Visual & Perceptual Proxy Evaluation")
    lines.append("")
    lines.append(f"- Generated (UTC): `{payload['generated_utc']}`")
    lines.append(f"- Mode: `{payload['mode']}`")
    lines.append("")

    # 1. 4-dir FP/TP
    lines.append("## 1. 4-Direction Projection FP/TP Separation (`el = 35°`, `az ∈ {45°, 135°, 225°, 315°}`)")
    lines.append("")
    lines.append("| Dataset | Baseline Mean FP (`z=0.01`) | Proposed Mean FP (`z=0.01`) | Mean FP Δ% | Baseline Max FP | Proposed Max FP | Max FP Δ% | Proposed Mean TP | Adaptive-Z Mean FP (`z_adp`) |")
    lines.append("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for row in payload["projection_4dir_fp_tp"]:
        b = row["baseline_z001"]
        p = row["proposed_z001"]
        a = row["proposed_adaptive_z"]
        lines.append(
            f"| `{row['dataset']}` | {b['mean_fp']:.1f} | {p['mean_fp']:.1f} | -{row['solver_mean_fp_reduction_pct']:.1f}% | "
            f"{b['max_fp']} | {p['max_fp']} | -{row['solver_max_fp_reduction_pct']:.1f}% | "
            f"{p['mean_tp']:.1f} | {a['mean_fp']:.1f} (`z={a['z_step_world']:.4f}`) |"
        )
    lines.append("")

    # 2. Empirical Visibility & Contrast
    lines.append("## 2. Focus Visibility Ratio & Empirical WCAG Figure–Ground Contrast (Identical Camera, 2× DPR)")
    lines.append("")
    lines.append("| Case | Condition | Focus Vis. Ratio (Strict) | Focus Vis. Ratio (Chroma) | Sobel Edge Sharpness | Focus Med. WCAG CR | Focus P90 WCAG CR | Context Med. WCAG CR | Figure–Ground CR Ratio |")
    lines.append("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for case_key, variants in payload["empirical_visibility_and_contrast"].items():
        for vname, m in variants.items():
            lines.append(
                f"| `{case_key}` | `{vname}` | {m['visibility_ratio_strict']:.4f} | {m['visibility_ratio_chromatic']:.4f} | "
                f"{m['focus_mean_sobel_sharpness']:.2f} | {m['empirical_wcag_focus_median_cr']:.2f}:1 | "
                f"{m['empirical_wcag_focus_p90_cr']:.2f}:1 | {m['empirical_wcag_context_median_cr']:.2f}:1 | "
                f"{m['empirical_figure_ground_cr_ratio']:.2f}× |"
            )
    lines.append("")

    # 3. Palette WCAG
    wp = payload["palette_perceptual"]["wcag_palette"]
    lines.append("## 3. WCAG 2.1 Palette Luminance Contrast (vs. `#f8fafc` Canvas)")
    lines.append("")
    lines.append(f"- Crimson Hub Pillar (`#be123c`) vs. Canvas (`#f8fafc`): **{wp['pillar_vs_bg_cr']:.2f}:1** (vs. White Halo `#ffffff`: **{wp['pillar_vs_white_halo_cr']:.2f}:1**, WCAG AA+)")
    lines.append(f"- Context Slate (`#94a3b8`) solid vs. Canvas: **{wp['context_solid_vs_bg_cr']:.2f}:1** (at alpha 0.07: **{wp['context_alpha007_vs_bg_cr']:.2f}:1**, subdued ground)")
    lines.append("")
    lines.append("| Palette Configuration | Colors | Solid Min CR | Solid Med. CR | Solid ≥ 3.0:1 (SC 1.4.11) | Fill Med. CR |")
    lines.append("| --- | ---: | ---: | ---: | ---: | ---: |")
    for label, key in (
        ("Before (`HEAD` 7-color, fill α=0.18)", "before_head_7_translucent_018"),
        ("After (12-color, translucent α=0.45)", "after_12_translucent_045"),
        ("After (12-color, opaque slab α=0.95)", "after_12_opaque_095"),
    ):
        d = wp[key]
        lines.append(
            f"| {label} | {d['count']} | {d['solid_min_cr']:.2f}:1 | {d['solid_median_cr']:.2f}:1 | "
            f"{d['solid_ge_3_0_count']}/{d['count']} | {d['fill_median_cr']:.2f}:1 |"
        )
    lines.append("")

    # 4. CVD & Grayscale
    cvd = payload["palette_perceptual"]["cvd_and_grayscale"]
    lines.append("## 4. CVD (Viénot–Brettel 1999) & Grayscale Minimum Pairwise Color Difference (CIEDE2000)")
    lines.append("")
    lines.append("| Palette | Vision Mode | Min $\\Delta E_{00}$ | Median $\\Delta E_{00}$ | Min $\\Delta E_{76}$ | Closest Pair |")
    lines.append("| --- | --- | ---: | ---: | ---: | --- |")
    for plabel, pkey in (
        ("Before (`HEAD` 7-color wrapped to 12 edges)", "before_head_12_edges_wrapped"),
        ("After Core 7-color (hubs ≤ 7 edges)", "after_core_7_colors"),
        ("After Full 12-color (hubs ≤ 12 edges)", "after_full_12_colors"),
    ):
        for mode in ("normal", "deuteranopia", "protanopia", "tritanopia", "grayscale"):
            s = cvd[pkey][mode]
            pair_str = f"`{s['closest_pair'][0]}` vs `{s['closest_pair'][1]}`"
            lines.append(
                f"| {plabel} | {mode} | **{s['min_delta_e2000']:.2f}** | {s['median_delta_e2000']:.2f} | "
                f"{s['min_delta_e76']:.2f} | {pair_str} |"
            )
    lines.append("")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Evaluate quantitative visual and perceptual proxy metrics.")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--mode", choices=("before", "all"), default="all")
    args = parser.parse_args(argv)

    datasets = (
        "dblp_tvcg_c2_repaired",
        "dblp_tvcg",
        "cleaned_masuta_separated_c2_repaired",
        "organ_gynecologic",
        "organ_urologic",
        "organ_hematolymphoid",
    )

    proj_stats = evaluate_4dir_datasets(datasets)
    palette_stats = evaluate_palette_cvd_and_wcag()
    emp_stats = evaluate_empirical_visibility(args.out_dir / "captures", include_after=(args.mode == "all"))

    payload = {
        "experiment_id": "visnotes_visual_refresh_01",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "mode": args.mode,
        "projection_4dir_fp_tp": proj_stats,
        "empirical_visibility_and_contrast": emp_stats,
        "palette_perceptual": palette_stats,
    }

    args.out_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.out_dir / "visual_metrics.json"
    md_path = args.out_dir / "visual_metrics.md"
    json_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    md_path.write_text(render_markdown(payload), encoding="utf-8")
    print(f"Wrote {json_path} and {md_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
