#!/usr/bin/env python3
"""Phase 1 Unified 2.5D-Aware XY-Z Co-Optimization Prototype (coopt_v2).

Fixes the four structural defects identified in `coopt_25d_prototype.py`:
  1. Removes late-stage polish weight inversion (`w_shape*1.8 / w_same*0.45`).
  2. Replaces rigid `target_radii` circular template inflation with scale-invariant
     `E_shape = w_pr * PR + w_pa * PA + w_conv * convexity` (from `polygon_kernel.cpp`).
  3. Replaces `max_pairs=3000` truncation and post-hoc FI suppression with an
     uncapped spatial-index pre-intrusion barrier `E_{FI+P}` (boosted when `z_f`
     lies within a non-member vertex's Z pillar span).
  4. Adds Z-step warm-start (repairing and annealing from previous cycle's layers
     alongside fresh Z construction) and strict monotonic acceptance including `cycle 0`.

Also adds:
  - `PlacementContext`-style multi-direction log-sum-exp convex-hull separation
    `E_sep` for `0-shared` pairs (all layers) and `same-layer` shared pairs, while
    releasing different-layer shared pairs from XY separation in favor of
    shared-count-weighted centroid cohesion / pillar-length suppression `E_coh`.
  - Smooth 4-direction oblique projection separation `E_{proj,4dir}` (45, 135, 225,
    315 deg at 35 deg elevation) coupled with span-runaway suppression `E_scale`.
  - Per-step strict zero-self-crossing Armijo line search.
"""

from __future__ import annotations

import argparse
from collections import Counter, deque
import copy
from dataclasses import asdict, dataclass
import json
import math
import os
from pathlib import Path
import random
import subprocess
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
from scipy.spatial import cKDTree, procrustes
import shapely
from shapely.geometry import Point, Polygon, box as shapely_box
from shapely.strtree import STRtree

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.free_xy_coopt_01.metrics_and_bounds import (
    _validate_payload_references,
    compute_4dir_fp_tp_for_z_step,
    compute_area_tolerance,
    compute_coord_tolerance,
    compute_xy_scales,
    compute_xy_span_raw,
    detect_pinched_or_degenerate_ring,
    diagnose_oliver_forbidden_structures,
    evaluate_layout_unified,
    exact_or_bounded_clique,
)
from experiments.free_xy_coopt_01.multilevel_init import multilevel_initialize_xy
from experiments.visnotes_metrics import overlap_bounds
from native.coopt_25d import (
    _pack_faces_from_data,
    build_projection_tables_native,
    dsatur_coloring_native,
    extract_overlaps_fast,
    is_native_available as is_coopt_native_available,
    load_coopt_library,
    optimize_xy_coopt_25d,
    point_in_faces_native,
)
from solve_layers import dsatur_coloring
from solve_layers_compact import (
    Config as LayerConfig,
    NativeSearch,
    NativeSearchV2,
    NativeSearchV3,
    Objective as LayerObjective,
    _supports_v2_native,
    _supports_v3_native,
    align_layers_z,
    better as z_better,
    check_layout as z_check_layout,
    compact as z_compact,
    extract_overlaps_strtree,
    finish_stage as z_finish_stage,
    past_deadline as z_past_deadline,
    search_stage as z_search_stage,
    solve as solve_layers,
)
from solve_layers_tree import Problem as ZProblem, prepare_problem, readonly as z_readonly
from solve_polygon_layout import (
    PolygonProblem,
    assert_preserved,
    face_metrics,
    hull_indices,
    measure,
    signed_area,
    starrize,
)

AREA_TOLERANCE = 1e-9
PROJ_ELEVATION_DEG = 35.0
PROJ_Z_STEP_NORM = math.cos(math.radians(PROJ_ELEVATION_DEG)) / 100.0

RAW_DATA_DIR = REPO_ROOT / "experiments" / "visnotes_revision_01" / "data"
OLD_LEVELS_ROOT = REPO_ROOT / "results" / "experiments" / "visnotes_xy_constraint_study_01" / "levels"
DEFAULT_OUTPUT_ROOT = REPO_ROOT / "results" / "experiments" / "free_xy_coopt_01" / "pilot_v2"
DEFAULT_DATASETS = ("marseille_fixed",)

# 8 separating directions covering [0, pi) evenly -> 16 directed half-space gaps.
_LSE_ANGLES = np.linspace(0.0, math.pi, 8, endpoint=False)
_LSE_AXES = np.stack([np.cos(_LSE_ANGLES), np.sin(_LSE_ANGLES)], axis=1)  # (8, 2)

# Precomputed 2x2 affine matrices for 45 deg and 135 deg oblique projections (pitch = 35 deg).
_PITCH_RAD = math.radians(PROJ_ELEVATION_DEG)
_SIN_PITCH = math.sin(_PITCH_RAD)
_PROJ_MAT_45 = np.array(
    [
        [-math.sin(math.radians(45.0)), math.cos(math.radians(45.0))],
        [-math.cos(math.radians(45.0)) * _SIN_PITCH, -math.sin(math.radians(45.0)) * _SIN_PITCH],
    ],
    dtype=float,
)
_PROJ_MAT_135 = np.array(
    [
        [-math.sin(math.radians(135.0)), math.cos(math.radians(135.0))],
        [-math.cos(math.radians(135.0)) * _SIN_PITCH, -math.sin(math.radians(135.0)) * _SIN_PITCH],
    ],
    dtype=float,
)


_RESOLVED_COMPACT_LIBRARY: Path | None = None


def resolve_native_library() -> Path | None:
    """Locate `compact_search.dll/.so` in current worktree or git common repository (cached)."""
    global _RESOLVED_COMPACT_LIBRARY
    if _RESOLVED_COMPACT_LIBRARY is not None and _RESOLVED_COMPACT_LIBRARY.is_file():
        return _RESOLVED_COMPACT_LIBRARY
    for ext in ("dll", "so", "dylib"):
        local_p = REPO_ROOT / "native" / "build" / f"compact_search.{ext}"
        if local_p.is_file():
            _RESOLVED_COMPACT_LIBRARY = local_p
            return local_p
    try:
        out = subprocess.check_output(
            ["git", "rev-parse", "--git-common-dir"],
            cwd=str(REPO_ROOT),
            stderr=subprocess.DEVNULL,
            text=True,
            timeout=3,
        ).strip()
        if out:
            common_git = Path(out)
            if not common_git.is_absolute():
                common_git = (REPO_ROOT / common_git).resolve()
            common_root = common_git.parent
            for ext in ("dll", "so", "dylib"):
                cand = common_root / "native" / "build" / f"compact_search.{ext}"
                if cand.is_file():
                    _RESOLVED_COMPACT_LIBRARY = cand
                    return cand
    except Exception:
        pass
    return None


@dataclass(frozen=True)
class CooptV2Config:
    level_id: str
    mu: float
    free_init: bool = False
    outer_cycles: int = 4
    inner_steps: int = 75
    w_pr: float = 1.6
    w_pa: float = 0.8
    w_conv: float = 3.0
    w_sep: float = 14.0
    w_fi: float = 12.0
    fi_pillar_boost: float = 2.5
    w_coh: float = 0.35
    w_proj: float = 4.5
    w_scale: float = 10.0
    w_edge2: float = 0.30
    sep_margin_frac: float = 0.08
    pen_margin_frac: float = 0.06
    proj_margin_frac: float = 0.03
    lse_tau_frac: float = 0.14
    step_scale: float = 0.28
    max_step_frac: float = 0.035
    max_disp_frac: float | None = None
    refresh_interval: int = 6
    inter_z_budget: float = 1.4
    inter_z_iters: int = 3500
    final_z_budget: float = 10.0
    final_z_iters: int = 20000
    seed: int = 0
    allow_starrize: bool = True
    strict_starrize_improve: bool = True
    backend: str = "auto"
    optimizer_mode: str = "lbfgs"
    disable_large_graph_clamp: bool = False
    z_budget_mode: str = "total"


MODE_PRESETS: dict[str, CooptV2Config] = {
    "mode_a_mu_high": CooptV2Config(
        level_id="mode_a_mu_high",
        mu=16.0,
        free_init=False,
        outer_cycles=4,
        inner_steps=90,
        w_pr=2.2,
        w_pa=0.8,
        w_conv=2.6,
        w_sep=32.0,
        w_fi=14.0,
        w_coh=0.25,
        w_proj=4.5,
        w_scale=2.0,
        sep_margin_frac=0.12,
        lse_tau_frac=0.22,
        step_scale=0.55,
        max_step_frac=0.030,
        max_disp_frac=0.08,
        strict_starrize_improve=True,
    ),
    "mode_a_mu_mid": CooptV2Config(
        level_id="mode_a_mu_mid",
        mu=2.5,
        free_init=False,
        outer_cycles=4,
        inner_steps=110,
        w_pr=2.2,
        w_pa=0.8,
        w_conv=2.8,
        w_sep=40.0,
        w_fi=14.0,
        w_coh=0.35,
        w_proj=5.0,
        w_scale=2.0,
        sep_margin_frac=0.14,
        lse_tau_frac=0.24,
        step_scale=0.65,
        max_step_frac=0.050,
        max_disp_frac=0.22,
        strict_starrize_improve=True,
    ),
    "mode_a_mu_low": CooptV2Config(
        level_id="mode_a_mu_low",
        mu=0.25,
        free_init=False,
        outer_cycles=4,
        inner_steps=120,
        w_pr=2.0,
        w_pa=0.8,
        w_conv=2.8,
        w_sep=48.0,
        w_fi=16.0,
        w_coh=0.40,
        w_proj=5.5,
        w_scale=1.5,
        sep_margin_frac=0.16,
        lse_tau_frac=0.25,
        step_scale=0.70,
        max_step_frac=0.055,
        max_disp_frac=None,
        strict_starrize_improve=False,
    ),
    "mode_b_free_25d": CooptV2Config(
        level_id="mode_b_free_25d",
        mu=0.0,
        free_init=True,
        outer_cycles=4,
        inner_steps=80,
        w_pr=2.8,
        w_pa=1.0,
        w_conv=3.5,
        w_sep=22.0,
        w_fi=15.0,
        w_coh=0.45,
        w_proj=5.5,
        w_scale=6.0,
        sep_margin_frac=0.10,
        lse_tau_frac=0.16,
        step_scale=0.50,
        max_step_frac=0.042,
        max_disp_frac=None,
        strict_starrize_improve=False,
    ),
}

PRESET_ALIASES: dict[str, str] = {
    "L2_coopt_mu_high": "mode_a_mu_high",
    "L2_coopt_mu_mid": "mode_a_mu_mid",
    "L2_coopt_mu_low": "mode_a_mu_low",
    "L3_free_25d": "mode_b_free_25d",
}


def get_preset(level_id: str) -> CooptV2Config:
    resolved = PRESET_ALIASES.get(level_id, level_id)
    if resolved not in MODE_PRESETS:
        raise KeyError(f"Unknown coopt_v2 preset: {level_id!r}")
    base = MODE_PRESETS[resolved]
    if resolved == level_id:
        return base
    return CooptV2Config(**{**asdict(base), "level_id": level_id})


# ---------------------------------------------------------------------------
# Geometry & Strict Zero-Self-Crossing Helpers
# ---------------------------------------------------------------------------

def interior_min_angle_degrees(pts: np.ndarray) -> float:
    ring = pts
    if len(ring) < 3:
        return 0.0
    if signed_area(ring) < 0:
        ring = ring[::-1]
    prev_pts = np.roll(ring, 1, axis=0)
    next_pts = np.roll(ring, -1, axis=0)
    v_prev = prev_pts - ring
    v_next = next_pts - ring
    len_prev = np.linalg.norm(v_prev, axis=1)
    len_next = np.linalg.norm(v_next, axis=1)
    if float(np.min(len_prev)) <= 1e-12 or float(np.min(len_next)) <= 1e-12:
        return 0.0
    ang_next = np.arctan2(v_next[:, 1], v_next[:, 0])
    ang_prev = np.arctan2(v_prev[:, 1], v_prev[:, 0])
    interior = np.mod(ang_prev - ang_next, 2.0 * math.pi)
    interior = np.where(interior <= 1e-12, 2.0 * math.pi, interior)
    return float(np.degrees(np.min(interior)))


def _face_reg_area(pts: np.ndarray) -> tuple[float, float]:
    n = len(pts)
    area = abs(float(signed_area(pts)))
    diffs = pts - np.roll(pts, -1, axis=0)
    perim = float(np.linalg.norm(diffs, axis=1).sum())
    reg = float(perim * perim / max(4.0 * n * math.tan(math.pi / n) * area, 1e-15))
    return reg, area


def simple_ring_non_crossing(points: np.ndarray) -> bool:
    n = len(points)
    if n < 3:
        return True
    if n == 3:
        return abs(float(signed_area(points))) > 1e-15

    pts = points.tolist()
    for i in range(n):
        ax, ay = pts[i]
        bx, by = pts[(i + 1) % n]
        min_ab_x, max_ab_x = (ax, bx) if ax <= bx else (bx, ax)
        min_ab_y, max_ab_y = (ay, by) if ay <= by else (by, ay)
        for j in range(i + 2, n):
            if i == 0 and j == n - 1:
                continue
            cx, cy = pts[j]
            dx, dy = pts[(j + 1) % n]
            if (
                max_ab_x < min(cx, dx)
                or max(cx, dx) < min_ab_x
                or max_ab_y < min(cy, dy)
                or max(cy, dy) < min_ab_y
            ):
                continue
            o1 = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)
            o2 = (bx - ax) * (dy - ay) - (by - ay) * (dx - ax)
            o3 = (dx - cx) * (ay - cy) - (dy - cy) * (ax - cx)
            o4 = (dx - cx) * (by - cy) - (dy - cy) * (bx - cx)
            if o1 * o2 <= 0.0 and o3 * o4 <= 0.0:
                return False
    return True


def _segments_cross(
    ax: float, ay: float, bx: float, by: float,
    cx: float, cy: float, dx: float, dy: float,
) -> bool:
    if (
        max(ax, bx) < min(cx, dx)
        or max(cx, dx) < min(ax, bx)
        or max(ay, by) < min(cy, dy)
        or max(cy, dy) < min(ay, by)
    ):
        return False
    o1 = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)
    o2 = (bx - ax) * (dy - ay) - (by - ay) * (dx - ax)
    o3 = (dx - cx) * (ay - cy) - (dy - cy) * (ax - cx)
    o4 = (dx - cx) * (by - cy) - (dy - cy) * (bx - cx)
    return (o1 * o2 <= 0.0) and (o3 * o4 <= 0.0)


def uncross_ring_2opt(indices: np.ndarray, xy: np.ndarray, max_passes: int = 8) -> np.ndarray:
    ring = list(map(int, indices))
    n = len(ring)
    if n <= 3:
        return np.asarray(ring, dtype=int)
    for _ in range(max_passes):
        changed = False
        for i in range(n):
            a = xy[ring[i]]
            b = xy[ring[(i + 1) % n]]
            for j in range(i + 2, n):
                if i == 0 and j == n - 1:
                    continue
                c = xy[ring[j]]
                d = xy[ring[(j + 1) % n]]
                if _segments_cross(a[0], a[1], b[0], b[1], c[0], c[1], d[0], d[1]):
                    ring[i + 1 : j + 1] = reversed(ring[i + 1 : j + 1])
                    changed = True
                    a = xy[ring[i]]
                    b = xy[ring[(i + 1) % n]]
        if not changed:
            break
    arr = np.asarray(ring, dtype=int)
    if signed_area(xy[arr]) < 0:
        arr = arr[::-1].copy()
    return arr


def is_valid_face(pts: np.ndarray, min_area: float = 1e-11, coord_tol: float | None = None) -> bool:
    k = len(pts)
    if k < 3:
        return True
    span_local = max(float(np.ptp(pts[:, 0])), float(np.ptp(pts[:, 1])), 0.0)
    ctol = float(coord_tol) if coord_tol is not None else max(1e-15, min(1e-9, 1e-12 * max(span_local, 1e-12)))
    diffs = pts - np.roll(pts, -1, axis=0)
    if float(np.min(np.hypot(diffs[:, 0], diffs[:, 1]))) <= ctol:
        return False
    for i in range(k):
        xi, yi = float(pts[i, 0]), float(pts[i, 1])
        for j in range(i + 2, k):
            if i == 0 and j == k - 1:
                continue
            if math.hypot(float(pts[j, 0]) - xi, float(pts[j, 1]) - yi) <= ctol:
                return False
    area = abs(float(signed_area(pts)))
    if area <= min_area:
        return False
    if k == 3:
        return True
    poly = Polygon(pts)
    return bool(poly.is_valid and not poly.is_empty and poly.area > min_area)


def safe_starrize(indices: np.ndarray, xy: np.ndarray, min_area: float = 1e-11) -> np.ndarray:
    cand = starrize(indices, xy)
    if signed_area(xy[cand]) < 0:
        cand = cand[::-1].copy()
    if is_valid_face(xy[cand], min_area=min_area) and simple_ring_non_crossing(xy[cand]):
        return cand
    pts = xy[indices]
    c = np.mean(pts, axis=0)
    delta = pts - c
    order = np.lexsort((indices, np.sum(delta * delta, axis=1), np.arctan2(delta[:, 1], delta[:, 0])))
    cand2 = indices[order]
    if signed_area(xy[cand2]) < 0:
        cand2 = cand2[::-1].copy()
    if is_valid_face(xy[cand2], min_area=min_area) and simple_ring_non_crossing(xy[cand2]):
        return cand2
    cand3 = uncross_ring_2opt(cand, xy)
    if is_valid_face(xy[cand3], min_area=min_area) and simple_ring_non_crossing(xy[cand3]):
        return cand3
    return cand


def _enforce_min_distance(xy: np.ndarray, d_min: float, max_iters: int = 8) -> np.ndarray:
    n = len(xy)
    if n <= 1 or d_min <= 0.0:
        return xy
    out = xy.copy()
    for it in range(max_iters):
        pairs = cKDTree(out).query_pairs(r=d_min)
        if not pairs:
            break
        disp = np.zeros_like(out)
        for u, v in sorted(pairs):
            diff = out[v] - out[u]
            dist = float(math.hypot(diff[0], diff[1]))
            if dist < 1e-12:
                angle = ((u * 2654435761 + v * 2246822519 + it * 97) % 3600) * (2.0 * math.pi / 3600.0)
                ux, uy = math.cos(angle), math.sin(angle)
                need = 0.55 * d_min
            else:
                ux, uy = diff[0] / dist, diff[1] / dist
                need = 0.52 * (d_min - dist)
            disp[u, 0] -= ux * need
            disp[u, 1] -= uy * need
            disp[v, 0] += ux * need
            disp[v, 1] += uy * need
        out += disp
    return out


def _all_faces_valid_fast(
    xy: np.ndarray,
    members: list[np.ndarray],
    face_indices: list[int],
    *,
    min_area: float = 1e-12,
    coord_tol: float = 1e-12,
) -> bool:
    """Vectorized Shapely check for non-crossing, non-degenerate faces."""
    if not face_indices:
        return True
    rings = [xy[members[fi]] for fi in face_indices]
    for pts in rings:
        if len(pts) < 3:
            continue
        diffs = pts - np.roll(pts, -1, axis=0)
        if float(np.min(diffs[:, 0] * diffs[:, 0] + diffs[:, 1] * diffs[:, 1])) <= coord_tol * coord_tol:
            return False
    arr = np.asarray([Polygon(pts) for pts in rings], dtype=object)
    ok = shapely.is_valid(arr) & (~shapely.is_empty(arr)) & (shapely.area(arr) > min_area)
    return bool(np.all(ok))


def _repair_any_invalid_faces(
    xy: np.ndarray,
    members: list[np.ndarray],
    face_indices: list[int],
    d_min: float,
    min_area: float = 1e-10,
) -> tuple[np.ndarray, list[np.ndarray]]:
    out = _enforce_min_distance(xy, d_min)
    mem = [m.copy() for m in members]
    for _pass in range(12):
        bad_faces = []
        for fi in face_indices:
            pts = out[mem[fi]]
            if not is_valid_face(pts, min_area=min_area) or not simple_ring_non_crossing(pts):
                cand = safe_starrize(mem[fi], out, min_area=min_area)
                if is_valid_face(out[cand], min_area=min_area) and simple_ring_non_crossing(out[cand]):
                    mem[fi] = cand
                else:
                    bad_faces.append(fi)
        if not bad_faces:
            out = _enforce_min_distance(out, d_min)
            still_bad = any(
                not is_valid_face(out[mem[fi]], min_area=min_area) or not simple_ring_non_crossing(out[mem[fi]])
                for fi in face_indices
            )
            if not still_bad:
                break
            continue
        for fi in bad_faces:
            idx = mem[fi]
            pts = out[idx]
            k = len(idx)
            center = np.mean(pts, axis=0)
            rel = pts - center
            r_cur = max(float(np.sqrt(np.mean(np.sum(rel * rel, axis=1)))), d_min * 2.5)
            ang = np.linspace(0.0, 2.0 * math.pi, k, endpoint=False)
            tpl = np.stack([np.cos(ang), np.sin(ang)], axis=1)
            a = float(np.sum(tpl[:, 0] * rel[:, 0] + tpl[:, 1] * rel[:, 1]))
            b = float(np.sum(tpl[:, 0] * rel[:, 1] - tpl[:, 1] * rel[:, 0]))
            theta = math.atan2(b, a) if (a * a + b * b) > 1e-18 else 0.0
            c_th, s_th = math.cos(theta), math.sin(theta)
            rot = np.array([[c_th, -s_th], [s_th, c_th]])
            target = center + r_cur * (tpl @ rot.T)
            blend = min(0.85, 0.25 + 0.07 * _pass)
            out[idx] = (1.0 - blend) * pts + blend * target
            mem[fi] = safe_starrize(idx, out, min_area=min_area)
        out = _enforce_min_distance(out, d_min)
    return out, mem


# ---------------------------------------------------------------------------
# Mode B Initialization (Spectral + 2.5D-Aware Untangle)
# ---------------------------------------------------------------------------

def _connected_components(n_nodes: int, members: list[np.ndarray]) -> list[list[int]]:
    adj: list[list[int]] = [[] for _ in range(n_nodes)]
    for m in members:
        if len(m) >= 2:
            root = int(m[0])
            for v in m[1:]:
                vi = int(v)
                adj[root].append(vi)
                adj[vi].append(root)
    visited = [False] * n_nodes
    comps: list[list[int]] = []
    for start in range(n_nodes):
        if visited[start]:
            continue
        q = deque([start])
        visited[start] = True
        comp = []
        while q:
            u = q.popleft()
            comp.append(u)
            for w in adj[u]:
                if not visited[w]:
                    visited[w] = True
                    q.append(w)
        comps.append(sorted(comp))
    comps.sort(key=lambda c: (-len(c), c[0]))
    return comps


def _spectral_embed_component(comp_nodes: list[int], comp_edges: list[np.ndarray]) -> np.ndarray:
    nc = len(comp_nodes)
    if nc == 1:
        return np.zeros((1, 2), dtype=float)
    if nc == 2:
        return np.array([[-0.5, 0.0], [0.5, 0.0]], dtype=float)

    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    for e in comp_edges:
        k = len(e)
        if k < 2:
            continue
        w = 1.0 / float(k - 1)
        if k <= 24:
            for i in range(k):
                u = int(e[i])
                for j in range(i + 1, k):
                    v = int(e[j])
                    rows.extend((u, v))
                    cols.extend((v, u))
                    vals.extend((w, w))
        else:
            stride_list = (1, 2, max(3, k // 4), max(4, k // 3), max(5, k // 2))
            seen: set[tuple[int, int]] = set()
            w_large = 1.0 / float(len(stride_list))
            for i in range(k):
                u = int(e[i])
                for s in stride_list:
                    v = int(e[(i + s) % k])
                    if u == v:
                        continue
                    pair = (u, v) if u < v else (v, u)
                    if pair in seen:
                        continue
                    seen.add(pair)
                    rows.extend((u, v))
                    cols.extend((v, u))
                    vals.extend((w_large, w_large))

    W = sparse.coo_matrix((vals, (rows, cols)), shape=(nc, nc)).tocsr()
    W.sum_duplicates()
    deg = np.asarray(W.sum(axis=1)).ravel()
    deg_inv_sqrt = np.where(deg > 1e-12, 1.0 / np.sqrt(np.maximum(deg, 1e-12)), 0.0)
    D_inv = sparse.diags(deg_inv_sqrt)
    M = D_inv @ W @ D_inv

    coords: np.ndarray | None = None
    if nc <= 120:
        evals, evecs = np.linalg.eigh(M.toarray())
        order = np.argsort(evals)[::-1]
        if nc >= 3:
            coords = evecs[:, order[1:3]].copy()
    else:
        try:
            v0 = np.cos(np.arange(nc, dtype=float) * 1.61803398875 + 0.37)
            k_eig = min(4, nc - 1)
            evals, evecs = eigsh(M, k=k_eig, which="LA", v0=v0, tol=1e-5, maxiter=2000)
            order = np.argsort(evals)[::-1]
            d_vec = np.sqrt(np.maximum(deg, 1e-12))
            d_vec /= max(float(np.linalg.norm(d_vec)), 1e-12)
            picked = []
            for idx in order:
                vec = evecs[:, idx]
                if abs(float(np.dot(vec, d_vec))) > 0.96:
                    continue
                picked.append(vec)
                if len(picked) == 2:
                    break
            if len(picked) == 2:
                coords = np.column_stack(picked)
        except Exception:
            coords = None

    if coords is None or not np.isfinite(coords).all():
        ang = np.linspace(0.0, 2.0 * math.pi, nc, endpoint=False)
        coords = np.stack([np.cos(ang), np.sin(ang)], axis=1)

    coords = coords * deg_inv_sqrt[:, None]
    for col in range(2):
        idx_max = int(np.argmax(np.abs(coords[:, col])))
        if coords[idx_max, col] < 0:
            coords[:, col] = -coords[:, col]
    coords -= np.mean(coords, axis=0)
    jitter_ang = np.arange(nc, dtype=float) * 2.399963229728653
    rms = float(np.sqrt(np.mean(np.sum(coords * coords, axis=1))))
    if rms < 1e-9:
        coords = np.stack([np.cos(jitter_ang), np.sin(jitter_ang)], axis=1) * math.sqrt(nc)
    else:
        coords = coords / rms * (0.95 * math.sqrt(nc))
        coords += 1e-3 * np.stack([np.cos(jitter_ang), np.sin(jitter_ang)], axis=1)
    return coords


def _hypergraph_star_untangle(
    xy: np.ndarray,
    comp_edges: list[np.ndarray],
    n_iters: int = 160,
) -> np.ndarray:
    n = len(xy)
    if n <= 2:
        return xy.copy()
    pos = xy.copy()
    faces = [e for e in comp_edges if len(e) >= 3]
    edges2 = [e for e in comp_edges if len(e) == 2]
    m_faces = len(faces)
    face_sets = [set(map(int, f)) for f in faces]

    l0 = 1.0
    target_r = np.array(
        [l0 / (2.0 * math.sin(math.pi / len(f))) for f in faces],
        dtype=float,
    ) if m_faces else np.zeros(0, dtype=float)
    if m_faces:
        ks = np.array([len(f) for f in faces], dtype=float)
        target_r = np.where(ks > 8.0, target_r * (8.0 / ks) ** 0.42, target_r)

    ordered_faces = [starrize(f, pos) for f in faces]
    face_k = np.array([len(f) for f in faces], dtype=float) if m_faces else np.zeros(0, dtype=float)
    face_k_scale = 1.0 / np.maximum(np.sqrt(face_k / 3.0), 1.0) if m_faces else np.zeros(0, dtype=float)
    if m_faces:
        face_pt_edge = np.concatenate([np.full(len(f), i, dtype=int) for i, f in enumerate(ordered_faces)])
        face_pt_vert = np.concatenate(ordered_faces)
        tpls = []
        for f in ordered_faces:
            ang = np.linspace(0.0, 2.0 * math.pi, len(f), endpoint=False)
            tpls.append(np.stack([np.cos(ang), np.sin(ang)], axis=1))
        face_tpl = np.vstack(tpls)
    else:
        face_pt_edge = np.zeros(0, dtype=int)
        face_pt_vert = np.zeros(0, dtype=int)
        face_tpl = np.zeros((0, 2), dtype=float)

    if edges2:
        e2_u = np.array([int(e[0]) for e in edges2], dtype=int)
        e2_v = np.array([int(e[1]) for e in edges2], dtype=int)
    else:
        e2_u = np.zeros(0, dtype=int)
        e2_v = np.zeros(0, dtype=int)

    disjoint_mask = np.ones((m_faces, m_faces), dtype=bool)
    if m_faces > 0:
        np.fill_diagonal(disjoint_mask, False)
        v2f: list[list[int]] = [[] for _ in range(n)]
        for fi, s in enumerate(face_sets):
            for v in s:
                v2f[v].append(fi)
        for flist in v2f:
            if len(flist) >= 2:
                arr = np.asarray(flist, dtype=int)
                disjoint_mask[np.ix_(arr, arr)] = False

    if m_faces >= 2:
        sum_r_mat = target_r[:, None] + target_r[None, :]
        mass_w = face_k[None, :] / (face_k[:, None] + face_k[None, :])
        disjoint_f = disjoint_mask.astype(float)
        coulomb_k = 1.6 / math.sqrt(max(float(m_faces), 8.0))
    else:
        sum_r_mat = mass_w = disjoint_f = None
        coulomb_k = 0.0

    vel = np.zeros_like(pos)
    for it in range(n_iters):
        if it % 25 == 0 and m_faces:
            ordered_faces = [starrize(f, pos) for f in ordered_faces]
            face_pt_vert = np.concatenate(ordered_faces)

        force = np.zeros_like(pos)
        if m_faces > 0:
            P = pos[face_pt_vert]
            cx = np.bincount(face_pt_edge, weights=P[:, 0], minlength=m_faces) / face_k
            cy = np.bincount(face_pt_edge, weights=P[:, 1], minlength=m_faces) / face_k
            centers = np.column_stack((cx, cy))
            rel = P - centers[face_pt_edge]
            a_rot = np.bincount(
                face_pt_edge,
                weights=face_tpl[:, 0] * rel[:, 0] + face_tpl[:, 1] * rel[:, 1],
                minlength=m_faces,
            )
            b_rot = np.bincount(
                face_pt_edge,
                weights=face_tpl[:, 0] * rel[:, 1] - face_tpl[:, 1] * rel[:, 0],
                minlength=m_faces,
            )
            theta = np.arctan2(b_rot, a_rot)
            r_fit = np.hypot(a_rot, b_rot) / face_k
            r_use = 0.55 * target_r + 0.45 * np.clip(r_fit, 0.65 * target_r, 1.35 * target_r)
            ct = np.cos(theta)[face_pt_edge]
            st = np.sin(theta)[face_pt_edge]
            rot_x = ct * face_tpl[:, 0] - st * face_tpl[:, 1]
            rot_y = st * face_tpl[:, 0] + ct * face_tpl[:, 1]
            r_pt = r_use[face_pt_edge]
            wf = (1.05 * face_k_scale)[face_pt_edge]
            np.add.at(force[:, 0], face_pt_vert, wf * (r_pt * rot_x - rel[:, 0]))
            np.add.at(force[:, 1], face_pt_vert, wf * (r_pt * rot_y - rel[:, 1]))

            if m_faces >= 2:
                dx = centers[:, None, 0] - centers[None, :, 0]
                dy = centers[:, None, 1] - centers[None, :, 1]
                d2 = dx * dx + dy * dy
                dist = np.sqrt(d2 + 1e-6)
                min_sep = 1.25 * sum_r_mat
                contact = np.maximum(0.0, min_sep - dist) * 1.45
                long_range = coulomb_k * (sum_r_mat * sum_r_mat) / (d2 + 0.35 * sum_r_mat * sum_r_mat)
                mag = disjoint_f * mass_w * (contact + long_range) / dist
                fx = np.sum(mag * dx, axis=1)
                fy = np.sum(mag * dy, axis=1)
                fnorm = np.hypot(fx, fy)
                fcap = np.where(fnorm > 4.5, 4.5 / np.maximum(fnorm, 1e-12), 1.0)
                f_face = np.column_stack((fx * fcap, fy * fcap))
                np.add.at(force, face_pt_vert, f_face[face_pt_edge])

        if len(e2_u) > 0:
            d2 = pos[e2_v] - pos[e2_u]
            dist2 = np.linalg.norm(d2, axis=1)
            safe_d2 = np.maximum(dist2, 1e-9)
            f2 = (0.35 * (dist2 - l0) / safe_d2)[:, None] * d2
            np.add.at(force, e2_u, f2)
            np.add.at(force, e2_v, -f2)

        vpairs = cKDTree(pos).query_pairs(r=0.55 * l0, output_type="ndarray")
        if len(vpairs) > 0:
            ua = vpairs[:, 0]
            ub = vpairs[:, 1]
            diff = pos[ub] - pos[ua]
            dist = np.linalg.norm(diff, axis=1)
            safe_d = np.where(dist > 1e-9, dist, 1.0)
            ux = np.where(dist > 1e-9, diff[:, 0] / safe_d, np.cos((ua * 521 + ub * 991) * 0.0017))
            uy = np.where(dist > 1e-9, diff[:, 1] / safe_d, np.sin((ua * 521 + ub * 991) * 0.0017))
            push = 0.50 * np.maximum(0.0, 0.55 * l0 - dist)
            fv = np.stack([ux * push, uy * push], axis=1)
            np.add.at(force, ua, -fv)
            np.add.at(force, ub, fv)

        force -= 0.004 * (pos - np.mean(pos, axis=0))

        progress = it / max(1, n_iters - 1)
        lr = 0.34 * (1.0 - 0.65 * progress)
        max_step = (1.10 * l0) * (1.0 - 0.60 * progress)
        vel = 0.45 * vel + lr * force
        norms = np.linalg.norm(vel, axis=1)
        scale = np.where(norms > max_step, max_step / np.maximum(norms, 1e-12), 1.0)
        pos += vel * scale[:, None]

    return pos


def _pack_component_coords(
    comps: list[list[int]],
    comp_coords: list[np.ndarray],
    margin: float = 0.85,
) -> np.ndarray:
    total_n = sum(len(c) for c in comps)
    xy = np.zeros((total_n, 2), dtype=float)
    if not comps:
        return xy

    c0 = comp_coords[0]
    lo0, hi0 = c0.min(axis=0), c0.max(axis=0)
    shift0 = -0.5 * (lo0 + hi0)
    xy[comps[0]] = c0 + shift0
    main_lo = lo0 + shift0
    main_hi = hi0 + shift0
    main_w = max(float(main_hi[0] - main_lo[0]), 1.0)

    if len(comps) == 1:
        return xy

    boxes = []
    for ci in range(1, len(comps)):
        cc = comp_coords[ci]
        lo, hi = cc.min(axis=0), cc.max(axis=0)
        w = max(float(hi[0] - lo[0]), 0.6)
        h = max(float(hi[1] - lo[1]), 0.6)
        boxes.append((ci, cc - lo, w, h))

    total_small_area = sum((w + margin) * (h + margin) for _, _, w, h in boxes)
    shelf_width = max(main_w, math.sqrt(total_small_area) * 1.35)
    cursor_x = main_lo[0]
    cursor_y = main_lo[1] - margin
    row_h = 0.0

    boxes.sort(key=lambda item: (-item[3], -item[2], item[0]))
    for ci, norm_cc, w, h in boxes:
        if cursor_x > main_lo[0] and (cursor_x - main_lo[0]) + w > shelf_width:
            cursor_x = main_lo[0]
            cursor_y -= row_h + margin
            row_h = 0.0
        origin = np.array([cursor_x, cursor_y - h], dtype=float)
        xy[comps[ci]] = norm_cc + origin
        cursor_x += w + margin
        row_h = max(row_h, h)

    lo, hi = xy.min(axis=0), xy.max(axis=0)
    xy -= 0.5 * (lo + hi)
    return xy


def initialize_mode_b_spectral_25d(
    data: dict,
    target_span: float | None = None,
    *,
    seed: int = 0,
    n_candidates: int = 1,
) -> tuple[np.ndarray, list[np.ndarray]]:
    """Initialize Mode B XY coordinates using structure-aware multilevel coarsening/uncoarsening."""
    nodes = data.get("nodes", [])
    hyperedges = data.get("hyperedges", [])
    res = multilevel_initialize_xy(
        nodes,
        hyperedges,
        seed=seed,
        target_span=target_span,
        n_candidates=n_candidates,
    )
    return res["xy"].copy(), [m.copy() for m in res["members"]]


# ---------------------------------------------------------------------------
# Vectorized Flat Topology, Non-Crossing Guard & Phase-1 Energies
# ---------------------------------------------------------------------------

@dataclass
class FlatFaceArrays:
    m_faces: int
    face_k: np.ndarray
    face_reg_denom: np.ndarray
    pt_edge: np.ndarray
    pt_vert: np.ndarray
    pt_prev: np.ndarray
    pt_next: np.ndarray
    seg_face: np.ndarray
    seg_a1: np.ndarray
    seg_b1: np.ndarray
    seg_a2: np.ndarray
    seg_b2: np.ndarray


def _build_flat_face_arrays(
    members: list[np.ndarray],
    face_indices: list[int],
) -> FlatFaceArrays:
    m_faces = len(face_indices)
    if m_faces == 0:
        empty_i = np.zeros(0, dtype=int)
        empty_f = np.zeros(0, dtype=float)
        return FlatFaceArrays(
            m_faces=0,
            face_k=empty_f,
            face_reg_denom=empty_f,
            pt_edge=empty_i,
            pt_vert=empty_i,
            pt_prev=empty_i,
            pt_next=empty_i,
            seg_face=empty_i,
            seg_a1=empty_i,
            seg_b1=empty_i,
            seg_a2=empty_i,
            seg_b2=empty_i,
        )

    face_k = np.array([len(members[fi]) for fi in face_indices], dtype=float)
    face_reg_denom = 4.0 * face_k * np.tan(math.pi / np.maximum(face_k, 3.0))

    pt_edges: list[np.ndarray] = []
    pt_verts: list[np.ndarray] = []
    pt_prevs: list[np.ndarray] = []
    pt_nexts: list[np.ndarray] = []

    seg_face_l: list[int] = []
    seg_a1_l: list[int] = []
    seg_b1_l: list[int] = []
    seg_a2_l: list[int] = []
    seg_b2_l: list[int] = []

    for a_i, fi in enumerate(face_indices):
        idx = members[fi]
        k = len(idx)
        pt_edges.append(np.full(k, a_i, dtype=int))
        pt_verts.append(idx)
        prv = np.empty(k, dtype=int)
        prv[1:] = idx[:-1]
        prv[0] = idx[-1]
        nxt = np.empty(k, dtype=int)
        nxt[:-1] = idx[1:]
        nxt[-1] = idx[0]
        pt_prevs.append(prv)
        pt_nexts.append(nxt)

        if k >= 4:
            idx_list = idx.tolist()
            for i in range(k):
                a1 = idx_list[i]
                b1 = idx_list[(i + 1) % k]
                for j in range(i + 2, k):
                    if i == 0 and j == k - 1:
                        continue
                    seg_face_l.append(a_i)
                    seg_a1_l.append(a1)
                    seg_b1_l.append(b1)
                    seg_a2_l.append(idx_list[j])
                    seg_b2_l.append(idx_list[(j + 1) % k])

    return FlatFaceArrays(
        m_faces=m_faces,
        face_k=face_k,
        face_reg_denom=face_reg_denom,
        pt_edge=np.concatenate(pt_edges),
        pt_vert=np.concatenate(pt_verts),
        pt_prev=np.concatenate(pt_prevs),
        pt_next=np.concatenate(pt_nexts),
        seg_face=np.asarray(seg_face_l, dtype=int),
        seg_a1=np.asarray(seg_a1_l, dtype=int),
        seg_b1=np.asarray(seg_b1_l, dtype=int),
        seg_a2=np.asarray(seg_a2_l, dtype=int),
        seg_b2=np.asarray(seg_b2_l, dtype=int),
    )


def _find_invalid_faces_fast(
    pos: np.ndarray,
    flat: FlatFaceArrays,
    ref_sa_signs: np.ndarray,
    min_area: float,
) -> np.ndarray:
    """Vectorized check for area flip/collapse or non-adjacent segment crossing."""
    if flat.m_faces == 0:
        return np.zeros(0, dtype=int)

    P = pos[flat.pt_vert]
    Pn = pos[flat.pt_next]
    cross = P[:, 0] * Pn[:, 1] - P[:, 1] * Pn[:, 0]
    sa = 0.5 * np.bincount(flat.pt_edge, weights=cross, minlength=flat.m_faces)
    bad_mask = (sa * ref_sa_signs <= 0.0) | (np.abs(sa) < min_area)

    if len(flat.seg_face) > 0:
        A = pos[flat.seg_a1]
        B = pos[flat.seg_b1]
        C = pos[flat.seg_a2]
        D = pos[flat.seg_b2]

        ab_minx = np.minimum(A[:, 0], B[:, 0])
        ab_maxx = np.maximum(A[:, 0], B[:, 0])
        cd_minx = np.minimum(C[:, 0], D[:, 0])
        cd_maxx = np.maximum(C[:, 0], D[:, 0])
        ab_miny = np.minimum(A[:, 1], B[:, 1])
        ab_maxy = np.maximum(A[:, 1], B[:, 1])
        cd_miny = np.minimum(C[:, 1], D[:, 1])
        cd_maxy = np.maximum(C[:, 1], D[:, 1])

        box_hit = (ab_maxx >= cd_minx) & (cd_maxx >= ab_minx) & (ab_maxy >= cd_miny) & (cd_maxy >= ab_miny)
        if np.any(box_hit):
            idx = np.flatnonzero(box_hit)
            Ah, Bh, Ch, Dh = A[idx], B[idx], C[idx], D[idx]
            abx, aby = Bh[:, 0] - Ah[:, 0], Bh[:, 1] - Ah[:, 1]
            cdx, cdy = Dh[:, 0] - Ch[:, 0], Dh[:, 1] - Ch[:, 1]
            o1 = abx * (Ch[:, 1] - Ah[:, 1]) - aby * (Ch[:, 0] - Ah[:, 0])
            o2 = abx * (Dh[:, 1] - Ah[:, 1]) - aby * (Dh[:, 0] - Ah[:, 0])
            o3 = cdx * (Ah[:, 1] - Ch[:, 1]) - cdy * (Ah[:, 0] - Ch[:, 0])
            o4 = cdx * (Bh[:, 1] - Ch[:, 1]) - cdy * (Bh[:, 0] - Ch[:, 0])
            cross_hit = (o1 * o2 <= 0.0) & (o3 * o4 <= 0.0)
            if np.any(cross_hit):
                bad_faces = flat.seg_face[idx[cross_hit]]
                bad_mask[bad_faces] = True

    return np.flatnonzero(bad_mask)


def _eval_shape_energy_and_grad(
    pos: np.ndarray,
    flat: FlatFaceArrays,
    members: list[np.ndarray],
    face_indices: list[int],
    min_face_areas: np.ndarray,
    w_pr: float,
    w_pa: float,
    w_conv: float,
    w_area_floor: float,
    compute_grad: bool = True,
) -> tuple[float, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Evaluate scale-invariant PR + PA + convexity + area-floor guard."""
    n = len(pos)
    grad = np.zeros((n, 2), dtype=float) if compute_grad else np.zeros((0, 2), dtype=float)
    m = flat.m_faces
    if m == 0:
        empty_f = np.zeros(0, dtype=float)
        return 0.0, grad, empty_f, np.zeros((0, 2), dtype=float), empty_f

    P = pos[flat.pt_vert]
    Pn = pos[flat.pt_next]
    Pp = pos[flat.pt_prev]

    # Signed area, area, perimeter, edge lengths, area centroids.
    cross = P[:, 0] * Pn[:, 1] - P[:, 1] * Pn[:, 0]
    sa = 0.5 * np.bincount(flat.pt_edge, weights=cross, minlength=m)
    eps_a2 = 1e-22
    abs_area = np.sqrt(sa * sa + eps_a2)
    sa_sign = sa / abs_area

    diff_e = P - Pn
    len2 = diff_e[:, 0] * diff_e[:, 0] + diff_e[:, 1] * diff_e[:, 1]
    seg_len = np.sqrt(len2 + 1e-22)
    perim = np.bincount(flat.pt_edge, weights=seg_len, minlength=m)
    sum_len2 = np.bincount(flat.pt_edge, weights=len2, minlength=m)

    # Geometric mean / centroid of vertices (smooth, matches face center).
    cx = np.bincount(flat.pt_edge, weights=P[:, 0], minlength=m) / flat.face_k
    cy = np.bincount(flat.pt_edge, weights=P[:, 1], minlength=m) / flat.face_k
    centers = np.column_stack((cx, cy))

    # 1. Scale-invariant PR: ratio = P^2 / (c_k * |A|) >= 1
    ratios = (perim * perim) / (flat.face_reg_denom * abs_area)
    u = np.maximum(0.0, ratios - 1.0)
    denom_u = 1.0 + 0.12 * u
    sqrt_k = np.sqrt(flat.face_k)
    e_pr_face = (u + 0.25 * (u * u) / denom_u) / sqrt_k
    dphi_du = (1.0 + 0.25 * (2.0 * u + 0.12 * u * u) / (denom_u * denom_u)) / sqrt_k
    e_pr = w_pr * float(np.sum(e_pr_face))

    # 2. Scale-invariant PA: (k * sum(l_i^2) / P^2) - 1 >= 0
    safe_p2 = np.maximum(perim * perim, 1e-18)
    e_pa_face = np.maximum(0.0, (flat.face_k * sum_len2) / safe_p2 - 1.0)
    e_pa = w_pa * float(np.sum(e_pa_face))

    # 3. Minimum area floor (prevents faces from shrinking into dust in Mode B)
    area_ratio = abs_area / np.maximum(min_face_areas, 1e-15)
    deficit_a = np.maximum(0.0, 1.0 - area_ratio)
    e_floor = w_area_floor * float(np.sum(deficit_a * deficit_a))

    if compute_grad:
        # Gradients wrt edge lengths l_e and |A_f|
        g_perim = w_pr * dphi_du * (2.0 * ratios / np.maximum(perim, 1e-12))
        g_abs_area = (
            -w_pr * dphi_du * (ratios / abs_area)
            - 2.0 * w_area_floor * deficit_a / np.maximum(min_face_areas, 1e-15)
        )
        # Edge-length gradient from PA
        mean_l2_over_p = sum_len2 / np.maximum(perim, 1e-12)
        k_pt = flat.face_k[flat.pt_edge]
        p2_pt = safe_p2[flat.pt_edge]
        ml_pt = mean_l2_over_p[flat.pt_edge]
        dl_pa = w_pa * (2.0 * k_pt / p2_pt) * (seg_len - ml_pt)
        dl_tot = g_perim[flat.pt_edge] + dl_pa

        edge_f = (dl_tot / seg_len)[:, None] * diff_e
        np.add.at(grad, flat.pt_vert, edge_f)
        np.add.at(grad, flat.pt_next, -edge_f)

        # Area gradient: d|A|/dp_i = s_f * 0.5 * (y_{i+1}-y_{i-1}, x_{i-1}-x_{i+1})
        ga_pt = (0.5 * g_abs_area * sa_sign)[flat.pt_edge]
        grad_ax = ga_pt * (Pn[:, 1] - Pp[:, 1])
        grad_ay = ga_pt * (Pp[:, 0] - Pn[:, 0])
        np.add.at(grad[:, 0], flat.pt_vert, grad_ax)
        np.add.at(grad[:, 1], flat.pt_vert, grad_ay)

    # 4. Scale-invariant convexity (concave hull deficit): 1 - |A_f| / A_hull
    e_conv = 0.0
    if w_conv > 0.0:
        for a_i, fi in enumerate(face_indices):
            idx = members[fi]
            if len(idx) < 4:
                continue
            pts = pos[idx]
            h_local = hull_indices(pts)
            if len(h_local) >= len(idx):
                continue
            hp = pts[h_local]
            h_area = abs(float(signed_area(hp)))
            if h_area <= 1e-15:
                continue
            a_f = float(abs_area[a_i])
            d_hull = max(0.0, 1.0 - a_f / h_area)
            if d_hull <= 1e-9:
                continue
            e_conv += w_conv * (d_hull + 0.5 * d_hull * d_hull)
            if compute_grad:
                mult = w_conv * (1.0 + d_hull)
                da_f = -mult / h_area
                dh_a = mult * a_f / (h_area * h_area)

                # Face |A_f| gradient
                s_f = float(sa_sign[a_i])
                pn = np.roll(pts, -1, axis=0)
                pp = np.roll(pts, 1, axis=0)
                gx_f = 0.5 * da_f * s_f * (pn[:, 1] - pp[:, 1])
                gy_f = 0.5 * da_f * s_f * (pp[:, 0] - pn[:, 0])
                grad[idx, 0] += gx_f
                grad[idx, 1] += gy_f

                # Convex hull area gradient (hull_indices is CCW -> sa_sign = +1)
                h_global = idx[h_local]
                h_sa = float(signed_area(hp))
                s_h = 1.0 if h_sa >= 0.0 else -1.0
                hpn = np.roll(hp, -1, axis=0)
                hpp = np.roll(hp, 1, axis=0)
                grad[h_global, 0] += 0.5 * dh_a * s_h * (hpn[:, 1] - hpp[:, 1])
                grad[h_global, 1] += 0.5 * dh_a * s_h * (hpp[:, 0] - hpn[:, 0])

    total = e_pr + e_pa + e_conv + e_floor
    return total, grad, sa, centers, abs_area


@dataclass
class ActiveConstraints:
    sep_ia: np.ndarray
    sep_ib: np.ndarray
    sep_req: np.ndarray
    sep_w: np.ndarray
    sep_is_shared: np.ndarray
    pen_face: np.ndarray
    pen_v: np.ndarray
    pen_ua: np.ndarray
    pen_ub: np.ndarray
    pen_w: np.ndarray
    pen_sign: np.ndarray
    pen_init_inside: np.ndarray
    proj_ia: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]
    proj_ib: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]


def _refresh_active_constraints_v2(
    pos: np.ndarray,
    members: list[np.ndarray],
    face_indices: list[int],
    face_sets: list[set[int]],
    shared_pair_set: set[tuple[int, int]],
    layers: np.ndarray,
    node_z_span: list[tuple[int, int] | None],
    sa_all: np.ndarray,
    sep_margin: float,
    pen_margin: float,
    proj_margin: float,
    fi_pillar_boost: float,
) -> ActiveConstraints:
    """Spatial-index extraction of all separation, uncapped FI+P, and 4-dir proj pairs."""
    m_faces = len(face_indices)
    empty_i = np.zeros(0, dtype=int)
    empty_f = np.zeros(0, dtype=float)
    empty_b = np.zeros(0, dtype=bool)
    empty_4 = (empty_i, empty_i, empty_i, empty_i)
    if m_faces == 0:
        return ActiveConstraints(
            sep_ia=empty_i, sep_ib=empty_i, sep_req=empty_f, sep_w=empty_f, sep_is_shared=empty_b,
            pen_face=empty_i, pen_v=empty_i, pen_ua=empty_i, pen_ub=empty_i,
            pen_w=empty_f, pen_sign=empty_f, pen_init_inside=empty_b,
            proj_ia=empty_4, proj_ib=empty_4,
        )

    pts_per_face = [pos[members[fi]] for fi in face_indices]
    boxes_sep = []
    boxes_pen = []
    polys = []
    for pts in pts_per_face:
        minx, miny = float(pts[:, 0].min()), float(pts[:, 1].min())
        maxx, maxy = float(pts[:, 0].max()), float(pts[:, 1].max())
        boxes_sep.append(shapely_box(minx - sep_margin, miny - sep_margin, maxx + sep_margin, maxy + sep_margin))
        boxes_pen.append(shapely_box(minx - pen_margin, miny - pen_margin, maxx + pen_margin, maxy + pen_margin))
        p = Polygon(pts)
        polys.append(p if p.is_valid else p.buffer(0))

    pos_span = max(float(np.ptp(pos[:, 0])), float(np.ptp(pos[:, 1])), 1e-12) if len(pos) >= 2 else 1.0
    area_tol_pos = max(1e-18, min(AREA_TOLERANCE, 1e-12 * pos_span * pos_span))

    # 1. Separation pairs: 0-shared (all layers) + same-layer shared (when actually intersecting).
    sep_ia_l: list[int] = []
    sep_ib_l: list[int] = []
    sep_req_l: list[float] = []
    sep_w_l: list[float] = []
    sep_shared_l: list[bool] = []
    if m_faces >= 2:
        btree = STRtree(boxes_sep)
        ia, ib = btree.query(boxes_sep, predicate="intersects")
        face_layers = np.array([int(layers[fi]) for fi in face_indices], dtype=int)
        for a_i, b_i in zip(ia.tolist(), ib.tolist()):
            if a_i >= b_i:
                continue
            is_shared = (a_i, b_i) in shared_pair_set
            same_layer = face_layers[a_i] == face_layers[b_i]
            if not is_shared:
                sep_ia_l.append(a_i)
                sep_ib_l.append(b_i)
                sep_req_l.append(sep_margin)
                sep_w_l.append(1.15)
                sep_shared_l.append(False)
            elif same_layer:
                # Only activate same-layer shared separation if polygons actually overlap in area!
                if polys[a_i].intersects(polys[b_i]) and polys[a_i].intersection(polys[b_i]).area > area_tol_pos:
                    sep_ia_l.append(a_i)
                    sep_ib_l.append(b_i)
                    sep_req_l.append(0.0)
                    sep_w_l.append(1.35)
                    sep_shared_l.append(True)

    # 2. Uncapped Pre-Intrusion Margin Barrier E_{FI+P} (NO 3000-pair cap!).
    pts_geom = [Point(float(p[0]), float(p[1])) for p in pos]
    pt_tree = STRtree(pts_geom)
    by_face: dict[int, list[tuple[int, float]]] = {}
    if boxes_pen and pts_geom:
        p_idx, n_idx = pt_tree.query(boxes_pen, predicate="intersects")
        for a_i, v_idx in zip(p_idx.tolist(), n_idx.tolist()):
            if v_idx in face_sets[a_i]:
                continue
            fi = face_indices[a_i]
            z_span = node_z_span[v_idx]
            z_f = int(layers[fi])
            is_3d = (z_span is not None) and (z_span[0] <= z_f <= z_span[1])
            wp = fi_pillar_boost if is_3d else 1.0
            by_face.setdefault(a_i, []).append((v_idx, wp))

    pen_face_l: list[int] = []
    pen_v_l: list[int] = []
    pen_ua_l: list[int] = []
    pen_ub_l: list[int] = []
    pen_w_l: list[float] = []
    pen_sign_l: list[float] = []
    pen_inside_l: list[bool] = []

    for a_i, v_items in by_face.items():
        ring_idx = members[face_indices[a_i]]
        ring = pos[ring_idx]
        k = len(ring)
        nxt = np.empty_like(ring)
        nxt[:-1] = ring[1:]
        nxt[-1] = ring[0]
        ab = nxt - ring
        ab_len2 = np.maximum(ab[:, 0] * ab[:, 0] + ab[:, 1] * ab[:, 1], 1e-18)

        v_ids = np.array([vi for vi, _ in v_items], dtype=int)
        v_pts = pos[v_ids]
        ap_x = v_pts[:, 0:1] - ring[None, :, 0]
        ap_y = v_pts[:, 1:2] - ring[None, :, 1]
        t = np.clip((ap_x * ab[None, :, 0] + ap_y * ab[None, :, 1]) / ab_len2[None, :], 0.0, 1.0)
        dx = ring[None, :, 0] + t * ab[None, :, 0] - v_pts[:, 0:1]
        dy = ring[None, :, 1] + t * ab[None, :, 1] - v_pts[:, 1:2]
        d2 = dx * dx + dy * dy
        best_e = np.argmin(d2, axis=1)
        min_dist = np.sqrt(d2[np.arange(len(v_ids)), best_e])

        # Exact interior test (Shapely vectorized contains_xy + boundary check)
        inside_arr = shapely.contains_xy(polys[a_i], v_pts[:, 0], v_pts[:, 1]) | (min_dist <= 1e-12)
        keep_mask = inside_arr | (min_dist < pen_margin)
        if not np.any(keep_mask):
            continue

        sa_sign = 1.0 if float(sa_all[a_i]) >= 0.0 else -1.0
        for row_i in np.flatnonzero(keep_mask):
            vi, wp = v_items[int(row_i)]
            be = int(best_e[row_i])
            pen_face_l.append(a_i)
            pen_v_l.append(vi)
            pen_ua_l.append(int(ring_idx[be]))
            pen_ub_l.append(int(ring_idx[(be + 1) % k]))
            pen_w_l.append(wp)
            pen_sign_l.append(sa_sign)
            pen_inside_l.append(bool(inside_arr[row_i]))

    # 3. 4-direction oblique projection candidate 0-shared pairs (45, 225, 135, 315 deg).
    proj_ia_dirs: list[np.ndarray] = []
    proj_ib_dirs: list[np.ndarray] = []
    if m_faces >= 2:
        face_layers_arr = np.array([int(layers[fi]) for fi in face_indices], dtype=float)
        # Base boxes in 45 and 135 deg projected spaces
        pos45 = pos @ _PROJ_MAT_45.T
        pos135 = pos @ _PROJ_MAT_135.T
        b45 = np.array(
            [
                [
                    float(pos45[members[fi], 0].min()),
                    float(pos45[members[fi], 1].min()),
                    float(pos45[members[fi], 0].max()),
                    float(pos45[members[fi], 1].max()),
                ]
                for fi in face_indices
            ],
            dtype=float,
        )
        b135 = np.array(
            [
                [
                    float(pos135[members[fi], 0].min()),
                    float(pos135[members[fi], 1].min()),
                    float(pos135[members[fi], 0].max()),
                    float(pos135[members[fi], 1].max()),
                ]
                for fi in face_indices
            ],
            dtype=float,
        )
        pad = proj_margin
        for base_b in (b45, b135):
            for sgn in (1.0, -1.0):
                sh = sgn * face_layers_arr * PROJ_Z_STEP_NORM
                sboxes = shapely.box(
                    base_b[:, 0] - pad,
                    base_b[:, 1] + sh - pad,
                    base_b[:, 2] + pad,
                    base_b[:, 3] + sh + pad,
                )
                ptree = STRtree(sboxes)
                pia, pib = ptree.query(sboxes, predicate="intersects")
                keep_p_a: list[int] = []
                keep_p_b: list[int] = []
                for a_i, b_i in zip(pia.tolist(), pib.tolist()):
                    if a_i >= b_i:
                        continue
                    if (a_i, b_i) in shared_pair_set:
                        continue
                    keep_p_a.append(a_i)
                    keep_p_b.append(b_i)
                proj_ia_dirs.append(np.asarray(keep_p_a, dtype=int))
                proj_ib_dirs.append(np.asarray(keep_p_b, dtype=int))
    else:
        proj_ia_dirs = [empty_i, empty_i, empty_i, empty_i]
        proj_ib_dirs = [empty_i, empty_i, empty_i, empty_i]

    return ActiveConstraints(
        sep_ia=np.asarray(sep_ia_l, dtype=int),
        sep_ib=np.asarray(sep_ib_l, dtype=int),
        sep_req=np.asarray(sep_req_l, dtype=float),
        sep_w=np.asarray(sep_w_l, dtype=float),
        sep_is_shared=np.asarray(sep_shared_l, dtype=bool),
        pen_face=np.asarray(pen_face_l, dtype=int),
        pen_v=np.asarray(pen_v_l, dtype=int),
        pen_ua=np.asarray(pen_ua_l, dtype=int),
        pen_ub=np.asarray(pen_ub_l, dtype=int),
        pen_w=np.asarray(pen_w_l, dtype=float),
        pen_sign=np.asarray(pen_sign_l, dtype=float),
        pen_init_inside=np.asarray(pen_inside_l, dtype=bool),
        proj_ia=(proj_ia_dirs[0], proj_ia_dirs[1], proj_ia_dirs[2], proj_ia_dirs[3]),
        proj_ib=(proj_ib_dirs[0], proj_ib_dirs[1], proj_ib_dirs[2], proj_ib_dirs[3]),
    )


def _lse_convex_hull_separation(
    coords: np.ndarray,
    flat: FlatFaceArrays,
    ia: np.ndarray,
    ib: np.ndarray,
    req_sep: np.ndarray,
    pair_w: np.ndarray,
    is_shared: np.ndarray | None,
    tau: float,
    weight: float,
    norm_scale: float,
    face_z_shift: np.ndarray | None = None,
    compute_grad: bool = True,
) -> tuple[float, np.ndarray]:
    """PlacementContext-style multi-direction log-sum-exp convex-hull separation."""
    n = len(coords)
    m = flat.m_faces
    grad = np.zeros((n, 2), dtype=float) if compute_grad else np.zeros((0, 2), dtype=float)
    if len(ia) == 0 or m == 0 or weight <= 0.0:
        return 0.0, grad

    P = coords[flat.pt_vert]
    proj = P @ _LSE_AXES.T  # (M_v, 8)
    min_raw = np.full((m, 8), np.inf, dtype=float)
    max_raw = np.full((m, 8), -np.inf, dtype=float)
    np.minimum.at(min_raw, flat.pt_edge, proj)
    np.maximum.at(max_raw, flat.pt_edge, proj)

    wl_raw = np.exp(np.clip((min_raw[flat.pt_edge] - proj) / tau, -60.0, 0.0))
    wh_raw = np.exp(np.clip((proj - max_raw[flat.pt_edge]) / tau, -60.0, 0.0))
    sl = np.zeros((m, 8), dtype=float)
    sh = np.zeros((m, 8), dtype=float)
    for ax in range(8):
        sl[:, ax] = np.bincount(flat.pt_edge, weights=wl_raw[:, ax], minlength=m)
        sh[:, ax] = np.bincount(flat.pt_edge, weights=wh_raw[:, ax], minlength=m)

    s_low = min_raw - tau * np.log(np.maximum(sl, 1e-18))
    s_high = max_raw + tau * np.log(np.maximum(sh, 1e-18))

    if face_z_shift is not None:
        # Shifting polygon in projected v-direction shifts its projection on axis u_a by shift * u_{a,y}.
        shift_proj = face_z_shift[:, None] * _LSE_AXES[None, :, 1]
        s_low_s = s_low + shift_proj
        s_high_s = s_high + shift_proj
        min_s = min_raw + shift_proj
        max_s = max_raw + shift_proj
    else:
        s_low_s, s_high_s = s_low, s_high
        min_s, max_s = min_raw, max_raw

    # For 0-shared pairs: use outward LSE bounds (conservative hull containment).
    # For same-layer shared pairs: use exact min/max bounds with req=0 so touching at a shared vertex gives gap=0.
    gap_pos = s_low_s[ib] - s_high_s[ia]
    gap_neg = s_low_s[ia] - s_high_s[ib]
    if is_shared is not None and np.any(is_shared):
        gap_pos_ex = min_s[ib[is_shared]] - max_s[ia[is_shared]]
        gap_neg_ex = min_s[ia[is_shared]] - max_s[ib[is_shared]]
        gap_pos[is_shared] = gap_pos_ex
        gap_neg[is_shared] = gap_neg_ex

    best_pos = np.max(gap_pos, axis=1)
    best_neg = np.max(gap_neg, axis=1)
    ax_pos = np.argmax(gap_pos, axis=1)
    ax_neg = np.argmax(gap_neg, axis=1)
    use_pos = best_pos >= best_neg
    best_gap = np.where(use_pos, best_pos, best_neg)
    best_ax = np.where(use_pos, ax_pos, ax_neg)

    depth = np.maximum(0.0, req_sep - best_gap)
    active = depth > 0.0
    if not np.any(active):
        return 0.0, grad

    inv_scale = 1.0 / max(norm_scale * norm_scale, 1e-12)
    energy = weight * inv_scale * float(np.sum(pair_w[active] * depth[active] * depth[active]))
    if not compute_grad:
        return energy, grad

    low_g = np.zeros((m, 8), dtype=float)
    high_g = np.zeros((m, 8), dtype=float)
    ia_a = ia[active]
    ib_a = ib[active]
    ax_a = best_ax[active]
    up_a = use_pos[active]
    force = 2.0 * weight * inv_scale * pair_w[active] * depth[active]

    # When gap_pos wins: gap = low[ib] - high[ia], depth = req - gap -> dE/d(high[ia]) = +force, dE/d(low[ib]) = -force
    # When gap_neg wins: gap = low[ia] - high[ib], depth = req - gap -> dE/d(high[ib]) = +force, dE/d(low[ia]) = -force
    hi_idx = np.where(up_a, ia_a, ib_a)
    lo_idx = np.where(up_a, ib_a, ia_a)
    np.add.at(high_g, (hi_idx, ax_a), force)
    np.add.at(low_g, (lo_idx, ax_a), -force)

    wl_norm = wl_raw / np.maximum(sl[flat.pt_edge], 1e-18)
    wh_norm = wh_raw / np.maximum(sh[flat.pt_edge], 1e-18)
    # Scalar force along each axis for each face-vertex incidence: (M_v, 8)
    pt_scalar = low_g[flat.pt_edge] * wl_norm + high_g[flat.pt_edge] * wh_norm
    pt_vec = pt_scalar @ _LSE_AXES  # (M_v, 2)
    np.add.at(grad, flat.pt_vert, pt_vec)
    return energy, grad


def _eval_total_xy_energy_and_grad(
    pos: np.ndarray,
    xy0: np.ndarray,
    flat: FlatFaceArrays,
    members: list[np.ndarray],
    face_indices: list[int],
    min_face_areas: np.ndarray,
    active: ActiveConstraints,
    coh_ia: np.ndarray,
    coh_ib: np.ndarray,
    coh_w: np.ndarray,
    e2_u: np.ndarray,
    e2_v: np.ndarray,
    e2_target: np.ndarray,
    layers_face: np.ndarray,
    cfg: CooptV2Config,
    med_edge_ref: float,
    rms_ref: float,
    sep_tau: float,
    pen_margin: float,
    proj_margin: float,
    compute_grad: bool = True,
) -> tuple[float, np.ndarray, np.ndarray, np.ndarray]:
    """Evaluate the complete Phase-1 XY objective and exact gradient."""
    n = len(pos)
    grad = np.zeros((n, 2), dtype=float)

    # 1. Scale-invariant E_shape = PR + PA + convexity + area floor
    e_shape, g_shape, sa_all, centers, _ = _eval_shape_energy_and_grad(
        pos=pos,
        flat=flat,
        members=members,
        face_indices=face_indices,
        min_face_areas=min_face_areas,
        w_pr=cfg.w_pr,
        w_pa=cfg.w_pa,
        w_conv=cfg.w_conv,
        w_area_floor=0.45 * cfg.w_scale,
        compute_grad=compute_grad,
    )
    if compute_grad:
        grad += g_shape

    # 2. E_sep: 0-shared + same-layer LSE convex-hull separation
    e_sep, g_sep = _lse_convex_hull_separation(
        coords=pos,
        flat=flat,
        ia=active.sep_ia,
        ib=active.sep_ib,
        req_sep=active.sep_req,
        pair_w=active.sep_w,
        is_shared=active.sep_is_shared,
        tau=sep_tau,
        weight=cfg.w_sep,
        norm_scale=med_edge_ref,
        face_z_shift=None,
        compute_grad=compute_grad,
    )
    if compute_grad:
        grad += g_sep

    # 3. E_{FI+P}: Uncapped pre-intrusion margin barrier
    e_fi = 0.0
    if len(active.pen_v) > 0 and cfg.w_fi > 0.0:
        pa = pos[active.pen_ua]
        pb = pos[active.pen_ub]
        pv = pos[active.pen_v]
        ab = pb - pa
        ab_len2 = np.maximum(ab[:, 0] * ab[:, 0] + ab[:, 1] * ab[:, 1], 1e-18)
        ap = pv - pa
        t_edge = np.clip((ap[:, 0] * ab[:, 0] + ap[:, 1] * ab[:, 1]) / ab_len2, 0.0, 1.0)
        proj_pt = pa + t_edge[:, None] * ab
        diff_out = pv - proj_pt
        dist = np.hypot(diff_out[:, 0], diff_out[:, 1])

        elen = np.sqrt(ab_len2)
        n_out_x = active.pen_sign * (ab[:, 1] / elen)
        n_out_y = -active.pen_sign * (ab[:, 0] / elen)

        # Signed clearance: update inside/outside smoothly across segment interior
        dot_n = diff_out[:, 0] * n_out_x + diff_out[:, 1] * n_out_y
        interior_t = (t_edge > 0.01) & (t_edge < 0.99)
        is_inside = np.where(interior_t, dot_n <= 0.0, active.pen_init_inside & (dot_n <= 0.0))
        signed_delta = np.where(is_inside, -dist, dist)

        viol = np.maximum(0.0, pen_margin - signed_delta)
        act_fi = viol > 0.0
        if np.any(act_fi):
            inv_p2 = 1.0 / max(pen_margin * pen_margin, 1e-12)
            # Fan-in damping keeps densely nested vertices smooth without weakening gradient sign
            pen_v_deg = np.bincount(active.pen_v[act_fi], minlength=n).astype(float)
            v_damp = 1.0 / np.sqrt(np.maximum(pen_v_deg[active.pen_v], 1.0))
            w_eff = cfg.w_fi * inv_p2 * active.pen_w * v_damp
            e_fi = 0.5 * float(np.sum(w_eff[act_fi] * viol[act_fi] * viol[act_fi]))

            if compute_grad:
                safe_d = np.where(dist > 1e-10, dist, 1.0)
                ux = np.where(
                    dist > 1e-10,
                    np.where(is_inside, -diff_out[:, 0] / safe_d, diff_out[:, 0] / safe_d),
                    n_out_x,
                )
                uy = np.where(
                    dist > 1e-10,
                    np.where(is_inside, -diff_out[:, 1] / safe_d, diff_out[:, 1] / safe_d),
                    n_out_y,
                )
                # Ensure outward direction for degenerate/inverted edge cases
                bad_dir = (ux * n_out_x + uy * n_out_y) < -0.5
                ux = np.where(bad_dir, n_out_x, ux)
                uy = np.where(bad_dir, n_out_y, uy)

                mag = w_eff * viol
                fx = mag * ux
                fy = mag * uy
                # Zero out non-active rows
                fx = np.where(act_fi, fx, 0.0)
                fy = np.where(act_fi, fy, 0.0)

                np.add.at(grad[:, 0], active.pen_v, -fx)
                np.add.at(grad[:, 1], active.pen_v, -fy)
                np.add.at(grad[:, 0], active.pen_ua, fx * (1.0 - t_edge))
                np.add.at(grad[:, 1], active.pen_ua, fy * (1.0 - t_edge))
                np.add.at(grad[:, 0], active.pen_ub, fx * t_edge)
                np.add.at(grad[:, 1], active.pen_ub, fy * t_edge)

    # 4. E_coh: Inter-layer shared-vertex centroid cohesion & pillar suppression
    e_coh = 0.0
    if cfg.w_coh > 0.0 and len(coh_ia) > 0 and flat.m_faces > 0:
        diff_c = centers[coh_ib] - centers[coh_ia]
        d2_c = np.sum(diff_c * diff_c, axis=1)
        inv_c2 = 1.0 / max(med_edge_ref * med_edge_ref, 1e-12)
        e_coh = 0.5 * cfg.w_coh * inv_c2 * float(np.sum(coh_w * d2_c))
        if compute_grad:
            f_c = (cfg.w_coh * inv_c2 * coh_w)[:, None] * diff_c
            face_g = np.zeros((flat.m_faces, 2), dtype=float)
            np.add.at(face_g, coh_ia, -f_c / flat.face_k[coh_ia, None])
            np.add.at(face_g, coh_ib, f_c / flat.face_k[coh_ib, None])
            np.add.at(grad, flat.pt_vert, face_g[flat.pt_edge])

    # 5. E_{proj,4dir}: Smooth 4-direction oblique projection separation (45, 225, 135, 315 deg)
    e_proj = 0.0
    if cfg.w_proj > 0.0 and flat.m_faces >= 2:
        proj_w_dir = 0.25 * cfg.w_proj
        proj_tau = max(0.30 * proj_margin, 1e-4)
        for mat, dir_indices in ((_PROJ_MAT_45, (0, 1)), (_PROJ_MAT_135, (2, 3))):
            ia0 = active.proj_ia[dir_indices[0]]
            ia1 = active.proj_ia[dir_indices[1]]
            if len(ia0) == 0 and len(ia1) == 0:
                continue
            coords_p = pos @ mat.T
            g_proj_acc = np.zeros_like(coords_p) if compute_grad else None
            for d_idx, sgn in zip(dir_indices, (1.0, -1.0)):
                pia = active.proj_ia[d_idx]
                pib = active.proj_ib[d_idx]
                if len(pia) == 0:
                    continue
                req_p = np.full(len(pia), proj_margin, dtype=float)
                pw_p = np.ones(len(pia), dtype=float)
                ep_d, gp_d = _lse_convex_hull_separation(
                    coords=coords_p,
                    flat=flat,
                    ia=pia,
                    ib=pib,
                    req_sep=req_p,
                    pair_w=pw_p,
                    is_shared=None,
                    tau=proj_tau,
                    weight=proj_w_dir,
                    norm_scale=med_edge_ref,
                    face_z_shift=sgn * layers_face * PROJ_Z_STEP_NORM,
                    compute_grad=compute_grad,
                )
                e_proj += ep_d
                if compute_grad:
                    g_proj_acc += gp_d
            if compute_grad:
                grad += g_proj_acc @ mat

    # 6. E_scale: Span runaway suppression (with gentle deadzone [0.85, 1.18] * rms_ref) + binary edge springs
    e_scale = 0.0
    if cfg.w_scale > 0.0 and n > 1:
        mean_pos = np.mean(pos, axis=0)
        centered = pos - mean_pos
        r2_sum = float(np.sum(centered * centered))
        rms_cur = math.sqrt(max(r2_sum / n, 1e-18))
        log_ratio = math.log(rms_cur / max(rms_ref, 1e-12))
        excess_hi = max(0.0, log_ratio - math.log(1.18))
        excess_lo = min(0.0, log_ratio - math.log(0.85))
        scale_err = excess_hi if excess_hi > 0.0 else excess_lo
        if scale_err != 0.0:
            scale_w = cfg.w_scale * (2.4 if scale_err > 0.0 else 1.2)
            e_scale += 0.5 * scale_w * (scale_err * scale_err)
            if compute_grad:
                grad += (scale_w * scale_err / max(r2_sum, 1e-18)) * (centered - np.mean(centered, axis=0))

        # Soft radial containment beyond 0.78 around centroid (prevents outlier span blowup)
        r_nodes = np.linalg.norm(centered, axis=1)
        r_limit = 0.78
        over = r_nodes > r_limit
        if np.any(over):
            exc = r_nodes[over] - r_limit
            e_scale += 0.5 * cfg.w_scale * float(np.sum(exc * exc))
            if compute_grad:
                pull = (cfg.w_scale * exc / np.maximum(r_nodes[over], 1e-12))[:, None] * centered[over]
                grad[over] += pull

    e_edge2 = 0.0
    if cfg.w_edge2 > 0.0 and len(e2_u) > 0:
        d2 = pos[e2_v] - pos[e2_u]
        dist2 = np.linalg.norm(d2, axis=1)
        hi_lim = 1.35 * e2_target
        lo_lim = 0.45 * e2_target
        over_hi = dist2 > hi_lim
        under_lo = (dist2 < lo_lim) & (dist2 > 1e-12)
        if np.any(over_hi):
            exc_h = dist2[over_hi] - hi_lim[over_hi]
            e_edge2 += 0.5 * cfg.w_edge2 * float(np.sum(exc_h * exc_h))
        if np.any(under_lo):
            exc_l = lo_lim[under_lo] - dist2[under_lo]
            e_edge2 += 0.5 * cfg.w_edge2 * float(np.sum(exc_l * exc_l))
        if compute_grad:
            safe_d2 = np.maximum(dist2, 1e-12)
            factor = np.where(
                over_hi,
                cfg.w_edge2 * (dist2 - hi_lim) / safe_d2,
                np.where(under_lo, cfg.w_edge2 * (dist2 - lo_lim) / safe_d2, 0.0),
            )
            g2 = factor[:, None] * d2
            np.add.at(grad, e2_u, -g2)
            np.add.at(grad, e2_v, g2)

    # 7. E_mental: Mental-map anchor mu * ||x - x0||^2
    e_anchor = 0.0
    if cfg.mu > 0.0:
        disp = pos - xy0
        e_anchor = cfg.mu * float(np.sum(disp * disp))
        if compute_grad:
            grad += (2.0 * cfg.mu) * disp

    total_e = e_shape + e_sep + e_fi + e_coh + e_proj + e_scale + e_edge2 + e_anchor
    return total_e, grad, sa_all, centers


def _xy_step_v2(
    xy_norm: np.ndarray,
    xy0_norm: np.ndarray,
    members: list[np.ndarray],
    face_indices: list[int],
    edge2_indices: list[int],
    face_sets: list[set[int]],
    shared_face_pairs: list[tuple[int, int, int]],
    shared_pair_set: set[tuple[int, int]],
    min_face_areas: np.ndarray,
    edge2_target_len: np.ndarray,
    layers: np.ndarray,
    node_z_span: list[tuple[int, int] | None],
    cfg: CooptV2Config,
    med_edge_ref: float,
    rms_ref: float,
    d_min_norm: float,
    cycle_idx: int,
    step_multiplier: float = 1.0,
) -> tuple[np.ndarray, list[np.ndarray]]:
    """Run Phase-1 XY optimization with strict zero-self-crossing Armijo line search."""
    n = len(xy_norm)
    m_faces = len(face_indices)
    pos = xy_norm.copy()
    mem = [m.copy() for m in members]
    min_area = max(1e-18, min(1e-11, (0.15 * d_min_norm) ** 2))

    vert_face_deg = np.ones(n, dtype=float)
    for fi in face_indices:
        for v in mem[fi]:
            vert_face_deg[int(v)] += 1.0

    coh_ia_l, coh_ib_l, coh_w_l = [], [], []
    for a_i, b_i, shared_cnt in shared_face_pairs:
        fi, fj = face_indices[a_i], face_indices[b_i]
        dz = abs(int(layers[fi]) - int(layers[fj]))
        if dz > 0:
            ki, kj = len(mem[fi]), len(mem[fj])
            coh_ia_l.append(a_i)
            coh_ib_l.append(b_i)
            coh_w_l.append((float(shared_cnt) / math.sqrt(float(ki * kj))) * (1.0 + 0.15 * dz))
    coh_ia = np.asarray(coh_ia_l, dtype=int)
    coh_ib = np.asarray(coh_ib_l, dtype=int)
    coh_w = np.asarray(coh_w_l, dtype=float)

    if edge2_indices:
        e2_u = np.array([int(mem[ei][0]) for ei in edge2_indices], dtype=int)
        e2_v = np.array([int(mem[ei][1]) for ei in edge2_indices], dtype=int)
    else:
        e2_u = np.zeros(0, dtype=int)
        e2_v = np.zeros(0, dtype=int)

    if cfg.allow_starrize:
        for fi in face_indices:
            cur_pts = pos[mem[fi]]
            cur_valid = is_valid_face(cur_pts, min_area=min_area) and simple_ring_non_crossing(cur_pts)
            cur_reg, _ = _face_reg_area(cur_pts)
            cand = safe_starrize(mem[fi], pos, min_area=min_area)
            cand_pts = pos[cand]
            if is_valid_face(cand_pts, min_area=min_area) and simple_ring_non_crossing(cand_pts):
                cand_reg, _ = _face_reg_area(cand_pts)
                if (not cur_valid) or (not cfg.strict_starrize_improve) or (cand_reg < cur_reg - 1e-4):
                    mem[fi] = cand

    flat = _build_flat_face_arrays(mem, face_indices)
    layers_face = np.array([int(layers[fi]) for fi in face_indices], dtype=float) if m_faces else np.zeros(0, dtype=float)

    # Reference signed area orientation signs for strict zero-self-crossing line search
    if m_faces > 0:
        P0 = pos[flat.pt_vert]
        Pn0 = pos[flat.pt_next]
        sa0 = 0.5 * np.bincount(flat.pt_edge, weights=P0[:, 0] * Pn0[:, 1] - P0[:, 1] * Pn0[:, 0], minlength=m_faces)
        ref_sa_signs = np.where(sa0 >= 0.0, 1.0, -1.0)
    else:
        sa0 = np.zeros(0, dtype=float)
        ref_sa_signs = np.zeros(0, dtype=float)

    sep_margin = cfg.sep_margin_frac * med_edge_ref
    pen_margin = cfg.pen_margin_frac * med_edge_ref
    proj_margin = cfg.proj_margin_frac * max(med_edge_ref, 0.05)
    sep_tau = max(cfg.lse_tau_frac * sep_margin, 1e-4)

    precond_base = 2.0 * cfg.mu + 2.0 * cfg.w_pr * np.sqrt(vert_face_deg) + cfg.w_sep + cfg.w_scale + 1.0
    cycle_decay = (0.85 ** cycle_idx) * step_multiplier

    active: ActiveConstraints | None = None
    sa_cur = sa0
    prev_step = None
    prev_grad = None

    for step in range(cfg.inner_steps):
        if step % cfg.refresh_interval == 0 or active is None:
            active = _refresh_active_constraints_v2(
                pos=pos,
                members=mem,
                face_indices=face_indices,
                face_sets=face_sets,
                shared_pair_set=shared_pair_set,
                layers=layers,
                node_z_span=node_z_span,
                sa_all=sa_cur,
                sep_margin=sep_margin,
                pen_margin=pen_margin,
                proj_margin=proj_margin,
                fi_pillar_boost=cfg.fi_pillar_boost,
            )

        cur_e, grad, sa_cur, _ = _eval_total_xy_energy_and_grad(
            pos=pos,
            xy0=xy0_norm,
            flat=flat,
            members=mem,
            face_indices=face_indices,
            min_face_areas=min_face_areas,
            active=active,
            coh_ia=coh_ia,
            coh_ib=coh_ib,
            coh_w=coh_w,
            e2_u=e2_u,
            e2_v=e2_v,
            e2_target=edge2_target_len,
            layers_face=layers_face,
            cfg=cfg,
            med_edge_ref=med_edge_ref,
            rms_ref=rms_ref,
            sep_tau=sep_tau,
            pen_margin=pen_margin,
            proj_margin=proj_margin,
            compute_grad=True,
        )

        # Bounded dimensionless Jacobi preconditioner: normalizes extreme sliver curvature without stalling normal vertices.
        diag_h = precond_base.copy()
        if flat.m_faces > 0:
            P_c = pos[flat.pt_vert]
            Pn_c = pos[flat.pt_next]
            len_e = np.hypot(P_c[:, 0] - Pn_c[:, 0], P_c[:, 1] - Pn_c[:, 1])
            perim_c = np.bincount(flat.pt_edge, weights=len_e, minlength=flat.m_faces)
            thick_c = np.maximum(2.0 * np.abs(sa_cur) / np.maximum(perim_c, 1e-12), 1e-4)
            sliver_ratio = np.maximum(1.0, (0.12 * med_edge_ref) / thick_c)
            face_stiff = np.minimum(18.0, sliver_ratio * sliver_ratio - 1.0) * cfg.w_pr
            np.add.at(diag_h, flat.pt_vert, face_stiff[flat.pt_edge])

        desc = -(grad / diag_h[:, None])
        grad_dot_desc = float(np.sum(grad * desc))
        if not math.isfinite(grad_dot_desc) or grad_dot_desc >= -1e-15:
            break

        alpha0 = cfg.step_scale * cycle_decay
        if prev_step is not None and prev_grad is not None:
            dg = grad - prev_grad
            sy = float(np.sum(prev_step * dg))
            yy = float(np.sum(dg * (dg / diag_h[:, None])))
            if sy > 1e-12 and yy > 1e-18:
                bb_step = sy / yy
                alpha0 = float(np.clip(0.5 * alpha0 + 0.5 * bb_step, 0.4 * alpha0, 3.0 * alpha0))

        raw_step = alpha0 * desc
        norms = np.linalg.norm(raw_step, axis=1)
        max_step = cfg.max_step_frac * cycle_decay
        clamp = np.where(norms > max_step, max_step / np.maximum(norms, 1e-12), 1.0)
        base_disp = raw_step * clamp[:, None]
        if float(np.max(np.linalg.norm(base_disp, axis=1))) < 1e-10:
            break

        # Strict zero-self-crossing + Armijo backtracking line search
        accepted = False
        ls_alpha = 1.0
        slope_ref = float(np.sum(grad * base_disp))  # < 0
        for _ls in range(8):
            cand_pos = pos + ls_alpha * base_disp
            if cfg.max_disp_frac is not None and not cfg.free_init:
                delta0 = cand_pos - xy0_norm
                d0_norm = np.linalg.norm(delta0, axis=1)
                over = d0_norm > cfg.max_disp_frac
                if np.any(over):
                    cand_pos[over] = xy0_norm[over] + delta0[over] * (cfg.max_disp_frac / d0_norm[over, None])

            bad_faces = _find_invalid_faces_fast(cand_pos, flat, ref_sa_signs, min_area=min_area)
            if len(bad_faces) > 0:
                # Freeze offending face vertices on partial step or shrink alpha
                if _ls < 3:
                    bad_verts = np.unique(np.concatenate([mem[face_indices[fi]] for fi in bad_faces]))
                    cand_pos_local = cand_pos.copy()
                    cand_pos_local[bad_verts] = pos[bad_verts]
                    if len(_find_invalid_faces_fast(cand_pos_local, flat, ref_sa_signs, min_area=min_area)) == 0:
                        cand_e, _, cand_sa, _ = _eval_total_xy_energy_and_grad(
                            pos=cand_pos_local, xy0=xy0_norm, flat=flat, members=mem,
                            face_indices=face_indices, min_face_areas=min_face_areas, active=active,
                            coh_ia=coh_ia, coh_ib=coh_ib, coh_w=coh_w,
                            e2_u=e2_u, e2_v=e2_v, e2_target=edge2_target_len, layers_face=layers_face,
                            cfg=cfg, med_edge_ref=med_edge_ref, rms_ref=rms_ref,
                            sep_tau=sep_tau, pen_margin=pen_margin, proj_margin=proj_margin,
                            compute_grad=False,
                        )
                        if cand_e <= cur_e + 1e-12:
                            prev_step = cand_pos_local - pos
                            prev_grad = grad
                            pos = cand_pos_local
                            sa_cur = cand_sa
                            accepted = True
                            break
                ls_alpha *= 0.5
                continue

            cand_e, _, cand_sa, _ = _eval_total_xy_energy_and_grad(
                pos=cand_pos, xy0=xy0_norm, flat=flat, members=mem,
                face_indices=face_indices, min_face_areas=min_face_areas, active=active,
                coh_ia=coh_ia, coh_ib=coh_ib, coh_w=coh_w,
                e2_u=e2_u, e2_v=e2_v, e2_target=edge2_target_len, layers_face=layers_face,
                cfg=cfg, med_edge_ref=med_edge_ref, rms_ref=rms_ref,
                sep_tau=sep_tau, pen_margin=pen_margin, proj_margin=proj_margin,
                compute_grad=False,
            )
            if cand_e <= cur_e + 1e-4 * ls_alpha * slope_ref + 1e-12:
                prev_step = cand_pos - pos
                prev_grad = grad
                pos = cand_pos
                sa_cur = cand_sa
                accepted = True
                break
            ls_alpha *= 0.5

        if not accepted:
            prev_step = None
            prev_grad = None

    pos, mem = _repair_any_invalid_faces(pos, mem, face_indices, d_min=d_min_norm, min_area=min_area)
    return pos, mem


# ---------------------------------------------------------------------------
# Z-Step Warm-Start + Fresh Comparison
# ---------------------------------------------------------------------------

def _repair_layers_greedy(
    prev_layers: np.ndarray,
    adjacency: tuple[frozenset[int], ...] | list[set[int]],
) -> np.ndarray:
    """Repair an existing layer vector to be conflict-free on updated overlaps."""
    n = len(prev_layers)
    layers = np.asarray(prev_layers, dtype=np.int64).copy()
    if n == 0:
        return layers

    # Collect edges currently violating same-layer constraint, highest conflict degree first.
    conflicts = []
    for u in range(n):
        lu = int(layers[u])
        cnt = sum(1 for v in adjacency[u] if int(layers[v]) == lu)
        if cnt > 0:
            conflicts.append((cnt, len(adjacency[u]), u))
    conflicts.sort(reverse=True)

    for _, _, u in conflicts:
        lu = int(layers[u])
        if all(int(layers[v]) != lu for v in adjacency[u]):
            continue
        forbidden = {int(layers[v]) for v in adjacency[u]}
        c = 0
        while c in forbidden:
            c += 1
        layers[u] = c

    return z_compact(layers)


# ---------------------------------------------------------------------------
# Fast C++17-Accelerated Overlap, Topology Cache & Z-Step Warm-Start
# ---------------------------------------------------------------------------

class _TopologyWeightCache:
    """XY-invariant hyperedge incidence and overlap-weight arrays cached once per co-opt run."""

    def __init__(self, data: dict, reg: float = 1e-5):
        nodes = data["nodes"]
        hyperedges = data["hyperedges"]
        n_nodes = len(nodes)
        n_edges = len(hyperedges)
        self.n_nodes = n_nodes
        self.n_edges = n_edges
        self.reg = float(reg)

        node_indices = {node["id"]: i for i, node in enumerate(nodes)}
        incident: list[list[int]] = [[] for _ in range(n_nodes)]
        rows: list[int] = []
        cols: list[int] = []
        edge_node_sets: list[set] = []
        for ei, edge in enumerate(hyperedges):
            eset = set(edge["nodes"])
            edge_node_sets.append(eset)
            for nid in eset:
                vi = node_indices[nid]
                incident[vi].append(ei)
                rows.append(ei)
                cols.append(vi)

        self.edge_node_sets = edge_node_sets
        self.incident = tuple(tuple(e) for e in incident)
        self.degrees = np.array([len(e) for e in self.incident], dtype=np.int64)
        self.shared_vertices = np.flatnonzero(self.degrees >= 2)
        self.shared_v_to_group = {int(v): g for g, v in enumerate(self.shared_vertices.tolist())}
        self.groups = [self.incident[int(v)] for v in self.shared_vertices]
        self.incidence_edges = np.fromiter(
            (edge for group in self.groups for edge in group), dtype=int,
        )
        self.shared_degrees = self.degrees[self.shared_vertices]
        self.group_offsets = np.cumsum(self.shared_degrees) - self.shared_degrees
        self.incidence_groups = np.repeat(np.arange(len(self.groups)), self.shared_degrees)

        # Sparse O(nnz) matrix product replaces O(E^2) Python set intersections in compute_weights.
        if n_edges > 0 and rows:
            B = sparse.csr_matrix(
                (np.ones(len(rows), dtype=np.float64), (rows, cols)),
                shape=(n_edges, n_nodes),
                dtype=np.float64,
            )
            weights = (B @ B.T).toarray()
            np.fill_diagonal(weights, 0.0)
        else:
            weights = np.zeros((n_edges, n_edges), dtype=np.float64)

        regularized = weights + self.reg
        np.fill_diagonal(regularized, 0.0)
        row_sums = regularized.sum(axis=1)
        largest = 0.0
        if n_edges > 0:
            largest = max(float(np.max(np.abs(row_sums))), float(np.max(np.abs(regularized))))
        scale = 1.0 / largest if largest > 0.0 else 1.0

        pair_i, pair_j = np.triu_indices(n_edges, 1)
        self.weights = z_readonly(weights)
        self.regularized = z_readonly(regularized)
        self.row_sums = z_readonly(row_sums)
        self.pair_i = z_readonly(pair_i, int)
        self.pair_j = z_readonly(pair_j, int)
        self.pair_weights_reg = z_readonly(regularized[pair_i, pair_j])
        self.scale = float(scale)

        pw_all = self.weights[self.pair_i, self.pair_j]
        active = pw_all > 0
        self.active_pair_weights = pw_all[active]
        self.shared_weight_sum = float(self.active_pair_weights.sum())
        self.left = self.pair_i[active]
        self.right = self.pair_j[active]

        # Precompute sparse edge->groups and edge->weighted-neighbors for O(nnz) component record building
        edge_to_groups: list[list[int]] = [[] for _ in range(n_edges)]
        for g_idx, grp in enumerate(self.groups):
            for e_i in grp:
                edge_to_groups[e_i].append(g_idx)
        self.edge_to_groups = tuple(tuple(lst) for lst in edge_to_groups)

        weight_nbrs: list[list[tuple[int, float]]] = [[] for _ in range(n_edges)]
        for ea, eb, w in zip(self.left.tolist(), self.right.tolist(), self.active_pair_weights.tolist()):
            weight_nbrs[ea].append((eb, float(w)))
            weight_nbrs[eb].append((ea, float(w)))
        self.weight_nbrs = tuple(tuple(lst) for lst in weight_nbrs)


def _build_component_records_fast(obj: LayerObjective, topo_cache: _TopologyWeightCache) -> tuple[dict, ...]:
    """O(nnz) indexed builder matching `LayerObjective._build_component_records` exactly."""
    records = []
    weights = obj.problem.weights
    reg = obj.config.reg
    n = obj.problem.n
    groups = topo_cache.groups
    edge_to_groups = topo_cache.edge_to_groups
    weight_nbrs = topo_cache.weight_nbrs

    edge_to_pen: list[list[int]] = [[] for _ in range(n)]
    for p_idx, (inc_tuple, nm_tuple) in enumerate(zip(obj.pen_inc_lists, obj.pen_nm_lists)):
        for e_i in inc_tuple:
            edge_to_pen[e_i].append(p_idx)
        for e_i in nm_tuple:
            edge_to_pen[e_i].append(p_idx)

    for comp in obj.free_components:
        if len(comp) < 2:
            continue
        comp_arr = np.array(comp, dtype=np.int64)
        comp_set = set(comp)

        touched_g = sorted({g_idx for e_i in comp for g_idx in edge_to_groups[e_i]})
        shared_groups = []
        for g_idx in touched_g:
            group = groups[g_idx]
            ext = np.array([edge for edge in group if edge not in comp_set], dtype=np.int64)
            comp_in = np.array([edge for edge in group if edge in comp_set], dtype=np.int64)
            shared_groups.append((comp_in, ext, len(group)))

        internal_left, internal_right, internal_w = [], [], []
        ext_edges, ext_neighbors, ext_weights = [], [], []
        ext_w_per_edge = []
        ext_shared_weight = 0.0
        for edge in comp:
            edge_ext_w = 0.0
            for nb, w in weight_nbrs[edge]:
                if nb in comp_set:
                    if edge < nb:
                        internal_left.append(edge)
                        internal_right.append(nb)
                        internal_w.append(w)
                else:
                    edge_ext_w += w
                    ext_shared_weight += w
                    ext_edges.append(edge)
                    ext_neighbors.append(nb)
                    ext_weights.append(w)
            ext_w_per_edge.append(edge_ext_w)
        ext_shared_weight += reg * len(comp) * (n - len(comp))

        touched_p = sorted({p_idx for e_i in comp for p_idx in edge_to_pen[e_i]})
        pen_records = []
        for p_idx in touched_p:
            inc_tuple = obj.pen_inc_lists[p_idx]
            nm_tuple = obj.pen_nm_lists[p_idx]
            in_inc = any(edge in comp_set for edge in inc_tuple)
            ext_inc = np.array([e for e in inc_tuple if e not in comp_set], dtype=np.int64)
            ext_nm = np.array([e for e in nm_tuple if e not in comp_set], dtype=np.int64)
            comp_nm_count = sum(1 for e in nm_tuple if e in comp_set)
            pen_records.append((
                np.array(inc_tuple, dtype=np.int64),
                np.array(nm_tuple, dtype=np.int64),
                in_inc, ext_inc, ext_nm, comp_nm_count,
            ))

        rec = {
            "comp": comp_arr,
            "shared_groups": tuple(shared_groups),
            "int_left": np.array(internal_left, dtype=np.int64),
            "int_right": np.array(internal_right, dtype=np.int64),
            "int_w": np.array(internal_w, dtype=float),
            "ext_edge": np.array(ext_edges, dtype=np.int64),
            "ext_nb": np.array(ext_neighbors, dtype=np.int64),
            "ext_w": np.array(ext_weights, dtype=float),
            "ext_w_per_edge": np.array(ext_w_per_edge, dtype=float),
            "ext_shared_weight": ext_shared_weight,
            "pen_records": tuple(pen_records),
        }
        obj._populate_comp_proj_records(rec)
        records.append(rec)
    return tuple(records)


_ACTIVE_TOPO_CACHE: _TopologyWeightCache | None = None
_ACTIVE_LAST_PIF: dict | None = None
_ACTIVE_INTERMEDIATE_Z: bool = False


def _extract_overlaps_aligned(data: dict, *, area_tol: float | None = None) -> tuple[tuple[int, int], ...]:
    """Extract overlapping face pairs using C++17 with span-normalized `compute_area_tolerance`."""
    atol = compute_area_tolerance(data) if area_tol is None else float(area_tol)
    return extract_overlaps_fast(data, area_tol=atol)


def _build_problem_fast(
    data: dict,
    overlaps: tuple[tuple[int, int], ...],
    topo_cache: _TopologyWeightCache | None,
    reg: float = 1e-5,
) -> ZProblem:
    if topo_cache is None or topo_cache.n_edges != len(data.get("hyperedges", [])) or topo_cache.reg != reg:
        return prepare_problem(data, reg=reg, overlaps=overlaps)
    n = topo_cache.n_edges
    adjacency: list[set[int]] = [set() for _ in range(n)]
    for i, j in overlaps:
        adjacency[i].add(j)
        adjacency[j].add(i)
    return ZProblem(
        data,
        n,
        overlaps,
        z_readonly(overlaps, int).reshape(-1, 2),
        tuple(frozenset(a) for a in adjacency),
        topo_cache.weights,
        topo_cache.regularized,
        topo_cache.row_sums,
        topo_cache.pair_i,
        topo_cache.pair_j,
        topo_cache.pair_weights_reg,
        topo_cache.scale,
        topo_cache.reg,
        "fast",
    )


def _build_fast_layer_objective(
    problem: ZProblem,
    z_cfg: LayerConfig,
    *,
    proj_cap: int,
    native_library: Path | None,
    topo_cache: _TopologyWeightCache | None,
) -> tuple[LayerObjective, dict | None]:
    """Build a genuine LayerObjective instance accelerated by C++17 geometry & projection kernels."""
    global _ACTIVE_LAST_PIF
    if topo_cache is None or not is_coopt_native_available(auto_build=False):
        obj = LayerObjective(
            problem,
            z_cfg,
            proj_cap=proj_cap,
            native_library=native_library,
        )
        return obj, None

    packed = _pack_faces_from_data(problem.data)
    if packed is None:
        obj = LayerObjective(problem, z_cfg, proj_cap=proj_cap, native_library=native_library)
        return obj, None
    x, y, fo, fn, fe = packed

    area_tol = compute_area_tolerance(problem.data)
    pif = point_in_faces_native(x, y, fo, fn, area_tol=area_tol, auto_build=False)
    _ACTIVE_LAST_PIF = pif

    obj = LayerObjective.__new__(LayerObjective)
    obj.problem = problem
    obj.config = z_cfg
    obj.penetration_mode = z_cfg.penetration_mode
    obj.proj_weight = float(z_cfg.proj_weight)
    obj.proj_mode = z_cfg.proj_mode
    obj.proj_scale = (0.25 * obj.proj_weight) if obj.proj_mode == "4dir" else obj.proj_weight
    obj._native_library = native_library

    obj.incident = topo_cache.incident
    obj.degrees = topo_cache.degrees
    obj.shared_vertices = topo_cache.shared_vertices
    obj.incidence_edges = topo_cache.incidence_edges
    obj.group_offsets = topo_cache.group_offsets
    obj.shared_degrees = topo_cache.shared_degrees
    obj.incidence_groups = topo_cache.incidence_groups

    obj.pair_weights = topo_cache.active_pair_weights
    obj.shared_weight_sum = topo_cache.shared_weight_sum
    obj.left = topo_cache.left
    obj.right = topo_cache.right
    obj.quadratic_factor = 2.0 * problem.scale * {
        "pillar": 0.0,
        "squared": 1.0,
        "hybrid": z_cfg.alpha,
        "degree-span": 0.0,
    }[z_cfg.objective]
    obj.use_pillars = z_cfg.objective != "squared"
    obj.degree_factor = z_cfg.beta if z_cfg.objective == "degree-span" else 0.0

    obj.constrained = tuple(i for i, neighbors in enumerate(problem.adjacency) if neighbors)
    obj.constrained_degrees = [
        sum(bool(problem.adjacency[edge]) for edge in edges) for edges in obj.incident
    ]
    obj.free_components = obj._free_components()
    obj.coordinate_groups = [[] for _ in range(problem.n)]
    for group in topo_cache.groups:
        for edge in group:
            if not problem.adjacency[edge]:
                others = np.array([member for member in group if member != edge], dtype=int)
                obj.coordinate_groups[edge].append(others)

    # Populate face_areas & N(v) nonmember faces from C++17 point_in_faces_native
    face_areas_full = np.zeros(problem.n, dtype=float)
    if len(fe) > 0:
        face_areas_full[fe] = pif["face_areas"]
    obj.face_areas = face_areas_full

    nodes = problem.data["nodes"]
    by_node_nm: dict[int, list[int]] = {}
    sn = pif["strict_node"]
    sf = pif["strict_face"]
    shared_map = topo_cache.shared_v_to_group
    if len(sn) > 0:
        for v_idx, f_idx in zip(sn.tolist(), sf.tolist()):
            if v_idx in shared_map:
                eid = int(fe[f_idx])
                if face_areas_full[eid] > area_tol:
                    by_node_nm.setdefault(v_idx, []).append(eid)

    obj.nonmember_faces = {}
    pen_groups: list[int] = []
    pen_inc_lists: list[tuple[int, ...]] = []
    pen_nm_lists: list[tuple[int, ...]] = []
    for group_pos, node_idx in enumerate(obj.shared_vertices.tolist()):
        raw_nms = by_node_nm.get(node_idx)
        if not raw_nms:
            continue
        inc_set = set(obj.incident[node_idx])
        nonmembers = tuple(sorted({eid for eid in raw_nms if eid not in inc_set}))
        if nonmembers:
            obj.nonmember_faces[nodes[node_idx]["id"]] = nonmembers
            pen_groups.append(group_pos)
            pen_inc_lists.append(obj.incident[node_idx])
            pen_nm_lists.append(nonmembers)

    obj.penetration_groups = np.array(pen_groups, dtype=np.int64)
    obj.pen_inc_lists = tuple(pen_inc_lists)
    obj.pen_nm_lists = tuple(pen_nm_lists)
    if pen_nm_lists:
        lengths = np.array([len(nm) for nm in pen_nm_lists], dtype=np.int64)
        obj.pen_group_pos = np.repeat(np.arange(len(pen_nm_lists), dtype=np.int64), lengths)
        obj.pen_nonmember_edges = np.fromiter(
            (edge for nm in pen_nm_lists for edge in nm), dtype=np.int64,
        )
    else:
        obj.pen_group_pos = np.empty(0, dtype=np.int64)
        obj.pen_nonmember_edges = np.empty(0, dtype=np.int64)

    obj.pen_incident_updates = [[] for _ in range(problem.n)]
    obj.pen_nonmember_updates = [[] for _ in range(problem.n)]
    for inc_tuple, nm_tuple in zip(obj.pen_inc_lists, obj.pen_nm_lists, strict=True):
        nm_arr = np.array(nm_tuple, dtype=np.int64)
        inc_arr = np.array(inc_tuple, dtype=np.int64)
        for edge in inc_tuple:
            if not problem.adjacency[edge]:
                others = np.array([m for m in inc_tuple if m != edge], dtype=np.int64)
                obj.pen_incident_updates[edge].append((others, nm_arr))
        for edge in nm_tuple:
            if not problem.adjacency[edge]:
                obj.pen_nonmember_updates[edge].append(inc_arr)

    # Precompute projection penalty tables and CSR adjacency in C++17 when proj_weight > 0
    obj.proj_cap = 0
    obj.proj_offset = 0
    obj.proj_a = np.empty(0, dtype=np.int64)
    obj.proj_b = np.empty(0, dtype=np.int64)
    obj.proj_table = np.zeros((0, 1), dtype=np.int32)
    obj.proj_rows = np.empty(0, dtype=np.int64)
    obj.proj_adj_offsets = np.zeros(problem.n + 1, dtype=np.int32)
    obj.proj_adj_neighbors = np.empty(0, dtype=np.int32)
    obj.proj_adj_row = np.empty(0, dtype=np.int32)
    obj.proj_adj_is_left = np.empty(0, dtype=np.int32)
    obj._proj_adj_slices = []

    if obj.proj_weight > 0.0:
        cap_eff = max(1, int(proj_cap))
        pa, pb, tbl, off, adj_off, adj_nbr, adj_row, adj_isl = build_projection_tables_native(
            x, y, fo, fn, fe, problem.n,
            cap=cap_eff,
            proj_mode=obj.proj_mode,
            area_eps=1e-12,
            auto_build=False,
        )
        obj.proj_cap = cap_eff
        obj.proj_a = pa
        obj.proj_b = pb
        obj.proj_table = tbl
        obj.proj_offset = off
        obj.proj_rows = np.arange(len(pa), dtype=np.int64)
        obj.proj_adj_offsets = adj_off
        obj.proj_adj_neighbors = adj_nbr
        obj.proj_adj_row = adj_row
        obj.proj_adj_is_left = adj_isl
        obj._proj_adj_slices = [
            (
                adj_nbr[adj_off[i]:adj_off[i + 1]],
                adj_row[adj_off[i]:adj_off[i + 1]],
                adj_isl[adj_off[i]:adj_off[i + 1]],
            )
            for i in range(problem.n)
        ]

    obj._component_records = _build_component_records_fast(obj, topo_cache)
    return obj, pif


def _create_native_z_search(objective: LayerObjective, z_cfg: LayerConfig, native_library: Path | None):
    use_native = (
        native_library is not None
        and native_library.is_file()
        and z_cfg.max_iterations <= 2_147_483_647
    )
    native = None
    native_v2 = False
    if use_native:
        if _supports_v3_native(native_library):
            native = NativeSearchV3(objective, ("move", "kempe", "swap", "shift"), native_library)
            native_v2 = True
        elif _supports_v2_native(native_library):
            if z_cfg.proj_weight > 0.0 or z_cfg.penetration_mode != "inclusive":
                use_native = False
            else:
                native = NativeSearchV2(objective, ("move", "kempe", "swap", "shift"), native_library)
                native_v2 = True
        else:
            if z_cfg.proj_weight > 0.0 or z_cfg.gamma > 0.0:
                use_native = False
            else:
                native = NativeSearch(objective, ("move", "kempe", "swap", "shift"), native_library)
    return native, native_v2, use_native


def _run_z_on_objective(
    problem: ZProblem,
    objective: LayerObjective,
    init_layers: np.ndarray,
    cap: int,
    z_cfg: LayerConfig,
    native_library: Path | None,
    *,
    is_warm_start: bool,
    seed_offset: int = 0,
    native_bundle: tuple | None = None,
) -> tuple[dict, np.ndarray, dict]:
    """Run one Z search pass on a prepared `(problem, objective)` with post-setup deadline."""
    started_at = time.perf_counter()
    if native_bundle is None:
        native, native_v2, use_native = _create_native_z_search(objective, z_cfg, native_library)
    else:
        native, native_v2, use_native = native_bundle
    search_started_at = time.perf_counter()
    time_origin = search_started_at if getattr(z_cfg, "budget_mode", "total") == "search" else started_at
    deadline = time_origin + z_cfg.time_budget if z_cfg.time_budget > 0.0 else None

    rng = random.Random(z_cfg.seed + seed_offset)
    budget = z_cfg.max_iterations if z_cfg.method == "anneal" else 0
    if native is None:
        best_layers, stage = z_search_stage(
            objective, init_layers, cap, budget, 0, rng, time_origin, deadline, is_warm_start=is_warm_start,
        )
    elif native_v2:
        best, stats, value, timed_out = native.run(
            init_layers, cap, budget, 0, rng, time_origin, deadline, is_warm_start=is_warm_start,
        )
        best_layers, stage = z_finish_stage(
            objective, init_layers, best, value, cap, budget, deadline, stats, timed_out,
        )
    else:
        best, stats, value, timed_out = native.run(
            init_layers, cap, budget, 0, rng, time_origin, deadline,
        )
        best_layers, stage = z_finish_stage(
            objective, init_layers, best, value, cap, budget, deadline, stats, timed_out,
        )

    z_inverted = False
    if z_cfg.should_z_align(stage["iterations"]):
        aligned, z_inverted = align_layers_z(problem, best_layers, face_areas=objective.face_areas)
        if z_inverted:
            z_check_layout(problem, aligned, cap)
            aligned_metrics = objective.metrics(aligned)
            aligned_val = objective.reported_value(aligned_metrics)
            if math.isclose(aligned_val, stage["optimized_value"], rel_tol=1e-10, abs_tol=1e-8):
                best_layers = aligned
                stage["layers"] = aligned.tolist()
                stage["metrics"] = aligned_metrics
                stage["optimized_value"] = aligned_val

    output = {
        "nodes": problem.data["nodes"],
        "hyperedges": [
            {**edge, "layer": int(layer)} for edge, layer in zip(problem.data["hyperedges"], best_layers.tolist())
        ],
        "overlaps": problem.overlaps,
    }
    report = {
        "backend": "native" if use_native else "python",
        "warm_started": bool(is_warm_start),
        "z_inverted": z_inverted,
        "iterations": int(stage["iterations"]),
        "sa_iterations": int(stage["iterations"]),
        "termination_reason": stage["termination_reason"],
        "optimized_value": stage["optimized_value"],
        "metrics": stage["metrics"],
        "elapsed_seconds": time.perf_counter() - started_at,
    }
    return output, best_layers, report


def _run_z_warm_start_candidate(
    data: dict,
    overlaps: tuple[tuple[int, int], ...],
    prev_layers: np.ndarray,
    z_cfg: LayerConfig,
    native_library: Path | None,
) -> tuple[dict, dict] | None:
    """Run Z annealing starting from the lower-K of repaired previous layers and fast C++ DSatur."""
    problem = _build_problem_fast(data, overlaps, _ACTIVE_TOPO_CACHE, reg=z_cfg.reg)
    repaired = _repair_layers_greedy(prev_layers, problem.adjacency)
    warm_cap = max(1, int(repaired.max()) + 1)
    dsatur_layers = dsatur_coloring_native(problem.n, overlaps, auto_build=False)
    dsatur_cap = max(1, int(dsatur_layers.max()) + 1)
    if dsatur_cap < warm_cap:
        init_layers = dsatur_layers
        cap = dsatur_cap
        is_warm = False
    else:
        init_layers = repaired
        cap = warm_cap
        is_warm = True
    objective, _ = _build_fast_layer_objective(
        problem, z_cfg, proj_cap=cap, native_library=native_library, topo_cache=_ACTIVE_TOPO_CACHE,
    )
    output, _, report = _run_z_on_objective(
        problem, objective, init_layers, cap, z_cfg, native_library,
        is_warm_start=is_warm, seed_offset=101 if is_warm else 0,
    )
    return output, report


def _solve_z_with_warm_start(
    data: dict,
    overlaps: tuple[tuple[int, int], ...],
    prev_layers: np.ndarray | None,
    z_cfg: LayerConfig,
    native_library: Path | None,
) -> tuple[dict, np.ndarray, dict, str]:
    """Compare fresh Z solve and warm-started Z solve on a shared objective; return the strictly better one."""
    problem = _build_problem_fast(data, overlaps, _ACTIVE_TOPO_CACHE, reg=z_cfg.reg)
    dsatur_layers = dsatur_coloring_native(problem.n, overlaps, auto_build=False)
    dsatur_cap = max(1, int(dsatur_layers.max()) + 1)

    if prev_layers is None:
        objective, _ = _build_fast_layer_objective(
            problem, z_cfg, proj_cap=dsatur_cap, native_library=native_library, topo_cache=_ACTIVE_TOPO_CACHE,
        )
        out_f, layers_f, rep_f = _run_z_on_objective(
            problem, objective, dsatur_layers, dsatur_cap, z_cfg, native_library,
            is_warm_start=False, seed_offset=0,
        )
        return out_f, layers_f, rep_f, "fresh"

    repaired = _repair_layers_greedy(prev_layers, problem.adjacency)
    warm_cap = max(1, int(repaired.max()) + 1)

    # On intermediate cycles, skip redundant fresh search when repaired warm-start already matches or beats DSatur K
    if _ACTIVE_INTERMEDIATE_Z and warm_cap <= dsatur_cap:
        objective, _ = _build_fast_layer_objective(
            problem, z_cfg, proj_cap=warm_cap, native_library=native_library, topo_cache=_ACTIVE_TOPO_CACHE,
        )
        out_w, layers_w, rep_w = _run_z_on_objective(
            problem, objective, repaired, warm_cap, z_cfg, native_library,
            is_warm_start=True, seed_offset=101,
        )
        return out_w, layers_w, rep_w, "warm_start"

    # Build ONE shared objective and ONE native search harness for both fresh & warm-start
    shared_cap = max(dsatur_cap, warm_cap)
    objective, _ = _build_fast_layer_objective(
        problem, z_cfg, proj_cap=shared_cap, native_library=native_library, topo_cache=_ACTIVE_TOPO_CACHE,
    )
    half_budget = max(0.20, 0.5 * z_cfg.time_budget) if z_cfg.time_budget > 0.0 else 0.0
    if z_cfg.max_iterations >= 1000:
        fresh_iters = z_cfg.max_iterations // 2
        warm_iters = z_cfg.max_iterations - fresh_iters
    elif z_cfg.max_iterations > 0:
        fresh_iters = max(1, z_cfg.max_iterations // 2)
        warm_iters = max(0, z_cfg.max_iterations - fresh_iters)
    else:
        fresh_iters = 0
        warm_iters = 0
    cfg_fresh = LayerConfig(**{**asdict(z_cfg), "time_budget": half_budget, "max_iterations": fresh_iters})
    cfg_warm = LayerConfig(**{**asdict(z_cfg), "time_budget": half_budget, "max_iterations": warm_iters})
    native_bundle = _create_native_z_search(objective, cfg_fresh, native_library)

    out_f, layers_f, rep_f = _run_z_on_objective(
        problem, objective, dsatur_layers, dsatur_cap, cfg_fresh, native_library,
        is_warm_start=False, seed_offset=0, native_bundle=native_bundle,
    )
    val_f = float(rep_f["optimized_value"])

    out_w, layers_w, rep_w = _run_z_on_objective(
        problem, objective, repaired, warm_cap, cfg_warm, native_library,
        is_warm_start=True, seed_offset=101, native_bundle=native_bundle,
    )
    val_w = float(rep_w["optimized_value"])
    total_iters = int(rep_f.get("iterations", 0)) + int(rep_w.get("iterations", 0))
    for rep_item in (rep_f, rep_w):
        rep_item["total_z_iterations"] = total_iters
        rep_item["fresh_iterations"] = int(rep_f.get("iterations", 0))
        rep_item["warm_iterations"] = int(rep_w.get("iterations", 0))

    if z_better(layers_w, val_w, layers_f, val_f):
        return out_w, layers_w, rep_w, "warm_start"
    return out_f, layers_f, rep_f, "fresh"


# ---------------------------------------------------------------------------
# Metrics, Verification & Data Assembly
# ---------------------------------------------------------------------------

def _build_data_from_xy(template_data: dict, xy: np.ndarray, members: list[np.ndarray]) -> dict:
    ids = [n["id"] for n in template_data["nodes"]]
    xs = xy[:, 0].tolist()
    ys = xy[:, 1].tolist()
    out_nodes = [
        {**node, "x": float(xs[i]), "y": float(ys[i])}
        for i, node in enumerate(template_data["nodes"])
    ]

    out_edges = []
    for edge, mem in zip(template_data["hyperedges"], members):
        new_edge = {k: v for k, v in edge.items() if k != "layer"}
        new_nodes = [ids[v] for v in mem.tolist()]
        orig_nodes = edge["nodes"]
        if len(new_nodes) != len(orig_nodes) or (
            set(new_nodes) != set(orig_nodes) or (len(set(orig_nodes)) != len(orig_nodes) and Counter(new_nodes) != Counter(orig_nodes))
        ):
            raise ValueError(f"Membership changed for hyperedge {edge['id']}")
        new_edge["nodes"] = new_nodes
        out_edges.append(new_edge)

    out = {k: copy.deepcopy(v) for k, v in template_data.items() if k not in ("nodes", "hyperedges", "overlaps")}
    out["nodes"] = out_nodes
    out["hyperedges"] = out_edges
    return out


def compute_false_inclusions(data: dict) -> dict[str, int]:
    nodes = data["nodes"]
    if not nodes or not data.get("hyperedges"):
        return {"contains": 0, "covers": 0}
    if is_coopt_native_available(auto_build=False):
        packed = _pack_faces_from_data(data)
        if packed is not None:
            x, y, fo, fn, fe = packed
            if len(fe) == 0:
                return {"contains": 0, "covers": 0}
            pif = point_in_faces_native(x, y, fo, fn, area_tol=0.0, auto_build=False)
            return {"contains": int(pif["contains_count"]), "covers": int(pif["covers_count"])}

    xy = {n["id"]: (n["x"], n["y"]) for n in nodes}
    node_ids = [n["id"] for n in nodes]
    points = [Point(n["x"], n["y"]) for n in nodes]

    polygons = []
    member_sets = []
    for edge in data["hyperedges"]:
        if len(edge["nodes"]) < 3:
            continue
        geom = Polygon([xy[nid] for nid in edge["nodes"]])
        if not geom.is_valid:
            geom = geom.buffer(0)
        if not geom.is_empty:
            polygons.append(geom)
            member_sets.append(set(edge["nodes"]))

    if not polygons or not points:
        return {"contains": 0, "covers": 0}
    pt_tree = STRtree(points)
    contains_cnt = 0
    for p_idx, n_idx in pt_tree.query(polygons, predicate="contains").T:
        if node_ids[int(n_idx)] not in member_sets[int(p_idx)]:
            contains_cnt += 1
    covers_cnt = 0
    for p_idx, n_idx in pt_tree.query(polygons, predicate="covers").T:
        if node_ids[int(n_idx)] not in member_sets[int(p_idx)]:
            covers_cnt += 1
    return {"contains": int(contains_cnt), "covers": int(covers_cnt)}


def compute_mental_map_metrics(xy_ref: np.ndarray, xy_new: np.ndarray) -> dict:
    n = len(xy_ref)
    lo_r, hi_r = xy_ref.min(axis=0), xy_ref.max(axis=0)
    ref_span = max(float(hi_r[0] - lo_r[0]), float(hi_r[1] - lo_r[1]), 1e-12)
    p5, p95 = np.percentile(xy_ref, [5, 95], axis=0)
    ref_core_span = max(float(p95[0] - p5[0]), float(p95[1] - p5[1]), 1e-12)

    disp = np.linalg.norm(xy_new - xy_ref, axis=1)
    disp_norm = disp / ref_span
    disp_core = disp / ref_core_span

    knn_stats = {}
    if n > 1:
        t_ref = cKDTree(xy_ref)
        t_new = cKDTree(xy_new)
        for k in (5, 10):
            keff = min(k, n - 1)
            idx_ref = t_ref.query(xy_ref, k=keff + 1)[1][:, 1:]
            idx_new = t_new.query(xy_new, k=keff + 1)[1][:, 1:]
            matches = 0.0
            for i in range(n):
                matches += len(set(idx_ref[i].tolist()) & set(idx_new[i].tolist())) / float(keff)
            knn_stats[f"knn_preservation_k{k}"] = float(matches / n)
    else:
        knn_stats = {"knn_preservation_k5": 1.0, "knn_preservation_k10": 1.0}

    try:
        _, _, disparity = procrustes(xy_ref, xy_new)
        proc_disparity = float(disparity)
    except Exception:
        proc_disparity = 1.0

    return {
        "ref_span": ref_span,
        "ref_core_span": ref_core_span,
        "displacement_abs": {
            "max": float(np.max(disp)),
            "p95": float(np.percentile(disp, 95)),
            "mean": float(np.mean(disp)),
            "median": float(np.median(disp)),
        },
        "displacement_norm_span": {
            "max": float(np.max(disp_norm)),
            "p95": float(np.percentile(disp_norm, 95)),
            "mean": float(np.mean(disp_norm)),
            "median": float(np.median(disp_norm)),
        },
        "displacement_norm_core_span": {
            "max": float(np.max(disp_core)),
            "p95": float(np.percentile(disp_core, 95)),
            "mean": float(np.mean(disp_core)),
            "median": float(np.median(disp_core)),
        },
        **knn_stats,
        "procrustes_disparity": proc_disparity,
    }


def verify_same_layer_zero_overlaps(layout: dict) -> dict:
    """Verify polygon validity, pinch/degeneracy absence, and zero same-layer overlaps."""
    nodes_by_id, nodes, edges = _validate_payload_references(layout)
    span = compute_xy_span_raw(layout)
    area_tol = compute_area_tolerance(layout, span=span)
    coord_tol = compute_coord_tolerance(layout, span=span)

    if not nodes:
        return {
            "face_count": 0,
            "invalid_faces": 0,
            "degenerate_faces": 0,
            "pinched_faces": 0,
            "non_crossing_faces": 0,
            "same_layer_overlap_violations": 0,
            "sample_violations": [],
            "area_tolerance": area_tol,
            "coord_tolerance": coord_tol,
            "empty_input": True,
        }

    by_layer: dict[int, list[tuple[int, Polygon]]] = {}
    invalid_faces = 0
    degenerate_faces = 0
    pinched_faces = 0
    non_crossing_ok = 0
    face_count = 0

    for ei, edge in enumerate(edges):
        raw_nodes = edge.get("nodes", [])
        if len(set(raw_nodes)) < 3:
            continue
        face_count += 1
        is_pinched, _ = detect_pinched_or_degenerate_ring(nodes_by_id, edge, coord_eps=coord_tol)
        if is_pinched:
            pinched_faces += 1

        pts = np.asarray([(float(nodes_by_id[nid]["x"]), float(nodes_by_id[nid]["y"])) for nid in raw_nodes], dtype=float)
        poly = Polygon(pts)
        area = abs(float(signed_area(pts)))
        poly_area = float(poly.area) if (poly.is_valid and not poly.is_empty) else 0.0
        is_degen = is_pinched or (area <= area_tol) or (poly_area <= area_tol)
        is_nc = (not is_pinched) and simple_ring_non_crossing(pts)
        is_valid = (
            (not is_pinched)
            and bool(poly.is_valid)
            and (not poly.is_empty)
            and (poly_area > area_tol)
            and (area > area_tol)
            and is_nc
        )
        if not is_valid:
            invalid_faces += 1
        if is_degen:
            degenerate_faces += 1
        if is_nc:
            non_crossing_ok += 1

        layer = int(edge.get("layer", 0))
        geom = poly if poly.is_valid else poly.buffer(0)
        if geom is not None and not geom.is_empty and geom.area > area_tol:
            by_layer.setdefault(layer, []).append((ei, geom))

    violations = []
    for layer, items in by_layer.items():
        if len(items) < 2:
            continue
        polys = np.asarray([p for _, p in items], dtype=object)
        left, right = STRtree(polys).query(polys, predicate="intersects")
        keep = left < right
        left, right = left[keep], right[keep]
        if not len(left):
            continue
        areas = shapely.area(shapely.intersection(polys[left], polys[right]))
        hits = np.flatnonzero(areas > area_tol)
        for k in hits:
            a, b = int(left[k]), int(right[k])
            violations.append((layer, items[a][0], items[b][0], float(areas[k])))

    return {
        "face_count": face_count,
        "invalid_faces": invalid_faces,
        "degenerate_faces": degenerate_faces,
        "pinched_faces": pinched_faces,
        "non_crossing_faces": non_crossing_ok,
        "same_layer_overlap_violations": len(violations),
        "sample_violations": violations[:5],
        "area_tolerance": area_tol,
        "coord_tolerance": coord_tol,
        "empty_input": False,
    }


def _compute_topo_bounds_fast(
    edges: list[dict],
    overlaps: tuple[tuple[int, int], ...],
    *,
    clique_time_limit_s: float = 0.05,
) -> dict:
    """Compute XY-independent topological lower bounds and DSatur upper bound cleanly."""
    from collections import defaultdict
    from itertools import combinations

    n_edges = len(edges)
    face_edge_indices = [idx for idx, e in enumerate(edges) if len(set(e["nodes"])) >= 3]
    face_member_sets = {idx: set(edges[idx]["nodes"]) for idx in face_edge_indices}

    topo_ge3_pairs: list[tuple[int, int]] = []
    for pos_i in range(len(face_edge_indices)):
        ei = face_edge_indices[pos_i]
        mi = face_member_sets[ei]
        for pos_j in range(pos_i + 1, len(face_edge_indices)):
            ej = face_edge_indices[pos_j]
            if len(mi & face_member_sets[ej]) >= 3:
                topo_ge3_pairs.append((ei, ej))

    topo_clq = exact_or_bounded_clique(n_edges, topo_ge3_pairs, time_limit_s=clique_time_limit_s) if face_edge_indices else {
        "clique_size": 0, "witness_indices": [], "is_exact": True
    }

    pair_to_edges: dict[tuple, list[int]] = defaultdict(list)
    for ei in face_edge_indices:
        verts = sorted(face_member_sets[ei], key=lambda v: (str(type(v)), str(v)))
        for u, v in combinations(verts, 2):
            pair_to_edges[(u, v)].append(ei)

    bundles_ge3 = []
    for (u, v), e_list in pair_to_edges.items():
        q = len(e_list)
        if q >= 3:
            bundles_ge3.append({"u": u, "v": v, "q": q, "lower_bound": (q + 1) // 2})
    max_q_ge3 = max((b["q"] for b in bundles_ge3), default=0)
    bundle_lb = (max_q_ge3 + 1) // 2 if max_q_ge3 >= 3 else (1 if face_edge_indices else 0)

    oliver_diag = diagnose_oliver_forbidden_structures(
        face_edge_indices, face_member_sets, edges, topo_ge3_pairs, bundles_ge3, sample_limit=5,
    )
    combined_topo_lb = max(
        int(topo_clq["clique_size"]),
        int(bundle_lb),
        int(oliver_diag["oliver_min_layers_lb"]),
    )
    edge_sets = [set(e["nodes"]) for e in edges]
    ov_ge1 = [(a, b) for a, b in overlaps if len(edge_sets[a] & edge_sets[b]) >= 1]
    ds_all = dsatur_coloring_native(n_edges, overlaps, auto_build=False)
    ds_ge1 = dsatur_coloring_native(n_edges, ov_ge1, auto_build=False)
    actual_k = len({int(e.get("layer", 0)) for e in edges}) if edges else 0
    return {
        "summary": {
            "xy_dsatur_K_all": int(ds_all.max()) + 1 if len(ds_all) else 0,
            "xy_dsatur_K_ge1": int(ds_ge1.max()) + 1 if len(ds_ge1) else 0,
            "topo_omega_ge3": int(topo_clq["clique_size"]),
            "topo_omega_ge3_is_exact": bool(topo_clq["is_exact"]),
            "bundle_lower_bound": int(bundle_lb),
            "oliver_min_layers_lb": int(oliver_diag["oliver_min_layers_lb"]),
            "strangled_vertex_count": int(oliver_diag["strangled_vertex_candidate_count"]),
            "strangled_hyperedge_count": int(oliver_diag["strangled_hyperedge_candidate_count"]),
            "combined_topo_lower_bound": int(combined_topo_lb),
            "actual_K": actual_k,
        },
        "oliver_forbidden_diagnosis": oliver_diag,
    }


def evaluate_25d_layout(
    layout: dict,
    solver_report: dict,
    xy_input_ref: np.ndarray,
    xy_raw_ref: np.ndarray,
    *,
    raw_payload: dict | None = None,
    unified_eval: str = "auto",
    pre_overlaps: tuple[tuple[int, int], ...] | None = None,
) -> dict:
    prob = PolygonProblem(layout)
    xy = prob.initial
    shape = measure(prob, xy, reorder=False)
    faces = face_metrics(prob, xy, reorder=False)
    regs = [f["regularity_ratio"] for f in faces]
    min_angles = [interior_min_angle_degrees(xy[prob.members[f]]) for f in prob.faces]
    acute_lt15 = sum(1 for a in min_angles if a < 15.0)
    fi_counts = compute_false_inclusions(layout)

    overlaps = pre_overlaps if pre_overlaps is not None else _extract_overlaps_aligned(layout)
    edge_sets = [set(e["nodes"]) for e in layout["hyperedges"]]
    ov_0 = sum(1 for a, b in overlaps if len(edge_sets[a] & edge_sets[b]) == 0)
    ov_1 = sum(1 for a, b in overlaps if len(edge_sets[a] & edge_sets[b]) == 1)
    ov_2 = sum(1 for a, b in overlaps if len(edge_sets[a] & edge_sets[b]) == 2)
    ov_3p = sum(1 for a, b in overlaps if len(edge_sets[a] & edge_sets[b]) >= 3)
    bounds = overlap_bounds(len(layout["hyperedges"]), overlaps)

    lo, hi = xy.min(axis=0), xy.max(axis=0)
    xy_span = max(float(hi[0] - lo[0]), float(hi[1] - lo[1]))
    verif = verify_same_layer_zero_overlaps(layout)
    sm = solver_report["metrics"]

    eff_unified = unified_eval
    if eff_unified == "auto":
        eff_unified = "full" if len(prob.faces) <= 500 else "fast"

    unified_block: dict | None = None
    proj4_med_fp: float | None = None
    proj4_core_fp: float | None = None
    bounds_summary: dict | None = None
    scales_info: dict | None = None

    if eff_unified == "full":
        unified_block = evaluate_layout_unified(layout, ref_payload=raw_payload)
        u_m3 = unified_block["metrics_3d"]
        proj4_med_fp = float(u_m3["proj4_median_edge_mean_fp"])
        proj4_core_fp = float(u_m3["proj4_core_q5_95_mean_fp"])
        bounds_summary = unified_block["bounds_diagnosis"]["summary"]
        scales_info = unified_block["proj4_detail"]["scales"]
    elif eff_unified == "fast":
        scales_info = compute_xy_scales(layout)
        med_res = compute_4dir_fp_tp_for_z_step(
            layout,
            z_step_world=scales_info["z_step_world_median_edge"],
            norm_scale=scales_info["median_edge_length"],
            center=scales_info["median_edge_center"],
        )
        core_res = compute_4dir_fp_tp_for_z_step(
            layout,
            z_step_world=scales_info["z_step_world_core_q5_95"],
            norm_scale=scales_info["core_span_q5_95"],
            center=scales_info["core_center_q5_95"],
        )
        fast_bounds = _compute_topo_bounds_fast(layout["hyperedges"], overlaps, clique_time_limit_s=0.05)
        proj4_med_fp = float(med_res["mean_fp"])
        proj4_core_fp = float(core_res["mean_fp"])
        bounds_summary = fast_bounds["summary"]
        unified_block = {
            "mode": "fast",
            "metrics_3d": {
                "K": int(sm["used_layer_count"]),
                "B": float(sm["pillar_length"]),
                "P_inclusive": int(sm.get("pillar_penetration_count", 0)),
                "P_strict": int(sm.get("strict_interior_penetration_count", 0)),
                "overlaps_total": len(overlaps),
                "overlaps_0_shared": ov_0,
                "overlaps_ge1_shared": len(overlaps) - ov_0,
                "proj4_span_mean_fp": float(sm.get("proj35_4dir_mean_fp", sm.get("proj35_penalty", 0.0))),
                "proj4_median_edge_mean_fp": proj4_med_fp,
                "proj4_median_edge_max_fp": int(med_res["max_fp"]),
                "proj4_median_edge_mean_tp": float(med_res["mean_tp"]),
                "proj4_core_q5_95_mean_fp": proj4_core_fp,
                "proj4_core_q5_95_max_fp": int(core_res["max_fp"]),
                "proj4_core_q5_95_mean_tp": float(core_res["mean_tp"]),
            },
            "proj4_detail": {
                "scales": scales_info,
                "median_edge": med_res,
                "core_q5_95": core_res,
            },
            "bounds_diagnosis": fast_bounds,
        }

    return {
        "metrics_3d": {
            "K": int(sm["used_layer_count"]),
            "B_pillar_length": float(sm["pillar_length"]),
            "P_penetration_inclusive": int(sm.get("pillar_penetration_count", 0)),
            "P_penetration_strict": int(sm.get("strict_interior_penetration_count", 0)),
            "proj35_4dir_mean_fp": float(sm.get("proj35_4dir_mean_fp", sm.get("proj35_penalty", 0.0))),
            "proj4_median_edge_mean_fp": proj4_med_fp,
            "proj4_core_q5_95_mean_fp": proj4_core_fp,
            "top5_constrained_hub_mean_span": sm.get("top5_constrained_hub_mean_span"),
            "l2_scaled_qp": float(sm.get("l2_scaled_qp", 0.0)),
            "overlap_violation_count": int(sm.get("overlap_violation_count", 0)),
            "backend": solver_report.get("backend"),
        },
        "overlaps": {
            "total": len(overlaps),
            "shared_0": ov_0,
            "shared_1": ov_1,
            "shared_2": ov_2,
            "shared_ge3": ov_3p,
            "clique_lower_bound": bounds["clique_lower_bound"],
            "dsatur_upper_bound": bounds["dsatur_upper_bound"],
        },
        "bounds_summary": bounds_summary,
        "scales": scales_info,
        "metrics_2d": {
            "xy_span": xy_span,
            "face_count": len(prob.faces),
            "invalid_faces": int(shape["invalid_faces"]),
            "degenerate_faces": int(shape["degenerate_faces"]),
            "concave_faces": int(shape["concave_faces"]),
            "mean_regularity_ratio": float(np.mean(regs)) if regs else 1.0,
            "median_regularity_ratio": float(np.median(regs)) if regs else 1.0,
            "worst_regularity_ratio": float(np.max(regs)) if regs else 1.0,
            "p95_regularity_ratio": float(np.percentile(regs, 95)) if regs else 1.0,
            "mean_hull_deficit": float(shape["mean_hull_deficit"]),
            "acute_angle_lt15_faces": int(acute_lt15),
            "min_angle_min_deg": float(np.min(min_angles)) if min_angles else 0.0,
            "min_angle_median_deg": float(np.median(min_angles)) if min_angles else 0.0,
            "min_angle_mean_deg": float(np.mean(min_angles)) if min_angles else 0.0,
            "false_inclusion_contains": fi_counts["contains"],
            "false_inclusion_covers": fi_counts["covers"],
            "minimum_node_distance": shape["minimum_node_distance"],
        },
        "mental_map_vs_input": compute_mental_map_metrics(xy_input_ref, xy),
        "mental_map_vs_raw": compute_mental_map_metrics(xy_raw_ref, xy),
        "verification": verif,
        "unified_evaluation": unified_block,
        "solver_report_metrics": sm,
    }


# ---------------------------------------------------------------------------
# Main Alternating 2.5D XY-Z Co-Optimization Driver (Strict Monotonic)
# ---------------------------------------------------------------------------

def _compute_node_z_spans(n_nodes: int, members: list[np.ndarray], layers: np.ndarray) -> list[tuple[int, int] | None]:
    lo = [10**9] * n_nodes
    hi = [-10**9] * n_nodes
    deg = [0] * n_nodes
    for ei, mem in enumerate(members):
        z = int(layers[ei])
        for v in mem:
            vi = int(v)
            deg[vi] += 1
            if z < lo[vi]:
                lo[vi] = z
            if z > hi[vi]:
                hi[vi] = z
    return [(lo[i], hi[i]) if deg[i] >= 2 else None for i in range(n_nodes)]


def _compute_cycle_score(
    z_metrics: dict,
    ov0: int,
    mean_reg: float,
    mean_hull_deficit: float,
    fi_cov: int,
    disp_mean: float,
    mu: float,
) -> float:
    """Unified 2.5D global outer-cycle objective for strict monotonic acceptance."""
    k_val = int(z_metrics["used_layer_count"])
    b_val = float(z_metrics["pillar_length"])
    p_val = int(z_metrics.get("pillar_penetration_count", 0))
    fp4 = float(z_metrics.get("proj35_4dir_mean_fp", z_metrics.get("proj35_penalty", 0.0)))
    return (
        5.0 * k_val
        + 0.018 * ov0
        + 0.010 * b_val
        + 0.08 * p_val
        + 0.015 * fp4
        + 24.0 * max(0.0, mean_reg - 1.0)
        + 28.0 * max(0.0, mean_hull_deficit)
        + 0.07 * fi_cov
        + (45.0 * mu * disp_mean * disp_mean if mu > 0.0 else 0.0)
    )


def _fast_shape_stats_from_xy(
    xy: np.ndarray,
    members: list[np.ndarray],
    face_indices: list[int],
    *,
    compute_hull_deficit: bool = True,
) -> tuple[float, float, int]:
    """Fast vectorized computation of `(mean_reg, mean_hull_deficit, concave_faces)` without `np.roll`."""
    if not face_indices:
        return 1.0, 0.0, 0
    regs: list[float] = []
    hds: list[float] = []
    concave = 0
    px = xy[:, 0]
    py = xy[:, 1]
    for fi in face_indices:
        idx = members[fi]
        k = len(idx)
        fx = px[idx]
        fy = py[idx]
        sa = 0.5 * abs(float(np.dot(fx[:-1], fy[1:]) - np.dot(fy[:-1], fx[1:]) + fx[-1] * fy[0] - fy[-1] * fx[0]))
        dx_body = fx[:-1] - fx[1:]
        dy_body = fy[:-1] - fy[1:]
        perim = float(np.hypot(dx_body, dy_body).sum()) + math.hypot(float(fx[-1] - fx[0]), float(fy[-1] - fy[0]))
        reg = (perim * perim) / max(4.0 * k * math.tan(math.pi / k) * sa, 1e-15)
        regs.append(reg)
        if compute_hull_deficit and k >= 4:
            pts = np.column_stack((fx, fy))
            h_idx = hull_indices(pts)
            if len(h_idx) < k and len(h_idx) >= 3:
                hp = pts[h_idx]
                hx, hy = hp[:, 0], hp[:, 1]
                h_area = 0.5 * abs(float(np.dot(hx[:-1], hy[1:]) - np.dot(hy[:-1], hx[1:]) + hx[-1] * hy[0] - hy[-1] * hx[0]))
                hd = max(0.0, 1.0 - sa / max(h_area, 1e-15))
                hds.append(hd)
                if hd > 1e-6:
                    concave += 1
            else:
                hds.append(0.0)
        else:
            hds.append(0.0)
    return float(np.mean(regs)), float(np.mean(hds)), concave


def _score_xy_candidate_fast(
    cand_data: dict,
    face_indices: list[int],
    cand_xy: np.ndarray | None = None,
    cand_mem: list[np.ndarray] | None = None,
) -> tuple[dict, tuple[tuple[int, int], ...]]:
    """Compute fast overlap, false-inclusion, and shape metrics for Mode B candidate selection."""
    edges = cand_data["hyperedges"]
    overlaps = _extract_overlaps_aligned(cand_data)
    esets = [set(e["nodes"]) for e in edges]
    ov_0 = sum(1 for ea, eb in overlaps if not (esets[ea] & esets[eb]))
    fi_counts = compute_false_inclusions(cand_data)
    if cand_xy is not None and cand_mem is not None:
        mean_reg, mean_hd, _ = _fast_shape_stats_from_xy(cand_xy, cand_mem, face_indices)
    else:
        prob = PolygonProblem(cand_data)
        sh = measure(prob, prob.initial, reorder=False)
        mean_reg = float(sh["mean_regularity_ratio"])
        mean_hd = float(sh["mean_hull_deficit"])
    pre_score = (
        0.018 * ov_0
        + 0.07 * fi_counts["covers"]
        + 24.0 * max(0.0, mean_reg - 1.0)
        + 28.0 * max(0.0, mean_hd)
    )
    return {
        "ov_total": len(overlaps),
        "ov_0shared": ov_0,
        "fi_covers": fi_counts["covers"],
        "mean_reg": mean_reg,
        "mean_hull_deficit": mean_hd,
        "pre_score": pre_score,
        "k_dsatur": None,
        "score": pre_score,
    }, overlaps


def _bbox_ov0_estimate(
    xy: np.ndarray,
    members: list[np.ndarray],
    face_indices: list[int],
    face_sets: list[set[int]],
) -> int:
    """Fast O(m log m) sweep-and-prune AABB 0-shared overlap estimate (zero Shapely allocation)."""
    m = len(face_indices)
    if m < 2:
        return 0
    px = xy[:, 0]
    py = xy[:, 1]
    x0 = np.empty(m, dtype=float)
    y0 = np.empty(m, dtype=float)
    x1 = np.empty(m, dtype=float)
    y1 = np.empty(m, dtype=float)
    for i, fi in enumerate(face_indices):
        idx = members[fi]
        fx = px[idx]
        fy = py[idx]
        x0[i] = float(fx.min())
        x1[i] = float(fx.max())
        y0[i] = float(fy.min())
        y1[i] = float(fy.max())
    order = np.argsort(x0, kind="mergesort").tolist()
    x0_l, x1_l, y0_l, y1_l = x0.tolist(), x1.tolist(), y0.tolist(), y1.tolist()
    cnt = 0
    for i_pos in range(m):
        a = order[i_pos]
        ax1 = x1_l[a]
        ay0 = y0_l[a]
        ay1 = y1_l[a]
        sa = face_sets[a]
        for j_pos in range(i_pos + 1, m):
            b = order[j_pos]
            if x0_l[b] > ax1:
                break
            if y1_l[b] >= ay0 and ay1 >= y0_l[b] and not (sa & face_sets[b]):
                cnt += 1
    return cnt


def _select_mode_b_initial_layout(
    input_data: dict,
    raw_data: dict,
    prob_in: PolygonProblem,
    xy_input_ref: np.ndarray,
    xy_raw_ref: np.ndarray,
    cfg: CooptV2Config,
    *,
    core_span: float,
    warm_start_candidates: list[tuple[str, dict]] | dict[str, dict] | None = None,
) -> tuple[str, np.ndarray, list[np.ndarray], np.ndarray, float, dict]:
    """Build and select the best initial XY layout for Mode B (multilevel vs input/raw/L1)."""
    face_indices = prob_in.faces
    n_faces = len(face_indices)
    ml_n_cand = 1 if n_faces > 250 else 2
    ml_res = multilevel_initialize_xy(
        input_data["nodes"],
        input_data["hyperedges"],
        seed=cfg.seed,
        target_span=core_span,
        n_candidates=ml_n_cand,
        return_candidates=True,
    )

    raw_cands: list[tuple[str, np.ndarray, list[np.ndarray]]] = [
        ("multilevel", ml_res["xy"].copy(), [m.copy() for m in ml_res["members"]]),
        ("input_xy", xy_input_ref.copy(), [m.copy() for m in prob_in.members]),
    ]
    if not np.allclose(xy_input_ref, xy_raw_ref, atol=1e-9):
        raw_cands.append(("raw_xy", xy_raw_ref.copy(), [m.copy() for m in prob_in.members]))

    extra_items: list[tuple[str, dict]] = []
    if isinstance(warm_start_candidates, dict):
        extra_items = list(warm_start_candidates.items())
    elif warm_start_candidates is not None:
        extra_items = list(warm_start_candidates)

    expected_edge_counts = [Counter(e["nodes"]) for e in input_data["hyperedges"]]
    expected_node_ids = set(prob_in.ids)
    for label, cand_payload in extra_items:
        c_nodes = cand_payload.get("nodes", [])
        c_edges = cand_payload.get("hyperedges", [])
        if len(c_nodes) != prob_in.n or len(c_edges) != len(expected_edge_counts):
            continue
        id_xy = {n["id"]: (float(n["x"]), float(n["y"])) for n in c_nodes}
        if set(id_xy.keys()) != expected_node_ids:
            continue
        if any(Counter(ce["nodes"]) != exp_c for ce, exp_c in zip(c_edges, expected_edge_counts)):
            continue
        id_to_idx = {nid: i for i, nid in enumerate(prob_in.ids)}
        c_xy = np.asarray([id_xy[nid] for nid in prob_in.ids], dtype=float)
        c_mem = [np.asarray([id_to_idx[u] for u in ce["nodes"]], dtype=int) for ce in c_edges]
        raw_cands.append((label, c_xy, c_mem))

    # Fast O(m log m) bbox pre-filter so dense raw/L1 layouts on large graphs are pruned in milliseconds.
    face_sets_ref = [set(map(int, prob_in.members[fi])) for fi in face_indices]
    bbox_stats = [
        (label, c_xy, c_mem, _bbox_ov0_estimate(c_xy, c_mem, face_indices, face_sets_ref))
        for label, c_xy, c_mem in raw_cands
    ]
    min_bbox_ov0 = min(item[3] for item in bbox_stats)
    bbox_cutoff = max(3.0 * min_bbox_ov0 + 100.0, min_bbox_ov0 + 150.0)

    evaluated: list[dict] = []
    pruned_records: list[dict] = []
    surviving = [(label, c_xy, c_mem, bb_ov0) for label, c_xy, c_mem, bb_ov0 in bbox_stats if bb_ov0 <= bbox_cutoff]
    for label, c_xy, c_mem, bb_ov0 in bbox_stats:
        if bb_ov0 > bbox_cutoff:
            pruned_records.append({"label": label, "bbox_ov0_estimate": bb_ov0, "pruned": True})

    if len(surviving) == 1:
        label, c_xy, c_mem, bb_ov0 = surviving[0]
        lo_c, hi_c = c_xy.min(axis=0), c_xy.max(axis=0)
        c_span = max(float(hi_c[0] - lo_c[0]), float(hi_c[1] - lo_c[1]), 1e-6)
        c_center = 0.5 * (lo_c + hi_c)
        c_norm = (c_xy - c_center) / c_span
        ml_already_valid = (label == "multilevel" and ml_res["diagnostics"].get("invalid_faces_after_repair", 1) == 0)
        if not ml_already_valid and not _all_faces_valid_fast(c_norm, c_mem, face_indices, min_area=1e-12, coord_tol=1e-12):
            c_norm, c_mem = _repair_any_invalid_faces(c_norm, c_mem, face_indices, d_min=2.5e-3)
        c_world = c_center + c_span * c_norm
        ov0_est = ml_res["diagnostics"].get("ov0_estimate", bb_ov0) if label == "multilevel" else bb_ov0
        summary = {
            "selected": label,
            "multilevel_diagnostics": ml_res["diagnostics"],
            "candidates": [{"label": label, "bbox_ov0_estimate": bb_ov0, "ov_0shared_est": ov0_est}] + pruned_records,
        }
        return label, c_world, c_mem, c_center, float(c_span), summary

    for label, c_xy, c_mem, bb_ov0 in surviving:
        lo_c, hi_c = c_xy.min(axis=0), c_xy.max(axis=0)
        c_span = max(float(hi_c[0] - lo_c[0]), float(hi_c[1] - lo_c[1]), 1e-6)
        c_center = 0.5 * (lo_c + hi_c)
        c_norm = (c_xy - c_center) / c_span
        c_dmin = 2.5e-3
        ml_already_valid = (label == "multilevel" and ml_res["diagnostics"].get("invalid_faces_after_repair", 1) == 0)
        if not ml_already_valid and not _all_faces_valid_fast(c_norm, c_mem, face_indices, min_area=1e-12, coord_tol=1e-12):
            c_norm, c_mem = _repair_any_invalid_faces(c_norm, c_mem, face_indices, d_min=c_dmin)
        c_world = c_center + c_span * c_norm
        cand_data = _build_data_from_xy(input_data, c_world, c_mem)
        stats, overlaps = _score_xy_candidate_fast(cand_data, face_indices, cand_xy=c_world, cand_mem=c_mem)
        evaluated.append({
            "label": label,
            "xy": c_world,
            "members": c_mem,
            "scale_center": c_center,
            "scale_span": c_span,
            "overlaps": overlaps,
            "bbox_ov0_estimate": bb_ov0,
            **stats,
        })

    min_ov0 = min(item["ov_0shared"] for item in evaluated)
    ov0_cutoff = max(2.5 * min_ov0 + 20.0, min_ov0 + 50.0)
    shortlist = [item for item in evaluated if item["ov_0shared"] <= ov0_cutoff]
    if not shortlist:
        shortlist = sorted(evaluated, key=lambda it: it["pre_score"])[:2]

    if len(shortlist) > 1:
        n_edges = len(input_data["hyperedges"])
        for item in shortlist:
            cols = dsatur_coloring_native(n_edges, item["overlaps"], auto_build=False)
            k_ds = int(cols.max()) + 1 if len(cols) else 1
            item["k_dsatur"] = int(k_ds)
            item["score"] = 5.0 * float(k_ds) + float(item["pre_score"])

    best_item = min(shortlist, key=lambda it: (it["score"], it["ov_0shared"], it["fi_covers"]))
    summary = {
        "selected": best_item["label"],
        "multilevel_diagnostics": ml_res["diagnostics"],
        "candidates": [
            {
                "label": it["label"],
                "bbox_ov0_estimate": it["bbox_ov0_estimate"],
                "ov_total": it["ov_total"],
                "ov_0shared": it["ov_0shared"],
                "fi_covers": it["fi_covers"],
                "mean_reg": round(it["mean_reg"], 4),
                "mean_hull_deficit": round(it["mean_hull_deficit"], 4),
                "k_dsatur": it["k_dsatur"],
                "score": round(it["score"], 4),
            }
            for it in evaluated
        ] + pruned_records,
    }
    return (
        best_item["label"],
        best_item["xy"],
        best_item["members"],
        best_item["scale_center"],
        float(best_item["scale_span"]),
        summary,
    )


def run_coopt_v2(
    input_data: dict,
    raw_data: dict,
    cfg: CooptV2Config,
    *,
    backend: str | None = None,
    optimizer_mode: str | None = None,
    native_library: Path | None = None,
    coopt_library: Path | None = None,
    warm_start_candidates: list[tuple[str, dict]] | dict[str, dict] | None = None,
    unified_eval: str = "auto",
    _xy_proposal_fn=None,
) -> tuple[dict, dict]:
    """Execute Phase-2 2.5D XY-Z Co-Optimization with multilevel init, native C++ kernel, and strict monotonic acceptance."""
    t_start = time.perf_counter()
    xy_opt_total = 0.0
    z_opt_total = 0.0
    eff_backend = backend if backend is not None else getattr(cfg, "backend", "auto")
    eff_optimizer = optimizer_mode if optimizer_mode is not None else getattr(cfg, "optimizer_mode", "lbfgs")
    if eff_backend not in ("auto", "native", "python"):
        raise ValueError(f"Unsupported backend: {eff_backend!r}")

    native_lib = native_library if native_library is not None else resolve_native_library()
    if eff_backend == "native":
        if load_coopt_library(coopt_library, auto_build=True) is None:
            raise RuntimeError("Native coopt_25d_kernel library unavailable and backend='native'.")

    _validate_payload_references(input_data)
    _validate_payload_references(raw_data)
    if not input_data.get("nodes"):
        empty_layout = {
            "nodes": [],
            "hyperedges": [{**e, "layer": 0} for e in input_data.get("hyperedges", [])],
            "overlaps": (),
        }
        verif = verify_same_layer_zero_overlaps(empty_layout)
        total_seconds = time.perf_counter() - t_start
        return empty_layout, {
            "prototype": "coopt_v2",
            "level_id": cfg.level_id,
            "settings": asdict(cfg),
            "xy_backend_used": eff_backend,
            "final_z_source": "empty",
            "native_library_used": str(native_lib) if native_lib is not None else None,
            "timing": {
                "total_seconds": total_seconds,
                "solve_seconds": total_seconds,
                "eval_seconds": 0.0,
                "init_seconds": 0.0,
                "xy_opt_seconds": 0.0,
                "inter_z_seconds": 0.0,
                "final_z_seconds": 0.0,
            },
            "outer_history": [],
            "metrics_3d": {"K": 0, "B_pillar_length": 0.0, "P_penetration_inclusive": 0, "P_penetration_strict": 0, "proj35_4dir_mean_fp": 0.0, "proj4_median_edge_mean_fp": 0.0, "proj4_core_q5_95_mean_fp": 0.0},
            "overlaps": {"total": 0, "shared_0": 0, "shared_1": 0, "shared_2": 0, "shared_ge3": 0, "clique_lower_bound": 0, "dsatur_upper_bound": 0},
            "verification": verif,
        }

    class _FastInputProblem:
        __slots__ = ("n", "ids", "initial", "members", "faces")

        def __init__(self, payload: dict):
            p_nodes = payload["nodes"]
            self.n = len(p_nodes)
            self.ids = [nd["id"] for nd in p_nodes]
            id_to_i = {nid: idx for idx, nid in enumerate(self.ids)}
            self.initial = np.asarray([(float(nd["x"]), float(nd["y"])) for nd in p_nodes], dtype=float)
            self.members = [np.asarray([id_to_i[u] for u in e["nodes"]], dtype=int) for e in payload["hyperedges"]]
            self.faces = [ei for ei, m in enumerate(self.members) if len(set(m.tolist())) >= 3]

    prob_in = _FastInputProblem(input_data)
    if raw_data is input_data:
        xy_input_ref = prob_in.initial.copy()
        xy_raw_ref = xy_input_ref
    else:
        raw_by_id = {nd["id"]: (float(nd["x"]), float(nd["y"])) for nd in raw_data["nodes"]}
        xy_input_ref = prob_in.initial.copy()
        xy_raw_ref = np.asarray([raw_by_id[nid] for nid in prob_in.ids], dtype=float)

    lo_in, hi_in = xy_input_ref.min(axis=0), xy_input_ref.max(axis=0)
    in_span = max(float(hi_in[0] - lo_in[0]), float(hi_in[1] - lo_in[1]), 1e-6)
    in_center = 0.5 * (lo_in + hi_in)

    t0_init = time.perf_counter()
    init_selection: dict | None = None
    if cfg.free_init:
        p5, p95 = np.percentile(xy_raw_ref, [5, 95], axis=0)
        core_span = max(float(p95[0] - p5[0]), float(p95[1] - p5[1]), 1.0)
        _, xy_init, members, scale_center, scale_span, init_selection = _select_mode_b_initial_layout(
            input_data,
            raw_data,
            prob_in,
            xy_input_ref,
            xy_raw_ref,
            cfg,
            core_span=core_span,
            warm_start_candidates=warm_start_candidates,
        )
        xy_norm = (xy_init - scale_center) / scale_span
        xy0_norm = xy_norm.copy()
    else:
        scale_span = in_span
        scale_center = in_center
        xy_norm = (xy_input_ref - scale_center) / scale_span
        xy0_norm = xy_norm.copy()
        members = [m.copy() for m in prob_in.members]
    init_seconds = time.perf_counter() - t0_init

    face_indices = prob_in.faces
    edge2_indices = [i for i, m in enumerate(members) if len(m) == 2]
    face_sets = [set(map(int, members[fi])) for fi in face_indices]
    is_large_graph = (not cfg.disable_large_graph_clamp) and (len(face_indices) > 500)
    is_medium_graph = (
        (not cfg.disable_large_graph_clamp)
        and (not is_large_graph)
        and (len(face_indices) > 200 or len(members) > 300)
    )

    if prob_in.n > 1:
        d0_nn = cKDTree(xy_norm).query(xy_norm, k=2)[0][:, 1]
        d0_min = float(np.min(d0_nn))
    else:
        d0_min = 0.01
    d_min_norm = max(1.0e-3, min(0.010, 0.35 * d0_min)) if not cfg.free_init else 2.5e-3

    edge_lens: list[float] = []
    init_areas = np.zeros(len(face_indices), dtype=float)
    px_n = xy_norm[:, 0]
    py_n = xy_norm[:, 1]
    for a_i, fi in enumerate(face_indices):
        idx = members[fi]
        fx = px_n[idx]
        fy = py_n[idx]
        init_areas[a_i] = 0.5 * abs(float(np.dot(fx[:-1], fy[1:]) - np.dot(fy[:-1], fx[1:]) + fx[-1] * fy[0] - fy[-1] * fx[0]))
        el_body = np.hypot(fx[:-1] - fx[1:], fy[:-1] - fy[1:])
        for v_len in el_body[el_body > 1e-9].tolist():
            edge_lens.append(v_len)
        last_len = math.hypot(float(fx[-1] - fx[0]), float(fy[-1] - fy[0]))
        if last_len > 1e-9:
            edge_lens.append(last_len)
    med_edge_norm = float(np.median(edge_lens)) if edge_lens else 0.05

    centered0 = xy_norm - np.mean(xy_norm, axis=0)
    rms_ref = float(math.sqrt(max(float(np.mean(np.sum(centered0 * centered0, axis=1))), 1e-12)))

    area_floor_frac = 0.10 if cfg.mu >= 10.0 else (0.06 if cfg.mu > 0.0 else 0.20)
    min_face_areas = np.maximum(area_floor_frac * init_areas, (1.5 * d_min_norm) ** 2) if face_indices else np.zeros(0, dtype=float)

    edge2_target_len = np.array(
        [
            max(
                float(np.linalg.norm(xy_norm[members[ei][1]] - xy_norm[members[ei][0]])),
                med_edge_norm,
            )
            for ei in edge2_indices
        ],
        dtype=float,
    ) if edge2_indices else np.zeros(0, dtype=float)

    init_already_valid = (
        cfg.free_init
        and init_selection is not None
        and init_selection.get("selected") == "multilevel"
        and init_selection.get("multilevel_diagnostics", {}).get("invalid_faces_after_repair", 1) == 0
    )
    if not init_already_valid and not _all_faces_valid_fast(xy_norm, members, face_indices, min_area=1e-12, coord_tol=1e-12):
        xy_norm, members = _repair_any_invalid_faces(
            xy_norm, members, face_indices, d_min=d_min_norm
        )

    if is_large_graph:
        n_outer = min(cfg.outer_cycles, 1)
        n_inner = min(cfg.inner_steps, 25)
        inter_z_budget = min(cfg.inter_z_budget, 0.35)
        inter_z_iters = min(cfg.inter_z_iters, 1000)
        inter_z_proj_weight = 0.0
        xy_cycle_budget = 0.80
    elif is_medium_graph:
        n_outer = min(cfg.outer_cycles, 2)
        n_inner = min(cfg.inner_steps, 48)
        inter_z_budget = min(cfg.inter_z_budget, 0.30)
        inter_z_iters = min(cfg.inter_z_iters, 1400)
        inter_z_proj_weight = 0.0
        xy_cycle_budget = 0.40
    else:
        n_outer = cfg.outer_cycles
        n_inner = cfg.inner_steps
        inter_z_budget = cfg.inter_z_budget
        inter_z_iters = cfg.inter_z_iters
        inter_z_proj_weight = 0.25
        xy_cycle_budget = -1.0

    cfg_eff = CooptV2Config(
        **{
            **asdict(cfg),
            "outer_cycles": n_outer,
            "inner_steps": n_inner,
            "inter_z_budget": inter_z_budget,
            "inter_z_iters": inter_z_iters,
            "backend": eff_backend,
            "optimizer_mode": eff_optimizer,
        }
    )

    # Precompute XY-invariant incidence & overlap weights ONCE for all Z solves in this run
    global _ACTIVE_TOPO_CACHE, _ACTIVE_LAST_PIF, _ACTIVE_INTERMEDIATE_Z
    prev_topo_cache = _ACTIVE_TOPO_CACHE
    prev_last_pif = _ACTIVE_LAST_PIF
    prev_inter_z = _ACTIVE_INTERMEDIATE_Z
    topo_cache = _TopologyWeightCache(input_data, reg=1e-5)
    _ACTIVE_TOPO_CACHE = topo_cache
    _ACTIVE_LAST_PIF = None

    try:
        edge_sets_invariant = topo_cache.edge_node_sets

        def _evaluate_candidate(
            cand_xy_norm: np.ndarray,
            cand_mem: list[np.ndarray],
            prev_layers_ref: np.ndarray | None,
            *,
            xy_valid_hint: bool = False,
        ) -> dict:
            global _ACTIVE_LAST_PIF, _ACTIVE_INTERMEDIATE_Z
            cand_xy = scale_center + scale_span * cand_xy_norm
            cand_data = _build_data_from_xy(input_data, cand_xy, cand_mem)
            ov = _extract_overlaps_aligned(cand_data)
            z_cfg = LayerConfig(
                method="anneal",
                objective="hybrid",
                alpha=0.25,
                gamma=0.25,
                z_align=True,
                proj_mode="4dir",
                proj_weight=inter_z_proj_weight,
                penetration_mode="inclusive",
                seed=cfg_eff.seed,
                max_iterations=cfg_eff.inter_z_iters,
                time_budget=cfg_eff.inter_z_budget,
                budget_mode=cfg_eff.z_budget_mode,
            )
            _ACTIVE_LAST_PIF = None
            _ACTIVE_INTERMEDIATE_Z = True
            tz0 = time.perf_counter()
            try:
                if is_large_graph and prev_layers_ref is not None:
                    warm_res = _run_z_warm_start_candidate(cand_data, ov, prev_layers_ref, z_cfg, native_lib)
                    if warm_res is not None:
                        z_out, z_rep = warm_res
                        cand_layers = np.array([int(e["layer"]) for e in z_out["hyperedges"]], dtype=np.int64)
                        z_source = "warm_start"
                    else:
                        z_out, cand_layers, z_rep, z_source = _solve_z_with_warm_start(
                            cand_data, ov, prev_layers_ref, z_cfg, native_lib,
                        )
                else:
                    z_out, cand_layers, z_rep, z_source = _solve_z_with_warm_start(
                        cand_data, ov, prev_layers_ref, z_cfg, native_lib,
                    )
            finally:
                _ACTIVE_INTERMEDIATE_Z = False
            z_elapsed = time.perf_counter() - tz0

            sm = z_rep["metrics"]
            ov0 = sum(1 for a, b in ov if not (edge_sets_invariant[a] & edge_sets_invariant[b]))
            if _ACTIVE_LAST_PIF is not None:
                fi_covers = int(_ACTIVE_LAST_PIF["covers_count"])
            else:
                fi_covers = int(compute_false_inclusions(cand_data)["covers"])
            disp_mean = float(np.mean(np.hypot(cand_xy_norm[:, 0] - xy0_norm[:, 0], cand_xy_norm[:, 1] - xy0_norm[:, 1])))
            mean_reg, mean_hd, concave_cnt = _fast_shape_stats_from_xy(
                cand_xy_norm, cand_mem, face_indices, compute_hull_deficit=(not is_large_graph),
            )
            if xy_valid_hint:
                geom_ok = True
            else:
                ctol_cand = compute_coord_tolerance(cand_data)
                atol_cand = compute_area_tolerance(cand_data)
                geom_ok = _all_faces_valid_fast(
                    cand_xy, cand_mem, face_indices, min_area=atol_cand, coord_tol=ctol_cand,
                )
            same_layer_ok = all(int(cand_layers[a]) != int(cand_layers[b]) for a, b in ov)
            valid_ok = geom_ok and same_layer_ok
            score = _compute_cycle_score(
                z_metrics=sm,
                ov0=ov0,
                mean_reg=mean_reg,
                mean_hull_deficit=mean_hd,
                fi_cov=fi_covers,
                disp_mean=disp_mean,
                mu=cfg_eff.mu,
            )
            return {
                "layers": cand_layers,
                "overlaps": ov,
                "z_source": z_source,
                "z_elapsed": z_elapsed,
                "z_metrics": sm,
                "ov_total": len(ov),
                "ov_0shared": ov0,
                "mean_reg": mean_reg,
                "mean_hull_deficit": mean_hd,
                "concave_faces": concave_cnt,
                "fi_covers": fi_covers,
                "disp_mean_norm": disp_mean,
                "cycle_score": score,
                "valid_ok": valid_ok,
            }

        # Cycle 0: unconditionally evaluate and anchor incumbent
        outer_history: list[dict] = []
        c0 = _evaluate_candidate(xy_norm, members, prev_layers_ref=None, xy_valid_hint=init_already_valid)
        z_opt_total += c0["z_elapsed"]

        best_xy_norm = xy_norm.copy()
        best_members = [m.copy() for m in members]
        best_layers = c0["layers"].copy()
        best_overlaps = c0["overlaps"]
        best_score = c0["cycle_score"]
        best_valid_hint = bool(init_already_valid)

        outer_history.append({
            "cycle": 0,
            "stage": "cycle0_init",
            "accepted": True,
            "z_source": c0["z_source"],
            "K": int(c0["z_metrics"]["used_layer_count"]),
            "B": float(c0["z_metrics"]["pillar_length"]),
            "P": int(c0["z_metrics"].get("pillar_penetration_count", 0)),
            "FP4": float(c0["z_metrics"].get("proj35_4dir_mean_fp", c0["z_metrics"].get("proj35_penalty", 0.0))),
            "ov_total": c0["ov_total"],
            "ov_0shared": c0["ov_0shared"],
            "mean_reg": c0["mean_reg"],
            "mean_hull_deficit": c0["mean_hull_deficit"],
            "concave_faces": c0["concave_faces"],
            "fi_covers": c0["fi_covers"],
            "disp_mean_norm": c0["disp_mean_norm"],
            "cycle_score": c0["cycle_score"],
        })

        xy_backends_seen: list[str] = []
        step_mult = 1.0
        for cycle in range(1, cfg_eff.outer_cycles + 1):
            node_z_span = _compute_node_z_spans(prob_in.n, best_members, best_layers)
            tx0 = time.perf_counter()
            xy_info: dict = {}
            if _xy_proposal_fn is not None:
                cand_xy_norm, cand_mem = _xy_proposal_fn(
                    cycle=cycle,
                    xy_norm=best_xy_norm.copy(),
                    members=[m.copy() for m in best_members],
                    layers=best_layers.copy(),
                )
                xy_info = {"backend": "proposal_fn"}
            else:
                cand_xy_norm, cand_mem, xy_info = optimize_xy_coopt_25d(
                    xy_norm=best_xy_norm,
                    xy0_norm=xy0_norm,
                    members=best_members,
                    face_indices=face_indices,
                    edge2_indices=edge2_indices,
                    min_face_areas=min_face_areas,
                    edge2_target_len=edge2_target_len,
                    layers=best_layers,
                    node_z_span=node_z_span,
                    cfg=cfg_eff,
                    med_edge_ref=med_edge_norm,
                    rms_ref=rms_ref,
                    d_min_norm=d_min_norm,
                    cycle_idx=cycle - 1,
                    step_multiplier=step_mult,
                    optimizer_mode=eff_optimizer,
                    enable_2opt=True,
                    final_repair=True,
                    time_budget=xy_cycle_budget,
                    backend=eff_backend,
                    library_path=coopt_library,
                    auto_build=True,
                )
            xy_opt_total += time.perf_counter() - tx0
            if xy_info.get("backend"):
                xy_backends_seen.append(str(xy_info["backend"]))

            native_valid_hint = (
                xy_info.get("backend") == "native"
                and xy_info.get("invalid_faces_after", 1) == 0
                and xy_info.get("degenerate_faces_after", 1) == 0
            )
            ev = _evaluate_candidate(cand_xy_norm, cand_mem, prev_layers_ref=best_layers, xy_valid_hint=native_valid_hint)
            z_opt_total += ev["z_elapsed"]

            # Strict monotonic acceptance: only update incumbent on genuine improvement + valid geometry
            accepted = ev["valid_ok"] and (ev["cycle_score"] < best_score - 1e-9)
            if accepted:
                best_score = ev["cycle_score"]
                best_xy_norm = cand_xy_norm.copy()
                best_members = [m.copy() for m in cand_mem]
                best_layers = ev["layers"].copy()
                best_overlaps = ev["overlaps"]
                best_valid_hint = bool(native_valid_hint)
                step_mult = min(1.0, step_mult * 1.05)
            else:
                step_mult *= 0.5

            outer_history.append({
                "cycle": cycle,
                "stage": "after_xy_z",
                "accepted": bool(accepted),
                "z_source": ev["z_source"],
                "xy_backend": xy_info.get("backend"),
                "xy_steps": xy_info.get("steps_completed"),
                "xy_energy_before": xy_info.get("energy_before"),
                "xy_energy_after": xy_info.get("energy_after"),
                "K": int(ev["z_metrics"]["used_layer_count"]),
                "B": float(ev["z_metrics"]["pillar_length"]),
                "P": int(ev["z_metrics"].get("pillar_penetration_count", 0)),
                "FP4": float(ev["z_metrics"].get("proj35_4dir_mean_fp", ev["z_metrics"].get("proj35_penalty", 0.0))),
                "ov_total": ev["ov_total"],
                "ov_0shared": ev["ov_0shared"],
                "mean_reg": ev["mean_reg"],
                "mean_hull_deficit": ev["mean_hull_deficit"],
                "concave_faces": ev["concave_faces"],
                "fi_covers": ev["fi_covers"],
                "disp_mean_norm": ev["disp_mean_norm"],
                "cycle_score": ev["cycle_score"],
                "incumbent_score": best_score,
            })

        if best_valid_hint or _all_faces_valid_fast(best_xy_norm, best_members, face_indices, min_area=1e-12, coord_tol=1e-12):
            repaired_xy_norm, repaired_members = best_xy_norm, best_members
            unchanged_after_repair = True
        else:
            repaired_xy_norm, repaired_members = _repair_any_invalid_faces(
                best_xy_norm, best_members, face_indices, d_min=d_min_norm
            )
            unchanged_after_repair = (
                np.allclose(repaired_xy_norm, best_xy_norm, atol=1e-12)
                and all(np.array_equal(a, b) for a, b in zip(repaired_members, best_members))
            )
        best_xy_norm, best_members = repaired_xy_norm, repaired_members
        final_xy = scale_center + scale_span * best_xy_norm
        final_input_data = _build_data_from_xy(input_data, final_xy, best_members)
        raw_stripped = {k: v for k, v in raw_data.items() if k != "overlaps"}
        raw_stripped["hyperedges"] = [{k: v for k, v in e.items() if k != "layer"} for e in raw_data["hyperedges"]]
        assert_preserved(raw_stripped, final_input_data)

        # Final exact Z-step (warm-start from best_layers vs fresh, proj_weight=1.0)
        final_ov = best_overlaps if unchanged_after_repair else _extract_overlaps_aligned(final_input_data)
        if is_large_graph:
            final_z_budget = min(cfg.final_z_budget, 1.0)
            final_z_iters = min(cfg.final_z_iters, 2500)
        elif is_medium_graph:
            final_z_budget = min(cfg.final_z_budget, 0.7)
            final_z_iters = min(cfg.final_z_iters, 4500)
        else:
            final_z_budget = cfg.final_z_budget
            final_z_iters = cfg.final_z_iters
        final_z_cfg = LayerConfig(
            method="anneal",
            objective="hybrid",
            alpha=0.25,
            gamma=0.25,
            z_align=True,
            proj_mode="4dir",
            proj_weight=1.0,
            penetration_mode="inclusive",
            seed=cfg.seed,
            max_iterations=final_z_iters,
            time_budget=final_z_budget,
            budget_mode=cfg.z_budget_mode,
        )
        _ACTIVE_INTERMEDIATE_Z = False
        tz_final = time.perf_counter()
        if is_large_graph:
            warm_final = _run_z_warm_start_candidate(final_input_data, final_ov, best_layers, final_z_cfg, native_lib)
            if warm_final is not None:
                final_layout, final_z_report = warm_final
                final_z_source = "warm_start"
            else:
                final_layout, _, final_z_report, final_z_source = _solve_z_with_warm_start(
                    final_input_data, final_ov, best_layers, final_z_cfg, native_lib,
                )
        else:
            final_layout, _, final_z_report, final_z_source = _solve_z_with_warm_start(
                final_input_data, final_ov, best_layers, final_z_cfg, native_lib,
            )
        final_z_seconds = time.perf_counter() - tz_final
        solve_seconds = time.perf_counter() - t_start
    finally:
        _ACTIVE_TOPO_CACHE = prev_topo_cache
        _ACTIVE_LAST_PIF = prev_last_pif
        _ACTIVE_INTERMEDIATE_Z = prev_inter_z

    t_eval = time.perf_counter()
    eval_summary = evaluate_25d_layout(
        final_layout,
        final_z_report,
        xy_input_ref=xy_input_ref,
        xy_raw_ref=xy_raw_ref,
        raw_payload=raw_data,
        unified_eval=unified_eval,
        pre_overlaps=final_ov,
    )
    eval_seconds = time.perf_counter() - t_eval
    if eval_summary["verification"]["same_layer_overlap_violations"] != 0:
        raise RuntimeError(f"Same-layer overlap violation detected: {eval_summary['verification']}")
    if eval_summary["verification"]["invalid_faces"] != 0 or eval_summary["verification"]["degenerate_faces"] != 0:
        raise RuntimeError(f"Invalid/degenerate face detected after final repair: {eval_summary['verification']}")

    total_seconds = time.perf_counter() - t_start
    report = {
        "prototype": "coopt_v2",
        "level_id": cfg.level_id,
        "settings": asdict(cfg),
        "xy_backend_used": xy_backends_seen[0] if len(set(xy_backends_seen)) == 1 else (xy_backends_seen or eff_backend),
        "final_z_source": final_z_source,
        "final_z_iterations": int(final_z_report.get("total_z_iterations", final_z_report.get("iterations", 0))),
        "final_z_winner_iterations": int(final_z_report.get("iterations", 0)),
        "final_z_termination_reason": final_z_report.get("termination_reason"),
        "large_graph_clamp_applied": bool(is_large_graph or is_medium_graph),
        "effective_outer_cycles": int(cfg_eff.outer_cycles),
        "effective_final_z_iters": int(final_z_iters),
        "effective_final_z_budget": float(final_z_budget),
        "native_library_used": str(native_lib) if native_lib is not None else None,
        "init_selection": init_selection,
        "timing": {
            "total_seconds": total_seconds,
            "solve_seconds": solve_seconds,
            "eval_seconds": eval_seconds,
            "init_seconds": init_seconds,
            "xy_opt_seconds": xy_opt_total,
            "inter_z_seconds": z_opt_total,
            "final_z_seconds": final_z_seconds,
        },
        "outer_history": outer_history,
        **eval_summary,
    }
    return final_layout, report


# ---------------------------------------------------------------------------
# CLI Entrypoint
# ---------------------------------------------------------------------------

def resolve_input_path(ds: str, cfg: CooptV2Config, l05_root: Path, allow_raw_fallback: bool) -> tuple[Path, Path]:
    raw_path = RAW_DATA_DIR / f"{ds}.json"
    if not raw_path.is_file():
        raise FileNotFoundError(f"Raw dataset not found: {raw_path}")
    if cfg.free_init:
        return raw_path, raw_path

    candidates = [
        l05_root / ds / "L05_packed" / "input_packed.json",
        l05_root / ds / "L05_packed" / "layout.json",
    ]
    for cand in candidates:
        if cand.is_file():
            return cand, raw_path
    if allow_raw_fallback:
        return raw_path, raw_path
    raise FileNotFoundError(f"L05_packed input not found for {ds}: checked {candidates}")


def resolve_warm_start_candidates(ds: str, l05_root: Path) -> list[tuple[str, dict]]:
    """Collect optional existing L1/L05 warm-start layouts (read-only) for Mode B candidate selection."""
    out: list[tuple[str, dict]] = []
    for level_name in ("L1_mono_r10", "L1_mono_r06", "L1_mono_r03", "L05_packed"):
        cand_path = l05_root / ds / level_name / "layout.json"
        if cand_path.is_file():
            try:
                out.append((level_name, json.loads(cand_path.read_text(encoding="utf-8-sig"))))
            except Exception:
                pass
    return out


def save_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, allow_nan=False, indent=2) + "\n", encoding="utf-8")


def main(argv: list[str] | None = None) -> int:
    all_choices = list(MODE_PRESETS.keys()) + list(PRESET_ALIASES.keys())
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--datasets", nargs="+", default=list(DEFAULT_DATASETS))
    parser.add_argument("--levels", nargs="+", choices=all_choices, default=["mode_b_free_25d"])
    parser.add_argument("--output-root", type=Path, default=DEFAULT_OUTPUT_ROOT)
    parser.add_argument("--l05-root", type=Path, default=OLD_LEVELS_ROOT)
    parser.add_argument("--allow-raw-fallback", action="store_true")
    parser.add_argument("--final-time-budget", type=float, default=10.0)
    parser.add_argument("--cycles", type=int, default=None)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--backend", choices=("auto", "native", "python"), default="auto")
    parser.add_argument("--optimizer-mode", choices=("lbfgs", "bb", "adam"), default="lbfgs")
    parser.add_argument("--unified-eval", choices=("auto", "full", "fast", "off"), default="auto")
    parser.add_argument("--disable-large-graph-clamp", action="store_true")
    parser.add_argument("--z-budget-mode", choices=("total", "search"), default="total")
    args = parser.parse_args(argv)

    for ds in args.datasets:
        warm_cands = resolve_warm_start_candidates(ds, args.l05_root)
        for level_id in args.levels:
            base_cfg = get_preset(level_id)
            cfg = CooptV2Config(
                **{
                    **asdict(base_cfg),
                    "final_z_budget": args.final_time_budget,
                    "seed": args.seed,
                    "outer_cycles": args.cycles if args.cycles is not None else base_cfg.outer_cycles,
                    "backend": args.backend,
                    "optimizer_mode": args.optimizer_mode,
                    "disable_large_graph_clamp": args.disable_large_graph_clamp,
                    "z_budget_mode": args.z_budget_mode,
                }
            )
            in_path, raw_path = resolve_input_path(ds, cfg, args.l05_root, args.allow_raw_fallback)
            in_data = json.loads(in_path.read_text(encoding="utf-8-sig"))
            raw_data = json.loads(raw_path.read_text(encoding="utf-8-sig"))

            print(
                f"[coopt_v2] Running {ds} / {cfg.level_id} "
                f"(input={in_path.name}, mu={cfg.mu}, free={cfg.free_init}, backend={cfg.backend})...",
                flush=True,
            )
            layout, report = run_coopt_v2(
                in_data,
                raw_data,
                cfg,
                backend=args.backend,
                optimizer_mode=args.optimizer_mode,
                warm_start_candidates=warm_cands if cfg.free_init else None,
                unified_eval=args.unified_eval,
            )
            report["dataset"] = ds
            report["input_path"] = str(in_path)
            report["raw_input_path"] = str(raw_path)

            out_dir = args.output_root / ds / cfg.level_id
            save_json(out_dir / "layout.json", layout)
            save_json(out_dir / "report.json", report)

            m3 = report["metrics_3d"]
            m2 = report["metrics_2d"]
            ov = report["overlaps"]
            mm = report["mental_map_vs_input"]
            tm = report["timing"]
            bs = report.get("bounds_summary") or {}
            init_sel = report.get("init_selection") or {}
            print(
                f"  -> DONE {ds}/{cfg.level_id}: K={m3['K']}, B={m3['B_pillar_length']:.0f}, "
                f"P={m3['P_penetration_inclusive']}, FP4(span/med/core)={m3['proj35_4dir_mean_fp']:.1f}/"
                f"{m3.get('proj4_median_edge_mean_fp')}/{m3.get('proj4_core_q5_95_mean_fp')}, "
                f"ov0={ov['shared_0']}/{ov['total']}, lb_topo={bs.get('combined_topo_lower_bound')}, "
                f"init={init_sel.get('selected', 'input')}, mean_reg={m2['mean_regularity_ratio']:.3f} "
                f"(worst={m2['worst_regularity_ratio']:.2f}), concave={m2['concave_faces']}, "
                f"FI(cov)={m2['false_inclusion_covers']}, "
                f"kNN5={mm['knn_preservation_k5']:.3f}, disp_mean={mm['displacement_norm_span']['mean']:.4f}, "
                f"valid_err={report['verification']['invalid_faces']}/{report['verification']['same_layer_overlap_violations']}, "
                f"time={tm['total_seconds']:.2f}s (solve={tm['solve_seconds']:.2f}s, init={tm['init_seconds']:.2f}s, "
                f"xy={tm['xy_opt_seconds']:.2f}s, z={tm['inter_z_seconds'] + tm['final_z_seconds']:.2f}s, eval={tm['eval_seconds']:.2f}s)",
                flush=True,
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
