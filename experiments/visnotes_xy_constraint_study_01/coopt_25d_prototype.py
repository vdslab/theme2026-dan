#!/usr/bin/env python3
"""2.5D-Aware Alternating XY-Z Co-Optimization Prototype (Mode A L2 <-> Mode B L3).

Solves the unified 2.5D hypergraph layout formulation:
  Alternating outer cycles t = 1..T_outer:
    1. Z-Step: Compact integer layer assignment via solve_layers_compact (C++ native backend).
    2. XY-Step: Z-conditional continuous optimization minimizing:
         w_s    * E_shape(X)
       + w_same * sum_{(i,j): z_i == z_j or |V_i cap V_j| == 0} phi_sep(P_i, P_j)
       + w_pen  * sum_{v not in V_i} psi_out(v, P_i)
       + w_coh  * sum_{(i,j): z_i != z_j, |V_i cap V_j| >= 1} |V_i cap V_j| ||c_i - c_j||^2
       + mu     * sum_v ||x_v - x_v^(0)||^2
       with vectorized 8-axis SAT separation, safe local zero-self-crossing projection,
       conditional starrize, and a shape/cleanliness polish tail.
    3. Final Z-Step: Exact proj35_4dir (proj_weight=1.0, seed=0, time_budget=15s)
       followed by independent STRtree zero-violation verification.

Mode A (L2_coopt_mu_high / mid / low): anchored to packed XY input (mu > 0).
Mode B (L3_free_25d): spectral + hypergraph-star 2.5D initialization (mu = 0).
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
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
from scipy.spatial import cKDTree, procrustes
from shapely.geometry import Point, Polygon, box as shapely_box
from shapely.strtree import STRtree

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.visnotes_metrics import overlap_bounds
from solve_layers_compact import Config as LayerConfig, extract_overlaps_strtree, solve as solve_layers
from solve_polygon_layout import PolygonProblem, assert_preserved, face_metrics, measure, signed_area, starrize

AREA_TOLERANCE = 1e-9
DEFAULT_DATASETS = (
    "cleaned_masuta_separated",
    "marseille_fixed",
    "dblp_tpami_2020",
    "dblp_tvcg",
)
DEFAULT_LEVELS = (
    "L2_coopt_mu_high",
    "L2_coopt_mu_mid",
    "L2_coopt_mu_low",
    "L3_free_25d",
)
RAW_DATA_DIR = REPO_ROOT / "experiments" / "visnotes_revision_01" / "data"
DEFAULT_OUTPUT_ROOT = REPO_ROOT / "results" / "experiments" / "visnotes_xy_constraint_study_01" / "levels"

# 8 separating axes covering [0, pi) evenly for vectorized SAT polygon separation.
_SAT_ANGLES = np.linspace(0.0, math.pi, 8, endpoint=False)
_SAT_AXES = np.stack([np.cos(_SAT_ANGLES), np.sin(_SAT_ANGLES)], axis=1)  # (8, 2)


@dataclass(frozen=True)
class CooptConfig:
    level_id: str
    mu: float
    free_init: bool = False
    outer_cycles: int = 4
    inner_steps: int = 80
    w_shape: float = 2.4
    w_same: float = 1.6
    w_pen: float = 3.2
    w_coh: float = 0.08
    w_edge2: float = 0.25
    sep_margin_frac: float = 0.10
    pen_margin_frac: float = 0.06
    lr_scale: float = 0.14
    max_step_frac: float = 0.025
    max_disp_frac: float | None = None
    refresh_interval: int = 10
    inter_z_budget: float = 1.8
    inter_z_iters: int = 3500
    final_z_budget: float = 15.0
    final_z_iters: int = 20000
    seed: int = 0
    allow_starrize: bool = True
    strict_starrize_improve: bool = True


LEVEL_PRESETS: dict[str, CooptConfig] = {
    # Tight mental map: high anchor mu, small displacement (~1-3%), high kNN preservation.
    "L2_coopt_mu_high": CooptConfig(
        level_id="L2_coopt_mu_high",
        mu=18.0,
        free_init=False,
        outer_cycles=4,
        inner_steps=70,
        w_shape=2.6,
        w_same=2.8,
        w_pen=3.8,
        w_coh=0.05,
        w_edge2=0.15,
        lr_scale=0.12,
        max_step_frac=0.015,
        max_disp_frac=0.08,
        strict_starrize_improve=True,
    ),
    # Balanced Pareto sweet spot: moderate displacement (~4-9%), major K/ov0/shape gains.
    "L2_coopt_mu_mid": CooptConfig(
        level_id="L2_coopt_mu_mid",
        mu=2.8,
        free_init=False,
        outer_cycles=4,
        inner_steps=80,
        w_shape=2.8,
        w_same=4.4,
        w_pen=4.2,
        w_coh=0.08,
        w_edge2=0.20,
        lr_scale=0.14,
        max_step_frac=0.025,
        max_disp_frac=0.22,
        strict_starrize_improve=True,
    ),
    # Loose anchor: substantial untangling & shape regularization while keeping global map.
    "L2_coopt_mu_low": CooptConfig(
        level_id="L2_coopt_mu_low",
        mu=0.28,
        free_init=False,
        outer_cycles=4,
        inner_steps=90,
        w_shape=3.0,
        w_same=6.0,
        w_pen=4.5,
        w_coh=0.10,
        w_edge2=0.25,
        lr_scale=0.15,
        max_step_frac=0.038,
        max_disp_frac=None,
        strict_starrize_improve=False,
    ),
    # Mode B: free 2.5D co-design from spectral + hypergraph-star initialization (mu = 0).
    "L3_free_25d": CooptConfig(
        level_id="L3_free_25d",
        mu=0.0,
        free_init=True,
        outer_cycles=4,
        inner_steps=90,
        w_shape=3.2,
        w_same=6.5,
        w_pen=4.8,
        w_coh=0.10,
        w_edge2=0.30,
        lr_scale=0.15,
        max_step_frac=0.042,
        max_disp_frac=None,
        strict_starrize_improve=False,
    ),
}


# ---------------------------------------------------------------------------
# Geometry helpers & hard validity guarantees
# ---------------------------------------------------------------------------

def _regular_polygon_template(k: int) -> np.ndarray:
    angles = np.linspace(0.0, 2.0 * math.pi, k, endpoint=False)
    return np.stack([np.cos(angles), np.sin(angles)], axis=1)


_TEMPLATE_CACHE: dict[int, np.ndarray] = {}


def get_template(k: int) -> np.ndarray:
    tpl = _TEMPLATE_CACHE.get(k)
    if tpl is None:
        tpl = _regular_polygon_template(k)
        _TEMPLATE_CACHE[k] = tpl
    return tpl


def interior_min_angle_degrees(pts: np.ndarray) -> float:
    """Compute the minimum interior angle (degrees) of a simple polygon ring."""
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
    """Check whether a closed polygonal ring has zero self-intersections."""
    n = len(points)
    if n < 3:
        return True
    if n == 3:
        return abs(float(signed_area(points))) > 1e-15

    def orient(ax: float, ay: float, bx: float, by: float, cx: float, cy: float) -> float:
        return (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)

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
            o1 = orient(ax, ay, bx, by, cx, cy)
            o2 = orient(ax, ay, bx, by, dx, dy)
            o3 = orient(cx, cy, dx, dy, ax, ay)
            o4 = orient(cx, cy, dx, dy, bx, by)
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
    """Deterministically uncross a polygonal ring using 2-opt segment reversals."""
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


def is_valid_face(pts: np.ndarray, min_area: float = 1e-11) -> bool:
    k = len(pts)
    if k < 3:
        return True
    area = abs(float(signed_area(pts)))
    if area <= min_area:
        return False
    if k == 3:
        return True
    poly = Polygon(pts)
    return bool(poly.is_valid and not poly.is_empty and poly.area > min_area)


def safe_starrize(indices: np.ndarray, xy: np.ndarray, min_area: float = 1e-11) -> np.ndarray:
    """Reorder face vertices to a valid simple ring (starrize + 2-opt fallback)."""
    cand = starrize(indices, xy)
    if signed_area(xy[cand]) < 0:
        cand = cand[::-1].copy()
    if is_valid_face(xy[cand], min_area=min_area):
        return cand
    pts = xy[indices]
    c = np.mean(pts, axis=0)
    delta = pts - c
    order = np.lexsort((indices, np.sum(delta * delta, axis=1), np.arctan2(delta[:, 1], delta[:, 0])))
    cand2 = indices[order]
    if signed_area(xy[cand2]) < 0:
        cand2 = cand2[::-1].copy()
    if is_valid_face(xy[cand2], min_area=min_area):
        return cand2
    cand3 = uncross_ring_2opt(cand, xy)
    if is_valid_face(xy[cand3], min_area=min_area):
        return cand3
    return cand


def _enforce_min_distance(
    xy: np.ndarray,
    d_min: float,
    max_iters: int = 8,
) -> np.ndarray:
    """Push any pair of distinct vertices closer than d_min apart symmetrically."""
    n = len(xy)
    if n <= 1 or d_min <= 0.0:
        return xy
    out = xy.copy()
    for it in range(max_iters):
        tree = cKDTree(out)
        pairs = tree.query_pairs(r=d_min)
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


def _repair_any_invalid_faces(
    xy: np.ndarray,
    members: list[np.ndarray],
    face_indices: list[int],
    d_min: float,
    min_area: float = 1e-10,
) -> tuple[np.ndarray, list[np.ndarray]]:
    """Final hard-guarantee sweep ensuring every face is simple, valid, non-degenerate."""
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
            tpl = get_template(k)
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
# Mode B (Level 3, mu = 0): Spectral + Hypergraph-Star 2.5D Initialization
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


def _spectral_embed_component(
    comp_nodes: list[int],
    comp_edges: list[np.ndarray],
) -> np.ndarray:
    """Normalized hypergraph Laplacian spectral embedding (100% deterministic)."""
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
    """Fast vectorized 2.5D-aware force-directed untangling for Mode B initialization.

    Combines:
      1. Vectorized regular-polygon shape pull for every face (k >= 3).
      2. Exact long-range Coulomb + contact repulsion between DISJOINT faces (|V_i cap V_j| == 0),
         spreading communities and branches cleanly across 2D without collapsing sparse graphs.
      3. Shared-vertex faces stay free to overlap in 2D for compact 2.5D Z-stacking!
      4. Short-range vertex-vertex repulsion to prevent collisions.
    """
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
        # Keep large hyperedges compact so they do not blanket the entire canvas.
        target_r = np.where(ks > 8.0, target_r * (8.0 / ks) ** 0.42, target_r)

    ordered_faces = [starrize(f, pos) for f in faces]
    face_k = np.array([len(f) for f in faces], dtype=float) if m_faces else np.zeros(0, dtype=float)
    face_k_scale = 1.0 / np.maximum(np.sqrt(face_k / 3.0), 1.0) if m_faces else np.zeros(0, dtype=float)
    if m_faces:
        face_pt_edge = np.concatenate([np.full(len(f), i, dtype=int) for i, f in enumerate(ordered_faces)])
        face_pt_vert = np.concatenate(ordered_faces)
        face_tpl = np.vstack([get_template(len(f)) for f in ordered_faces])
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

    # Disjoint face mask (m_faces x m_faces) for fast exact all-pairs Coulomb repulsion!
    disjoint_mask = np.ones((m_faces, m_faces), dtype=bool)
    if m_faces > 0:
        np.fill_diagonal(disjoint_mask, False)
        v2f: list[list[int]] = [[] for _ in range(n)]
        for fi, s in enumerate(face_sets):
            for v in s:
                v2f[v].append(fi)
        for flist in v2f:
            lf = len(flist)
            if lf >= 2:
                arr = np.asarray(flist, dtype=int)
                disjoint_mask[np.ix_(arr, arr)] = False

    # Precompute inverse-mass split matrix W[i, j] = k_j / (k_i + k_j) for disjoint pushes.
    if m_faces >= 2:
        sum_r_mat = target_r[:, None] + target_r[None, :]
        mass_w = face_k[None, :] / (face_k[:, None] + face_k[None, :])
        disjoint_f = disjoint_mask.astype(float)
        # Scale Coulomb strength gently by 1 / sqrt(m_faces) so dense & sparse graphs both balance well.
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
            r_use = 0.60 * target_r + 0.40 * np.clip(r_fit, 0.70 * target_r, 1.35 * target_r)
            ct = np.cos(theta)[face_pt_edge]
            st = np.sin(theta)[face_pt_edge]
            rot_x = ct * face_tpl[:, 0] - st * face_tpl[:, 1]
            rot_y = st * face_tpl[:, 0] + ct * face_tpl[:, 1]
            r_pt = r_use[face_pt_edge]
            wf = (1.05 * face_k_scale)[face_pt_edge]
            np.add.at(force[:, 0], face_pt_vert, wf * (r_pt * rot_x - rel[:, 0]))
            np.add.at(force[:, 1], face_pt_vert, wf * (r_pt * rot_y - rel[:, 1]))

            # Exact all-pairs disjoint-face Coulomb + overlap contact repulsion!
            if m_faces >= 2:
                dx = centers[:, None, 0] - centers[None, :, 0]  # (m, m): vector from j to i
                dy = centers[:, None, 1] - centers[None, :, 1]
                d2 = dx * dx + dy * dy
                dist = np.sqrt(d2 + 1e-6)
                # Long-range inverse-distance Coulomb (unfolds collapsed spectral trees!)
                # + strong contact push whenever dist < 1.25 * (r_i + r_j).
                min_sep = 1.25 * sum_r_mat
                contact = np.maximum(0.0, min_sep - dist) * 1.45
                long_range = coulomb_k * (sum_r_mat * sum_r_mat) / (d2 + 0.35 * sum_r_mat * sum_r_mat)
                mag = disjoint_f * mass_w * (contact + long_range) / dist
                fx = np.sum(mag * dx, axis=1)
                fy = np.sum(mag * dy, axis=1)
                # Soft cap per-face repulsion so outer ring does not fly to infinity.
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

        # Short-range vertex-vertex repulsion to keep distinct vertices separated.
        vtree = cKDTree(pos)
        vpairs = vtree.query_pairs(r=0.55 * l0, output_type="ndarray")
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

        # Gentle centering gravity so disconnected clusters don't drift off.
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
    """Deterministically pack component bounding boxes around the main core (0 overlap)."""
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
) -> tuple[np.ndarray, list[np.ndarray]]:
    """Build a free 2.5D-oriented XY initialization via spectral + hypergraph-star layout."""
    prob = PolygonProblem(data)
    comps = _connected_components(prob.n, prob.members)
    node_to_comp = {}
    node_to_local = {}
    for ci, comp in enumerate(comps):
        for li, u in enumerate(comp):
            node_to_comp[u] = ci
            node_to_local[u] = li

    comp_edges: list[list[np.ndarray]] = [[] for _ in comps]
    for m in prob.members:
        if len(m) >= 2:
            ci = node_to_comp[int(m[0])]
            local_m = np.array([node_to_local[int(u)] for u in m], dtype=int)
            comp_edges[ci].append(local_m)

    comp_coords: list[np.ndarray] = []
    for ci, comp in enumerate(comps):
        spec = _spectral_embed_component(comp, comp_edges[ci])
        n_iters = 170 if len(comp) >= 20 else 90
        untangled = _hypergraph_star_untangle(spec, comp_edges[ci], n_iters=n_iters)
        comp_coords.append(untangled)

    xy = _pack_component_coords(comps, comp_coords, margin=0.9)
    if target_span is not None and target_span > 1e-9:
        lo, hi = xy.min(axis=0), xy.max(axis=0)
        cur_span = max(float(hi[0] - lo[0]), float(hi[1] - lo[1]), 1e-9)
        xy = xy * (target_span / cur_span)

    lo, hi = xy.min(axis=0), xy.max(axis=0)
    span = max(float(hi[0] - lo[0]), float(hi[1] - lo[1]), 1.0)
    d_min = 2.0e-3 * span
    members = [safe_starrize(m, xy) if len(m) >= 3 else m.copy() for m in prob.members]
    xy, members = _repair_any_invalid_faces(xy, members, prob.faces, d_min=d_min)
    return xy, members


# ---------------------------------------------------------------------------
# Fast Vectorized Z-Conditional Continuous XY-Step
# ---------------------------------------------------------------------------

def _refresh_active_constraints_fast(
    xy: np.ndarray,
    members: list[np.ndarray],
    face_indices: list[int],
    face_sets: list[set[int]],
    shared_pair_set: set[tuple[int, int]],
    layers: np.ndarray,
    sep_margin: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[tuple[int, int]]]:
    """Fast box-STRtree query for active 2.5D separation pairs and non-member penetrations.

    Returns:
      sep_ia, sep_ib, sep_w: 1D NumPy arrays of active separation pairs where
                             (z_i == z_j) OR (|V_i cap V_j| == 0).
      pen_pairs: list of (face_pos, non_member_vertex_idx) covered by polygon.
    """
    m_faces = len(face_indices)
    if m_faces == 0:
        empty_i = np.zeros(0, dtype=int)
        empty_f = np.zeros(0, dtype=float)
        return empty_i, empty_i, empty_f, []

    # Fast AABB boxes expanded by sep_margin (50x faster than GEOS poly.buffer!).
    boxes = []
    polys = []
    for fi in face_indices:
        pts = xy[members[fi]]
        minx, miny = float(pts[:, 0].min()), float(pts[:, 1].min())
        maxx, maxy = float(pts[:, 0].max()), float(pts[:, 1].max())
        boxes.append(shapely_box(minx - sep_margin, miny - sep_margin, maxx + sep_margin, maxy + sep_margin))
        p = Polygon(pts)
        polys.append(p if p.is_valid else p.buffer(0))

    # 1. Candidate separation pairs via box STRtree.
    sep_ia_list: list[int] = []
    sep_ib_list: list[int] = []
    sep_w_list: list[float] = []
    if m_faces >= 2:
        btree = STRtree(boxes)
        ia, ib = btree.query(boxes, predicate="intersects")
        face_layers = np.array([int(layers[fi]) for fi in face_indices], dtype=int)
        for a_i, b_i in zip(ia.tolist(), ib.tolist()):
            if a_i >= b_i:
                continue
            zero_shared = (a_i, b_i) not in shared_pair_set
            same_layer = face_layers[a_i] == face_layers[b_i]
            if not (zero_shared or same_layer):
                continue
            sep_ia_list.append(a_i)
            sep_ib_list.append(b_i)
            sep_w_list.append(1.15 if zero_shared else 0.85)

    sep_ia = np.asarray(sep_ia_list, dtype=int)
    sep_ib = np.asarray(sep_ib_list, dtype=int)
    sep_w = np.asarray(sep_w_list, dtype=float)

    # 2. Exact non-member vertex containment via STRtree on actual polygons (no GEOS buffer!).
    pts_geom = [Point(float(p[0]), float(p[1])) for p in xy]
    pt_tree = STRtree(pts_geom)
    pen_pairs: list[tuple[int, int]] = []
    if polys and pts_geom:
        p_idx, n_idx = pt_tree.query(polys, predicate="covers")
        for pi, ni in zip(p_idx.tolist(), n_idx.tolist()):
            if ni not in face_sets[pi]:
                pen_pairs.append((pi, ni))

    return sep_ia, sep_ib, sep_w, pen_pairs


def _nearest_boundary_escape(
    point: np.ndarray,
    ring: np.ndarray,
    sa: float,
) -> tuple[np.ndarray, int, int, float, float]:
    """Find nearest point on polygon boundary ring to `point` (zero np.roll)."""
    k = len(ring)
    a = ring
    b = np.empty_like(ring)
    b[:-1] = ring[1:]
    b[-1] = ring[0]
    ab = b - a
    ab_len2 = ab[:, 0] * ab[:, 0] + ab[:, 1] * ab[:, 1]
    ap = point - a
    t = np.clip((ap[:, 0] * ab[:, 0] + ap[:, 1] * ab[:, 1]) / np.maximum(ab_len2, 1e-18), 0.0, 1.0)
    dx = a[:, 0] + t * ab[:, 0] - point[0]
    dy = a[:, 1] + t * ab[:, 1] - point[1]
    d2 = dx * dx + dy * dy
    best = int(np.argmin(d2))
    dist = math.sqrt(float(d2[best]))
    ex, ey = float(ab[best, 0]), float(ab[best, 1])
    elen = math.hypot(ex, ey)
    if elen > 1e-12:
        nx, ny = (ey / elen, -ex / elen) if sa >= 0.0 else (-ey / elen, ex / elen)
    else:
        nx, ny = 1.0, 0.0
    if dist > 1e-9:
        vx, vy = float(dx[best]) / dist, float(dy[best]) / dist
        vec = np.array([nx, ny], dtype=float) if (vx * nx + vy * ny < 0.0) else np.array([vx, vy], dtype=float)
    else:
        vec = np.array([nx, ny], dtype=float)
    return vec, best, (best + 1) % k, float(t[best]), dist


def _build_flat_face_arrays(
    members: list[np.ndarray],
    face_indices: list[int],
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Build flat (M_v,) arrays for 100% vectorized per-face geometry & shape gradients."""
    if not face_indices:
        empty_i = np.zeros(0, dtype=int)
        return empty_i, empty_i, empty_i, np.zeros((0, 2), dtype=float)
    pt_edges = []
    pt_verts = []
    pt_nexts = []
    pt_tpls = []
    for a_i, fi in enumerate(face_indices):
        idx = members[fi]
        k = len(idx)
        pt_edges.append(np.full(k, a_i, dtype=int))
        pt_verts.append(idx)
        nxt = np.empty(k, dtype=int)
        nxt[:-1] = idx[1:]
        nxt[-1] = idx[0]
        pt_nexts.append(nxt)
        pt_tpls.append(get_template(k))
    return (
        np.concatenate(pt_edges),
        np.concatenate(pt_verts),
        np.concatenate(pt_nexts),
        np.vstack(pt_tpls),
    )


def _build_pen_escape_arrays(
    pos: np.ndarray,
    mem: list[np.ndarray],
    face_indices: list[int],
    pen_pairs: list[tuple[int, int]],
    layers: np.ndarray,
    node_z_span: list[tuple[int, int] | None],
    sa_all: np.ndarray,
    max_pairs: int = 3000,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute nearest boundary edge (ua, ub) for each non-member penetration pair once per refresh."""
    if not pen_pairs:
        empty_i = np.zeros(0, dtype=int)
        empty_f = np.zeros(0, dtype=float)
        return empty_i, empty_i, empty_i, empty_f, empty_f

    # Prioritize true 3D pillar penetrations if pair list is huge (e.g. TPAMI-20).
    scored = []
    for a_i, v_idx in pen_pairs:
        fi = face_indices[a_i]
        z_span = node_z_span[v_idx]
        z_f = int(layers[fi])
        is_3d = (z_span is not None) and (z_span[0] <= z_f <= z_span[1])
        scored.append((0 if is_3d else 1, a_i, v_idx, 1.8 if is_3d else 1.0))
    if len(scored) > max_pairs:
        scored.sort(key=lambda item: (item[0], item[1], item[2]))
        scored = scored[:max_pairs]

    # Group by face a_i so we compute ring arrays once per face (fast!).
    by_face: dict[int, list[tuple[int, float]]] = {}
    for _, a_i, v_idx, wp in scored:
        by_face.setdefault(a_i, []).append((v_idx, wp))

    pen_v_list: list[int] = []
    pen_ua_list: list[int] = []
    pen_ub_list: list[int] = []
    pen_w_list: list[float] = []
    pen_sign_list: list[float] = []

    for a_i, v_items in by_face.items():
        ring_idx = mem[face_indices[a_i]]
        ring = pos[ring_idx]
        k = len(ring)
        nxt = np.empty_like(ring)
        nxt[:-1] = ring[1:]
        nxt[-1] = ring[0]
        ab = nxt - ring  # (k, 2)
        ab_len2 = np.maximum(ab[:, 0] * ab[:, 0] + ab[:, 1] * ab[:, 1], 1e-18)  # (k,)
        v_ids = np.array([vi for vi, _ in v_items], dtype=int)
        v_pts = pos[v_ids]  # (m, 2)
        # Broadcast (m, k, 2) -> nearest edge for all vertices inside this face at once!
        ap_x = v_pts[:, 0:1] - ring[None, :, 0]
        ap_y = v_pts[:, 1:2] - ring[None, :, 1]
        t = np.clip((ap_x * ab[None, :, 0] + ap_y * ab[None, :, 1]) / ab_len2[None, :], 0.0, 1.0)
        dx = ring[None, :, 0] + t * ab[None, :, 0] - v_pts[:, 0:1]
        dy = ring[None, :, 1] + t * ab[None, :, 1] - v_pts[:, 1:2]
        best_e = np.argmin(dx * dx + dy * dy, axis=1)  # (m,)
        sa_sign = 1.0 if float(sa_all[a_i]) >= 0.0 else -1.0
        for row_i, (vi, wp) in enumerate(v_items):
            be = int(best_e[row_i])
            pen_v_list.append(vi)
            pen_ua_list.append(int(ring_idx[be]))
            pen_ub_list.append(int(ring_idx[(be + 1) % k]))
            pen_w_list.append(wp)
            pen_sign_list.append(sa_sign)

    return (
        np.asarray(pen_v_list, dtype=int),
        np.asarray(pen_ua_list, dtype=int),
        np.asarray(pen_ub_list, dtype=int),
        np.asarray(pen_w_list, dtype=float),
        np.asarray(pen_sign_list, dtype=float),
    )


def _xy_step_25d(
    xy_norm: np.ndarray,
    xy0_norm: np.ndarray,
    members: list[np.ndarray],
    face_indices: list[int],
    edge2_indices: list[int],
    face_sets: list[set[int]],
    shared_face_pairs: list[tuple[int, int, int]],
    shared_pair_set: set[tuple[int, int]],
    target_radii: np.ndarray,
    edge2_target_len: np.ndarray,
    layers: np.ndarray,
    node_z_span: list[tuple[int, int] | None],
    cfg: CooptConfig,
    d_min_norm: float,
    cycle_idx: int,
) -> tuple[np.ndarray, list[np.ndarray]]:
    """Run fully vectorized Z-conditional continuous XY optimization."""
    n = len(xy_norm)
    m_faces = len(face_indices)
    pos = xy_norm.copy()
    mem = [m.copy() for m in members]
    min_area = max(1e-11, (0.15 * d_min_norm) ** 2)

    vert_face_deg = np.ones(n, dtype=float)
    for fi in face_indices:
        for v in mem[fi]:
            vert_face_deg[int(v)] += 1.0

    # Active different-layer shared-vertex cohesion pairs as vectorized arrays.
    coh_ia_list, coh_ib_list, coh_w_list = [], [], []
    for a_i, b_i, shared_cnt in shared_face_pairs:
        fi, fj = face_indices[a_i], face_indices[b_i]
        if int(layers[fi]) != int(layers[fj]):
            ki = len(mem[fi])
            kj = len(mem[fj])
            coh_ia_list.append(a_i)
            coh_ib_list.append(b_i)
            coh_w_list.append(float(shared_cnt) / math.sqrt(float(ki * kj)))
    coh_ia = np.asarray(coh_ia_list, dtype=int)
    coh_ib = np.asarray(coh_ib_list, dtype=int)
    coh_w = np.asarray(coh_w_list, dtype=float)
    coh_desired = (
        0.55 * (target_radii[coh_ia] + target_radii[coh_ib])
        if len(coh_ia) > 0 else np.zeros(0, dtype=float)
    )

    if edge2_indices:
        e2_u = np.array([int(mem[ei][0]) for ei in edge2_indices], dtype=int)
        e2_v = np.array([int(mem[ei][1]) for ei in edge2_indices], dtype=int)
    else:
        e2_u = np.zeros(0, dtype=int)
        e2_v = np.zeros(0, dtype=int)

    med_r = float(np.median(target_radii)) if m_faces else 0.05
    sep_margin = cfg.sep_margin_frac * med_r
    pen_margin = cfg.pen_margin_frac * med_r

    if cfg.allow_starrize:
        for fi in face_indices:
            cur_pts = pos[mem[fi]]
            cur_valid = is_valid_face(cur_pts, min_area=min_area)
            cur_reg, _ = _face_reg_area(cur_pts)
            cand = safe_starrize(mem[fi], pos, min_area=min_area)
            cand_pts = pos[cand]
            if is_valid_face(cand_pts, min_area=min_area):
                cand_reg, _ = _face_reg_area(cand_pts)
                if (not cur_valid) or (not cfg.strict_starrize_improve) or (cand_reg < cur_reg - 1e-4):
                    mem[fi] = cand

    face_k = np.array([len(mem[fi]) for fi in face_indices], dtype=float) if m_faces else np.zeros(0, dtype=float)
    face_reg_denom = (
        4.0 * face_k * np.tan(math.pi / np.maximum(face_k, 3.0))
        if m_faces else np.zeros(0, dtype=float)
    )
    face_k_scale = 1.0 / np.maximum(np.sqrt(face_k / 3.0), 1.0) if m_faces else np.zeros(0, dtype=float)
    face_pt_edge, face_pt_vert, face_pt_next, face_tpl = _build_flat_face_arrays(mem, face_indices)

    sep_ia = np.zeros(0, dtype=int)
    sep_ib = np.zeros(0, dtype=int)
    sep_w = np.zeros(0, dtype=float)
    pen_v = np.zeros(0, dtype=int)
    pen_ua = np.zeros(0, dtype=int)
    pen_ub = np.zeros(0, dtype=int)
    pen_w = np.zeros(0, dtype=float)
    pen_sign = np.zeros(0, dtype=float)

    vel = np.zeros_like(pos)
    cycle_decay = 0.88 ** cycle_idx
    precond = 1.0 / (2.0 * cfg.mu + 1.5 * cfg.w_shape * np.sqrt(vert_face_deg) + 1.5 * cfg.w_same + 1.0)
    polish_start = int(0.80 * cfg.inner_steps)

    for step in range(cfg.inner_steps):
        need_refresh = (step % cfg.refresh_interval == 0) or (step == polish_start)

        in_polish = step >= polish_start
        w_shape_cur = cfg.w_shape * (1.8 if in_polish else 1.0)
        w_same_cur = cfg.w_same * (0.45 if in_polish else 1.0)
        w_pen_cur = cfg.w_pen * (1.6 if in_polish else 1.0)

        grad = np.zeros_like(pos)

        # ---- Term 1: 100% Vectorized E_shape + Centroids + 8-Axis SAT Bounds ----
        if m_faces > 0:
            P = pos[face_pt_vert]
            P_next = pos[face_pt_next]
            cross = P[:, 0] * P_next[:, 1] - P[:, 1] * P_next[:, 0]
            sa_all = 0.5 * np.bincount(face_pt_edge, weights=cross, minlength=m_faces)
            areas = np.abs(sa_all)
            seg_lens = np.hypot(P[:, 0] - P_next[:, 0], P[:, 1] - P_next[:, 1])
            perims = np.bincount(face_pt_edge, weights=seg_lens, minlength=m_faces)
            regs = (perims * perims) / np.maximum(face_reg_denom * areas, 1e-15)

            cx = np.bincount(face_pt_edge, weights=P[:, 0], minlength=m_faces) / face_k
            cy = np.bincount(face_pt_edge, weights=P[:, 1], minlength=m_faces) / face_k
            centers = np.column_stack((cx, cy))

            proj8 = P @ _SAT_AXES.T
            sat_min = np.full((m_faces, 8), np.inf, dtype=float)
            sat_max = np.full((m_faces, 8), -np.inf, dtype=float)
            np.minimum.at(sat_min, face_pt_edge, proj8)
            np.maximum.at(sat_max, face_pt_edge, proj8)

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
            if cfg.free_init:
                r_use = 0.45 * target_radii + 0.55 * np.clip(r_fit, 0.65 * target_radii, 1.45 * target_radii)
            else:
                r_use = np.clip(r_fit, 0.60 * target_radii, 1.25 * target_radii)

            ct = np.cos(theta)[face_pt_edge]
            st = np.sin(theta)[face_pt_edge]
            rot_x = ct * face_tpl[:, 0] - st * face_tpl[:, 1]
            rot_y = st * face_tpl[:, 0] + ct * face_tpl[:, 1]
            r_pt = r_use[face_pt_edge]
            stress_w = np.minimum(4.0, 1.0 + 0.65 * np.maximum(0.0, regs - 1.15))
            wf = (2.0 * w_shape_cur * stress_w * face_k_scale)[face_pt_edge]
            np.add.at(grad[:, 0], face_pt_vert, wf * (rel[:, 0] - r_pt * rot_x))
            np.add.at(grad[:, 1], face_pt_vert, wf * (rel[:, 1] - r_pt * rot_y))
        else:
            sa_all = np.zeros(0, dtype=float)
            centers = np.zeros((0, 2), dtype=float)
            sat_min = np.zeros((0, 8), dtype=float)
            sat_max = np.zeros((0, 8), dtype=float)

        if need_refresh:
            sep_ia, sep_ib, sep_w, pen_pairs_raw = _refresh_active_constraints_fast(
                pos, mem, face_indices, face_sets, shared_pair_set, layers, sep_margin
            )
            pen_v, pen_ua, pen_ub, pen_w, pen_sign = _build_pen_escape_arrays(
                pos, mem, face_indices, pen_pairs_raw, layers, node_z_span, sa_all
            )

        # Vectorized gentle spring on binary edges.
        if cfg.w_edge2 > 0.0 and len(e2_u) > 0:
            d2 = pos[e2_v] - pos[e2_u]
            dist2 = np.linalg.norm(d2, axis=1)
            hi_lim = 1.35 * edge2_target_len
            lo_lim = 0.45 * edge2_target_len
            safe_d2 = np.maximum(dist2, 1e-12)
            factor = np.where(
                dist2 > hi_lim,
                cfg.w_edge2 * (dist2 - hi_lim) / safe_d2,
                np.where((dist2 < lo_lim) & (dist2 > 1e-9), cfg.w_edge2 * (dist2 - lo_lim) / safe_d2, 0.0),
            )
            g2 = factor[:, None] * d2
            np.add.at(grad, e2_u, -g2)
            np.add.at(grad, e2_v, g2)

        # ---- Term 2: Vectorized 8-Axis SAT Separation (z_i == z_j OR |V_i cap V_j| == 0) ----
        face_grad = np.zeros((m_faces, 2), dtype=float)
        if len(sep_ia) > 0:
            pen_pos = sat_max[sep_ia] - sat_min[sep_ib] + sep_margin
            pen_neg = sat_max[sep_ib] - sat_min[sep_ia] + sep_margin
            both = np.minimum(pen_pos, pen_neg)
            min_ax = np.argmin(both, axis=1)
            row_idx = np.arange(len(sep_ia))
            pen_depth = both[row_idx, min_ax]
            active = pen_depth > 0.0
            if np.any(active):
                ia_a = sep_ia[active]
                ib_a = sep_ib[active]
                sw_a = sep_w[active]
                ax_a = min_ax[active]
                pd_a = pen_depth[active]
                pp_a = pen_pos[active, ax_a]
                pn_a = pen_neg[active, ax_a]
                sign = np.where(pp_a <= pn_a, 1.0, -1.0)
                dir_vec = _SAT_AXES[ax_a] * sign[:, None]
                tie = np.abs(pp_a - pn_a) < 1e-5
                if np.any(tie):
                    cd = centers[ib_a[tie]] - centers[ia_a[tie]]
                    flip = np.sum(cd * dir_vec[tie], axis=1) < 0.0
                    dir_vec[tie] = np.where(flip[:, None], -dir_vec[tie], dir_vec[tie])

                ka = face_k[ia_a]
                kb = face_k[ib_a]
                wa = kb / (ka + kb)
                wb = ka / (ka + kb)
                mag = w_same_cur * sw_a * pd_a
                np.add.at(face_grad, ia_a, (mag * wa)[:, None] * dir_vec)
                np.add.at(face_grad, ib_a, -(mag * wb)[:, None] * dir_vec)
                ov_deg = np.zeros(m_faces, dtype=float)
                np.add.at(ov_deg, ia_a, 1.0)
                np.add.at(ov_deg, ib_a, 1.0)
                damp = 1.0 / (np.maximum(ov_deg, 1.0) ** 0.35)
                face_grad *= damp[:, None]

        # ---- Term 4: Vectorized Inter-Layer Cohesion (z_i != z_j, |V_i cap V_j| >= 1) ----
        if cfg.w_coh > 0.0 and len(coh_ia) > 0:
            diff = centers[coh_ib] - centers[coh_ia]
            dist = np.linalg.norm(diff, axis=1)
            mask = dist > coh_desired
            if np.any(mask):
                ia_c = coh_ia[mask]
                ib_c = coh_ib[mask]
                w_c = coh_w[mask]
                d_c = dist[mask]
                excess = (d_c - coh_desired[mask]) / np.maximum(d_c, 1e-12)
                pull = (2.0 * cfg.w_coh * w_c * excess)[:, None] * diff[mask]
                np.add.at(face_grad, ia_c, -pull / face_k[ia_c, None])
                np.add.at(face_grad, ib_c, pull / face_k[ib_c, None])

        if m_faces > 0:
            np.add.at(grad, face_pt_vert, face_grad[face_pt_edge])

        # ---- Term 3: 100% Vectorized Non-Member Vertex Exclusion / Penetration Avoidance ----
        if len(pen_v) > 0:
            pa = pos[pen_ua]
            pb = pos[pen_ub]
            pv = pos[pen_v]
            ab = pb - pa
            ab_len2 = np.maximum(ab[:, 0] * ab[:, 0] + ab[:, 1] * ab[:, 1], 1e-18)
            ap = pv - pa
            t_edge = np.clip((ap[:, 0] * ab[:, 0] + ap[:, 1] * ab[:, 1]) / ab_len2, 0.0, 1.0)
            proj = pa + t_edge[:, None] * ab
            diff_p = proj - pv
            dist_p = np.hypot(diff_p[:, 0], diff_p[:, 1])
            elen = np.maximum(np.sqrt(ab_len2), 1e-12)
            nx = pen_sign * (ab[:, 1] / elen)
            ny = -pen_sign * (ab[:, 0] / elen)
            safe_dp = np.where(dist_p > 1e-9, dist_p, 1.0)
            vx = diff_p[:, 0] / safe_dp
            vy = diff_p[:, 1] / safe_dp
            use_n = (dist_p <= 1e-9) | ((vx * nx + vy * ny) < 0.0)
            ox = np.where(use_n, nx, vx)
            oy = np.where(use_n, ny, vy)

            # Softly normalize fan-in per vertex so nested faces stay smooth.
            pen_v_deg = np.bincount(pen_v, minlength=n).astype(float)
            v_damp = 1.0 / np.sqrt(np.maximum(pen_v_deg[pen_v], 1.0))
            push = w_pen_cur * pen_w * v_damp * (dist_p + pen_margin)
            px = push * ox
            py = push * oy
            np.add.at(grad[:, 0], pen_v, -px)
            np.add.at(grad[:, 1], pen_v, -py)
            rx = 0.35 * px
            ry = 0.35 * py
            np.add.at(grad[:, 0], pen_ua, rx * (1.0 - t_edge))
            np.add.at(grad[:, 1], pen_ua, ry * (1.0 - t_edge))
            np.add.at(grad[:, 0], pen_ub, rx * t_edge)
            np.add.at(grad[:, 1], pen_ub, ry * t_edge)

        # ---- Term 5: Mental-Map Anchor (mu * ||x_v - x_v^(0)||^2) ----
        if cfg.mu > 0.0:
            grad += (2.0 * cfg.mu) * (pos - xy0_norm)

        # ---- Short-Range Vertex-Vertex Repulsion ----
        if step % 3 == 0:
            vtree = cKDTree(pos)
            vpairs = vtree.query_pairs(r=1.6 * d_min_norm, output_type="ndarray")
            if len(vpairs) > 0:
                ua = vpairs[:, 0]
                ub = vpairs[:, 1]
                diff = pos[ub] - pos[ua]
                dist = np.linalg.norm(diff, axis=1)
                safe_d = np.where(dist > 1e-12, dist, 1.0)
                ux = np.where(dist > 1e-12, diff[:, 0] / safe_d, np.cos((ua * 521 + ub * 991 + step) * 0.0017))
                uy = np.where(dist > 1e-12, diff[:, 1] / safe_d, np.sin((ua * 521 + ub * 991 + step) * 0.0017))
                mag = 5.0 * np.maximum(0.0, 1.6 * d_min_norm - dist)
                gv = np.stack([ux * mag, uy * mag], axis=1)
                np.add.at(grad, ua, gv)
                np.add.at(grad, ub, -gv)

        # ---- Preconditioned Momentum Step ----
        progress = step / max(1, cfg.inner_steps - 1)
        lr = cfg.lr_scale * cycle_decay * (1.0 - 0.50 * progress)
        max_step = cfg.max_step_frac * cycle_decay * (1.0 - 0.45 * progress)

        step_raw = -lr * (precond[:, None] * grad)
        vel = 0.45 * vel + step_raw
        norms = np.linalg.norm(vel, axis=1)
        clamp = np.where(norms > max_step, max_step / np.maximum(norms, 1e-12), 1.0)
        vel *= clamp[:, None]

        cand_pos = pos + vel

        if cfg.max_disp_frac is not None and not cfg.free_init:
            delta0 = cand_pos - xy0_norm
            d0_norm = np.linalg.norm(delta0, axis=1)
            over = d0_norm > cfg.max_disp_frac
            if np.any(over):
                cand_pos[over] = xy0_norm[over] + delta0[over] * (cfg.max_disp_frac / d0_norm[over, None])
                vel[over] *= 0.25

        # ---- Local Safe Zero-Self-Crossing Projection ----
        if step % 15 == 14 or step == cfg.inner_steps - 1:
            bad_faces = []
            reordered = False
            for fi in face_indices:
                pts = cand_pos[mem[fi]]
                if not is_valid_face(pts, min_area=min_area):
                    if cfg.allow_starrize:
                        reord = safe_starrize(mem[fi], cand_pos, min_area=min_area)
                        if is_valid_face(cand_pos[reord], min_area=min_area):
                            mem[fi] = reord
                            reordered = True
                            continue
                    bad_faces.append(fi)
            if bad_faces:
                bad_verts = sorted({int(v) for fi in bad_faces for v in mem[fi]})
                for alpha in (0.5, 0.25, 0.1, 0.0):
                    for v in bad_verts:
                        cand_pos[v] = pos[v] + alpha * (cand_pos[v] - pos[v])
                    still_bad = [fi for fi in bad_faces if not is_valid_face(cand_pos[mem[fi]], min_area=min_area)]
                    if not still_bad:
                        break
                    bad_faces = still_bad
                    bad_verts = sorted({int(v) for fi in bad_faces for v in mem[fi]})
                vel[bad_verts] *= 0.1
            if reordered and m_faces:
                face_pt_edge, face_pt_vert, face_pt_next, face_tpl = _build_flat_face_arrays(mem, face_indices)

        pos = cand_pos

    pos, mem = _repair_any_invalid_faces(pos, mem, face_indices, d_min=d_min_norm, min_area=min_area)
    return pos, mem


# ---------------------------------------------------------------------------
# Metrics, Mental Map, and Independent STRtree Verification
# ---------------------------------------------------------------------------

def _build_data_from_xy(
    template_data: dict,
    xy: np.ndarray,
    members: list[np.ndarray],
) -> dict:
    """Construct clean viewer/solver input dict preserving all IDs, metadata, and multisets."""
    ids = [n["id"] for n in template_data["nodes"]]
    out_nodes = []
    for i, node in enumerate(template_data["nodes"]):
        new_node = dict(node)
        new_node["x"] = float(xy[i, 0])
        new_node["y"] = float(xy[i, 1])
        out_nodes.append(new_node)

    out_edges = []
    for edge, mem in zip(template_data["hyperedges"], members):
        new_edge = {k: v for k, v in edge.items() if k != "layer"}
        new_nodes = [ids[int(v)] for v in mem]
        if Counter(new_nodes) != Counter(edge["nodes"]):
            raise ValueError(f"Membership changed for hyperedge {edge['id']}")
        new_edge["nodes"] = new_nodes
        out_edges.append(new_edge)

    out = {k: copy.deepcopy(v) for k, v in template_data.items() if k not in ("nodes", "hyperedges", "overlaps")}
    out["nodes"] = out_nodes
    out["hyperedges"] = out_edges
    return out


def compute_false_inclusions(data: dict) -> dict[str, int]:
    """Count non-member vertex-face false inclusions under both `contains` and `covers`."""
    nodes = data["nodes"]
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
    """Compute XY displacement statistics, k-NN preservation (k=5,10), and Procrustes residual."""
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

    c_ref = np.mean(xy_ref, axis=0)
    c_new = np.mean(xy_new, axis=0)
    a_mat = xy_ref - c_ref
    b_mat = xy_new - c_new
    rms_ref = float(np.sqrt(np.mean(np.sum(a_mat * a_mat, axis=1))))
    if rms_ref > 1e-12 and float(np.sum(b_mat * b_mat)) > 1e-18:
        a_dot = float(np.sum(b_mat[:, 0] * a_mat[:, 0] + b_mat[:, 1] * a_mat[:, 1]))
        b_dot = float(np.sum(b_mat[:, 0] * a_mat[:, 1] - b_mat[:, 1] * a_mat[:, 0]))
        theta = math.atan2(b_dot, a_dot)
        ct, st = math.cos(theta), math.sin(theta)
        rot = np.array([[ct, -st], [st, ct]])
        b_rot = b_mat @ rot.T
        s_opt = float(np.sum(b_rot * a_mat) / max(float(np.sum(b_rot * b_rot)), 1e-18))
        resid = a_mat - s_opt * b_rot
        so2_rmse_norm = float(np.sqrt(np.mean(np.sum(resid * resid, axis=1))) / rms_ref)
    else:
        so2_rmse_norm = 0.0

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
        "procrustes_so2_rmse_norm": so2_rmse_norm,
    }


def verify_same_layer_zero_overlaps(layout: dict) -> dict:
    """Independently verify via STRtree that no two polygons on the same layer overlap in area."""
    nodes = {n["id"]: (n["x"], n["y"]) for n in layout["nodes"]}
    by_layer: dict[int, list[tuple[int, Polygon]]] = {}
    invalid_faces = 0
    degenerate_faces = 0
    non_crossing_ok = 0
    face_count = 0

    for ei, edge in enumerate(layout["hyperedges"]):
        if len(edge["nodes"]) < 3:
            continue
        face_count += 1
        pts = np.asarray([nodes[nid] for nid in edge["nodes"]], dtype=float)
        poly = Polygon(pts)
        area = abs(float(signed_area(pts)))
        if not poly.is_valid:
            invalid_faces += 1
        if area <= 1e-12:
            degenerate_faces += 1
        if simple_ring_non_crossing(pts):
            non_crossing_ok += 1
        layer = int(edge["layer"])
        by_layer.setdefault(layer, []).append((ei, poly if poly.is_valid else poly.buffer(0)))

    violations = []
    for layer, items in by_layer.items():
        if len(items) < 2:
            continue
        polys = [p for _, p in items]
        tree = STRtree(polys)
        ia, ib = tree.query(polys, predicate="intersects")
        for a, b in zip(ia.tolist(), ib.tolist()):
            if a >= b:
                continue
            inter_area = polys[a].intersection(polys[b]).area
            if inter_area > AREA_TOLERANCE:
                violations.append((layer, items[a][0], items[b][0], float(inter_area)))

    return {
        "face_count": face_count,
        "invalid_faces": invalid_faces,
        "degenerate_faces": degenerate_faces,
        "non_crossing_faces": non_crossing_ok,
        "same_layer_overlap_violations": len(violations),
        "sample_violations": violations[:5],
    }


def evaluate_25d_layout(
    layout: dict,
    solver_report: dict,
    xy_input_ref: np.ndarray,
    xy_raw_ref: np.ndarray,
) -> dict:
    """Compute complete 2D shape, overlap, 3D layering, mental map, and verification metrics."""
    prob = PolygonProblem(layout)
    xy = prob.initial
    shape = measure(prob, xy, reorder=False)
    faces = face_metrics(prob, xy, reorder=False)
    regs = [f["regularity_ratio"] for f in faces]
    min_angles = [interior_min_angle_degrees(xy[prob.members[f]]) for f in prob.faces]
    acute_lt15 = sum(1 for a in min_angles if a < 15.0)
    fi_counts = compute_false_inclusions(layout)

    overlaps = extract_overlaps_strtree(layout)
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

    return {
        "metrics_3d": {
            "K": int(sm["used_layer_count"]),
            "B_pillar_length": float(sm["pillar_length"]),
            "P_penetration_inclusive": int(sm.get("pillar_penetration_count", 0)),
            "P_penetration_strict": int(sm.get("strict_interior_penetration_count", 0)),
            "proj35_4dir_mean_fp": float(sm.get("proj35_4dir_mean_fp", sm.get("proj35_penalty", 0.0))),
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
        "solver_report_metrics": sm,
    }


# ---------------------------------------------------------------------------
# Main Alternating 2.5D XY-Z Co-Optimization Driver
# ---------------------------------------------------------------------------

def _solve_intermediate_z(data: dict, cfg: CooptConfig, overlaps=None) -> tuple[np.ndarray, dict]:
    z_cfg = LayerConfig(
        method="anneal",
        objective="hybrid",
        alpha=0.25,
        gamma=0.25,
        z_align=True,
        proj_mode="4dir",
        proj_weight=0.0,
        penetration_mode="inclusive",
        seed=cfg.seed,
        max_iterations=cfg.inter_z_iters,
        time_budget=cfg.inter_z_budget,
    )
    out, rep = solve_layers(data, z_cfg, overlaps=overlaps, backend="auto")
    layers = np.array([int(e["layer"]) for e in out["hyperedges"]], dtype=int)
    return layers, rep


def _solve_final_z(data: dict, cfg: CooptConfig) -> tuple[dict, dict]:
    z_cfg = LayerConfig(
        method="anneal",
        objective="hybrid",
        alpha=0.25,
        gamma=0.25,
        z_align=True,
        proj_mode="4dir",
        proj_weight=1.0,
        penetration_mode="inclusive",
        seed=cfg.seed,
        max_iterations=cfg.final_z_iters,
        time_budget=cfg.final_z_budget,
    )
    return solve_layers(data, z_cfg, backend="auto")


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


def run_coopt_25d(
    input_data: dict,
    raw_data: dict,
    cfg: CooptConfig,
) -> tuple[dict, dict]:
    """Execute unified Mode A / Mode B 2.5D-Aware Alternating XY-Z Co-Optimization."""
    t_start = time.perf_counter()
    xy_opt_total = 0.0
    z_opt_total = 0.0

    prob_in = PolygonProblem(input_data)
    prob_raw = PolygonProblem(raw_data)
    raw_by_id = {nid: prob_raw.initial[i] for i, nid in enumerate(prob_raw.ids)}
    xy_input_ref = prob_in.initial.copy()
    xy_raw_ref = np.asarray([raw_by_id[nid] for nid in prob_in.ids], dtype=float)

    lo_in, hi_in = xy_input_ref.min(axis=0), xy_input_ref.max(axis=0)
    in_span = max(float(hi_in[0] - lo_in[0]), float(hi_in[1] - lo_in[1]), 1e-6)
    in_center = 0.5 * (lo_in + hi_in)

    t0_init = time.perf_counter()
    if cfg.free_init:
        p5, p95 = np.percentile(xy_raw_ref, [5, 95], axis=0)
        core_span = max(float(p95[0] - p5[0]), float(p95[1] - p5[1]), 1.0)
        xy_init, members = initialize_mode_b_spectral_25d(input_data, target_span=core_span)
        lo_i, hi_i = xy_init.min(axis=0), xy_init.max(axis=0)
        scale_span = max(float(hi_i[0] - lo_i[0]), float(hi_i[1] - lo_i[1]), 1e-6)
        scale_center = 0.5 * (lo_i + hi_i)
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

    if prob_in.n > 1:
        d0_nn = cKDTree(xy_norm).query(xy_norm, k=2)[0][:, 1]
        d0_min = float(np.min(d0_nn))
    else:
        d0_min = 0.01
    d_min_norm = max(1.2e-3, min(0.012, 0.35 * d0_min)) if not cfg.free_init else 3.0e-3

    edge_lens = []
    for fi in face_indices:
        pts = xy_norm[members[fi]]
        diffs = np.linalg.norm(pts - np.roll(pts, -1, axis=0), axis=1)
        edge_lens.extend(diffs[diffs > 1e-9].tolist())
    med_edge_norm = float(np.median(edge_lens)) if edge_lens else 0.05

    target_radii = np.zeros(len(face_indices), dtype=float)
    for a_i, fi in enumerate(face_indices):
        pts = xy_norm[members[fi]]
        k = len(pts)
        c = np.mean(pts, axis=0)
        r_rms = float(np.sqrt(np.mean(np.sum((pts - c) ** 2, axis=1))))
        area0 = abs(float(signed_area(pts)))
        # Area-preserving regular k-gon circumradius prevents skinny slivers from ballooning!
        r_area = math.sqrt(max(2.0 * area0 / max(k * math.sin(2.0 * math.pi / k), 1e-12), 1e-18))
        r_ideal = med_edge_norm / (2.0 * math.sin(math.pi / k))
        if cfg.free_init:
            if k > 8:
                r_ideal *= (8.0 / k) ** 0.42
            target_radii[a_i] = max(0.50 * r_rms + 0.50 * r_ideal, 2.5 * d_min_norm)
        else:
            r_compact = 0.72 * r_area + 0.28 * r_rms
            r_bounded = min(0.85 * r_rms, max(0.28 * r_rms, r_compact))
            target_radii[a_i] = max(r_bounded, 2.5 * d_min_norm)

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

    vert_to_face_pos: list[list[int]] = [[] for _ in range(prob_in.n)]
    for a_i, s in enumerate(face_sets):
        for v in s:
            vert_to_face_pos[v].append(a_i)
    pair_shared: Counter[tuple[int, int]] = Counter()
    for v_faces in vert_to_face_pos:
        lf = len(v_faces)
        if lf < 2:
            continue
        for p in range(lf):
            a = v_faces[p]
            for q in range(p + 1, lf):
                b = v_faces[q]
                pair = (a, b) if a < b else (b, a)
                pair_shared[pair] += 1
    shared_face_pairs = [(a, b, cnt) for (a, b), cnt in pair_shared.items()]
    shared_pair_set = set(pair_shared.keys())

    xy_norm, members = _repair_any_invalid_faces(
        xy_norm, members, face_indices, d_min=d_min_norm
    )

    # Keep huge graphs (e.g. TPAMI-20 with >500 faces) snappy while maintaining full quality.
    n_outer = min(cfg.outer_cycles, 3) if len(face_indices) > 500 else cfg.outer_cycles
    cfg_eff = CooptConfig(
        **{
            **asdict(cfg),
            "outer_cycles": n_outer,
            "inner_steps": min(cfg.inner_steps, 65) if len(face_indices) > 500 else cfg.inner_steps,
        }
    )

    outer_history: list[dict] = []
    best_xy_norm = xy_norm.copy()
    best_members = [m.copy() for m in members]
    best_score = float("inf")

    def _cycle_score(
        k_val: int, b_val: float, p_val: int, ov0: int,
        mean_reg: float, fi_cov: int, disp_mean: float,
    ) -> float:
        return (
            5.0 * k_val
            + 0.015 * ov0
            + 0.008 * b_val
            + 0.04 * p_val
            + 26.0 * max(0.0, mean_reg - 1.0)
            + 0.06 * fi_cov
            + (45.0 * cfg_eff.mu * disp_mean * disp_mean if cfg_eff.mu > 0.0 else 0.0)
        )

    for cycle in range(cfg_eff.outer_cycles):
        cur_xy = scale_center + scale_span * xy_norm
        cur_data = _build_data_from_xy(input_data, cur_xy, members)
        tz0 = time.perf_counter()
        ov = extract_overlaps_strtree(cur_data)
        layers, z_rep = _solve_intermediate_z(cur_data, cfg_eff, overlaps=ov)
        z_opt_total += time.perf_counter() - tz0

        sm = z_rep["metrics"]
        esets = [set(e["nodes"]) for e in cur_data["hyperedges"]]
        ov0 = sum(1 for a, b in ov if len(esets[a] & esets[b]) == 0)
        cur_prob = PolygonProblem(cur_data)
        cur_shape = measure(cur_prob, cur_prob.initial, reorder=False)
        cur_fi = compute_false_inclusions(cur_data)
        disp_mean = float(np.mean(np.linalg.norm(xy_norm - xy0_norm, axis=1)))
        score = _cycle_score(
            int(sm["used_layer_count"]),
            float(sm["pillar_length"]),
            int(sm.get("pillar_penetration_count", 0)),
            ov0,
            float(cur_shape["mean_regularity_ratio"]),
            cur_fi["covers"],
            disp_mean,
        )
        outer_history.append({
            "cycle": cycle,
            "stage": "after_z",
            "K": int(sm["used_layer_count"]),
            "B": float(sm["pillar_length"]),
            "P": int(sm.get("pillar_penetration_count", 0)),
            "ov_total": len(ov),
            "ov_0shared": ov0,
            "mean_reg": float(cur_shape["mean_regularity_ratio"]),
            "concave_faces": int(cur_shape["concave_faces"]),
            "fi_covers": cur_fi["covers"],
            "disp_mean_norm": disp_mean,
            "cycle_score": score,
        })
        # For Mode A (L2), only checkpoint after at least one XY-Step; for Mode B (L3), cycle 0 is valid too.
        if (cycle >= 1 or cfg_eff.free_init) and score < best_score:
            best_score = score
            best_xy_norm = xy_norm.copy()
            best_members = [m.copy() for m in members]

        node_z_span = _compute_node_z_spans(prob_in.n, members, layers)
        tx0 = time.perf_counter()
        xy_norm, members = _xy_step_25d(
            xy_norm=xy_norm,
            xy0_norm=xy0_norm,
            members=members,
            face_indices=face_indices,
            edge2_indices=edge2_indices,
            face_sets=face_sets,
            shared_face_pairs=shared_face_pairs,
            shared_pair_set=shared_pair_set,
            target_radii=target_radii,
            edge2_target_len=edge2_target_len,
            layers=layers,
            node_z_span=node_z_span,
            cfg=cfg_eff,
            d_min_norm=d_min_norm,
            cycle_idx=cycle,
        )
        xy_opt_total += time.perf_counter() - tx0

    final_cand_xy = scale_center + scale_span * xy_norm
    final_cand_data = _build_data_from_xy(input_data, final_cand_xy, members)
    tz0 = time.perf_counter()
    ov_e = extract_overlaps_strtree(final_cand_data)
    _, z_rep_end = _solve_intermediate_z(final_cand_data, cfg_eff, overlaps=ov_e)
    z_opt_total += time.perf_counter() - tz0
    sm_e = z_rep_end["metrics"]
    esets_e = [set(e["nodes"]) for e in final_cand_data["hyperedges"]]
    ov0_e = sum(1 for a, b in ov_e if len(esets_e[a] & esets_e[b]) == 0)
    prob_e = PolygonProblem(final_cand_data)
    shape_e = measure(prob_e, prob_e.initial, reorder=False)
    fi_e = compute_false_inclusions(final_cand_data)
    disp_e = float(np.mean(np.linalg.norm(xy_norm - xy0_norm, axis=1)))
    score_e = _cycle_score(
        int(sm_e["used_layer_count"]),
        float(sm_e["pillar_length"]),
        int(sm_e.get("pillar_penetration_count", 0)),
        ov0_e,
        float(shape_e["mean_regularity_ratio"]),
        fi_e["covers"],
        disp_e,
    )
    outer_history.append({
        "cycle": cfg_eff.outer_cycles,
        "stage": "post_final_xy",
        "K": int(sm_e["used_layer_count"]),
        "B": float(sm_e["pillar_length"]),
        "P": int(sm_e.get("pillar_penetration_count", 0)),
        "ov_total": len(ov_e),
        "ov_0shared": ov0_e,
        "mean_reg": float(shape_e["mean_regularity_ratio"]),
        "concave_faces": int(shape_e["concave_faces"]),
        "fi_covers": fi_e["covers"],
        "disp_mean_norm": disp_e,
        "cycle_score": score_e,
    })
    if score_e <= best_score:
        best_xy_norm = xy_norm.copy()
        best_members = [m.copy() for m in members]

    best_xy_norm, best_members = _repair_any_invalid_faces(
        best_xy_norm, best_members, face_indices, d_min=d_min_norm
    )
    final_xy = scale_center + scale_span * best_xy_norm
    final_input_data = _build_data_from_xy(input_data, final_xy, best_members)
    raw_stripped = {k: v for k, v in raw_data.items() if k != "overlaps"}
    raw_stripped["hyperedges"] = [{k: v for k, v in e.items() if k != "layer"} for e in raw_data["hyperedges"]]
    assert_preserved(raw_stripped, final_input_data)

    tz_final = time.perf_counter()
    final_layout, final_z_report = _solve_final_z(final_input_data, cfg)
    final_z_seconds = time.perf_counter() - tz_final

    eval_summary = evaluate_25d_layout(
        final_layout, final_z_report, xy_input_ref=xy_input_ref, xy_raw_ref=xy_raw_ref
    )
    if eval_summary["verification"]["same_layer_overlap_violations"] != 0:
        raise RuntimeError(f"Same-layer overlap violation detected: {eval_summary['verification']}")
    if eval_summary["verification"]["invalid_faces"] != 0:
        raise RuntimeError(f"Invalid face detected after final repair: {eval_summary['verification']}")

    total_seconds = time.perf_counter() - t_start
    report = {
        "level_id": cfg.level_id,
        "settings": asdict(cfg),
        "timing": {
            "total_seconds": total_seconds,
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

def resolve_input_path(ds: str, level_id: str, l05_root: Path, allow_raw_fallback: bool) -> tuple[Path, Path]:
    raw_path = RAW_DATA_DIR / f"{ds}.json"
    if not raw_path.is_file():
        raise FileNotFoundError(f"Raw dataset not found: {raw_path}")
    if LEVEL_PRESETS[level_id].free_init:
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
    raise FileNotFoundError(
        f"L05_packed input not found for {ds} (checked {candidates}). "
        "Wait for @diag-pack or pass --allow-raw-fallback for dry-run testing."
    )


def save_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, allow_nan=False, indent=2) + "\n", encoding="utf-8")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--datasets", nargs="+", default=list(DEFAULT_DATASETS))
    parser.add_argument("--levels", nargs="+", choices=list(LEVEL_PRESETS.keys()), default=list(DEFAULT_LEVELS))
    parser.add_argument("--output-root", type=Path, default=DEFAULT_OUTPUT_ROOT)
    parser.add_argument("--l05-root", type=Path, default=DEFAULT_OUTPUT_ROOT)
    parser.add_argument("--allow-raw-fallback", action="store_true")
    parser.add_argument("--final-time-budget", type=float, default=15.0)
    parser.add_argument("--cycles", type=int, default=None)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args(argv)

    for ds in args.datasets:
        for level_id in args.levels:
            base_cfg = LEVEL_PRESETS[level_id]
            cfg = CooptConfig(
                **{
                    **asdict(base_cfg),
                    "final_z_budget": args.final_time_budget,
                    "seed": args.seed,
                    "outer_cycles": args.cycles if args.cycles is not None else base_cfg.outer_cycles,
                }
            )
            in_path, raw_path = resolve_input_path(ds, level_id, args.l05_root, args.allow_raw_fallback)
            in_data = json.loads(in_path.read_text(encoding="utf-8-sig"))
            raw_data = json.loads(raw_path.read_text(encoding="utf-8-sig"))

            print(
                f"[coopt_25d] Running {ds} / {level_id} "
                f"(input={in_path.name}, mu={cfg.mu}, free={cfg.free_init})...",
                flush=True,
            )
            layout, report = run_coopt_25d(in_data, raw_data, cfg)
            report["dataset"] = ds
            report["input_path"] = str(in_path)
            report["raw_input_path"] = str(raw_path)

            out_dir = args.output_root / ds / level_id
            save_json(out_dir / "layout.json", layout)
            save_json(out_dir / "report.json", report)

            m3 = report["metrics_3d"]
            m2 = report["metrics_2d"]
            ov = report["overlaps"]
            mm = report["mental_map_vs_input"]
            tm = report["timing"]
            print(
                f"  -> DONE {ds}/{level_id}: K={m3['K']}, B={m3['B_pillar_length']:.0f}, "
                f"P={m3['P_penetration_inclusive']}, FP4={m3['proj35_4dir_mean_fp']:.1f}, "
                f"ov0={ov['shared_0']}/{ov['total']}, mean_reg={m2['mean_regularity_ratio']:.3f} "
                f"(worst={m2['worst_regularity_ratio']:.2f}), concave={m2['concave_faces']}, "
                f"<15deg={m2['acute_angle_lt15_faces']}, FI(cov)={m2['false_inclusion_covers']}, "
                f"kNN5={mm['knn_preservation_k5']:.3f}, disp_mean={mm['displacement_norm_span']['mean']:.4f}, "
                f"valid_err={report['verification']['invalid_faces']}/{report['verification']['same_layer_overlap_violations']}, "
                f"time={tm['total_seconds']:.1f}s (xy={tm['xy_opt_seconds']:.1f}s)",
                flush=True,
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
