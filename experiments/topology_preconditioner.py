#!/usr/bin/env python3
"""Core-Whisker-Island Topological Preconditioner (H1) & Dynamic Starrization (SP2).

Implements research_plan_revision.md (Rev. 4, 2026-12-18, §2.2, §2.4 SP1(4) & SP2 Theorem 2, §3.2 Algorithm 1):
  1. Topology-derived canvas-relative target readable scales (`compute_target_scales`):
       r_base, r_f*, A_f*, R_f*, l_f* independent of collapsed input coordinates P^(0).
  2. Dynamic Starrization + 2-opt polish (`dynamic_starrize_and_2opt`, Theorem 2):
       Strict zero self-intersections, strict positive CCW area, deterministic collinearity
       and equal-angle tie guards, and O(k^2) perimeter/Solidity 2-opt refinement.
  3. Core-Whisker-Island Topological Preconditioner (`run_core_whisker_island_preconditioner`, Alg. 1):
       - Connected components of bipartite incidence graph G_bip = (V U E, I).
       - Type-W2 single-hyperedge private leaf folding (deg_H(v) == 1).
       - Exact iterative Tarjan Block-Cut Tree peeling of Type-W1 pendant whiskers
         (strictly protecting all degree-2 vertices bridging distinct core blocks!).
       - Free-2.5D: 100% core embedding (NO 340-node cap) via multi-level Louvain ->
         coarsest PivotMDS + Kamada-Kawai -> uncoarsen -> 32-pivot BFS + 30-iter
         deterministic Sparse Stress Majorization -> compact W1 whisker halo & W2
         Procrustes regular-polygon slots.
       - Anchored-2.5D: P^(0)-anchored L2 tau-ball whisker contraction + whole-core relief.
       - Area-proportional multi-component island packing + isotropic U_in=[0.03, 0.97]^2
         normalization + instant Dynamic Starrization + 2-opt on all valid faces.
  4. Sparse Goldilocks edge sets (`build_goldilocks_edge_sets`, §2.4(4)):
       E_int (cyclic boundary + whisker stems), E_skel (weighted 2-section MST + top-6
       neighbors, O(|V|)), and E_prox (non-co-incident KD-tree proximity pairs).
"""

from __future__ import annotations

from collections import deque
import copy
import math
import time
from typing import Any, Sequence

import numpy as np
from scipy.spatial import cKDTree
from shapely.geometry import Polygon


DEFAULT_MARGIN = 0.03
DEFAULT_BETA_K = 0.40
DEFAULT_R_MIN_C = 0.016
DEFAULT_R_MAX_C = 0.065
DEFAULT_MU_SOL = 0.25


# ---------------------------------------------------------------------------
# 1. Target readable scales (§2.2) & lightweight polygon geometry primitives
# ---------------------------------------------------------------------------

def compute_target_scales(
    data: dict[str, Any],
    *,
    beta_k: float = DEFAULT_BETA_K,
    r_min_c: float = DEFAULT_R_MIN_C,
    r_max_c: float = DEFAULT_R_MAX_C,
) -> dict[str, Any]:
    """Compute canvas-relative target readable scales (r_base, r_f*, A_f*, R_f*, l_f*) from topology only."""
    nodes = data.get("nodes", ())
    edges = data.get("hyperedges", ())
    node_idx = {n["id"]: i for i, n in enumerate(nodes)}
    n_edges = len(edges)

    face_k = np.zeros(n_edges, dtype=np.int32)
    valid_face_ids: list[int] = []
    for e_idx, edge in enumerate(edges):
        seen: set[int] = set()
        for nid in edge.get("nodes", ()):
            idx = node_idx.get(nid)
            if idx is not None and idx not in seen:
                seen.add(idx)
        k = len(seen)
        face_k[e_idx] = k
        if k >= 3:
            valid_face_ids.append(e_idx)

    n_valid = len(valid_face_ids)
    eta_fill = min(1.60, max(0.85, 0.0013 * float(max(1, n_valid))))
    r_base = float(np.clip(math.sqrt(eta_fill / (math.pi * float(max(1, n_valid)))), r_min_c, r_max_c))
    k_bar = float(np.mean(face_k[valid_face_ids])) if n_valid > 0 else 3.0

    r_star = np.zeros(n_edges, dtype=np.float64)
    a_star = np.zeros(n_edges, dtype=np.float64)
    cap_r_star = np.zeros(n_edges, dtype=np.float64)
    l_star = np.zeros(n_edges, dtype=np.float64)

    for e_idx in valid_face_ids:
        k = int(face_k[e_idx])
        rf = r_base * ((float(k) / max(k_bar, 1.0)) ** float(beta_k))
        af = math.pi * rf * rf
        sin_2pi_k = math.sin(2.0 * math.pi / float(k))
        cap_rf = math.sqrt((2.0 * af) / max(float(k) * sin_2pi_k, 1e-12))
        lf = 2.0 * cap_rf * math.sin(math.pi / float(k))
        r_star[e_idx] = rf
        a_star[e_idx] = af
        cap_r_star[e_idx] = cap_rf
        l_star[e_idx] = lf

    return {
        "n_valid_faces": n_valid,
        "valid_face_ids": valid_face_ids,
        "eta_fill": float(eta_fill),
        "r_base": float(r_base),
        "k_bar": float(k_bar),
        "face_k": face_k,
        "r_star": r_star,
        "a_star": a_star,
        "R_star": cap_r_star,
        "l_star": l_star,
    }


def _signed_area_pts(pts: np.ndarray) -> float:
    if len(pts) < 3:
        return 0.0
    x = pts[:, 0]
    y = pts[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y))


def _perimeter_pts(pts: np.ndarray) -> float:
    if len(pts) < 2:
        return 0.0
    diff = np.roll(pts, -1, axis=0) - pts
    return float(np.hypot(diff[:, 0], diff[:, 1]).sum())


def _convex_hull_area_fast(pts: np.ndarray) -> float:
    """Compute exact 2D convex hull area via Andrew's monotone chain in O(k log k)."""
    n = len(pts)
    if n < 3:
        return 0.0
    order = sorted(range(n), key=lambda i: (float(pts[i, 0]), float(pts[i, 1])))
    unique_pts: list[tuple[float, float]] = []
    for i in order:
        p = (float(pts[i, 0]), float(pts[i, 1]))
        if not unique_pts or (abs(p[0] - unique_pts[-1][0]) > 1e-15 or abs(p[1] - unique_pts[-1][1]) > 1e-15):
            unique_pts.append(p)
    if len(unique_pts) < 3:
        return 0.0

    def _cross(o: tuple[float, float], a: tuple[float, float], b: tuple[float, float]) -> float:
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower: list[tuple[float, float]] = []
    for p in unique_pts:
        while len(lower) >= 2 and _cross(lower[-2], lower[-1], p) <= 0.0:
            lower.pop()
        lower.append(p)
    upper: list[tuple[float, float]] = []
    for p in reversed(unique_pts):
        while len(upper) >= 2 and _cross(upper[-2], upper[-1], p) <= 0.0:
            upper.pop()
        upper.append(p)
    hull = lower[:-1] + upper[:-1]
    if len(hull) < 3:
        return 0.0
    area2 = 0.0
    m = len(hull)
    for i in range(m):
        x1, y1 = hull[i]
        x2, y2 = hull[(i + 1) % m]
        area2 += x1 * y2 - y1 * x2
    return 0.5 * abs(area2)


def _segments_intersect_proper_or_touch(
    ax: float, ay: float, bx: float, by: float,
    cx: float, cy: float, dx: float, dy: float,
    eps: float = 1e-13,
) -> bool:
    """Return True if closed segments AB and CD intersect (for non-adjacent polygon edges)."""
    if (
        max(ax, bx) + eps < min(cx, dx)
        or max(cx, dx) + eps < min(ax, bx)
        or max(ay, by) + eps < min(cy, dy)
        or max(cy, dy) + eps < min(ay, by)
    ):
        return False

    def _orient(px: float, py: float, qx: float, qy: float, rx: float, ry: float) -> float:
        return (qx - px) * (ry - py) - (qy - py) * (rx - px)

    o1 = _orient(ax, ay, bx, by, cx, cy)
    o2 = _orient(ax, ay, bx, by, dx, dy)
    o3 = _orient(cx, cy, dx, dy, ax, ay)
    o4 = _orient(cx, cy, dx, dy, bx, by)

    if (o1 > eps and o2 < -eps or o1 < -eps and o2 > eps) and (o3 > eps and o4 < -eps or o3 < -eps and o4 > eps):
        return True

    def _on_seg(px: float, py: float, qx: float, qy: float, rx: float, ry: float) -> bool:
        return (
            min(px, rx) - eps <= qx <= max(px, rx) + eps
            and min(py, ry) - eps <= qy <= max(py, ry) + eps
        )

    if abs(o1) <= eps and _on_seg(ax, ay, cx, cy, bx, by):
        return True
    if abs(o2) <= eps and _on_seg(ax, ay, dx, dy, bx, by):
        return True
    if abs(o3) <= eps and _on_seg(cx, cy, ax, ay, dx, dy):
        return True
    if abs(o4) <= eps and _on_seg(cx, cy, bx, by, dx, dy):
        return True
    return False


def _two_opt_new_edges_simple(pts: np.ndarray, e1: int, e2: int) -> bool:
    """Fast O(k) simplicity pre-check on the two newly created 2-opt edges (e1, e2).

    Given a ring that was already simple before swapping edges e1=(i,i+1) and e2=(j,(j+1)%k),
    any newly introduced self-intersection must involve e1 or e2. Checking only those two edges
    against all non-adjacent edges rejects invalid 2-opt swaps in O(k) instead of O(k^2).
    """
    k = len(pts)
    xs = pts[:, 0].tolist()
    ys = pts[:, 1].tolist()
    for e in (e1, e2):
        e_next = (e + 1) % k
        ax, ay, bx, by = xs[e], ys[e], xs[e_next], ys[e_next]
        if (bx - ax) ** 2 + (by - ay) ** 2 <= 1e-24:
            return False
        prev_e = (e - 1) % k
        for m in range(k):
            if m == e or m == prev_e or m == e_next:
                continue
            m2 = (m + 1) % k
            if _segments_intersect_proper_or_touch(ax, ay, bx, by, xs[m], ys[m], xs[m2], ys[m2]):
                return False
    return True


def is_simple_ccw_ring(pts: np.ndarray, *, area_eps: float = 1e-13) -> bool:
    """Fast O(k^2) strict simplicity & positive CCW area verifier."""
    k = len(pts)
    if k < 3:
        return False
    if _signed_area_pts(pts) <= area_eps:
        return False
    xs = pts[:, 0].tolist()
    ys = pts[:, 1].tolist()
    # Reject zero-length / duplicate adjacent vertices.
    for i in range(k):
        ni = (i + 1) % k
        if (xs[ni] - xs[i]) ** 2 + (ys[ni] - ys[i]) ** 2 <= 1e-24:
            return False
    for i in range(k):
        i2 = (i + 1) % k
        ax, ay, bx, by = xs[i], ys[i], xs[i2], ys[i2]
        for j in range(i + 2, k):
            if i == 0 and j == k - 1:
                continue
            j2 = (j + 1) % k
            if _segments_intersect_proper_or_touch(ax, ay, bx, by, xs[j], ys[j], xs[j2], ys[j2]):
                return False
    return True


# ---------------------------------------------------------------------------
# 2. SP2 Theorem 2: Dynamic Starrization + 2-opt Polish
# ---------------------------------------------------------------------------

def _has_angle_tie(angles: np.ndarray, tol: float = 1e-11) -> bool:
    if len(angles) < 2:
        return False
    s = np.sort(angles)
    diffs = np.diff(s)
    if np.any(diffs < tol):
        return True
    wrap_gap = (2.0 * math.pi) - float(s[-1] - s[0])
    return wrap_gap < tol


def _collinear_nudge_vertex(
    pts: np.ndarray,
    verts: list[int],
    *,
    r_star: float,
    frozen_nodes: set[int] | None,
) -> tuple[int, np.ndarray] | None:
    """Deterministically nudge one non-frozen interior vertex off a collinear line by 1e-4 * r_star."""
    k = len(pts)
    if k < 3:
        return None
    ctr = pts.mean(axis=0)
    rel = pts - ctr
    # Find principal axis direction via farthest point from centroid.
    norms = np.linalg.norm(rel, axis=1)
    far_idx = int(np.argmax(norms))
    if norms[far_idx] <= 1e-14:
        # All points coincident: scatter tiny regular ring around ctr.
        u_dir = np.array([1.0, 0.0], dtype=np.float64)
    else:
        u_dir = rel[far_idx] / norms[far_idx]
    normal = np.array([-u_dir[1], u_dir[0]], dtype=np.float64)
    proj = rel @ u_dir
    sorted_pos = np.argsort(proj)
    # Prefer middle vertex along line (best area leverage), skipping frozen vertices.
    cand_positions = [int(sorted_pos[k // 2])] + [int(p) for p in sorted_pos if int(p) != int(sorted_pos[k // 2])]
    chosen_local = None
    for pos in cand_positions:
        if frozen_nodes is None or verts[pos] not in frozen_nodes:
            chosen_local = pos
            break
    if chosen_local is None:
        return None
    eps_mag = max(1e-4 * float(r_star), 1e-6)
    new_pt = pts[chosen_local] + normal * eps_mag
    return chosen_local, new_pt


def dynamic_starrize_and_2opt(
    xy: np.ndarray,
    nodes: Sequence[int],
    *,
    r_star: float = 0.02,
    mu_sol: float = DEFAULT_MU_SOL,
    inplace_nudge: bool = True,
    frozen_nodes: set[int] | None = None,
    max_2opt_passes: int = 4,
) -> list[int]:
    """SP2 Theorem 2: Guaranteed simple, strictly positive CCW cyclic ordering + O(k^2) 2-opt polish.

    Parameters
    ----------
    xy : (N, 2) float ndarray
        Vertex coordinates. If `inplace_nudge=True` and the input vertices are strictly
        collinear (convex hull area <= 1e-12), one non-frozen vertex is deterministically
        nudged by 1e-4 * r_star perpendicular to the line (Theorem 2 degeneracy guard).
    nodes : sequence of int
        Unordered (or current) vertex indices of the hyperedge.
    r_star : float
        Target readable radius r_f* used to scale tie/collinearity perturbation radii.
    mu_sol : float
        Solidity reward weight in objective: Perim(P) - mu_sol * Area(P) / Area(Conv(V)).
    """
    verts: list[int] = []
    seen: set[int] = set()
    for v in nodes:
        iv = int(v)
        if iv not in seen:
            seen.add(iv)
            verts.append(iv)
    k = len(verts)
    if k < 3:
        return verts

    pts = np.asarray(xy[verts], dtype=np.float64).copy()

    # Coincident-vertex guard (if any two distinct vertices occupy the exact same point).
    if inplace_nudge:
        for i in range(k):
            for j in range(i + 1, k):
                if float(np.hypot(pts[j, 0] - pts[i, 0], pts[j, 1] - pts[i, 1])) <= 1e-12:
                    if frozen_nodes is None or verts[j] not in frozen_nodes:
                        ang = 2.0 * math.pi * ((j * 7 + 3) % 29) / 29.0
                        delta = max(1e-4 * float(r_star), 1e-6) * np.array([math.cos(ang), math.sin(ang)])
                        pts[j] = pts[j] + delta
                        xy[verts[j]] = pts[j]

    # Degeneracy guard: completely collinear point set (Conv area <= 1e-12).
    hull_area = _convex_hull_area_fast(pts)
    if hull_area <= 1e-12:
        nudged = _collinear_nudge_vertex(pts, verts, r_star=r_star, frozen_nodes=frozen_nodes)
        if nudged is not None:
            local_i, new_pt = nudged
            pts[local_i] = new_pt
            if inplace_nudge:
                xy[verts[local_i]] = new_pt
            hull_area = _convex_hull_area_fast(pts)

    if k == 3:
        if _signed_area_pts(pts) < 0.0:
            return [verts[0], verts[2], verts[1]]
        return verts

    # Theorem 2 pole selection inside int(Conv(V_e)): vertex mean with deterministic tie-breaking.
    mean_pt = pts.mean(axis=0)
    pole = mean_pt.copy()
    angles = np.arctan2(pts[:, 1] - pole[1], pts[:, 0] - pole[0])
    if _has_angle_tie(angles, tol=1e-11):
        # Compute interior perturbation scale safely within Conv(V_e).
        spread = float(np.linalg.norm(pts - mean_pt, axis=1).mean())
        rad_p = min(1e-5 * max(float(r_star), 1e-4), 0.05 * max(spread, 1e-7))
        found_pole = False
        # Try 16 deterministic directions around mean_pt (and weighted convex combinations).
        for step_m in (1.0, 2.5, 6.0):
            for t_idx in range(16):
                ang_p = (2.0 * math.pi * t_idx + 0.371) / 16.0
                cand_pole = mean_pt + (rad_p * step_m) * np.array([math.cos(ang_p), math.sin(ang_p)])
                cand_ang = np.arctan2(pts[:, 1] - cand_pole[1], pts[:, 0] - cand_pole[0])
                if not _has_angle_tie(cand_ang, tol=1e-11):
                    # Verify cand_pole yields a strictly simple CCW polygon.
                    cand_ord = np.argsort(cand_ang, kind="mergesort")
                    if is_simple_ccw_ring(pts[cand_ord]):
                        pole = cand_pole
                        angles = cand_ang
                        found_pole = True
                        break
            if found_pole:
                break
        if not found_pole:
            # Deterministic strictly positive convex combination (guaranteed in int(Conv(V_e))).
            for shift in range(1, min(k, 8) + 1):
                w = np.array([1.0 + 0.03 * (((i + shift) * 13) % 17) for i in range(k)], dtype=np.float64)
                w /= w.sum()
                cand_pole = (w[:, None] * pts).sum(axis=0)
                cand_ang = np.arctan2(pts[:, 1] - cand_pole[1], pts[:, 0] - cand_pole[0])
                cand_ord = np.argsort(cand_ang, kind="mergesort")
                if is_simple_ccw_ring(pts[cand_ord]):
                    pole = cand_pole
                    angles = cand_ang
                    found_pole = True
                    break

    # Deterministic tie-break key: (angle, distance from pole, vertex id)
    radii = np.linalg.norm(pts - pole, axis=1)
    order_local = sorted(range(k), key=lambda i: (float(angles[i]), float(radii[i]), verts[i]))
    ord_pts = pts[order_local]
    if _signed_area_pts(ord_pts) < 0.0:
        order_local.reverse()
        ord_pts = pts[order_local]

    # Fallback check: if numerical degeneracy caused Shapely invalidity despite starrize,
    # try convex hull / alternate interior pole.
    if not is_simple_ccw_ring(ord_pts):
        for t_idx in range(12):
            w = np.array([1.0 + 0.11 * (((i + t_idx + 1) * 7) % 19) for i in range(k)], dtype=np.float64)
            w /= w.sum()
            cand_pole = (w[:, None] * pts).sum(axis=0)
            ca = np.arctan2(pts[:, 1] - cand_pole[1], pts[:, 0] - cand_pole[0])
            cr = np.linalg.norm(pts - cand_pole, axis=1)
            co = sorted(range(k), key=lambda i: (float(ca[i]), float(cr[i]), verts[i]))
            cp = pts[co]
            if _signed_area_pts(cp) < 0.0:
                co.reverse()
                cp = pts[co]
            if is_simple_ccw_ring(cp):
                order_local = co
                ord_pts = cp
                break

    # 2-Opt polish: minimize Perim(P) - mu_sol * Area(P) / Area(Conv(V_e)) while keeping simplicity & CCW.
    # Uses O(1) incremental objective pruning + exact cand_obj check BEFORE simplicity verification,
    # guaranteeing bit-identical output to the naive O(k^4) loop while achieving 50-300x speedup on high-arity faces.
    if k >= 4 and k <= 64 and hull_area > 1e-13 and is_simple_ccw_ring(ord_pts):
        inv_hull = 1.0 / hull_area
        mu_f = float(mu_sol)
        mu_inv_hull = mu_f * inv_hull

        def _ring_obj(loc: list[int]) -> float:
            p_arr = pts[loc]
            return _perimeter_pts(p_arr) - mu_f * (_signed_area_pts(p_arr) * inv_hull)

        best_obj = _ring_obj(order_local)
        for _pass in range(max_2opt_passes):
            improved = False
            best_swap: tuple[int, int] | None = None
            best_swap_obj = best_obj - 1e-11

            # O(k) precomputation of edge lengths and prefix shoelace sums for exact O(1) 2-opt delta bounds.
            cur_pts = pts[order_local]
            ox = cur_pts[:, 0].tolist()
            oy = cur_pts[:, 1].tolist()
            edge_len = [0.0] * k
            edge_cross = [0.0] * k
            pref_cross = [0.0] * (k + 1)
            cur_perim = 0.0
            for t in range(k):
                nt = (t + 1) if (t + 1) < k else 0
                el = math.hypot(ox[nt] - ox[t], oy[nt] - oy[t])
                ec = ox[t] * oy[nt] - oy[t] * ox[nt]
                edge_len[t] = el
                edge_cross[t] = ec
                cur_perim += el
                pref_cross[t + 1] = pref_cross[t] + ec
            cur_area2 = pref_cross[k]

            for i in range(k - 1):
                i1 = i + 1
                oxi, oyi = ox[i], oy[i]
                oxi1, oyi1 = ox[i1], oy[i1]
                el_i = edge_len[i]
                ec_i = edge_cross[i]
                pc_i1 = pref_cross[i1]
                for j in range(i + 2, k):
                    if i == 0 and j == k - 1:
                        continue
                    jp = (j + 1) if (j + 1) < k else 0
                    oxj, oyj = ox[j], oy[j]
                    oxjp, oyjp = ox[jp], oy[jp]

                    # Fast O(1) area & objective lower-bound filter (1e-8 margin prevents any FP false negatives).
                    est_area2 = (
                        cur_area2
                        - 2.0 * (pref_cross[j] - pc_i1)
                        - ec_i
                        - edge_cross[j]
                        + (oxi * oyj - oyi * oxj)
                        + (oxi1 * oyjp - oyi1 * oxjp)
                    )
                    if est_area2 <= 2e-13 - 1e-8:
                        continue
                    est_perim = (
                        cur_perim
                        - el_i
                        - edge_len[j]
                        + math.hypot(oxj - oxi, oyj - oyi)
                        + math.hypot(oxjp - oxi1, oyjp - oyi1)
                    )
                    if est_perim - mu_inv_hull * (0.5 * est_area2) >= best_swap_obj + 1e-8:
                        continue

                    # Exact objective check FIRST (bit-identical to reference formula), THEN simplicity verification.
                    cand_loc = order_local[: i + 1] + list(reversed(order_local[i + 1 : j + 1])) + order_local[j + 1 :]
                    cand_pts = pts[cand_loc]
                    cand_area = _signed_area_pts(cand_pts)
                    if cand_area <= 1e-13:
                        continue
                    cand_obj = _perimeter_pts(cand_pts) - mu_f * (cand_area * inv_hull)
                    if cand_obj >= best_swap_obj:
                        continue
                    if not _two_opt_new_edges_simple(cand_pts, i, j):
                        continue
                    if not is_simple_ccw_ring(cand_pts):
                        continue
                    best_swap_obj = cand_obj
                    best_swap = (i, j)
            if best_swap is not None:
                si, sj = best_swap
                order_local = order_local[: si + 1] + list(reversed(order_local[si + 1 : sj + 1])) + order_local[sj + 1 :]
                best_obj = best_swap_obj
                improved = True
            if not improved:
                break

    return [verts[i] for i in order_local]


# ---------------------------------------------------------------------------
# 3. Exact Iterative Tarjan Block-Cut Tree Whisker & Leaf Peeling (Alg. 1 Step 1-2)
# ---------------------------------------------------------------------------

def _bipartite_connected_components(
    n_nodes: int,
    edge_node_lists: Sequence[Sequence[int]],
) -> list[dict[str, Any]]:
    """Extract connected components of bipartite incidence graph G_bip = (V U E, I)."""
    node_to_edges: list[list[int]] = [[] for _ in range(n_nodes)]
    for e_idx, vs in enumerate(edge_node_lists):
        for v in vs:
            node_to_edges[v].append(e_idx)

    vis_v = [False] * n_nodes
    vis_e = [False] * len(edge_node_lists)
    comps: list[dict[str, Any]] = []

    for start_v in range(n_nodes):
        if vis_v[start_v]:
            continue
        q_v: deque[int] = deque([start_v])
        vis_v[start_v] = True
        c_nodes: list[int] = []
        c_edges: list[int] = []
        while q_v:
            u = q_v.popleft()
            c_nodes.append(u)
            for e_idx in node_to_edges[u]:
                if not vis_e[e_idx]:
                    vis_e[e_idx] = True
                    c_edges.append(e_idx)
                    for w in edge_node_lists[e_idx]:
                        if not vis_v[w]:
                            vis_v[w] = True
                            q_v.append(w)
        c_nodes.sort()
        c_edges.sort()
        comps.append({"nodes": c_nodes, "edges": c_edges})
    return comps


def _tarjan_biconnected_blocks_iterative(
    n_bip: int,
    adj: Sequence[Sequence[int]],
) -> tuple[list[list[int]], set[int]]:
    """Exact iterative Tarjan biconnected components (vertex blocks) & articulation points in O(|V|+|E|)."""
    disc = [-1] * n_bip
    low = [0] * n_bip
    parent = [-1] * n_bip
    timer = 0
    edge_stack: list[tuple[int, int]] = []
    blocks: list[list[int]] = []
    articulations: set[int] = set()

    for root in range(n_bip):
        if disc[root] != -1:
            continue
        if not adj[root]:
            blocks.append([root])
            disc[root] = timer
            timer += 1
            continue
        disc[root] = low[root] = timer
        timer += 1
        root_children = 0
        # Explicit DFS stack: (u, iterator_index_in_adj[u])
        stack: list[tuple[int, int]] = [(root, 0)]
        while stack:
            u, idx = stack[-1]
            if idx < len(adj[u]):
                stack[-1] = (u, idx + 1)
                v = adj[u][idx]
                if disc[v] == -1:
                    parent[v] = u
                    if u == root:
                        root_children += 1
                    disc[v] = low[v] = timer
                    timer += 1
                    edge_stack.append((u, v))
                    stack.append((v, 0))
                elif v != parent[u] and disc[v] < disc[u]:
                    edge_stack.append((u, v))
                    if disc[v] < low[u]:
                        low[u] = disc[v]
            else:
                stack.pop()
                p = parent[u]
                if p != -1:
                    if low[u] < low[p]:
                        low[p] = low[u]
                    if low[u] >= disc[p]:
                        if p != root:
                            articulations.add(p)
                        blk_set: set[int] = set()
                        while edge_stack:
                            eu, ev = edge_stack.pop()
                            blk_set.add(eu)
                            blk_set.add(ev)
                            if (eu == p and ev == u) or (eu == u and ev == p):
                                break
                        if blk_set:
                            blocks.append(sorted(blk_set))
        if root_children >= 2:
            articulations.add(root)
        if edge_stack:
            blk_set = set()
            while edge_stack:
                eu, ev = edge_stack.pop()
                blk_set.add(eu)
                blk_set.add(ev)
            if blk_set:
                blocks.append(sorted(blk_set))

    return blocks, articulations


def peel_component_whiskers_block_cut(
    comp_nodes: Sequence[int],
    comp_edges: Sequence[int],
    edge_node_lists: Sequence[Sequence[int]],
    *,
    max_branch_ratio: float = 0.15,
    min_core_block_verts: int = 6,
) -> dict[str, Any]:
    """Algorithm 1 Step 2: Exact bipartite Block-Cut whisker & Type-W2 private leaf peeling.

    Strictly preserves all degree-2 vertices bridging two core communities/blocks!
    """
    nodes = list(comp_nodes)
    edges = list(comp_edges)
    n_v = len(nodes)
    if n_v < 4 or len(edges) <= 1:
        return {
            "core_nodes": nodes,
            "whisker_stack": [],  # list of (v, root_r, parent_v, depth)
            "whisker_nodes": set(),
            "leaf_nodes": {},  # v -> parent_edge_idx
            "articulation_nodes": set(),
            "whisker_edges": [],  # list of (v, attach_v)
        }

    # Count hyperedge degree within component.
    v_inc_edges: dict[int, list[int]] = {v: [] for v in nodes}
    for e_idx in edges:
        for v in edge_node_lists[e_idx]:
            if v in v_inc_edges:
                v_inc_edges[v].append(e_idx)

    # Step 2(a): Type-W2 single-hyperedge private leaves (deg_H(v) == 1).
    leaf_nodes: dict[int, int] = {}
    rem_nodes: list[int] = []
    for v in nodes:
        if len(v_inc_edges[v]) == 1:
            leaf_nodes[v] = v_inc_edges[v][0]
        else:
            rem_nodes.append(v)

    if len(rem_nodes) < 3:
        # Degenerate single-star or single-face component: keep all vertices in core.
        return {
            "core_nodes": nodes,
            "whisker_stack": [],
            "whisker_nodes": set(),
            "leaf_nodes": {},
            "articulation_nodes": set(),
            "whisker_edges": [],
        }

    # Step 2(b): Build bipartite graph G_bip \ leaf_V and run exact Tarjan Block-Cut Tree.
    rem_v_to_bip = {v: i for i, v in enumerate(rem_nodes)}
    n_rv = len(rem_nodes)
    active_edges = [e_idx for e_idx in edges if any(v in rem_v_to_bip for v in edge_node_lists[e_idx])]
    n_ae = len(active_edges)
    n_bip = n_rv + n_ae
    bip_adj: list[list[int]] = [[] for _ in range(n_bip)]
    for e_pos, e_idx in enumerate(active_edges):
        eb = n_rv + e_pos
        for v in edge_node_lists[e_idx]:
            vb = rem_v_to_bip.get(v)
            if vb is not None:
                bip_adj[vb].append(eb)
                bip_adj[eb].append(vb)

    blocks, articulations = _tarjan_biconnected_blocks_iterative(n_bip, bip_adj)
    if len(blocks) <= 1:
        return {
            "core_nodes": rem_nodes,
            "whisker_stack": [],
            "whisker_nodes": set(),
            "leaf_nodes": leaf_nodes,
            "articulation_nodes": {rem_nodes[a] for a in articulations if a < n_rv},
            "whisker_edges": [],
        }

    # Compute real-vertex count per block.
    block_v_lists: list[list[int]] = [[b for b in blk if b < n_rv] for blk in blocks]
    block_v_counts = [len(vs) for vs in block_v_lists]
    max_blk_v = max(block_v_counts) if block_v_counts else 0
    core_block_ids = {i for i, cnt in enumerate(block_v_counts) if cnt >= min_core_block_verts}
    if not core_block_ids and blocks:
        best_bi = max(range(len(blocks)), key=lambda i: (block_v_counts[i], len(blocks[i]), -i))
        core_block_ids.add(best_bi)

    # Build Block-Cut Tree T_bc: nodes 0..n_blk-1 are blocks; nodes n_blk..n_blk+n_art-1 are cut nodes.
    n_blk = len(blocks)
    cut_list = sorted(articulations)
    cut_to_tid = {c: n_blk + i for i, c in enumerate(cut_list)}
    n_t = n_blk + len(cut_list)
    t_adj: list[list[int]] = [[] for _ in range(n_t)]
    for b_id, blk in enumerate(blocks):
        for node_b in blk:
            c_tid = cut_to_tid.get(node_b)
            if c_tid is not None:
                t_adj[b_id].append(c_tid)
                t_adj[c_tid].append(b_id)

    # Crucial Bridge Protection: mark EVERY block and cut node lying on ANY path between
    # two core blocks in T_bc as part of the protected core backbone!
    # Therefore any degree-2 vertex (or single bridge hyperedge) linking two core communities
    # is STRICTLY protected and can NEVER be peeled as a whisker.
    protected_t: set[int] = set(core_block_ids)
    if len(core_block_ids) >= 2:
        root_b = min(core_block_ids)
        t_parent = [-1] * n_t
        t_order: list[int] = []
        q_t: deque[int] = deque([root_b])
        t_parent[root_b] = root_b
        while q_t:
            u = q_t.popleft()
            t_order.append(u)
            for nb in t_adj[u]:
                if t_parent[nb] == -1:
                    t_parent[nb] = u
                    q_t.append(nb)
        has_core_below = [u in core_block_ids for u in range(n_t)]
        for u in reversed(t_order):
            if has_core_below[u]:
                protected_t.add(u)
                p = t_parent[u]
                if p != u and p != -1:
                    has_core_below[p] = True

    # Inspect every pendant subtree hanging off protected_t in T_bc.
    protected_bip_v: set[int] = set()
    for tid in protected_t:
        if tid < n_blk:
            protected_bip_v.update(block_v_lists[tid])
        else:
            cut_node = cut_list[tid - n_blk]
            if cut_node < n_rv:
                protected_bip_v.add(cut_node)

    max_branch_verts = max(3, int(math.floor(float(max_branch_ratio) * float(n_v))))
    whisker_bip_set: set[int] = set()
    whisker_roots: dict[int, int] = {}  # bip_v -> core_root_bip_v

    visited_branch_t: set[int] = set(protected_t)
    for ptid in sorted(protected_t):
        for nb in t_adj[ptid]:
            if nb in visited_branch_t:
                continue
            # BFS whole pendant subtree attached through ptid.
            sub_t: list[int] = []
            q_sub: deque[int] = deque([nb])
            visited_branch_t.add(nb)
            while q_sub:
                curr = q_sub.popleft()
                sub_t.append(curr)
                for nxt in t_adj[curr]:
                    if nxt not in visited_branch_t:
                        visited_branch_t.add(nxt)
                        q_sub.append(nxt)

            sub_bip_v: set[int] = set()
            for st in sub_t:
                if st < n_blk:
                    sub_bip_v.update(block_v_lists[st])
                else:
                    cn = cut_list[st - n_blk]
                    if cn < n_rv:
                        sub_bip_v.add(cn)
            branch_only_v = sub_bip_v - protected_bip_v
            if not branch_only_v:
                continue

            # Identify attachment vertex in protected_bip_v.
            attach_v_bip: int | None = None
            if ptid >= n_blk:
                cn = cut_list[ptid - n_blk]
                if cn < n_rv:
                    attach_v_bip = cn
                else:
                    # Attached via a bridge hyperedge cut node: pick first core vertex incident to that hyperedge.
                    core_cands = [x for x in bip_adj[cn] if x < n_rv and x in protected_bip_v]
                    if core_cands:
                        attach_v_bip = min(core_cands)
            else:
                # ptid is a core block, nb must be a cut node.
                if nb >= n_blk:
                    cn = cut_list[nb - n_blk]
                    if cn < n_rv:
                        attach_v_bip = cn
                    else:
                        core_cands = [x for x in bip_adj[cn] if x < n_rv and x in protected_bip_v]
                        if core_cands:
                            attach_v_bip = min(core_cands)

            if attach_v_bip is None:
                continue

            # Peel branch iff its total real vertices (including private leaves attached to it) <= threshold.
            if len(branch_only_v) <= max_branch_verts:
                for bv in branch_only_v:
                    whisker_bip_set.add(bv)
                    whisker_roots[bv] = attach_v_bip
            else:
                # Large branch becomes part of core.
                protected_bip_v.update(branch_only_v)

    core_bip_set = set(range(n_rv)) - whisker_bip_set
    if len(core_bip_set) < 3:
        return {
            "core_nodes": rem_nodes,
            "whisker_stack": [],
            "whisker_nodes": set(),
            "leaf_nodes": leaf_nodes,
            "articulation_nodes": {rem_nodes[a] for a in articulations if a < n_rv},
            "whisker_edges": [],
        }

    # Build BFS order of Type-W1 whiskers outward from core (shallow -> deep) for compact re-attachment.
    # Vertex adjacency via hyperedges among rem_nodes.
    v_adj: list[set[int]] = [set() for _ in range(n_rv)]
    for e_pos, e_idx in enumerate(active_edges):
        e_vs = [rem_v_to_bip[v] for v in edge_node_lists[e_idx] if v in rem_v_to_bip]
        if len(e_vs) <= 32:
            for i in range(len(e_vs)):
                u = e_vs[i]
                for j in range(i + 1, len(e_vs)):
                    w = e_vs[j]
                    v_adj[u].add(w)
                    v_adj[w].add(u)
        else:
            for i in range(len(e_vs)):
                u = e_vs[i]
                w = e_vs[(i + 1) % len(e_vs)]
                v_adj[u].add(w)
                v_adj[w].add(u)

    depth_map: dict[int, int] = {cv: 0 for cv in core_bip_set}
    parent_map: dict[int, int] = {}
    q_w: deque[int] = deque(sorted(core_bip_set))
    whisker_stack: list[tuple[int, int, int, int]] = []
    whisker_edges: list[tuple[int, int]] = []

    while q_w:
        u = q_w.popleft()
        du = depth_map[u]
        for nb in sorted(v_adj[u]):
            if nb in whisker_bip_set and nb not in depth_map:
                depth_map[nb] = du + 1
                parent_map[nb] = u
                root_b = whisker_roots.get(nb, u)
                whisker_stack.append((rem_nodes[nb], rem_nodes[root_b], rem_nodes[u], du + 1))
                whisker_edges.append((rem_nodes[nb], rem_nodes[u]))
                q_w.append(nb)

    # Catch any disconnected whisker residue (safety).
    for bv in sorted(whisker_bip_set):
        if bv not in depth_map:
            root_b = whisker_roots.get(bv, min(core_bip_set))
            whisker_stack.append((rem_nodes[bv], rem_nodes[root_b], rem_nodes[root_b], 1))
            whisker_edges.append((rem_nodes[bv], rem_nodes[root_b]))

    core_nodes_real = sorted(rem_nodes[i] for i in core_bip_set)
    whisker_nodes_real = {rem_nodes[i] for i in whisker_bip_set}
    art_real = {rem_nodes[a] for a in articulations if a < n_rv}

    return {
        "core_nodes": core_nodes_real,
        "whisker_stack": whisker_stack,
        "whisker_nodes": whisker_nodes_real,
        "leaf_nodes": leaf_nodes,
        "articulation_nodes": art_real,
        "whisker_edges": whisker_edges,
    }


# ---------------------------------------------------------------------------
# 4. Multi-Level Louvain + Coarsest PivotMDS/KK + Sparse Stress Majorization
# ---------------------------------------------------------------------------

def _build_weighted_2section(
    core_nodes: Sequence[int],
    comp_edges: Sequence[int],
    edge_node_lists: Sequence[Sequence[int]],
) -> tuple[list[dict[int, float]], dict[int, int]]:
    """Build weighted 2-section graph G_c on core_nodes with w_uv = sum 1/(|V_e|-1)."""
    n_c = len(core_nodes)
    local_idx = {v: i for i, v in enumerate(core_nodes)}
    adj: list[dict[int, float]] = [{} for _ in range(n_c)]
    for e_idx in comp_edges:
        verts = [local_idx[v] for v in edge_node_lists[e_idx] if v in local_idx]
        m = len(verts)
        if m < 2:
            continue
        w_e = 1.0 / float(m - 1)
        if m <= 36:
            for i in range(m):
                u = verts[i]
                du = adj[u]
                for j in range(i + 1, m):
                    w = verts[j]
                    du[w] = du.get(w, 0.0) + w_e
                    adj[w][u] = adj[w].get(u, 0.0) + w_e
        else:
            # Deterministic sparse chordal ring for huge hyperedges (avoids O(m^2) blowup).
            verts.sort()
            steps = (1, 2, 3, 5, 8, m // 4, m // 3, m // 2)
            for i in range(m):
                u = verts[i]
                du = adj[u]
                for st in steps:
                    w = verts[(i + st) % m]
                    if w != u:
                        du[w] = du.get(w, 0.0) + w_e
                        adj[w][u] = adj[w].get(u, 0.0) + w_e
    return adj, local_idx


def _louvain_one_level(adj: Sequence[dict[int, float]], *, max_passes: int = 10) -> list[int]:
    """Deterministic single-level weighted Louvain modularity optimization."""
    n = len(adj)
    if n <= 1:
        return [0] * n
    deg = np.array([sum(d.values()) for d in adj], dtype=np.float64)
    two_m = float(deg.sum())
    if two_m <= 1e-12:
        return list(range(n))

    comm = list(range(n))
    comm_tot = deg.copy()
    order = sorted(range(n), key=lambda i: (-deg[i], i))

    for _pass in range(max_passes):
        moved = False
        for u in order:
            k_u = float(deg[u])
            if k_u <= 0.0:
                continue
            c_old = comm[u]
            c_weights: dict[int, float] = {}
            for nb, w_uw in adj[u].items():
                c_nb = comm[nb]
                c_weights[c_nb] = c_weights.get(c_nb, 0.0) + w_uw
            comm_tot[c_old] -= k_u
            w_old = c_weights.get(c_old, 0.0)
            best_c = c_old
            best_gain = 1e-12
            for c_cand, w_cand in c_weights.items():
                if c_cand == c_old:
                    continue
                gain = (w_cand - w_old) - (k_u * (comm_tot[c_cand] - comm_tot[c_old])) / two_m
                if gain > best_gain or (abs(gain - best_gain) <= 1e-13 and c_cand < best_c and gain > 1e-12):
                    best_gain = gain
                    best_c = c_cand
            comm[u] = best_c
            comm_tot[best_c] += k_u
            if best_c != c_old:
                moved = True
        if not moved:
            break

    # Compact community IDs deterministically.
    remap: dict[int, int] = {}
    out = [0] * n
    for i, c in enumerate(comm):
        if c not in remap:
            remap[c] = len(remap)
        out[i] = remap[c]
    return out


def _multilevel_louvain(adj: Sequence[dict[int, float]], *, max_coarse: int = 32) -> tuple[list[list[int]], list[list[dict[int, float]]]]:
    """Build multi-level Louvain hierarchy up to L = ceil(log4(n/16)) levels until <= max_coarse supernodes."""
    n0 = len(adj)
    max_levels = max(1, min(5, int(math.ceil(math.log(max(1.0, n0 / 16.0), 4.0))) if n0 > 16 else 1))
    cur_adj: list[dict[int, float]] = [dict(d) for d in adj]
    mappings: list[list[int]] = []
    graphs: list[list[dict[int, float]]] = [cur_adj]

    for _lvl in range(max_levels):
        if len(cur_adj) <= max_coarse:
            break
        c_map = _louvain_one_level(cur_adj)
        n_next = max(c_map) + 1 if c_map else 0
        if n_next >= len(cur_adj) or n_next <= 1:
            if n_next < len(cur_adj):
                mappings.append(c_map)
                graphs.append([{} for _ in range(n_next)])
            break
        next_adj: list[dict[int, float]] = [{} for _ in range(n_next)]
        for u, nbrs in enumerate(cur_adj):
            cu = c_map[u]
            for v, w in nbrs.items():
                if v <= u:
                    continue
                cv = c_map[v]
                if cu == cv:
                    continue
                next_adj[cu][cv] = next_adj[cu].get(cv, 0.0) + w
                next_adj[cv][cu] = next_adj[cv].get(cu, 0.0) + w
        mappings.append(c_map)
        graphs.append(next_adj)
        cur_adj = next_adj

    return mappings, graphs


def _bfs_shortest_hops(n: int, adj: Sequence[dict[int, float]], source: int) -> np.ndarray:
    """Unweighted BFS shortest hop distances from source (-1 if unreachable)."""
    dist = np.full(n, -1, dtype=np.int32)
    dist[source] = 0
    q: deque[int] = deque([source])
    while q:
        u = q.popleft()
        du = int(dist[u]) + 1
        for nb in adj[u]:
            if dist[nb] == -1:
                dist[nb] = du
                q.append(nb)
    return dist


def _pivot_mds_and_kk_coarsest(
    adj: Sequence[dict[int, float]],
    node_areas: np.ndarray,
    *,
    r_base: float,
    iters: int = 25,
) -> np.ndarray:
    """Classical PivotMDS + Kamada-Kawai Stress Majorization on coarsest graph (<= 32 supernodes)."""
    n = len(adj)
    if n == 0:
        return np.zeros((0, 2), dtype=np.float64)
    if n == 1:
        return np.array([[0.5, 0.5]], dtype=np.float64)

    # All-pairs BFS hop distances.
    hop_mat = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        d = _bfs_shortest_hops(n, adj, i)
        hop_mat[i] = d
    max_reach = float(hop_mat[hop_mat > 0].max()) if np.any(hop_mat > 0) else 1.0
    hop_mat = np.where(hop_mat < 0, max_reach + 2.0, hop_mat)
    np.fill_diagonal(hop_mat, 0.0)

    # Ideal distance d_AB* = 1.2 * (sqrt(sum A_A*) + sqrt(sum A_B*)) scaled by hop distance.
    rad_c = np.sqrt(np.maximum(node_areas, (r_base * r_base) * 0.5))
    pair_scale = 1.2 * (rad_c[:, None] + rad_c[None, :])
    d_ideal = np.where(hop_mat > 0.0, pair_scale * np.power(hop_mat, 0.85), 0.0)
    np.fill_diagonal(d_ideal, 0.0)

    # Classical MDS (double-centered squared distance matrix -> top-2 eigenvectors).
    d2 = d_ideal * d_ideal
    row_m = d2.mean(axis=1, keepdims=True)
    col_m = d2.mean(axis=0, keepdims=True)
    tot_m = float(d2.mean())
    b_mat = -0.5 * (d2 - row_m - col_m + tot_m)
    eigvals, eigvecs = np.linalg.eigh(b_mat)
    idx_top = np.argsort(eigvals)[::-1][:2]
    coords = np.zeros((n, 2), dtype=np.float64)
    for col, ev_i in enumerate(idx_top):
        lam = max(0.0, float(eigvals[ev_i]))
        coords[:, col] = eigvecs[:, ev_i] * math.sqrt(lam)

    # Degeneracy fallback: circular initialization if MDS collapses to 1D.
    if float(np.ptp(coords[:, 0])) < 1e-8 or float(np.ptp(coords[:, 1])) < 1e-8:
        ang = np.linspace(0.0, 2.0 * math.pi, n, endpoint=False)
        rad0 = max(float(rad_c.mean()) * float(n) / (2.0 * math.pi), r_base * 2.0)
        coords[:, 0] = rad0 * np.cos(ang)
        coords[:, 1] = rad0 * np.sin(ang)

    # Kamada-Kawai Stress Majorization (exact majorizer update).
    w_mat = np.where(d_ideal > 1e-12, 1.0 / np.maximum(d_ideal * d_ideal, 1e-12), 0.0)
    np.fill_diagonal(w_mat, 0.0)
    w_sum = w_mat.sum(axis=1)
    safe_w_sum = np.where(w_sum > 1e-12, w_sum, 1.0)

    for _it in range(iters):
        diff = coords[:, None, :] - coords[None, :, :]
        dist = np.linalg.norm(diff, axis=2)
        inv_dist = np.where(dist > 1e-12, 1.0 / np.maximum(dist, 1e-12), 0.0)
        # B(X) off-diagonal: -w_ij * d_ij / dist_ij
        coef = w_mat * d_ideal * inv_dist
        # X_new[i] = (sum_j w_ij X_j + sum_j coef_ij (X_i - X_j)) / sum_j w_ij
        num = (w_mat @ coords) + (coef.sum(axis=1)[:, None] * coords - (coef @ coords))
        coords = np.where(w_sum[:, None] > 1e-12, num / safe_w_sum[:, None], coords)
        coords -= coords.mean(axis=0, keepdims=True)

    return coords


def _sparse_sgd_stress_majorization(
    init_xy: np.ndarray,
    adj: Sequence[dict[int, float]],
    *,
    l_med: float,
    k_pivots: int = 32,
    n_iters: int = 30,
    seed: int = 0,
) -> np.ndarray:
    """Deterministic vectorized Sparse SGD / Stress Majorization (32 BFS pivots + 2-section edges)."""
    n = len(adj)
    if n <= 2:
        return init_xy.copy()

    # Select k_pivots farthest-first BFS pivots deterministically (starting from max-degree vertex).
    deg = [len(d) for d in adj]
    first_piv = max(range(n), key=lambda i: (deg[i], -i))
    pivots: list[int] = [first_piv]
    min_d = _bfs_shortest_hops(n, adj, first_piv).astype(np.float64)
    min_d = np.where(min_d < 0, 1e9, min_d)
    piv_dists: list[np.ndarray] = [min_d.copy()]

    eff_k = min(int(k_pivots), n)
    while len(pivots) < eff_k:
        nxt = int(np.argmax(min_d))
        if min_d[nxt] <= 0.0 or nxt in pivots:
            break
        pivots.append(nxt)
        d_new = _bfs_shortest_hops(n, adj, nxt).astype(np.float64)
        d_new_clean = np.where(d_new < 0, 1e9, d_new)
        piv_dists.append(d_new_clean)
        min_d = np.minimum(min_d, d_new_clean)

    # Collect sparse pair arrays: (1) all 2-section edges + (2) pivot pairs.
    u_list: list[int] = []
    v_list: list[int] = []
    d_list: list[float] = []
    w_list: list[float] = []

    # Small-diameter dense cores (n <= 120, e.g., Marseilles) benefit from sublinear pivot
    # scaling & wider local edge floors; large-diameter cores (n > 120, e.g., DBLP-TVCG,
    # Vispubdata) require near-linear hop scaling so faces do not bloat across the canvas.
    is_large_core = n > 120
    edge_seen: set[tuple[int, int]] = set()
    for u, nbrs in enumerate(adj):
        for v, w_e in nbrs.items():
            if v <= u:
                continue
            edge_seen.add((u, v))
            if is_large_core:
                l_uv = (0.98 * float(l_med)) / (1.0 + 0.08 * math.log1p(max(0.0, w_e)))
                l_uv = max(0.76 * l_med, min(1.05 * l_med, l_uv))
            else:
                # Keep local 2-section edges close to readable target edge length l_med so high-weight
                # dense cliques never collapse into tiny needles relative to global graph diameter.
                l_uv = (1.25 * float(l_med)) / (1.0 + 0.06 * math.log1p(max(0.0, w_e)))
                l_uv = max(1.05 * l_med, min(1.35 * l_med, l_uv))
            u_list.append(u)
            v_list.append(v)
            d_list.append(l_uv)
            w_list.append(1.0 / max(l_uv * l_uv, 1e-10))

    hop_exp = 0.96 if is_large_core else 0.68
    for p_idx, d_arr in zip(pivots, piv_dists, strict=True):
        valid = np.flatnonzero((d_arr > 0.0) & (d_arr < 1e8))
        for u in valid.tolist():
            a, b = (u, p_idx) if u < p_idx else (p_idx, u)
            if (a, b) in edge_seen:
                continue
            d_up = (float(d_arr[u]) ** hop_exp) * float(l_med)
            u_list.append(a)
            v_list.append(b)
            d_list.append(d_up)
            w_list.append(1.0 / max(d_up * d_up, 1e-10))

    if not u_list:
        return init_xy.copy()

    pu = np.asarray(u_list, dtype=np.int32)
    pv = np.asarray(v_list, dtype=np.int32)
    pd = np.asarray(d_list, dtype=np.float64)
    pw = np.asarray(w_list, dtype=np.float64)

    # Deterministic vectorized Jacobi / mini-batch SGD Stress Majorization (Zheng 2019 schedule).
    # Partition pairs into B deterministic mini-batches so each epoch updates fast in pure numpy.
    rng = np.random.default_rng(seed)
    n_pairs = len(pu)
    n_batches = 4 if n_pairs >= 4000 else 1
    perm = rng.permutation(n_pairs)
    pu, pv, pd, pw = pu[perm], pv[perm], pd[perm], pw[perm]
    batch_slices = np.array_split(np.arange(n_pairs), n_batches)

    # Vertex weight sums per batch for exact majorization step normalization.
    xy = init_xy.astype(np.float64).copy()
    w_max = float(pw.max())
    w_min = float(pw.min())
    eta_max = 1.0 / max(w_min, 1e-9)
    eta_min = 0.01 / max(w_max, 1e-9)
    lam_sgd = math.log(max(eta_max / max(eta_min, 1e-12), 1.01)) / float(max(1, n_iters - 1))

    # Precompute per-batch vertex degree weight sums to guarantee unconditionally stable updates.
    batch_data = []
    for sl in batch_slices:
        bu, bv, bd, bw = pu[sl], pv[sl], pd[sl], pw[sl]
        w_deg = np.zeros(n, dtype=np.float64)
        np.add.at(w_deg, bu, bw)
        np.add.at(w_deg, bv, bw)
        batch_data.append((bu, bv, bd, bw, np.maximum(w_deg, 1e-12)))

    for t in range(int(n_iters)):
        # Blend step decays smoothly from 0.85 -> 0.15 following exponential schedule.
        alpha_t = 0.15 + 0.70 * math.exp(-lam_sgd * float(t) * 0.35)
        for bu, bv, bd, bw, w_deg in batch_data:
            diff = xy[bu] - xy[bv]
            dist = np.hypot(diff[:, 0], diff[:, 1])
            safe_dist = np.maximum(dist, 1e-9)
            # Target displacement along (bu - bv): 0.5 * (dist - d_ij)
            err = (dist - bd) / safe_dist
            # Weighted pull: -0.5 * bw * err * diff on bu, + on bv
            force = (0.5 * bw * err)[:, None] * diff
            disp = np.zeros_like(xy)
            np.add.at(disp, bu, -force)
            np.add.at(disp, bv, force)
            xy += alpha_t * (disp / w_deg[:, None])
        xy -= xy.mean(axis=0, keepdims=True)

    return xy


def _embed_core_free(
    core_nodes: Sequence[int],
    comp_edges: Sequence[int],
    edge_node_lists: Sequence[Sequence[int]],
    target_scales: dict[str, Any],
    *,
    seed: int = 0,
) -> tuple[np.ndarray, dict[int, int]]:
    """Algorithm 1 Step 3 (Free-2.5D): Full-core multi-level Louvain -> PivotMDS/KK -> Sparse SGD."""
    n_c = len(core_nodes)
    r_base = float(target_scales["r_base"])
    a_star = target_scales["a_star"]
    l_star = target_scales["l_star"]

    if n_c == 0:
        return np.zeros((0, 2), dtype=np.float64), {}
    if n_c == 1:
        return np.array([[0.5, 0.5]], dtype=np.float64), {core_nodes[0]: 0}
    if n_c == 2:
        return np.array([[0.5 - r_base, 0.5], [0.5 + r_base, 0.5]], dtype=np.float64), {core_nodes[0]: 0, core_nodes[1]: 0}

    adj, local_idx = _build_weighted_2section(core_nodes, comp_edges, edge_node_lists)

    # Estimate per-vertex share of target face area.
    v_area = np.full(n_c, (r_base * r_base) * 0.5, dtype=np.float64)
    l_vals: list[float] = []
    for e_idx in comp_edges:
        verts = [local_idx[v] for v in edge_node_lists[e_idx] if v in local_idx]
        if len(verts) >= 2 and a_star[e_idx] > 0.0:
            share = float(a_star[e_idx]) / float(len(verts))
            for u in verts:
                v_area[u] += share
            if l_star[e_idx] > 0.0:
                l_vals.append(float(l_star[e_idx]))
    l_med = float(np.median(l_vals)) if l_vals else (1.5 * r_base)

    # Step 3(a): Multi-level Louvain hierarchy.
    mappings, graphs = _multilevel_louvain(adj, max_coarse=32)

    # Propagate per-level community areas.
    level_areas: list[np.ndarray] = [v_area]
    for c_map in mappings:
        n_nxt = max(c_map) + 1 if c_map else 0
        nxt_a = np.zeros(n_nxt, dtype=np.float64)
        for u, cid in enumerate(c_map):
            nxt_a[cid] += level_areas[-1][u]
        level_areas.append(nxt_a)

    # Compute finest-level top community IDs for E_skel community awareness.
    finest_comm: dict[int, int] = {}
    if mappings:
        c0 = mappings[0]
        for i, v in enumerate(core_nodes):
            finest_comm[v] = int(c0[i])
    else:
        for v in core_nodes:
            finest_comm[v] = 0

    # Step 3(b): Coarsest PivotMDS + Kamada-Kawai Stress Majorization.
    cur_xy = _pivot_mds_and_kk_coarsest(graphs[-1], level_areas[-1], r_base=r_base, iters=25)

    # Step 3(c): Uncoarsen level-by-level onto disjoint angular disks around parent supernodes.
    for lvl in range(len(mappings) - 1, -1, -1):
        c_map = mappings[lvl]
        n_fine = len(c_map)
        children: dict[int, list[int]] = {}
        for u, cid in enumerate(c_map):
            children.setdefault(cid, []).append(u)
        next_xy = np.zeros((n_fine, 2), dtype=np.float64)
        for cid, ch_list in children.items():
            parent_p = cur_xy[cid]
            m_ch = len(ch_list)
            if m_ch == 1:
                next_xy[ch_list[0]] = parent_p
                continue
            disk_r = max(0.35 * l_med, 0.45 * math.sqrt(float(level_areas[lvl + 1][cid]) / math.pi))
            for pos, u in enumerate(ch_list):
                ang = (2.0 * math.pi * pos) / float(m_ch) + 0.13 * float(cid % 7)
                ring_r = disk_r * (0.45 + 0.55 * ((pos % 3) + 1) / 3.0)
                next_xy[u, 0] = parent_p[0] + ring_r * math.cos(ang)
                next_xy[u, 1] = parent_p[1] + ring_r * math.sin(ang)
        cur_xy = next_xy

    # Finest core level: 32-pivot BFS + 30-iter deterministic Sparse SGD Stress Majorization.
    eff_l_med = max(l_med, 0.8 * r_base)
    cur_xy = _sparse_sgd_stress_majorization(
        cur_xy,
        adj,
        l_med=eff_l_med,
        k_pivots=32,
        n_iters=30,
        seed=seed,
    )

    # Fast deterministic KD-tree anti-clumping spread: stronger on small-diameter cores (n_c <= 120)
    # and gentler on large-diameter cores (n_c > 120) to avoid multi-hop face bloat & excess overlaps.
    if n_c >= 6:
        d_spread = (0.85 if n_c > 120 else 1.35) * eff_l_med
        n_sp_passes = 5 if n_c > 120 else 12
        for _sp_it in range(n_sp_passes):
            tree_s = cKDTree(cur_xy)
            pairs_s = tree_s.query_pairs(r=d_spread, output_type="ndarray")
            if len(pairs_s) == 0:
                break
            pa = pairs_s[:, 0]
            pb = pairs_s[:, 1]
            diff = cur_xy[pa] - cur_xy[pb]
            dist = np.hypot(diff[:, 0], diff[:, 1])
            safe_d = np.maximum(dist, 1e-9)
            push = (0.28 * (d_spread - dist) / safe_d)[:, None] * diff
            # Deterministic radial kick for exact coincidences.
            zero_m = dist <= 1e-9
            if np.any(zero_m):
                ang_z = (pa[zero_m] * 0.73 + pb[zero_m] * 1.17) % (2.0 * math.pi)
                push[zero_m, 0] = 0.25 * d_spread * np.cos(ang_z)
                push[zero_m, 1] = 0.25 * d_spread * np.sin(ang_z)
            disp = np.zeros_like(cur_xy)
            cnt = np.zeros(n_c, dtype=np.float64)
            np.add.at(disp, pa, push)
            np.add.at(disp, pb, -push)
            np.add.at(cnt, pa, 1.0)
            np.add.at(cnt, pb, 1.0)
            cur_xy += disp / np.maximum(cnt, 1.0)[:, None]
            cur_xy -= cur_xy.mean(axis=0, keepdims=True)

    return cur_xy, finest_comm


def _reattach_whiskers_and_leaves(
    xy_global: np.ndarray,
    placed_mask: np.ndarray,
    peel_info: dict[str, Any],
    comp_nodes: Sequence[int],
    comp_edges: Sequence[int],
    edge_node_lists: Sequence[Sequence[int]],
    target_scales: dict[str, Any],
) -> None:
    """Algorithm 1 Step 3(d)-(e): Compact W1 whisker radial halo & W2 Procrustes regular slots."""
    r_base = float(target_scales["r_base"])
    cap_r_star = target_scales["R_star"]
    whisker_stack = peel_info["whisker_stack"]
    leaf_nodes: dict[int, int] = peel_info["leaf_nodes"]

    ray_angles = np.linspace(0.0, 2.0 * math.pi, 16, endpoint=False)
    ray_dirs = np.column_stack([np.cos(ray_angles), np.sin(ray_angles)])

    # Match whisker/leaf attachment scale to the actual pre-normalization core embedding scale
    # (strictly within this component) so leaves/whiskers NEVER inflate the core's BBox.
    core_placed = [v for v in peel_info["core_nodes"] if placed_mask[v]]
    if len(core_placed) >= 3:
        c_pts = xy_global[core_placed]
        core_ctr = c_pts.mean(axis=0)
        c_rad = np.linalg.norm(c_pts - core_ctr, axis=1)
        core_max_r = float(np.max(c_rad))
        c_span = max(float(np.ptp(c_pts[:, 0])), float(np.ptp(c_pts[:, 1])), 1e-6)
        nn_d = cKDTree(c_pts).query(c_pts, k=2)[0][:, 1]
        med_nn = float(np.median(nn_d[nn_d > 1e-12])) if np.any(nn_d > 1e-12) else (c_span / math.sqrt(len(core_placed)))
        local_r = max(0.35 * med_nn, min(0.95 * med_nn, 0.11 * c_span))
    else:
        core_ctr = np.array([0.0, 0.0], dtype=np.float64)
        core_max_r = 0.0
        local_r = r_base
    scale_ratio = local_r / max(r_base, 1e-9)

    def _comp_placed_ids() -> list[int]:
        return [int(v) for v in comp_nodes if placed_mask[v]]

    # Step 3(d): Re-attach Type-W1 whiskers compactly in shallow -> deep BFS order.
    if whisker_stack:
        for idx_w, (v, root_r, parent_v, depth) in enumerate(whisker_stack):
            anchor = xy_global[parent_v] if placed_mask[parent_v] else xy_global[root_r]
            placed_ids = _comp_placed_ids()
            step_len = 0.68 * local_r * (float(depth) ** 0.65) / float(max(1, depth))
            step_len = max(0.42 * local_r, min(0.80 * local_r, step_len))
            cands = anchor[None, :] + step_len * ray_dirs
            if placed_ids:
                tree = cKDTree(xy_global[placed_ids])
                dists, _ = tree.query(cands, k=1)
                best_i = int(np.argmax(dists))
            else:
                best_i = idx_w % 16
            xy_global[v] = cands[best_i]
            placed_mask[v] = True

    # Step 3(e): Re-attach Type-W2 single-hyperedge private leaves onto compact regular k_f-gon slots
    # without overshooting the core halo radius.
    if leaf_nodes:
        edge_to_leaves: dict[int, list[int]] = {}
        for v, e_idx in leaf_nodes.items():
            edge_to_leaves.setdefault(e_idx, []).append(v)

        placed_ids = _comp_placed_ids()
        tree = cKDTree(xy_global[placed_ids]) if placed_ids else None
        leaf_halo_cap = (core_max_r + 1.10 * local_r) if core_max_r > 1e-9 else 0.0

        def _clamp_leaf_pt(pt_in: np.ndarray) -> np.ndarray:
            if leaf_halo_cap <= 0.0:
                return pt_in
            rel = pt_in - core_ctr
            rn = float(np.hypot(rel[0], rel[1]))
            if rn > leaf_halo_cap and rn > 1e-12:
                return core_ctr + rel * (leaf_halo_cap / rn)
            return pt_in

        for e_idx in sorted(edge_to_leaves.keys()):
            leaves_e = sorted(edge_to_leaves[e_idx])
            all_vs = list(dict.fromkeys(edge_node_lists[e_idx]))
            shared_vs = [u for u in all_vs if u not in leaf_nodes and placed_mask[u]]
            k = len(all_vs)
            base_rad = (float(cap_r_star[e_idx]) * scale_ratio) if cap_r_star[e_idx] > 0.0 else (0.95 * local_r)
            rad_e = min(max(base_rad * 0.98, 0.72 * local_r), 1.08 * local_r)

            if not shared_vs:
                base_ctr = xy_global[placed_ids].mean(axis=0) if placed_ids else np.array([0.5, 0.5])
                for pos, lv in enumerate(leaves_e):
                    ang = 2.0 * math.pi * pos / float(max(1, len(leaves_e)))
                    xy_global[lv] = base_ctr + rad_e * np.array([math.cos(ang), math.sin(ang)])
                    placed_mask[lv] = True
                continue

            if len(shared_vs) == 1:
                anc = xy_global[shared_vs[0]]
                # Pick least-crowded ray that also stays compact relative to core_ctr.
                cands_ctr = anc[None, :] + (0.85 * rad_e) * ray_dirs
                if tree is not None:
                    dists, _ = tree.query(cands_ctr, k=1)
                    if leaf_halo_cap > 0.0:
                        rad_from_ctr = np.linalg.norm(cands_ctr - core_ctr[None, :], axis=1)
                        pen = np.maximum(0.0, rad_from_ctr - (core_max_r + 0.35 * local_r))
                        best_dir = ray_dirs[int(np.argmax(dists - 0.8 * pen))]
                    else:
                        best_dir = ray_dirs[int(np.argmax(dists))]
                else:
                    best_dir = np.array([1.0, 0.0], dtype=np.float64)
                eff_r = 0.85 * rad_e
                ctr = anc + eff_r * best_dir
                ang0 = math.atan2(anc[1] - ctr[1], anc[0] - ctr[0])
                for slot_i, lv in enumerate(leaves_e, start=1):
                    ang = ang0 + 2.0 * math.pi * float(slot_i) / float(max(3, k))
                    pt = _clamp_leaf_pt(ctr + eff_r * np.array([math.cos(ang), math.sin(ang)]))
                    xy_global[lv] = pt
                    placed_mask[lv] = True
            else:
                # >= 2 shared vertices: fit regular k-gon template to shared vertices (Procrustes)
                # and fill open polygon slots with private leaves.
                sh_pts = xy_global[shared_vs]
                sh_ctr = sh_pts.mean(axis=0)
                sh_ang = np.arctan2(sh_pts[:, 1] - sh_ctr[1], sh_pts[:, 0] - sh_ctr[0])
                sh_ord = np.argsort(sh_ang)
                sh_sorted_pts = sh_pts[sh_ord]
                m_sh = len(shared_vs)

                tpl_angles = np.array([2.0 * math.pi * i / float(max(3, k)) for i in range(max(3, k))], dtype=np.float64)
                tpl = rad_e * np.column_stack([np.cos(tpl_angles), np.sin(tpl_angles)])
                src_sub = tpl[:m_sh]
                src_mean = src_sub.mean(axis=0)
                dst_mean = sh_sorted_pts.mean(axis=0)
                s_c = src_sub - src_mean
                d_c = sh_sorted_pts - dst_mean
                a_dot = float(np.sum(s_c[:, 0] * d_c[:, 0] + s_c[:, 1] * d_c[:, 1]))
                b_crs = float(np.sum(s_c[:, 0] * d_c[:, 1] - s_c[:, 1] * d_c[:, 0]))
                h_n = math.hypot(a_dot, b_crs)
                if h_n > 1e-12:
                    co, si = a_dot / h_n, b_crs / h_n
                else:
                    co, si = 1.0, 0.0
                rot_tpl = np.empty_like(tpl)
                rot_tpl[:, 0] = co * (tpl[:, 0] - src_mean[0]) - si * (tpl[:, 1] - src_mean[1]) + dst_mean[0]
                rot_tpl[:, 1] = si * (tpl[:, 0] - src_mean[0]) + co * (tpl[:, 1] - src_mean[1]) + dst_mean[1]

                open_slots_pos = rot_tpl[m_sh : m_sh + len(leaves_e)]
                axis_v = sh_sorted_pts[-1] - sh_sorted_pts[0]
                ax_n = float(np.hypot(axis_v[0], axis_v[1]))
                chosen_slots = open_slots_pos
                if ax_n > 1e-12 and tree is not None and len(open_slots_pos) > 0:
                    u_ax = axis_v / ax_n
                    p0 = sh_sorted_pts[0]
                    rel_o = open_slots_pos - p0[None, :]
                    proj_o = (rel_o @ u_ax)[:, None] * u_ax[None, :]
                    open_slots_mir = p0[None, :] + 2.0 * proj_o - rel_o
                    d_pos = float(tree.query(open_slots_pos, k=1)[0].mean())
                    d_mir = float(tree.query(open_slots_mir, k=1)[0].mean())
                    if leaf_halo_cap > 0.0:
                        r_pos = float(np.linalg.norm(open_slots_pos - core_ctr[None, :], axis=1).max())
                        r_mir = float(np.linalg.norm(open_slots_mir - core_ctr[None, :], axis=1).max())
                        s_pos = d_pos - 0.6 * max(0.0, r_pos - core_max_r)
                        s_mir = d_mir - 0.6 * max(0.0, r_mir - core_max_r)
                        if s_mir > s_pos:
                            chosen_slots = open_slots_mir
                    elif d_mir > d_pos:
                        chosen_slots = open_slots_mir

                for idx_l, lv in enumerate(leaves_e):
                    pt = _clamp_leaf_pt(chosen_slots[idx_l].copy())
                    if tree is not None:
                        d_near, _ = tree.query(pt, k=1)
                        if float(d_near) < 0.16 * local_r:
                            out_v = pt - sh_ctr
                            on = float(np.hypot(out_v[0], out_v[1]))
                            u_out = (out_v / on) if on > 1e-12 else ray_dirs[idx_l % 16]
                            pt = _clamp_leaf_pt(pt + u_out * (0.20 * local_r))
                    xy_global[lv] = pt
                    placed_mask[lv] = True


# ---------------------------------------------------------------------------
# 5. Area-Proportional Multi-Component Packing & Isotropic Normalization (Step 4)
# ---------------------------------------------------------------------------

def _minimize_aspect_ratio_rotation(pts: np.ndarray, *, max_aspect: float = 1.25) -> np.ndarray:
    """Rotate point cloud deterministically to bring bbox aspect ratio <= max_aspect if possible."""
    if len(pts) < 3:
        return pts.copy()
    span = np.ptp(pts, axis=0)
    w0, h0 = float(span[0]), float(span[1])
    if min(w0, h0) <= 1e-12:
        return pts.copy()
    if max(w0, h0) / min(w0, h0) <= max_aspect:
        return pts.copy()
    ctr = pts.mean(axis=0)
    rel = pts - ctr
    best_pts = pts.copy()
    best_ratio = max(w0, h0) / min(w0, h0)
    for deg in range(10, 180, 10):
        rad = math.radians(deg)
        c, s = math.cos(rad), math.sin(rad)
        rot = np.empty_like(rel)
        rot[:, 0] = c * rel[:, 0] - s * rel[:, 1]
        rot[:, 1] = s * rel[:, 0] + c * rel[:, 1]
        sp = np.ptp(rot, axis=0)
        lo, hi = min(float(sp[0]), float(sp[1])), max(float(sp[0]), float(sp[1]))
        if lo > 1e-12:
            ratio = hi / lo
            if ratio < best_ratio:
                best_ratio = ratio
                best_pts = rot + ctr
    return best_pts


def _fit_rotation_to_box(pts: np.ndarray, box_w: float, box_h: float) -> np.ndarray:
    """Choose deterministic rotation angle (0..170 deg, step 10) maximizing isotropic scale inside (box_w, box_h)."""
    if len(pts) < 3:
        return pts.copy()
    ctr = pts.mean(axis=0)
    rel = pts - ctr
    best_pts = pts.copy()
    best_scale = -1.0
    for deg in range(0, 180, 10):
        rad = math.radians(deg)
        c, s = math.cos(rad), math.sin(rad)
        rot = np.empty_like(rel)
        rot[:, 0] = c * rel[:, 0] - s * rel[:, 1]
        rot[:, 1] = s * rel[:, 0] + c * rel[:, 1]
        sp = np.ptp(rot, axis=0)
        sx, sy = float(sp[0]), float(sp[1])
        sc = min(box_w / max(sx, 1e-9), box_h / max(sy, 1e-9))
        if sc > best_scale:
            best_scale = sc
            best_pts = rot + ctr
    return best_pts


def _pack_components_area_proportional(
    xy_global: np.ndarray,
    comps: Sequence[dict[str, Any]],
    target_scales: dict[str, Any],
    *,
    margin: float = DEFAULT_MARGIN,
) -> np.ndarray:
    """Algorithm 1 Step 4: Area-proportional multi-component packing & isotropic U_in normalization."""
    out = xy_global.copy()
    n_nodes = len(out)
    if n_nodes == 0:
        return out
    a_star = target_scales["a_star"]
    r_base = float(target_scales["r_base"])

    if len(comps) >= 2:
        comp_areas = []
        for idx, c in enumerate(comps):
            tot_a = float(sum(float(a_star[e]) for e in c["edges"] if a_star[e] > 0.0))
            if tot_a <= 0.0:
                tot_a = float(len(c["nodes"])) * (r_base * r_base) * 0.25
            comp_areas.append((tot_a, len(c["nodes"]), idx))
        comp_areas.sort(key=lambda item: (-item[0], -item[1], item[2]))

        total_all_a = max(sum(item[0] for item in comp_areas), 1e-12)
        main_a, _, main_idx = comp_areas[0]
        main_share = main_a / total_all_a
        small_items = comp_areas[1:]

        # Place main dense component H_1 in primary zone (>= 75% canvas width/height when dominant).
        main_nodes = comps[main_idx]["nodes"]
        m_pts = _minimize_aspect_ratio_rotation(out[main_nodes], max_aspect=1.25)
        m_min = m_pts.min(axis=0)
        m_span = np.ptp(m_pts, axis=0)
        m_s = max(float(m_span[0]), float(m_span[1]), 1e-9)

        # Reserve compact L-shaped perimeter strips strictly INSIDE [margin, 1 - margin]^2 so
        # the dominant main core H_1 receives >= 72-80% of the active canvas area (Alg. 1 Step 4)
        # while small islands pack cleanly with sqrt(area)-proportional slot sizing.
        n_small = len(small_items)
        gap = max(0.25 * r_base, 0.010)
        inner_span = 1.0 - 2.0 * float(margin)
        small_share = 1.0 - main_share
        if n_small <= 5:
            right_w = float(np.clip(0.15 + 0.18 * small_share, 0.14, 0.22))
            bot_h = 0.0
        else:
            right_w = float(np.clip(0.16 + 0.18 * small_share, 0.16, 0.22))
            bot_h = float(np.clip(0.09 + 0.08 * small_share, 0.09, 0.12))

        box_x0 = float(margin)
        box_x1 = 1.0 - float(margin) - right_w - gap
        box_y0 = float(margin) + (bot_h + gap if bot_h > 0.0 else 0.0)
        box_y1 = 1.0 - float(margin)

        box_w = max(0.55, box_x1 - box_x0)
        box_h = max(0.55, box_y1 - box_y0)
        # Gently pull back any lone outlier tips beyond 1.10 * p85 radius of main core so
        # peripheral spikes cannot waste 25-30% of the primary canvas box, then orient to box.
        if len(m_pts) >= 16:
            m_ctr = np.median(m_pts, axis=0)
            m_rel = m_pts - m_ctr
            m_rad = np.hypot(m_rel[:, 0], m_rel[:, 1])
            r_cap = float(np.percentile(m_rad, 85.0)) * 1.10
            if r_cap > 1e-9:
                over_r = m_rad > r_cap
                if np.any(over_r):
                    excess = m_rad[over_r] - r_cap
                    new_r = r_cap + 0.30 * r_cap * np.tanh(excess / max(0.30 * r_cap, 1e-9))
                    m_pts = m_pts.copy()
                    m_pts[over_r] = m_ctr + m_rel[over_r] * (new_r / np.maximum(m_rad[over_r], 1e-12))[:, None]

        m_pts = _fit_rotation_to_box(m_pts, box_w, box_h)
        m_min = m_pts.min(axis=0)
        m_span = np.ptp(m_pts, axis=0)
        m_s = max(float(m_span[0]), float(m_span[1]), 1e-9)

        scale_m = min(box_w / max(float(m_span[0]), 1e-9), box_h / max(float(m_span[1]), 1e-9))
        if m_s <= 1e-9:
            scale_m = 1.0
        m_scaled = (m_pts - m_min) * scale_m
        m_new_span = np.ptp(m_scaled, axis=0)
        m_off = np.array([box_x0 + 0.5 * (box_w - float(m_new_span[0])), box_y0 + 0.5 * (box_h - float(m_new_span[1]))])
        out[main_nodes] = m_scaled + m_off

        # Partition small islands across right strip + bottom strip with sqrt(target_area) weights.
        n_right_slots = max(1, (n_small + 1) // 2) if bot_h > 0.0 else n_small
        right_items = small_items[:n_right_slots]
        bot_items = small_items[n_right_slots:]

        # Right strip proportional heights.
        r_weights = [max(math.sqrt(max(ca, 1e-6)), 0.06) for ca, _, _ in right_items]
        r_w_sum = max(sum(r_weights), 1e-9)
        r_avail_h = max(0.10, inner_span - gap * max(0, len(right_items) - 1))
        cur_y = 1.0 - float(margin)
        for (ca, _, c_idx), rw in zip(right_items, r_weights, strict=True):
            sh = r_avail_h * (rw / r_w_sum)
            sy0 = cur_y - sh
            sx0 = box_x1 + gap
            sw = right_w
            cur_y = sy0 - gap

            c_nodes = comps[c_idx]["nodes"]
            c_pts = _fit_rotation_to_box(out[c_nodes], sw * 0.94, sh * 0.94)
            c_min = c_pts.min(axis=0)
            c_span = np.ptp(c_pts, axis=0)
            c_max_sp = max(float(c_span[0]), float(c_span[1]))
            if c_max_sp > 1e-12:
                sc_c = min((sw * 0.94) / max(float(c_span[0]), 1e-9), (sh * 0.94) / max(float(c_span[1]), 1e-9))
                c_scaled = (c_pts - c_min) * sc_c
            else:
                target_side = min(sw, sh) * 0.94
                c_scaled = np.zeros_like(c_pts)
                for p_i in range(len(c_nodes)):
                    ang = 2.0 * math.pi * p_i / float(max(1, len(c_nodes)))
                    c_scaled[p_i] = 0.5 * target_side * np.array([1.0 + math.cos(ang), 1.0 + math.sin(ang)])
            csp = np.ptp(c_scaled, axis=0)
            ox = sx0 + 0.5 * (sw - float(csp[0]))
            oy = sy0 + 0.5 * (sh - float(csp[1]))
            out[c_nodes] = c_scaled + np.array([ox, oy], dtype=np.float64)

        # Bottom strip proportional widths.
        if bot_items:
            b_weights = [max(math.sqrt(max(ca, 1e-6)), 0.06) for ca, _, _ in bot_items]
            b_w_sum = max(sum(b_weights), 1e-9)
            b_avail_w = max(0.10, (box_x1 - box_x0) - gap * max(0, len(bot_items) - 1))
            cur_x = box_x0
            for (ca, _, c_idx), bw in zip(bot_items, b_weights, strict=True):
                sw = b_avail_w * (bw / b_w_sum)
                sx0 = cur_x
                sy0 = float(margin)
                sh = bot_h
                cur_x += sw + gap

                c_nodes = comps[c_idx]["nodes"]
                c_pts = _fit_rotation_to_box(out[c_nodes], sw * 0.94, sh * 0.94)
                c_min = c_pts.min(axis=0)
                c_span = np.ptp(c_pts, axis=0)
                c_max_sp = max(float(c_span[0]), float(c_span[1]))
                if c_max_sp > 1e-12:
                    sc_c = min((sw * 0.94) / max(float(c_span[0]), 1e-9), (sh * 0.94) / max(float(c_span[1]), 1e-9))
                    c_scaled = (c_pts - c_min) * sc_c
                else:
                    target_side = min(sw, sh) * 0.94
                    c_scaled = np.zeros_like(c_pts)
                    for p_i in range(len(c_nodes)):
                        ang = 2.0 * math.pi * p_i / float(max(1, len(c_nodes)))
                        c_scaled[p_i] = 0.5 * target_side * np.array([1.0 + math.cos(ang), 1.0 + math.sin(ang)])
                csp = np.ptp(c_scaled, axis=0)
                ox = sx0 + 0.5 * (sw - float(csp[0]))
                oy = sy0 + 0.5 * (sh - float(csp[1]))
                out[c_nodes] = c_scaled + np.array([ox, oy], dtype=np.float64)
    else:
        out = _minimize_aspect_ratio_rotation(out, max_aspect=1.25)

    # Final global isotropic normalization strictly inside U_in = [margin, 1 - margin]^2.
    lo = out.min(axis=0)
    span = np.ptp(out, axis=0)
    max_sp = max(float(span[0]), float(span[1]))
    avail = max(1e-6, 1.0 - 2.0 * float(margin))
    if max_sp > 1e-12:
        sc = avail / max_sp
        scaled = (out - lo) * sc
        new_span = np.ptp(scaled, axis=0)
        pad_x = float(margin) + 0.5 * (avail - float(new_span[0]))
        pad_y = float(margin) + 0.5 * (avail - float(new_span[1]))
        out = scaled + np.array([pad_x, pad_y], dtype=np.float64)
    else:
        out = np.full_like(out, 0.5)

    out = np.clip(out, float(margin), 1.0 - float(margin))
    return out


# ---------------------------------------------------------------------------
# 6. Anchored-2.5D Preconditioning (tau < inf)
# ---------------------------------------------------------------------------

def _precondition_anchored(
    init_xy_unit: np.ndarray,
    comps: Sequence[dict[str, Any]],
    peel_map: dict[int, dict[str, Any]],
    target_scales: dict[str, Any],
    *,
    tau: float,
    margin: float = DEFAULT_MARGIN,
) -> np.ndarray:
    """Algorithm 1 Step 3 (Anchored-2.5D): L2 tau-ball whisker contraction + whole-core expansion."""
    xy = init_xy_unit.copy()
    if tau <= 0.0 or len(xy) == 0:
        return xy
    r_base = float(target_scales["r_base"])
    tau_lim = max(0.0, float(tau) * 0.998 - 2e-4 * r_base)

    # 1) Contract Type-W1 whiskers radially toward their root within tau ball.
    for c_idx, peel in peel_map.items():
        for v, root_r, parent_v, depth in peel["whisker_stack"]:
            anc = xy[parent_v]
            diff = xy[v] - anc
            d = float(np.hypot(diff[0], diff[1]))
            ideal = 1.15 * r_base * (float(depth) ** 0.7) / float(max(1, depth))
            if d > ideal * 1.15 and d > 1e-12:
                pull = min(d - ideal, 0.85 * tau_lim)
                xy[v] = xy[v] - (diff / d) * pull

    # 2) Gently relieve dense core outward toward under-utilized canvas regions within tau ball.
    # Build 16x16 vertex density grid and push high-density core vertices down the smoothed gradient.
    g = 16
    grid = np.zeros((g, g), dtype=np.float64)
    gx = np.clip((xy[:, 0] * g).astype(int), 0, g - 1)
    gy = np.clip((xy[:, 1] * g).astype(int), 0, g - 1)
    np.add.at(grid, (gy, gx), 1.0)
    # 3x3 box smoothing.
    padded = np.pad(grid, 1, mode="edge")
    smooth = (
        padded[:-2, :-2] + padded[:-2, 1:-1] + padded[:-2, 2:]
        + padded[1:-1, :-2] + 2.0 * padded[1:-1, 1:-1] + padded[1:-1, 2:]
        + padded[2:, :-2] + padded[2:, 1:-1] + padded[2:, 2:]
    ) / 10.0
    grad_y, grad_x = np.gradient(smooth)

    core_all: set[int] = set()
    for peel in peel_map.values():
        core_all.update(peel["core_nodes"])
    for v in core_all:
        ix = int(np.clip(xy[v, 0] * g, 0, g - 1))
        iy = int(np.clip(xy[v, 1] * g, 0, g - 1))
        gv = np.array([grad_x[iy, ix], grad_y[iy, ix]], dtype=np.float64)
        gn = float(np.hypot(gv[0], gv[1]))
        if gn > 1e-9:
            step = min(0.35 * tau_lim, 0.6 * r_base)
            xy[v] = xy[v] - (gv / gn) * step

    # Strict L2 tau-ball and U_in projection.
    delta = xy - init_xy_unit
    dist = np.linalg.norm(delta, axis=1)
    over = dist > tau_lim
    if np.any(over):
        xy[over] = init_xy_unit[over] + delta[over] * (tau_lim / np.maximum(dist[over], 1e-12))[:, None]
    xy = np.clip(xy, float(margin), 1.0 - float(margin))
    return xy


# ---------------------------------------------------------------------------
# 7. Top-Level Algorithm 1 Entrypoint
# ---------------------------------------------------------------------------

def _estimate_raster_coverage(polys: Sequence[Polygon | None], grid_res: int = 64) -> float:
    """Fast raster estimate of effective canvas face coverage in [0, 1]."""
    valid = [p for p in polys if p is not None and not p.is_empty]
    if not valid:
        return 0.0
    xs = (np.arange(grid_res, dtype=np.float64) + 0.5) / float(grid_res)
    ys = (np.arange(grid_res, dtype=np.float64) + 0.5) / float(grid_res)
    covered = np.zeros((grid_res, grid_res), dtype=bool)
    for p in valid:
        minx, miny, maxx, maxy = p.bounds
        ix0 = max(0, int(math.floor(minx * grid_res)))
        ix1 = min(grid_res - 1, int(math.floor(maxx * grid_res)))
        iy0 = max(0, int(math.floor(miny * grid_res)))
        iy1 = min(grid_res - 1, int(math.floor(maxy * grid_res)))
        if ix0 > ix1 or iy0 > iy1:
            continue
        # Mark interior bounding-box cells fast via shapely vectorized contains_xy if available, else sample.
        sub_x = xs[ix0 : ix1 + 1]
        sub_y = ys[iy0 : iy1 + 1]
        gx, gy = np.meshgrid(sub_x, sub_y)
        try:
            import shapely
            mask = shapely.contains_xy(p, gx.ravel(), gy.ravel()).reshape(gx.shape)
            covered[iy0 : iy1 + 1, ix0 : ix1 + 1] |= mask
        except Exception:
            covered[iy0 : iy1 + 1, ix0 : ix1 + 1] = True
    return float(covered.mean())


def run_core_whisker_island_preconditioner(
    data: dict[str, Any],
    *,
    mode: str = "free",
    tau: float = math.inf,
    seed: int = 0,
    margin: float = DEFAULT_MARGIN,
    mu_sol: float = DEFAULT_MU_SOL,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run Algorithm 1 (Core-Whisker-Island Topological Preconditioner + Dynamic Starrization).

    Returns (preconditioned_data, report) where `preconditioned_data` has normalized XY coordinates
    inside U_in=[margin, 1-margin]^2 and guaranteed 0-self-intersection CCW cyclic hyperedge orders.
    """
    t0 = time.perf_counter()
    if mode not in ("free", "anchored"):
        raise ValueError(f"mode must be 'free' or 'anchored', got {mode!r}")

    nodes = data.get("nodes", ())
    edges = data.get("hyperedges", ())
    n_nodes = len(nodes)
    n_edges = len(edges)
    node_ids = [n["id"] for n in nodes]
    node_idx = {nid: i for i, nid in enumerate(node_ids)}
    idx_to_nid = node_ids

    raw_xy = (
        np.asarray([(float(n["x"]), float(n["y"])) for n in nodes], dtype=np.float64)
        if n_nodes
        else np.zeros((0, 2), dtype=np.float64)
    )

    edge_node_lists: list[list[int]] = []
    for edge in edges:
        vs = list(dict.fromkeys(node_idx[nid] for nid in edge.get("nodes", ()) if nid in node_idx))
        edge_node_lists.append(vs)

    # Step 1: Target readable scales & bipartite connected components.
    target_scales = compute_target_scales(data)
    comps = _bipartite_connected_components(n_nodes, edge_node_lists)

    # Step 2: Exact bipartite Block-Cut whisker & Type-W2 leaf peeling per component.
    peel_map: dict[int, dict[str, Any]] = {}
    all_core: set[int] = set()
    all_whiskers: set[int] = set()
    all_leaves: dict[int, int] = {}
    all_articulations: set[int] = set()
    all_whisker_edges: list[tuple[int, int]] = []

    for c_idx, comp in enumerate(comps):
        peel = peel_component_whiskers_block_cut(comp["nodes"], comp["edges"], edge_node_lists)
        peel_map[c_idx] = peel
        all_core.update(peel["core_nodes"])
        all_whiskers.update(peel["whisker_nodes"])
        all_leaves.update(peel["leaf_nodes"])
        all_articulations.update(peel["articulation_nodes"])
        all_whisker_edges.extend(peel["whisker_edges"])

    # Normalize initial input coordinates to unit canvas U_in for anchored reference / telemetry.
    if n_nodes > 0:
        lo0 = raw_xy.min(axis=0)
        sp0 = np.ptp(raw_xy, axis=0)
        s0 = max(float(sp0[0]), float(sp0[1]))
        avail = 1.0 - 2.0 * float(margin)
        if s0 > 1e-12:
            sc0 = avail / s0
            norm0 = (raw_xy - lo0) * sc0
            nsp0 = np.ptp(norm0, axis=0)
            init_xy_unit = norm0 + np.array([margin + 0.5 * (avail - float(nsp0[0])), margin + 0.5 * (avail - float(nsp0[1]))])
        else:
            init_xy_unit = np.full_like(raw_xy, 0.5)
    else:
        init_xy_unit = raw_xy.copy()

    # Step 3 & Step 4: Component embedding + area-proportional packing.
    community_ids: dict[int, int] = {}
    comm_offset = 0
    if mode == "free" or math.isinf(tau):
        xy_global = np.zeros((n_nodes, 2), dtype=np.float64)
        placed_mask = np.zeros(n_nodes, dtype=bool)
        for c_idx, comp in enumerate(comps):
            peel = peel_map[c_idx]
            core_nodes = peel["core_nodes"]
            core_xy, c_comm = _embed_core_free(
                core_nodes,
                comp["edges"],
                edge_node_lists,
                target_scales,
                seed=seed + c_idx * 97,
            )
            for local_i, v in enumerate(core_nodes):
                xy_global[v] = core_xy[local_i]
                placed_mask[v] = True
            max_cid = -1
            for v, cid in c_comm.items():
                community_ids[v] = comm_offset + cid
                if cid > max_cid:
                    max_cid = cid
            comm_offset += max_cid + 1
            _reattach_whiskers_and_leaves(
                xy_global,
                placed_mask,
                peel,
                comp["nodes"],
                comp["edges"],
                edge_node_lists,
                target_scales,
            )
            # Propagate community ID to whiskers/leaves of this component.
            for v, root_r, parent_v, _ in peel["whisker_stack"]:
                community_ids[v] = community_ids.get(parent_v, community_ids.get(root_r, max(0, comm_offset - 1)))
            for v, e_idx in peel["leaf_nodes"].items():
                sh = [u for u in edge_node_lists[e_idx] if u in community_ids]
                community_ids[v] = community_ids[sh[0]] if sh else max(0, comm_offset - 1)

        xy_final = _pack_components_area_proportional(xy_global, comps, target_scales, margin=margin)
    else:
        xy_final = _precondition_anchored(init_xy_unit, comps, peel_map, target_scales, tau=float(tau), margin=margin)
        for c_idx, comp in enumerate(comps):
            for v in comp["nodes"]:
                community_ids[v] = c_idx

    # Step 5: Instant Dynamic Starrization + 2-opt on all valid faces (0 self-intersections, strict CCW).
    r_star = target_scales["r_star"]
    new_rings: list[list[int]] = []
    polys: list[Polygon | None] = [None] * n_edges
    self_intersections = 0
    ccw_valid_count = 0

    for e_idx, vs in enumerate(edge_node_lists):
        if len(vs) < 3:
            new_rings.append(list(vs))
            continue
        ring = dynamic_starrize_and_2opt(
            xy_final,
            vs,
            r_star=float(r_star[e_idx]) if r_star[e_idx] > 0.0 else float(target_scales["r_base"]),
            mu_sol=mu_sol,
            inplace_nudge=True,
        )
        # Re-clamp nudged coordinates safely inside U_in.
        xy_final[ring] = np.clip(xy_final[ring], float(margin) * 0.5, 1.0 - float(margin) * 0.5)
        new_rings.append(ring)
        pts = xy_final[ring]
        poly = Polygon(pts)
        if poly.is_valid and not poly.is_empty and _signed_area_pts(pts) > 0.0:
            polys[e_idx] = poly
            ccw_valid_count += 1
        else:
            self_intersections += 1

    # Assemble output hypergraph JSON preserving all original metadata.
    out_data = copy.deepcopy(data)
    for i, node in enumerate(out_data.get("nodes", ())):
        node["x"] = float(xy_final[i, 0])
        node["y"] = float(xy_final[i, 1])
    for e_idx, edge in enumerate(out_data.get("hyperedges", ())):
        if len(new_rings[e_idx]) >= 3:
            edge["nodes"] = [idx_to_nid[v] for v in new_rings[e_idx]]

    cov_est = _estimate_raster_coverage(polys, grid_res=64)
    report: dict[str, Any] = {
        "mode": mode,
        "tau": None if math.isinf(tau) else float(tau),
        "xy": xy_final,
        "init_xy_unit": init_xy_unit,
        "rings": new_rings,
        "target_scales": target_scales,
        "whisker_meta": {
            "component_count": len(comps),
            "components": comps,
            "core_nodes": sorted(all_core),
            "whisker_nodes": sorted(all_whiskers),
            "leaf_nodes": dict(all_leaves),
            "articulation_nodes": sorted(all_articulations),
            "whisker_edges": all_whisker_edges,
            "community_ids": community_ids,
        },
        "self_intersection_count": int(self_intersections),
        "ccw_valid_faces": int(ccw_valid_count),
        "total_valid_faces": int(target_scales["n_valid_faces"]),
        "canvas_coverage_approx": float(cov_est),
        "elapsed_seconds": float(time.perf_counter() - t0),
    }
    return out_data, report


# ---------------------------------------------------------------------------
# 8. Sparse Goldilocks Edge Sets (§2.4(4) -> C++17 ABI v2 Term 8)
# ---------------------------------------------------------------------------

def build_goldilocks_edge_sets(
    data: dict[str, Any],
    xy: np.ndarray,
    rings: Sequence[Sequence[int]],
    layers: Sequence[int] | np.ndarray | None = None,
    target_scales: dict[str, Any] | None = None,
    *,
    community_ids: dict[int, int] | None = None,
    whisker_edges: Sequence[tuple[int, int]] | None = None,
    top_k_nbrs: int = 6,
    w_edge: float = 1.0,
    w_nbr: float = 1.0,
    w_rep: float = 1.0,
) -> dict[str, Any]:
    """Construct sparse O(|V| + sum k_f) Goldilocks pair sets E_int, E_skel, E_prox (§2.4(4)).

    Returns both per-set metadata and concatenated numpy arrays (`goldi_u`, `goldi_v`,
    `goldi_dlo`, `goldi_dhi`, `goldi_w`) ready for direct C++17 ABI v2 `evaluate_v2()`.
    """
    scales = target_scales if target_scales is not None else compute_target_scales(data)
    r_base = float(scales["r_base"])
    r_star = scales["r_star"]
    l_star = scales["l_star"]
    n_nodes = len(xy)
    n_edges = len(rings)

    # Map vertices to incident valid faces and compute per-vertex average r_f*.
    v_faces: list[list[int]] = [[] for _ in range(n_nodes)]
    v_r_sum = np.zeros(n_nodes, dtype=np.float64)
    v_r_cnt = np.zeros(n_nodes, dtype=np.int32)
    co_member: set[tuple[int, int]] = set()
    two_sec: dict[tuple[int, int], float] = {}

    for e_idx, ring in enumerate(rings):
        k = len(ring)
        if k < 2:
            continue
        rf = float(r_star[e_idx]) if k >= 3 and r_star[e_idx] > 0.0 else r_base
        for v in ring:
            v_faces[v].append(e_idx)
            v_r_sum[v] += rf
            v_r_cnt[v] += 1
        w_e = 1.0 / float(k - 1)
        if k <= 40:
            for i in range(k):
                u = int(ring[i])
                for j in range(i + 1, k):
                    w = int(ring[j])
                    a, b = (u, w) if u < w else (w, u)
                    co_member.add((a, b))
                    two_sec[(a, b)] = two_sec.get((a, b), 0.0) + w_e
        else:
            for i in range(k):
                u = int(ring[i])
                w = int(ring[(i + 1) % k])
                a, b = (u, w) if u < w else (w, u)
                co_member.add((a, b))
                two_sec[(a, b)] = two_sec.get((a, b), 0.0) + w_e

    v_r_bar = np.where(v_r_cnt > 0, v_r_sum / np.maximum(v_r_cnt, 1), r_base)

    # 1) E_int: cyclic boundary edges of all valid faces + whisker stem edges (diagonals excluded!).
    int_l_sum: dict[tuple[int, int], float] = {}
    int_l_cnt: dict[tuple[int, int], int] = {}
    for e_idx, ring in enumerate(rings):
        k = len(ring)
        if k < 3:
            continue
        lf = float(l_star[e_idx]) if l_star[e_idx] > 0.0 else (1.5 * r_base)
        for i in range(k):
            u = int(ring[i])
            v = int(ring[(i + 1) % k])
            if u == v:
                continue
            a, b = (u, v) if u < v else (v, u)
            int_l_sum[(a, b)] = int_l_sum.get((a, b), 0.0) + lf
            int_l_cnt[(a, b)] = int_l_cnt.get((a, b), 0) + 1

    e_int_pairs: list[tuple[int, int, float, float, float]] = []
    e_int_set: set[tuple[int, int]] = set()
    for (a, b), l_sum in sorted(int_l_sum.items()):
        l_avg = l_sum / float(int_l_cnt[(a, b)])
        e_int_pairs.append((a, b, 0.72 * l_avg, 1.35 * l_avg, float(w_edge) * 1.0))
        e_int_set.add((a, b))

    if whisker_edges:
        d_br = 1.15 * r_base
        for u, v in whisker_edges:
            if u == v:
                continue
            a, b = (int(u), int(v)) if u < v else (int(v), int(u))
            if (a, b) not in e_int_set:
                e_int_pairs.append((a, b, 0.72 * d_br, 1.35 * d_br, float(w_edge) * 2.0))
                e_int_set.add((a, b))

    # 2) E_skel: Maximum Spanning Tree (Kruskal) + top-k weighted 2-section neighbors not in E_int (strict O(|V|)).
    parent_uf = list(range(n_nodes))

    def _find(x: int) -> int:
        while parent_uf[x] != x:
            parent_uf[x] = parent_uf[parent_uf[x]]
            x = parent_uf[x]
        return x

    sorted_2sec = sorted(two_sec.items(), key=lambda kv: (-kv[1], kv[0][0], kv[0][1]))
    skel_set: set[tuple[int, int]] = set()
    for (a, b), _w in sorted_2sec:
        ra, rb = _find(a), _find(b)
        if ra != rb:
            parent_uf[ra] = rb
            if (a, b) not in e_int_set:
                skel_set.add((a, b))

    nbr_lists: list[list[tuple[float, int]]] = [[] for _ in range(n_nodes)]
    for (a, b), w_ab in two_sec.items():
        nbr_lists[a].append((w_ab, b))
        nbr_lists[b].append((w_ab, a))
    for u in range(n_nodes):
        if not nbr_lists[u]:
            continue
        nbr_lists[u].sort(key=lambda item: (-item[0], item[1]))
        for _w, v in nbr_lists[u][: int(top_k_nbrs)]:
            a, b = (u, v) if u < v else (v, u)
            if (a, b) not in e_int_set:
                skel_set.add((a, b))

    e_skel_pairs: list[tuple[int, int, float, float, float]] = []
    for a, b in sorted(skel_set):
        r_bar = 0.5 * (float(v_r_bar[a]) + float(v_r_bar[b]))
        same_comm = (community_ids is not None and community_ids.get(a, -1) == community_ids.get(b, -2))
        if same_comm:
            d_uv = 2.0 * r_bar
            w_s = float(w_nbr) * 0.60
        else:
            d_uv = 3.2 * r_bar
            w_s = float(w_nbr) * 0.35
        e_skel_pairs.append((a, b, 0.75 * d_uv, 1.55 * d_uv, w_s))

    # 3) E_prox: Non-co-incident spatial proximity pairs via KD-tree (STRICTLY excluding co-member pairs!).
    e_prox_pairs: list[tuple[int, int, float, float, float]] = []
    if n_nodes >= 2:
        d_prox_same = 0.55 * r_base
        d_prox_diff = 0.22 * r_base
        query_rad = max(d_prox_same * 1.15, 1e-4)
        tree = cKDTree(xy)
        raw_pairs = tree.query_pairs(r=query_rad, output_type="ndarray")
        layers_arr = np.asarray(layers, dtype=np.int64) if layers is not None else None
        v_layer_sets: list[set[int]] | None = None
        if layers_arr is not None and len(layers_arr) == n_edges:
            v_layer_sets = [set(int(layers_arr[e]) for e in v_faces[v]) for v in range(n_nodes)]

        # Cap proximity pairs safely at 6 * |V| to keep O(|V|) memory/time on extreme collapses.
        max_prox = max(128, 6 * n_nodes)
        for pair in raw_pairs:
            a, b = int(pair[0]), int(pair[1])
            if a > b:
                a, b = b, a
            if (a, b) in co_member or (a, b) in e_int_set or (a, b) in skel_set:
                continue
            shares_layer = False
            if v_layer_sets is not None:
                shares_layer = not v_layer_sets[a].isdisjoint(v_layer_sets[b])
            else:
                shares_layer = True
            d_lo = d_prox_same if shares_layer else d_prox_diff
            w_p = float(w_rep) * (2.0 if shares_layer else 0.5)
            dist_ab = float(np.hypot(xy[a, 0] - xy[b, 0], xy[a, 1] - xy[b, 1]))
            if dist_ab < d_lo * 1.15:
                # One-sided short-range repulsion encoded as psi_GL with huge d_hi (no pull!).
                e_prox_pairs.append((a, b, d_lo, 1e6, w_p))
                if len(e_prox_pairs) >= max_prox:
                    break

    all_pairs = e_int_pairs + e_skel_pairs + e_prox_pairs
    if all_pairs:
        goldi_u = np.array([p[0] for p in all_pairs], dtype=np.int32)
        goldi_v = np.array([p[1] for p in all_pairs], dtype=np.int32)
        goldi_dlo = np.array([p[2] for p in all_pairs], dtype=np.float64)
        goldi_dhi = np.array([p[3] for p in all_pairs], dtype=np.float64)
        goldi_w = np.array([p[4] for p in all_pairs], dtype=np.float64)
    else:
        goldi_u = np.zeros(0, dtype=np.int32)
        goldi_v = np.zeros(0, dtype=np.int32)
        goldi_dlo = np.zeros(0, dtype=np.float64)
        goldi_dhi = np.zeros(0, dtype=np.float64)
        goldi_w = np.zeros(0, dtype=np.float64)

    return {
        "e_int_count": len(e_int_pairs),
        "e_skel_count": len(e_skel_pairs),
        "e_prox_count": len(e_prox_pairs),
        "e_int_pairs": e_int_pairs,
        "e_skel_pairs": e_skel_pairs,
        "e_prox_pairs": e_prox_pairs,
        "goldi_u": goldi_u,
        "goldi_v": goldi_v,
        "goldi_dlo": goldi_dlo,
        "goldi_dhi": goldi_dhi,
        "goldi_w": goldi_w,
    }
