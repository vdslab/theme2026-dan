#!/usr/bin/env python3
"""Z-Aware Shared-Vertex Hinge Unfolder (Algorithm 2 / Heuristic H2).

Implements research_plan_revision.md (Rev. 4, 2026-12-18, §3.3 Algorithm 2):
  Exploits the 2.5D-native degree of freedom that hyperedges on DISTINCT layers
  may legally cross/pass through one another in XY without collision, while strictly
  preserving lossless single-point shared-vertex identity (kappa = 0) and 0 same-layer
  overlaps:
    - Per-layer spatial index (`LayerSpatialIndex`) with transactional delta buffers
      (`pending_added`, `pending_removed`) guaranteeing zero intra-transaction collisions.
    - Layer-conditioned 3-tier vertex anchor classification:
        * Type 0 (F_f): strictly private free vertices (deg_H == 1).
        * Type 1 (M_f(k_tgt)): low-degree shared vertices (2 <= deg_H <= d_move) whose
          other incident faces ALL reside on layers != k_tgt (enables coupled core moves!).
        * Type 2 (A_f(k_tgt)): same-layer fixed anchors & high-degree hub pivots.
    - Move H2-A: Hub-centered Z-stratified angular fan packing (LPT toward K_ang(v),
      direct wedge-fitted regular polygon placement for Type-0 petal faces, and soft
      target wedge map F_fan for Phase 3 E_fan).
    - Move H2-B: Cross-layer pass-through re-homing (`try_rehome_face`, Cases 0-4):
        * Case 0: isolated free face placement into empty layer cells.
        * Case 1: 24-direction single-pivot cross-layer pass-through rotation & target
          regular polygon template (unfolds needles & restores readable radius).
        * Case 2: shared-chord dihedral reflection (5 height ratios x 3 tangential shifts).
        * Case 3: articulated petal subtree co-pivot (|G_sub| <= 6).
        * Case 4: high-density core Type-1 coupled local L-BFGS slide (|F_f| == 0).
    - Move H2-C: Transactional sparsest-layer peel-and-reflow with Kempe-chain swaps
      and O(1) rollback, strictly non-increasing K and 0 same-layer overlap violations.
"""

from __future__ import annotations

from collections import deque
import copy
import math
import time
from typing import Any, Sequence

import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from shapely import STRtree
from shapely.geometry import Polygon

from experiments.topology_preconditioner import (
    DEFAULT_MARGIN,
    DEFAULT_MU_SOL,
    _signed_area_pts,
    compute_target_scales,
    dynamic_starrize_and_2opt,
    is_simple_ccw_ring,
)


OVERLAP_AREA_EPS = 1e-9
DEFAULT_RHO_MIN = 0.45
DEFAULT_ETA_MAX = 4.0
DEFAULT_D_MOVE = 4
DEFAULT_RHO_THETA = 0.70


# ---------------------------------------------------------------------------
# 1. Per-layer spatial index & transactional zero-overlap verification
# ---------------------------------------------------------------------------

class LayerSpatialIndex:
    """Per-layer STRtree spatial index supporting transactional pending_added/removed buffers."""

    def __init__(
        self,
        polys: Sequence[Polygon | None],
        layers: np.ndarray,
        n_layers: int,
    ) -> None:
        self.polys: list[Polygon | None] = list(polys)
        self.layers = np.asarray(layers, dtype=np.int64).copy()
        self.n_layers = int(n_layers)
        self.layer_faces: list[set[int]] = [set() for _ in range(self.n_layers)]
        for f, poly in enumerate(self.polys):
            if poly is not None and 0 <= int(self.layers[f]) < self.n_layers:
                self.layer_faces[int(self.layers[f])].add(f)
        self._trees: list[STRtree | None] = [None] * self.n_layers
        self._tree_fids: list[list[int]] = [[] for _ in range(self.n_layers)]
        self._dirty: list[bool] = [True] * self.n_layers

    def _ensure_tree(self, k: int) -> tuple[STRtree | None, list[int]]:
        if not self._dirty[k]:
            return self._trees[k], self._tree_fids[k]
        fids = sorted(self.layer_faces[k])
        geoms = [self.polys[f] for f in fids if self.polys[f] is not None]
        fids_valid = [f for f in fids if self.polys[f] is not None]
        self._tree_fids[k] = fids_valid
        self._trees[k] = STRtree(geoms) if geoms else None
        self._dirty[k] = False
        return self._trees[k], fids_valid

    def update_face(self, f: int, new_poly: Polygon, new_layer: int) -> None:
        old_layer = int(self.layers[f])
        if 0 <= old_layer < self.n_layers and f in self.layer_faces[old_layer]:
            self.layer_faces[old_layer].remove(f)
            self._dirty[old_layer] = True
        self.polys[f] = new_poly
        self.layers[f] = int(new_layer)
        if 0 <= new_layer < self.n_layers:
            self.layer_faces[new_layer].add(f)
            self._dirty[new_layer] = True

    def rebuild_all(self, polys: Sequence[Polygon | None], layers: np.ndarray, n_layers: int) -> None:
        self.polys = list(polys)
        self.layers = np.asarray(layers, dtype=np.int64).copy()
        self.n_layers = int(n_layers)
        self.layer_faces = [set() for _ in range(self.n_layers)]
        for f, poly in enumerate(self.polys):
            if poly is not None and 0 <= int(self.layers[f]) < self.n_layers:
                self.layer_faces[int(self.layers[f])].add(f)
        self._trees = [None] * self.n_layers
        self._tree_fids = [[] for _ in range(self.n_layers)]
        self._dirty = [True] * self.n_layers

    def has_overlap_on_layer(
        self,
        cand_poly: Polygon,
        exclude_face: int,
        k_tgt: int,
        pending_added: dict[int, dict[int, Polygon]] | None = None,
        pending_removed: dict[int, set[int]] | None = None,
        *,
        extra_exclude: set[int] | None = None,
    ) -> bool:
        """Exact area > OVERLAP_AREA_EPS check against ActiveLayer(k_tgt) = (T_k U pending_added) \\ pending_removed."""
        if not (0 <= k_tgt < self.n_layers):
            return True
        removed_k = pending_removed.get(k_tgt, set()) if pending_removed else set()
        added_k = pending_added.get(k_tgt, {}) if pending_added else {}
        c_bounds = cand_poly.bounds

        # 1) Check committed layer geometries (excluding pending_removed and overwritten pending_added).
        tree, fids = self._ensure_tree(k_tgt)
        if tree is not None:
            hits = tree.query(cand_poly, predicate="intersects")
            for pos in hits.tolist():
                other_f = fids[pos]
                if other_f == exclude_face:
                    continue
                if extra_exclude is not None and other_f in extra_exclude:
                    continue
                if other_f in removed_k or other_f in added_k:
                    continue
                other_p = self.polys[other_f]
                if other_p is None:
                    continue
                try:
                    inter = cand_poly.intersection(other_p)
                    if float(inter.area) > OVERLAP_AREA_EPS:
                        return True
                except Exception:
                    return True

        # 2) Check transactional pending_added geometries on k_tgt (strictly prevents intra-pass collisions!).
        for other_f, other_p in added_k.items():
            if other_f == exclude_face:
                continue
            if extra_exclude is not None and other_f in extra_exclude:
                continue
            ob = other_p.bounds
            if (
                c_bounds[2] < ob[0]
                or ob[2] < c_bounds[0]
                or c_bounds[3] < ob[1]
                or ob[3] < c_bounds[1]
            ):
                continue
            try:
                inter = cand_poly.intersection(other_p)
                if float(inter.area) > OVERLAP_AREA_EPS:
                    return True
            except Exception:
                return True

        return False

    def min_clearance_on_layer(
        self,
        cand_poly: Polygon,
        exclude_face: int,
        k_tgt: int,
        pending_added: dict[int, dict[int, Polygon]] | None = None,
        pending_removed: dict[int, set[int]] | None = None,
        *,
        nonsharing_only_exclude: set[int] | None = None,
    ) -> float:
        """Compute minimum Euclidean distance from cand_poly to other polygons on ActiveLayer(k_tgt)."""
        if not (0 <= k_tgt < self.n_layers):
            return 0.0
        removed_k = pending_removed.get(k_tgt, set()) if pending_removed else set()
        added_k = pending_added.get(k_tgt, {}) if pending_added else {}
        min_d = 1.0
        found_any = False

        for other_f in self.layer_faces[k_tgt]:
            if other_f == exclude_face or other_f in removed_k or other_f in added_k:
                continue
            if nonsharing_only_exclude is not None and other_f in nonsharing_only_exclude:
                continue
            other_p = self.polys[other_f]
            if other_p is None:
                continue
            d = float(cand_poly.distance(other_p))
            if d < min_d:
                min_d = d
            found_any = True

        for other_f, other_p in added_k.items():
            if other_f == exclude_face:
                continue
            if nonsharing_only_exclude is not None and other_f in nonsharing_only_exclude:
                continue
            d = float(cand_poly.distance(other_p))
            if d < min_d:
                min_d = d
            found_any = True

        return min_d if found_any else 0.25


# ---------------------------------------------------------------------------
# 2. Layer-conditioned 3-tier anchor classification & geometric helpers
# ---------------------------------------------------------------------------

def classify_face_anchors(
    f: int,
    k_tgt: int,
    face_nodes: Sequence[Sequence[int]],
    node_to_faces: Sequence[Sequence[int]],
    layers: np.ndarray,
    *,
    d_move: int = DEFAULT_D_MOVE,
) -> tuple[list[int], list[int], list[int]]:
    """Classify vertices V_f into (Type-0 free F_f, Type-1 cross-layer coupled M_f, Type-2 fixed A_f)."""
    f_free: list[int] = []
    m_coupled: list[int] = []
    a_fixed: list[int] = []

    for u in face_nodes[f]:
        inc = node_to_faces[u]
        deg = len(inc)
        if deg <= 1:
            f_free.append(u)
        elif deg <= int(d_move) and all(int(layers[g]) != int(k_tgt) for g in inc if g != f):
            m_coupled.append(u)
        else:
            a_fixed.append(u)

    return f_free, m_coupled, a_fixed


def _build_wedge_regular_polygon(
    anchor_pt: np.ndarray,
    k: int,
    bisector_angle: float,
    area_target: float,
    *,
    max_wedge_angle: float | None = None,
) -> np.ndarray:
    """Construct a CCW regular (or wedge-fitted) k-gon pinned at anchor_pt (corner 0) along bisector_angle.

    Corner 0 sits at `anchor_pt`, the interior bisector points along `bisector_angle`, and the
    remaining k-1 vertices lie on a circle of circumradius R (optionally narrowed to fit inside
    `max_wedge_angle` around `anchor_pt`).
    """
    sin_2pi_k = math.sin(2.0 * math.pi / float(k))
    reg_r = math.sqrt((2.0 * max(area_target, 1e-12)) / max(float(k) * sin_2pi_k, 1e-12))
    reg_int_angle = (1.0 - 2.0 / float(k)) * math.pi

    if max_wedge_angle is None or max_wedge_angle >= reg_int_angle - 1e-6:
        # Exact regular k-gon with vertex 0 at anchor_pt and center along bisector_angle.
        ctr = anchor_pt + reg_r * np.array([math.cos(bisector_angle), math.sin(bisector_angle)], dtype=np.float64)
        start_ang = bisector_angle + math.pi  # angle from center to anchor_pt
        pts = np.empty((k, 2), dtype=np.float64)
        pts[0] = anchor_pt
        for i in range(1, k):
            ang = start_ang + (2.0 * math.pi * float(i)) / float(k)
            pts[i, 0] = ctr[0] + reg_r * math.cos(ang)
            pts[i, 1] = ctr[1] + reg_r * math.sin(ang)
        return pts

    # Wedge-fitted convex fan k-gon strictly contained inside [bisector - half_w, bisector + half_w].
    half_w = 0.5 * max(0.18, min(max_wedge_angle, reg_int_angle))
    # Place k-1 outer vertices along an arc of radius L centered at anchor_pt (with gentle bulge).
    # Area of a fan of (k-1) sectors with chord angle delta = 2*half_w/(k-2) is approx 0.5 * L^2 * (k-2) * sin(delta)
    # when k >= 4, or 0.5 * L^2 * sin(2*half_w) when k == 3.
    if k == 3:
        sin_w = max(math.sin(2.0 * half_w), 0.15)
        len_l = math.sqrt((2.0 * max(area_target, 1e-12)) / sin_w)
        pts = np.empty((3, 2), dtype=np.float64)
        pts[0] = anchor_pt
        a1 = bisector_angle - half_w
        a2 = bisector_angle + half_w
        pts[1] = anchor_pt + len_l * np.array([math.cos(a1), math.sin(a1)])
        pts[2] = anchor_pt + len_l * np.array([math.cos(a2), math.sin(a2)])
        return pts

    n_arcs = k - 2
    delta = (2.0 * half_w) / float(n_arcs)
    sin_d = max(math.sin(delta), 0.05)
    # Approximate radial profile: outer arc with slight elliptical boost at middle for convexity.
    base_area_unit = 0.5 * float(n_arcs) * sin_d
    len_l = math.sqrt(max(area_target, 1e-12) / max(base_area_unit, 1e-6))
    pts = np.empty((k, 2), dtype=np.float64)
    pts[0] = anchor_pt
    for i in range(k - 1):
        frac = float(i) / float(k - 2)
        ang = (bisector_angle - half_w) + frac * (2.0 * half_w)
        # Mild convex arch so vertices form a strictly convex fan.
        bulge = 1.0 + 0.12 * math.sin(math.pi * frac)
        pts[i + 1, 0] = anchor_pt[0] + (len_l * bulge) * math.cos(ang)
        pts[i + 1, 1] = anchor_pt[1] + (len_l * bulge) * math.sin(ang)
    return pts


def _build_centered_regular_polygon(center: np.ndarray, k: int, cap_r: float, angle0: float = 0.0) -> np.ndarray:
    pts = np.empty((k, 2), dtype=np.float64)
    for i in range(k):
        ang = angle0 + (2.0 * math.pi * float(i)) / float(k)
        pts[i, 0] = center[0] + cap_r * math.cos(ang)
        pts[i, 1] = center[1] + cap_r * math.sin(ang)
    return pts


def _face_reg_deviation(pts: np.ndarray) -> float:
    """Isoperimetric deviation from regular k-gon (>= 0; 0 for exact regular k-gon)."""
    k = len(pts)
    if k < 3:
        return 0.0
    area = _signed_area_pts(pts)
    if area <= 1e-13:
        return 100.0
    diff = np.roll(pts, -1, axis=0) - pts
    perim = float(np.hypot(diff[:, 0], diff[:, 1]).sum())
    denom = 4.0 * float(k) * math.tan(math.pi / float(k)) * area
    iso = (perim * perim / denom) if denom > 1e-15 else 100.0
    return max(0.0, iso - 1.0)


def _approx_adjacent_layer_crossings(
    cand_poly: Polygon,
    k_tgt: int,
    spatial_idx: LayerSpatialIndex,
    pending_added: dict[int, dict[int, Polygon]] | None,
    pending_removed: dict[int, set[int]] | None,
) -> float:
    """Fast proxy for adjacent-layer contour clutter (k_tgt +- 1 boundary intersections)."""
    count = 0.0
    cand_b = cand_poly.bounds
    for adj_k in (k_tgt - 1, k_tgt + 1):
        if not (0 <= adj_k < spatial_idx.n_layers):
            continue
        rem = pending_removed.get(adj_k, set()) if pending_removed else set()
        add = pending_added.get(adj_k, {}) if pending_added else {}
        tree, fids = spatial_idx._ensure_tree(adj_k)
        if tree is not None:
            hits = tree.query(cand_poly, predicate="intersects")
            for pos in hits.tolist():
                fid = fids[pos]
                if fid in rem or fid in add:
                    continue
                count += 1.0
        for _fid, op in add.items():
            ob = op.bounds
            if not (cand_b[2] < ob[0] or ob[2] < cand_b[0] or cand_b[3] < ob[1] or ob[3] < cand_b[1]):
                count += 1.0
    return count


# ---------------------------------------------------------------------------
# 3. Candidate geometry & multi-layer validation (Invariant 2 + 0 overlap)
# ---------------------------------------------------------------------------

def _validate_candidate_move(
    f_main: int,
    k_tgt: int,
    moved_map: dict[int, np.ndarray],
    xy_cur: np.ndarray,
    rings_cur: Sequence[Sequence[int]],
    layers_cur: np.ndarray,
    node_to_faces: Sequence[Sequence[int]],
    spatial_idx: LayerSpatialIndex,
    target_scales: dict[str, Any],
    *,
    mode: str,
    tau: float,
    ref_xy: np.ndarray | None,
    ref_areas: np.ndarray | None,
    margin: float,
    pending_added: dict[int, dict[int, Polygon]] | None = None,
    pending_removed: dict[int, set[int]] | None = None,
    extra_faces: set[int] | None = None,
) -> tuple[bool, dict[int, list[int]], dict[int, Polygon]]:
    """Verify U_in containment, tau ball, min vertex distance, Invariant 2, and exact 0 overlap on ALL affected layers."""
    r_base = float(target_scales["r_base"])
    r_star = target_scales["r_star"]
    a_star = target_scales["a_star"]
    lo_b = float(margin)
    hi_b = 1.0 - float(margin)
    d_v_min = 0.12 * r_base if mode == "free" else min(0.12 * r_base, 0.002)

    # 1) Bounds & Anchored tau-ball check.
    moved_ids = sorted(moved_map.keys())
    if not moved_ids:
        return False, {}, {}

    for v in moved_ids:
        pt = moved_map[v]
        if not np.all(np.isfinite(pt)):
            return False, {}, {}
        if pt[0] < lo_b - 1e-12 or pt[0] > hi_b + 1e-12 or pt[1] < lo_b - 1e-12 or pt[1] > hi_b + 1e-12:
            return False, {}, {}
        if mode == "anchored" and ref_xy is not None and math.isfinite(tau):
            if float(np.hypot(pt[0] - ref_xy[v, 0], pt[1] - ref_xy[v, 1])) > float(tau) + 1e-9:
                return False, {}, {}

    # 2) Pairwise & global minimum vertex distance check for moved vertices.
    n_nodes = len(xy_cur)
    xy_trial = xy_cur.copy()
    for v, pt in moved_map.items():
        xy_trial[v] = pt

    d_v_min_sq = (d_v_min * 0.999) ** 2
    for v in moved_ids:
        diff = xy_trial - xy_trial[v]
        d2 = diff[:, 0] * diff[:, 0] + diff[:, 1] * diff[:, 1]
        d2[v] = 1e9
        if float(d2.min()) < d_v_min_sq:
            return False, {}, {}

    # 3) Gather all affected faces G_aff = {f_main} U union_{v in moved} E(v) U extra_faces.
    g_aff: set[int] = {f_main}
    for v in moved_ids:
        for g in node_to_faces[v]:
            g_aff.add(g)
    if extra_faces:
        g_aff.update(extra_faces)

    # 4) Dynamic Starrization + simplicity + Invariant 2 area/radius bounds for every g in G_aff.
    new_rings_aff: dict[int, list[int]] = {}
    new_polys_aff: dict[int, Polygon] = {}
    for g in sorted(g_aff):
        ring_old = rings_cur[g]
        if len(ring_old) < 3:
            continue
        r_g_star = float(r_star[g]) if r_star[g] > 0.0 else r_base
        a_g_star = float(a_star[g]) if a_star[g] > 0.0 else (math.pi * r_base * r_base)
        ring_new = dynamic_starrize_and_2opt(
            xy_trial,
            ring_old,
            r_star=r_g_star,
            mu_sol=DEFAULT_MU_SOL,
            inplace_nudge=False,
        )
        pts_g = xy_trial[ring_new]
        if not is_simple_ccw_ring(pts_g):
            return False, {}, {}
        poly_g = Polygon(pts_g)
        if not poly_g.is_valid or poly_g.is_empty:
            return False, {}, {}
        area_g = float(poly_g.area)
        if mode == "free":
            a_min_g = (DEFAULT_RHO_MIN * DEFAULT_RHO_MIN) * a_g_star
            a_max_g = DEFAULT_ETA_MAX * a_g_star
        else:
            a0 = float(ref_areas[g]) if (ref_areas is not None and ref_areas[g] > 0.0) else a_g_star
            a_min_g = min((DEFAULT_RHO_MIN * DEFAULT_RHO_MIN) * a_g_star, 0.55 * a0)
            a_max_g = max(DEFAULT_ETA_MAX * a_g_star, 2.0 * a0)
        if area_g < a_min_g * (1.0 - 1e-6) or area_g > a_max_g * (1.0 + 1e-6):
            return False, {}, {}
        new_rings_aff[g] = ring_new
        new_polys_aff[g] = poly_g

    if f_main not in new_polys_aff:
        return False, {}, {}

    # 5) Multi-layer exact 0-overlap check:
    #    - f_main against ActiveLayer(k_tgt) \ {f_main} (and co-moved faces on k_tgt if any)
    #    - each co-moved g != f_main against ActiveLayer(Z[g]) \ {g} (and other co-moved faces on Z[g])
    layer_group: dict[int, list[int]] = {}
    for g in new_polys_aff:
        lg = int(k_tgt) if g == f_main else int(layers_cur[g])
        layer_group.setdefault(lg, []).append(g)

    for lg, g_list in layer_group.items():
        g_set = set(g_list)
        # Mutual non-overlap among simultaneously moved faces on the same layer lg.
        for i in range(len(g_list)):
            ga = g_list[i]
            pa = new_polys_aff[ga]
            for j in range(i + 1, len(g_list)):
                gb = g_list[j]
                pb = new_polys_aff[gb]
                try:
                    if float(pa.intersection(pb).area) > OVERLAP_AREA_EPS:
                        return False, {}, {}
                except Exception:
                    return False, {}, {}
            if spatial_idx.has_overlap_on_layer(
                pa,
                ga,
                lg,
                pending_added=pending_added,
                pending_removed=pending_removed,
                extra_exclude=g_set,
            ):
                return False, {}, {}

    return True, new_rings_aff, new_polys_aff


# ---------------------------------------------------------------------------
# 4. Move H2-A: Hub-Centered Z-Stratified Angular Fan Packing
# ---------------------------------------------------------------------------

def _run_move_h2a_hub_fan_packing(
    xy: np.ndarray,
    rings: list[list[int]],
    layers: np.ndarray,
    node_to_faces: Sequence[Sequence[int]],
    spatial_idx: LayerSpatialIndex,
    target_scales: dict[str, Any],
    *,
    mode: str,
    tau: float,
    ref_xy: np.ndarray | None,
    ref_areas: np.ndarray | None,
    margin: float,
    deadline: float,
    b_hub: int = 32,
) -> tuple[list[tuple[int, int, float]], int]:
    """Move H2-A: LPT angular fan packing on top excess hubs; commits Type-0 petals & builds F_fan."""
    n_nodes = len(xy)
    r_base = float(target_scales["r_base"])
    a_star = target_scales["a_star"]
    face_k = target_scales["face_k"]

    # Rank hubs by excess(v) = |{Z[e] : e in E(v)}| - K_ang(v) descending.
    hub_ranks: list[tuple[int, int, int, int]] = []  # (excess, deg, k_ang, v)
    for v in range(n_nodes):
        inc = [e for e in node_to_faces[v] if len(rings[e]) >= 3]
        if len(inc) < 2:
            continue
        theta_sum = sum(DEFAULT_RHO_THETA * (1.0 - 2.0 / float(max(3, int(face_k[e])))) * math.pi for e in inc)
        k_ang_v = max(1, int(math.ceil(theta_sum / (2.0 * math.pi))))
        used_layers_v = len({int(layers[e]) for e in inc})
        excess = used_layers_v - k_ang_v
        if excess >= 1:
            hub_ranks.append((excess, len(inc), k_ang_v, v))

    hub_ranks.sort(key=lambda item: (-item[0], -item[1], item[3]))
    fan_targets: list[tuple[int, int, float]] = []
    committed_moves = 0

    for _excess, _deg, k_ang_v, v in hub_ranks[: int(b_hub)]:
        if time.perf_counter() > deadline:
            break
        inc = [e for e in node_to_faces[v] if len(rings[e]) >= 3]
        used_layer_set = sorted({int(layers[e]) for e in inc})
        if len(used_layer_set) <= k_ang_v:
            continue

        thetas = {
            e: DEFAULT_RHO_THETA * (1.0 - 2.0 / float(max(3, int(face_k[e])))) * math.pi
            for e in inc
        }
        inc_lpt = sorted(inc, key=lambda e: (-thetas[e], e))
        max_bin_cap = 2.0 * math.pi - 0.15

        # Find smallest feasible bin count m_tgt in [k_ang_v, len(used_layer_set) - 1] via LPT.
        packed_bins: list[list[int]] | None = None
        for m_tgt in range(k_ang_v, len(used_layer_set)):
            bins: list[list[int]] = [[] for _ in range(m_tgt)]
            loads = [0.0] * m_tgt
            ok_pack = True
            for e in inc_lpt:
                th = thetas[e]
                best_q = min(range(m_tgt), key=lambda q: (loads[q], q))
                if loads[best_q] + th <= max_bin_cap + 1e-12:
                    bins[best_q].append(e)
                    loads[best_q] += th
                else:
                    ok_pack = False
                    break
            if ok_pack:
                packed_bins = [b for b in bins if b]
                break

        if not packed_bins:
            continue

        # Map bins to existing distinct layers of v minimizing pillar span (contiguous middle/low layers).
        m_used = len(packed_bins)
        med_layer = float(np.median(used_layer_set))
        chosen_layers = sorted(used_layer_set, key=lambda k: (abs(float(k) - med_layer), k))[:m_used]
        chosen_layers.sort()

        pv = xy[v]
        for b_faces, k_q in zip(packed_bins, chosen_layers, strict=True):
            # Order faces circularly by external-vertex centroid angle around P[v].
            def _ext_angle(fid: int) -> float:
                ext = [u for u in rings[fid] if u != v]
                if not ext:
                    return 0.0
                ctr = xy[ext].mean(axis=0)
                return math.atan2(float(ctr[1] - pv[1]), float(ctr[0] - pv[0]))

            b_ordered = sorted(b_faces, key=lambda fid: (_ext_angle(fid), fid))
            tot_th = sum(thetas[fid] for fid in b_ordered)
            slack_each = max(0.0, (2.0 * math.pi - tot_th) / float(len(b_ordered)))
            base_phi = _ext_angle(b_ordered[0]) - 0.5 * (thetas[b_ordered[0]] + slack_each)

            cur_phi = base_phi
            wedge_plan: list[tuple[int, float, float]] = []
            for fid in b_ordered:
                w_ang = thetas[fid] + slack_each
                phi_mid = cur_phi + 0.5 * w_ang
                cur_phi += w_ang
                wedge_plan.append((fid, w_ang, phi_mid))

            # Process faces already residing on k_q first so they vacate stale overlapping positions
            # before incoming faces land on k_q; run up to 2 passes for any deferred Type-0 petals.
            ordered_plan = sorted(wedge_plan, key=lambda item: (0 if int(layers[item[0]]) == int(k_q) else 1, item[0]))
            deferred: list[tuple[int, float, float]] = []
            for pass_idx in range(2):
                work_list = ordered_plan if pass_idx == 0 else deferred
                if not work_list:
                    break
                next_deferred: list[tuple[int, float, float]] = []
                for fid, w_ang, phi_mid in work_list:
                    non_v = [u for u in rings[fid] if u != v]
                    is_type0_petal = all(len(node_to_faces[u]) <= 1 for u in non_v)

                    if is_type0_petal and non_v:
                        k_f = len(rings[fid])
                        a_f_star = float(a_star[fid]) if a_star[fid] > 0.0 else (math.pi * r_base * r_base)
                        placed_petal = False
                        for a_scale in (1.0, 0.78, 0.55, 0.36):
                            for d_ang in (0.0, 0.08, -0.08, 0.16, -0.16):
                                pts_tpl = _build_wedge_regular_polygon(
                                    pv,
                                    k_f,
                                    phi_mid + d_ang,
                                    a_f_star * a_scale,
                                    max_wedge_angle=min(w_ang * 0.92, thetas[fid] * 1.10),
                                )
                                moved_map = {non_v[i]: pts_tpl[i + 1] for i in range(len(non_v))}
                                ok_v, new_r, new_p = _validate_candidate_move(
                                    fid,
                                    k_q,
                                    moved_map,
                                    xy,
                                    rings,
                                    layers,
                                    node_to_faces,
                                    spatial_idx,
                                    target_scales,
                                    mode=mode,
                                    tau=tau,
                                    ref_xy=ref_xy,
                                    ref_areas=ref_areas,
                                    margin=margin,
                                )
                                if ok_v:
                                    for u_m, pt_m in moved_map.items():
                                        xy[u_m] = pt_m
                                    rings[fid] = new_r[fid]
                                    layers[fid] = int(k_q)
                                    spatial_idx.update_face(fid, new_p[fid], int(k_q))
                                    committed_moves += 1
                                    placed_petal = True
                                    break
                            if placed_petal:
                                break
                        if not placed_petal:
                            if pass_idx == 0:
                                next_deferred.append((fid, w_ang, phi_mid))
                            else:
                                fan_targets.append((int(fid), int(v), float(phi_mid)))
                    elif pass_idx == 0:
                        # Multi-shared face: pass soft target wedge angle to Phase 3 E_fan (Term 9c).
                        fan_targets.append((int(fid), int(v), float(phi_mid)))
                deferred = next_deferred

    return fan_targets, committed_moves


# ---------------------------------------------------------------------------
# 5. Move H2-B: TryRehomeFace (Cases 0 - 4)
# ---------------------------------------------------------------------------

def _find_articulated_petal_subtree(
    f: int,
    face_nodes: Sequence[Sequence[int]],
    node_to_faces: Sequence[Sequence[int]],
    *,
    max_sub_faces: int = 6,
) -> tuple[int, set[int], set[int]] | None:
    """Case 3 helper: Detect if f belongs to a small petal subtree (|G_sub| <= 6) behind a cut vertex v*."""
    # Check candidate cut vertices v* in V_f (or 1-hop neighbor face vertices).
    cand_cuts = [u for u in face_nodes[f] if len(node_to_faces[u]) >= 2]
    for v_cut in cand_cuts:
        # BFS faces starting from f without crossing v_cut.
        sub_faces: set[int] = {f}
        sub_nodes: set[int] = set()
        q: deque[int] = deque([f])
        exceeded = False
        while q:
            cf = q.popleft()
            for u in face_nodes[cf]:
                if u == v_cut:
                    continue
                if u not in sub_nodes:
                    sub_nodes.add(u)
                    for nb_f in node_to_faces[u]:
                        if nb_f not in sub_faces:
                            sub_faces.add(nb_f)
                            if len(sub_faces) > int(max_sub_faces):
                                exceeded = True
                                break
                            q.append(nb_f)
                if exceeded:
                    break
            if exceeded:
                break
        if not exceeded and sub_nodes and len(sub_faces) >= 2:
            # Verify no vertex in sub_nodes connects to any face outside sub_faces.
            closed = all(
                all(nb_f in sub_faces for nb_f in node_to_faces[u])
                for u in sub_nodes
            )
            if closed:
                return v_cut, sub_faces, sub_nodes
    return None


def try_rehome_face(
    f: int,
    k_tgt: int,
    xy: np.ndarray,
    rings: Sequence[Sequence[int]],
    layers: np.ndarray,
    node_to_faces: Sequence[Sequence[int]],
    spatial_idx: LayerSpatialIndex,
    target_scales: dict[str, Any],
    *,
    mode: str = "free",
    tau: float = math.inf,
    ref_xy: np.ndarray | None = None,
    ref_areas: np.ndarray | None = None,
    margin: float = DEFAULT_MARGIN,
    d_move: int = DEFAULT_D_MOVE,
    pending_added: dict[int, dict[int, Polygon]] | None = None,
    pending_removed: dict[int, set[int]] | None = None,
) -> tuple[bool, str, dict[int, np.ndarray], dict[int, list[int]], dict[int, Polygon]]:
    """Algorithm 2 Step 4: TryRehomeFace(f, k_tgt) implementing Cases 0-4 with exact multi-layer checks."""
    ring_f = list(rings[f])
    k_f = len(ring_f)
    if k_f < 3:
        return False, "invalid_face", {}, {}, {}

    f_free, m_coupled, a_fixed = classify_face_anchors(
        f, k_tgt, rings, node_to_faces, layers, d_move=d_move,
    )
    movable_f = f_free + m_coupled
    r_base = float(target_scales["r_base"])
    a_f_star = float(target_scales["a_star"][f]) if target_scales["a_star"][f] > 0.0 else (math.pi * r_base * r_base)
    cap_r_f = float(target_scales["R_star"][f]) if target_scales["R_star"][f] > 0.0 else (1.15 * r_base)

    # Identify sharing neighbors of f for clearance scoring.
    v_set_f = set(ring_f)
    sharing_faces: set[int] = set()
    for u in v_set_f:
        sharing_faces.update(node_to_faces[u])

    def _score_candidate(new_polys: dict[int, Polygon], new_rings: dict[int, list[int]], moved_map: dict[int, np.ndarray]) -> float:
        pf = new_polys[f]
        clr = spatial_idx.min_clearance_on_layer(
            pf, f, k_tgt, pending_added=pending_added, pending_removed=pending_removed,
            nonsharing_only_exclude=sharing_faces,
        )
        xing = _approx_adjacent_layer_crossings(pf, k_tgt, spatial_idx, pending_added, pending_removed)
        xy_tmp = xy.copy()
        for u_m, pt_m in moved_map.items():
            xy_tmp[u_m] = pt_m
        reg_dev = sum(_face_reg_deviation(xy_tmp[new_rings[g]]) for g in new_rings)
        return 1.0 * clr - 0.5 * (0.05 * xing) - 0.3 * min(reg_dev, 20.0)

    best_score = -1e18
    best_res: tuple[str, dict[int, np.ndarray], dict[int, list[int]], dict[int, Polygon]] | None = None

    # ------------------------------------------------------------------
    # Case 0: Isolated free face (|A_f| == 0 and |M_f| == 0)
    # ------------------------------------------------------------------
    if len(a_fixed) == 0 and len(m_coupled) == 0:
        g_res = 10
        xs = np.linspace(margin + cap_r_f, 1.0 - margin - cap_r_f, g_res)
        ys = np.linspace(margin + cap_r_f, 1.0 - margin - cap_r_f, g_res)
        # Rank grid centers by distance to existing polygons on k_tgt.
        rem = pending_removed.get(k_tgt, set()) if pending_removed else set()
        add = pending_added.get(k_tgt, {}) if pending_added else {}
        occ_ctrs = []
        for fid in spatial_idx.layer_faces[k_tgt]:
            if fid != f and fid not in rem and fid not in add and spatial_idx.polys[fid] is not None:
                c = spatial_idx.polys[fid].centroid
                occ_ctrs.append((c.x, c.y))
        for fid, op in add.items():
            if fid != f:
                c = op.centroid
                occ_ctrs.append((c.x, c.y))
        grid_pts = np.array([(gx, gy) for gx in xs for gy in ys], dtype=np.float64)
        if occ_ctrs:
            tree_occ = cKDTree(np.asarray(occ_ctrs, dtype=np.float64))
            dists_g, _ = tree_occ.query(grid_pts, k=1)
            order_g = np.argsort(-dists_g)[:16]
        else:
            order_g = np.arange(min(16, len(grid_pts)))

        for g_idx in order_g.tolist():
            ctr = grid_pts[g_idx]
            tpl = _build_centered_regular_polygon(ctr, k_f, cap_r_f)
            moved_map = {ring_f[i]: tpl[i] for i in range(k_f)}
            ok_v, new_r, new_p = _validate_candidate_move(
                f, k_tgt, moved_map, xy, rings, layers, node_to_faces, spatial_idx, target_scales,
                mode=mode, tau=tau, ref_xy=ref_xy, ref_areas=ref_areas, margin=margin,
                pending_added=pending_added, pending_removed=pending_removed,
            )
            if ok_v:
                sc = _score_candidate(new_p, new_r, moved_map)
                if sc > best_score:
                    best_score = sc
                    best_res = ("case0_isolated", moved_map, new_r, new_p)
        if best_res is not None:
            return True, best_res[0], best_res[1], best_res[2], best_res[3]
        return False, "case0_failed", {}, {}, {}

    # ------------------------------------------------------------------
    # Case 1: Single fixed pivot v* (|A_f| == 1, remaining in F_f U M_f)
    #         Cross-layer pass-through hinge rotation + target regular template!
    # ------------------------------------------------------------------
    if len(a_fixed) == 1 and movable_f:
        v_piv = a_fixed[0]
        p_piv = xy[v_piv]
        rel_cur = {u: xy[u] - p_piv for u in movable_f}

        for deg in range(0, 360, 15):  # M = 24 pivot angles
            ang = math.radians(deg)
            co, si = math.cos(ang), math.sin(ang)

            # (1a) Rigid rotation of current shape around P[v*]
            if deg != 0:
                moved_rot = {}
                for u in movable_f:
                    rx, ry = float(rel_cur[u][0]), float(rel_cur[u][1])
                    moved_rot[u] = np.array([p_piv[0] + co * rx - si * ry, p_piv[1] + si * rx + co * ry], dtype=np.float64)
                ok_v, new_r, new_p = _validate_candidate_move(
                    f, k_tgt, moved_rot, xy, rings, layers, node_to_faces, spatial_idx, target_scales,
                    mode=mode, tau=tau, ref_xy=ref_xy, ref_areas=ref_areas, margin=margin,
                    pending_added=pending_added, pending_removed=pending_removed,
                )
                if ok_v:
                    sc = _score_candidate(new_p, new_r, moved_rot)
                    if sc > best_score:
                        best_score = sc
                        best_res = ("case1a_rigid_pivot", moved_rot, new_r, new_p)

            # (1b) Direct target-size regular k_f-gon template pinned at P[v*]
            tpl = _build_wedge_regular_polygon(p_piv, k_f, ang, a_f_star)
            moved_tpl = {movable_f[i]: tpl[i + 1] for i in range(len(movable_f))}
            ok_v, new_r, new_p = _validate_candidate_move(
                f, k_tgt, moved_tpl, xy, rings, layers, node_to_faces, spatial_idx, target_scales,
                mode=mode, tau=tau, ref_xy=ref_xy, ref_areas=ref_areas, margin=margin,
                pending_added=pending_added, pending_removed=pending_removed,
            )
            if ok_v:
                sc = _score_candidate(new_p, new_r, moved_tpl)
                if sc > best_score:
                    best_score = sc
                    best_res = ("case1b_regular_pivot", moved_tpl, new_r, new_p)

        if best_res is not None:
            return True, best_res[0], best_res[1], best_res[2], best_res[3]
        return False, "case1_failed", {}, {}, {}

    # ------------------------------------------------------------------
    # Case 2: Shared chord hinge (|A_f| == 2, (u*, w*), |F_f U M_f| >= 1)
    #         Dihedral reflection across line(P[u*], P[w*])!
    # ------------------------------------------------------------------
    if len(a_fixed) == 2 and movable_f:
        u_anc, w_anc = a_fixed[0], a_fixed[1]
        pu, pw = xy[u_anc], xy[w_anc]
        edge_v = pw - pu
        l_uw = float(np.hypot(edge_v[0], edge_v[1]))
        if l_uw > 1e-12:
            t_hat = edge_v / l_uw
            n_hat = np.array([-t_hat[1], t_hat[0]], dtype=np.float64)
            mid_uw = 0.5 * (pu + pw)

            # Determine current dominant side of movable vertices relative to chord (u*, w*).
            proj_t = {}
            proj_n = {}
            for u in movable_f:
                rel = xy[u] - pu
                proj_t[u] = float(np.dot(rel, t_hat))
                proj_n[u] = float(np.dot(rel, n_hat))
            mean_n = float(np.mean(list(proj_n.values())))
            # Ideal perpendicular height fallback if movable vertices sit nearly collinear on chord.
            fallback_h = max(0.8 * r_base, 2.0 * a_f_star / max(l_uw, 1e-6))

            for lam_h in (0.75, 1.0, 1.25, 1.5, 1.75):
                for tang_shift in (-0.2, 0.0, 0.2):
                    moved_dih: dict[int, np.ndarray] = {}
                    for idx_m, u in enumerate(movable_f):
                        hn = proj_n[u]
                        if abs(hn) < 0.08 * r_base:
                            # Reflect away from current dominant side (or +n_hat if zero).
                            flip_sign = -1.0 if mean_n >= 0.0 else 1.0
                            new_h = flip_sign * fallback_h * lam_h * (1.0 + 0.15 * (idx_m % 2))
                        else:
                            new_h = -hn * lam_h
                        new_t = proj_t[u] + tang_shift * l_uw
                        moved_dih[u] = pu + new_t * t_hat + new_h * n_hat

                    ok_v, new_r, new_p = _validate_candidate_move(
                        f, k_tgt, moved_dih, xy, rings, layers, node_to_faces, spatial_idx, target_scales,
                        mode=mode, tau=tau, ref_xy=ref_xy, ref_areas=ref_areas, margin=margin,
                        pending_added=pending_added, pending_removed=pending_removed,
                    )
                    if ok_v:
                        sc = _score_candidate(new_p, new_r, moved_dih)
                        if sc > best_score:
                            best_score = sc
                            best_res = ("case2_dihedral_flip", moved_dih, new_r, new_p)

            # Also try explicit mirrored regular-height arch when |movable_f| >= 2.
            if best_res is None and len(movable_f) >= 2:
                flip_sign = -1.0 if mean_n >= 0.0 else 1.0
                for lam_h in (0.85, 1.15, 1.45):
                    moved_arch: dict[int, np.ndarray] = {}
                    m_cnt = len(movable_f)
                    for idx_m, u in enumerate(movable_f):
                        frac = float(idx_m + 1) / float(m_cnt + 1)
                        t_off = (frac - 0.5) * l_uw * 1.15
                        h_off = flip_sign * fallback_h * lam_h * (0.75 + 0.35 * math.sin(math.pi * frac))
                        moved_arch[u] = mid_uw + t_off * t_hat + h_off * n_hat
                    ok_v, new_r, new_p = _validate_candidate_move(
                        f, k_tgt, moved_arch, xy, rings, layers, node_to_faces, spatial_idx, target_scales,
                        mode=mode, tau=tau, ref_xy=ref_xy, ref_areas=ref_areas, margin=margin,
                        pending_added=pending_added, pending_removed=pending_removed,
                    )
                    if ok_v:
                        sc = _score_candidate(new_p, new_r, moved_arch)
                        if sc > best_score:
                            best_score = sc
                            best_res = ("case2_dihedral_arch", moved_arch, new_r, new_p)

        if best_res is not None:
            return True, best_res[0], best_res[1], best_res[2], best_res[3]

    # ------------------------------------------------------------------
    # Case 3: Articulated petal subtree co-pivot (|A_f| >= 2, |G_sub| <= 6 behind cut vertex v*)
    # ------------------------------------------------------------------
    if len(a_fixed) >= 2:
        sub_info = _find_articulated_petal_subtree(f, rings, node_to_faces, max_sub_faces=6)
        if sub_info is not None:
            v_cut, sub_faces, sub_nodes = sub_info
            p_cut = xy[v_cut]
            rel_sub = {u: xy[u] - p_cut for u in sub_nodes}
            for step_i in range(1, 16):  # M = 16 rigid rotation angles
                ang = (2.0 * math.pi * float(step_i)) / 16.0
                co, si = math.cos(ang), math.sin(ang)
                moved_sub = {}
                for u in sub_nodes:
                    rx, ry = float(rel_sub[u][0]), float(rel_sub[u][1])
                    moved_sub[u] = np.array([p_cut[0] + co * rx - si * ry, p_cut[1] + si * rx + co * ry], dtype=np.float64)
                ok_v, new_r, new_p = _validate_candidate_move(
                    f, k_tgt, moved_sub, xy, rings, layers, node_to_faces, spatial_idx, target_scales,
                    mode=mode, tau=tau, ref_xy=ref_xy, ref_areas=ref_areas, margin=margin,
                    pending_added=pending_added, pending_removed=pending_removed,
                    extra_faces=sub_faces,
                )
                if ok_v:
                    sc = _score_candidate(new_p, new_r, moved_sub)
                    if sc > best_score:
                        best_score = sc
                        best_res = ("case3_subtree_copivot", moved_sub, new_r, new_p)
            if best_res is not None:
                return True, best_res[0], best_res[1], best_res[2], best_res[3]

    # ------------------------------------------------------------------
    # Case 4: High-density core coupled slide (|F_f| == 0 and |M_f| >= 1 and |A_f| >= 2)
    #         Fast 8-step local L-BFGS on ONLY Type-1 vertices M_f(k_tgt)!
    # ------------------------------------------------------------------
    if len(f_free) == 0 and len(m_coupled) >= 1 and len(a_fixed) >= 2:
        # Collect colliding/nearby obstacle centroids & radii on target layer k_tgt and affected layers.
        aff_faces_c4: set[int] = {f}
        for u in m_coupled:
            aff_faces_c4.update(node_to_faces[u])
        obs_by_face: dict[int, list[tuple[np.ndarray, float]]] = {}
        for g in aff_faces_c4:
            lg = int(k_tgt) if g == f else int(layers[g])
            pg = spatial_idx.polys[g]
            if pg is None:
                continue
            rem = pending_removed.get(lg, set()) if pending_removed else set()
            add = pending_added.get(lg, {}) if pending_added else {}
            obs_list: list[tuple[np.ndarray, float]] = []
            gb = pg.bounds
            pad = 2.5 * r_base
            for fid in spatial_idx.layer_faces[lg]:
                if fid == g or fid in rem or fid in add or fid in aff_faces_c4:
                    continue
                op = spatial_idx.polys[fid]
                if op is None:
                    continue
                ob = op.bounds
                if gb[2] + pad < ob[0] or ob[2] + pad < gb[0] or gb[3] + pad < ob[1] or ob[3] + pad < gb[1]:
                    continue
                oc = op.centroid
                orad = math.sqrt(max(float(op.area), 1e-12) / math.pi)
                obs_list.append((np.array([oc.x, oc.y], dtype=np.float64), orad))
            for fid, op in add.items():
                if fid == g or fid in aff_faces_c4:
                    continue
                oc = op.centroid
                orad = math.sqrt(max(float(op.area), 1e-12) / math.pi)
                obs_list.append((np.array([oc.x, oc.y], dtype=np.float64), orad))
            obs_by_face[g] = obs_list

        m_list = list(m_coupled)
        m_pos = {u: i for i, u in enumerate(m_list)}
        x0 = xy[m_list].ravel().copy()
        lo_b = float(margin)
        hi_b = 1.0 - float(margin)
        bounds_c4 = []
        for u in m_list:
            if mode == "anchored" and ref_xy is not None and math.isfinite(tau):
                lx = max(lo_b, float(ref_xy[u, 0]) - float(tau))
                ux = min(hi_b, float(ref_xy[u, 0]) + float(tau))
                ly = max(lo_b, float(ref_xy[u, 1]) - float(tau))
                uy = min(hi_b, float(ref_xy[u, 1]) + float(tau))
                bounds_c4.extend([(min(lx, ux), max(lx, ux)), (min(ly, uy), max(ly, uy))])
            else:
                bounds_c4.extend([(lo_b, hi_b), (lo_b, hi_b)])

        r_star_arr = target_scales["r_star"]
        a_star_arr = target_scales["a_star"]

        def _c4_obj(x_flat: np.ndarray) -> float:
            pts_m = x_flat.reshape(-1, 2)
            val = 0.0
            for g in aff_faces_c4:
                rg_nodes = rings[g]
                if len(rg_nodes) < 3:
                    continue
                g_pts = np.array([pts_m[m_pos[u]] if u in m_pos else xy[u] for u in rg_nodes], dtype=np.float64)
                ctr = g_pts.mean(axis=0)
                r_g = float(r_star_arr[g]) if r_star_arr[g] > 0.0 else r_base
                a_g = float(a_star_arr[g]) if a_star_arr[g] > 0.0 else (math.pi * r_base * r_base)
                # Repulsion from same-layer obstacles.
                for oc, orad in obs_by_face.get(g, ()):
                    d = float(np.hypot(ctr[0] - oc[0], ctr[1] - oc[1]))
                    req = 1.15 * (r_g + orad)
                    if d < req:
                        t = (req - d) / max(req, 1e-6)
                        val += 8.0 * t * t
                # Area readability & orientation guard.
                sa = _signed_area_pts(g_pts)
                a_min = (DEFAULT_RHO_MIN * DEFAULT_RHO_MIN) * a_g
                if sa < a_min:
                    t = (a_min - sa) / max(a_g, 1e-9)
                    val += 25.0 * t * t
                # Mild edge length regularization.
                l_g = float(target_scales["l_star"][g]) if target_scales["l_star"][g] > 0.0 else (1.5 * r_base)
                diffs = np.roll(g_pts, -1, axis=0) - g_pts
                elens = np.hypot(diffs[:, 0], diffs[:, 1])
                val += 0.5 * float(np.sum(((elens - l_g) / max(l_g, 1e-6)) ** 2))
            return float(val)

        try:
            res = minimize(
                _c4_obj,
                x0,
                method="L-BFGS-B",
                bounds=bounds_c4,
                options={"maxiter": 8, "ftol": 1e-7},
            )
            pts_opt = res.x.reshape(-1, 2)
            for alpha in (1.0, 1.35, 0.7):
                pts_try = np.clip(xy[m_list] + alpha * (pts_opt - xy[m_list]), lo_b, hi_b)
                moved_c4 = {m_list[i]: pts_try[i] for i in range(len(m_list))}
                ok_v, new_r, new_p = _validate_candidate_move(
                    f, k_tgt, moved_c4, xy, rings, layers, node_to_faces, spatial_idx, target_scales,
                    mode=mode, tau=tau, ref_xy=ref_xy, ref_areas=ref_areas, margin=margin,
                    pending_added=pending_added, pending_removed=pending_removed,
                )
                if ok_v:
                    sc = _score_candidate(new_p, new_r, moved_c4)
                    if sc > best_score:
                        best_score = sc
                        best_res = ("case4_coupled_lbfgs", moved_c4, new_r, new_p)
                        break
        except Exception:
            pass

        if best_res is not None:
            return True, best_res[0], best_res[1], best_res[2], best_res[3]

    return False, "rehome_failed", {}, {}, {}


# ---------------------------------------------------------------------------
# 6. Move H2-C: Transactional Sparsest-Layer Peel-and-Reflow & Kempe Swap
# ---------------------------------------------------------------------------

def _try_kempe_chain_swap_for_face(
    f: int,
    k_tgt: int,
    k_kill: int,
    n_layers: int,
    layers: np.ndarray,
    spatial_idx: LayerSpatialIndex,
    pending_added: dict[int, dict[int, Polygon]],
    pending_removed: dict[int, set[int]],
    *,
    max_chain_size: int = 16,
) -> tuple[bool, list[tuple[int, int, int, Polygon]]]:
    """Try a zero-XY-movement single Kempe-chain swap freeing k_tgt for face f without touching k_kill.

    Returns (success, swaps) where each swap is (face_id, old_layer, new_layer, poly).
    """
    poly_f = pending_added.get(int(layers[f]), {}).get(f, spatial_idx.polys[f])
    if poly_f is None:
        return False, []

    def _active_faces_on(k: int) -> dict[int, Polygon]:
        rem = pending_removed.get(k, set())
        add = pending_added.get(k, {})
        out: dict[int, Polygon] = {}
        for fid in spatial_idx.layer_faces[k]:
            if fid not in rem and fid not in add and spatial_idx.polys[fid] is not None:
                out[fid] = spatial_idx.polys[fid]
        for fid, op in add.items():
            out[fid] = op
        return out

    act_tgt = _active_faces_on(k_tgt)
    # Find faces currently on k_tgt that strictly overlap f.
    blockers: list[int] = []
    fb = poly_f.bounds
    for fid, op in act_tgt.items():
        if fid == f:
            continue
        ob = op.bounds
        if fb[2] < ob[0] or ob[2] < fb[0] or fb[3] < ob[1] or ob[3] < fb[1]:
            continue
        try:
            if float(poly_f.intersection(op).area) > OVERLAP_AREA_EPS:
                blockers.append(fid)
        except Exception:
            return False, []

    if not blockers or len(blockers) > 4:
        return False, []

    # Try swapping Kempe component between k_tgt and an alternate layer k_alt != k_kill, k_tgt.
    cand_alts = [k for k in range(n_layers) if k != k_kill and k != k_tgt]
    cand_alts.sort(key=lambda k: (len(spatial_idx.layer_faces[k]), k))

    for k_alt in cand_alts[:6]:
        act_alt = _active_faces_on(k_alt)
        # BFS alternating overlap chain starting from blockers (on k_tgt) <-> conflicting faces on k_alt.
        chain_tgt: set[int] = set(blockers)
        chain_alt: set[int] = set()
        q: deque[tuple[int, int]] = deque((b, k_tgt) for b in blockers)
        ok_chain = True

        while q:
            u, cur_k = q.popleft()
            if len(chain_tgt) + len(chain_alt) > int(max_chain_size):
                ok_chain = False
                break
            pu = act_tgt[u] if cur_k == k_tgt else act_alt[u]
            ub = pu.bounds
            opp_k = k_alt if cur_k == k_tgt else k_tgt
            opp_map = act_alt if cur_k == k_tgt else act_tgt
            opp_set = chain_alt if cur_k == k_tgt else chain_tgt

            for v, pv in opp_map.items():
                if v == f or v in opp_set:
                    continue
                vb = pv.bounds
                if ub[2] < vb[0] or vb[2] < ub[0] or ub[3] < vb[1] or vb[3] < ub[1]:
                    continue
                try:
                    if float(pu.intersection(pv).area) > OVERLAP_AREA_EPS:
                        opp_set.add(v)
                        q.append((v, opp_k))
                except Exception:
                    ok_chain = False
                    break
            if not ok_chain:
                break

        if not ok_chain:
            continue

        # Verify none of chain_alt (which would move onto k_tgt) overlaps f!
        conflict_with_f = False
        for v in chain_alt:
            pv = act_alt[v]
            try:
                if float(poly_f.intersection(pv).area) > OVERLAP_AREA_EPS:
                    conflict_with_f = True
                    break
            except Exception:
                conflict_with_f = True
                break
        if conflict_with_f:
            continue

        swaps: list[tuple[int, int, int, Polygon]] = []
        for u in sorted(chain_tgt):
            swaps.append((u, k_tgt, k_alt, act_tgt[u]))
        for v in sorted(chain_alt):
            swaps.append((v, k_alt, k_tgt, act_alt[v]))
        return True, swaps

    return False, []


def _compact_layers(layers: np.ndarray, valid_face_ids: Sequence[int]) -> tuple[np.ndarray, int]:
    """Remap used layers of valid faces consecutively to 0..K-1."""
    if not valid_face_ids:
        return layers.copy(), 0
    used = sorted({int(layers[f]) for f in valid_face_ids})
    remap = {old: new for new, old in enumerate(used)}
    out = layers.copy()
    for f in range(len(out)):
        old_l = int(out[f])
        if old_l in remap:
            out[f] = remap[old_l]
        else:
            out[f] = 0
    return out, len(used)


def _rank_target_layers_for_face(
    f: int,
    k_kill: int,
    n_layers: int,
    rings: Sequence[Sequence[int]],
    node_to_faces: Sequence[Sequence[int]],
    layers: np.ndarray,
    spatial_idx: LayerSpatialIndex,
    *,
    top_n: int = 8,
) -> list[int]:
    """Rank k_tgt != k_kill by pillar-span delta_B and layer cardinality."""
    nbr_layers: list[int] = []
    for u in rings[f]:
        for g in node_to_faces[u]:
            if g != f and int(layers[g]) != int(k_kill):
                nbr_layers.append(int(layers[g]))
    med_l = float(np.median(nbr_layers)) if nbr_layers else 0.0
    cands = [k for k in range(n_layers) if k != int(k_kill)]
    cands.sort(key=lambda k: (abs(float(k) - med_l), len(spatial_idx.layer_faces[k]), k))
    return cands[: int(top_n)]


# ---------------------------------------------------------------------------
# 7. Top-Level Algorithm 2 Entrypoint
# ---------------------------------------------------------------------------

def run_hinge_unfolder(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray,
    *,
    target_scales: dict[str, Any] | None = None,
    mode: str = "free",
    tau: float = math.inf,
    ref_xy: np.ndarray | None = None,
    time_budget: float = 5.0,
    max_peel_size: int = 24,
    d_move: int = DEFAULT_D_MOVE,
    margin: float = DEFAULT_MARGIN,
    seed: int = 0,
    enable_h2a: bool = True,
    enable_h2c: bool = True,
) -> tuple[dict[str, Any], np.ndarray, dict[str, Any]]:
    """Run Algorithm 2 (`Z-Aware Shared-Vertex Hinge Unfolder`: Move H2-A, H2-B, H2-C).

    Returns (updated_data, updated_layers, report) with strictly non-increasing K,
    zero same-layer overlap violations, zero self-intersections, and lossless kappa=0 identity.
    """
    t0 = time.perf_counter()
    deadline = t0 + max(0.25, float(time_budget))
    _ = seed  # fully deterministic ordering

    nodes = data.get("nodes", ())
    edges = data.get("hyperedges", ())
    n_nodes = len(nodes)
    n_edges = len(edges)
    node_ids = [n["id"] for n in nodes]
    node_idx = {nid: i for i, nid in enumerate(node_ids)}

    xy = (
        np.asarray([(float(n["x"]), float(n["y"])) for n in nodes], dtype=np.float64)
        if n_nodes
        else np.zeros((0, 2), dtype=np.float64)
    )
    scales = target_scales if target_scales is not None else compute_target_scales(data)
    rings: list[list[int]] = []
    polys: list[Polygon | None] = [None] * n_edges
    ref_areas = np.zeros(n_edges, dtype=np.float64)
    valid_face_ids: list[int] = []

    for e_idx, edge in enumerate(edges):
        vs = list(dict.fromkeys(node_idx[nid] for nid in edge.get("nodes", ()) if nid in node_idx))
        if len(vs) >= 3:
            ring = dynamic_starrize_and_2opt(
                xy, vs,
                r_star=float(scales["r_star"][e_idx]) if scales["r_star"][e_idx] > 0.0 else float(scales["r_base"]),
                inplace_nudge=False,
            )
            rings.append(ring)
            poly = Polygon(xy[ring])
            if poly.is_valid and not poly.is_empty and float(poly.area) > OVERLAP_AREA_EPS:
                polys[e_idx] = poly
                ref_areas[e_idx] = float(poly.area)
                valid_face_ids.append(e_idx)
        else:
            rings.append(vs)

    node_to_faces: list[list[int]] = [[] for _ in range(n_nodes)]
    for e_idx in valid_face_ids:
        for u in rings[e_idx]:
            node_to_faces[u].append(e_idx)

    cur_layers, k_before = _compact_layers(np.asarray(layers, dtype=np.int64), valid_face_ids)
    n_layers = max(1, k_before)
    spatial_idx = LayerSpatialIndex(polys, cur_layers, n_layers)

    eff_ref_xy = ref_xy if ref_xy is not None else xy.copy()
    fan_targets: list[tuple[int, int, float]] = []
    h2a_moves = 0
    h2b_moves = 0
    h2c_layers_removed = 0
    kempe_swaps = 0
    case_counts: dict[str, int] = {}

    # --- Move H2-A: Hub-Centered Z-Stratified Angular Fan Packing ---
    if enable_h2a and n_layers >= 2 and time.perf_counter() < deadline:
        fan_targets, h2a_moves = _run_move_h2a_hub_fan_packing(
            xy,
            rings,
            cur_layers,
            node_to_faces,
            spatial_idx,
            scales,
            mode=mode,
            tau=tau,
            ref_xy=eff_ref_xy,
            ref_areas=ref_areas,
            margin=margin,
            deadline=deadline,
        )
        if h2a_moves > 0:
            cur_layers, n_layers_new = _compact_layers(cur_layers, valid_face_ids)
            if n_layers_new < n_layers:
                n_layers = max(1, n_layers_new)
                spatial_idx.rebuild_all(spatial_idx.polys, cur_layers, n_layers)

    # --- Move H2-C (using Move H2-B Cases 0-4 + Kempe Swaps): Transactional Sparsest-Layer Peel ---
    if enable_h2c and n_layers >= 2:
        failed_layers: set[int] = set()
        while n_layers >= 2 and time.perf_counter() < deadline:
            # Rank candidate layers to peel: sparsest first, tie-break highest index.
            peel_cands = [
                k for k in range(n_layers)
                if k not in failed_layers and 0 < len(spatial_idx.layer_faces[k]) <= int(max_peel_size)
            ]
            if not peel_cands:
                break
            peel_cands.sort(key=lambda k: (len(spatial_idx.layer_faces[k]), -k))

            eliminated_any = False
            for k_kill in peel_cands[:3]:
                if time.perf_counter() > deadline:
                    break
                # Snapshot (P_bak, pi_bak, Z_bak) for O(1) rollback.
                xy_bak = xy.copy()
                rings_bak = [list(r) for r in rings]
                layers_bak = cur_layers.copy()

                # Transactional delta buffers: pending_added[k][face_id] = Polygon, pending_removed[k] = {face_id}
                pending_added: dict[int, dict[int, Polygon]] = {}
                pending_removed: dict[int, set[int]] = {}

                kill_faces = list(spatial_idx.layer_faces[k_kill])
                # Order by descending |A_f| (hardest faces first).
                kill_faces.sort(
                    key=lambda fid: (
                        -len(classify_face_anchors(fid, -1, rings, node_to_faces, cur_layers, d_move=d_move)[2]),
                        -len(rings[fid]),
                        fid,
                    )
                )

                success_all = True
                tx_h2b = 0
                tx_kempe = 0
                tx_cases: list[str] = []

                for f in kill_faces:
                    if time.perf_counter() > deadline:
                        success_all = False
                        break
                    # Current geometry of f (may have been co-moved earlier in this transaction).
                    f_poly = pending_added.get(k_kill, {}).get(f, spatial_idx.polys[f])
                    if f_poly is None:
                        continue
                    target_layers = _rank_target_layers_for_face(
                        f, k_kill, n_layers, rings, node_to_faces, cur_layers, spatial_idx, top_n=8,
                    )

                    placed_f = False
                    # (a) Direct zero-XY-movement feasible placement onto k_tgt.
                    for k_tgt in target_layers:
                        if not spatial_idx.has_overlap_on_layer(
                            f_poly, f, k_tgt, pending_added=pending_added, pending_removed=pending_removed,
                        ):
                            pending_removed.setdefault(k_kill, set()).add(f)
                            pending_added.get(k_kill, {}).pop(f, None)
                            pending_added.setdefault(k_tgt, {})[f] = f_poly
                            cur_layers[f] = int(k_tgt)
                            tx_cases.append("direct_zero_xy")
                            placed_f = True
                            break
                    if placed_f:
                        continue

                    # (b) Single Kempe-chain color swap on C(P) freeing k_tgt (0 XY movement!).
                    for k_tgt in target_layers[:5]:
                        ok_k, swaps = _try_kempe_chain_swap_for_face(
                            f, k_tgt, k_kill, n_layers, cur_layers, spatial_idx, pending_added, pending_removed,
                        )
                        if ok_k:
                            for sf, s_old, s_new, s_poly in swaps:
                                pending_removed.setdefault(s_old, set()).add(sf)
                                pending_added.get(s_old, {}).pop(sf, None)
                                pending_added.setdefault(s_new, {})[sf] = s_poly
                                cur_layers[sf] = int(s_new)
                            pending_removed.setdefault(k_kill, set()).add(f)
                            pending_added.get(k_kill, {}).pop(f, None)
                            pending_added.setdefault(k_tgt, {})[f] = f_poly
                            cur_layers[f] = int(k_tgt)
                            tx_kempe += 1
                            tx_cases.append("kempe_swap")
                            placed_f = True
                            break
                    if placed_f:
                        continue

                    # (c) Move H2-B TryRehomeFace (Cases 0-4) onto top target layers.
                    for k_tgt in target_layers:
                        if time.perf_counter() > deadline:
                            break
                        ok_rh, case_tag, moved_map, new_r_map, new_p_map = try_rehome_face(
                            f,
                            k_tgt,
                            xy,
                            rings,
                            cur_layers,
                            node_to_faces,
                            spatial_idx,
                            scales,
                            mode=mode,
                            tau=tau,
                            ref_xy=eff_ref_xy,
                            ref_areas=ref_areas,
                            margin=margin,
                            d_move=d_move,
                            pending_added=pending_added,
                            pending_removed=pending_removed,
                        )
                        if ok_rh:
                            for u_m, pt_m in moved_map.items():
                                xy[u_m] = pt_m
                            for g, g_ring in new_r_map.items():
                                rings[g] = g_ring
                                old_lg = int(cur_layers[g])
                                new_lg = int(k_tgt) if g == f else old_lg
                                pending_removed.setdefault(old_lg, set()).add(g)
                                pending_added.get(old_lg, {}).pop(g, None)
                                pending_added.setdefault(new_lg, {})[g] = new_p_map[g]
                                cur_layers[g] = new_lg
                            tx_h2b += 1
                            tx_cases.append(case_tag)
                            placed_f = True
                            break

                    if not placed_f:
                        success_all = False
                        break

                if success_all:
                    # Commit transaction: rebuild polygons & compact layers (K <- K - 1)!
                    new_polys_all = list(spatial_idx.polys)
                    for k_buf, p_dict in pending_added.items():
                        for fid, poly_new in p_dict.items():
                            new_polys_all[fid] = poly_new
                    cur_layers, n_layers_new = _compact_layers(cur_layers, valid_face_ids)
                    n_layers = max(1, n_layers_new)
                    spatial_idx.rebuild_all(new_polys_all, cur_layers, n_layers)
                    h2c_layers_removed += 1
                    h2b_moves += tx_h2b
                    kempe_swaps += tx_kempe
                    for ct in tx_cases:
                        case_counts[ct] = case_counts.get(ct, 0) + 1
                    failed_layers.clear()
                    eliminated_any = True
                    break
                else:
                    # Exact O(1) rollback: discard pending buffers and restore snapshot.
                    xy[:] = xy_bak
                    for e_idx in range(n_edges):
                        rings[e_idx] = rings_bak[e_idx]
                    cur_layers[:] = layers_bak
                    failed_layers.add(k_kill)

            if not eliminated_any:
                break

    # Final compaction & output serialization.
    cur_layers, k_after = _compact_layers(cur_layers, valid_face_ids)
    out_data = copy.deepcopy(data)
    for i, node in enumerate(out_data.get("nodes", ())):
        node["x"] = float(xy[i, 0])
        node["y"] = float(xy[i, 1])
    for e_idx, edge in enumerate(out_data.get("hyperedges", ())):
        if len(rings[e_idx]) >= 3:
            edge["nodes"] = [node_ids[v] for v in rings[e_idx]]
        edge["layer"] = int(cur_layers[e_idx])

    report: dict[str, Any] = {
        "k_before": int(k_before),
        "k_after": int(k_after),
        "layers_removed_total": int(k_before - k_after),
        "h2a_moves": int(h2a_moves),
        "h2b_moves": int(h2b_moves),
        "h2c_layers_removed": int(h2c_layers_removed),
        "kempe_swaps": int(kempe_swaps),
        "moved_total": int(h2a_moves + h2b_moves + kempe_swaps + h2c_layers_removed),
        "case_counts": case_counts,
        "fan_targets": fan_targets,
        "fan_target_count": len(fan_targets),
        "xy": xy,
        "rings": rings,
        "elapsed_seconds": float(time.perf_counter() - t0),
    }
    return out_data, cur_layers, report
