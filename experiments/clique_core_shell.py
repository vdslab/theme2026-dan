"""Clique-Core & Shell Layering constructive heuristic for Canopy-Free 2.5D layering.

Implements Phase 1C-Construct from research_plan_revision.md (§2.1, §3.1):
  Step 1: Maximum clique core Q* extraction (polynomial clique_witness or exact
          Bron-Kerbosch on small sparse graphs) with area-descending pyramid
          initialization and induced core permutation local search (pairwise swap
          and bounded-window w <= 8 2-opt segment reversal, first-improvement,
          at most T_core <= 5 passes).
  Step 2: Concentric shell ordering via BFS over C union W from Q* (and per-component
          clique cores for disconnected components), with dynamic in-shell priority
          (overlap saturation sat_C(u), placed shared-vertex weight sum, face area A_u).
  Step 3: Minimum-delta J_vis feasible-layer assignment + free-edge refinement
          (single-coordinate descent and free-component block shifts).

Supports both a pure-Python/Shapely fallback evaluator for Omega_asym and external
table injection so core-solver (native C++17 SearchInputV4) can share precomputed
canopy area tables directly.
"""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass
import heapq
import math
import time
from typing import Any

import numpy as np
import shapely
from shapely import STRtree
from shapely.affinity import affine_transform
from shapely.geometry import Point

from solve_layers_compact import (
    AREA_TOLERANCE,
    IMPROVEMENT_TOLERANCE,
    PROJ_AREA_EPS,
    PROJ_AZIMUTHS_2AXIS,
    PROJ_ELEVATION,
    _extract_normalized_faces,
    clique_witness,
    compact,
    extract_face_geometry,
    extract_overlaps_strtree,
)
from solve_layers_tree import Problem, prepare_problem

CLIQUE_MODES = ("auto", "witness", "exact")
PENETRATION_MODES = ("inclusive", "strict")


@dataclass(frozen=True)
class CliqueCoreShellConfig:
    """Configuration for Clique-Core & Shell Layering and J_vis evaluation."""

    alpha: float = 0.25
    gamma: float = 0.25
    lam: float = 1.0
    mu: float = 0.5
    eta: float = 0.0
    reg: float = 1e-5
    penetration_mode: str = "inclusive"
    kappa_prune_eps: float = 0.05
    clique_mode: str = "auto"
    exact_max_edges: int = 200
    exact_max_overlaps: int = 500
    core_max_passes: int = 5
    core_2opt_window: int = 8
    enable_core_local_search: bool = True
    refine_free_edges: bool = True
    layer_cap: int | None = None
    z_step_ratio: float = 0.01

    def __post_init__(self) -> None:
        if self.penetration_mode not in PENETRATION_MODES:
            raise ValueError(f"Unknown penetration_mode: {self.penetration_mode!r}")
        if self.clique_mode not in CLIQUE_MODES:
            raise ValueError(f"Unknown clique_mode: {self.clique_mode!r}")
        for name in ("alpha", "gamma", "lam", "mu", "eta", "reg", "kappa_prune_eps"):
            val = getattr(self, name)
            if not math.isfinite(val) or val < 0.0:
                raise ValueError(f"{name} must be finite and nonnegative, got {val!r}")
        if type(self.exact_max_edges) is not int or self.exact_max_edges < 0:
            raise ValueError("exact_max_edges must be a nonnegative integer.")
        if type(self.exact_max_overlaps) is not int or self.exact_max_overlaps < 0:
            raise ValueError("exact_max_overlaps must be a nonnegative integer.")
        if type(self.core_max_passes) is not int or self.core_max_passes < 0:
            raise ValueError("core_max_passes must be a nonnegative integer.")
        if type(self.core_2opt_window) is not int or self.core_2opt_window < 2:
            raise ValueError("core_2opt_window must be an integer >= 2.")
        if self.layer_cap is not None and (type(self.layer_cap) is not int or self.layer_cap < 1):
            raise ValueError("layer_cap must be a positive integer or None.")
        if not math.isfinite(self.z_step_ratio) or self.z_step_ratio <= 0.0:
            raise ValueError("z_step_ratio must be finite and strictly positive.")


@dataclass(frozen=True)
class CanopyTable:
    """CSR-indexed 4-direction folded oblique intersection area table for Omega_asym.

    For each row r representing an unordered pair (pair_a[r], pair_b[r]) with
    pair_a[r] < pair_b[r]:
      - area_table[r, d] = bar_I_{a,b}(d), d = |z_a - z_b| in [0, cap - 1]
      - c_pos[r] = c(a -> b), inv_area_b[r] = 1 / A_b^{proj}, w_pos[r] = c_pos[r] * inv_area_b[r]
      - c_neg[r] = c(b -> a), inv_area_a[r] = 1 / A_a^{proj}, w_neg[r] = c_neg[r] * inv_area_a[r]
    """

    n: int
    cap: int
    pair_a: np.ndarray
    pair_b: np.ndarray
    area_table: np.ndarray
    w_pos: np.ndarray
    w_neg: np.ndarray
    c_pos: np.ndarray
    c_neg: np.ndarray
    inv_area_a: np.ndarray
    inv_area_b: np.ndarray
    eta: float
    mu: float
    adj_offsets: np.ndarray
    adj_neighbors: np.ndarray
    adj_row: np.ndarray
    adj_is_left: np.ndarray
    adj_slices: tuple[tuple[np.ndarray, np.ndarray, np.ndarray], ...]
    source: str = "python_fallback"


def _build_canopy_csr(
    n: int,
    pair_a: np.ndarray,
    pair_b: np.ndarray,
) -> tuple[
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    tuple[tuple[np.ndarray, np.ndarray, np.ndarray], ...],
]:
    if not len(pair_a):
        empty_i32 = np.empty(0, dtype=np.int32)
        offsets = np.zeros(n + 1, dtype=np.int32)
        slices = tuple((empty_i32, empty_i32, empty_i32) for _ in range(n))
        return offsets, empty_i32, empty_i32, empty_i32, slices

    deg = np.bincount(pair_a, minlength=n) + np.bincount(pair_b, minlength=n)
    offsets = np.zeros(n + 1, dtype=np.int32)
    np.cumsum(deg, out=offsets[1:])
    total = int(offsets[-1])
    neighbors = np.empty(total, dtype=np.int32)
    rows = np.empty(total, dtype=np.int32)
    is_left = np.empty(total, dtype=np.int32)
    cursor = offsets[:-1].copy()
    for r, (ea, eb) in enumerate(zip(pair_a.tolist(), pair_b.tolist(), strict=True)):
        pa = int(cursor[ea])
        neighbors[pa] = eb
        rows[pa] = r
        is_left[pa] = 1
        cursor[ea] = pa + 1
        pb = int(cursor[eb])
        neighbors[pb] = ea
        rows[pb] = r
        is_left[pb] = 0
        cursor[eb] = pb + 1
    slices = tuple(
        (
            neighbors[offsets[i] : offsets[i + 1]],
            rows[offsets[i] : offsets[i + 1]],
            is_left[offsets[i] : offsets[i + 1]],
        )
        for i in range(n)
    )
    return offsets, neighbors, rows, is_left, slices


def empty_canopy_table(
    n: int,
    cap: int = 1,
    *,
    mu: float = 0.5,
    eta: float = 0.0,
    source: str = "disabled",
) -> CanopyTable:
    """Create an empty CanopyTable for n hyperedges."""
    cap_safe = max(1, int(cap))
    empty_i64 = np.empty(0, dtype=np.int64)
    empty_f64 = np.empty(0, dtype=np.float64)
    offsets, nbrs, rows, is_left, slices = _build_canopy_csr(n, empty_i64, empty_i64)
    return CanopyTable(
        n=n,
        cap=cap_safe,
        pair_a=empty_i64,
        pair_b=empty_i64,
        area_table=np.zeros((0, cap_safe), dtype=np.float64),
        w_pos=empty_f64,
        w_neg=empty_f64,
        c_pos=empty_f64,
        c_neg=empty_f64,
        inv_area_a=empty_f64,
        inv_area_b=empty_f64,
        eta=float(eta),
        mu=float(mu),
        adj_offsets=offsets,
        adj_neighbors=nbrs,
        adj_row=rows,
        adj_is_left=is_left,
        adj_slices=slices,
        source=source,
    )


def _oblique_area_table_for_azimuth(
    faces: list[tuple[int, Any]],
    face_norm_areas: np.ndarray,
    weights: np.ndarray,
    cap: int,
    azimuth: float,
    mu: float,
    kappa_prune_eps: float,
    *,
    z_step_ratio: float = 0.01,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute exact oblique intersection area table I_theta(a, b, dz) in pure Python/Shapely."""
    n_faces = len(faces)
    width = max(1, 2 * cap - 1)
    if n_faces < 2 or cap < 1:
        empty = np.empty(0, dtype=np.int64)
        return empty, empty, np.zeros((0, width), dtype=np.float64)

    yaw = math.radians(azimuth)
    pitch = math.radians(PROJ_ELEVATION)
    sin_p = math.sin(pitch)
    z_step_norm = math.cos(pitch) * float(z_step_ratio)
    a_coef, b_coef = -math.sin(yaw), math.cos(yaw)
    d_coef, e_coef = -math.cos(yaw) * sin_p, -math.sin(yaw) * sin_p

    base_polys = [
        affine_transform(poly, [a_coef, b_coef, d_coef, e_coef, 0.0, 0.0])
        for _, poly in faces
    ]
    bounds = np.array([poly.bounds for poly in base_polys], dtype=np.float64)
    face_eids = np.array([eid for eid, _ in faces], dtype=np.int64)

    max_shift = max(0, cap - 1) * z_step_norm
    boxes = shapely.box(
        bounds[:, 0],
        bounds[:, 1] - max_shift,
        bounds[:, 2],
        bounds[:, 3] + max_shift,
    )
    left, right = STRtree(base_polys).query(boxes)
    order_mask = left < right
    left, right = left[order_mask], right[order_mask]
    if not len(left):
        empty = np.empty(0, dtype=np.int64)
        return empty, empty, np.zeros((0, width), dtype=np.float64)

    ea = face_eids[left]
    eb = face_eids[right]
    nonshare = weights[ea, eb] == 0.0
    if mu > 0.0:
        area_a = face_norm_areas[left]
        area_b = face_norm_areas[right]
        kappa_ab = np.maximum(0.0, 1.0 - area_b / area_a)
        kappa_ba = np.maximum(0.0, 1.0 - area_a / area_b)
        shared_keep = (~nonshare) & (np.maximum(kappa_ab, kappa_ba) >= kappa_prune_eps)
        keep = nonshare | shared_keep
    else:
        keep = nonshare

    cand_l = left[keep]
    cand_r = right[keep]
    if not len(cand_l):
        empty = np.empty(0, dtype=np.int64)
        return empty, empty, np.zeros((0, width), dtype=np.float64)

    shapes = np.asarray(base_polys, dtype=object)
    out = np.zeros((len(cand_l), width), dtype=np.float64)
    v_min, v_max = bounds[:, 1], bounds[:, 3]
    for dz in range(-(cap - 1), cap):
        sh = dz * z_step_norm
        mask = (v_min[cand_l] + sh <= v_max[cand_r]) & (v_min[cand_r] <= v_max[cand_l] + sh)
        rows = np.flatnonzero(mask)
        if not len(rows):
            continue
        shifted = shapely.transform(shapes[cand_l[rows]], lambda c, s=sh: c + np.array([0.0, s]))
        hits = shapely.intersects(shifted, shapes[cand_r[rows]])
        if np.any(hits):
            hit_rows = rows[hits]
            inter = shapely.intersection(shifted[hits], shapes[cand_r[hit_rows]])
            areas = shapely.area(inter)
            areas = np.where(areas > PROJ_AREA_EPS, areas, 0.0)
            out[hit_rows, dz + (cap - 1)] = areas

    ea_out = face_eids[cand_l]
    eb_out = face_eids[cand_r]
    # Canonicalize so pair_a < pair_b (flip dz axis if ea_out > eb_out).
    flip = ea_out > eb_out
    if np.any(flip):
        ea_fixed = np.where(flip, eb_out, ea_out)
        eb_fixed = np.where(flip, ea_out, eb_out)
        out[flip] = out[flip, ::-1]
        ea_out, eb_out = ea_fixed, eb_fixed
    return ea_out, eb_out, out


def build_canopy_table(
    problem: Problem,
    cap: int,
    *,
    mu: float = 0.5,
    eta: float = 0.0,
    kappa_prune_eps: float = 0.05,
    z_step_ratio: float = 0.01,
) -> CanopyTable:
    """Build 2-axis 180-deg folded asymmetric canopy area table in pure Python/Shapely.

    Follows research_plan_revision.md §2.1:
      - Normalized coordinates matching solve_layers_compact._extract_normalized_faces
      - Exact Jacobian-normalized projected area A_v^{proj} = A_v^{norm} * sin(35 deg)
      - 2-axis 180-deg reflection folding over {45, 135} -> 4-dir mean bar_I_{ij}(d)
      - Asymmetric coefficients c(u -> v): 1 if W_uv == 0 else mu * max(0, 1 - A_v / A_u)
      - Shared pairs with max(kappa(i->j), kappa(j->i)) < kappa_prune_eps are pruned
    """
    n = problem.n
    cap_int = max(1, int(cap))
    faces = _extract_normalized_faces(problem.data)
    if len(faces) < 2 or cap_int <= 1:
        return empty_canopy_table(n, cap_int, mu=mu, eta=eta, source="python_fallback")

    sin_pitch = math.sin(math.radians(PROJ_ELEVATION))
    face_norm_areas = np.array([float(poly.area) for _, poly in faces], dtype=np.float64)
    norm_area_by_edge = np.zeros(n, dtype=np.float64)
    for (eid, _), area in zip(faces, face_norm_areas.tolist(), strict=True):
        norm_area_by_edge[eid] = area
    proj_area_by_edge = norm_area_by_edge * sin_pitch

    a45, b45, t45 = _oblique_area_table_for_azimuth(
        faces, face_norm_areas, problem.weights, cap_int,
        PROJ_AZIMUTHS_2AXIS[0], mu, kappa_prune_eps, z_step_ratio=z_step_ratio,
    )
    a135, b135, t135 = _oblique_area_table_for_azimuth(
        faces, face_norm_areas, problem.weights, cap_int,
        PROJ_AZIMUTHS_2AXIS[1], mu, kappa_prune_eps, z_step_ratio=z_step_ratio,
    )

    mid = cap_int - 1
    f45 = 0.25 * (t45[:, mid:] + t45[:, mid::-1])
    f135 = 0.25 * (t135[:, mid:] + t135[:, mid::-1])
    keep45 = (f45 > PROJ_AREA_EPS).any(axis=1)
    keep135 = (f135 > PROJ_AREA_EPS).any(axis=1)
    a45, b45, f45 = a45[keep45], b45[keep45], f45[keep45]
    a135, b135, f135 = a135[keep135], b135[keep135], f135[keep135]

    if not len(a45) and not len(a135):
        return empty_canopy_table(n, cap_int, mu=mu, eta=eta, source="python_fallback")

    k45 = a45 * n + b45
    k135 = a135 * n + b135
    keys = np.union1d(k45, k135)
    area_table = np.zeros((len(keys), cap_int), dtype=np.float64)
    if len(k45):
        pos45 = np.searchsorted(keys, k45)
        area_table[pos45] += f45
    if len(k135):
        pos135 = np.searchsorted(keys, k135)
        area_table[pos135] += f135

    pair_a = np.ascontiguousarray(keys // n, dtype=np.int64)
    pair_b = np.ascontiguousarray(keys % n, dtype=np.int64)

    # Keep only pairs with nonzero area for some d >= 1 (z_a == z_b has 0 contribution).
    keep_nz = (area_table[:, 1:] > PROJ_AREA_EPS).any(axis=1)
    if not np.any(keep_nz):
        return empty_canopy_table(n, cap_int, mu=mu, eta=eta, source="python_fallback")
    pair_a = pair_a[keep_nz]
    pair_b = pair_b[keep_nz]
    area_table = np.ascontiguousarray(area_table[keep_nz], dtype=np.float64)

    area_a = norm_area_by_edge[pair_a]
    area_b = norm_area_by_edge[pair_b]
    inv_area_a = np.ascontiguousarray(1.0 / proj_area_by_edge[pair_a], dtype=np.float64)
    inv_area_b = np.ascontiguousarray(1.0 / proj_area_by_edge[pair_b], dtype=np.float64)

    nonshare = problem.weights[pair_a, pair_b] == 0.0
    kappa_pos = np.maximum(0.0, 1.0 - area_b / area_a)
    kappa_neg = np.maximum(0.0, 1.0 - area_a / area_b)
    c_pos = np.ascontiguousarray(np.where(nonshare, 1.0, mu * kappa_pos), dtype=np.float64)
    c_neg = np.ascontiguousarray(np.where(nonshare, 1.0, mu * kappa_neg), dtype=np.float64)
    w_pos = np.ascontiguousarray(c_pos * inv_area_b, dtype=np.float64)
    w_neg = np.ascontiguousarray(c_neg * inv_area_a, dtype=np.float64)

    offsets, nbrs, rows, is_left, slices = _build_canopy_csr(n, pair_a, pair_b)
    return CanopyTable(
        n=n,
        cap=cap_int,
        pair_a=pair_a,
        pair_b=pair_b,
        area_table=area_table,
        w_pos=w_pos,
        w_neg=w_neg,
        c_pos=c_pos,
        c_neg=c_neg,
        inv_area_a=inv_area_a,
        inv_area_b=inv_area_b,
        eta=float(eta),
        mu=float(mu),
        adj_offsets=offsets,
        adj_neighbors=nbrs,
        adj_row=rows,
        adj_is_left=is_left,
        adj_slices=slices,
        source="python_fallback",
    )


def _get_field(obj: Any, names: tuple[str, ...], default: Any = None) -> Any:
    if isinstance(obj, dict):
        for name in names:
            if name in obj and obj[name] is not None:
                return obj[name]
        return default
    for name in names:
        if hasattr(obj, name):
            val = getattr(obj, name)
            if val is not None:
                return val
    return default


def coerce_canopy_table(
    external: Any,
    problem: Problem,
    *,
    mu: float = 0.5,
    eta: float = 0.0,
) -> CanopyTable:
    """Adapt an externally supplied CanopyTable, dict, or Objective-like object.

    Accepts:
      - CanopyTable instance directly (overrides eta if different)
      - dict / object carrying (pair_a, pair_b, area_table) or
        (canopy_a, canopy_b, canopy_table) and either (w_pos, w_neg) or
        (c_pos, c_neg, inv_area_a, inv_area_b / proj_areas).
    """
    if isinstance(external, CanopyTable):
        if external.n != problem.n:
            raise ValueError(f"Injected CanopyTable.n={external.n} != problem.n={problem.n}")
        if external.eta == float(eta) and external.source == "injected":
            return external
        return CanopyTable(
            n=external.n,
            cap=external.cap,
            pair_a=external.pair_a,
            pair_b=external.pair_b,
            area_table=external.area_table,
            w_pos=external.w_pos,
            w_neg=external.w_neg,
            c_pos=external.c_pos,
            c_neg=external.c_neg,
            inv_area_a=external.inv_area_a,
            inv_area_b=external.inv_area_b,
            eta=float(eta),
            mu=float(mu),
            adj_offsets=external.adj_offsets,
            adj_neighbors=external.adj_neighbors,
            adj_row=external.adj_row,
            adj_is_left=external.adj_is_left,
            adj_slices=external.adj_slices,
            source="injected",
        )

    pair_a_raw = _get_field(external, ("pair_a", "canopy_a", "a", "left"))
    pair_b_raw = _get_field(external, ("pair_b", "canopy_b", "b", "right"))
    area_raw = _get_field(external, ("area_table", "canopy_table", "canopy_area_table", "bar_I", "table"))
    if pair_a_raw is None or pair_b_raw is None or area_raw is None:
        raise TypeError(
            "External canopy_table must be a CanopyTable, dict, or object with "
            "(pair_a/canopy_a, pair_b/canopy_b, area_table/canopy_table)."
        )

    pair_a = np.ascontiguousarray(pair_a_raw, dtype=np.int64)
    pair_b = np.ascontiguousarray(pair_b_raw, dtype=np.int64)
    area_table = np.ascontiguousarray(area_raw, dtype=np.float64)
    if area_table.ndim != 2 or len(pair_a) != len(pair_b) or area_table.shape[0] != len(pair_a):
        raise ValueError("Injected canopy table shapes are inconsistent.")
    cap_int = max(1, int(area_table.shape[1]))

    if not len(pair_a):
        return empty_canopy_table(problem.n, cap_int, mu=mu, eta=eta, source="injected")

    # Canonicalize so pair_a < pair_b.
    w_pos_raw = _get_field(external, ("w_pos", "canopy_w_pos", "weight_pos"))
    w_neg_raw = _get_field(external, ("w_neg", "canopy_w_neg", "weight_neg"))
    c_pos_raw = _get_field(external, ("c_pos", "canopy_c_pos"))
    c_neg_raw = _get_field(external, ("c_neg", "canopy_c_neg"))
    inv_a_raw = _get_field(external, ("inv_area_a", "canopy_inv_area_a"))
    inv_b_raw = _get_field(external, ("inv_area_b", "canopy_inv_area_b"))
    proj_areas_raw = _get_field(external, ("proj_areas", "canopy_proj_areas"))

    need_areas = inv_a_raw is None or inv_b_raw is None or c_pos_raw is None or c_neg_raw is None
    if need_areas and (proj_areas_raw is None or c_pos_raw is None or c_neg_raw is None):
        faces = _extract_normalized_faces(problem.data)
        sin_pitch = math.sin(math.radians(PROJ_ELEVATION))
        norm_areas = np.zeros(problem.n, dtype=np.float64)
        for eid, poly in faces:
            norm_areas[eid] = float(poly.area)
        computed_proj = norm_areas * sin_pitch
    else:
        norm_areas = None
        computed_proj = None

    if proj_areas_raw is not None:
        proj_arr = np.asarray(proj_areas_raw, dtype=np.float64)
        inv_a = 1.0 / proj_arr[pair_a] if inv_a_raw is None else np.asarray(inv_a_raw, dtype=np.float64)
        inv_b = 1.0 / proj_arr[pair_b] if inv_b_raw is None else np.asarray(inv_b_raw, dtype=np.float64)
    elif inv_a_raw is not None and inv_b_raw is not None:
        inv_a = np.asarray(inv_a_raw, dtype=np.float64)
        inv_b = np.asarray(inv_b_raw, dtype=np.float64)
    else:
        assert computed_proj is not None
        inv_a = 1.0 / computed_proj[pair_a]
        inv_b = 1.0 / computed_proj[pair_b]

    if c_pos_raw is not None and c_neg_raw is not None:
        c_pos = np.asarray(c_pos_raw, dtype=np.float64)
        c_neg = np.asarray(c_neg_raw, dtype=np.float64)
    elif w_pos_raw is not None and w_neg_raw is not None:
        w_pos_tmp = np.asarray(w_pos_raw, dtype=np.float64)
        w_neg_tmp = np.asarray(w_neg_raw, dtype=np.float64)
        c_pos = w_pos_tmp / inv_b
        c_neg = w_neg_tmp / inv_a
    else:
        assert norm_areas is not None
        aa = norm_areas[pair_a]
        ab = norm_areas[pair_b]
        nonshare = problem.weights[pair_a, pair_b] == 0.0
        c_pos = np.where(nonshare, 1.0, mu * np.maximum(0.0, 1.0 - ab / aa))
        c_neg = np.where(nonshare, 1.0, mu * np.maximum(0.0, 1.0 - aa / ab))

    w_pos = (
        np.asarray(w_pos_raw, dtype=np.float64)
        if w_pos_raw is not None
        else c_pos * inv_b
    )
    w_neg = (
        np.asarray(w_neg_raw, dtype=np.float64)
        if w_neg_raw is not None
        else c_neg * inv_a
    )

    flip = pair_a > pair_b
    if np.any(flip):
        pair_a, pair_b = np.where(flip, pair_b, pair_a), np.where(flip, pair_a, pair_b)
        w_pos, w_neg = np.where(flip, w_neg, w_pos), np.where(flip, w_pos, w_neg)
        c_pos, c_neg = np.where(flip, c_neg, c_pos), np.where(flip, c_pos, c_neg)
        inv_a, inv_b = np.where(flip, inv_b, inv_a), np.where(flip, inv_a, inv_b)

    pair_a = np.ascontiguousarray(pair_a, dtype=np.int64)
    pair_b = np.ascontiguousarray(pair_b, dtype=np.int64)
    w_pos = np.ascontiguousarray(w_pos, dtype=np.float64)
    w_neg = np.ascontiguousarray(w_neg, dtype=np.float64)
    c_pos = np.ascontiguousarray(c_pos, dtype=np.float64)
    c_neg = np.ascontiguousarray(c_neg, dtype=np.float64)
    inv_a = np.ascontiguousarray(inv_a, dtype=np.float64)
    inv_b = np.ascontiguousarray(inv_b, dtype=np.float64)

    offsets, nbrs, rows, is_left, slices = _build_canopy_csr(problem.n, pair_a, pair_b)
    return CanopyTable(
        n=problem.n,
        cap=cap_int,
        pair_a=pair_a,
        pair_b=pair_b,
        area_table=area_table,
        w_pos=w_pos,
        w_neg=w_neg,
        c_pos=c_pos,
        c_neg=c_neg,
        inv_area_a=inv_a,
        inv_area_b=inv_b,
        eta=float(eta),
        mu=float(mu),
        adj_offsets=offsets,
        adj_neighbors=nbrs,
        adj_row=rows,
        adj_is_left=is_left,
        adj_slices=slices,
        source="injected",
    )


def _pair_canopy_cost_scalar(
    table: CanopyTable,
    row_idx: int,
    is_left: int,
    z_u: int,
    z_v: int,
) -> float:
    """Return Omega_asym contribution for one table pair given layers (z_u, z_v)."""
    if z_u == z_v:
        return 0.0
    d = abs(z_u - z_v)
    if d >= table.cap:
        return 0.0
    area = float(table.area_table[row_idx, d])
    if area <= 0.0:
        return 0.0
    a_above_b = (z_u > z_v) if is_left else (z_u < z_v)
    eta = table.eta
    if eta == 0.0:
        return float(table.w_pos[row_idx] * area) if a_above_b else float(table.w_neg[row_idx] * area)
    if a_above_b:
        rho = area * float(table.inv_area_b[row_idx])
        return float(table.c_pos[row_idx]) * (rho + eta * rho * rho)
    rho = area * float(table.inv_area_a[row_idx])
    return float(table.c_neg[row_idx]) * (rho + eta * rho * rho)


def _vectorized_canopy_costs(
    table: CanopyTable,
    rows: np.ndarray,
    is_left: np.ndarray,
    targets: np.ndarray,
    nb_layers: np.ndarray,
) -> np.ndarray:
    """Evaluate sum of Omega_asym contributions for each candidate target layer.

    Args:
      rows: shape (M,) row indices in table
      is_left: shape (M,) 1 if moving edge is pair_a[r], 0 if pair_b[r]
      targets: shape (L,) candidate integer layers
      nb_layers: shape (M,) fixed integer layers of neighbors
    Returns:
      costs: float64 array of shape (L,)
    """
    n_targets = len(targets)
    if not len(rows) or not n_targets:
        return np.zeros(n_targets, dtype=np.float64)

    diff = targets[:, None] - nb_layers[None, :]  # (L, M)
    d = np.abs(diff)
    in_bounds = (diff != 0) & (d < table.cap)
    d_safe = np.minimum(d, table.cap - 1)
    areas = table.area_table[rows[None, :], d_safe]
    areas = np.where(in_bounds, areas, 0.0)

    is_l_bool = (is_left > 0)[None, :]
    a_above_b = np.where(is_l_bool, diff > 0, diff < 0)

    if table.eta == 0.0:
        w = np.where(a_above_b, table.w_pos[rows][None, :], table.w_neg[rows][None, :])
        contrib = np.where(in_bounds, w * areas, 0.0)
        return contrib.sum(axis=1)

    inv_area = np.where(a_above_b, table.inv_area_b[rows][None, :], table.inv_area_a[rows][None, :])
    c_coef = np.where(a_above_b, table.c_pos[rows][None, :], table.c_neg[rows][None, :])
    rho = areas * inv_area
    contrib = np.where(in_bounds, c_coef * (rho + table.eta * rho * rho), 0.0)
    return contrib.sum(axis=1)


class JVisEvaluator:
    """Exact evaluator and free-edge delta calculator for J_vis."""

    def __init__(
        self,
        problem: Problem,
        config: CliqueCoreShellConfig,
        *,
        canopy_table: CanopyTable | None = None,
        face_areas: np.ndarray | None = None,
        table_cap: int | None = None,
    ) -> None:
        self.problem = problem
        self.config = config
        self.n = problem.n
        self.penetration_mode = config.penetration_mode
        self.strict_pen = self.penetration_mode == "strict"

        # Shared-vertex incidence structures (matching solve_layers_compact.Objective).
        node_indices = {node["id"]: i for i, node in enumerate(problem.data["nodes"])}
        incident: list[list[int]] = [[] for _ in node_indices]
        for edge_index, edge in enumerate(problem.data["hyperedges"]):
            for node_id in set(edge["nodes"]):
                incident[node_indices[node_id]].append(edge_index)
        self.incident = tuple(tuple(edges) for edges in incident)
        self.degrees = np.array([len(edges) for edges in self.incident], dtype=np.int64)
        self.shared_vertices = np.flatnonzero(self.degrees >= 2)
        groups = [self.incident[int(index)] for index in self.shared_vertices]
        self.shared_groups = tuple(groups)
        self.shared_degrees = self.degrees[self.shared_vertices]
        if groups:
            self.incidence_edges = np.fromiter(
                (edge for group in groups for edge in group), dtype=np.int64,
            )
            self.group_offsets = np.cumsum(self.shared_degrees) - self.shared_degrees
        else:
            self.incidence_edges = np.empty(0, dtype=np.int64)
            self.group_offsets = np.empty(0, dtype=np.int64)

        # Edge -> shared vertex group indices (for incremental partial evaluation).
        edge_to_vgroups: list[list[int]] = [[] for _ in range(self.n)]
        for g_idx, group in enumerate(self.shared_groups):
            for edge in group:
                edge_to_vgroups[edge].append(g_idx)
        self.edge_to_shared_groups = tuple(tuple(lst) for lst in edge_to_vgroups)

        # Quadratic F_scaled structures.
        pair_weights = problem.weights[problem.pair_i, problem.pair_j]
        active = pair_weights > 0
        self.pair_weights = pair_weights[active]
        self.left = problem.pair_i[active]
        self.right = problem.pair_j[active]
        self.quadratic_factor = 2.0 * problem.scale * config.alpha

        # Sparse W-adjacency lists per edge.
        w_adj: list[list[tuple[int, float]]] = [[] for _ in range(self.n)]
        for i, j, w in zip(self.left.tolist(), self.right.tolist(), self.pair_weights.tolist(), strict=True):
            w_adj[i].append((j, float(w)))
            w_adj[j].append((i, float(w)))
        self.w_adj = tuple(tuple(row) for row in w_adj)
        self.shared_weight_per_edge = np.array(
            [sum(w for _, w in row) for row in self.w_adj], dtype=np.float64,
        )

        # Face geometry and non-member penetration structures N(v).
        extracted_areas, valid_faces = extract_face_geometry(problem.data)
        self.face_areas = (
            np.asarray(face_areas, dtype=np.float64)
            if face_areas is not None
            else extracted_areas
        )
        pen_groups: list[int] = []
        pen_inc_lists: list[tuple[int, ...]] = []
        pen_nm_lists: list[tuple[int, ...]] = []
        if valid_faces and len(self.shared_vertices):
            tree = STRtree([poly for _, poly in valid_faces])
            nodes = problem.data["nodes"]
            for group_pos, node_idx in enumerate(self.shared_vertices.tolist()):
                node = nodes[node_idx]
                inc_set = set(self.incident[node_idx])
                hits = tree.query(Point(float(node["x"]), float(node["y"])), predicate="within")
                nonmembers = sorted(
                    valid_faces[int(pos)][0]
                    for pos in hits
                    if valid_faces[int(pos)][0] not in inc_set
                )
                if nonmembers:
                    pen_groups.append(group_pos)
                    pen_inc_lists.append(self.incident[node_idx])
                    pen_nm_lists.append(tuple(nonmembers))

        self.penetration_groups = np.array(pen_groups, dtype=np.int64)
        self.pen_inc_lists = tuple(pen_inc_lists)
        self.pen_nm_lists = tuple(pen_nm_lists)
        if pen_nm_lists:
            lengths = np.array([len(nm) for nm in pen_nm_lists], dtype=np.int64)
            self.pen_group_pos = np.repeat(np.arange(len(pen_nm_lists), dtype=np.int64), lengths)
            self.pen_nonmember_edges = np.fromiter(
                (edge for nm in pen_nm_lists for edge in nm), dtype=np.int64,
            )
        else:
            self.pen_group_pos = np.empty(0, dtype=np.int64)
            self.pen_nonmember_edges = np.empty(0, dtype=np.int64)

        edge_pen_inc_idx: list[list[int]] = [[] for _ in range(self.n)]
        edge_pen_nm_idx: list[list[int]] = [[] for _ in range(self.n)]
        for p_idx, (inc_t, nm_t) in enumerate(zip(self.pen_inc_lists, self.pen_nm_lists, strict=True)):
            for e in inc_t:
                edge_pen_inc_idx[e].append(p_idx)
            for e in nm_t:
                edge_pen_nm_idx[e].append(p_idx)
        self.edge_pen_inc_idx = tuple(tuple(x) for x in edge_pen_inc_idx)
        self.edge_pen_nm_idx = tuple(tuple(x) for x in edge_pen_nm_idx)

        # Free edges and free components (matching solve_layers_compact.Objective).
        self.constrained = tuple(i for i, nbrs in enumerate(problem.adjacency) if nbrs)
        self.free_components = self._build_free_components()
        self.coordinate_groups: list[list[np.ndarray]] = [[] for _ in range(self.n)]
        for group in self.shared_groups:
            for edge in group:
                others = np.array([m for m in group if m != edge], dtype=np.int64)
                self.coordinate_groups[edge].append(others)

        self.pen_incident_updates: list[list[tuple[np.ndarray, np.ndarray]]] = [[] for _ in range(self.n)]
        self.pen_nonmember_updates: list[list[np.ndarray]] = [[] for _ in range(self.n)]
        for inc_t, nm_t in zip(self.pen_inc_lists, self.pen_nm_lists, strict=True):
            nm_arr = np.array(nm_t, dtype=np.int64)
            inc_arr = np.array(inc_t, dtype=np.int64)
            for e in inc_t:
                others = np.array([m for m in inc_t if m != e], dtype=np.int64)
                self.pen_incident_updates[e].append((others, nm_arr))
            for e in nm_t:
                self.pen_nonmember_updates[e].append(inc_arr)

        # Canopy table setup (external injection or pure-Python fallback).
        t0 = time.perf_counter()
        if config.lam <= 0.0:
            self.canopy_table = empty_canopy_table(
                self.n, max(1, table_cap or 1), mu=config.mu, eta=config.eta, source="disabled",
            )
        elif canopy_table is not None:
            self.canopy_table = coerce_canopy_table(
                canopy_table, problem, mu=config.mu, eta=config.eta,
            )
        else:
            init_cap = self._estimate_initial_cap(table_cap)
            self.canopy_table = build_canopy_table(
                problem,
                init_cap,
                mu=config.mu,
                eta=config.eta,
                kappa_prune_eps=config.kappa_prune_eps,
                z_step_ratio=config.z_step_ratio,
            )
        self.canopy_build_seconds = time.perf_counter() - t0
        self._component_records = self._build_component_records()

    def _estimate_initial_cap(self, hint: int | None) -> int:
        if hint is not None:
            return min(self.n, max(1, int(hint)))
        if self.config.layer_cap is not None:
            return min(self.n, max(1, int(self.config.layer_cap)))
        if not self.problem.overlaps:
            return 1
        max_deg = max(len(nbrs) for nbrs in self.problem.adjacency)
        return min(self.n, max(2, max_deg + 1))

    def ensure_canopy_cap(self, required_cap: int) -> None:
        """Expand fallback CanopyTable if layer count exceeds precomputed width."""
        if (
            self.config.lam <= 0.0
            or required_cap <= self.canopy_table.cap
            or self.canopy_table.source != "python_fallback"
        ):
            return
        new_cap = min(self.n, max(required_cap, self.canopy_table.cap * 2))
        if new_cap <= self.canopy_table.cap:
            return
        t0 = time.perf_counter()
        self.canopy_table = build_canopy_table(
            self.problem,
            new_cap,
            mu=self.config.mu,
            eta=self.config.eta,
            kappa_prune_eps=self.config.kappa_prune_eps,
            z_step_ratio=self.config.z_step_ratio,
        )
        self.canopy_build_seconds += time.perf_counter() - t0
        for rec in self._component_records:
            self._populate_comp_canopy_records(rec)

    def _build_free_components(self) -> tuple[tuple[int, ...], ...]:
        remaining = set(range(self.n)).difference(self.constrained)
        components: list[tuple[int, ...]] = []
        while remaining:
            first = min(remaining)
            remaining.remove(first)
            comp = [first]
            for edge in comp:
                nbrs = [nb for nb, _ in self.w_adj[edge] if nb in remaining]
                nbrs.sort()
                comp.extend(nbrs)
                remaining.difference_update(nbrs)
            components.append(tuple(sorted(comp)))
        return tuple(components)

    def _populate_comp_canopy_records(self, rec: dict) -> None:
        table = self.canopy_table
        if self.config.lam <= 0.0 or not len(table.pair_a):
            empty = np.empty(0, dtype=np.int64)
            rec["canopy_int"] = (empty, empty, empty, empty)
            rec["canopy_ext"] = (empty, empty, empty, empty)
            return
        comp_set = set(rec["comp"].tolist())
        int_u, int_v, int_r, int_l = [], [], [], []
        ext_u, ext_v, ext_r, ext_l = [], [], [], []
        for u in rec["comp"].tolist():
            nbrs, rows, is_l = table.adj_slices[u]
            for nb, r, isl in zip(nbrs.tolist(), rows.tolist(), is_l.tolist(), strict=True):
                if nb in comp_set:
                    if u < nb:
                        int_u.append(u)
                        int_v.append(nb)
                        int_r.append(r)
                        int_l.append(isl)
                else:
                    ext_u.append(u)
                    ext_v.append(nb)
                    ext_r.append(r)
                    ext_l.append(isl)
        rec["canopy_int"] = (
            np.array(int_u, dtype=np.int64),
            np.array(int_v, dtype=np.int64),
            np.array(int_r, dtype=np.int64),
            np.array(int_l, dtype=np.int64),
        )
        rec["canopy_ext"] = (
            np.array(ext_u, dtype=np.int64),
            np.array(ext_v, dtype=np.int64),
            np.array(ext_r, dtype=np.int64),
            np.array(ext_l, dtype=np.int64),
        )

    def _build_component_records(self) -> tuple[dict, ...]:
        records: list[dict] = []
        weights = self.problem.weights
        reg = self.config.reg
        n = self.n
        for comp in self.free_components:
            if len(comp) < 2:
                continue
            comp_arr = np.array(comp, dtype=np.int64)
            comp_set = set(comp)
            shared_groups = []
            for group in self.shared_groups:
                if any(edge in comp_set for edge in group):
                    ext = np.array([e for e in group if e not in comp_set], dtype=np.int64)
                    comp_in = np.array([e for e in group if e in comp_set], dtype=np.int64)
                    shared_groups.append((comp_in, ext, len(group)))
            int_l, int_r, int_w = [], [], []
            for idx, u in enumerate(comp):
                for v in comp[idx + 1 :]:
                    w = float(weights[u, v])
                    if w > 0.0:
                        int_l.append(u)
                        int_r.append(v)
                        int_w.append(w)
            ext_edges, ext_nbrs, ext_ws = [], [], []
            ext_w_per_edge = []
            ext_shared_weight = 0.0
            for edge in comp:
                e_ext_w = 0.0
                for nb, w in self.w_adj[edge]:
                    if nb not in comp_set:
                        e_ext_w += w
                        ext_shared_weight += w
                        ext_edges.append(edge)
                        ext_nbrs.append(nb)
                        ext_ws.append(w)
                ext_w_per_edge.append(e_ext_w)
            ext_shared_weight += reg * len(comp) * (n - len(comp))
            pen_records = []
            for inc_t, nm_t in zip(self.pen_inc_lists, self.pen_nm_lists, strict=True):
                in_inc = any(e in comp_set for e in inc_t)
                in_nm = any(e in comp_set for e in nm_t)
                if in_inc or in_nm:
                    ext_inc = np.array([e for e in inc_t if e not in comp_set], dtype=np.int64)
                    ext_nm = np.array([e for e in nm_t if e not in comp_set], dtype=np.int64)
                    comp_nm_cnt = sum(1 for e in nm_t if e in comp_set)
                    pen_records.append((
                        np.array(inc_t, dtype=np.int64),
                        np.array(nm_t, dtype=np.int64),
                        in_inc,
                        ext_inc,
                        ext_nm,
                        comp_nm_cnt,
                    ))
            rec = {
                "comp": comp_arr,
                "shared_groups": tuple(shared_groups),
                "int_left": np.array(int_l, dtype=np.int64),
                "int_right": np.array(int_r, dtype=np.int64),
                "int_w": np.array(int_w, dtype=np.float64),
                "ext_edge": np.array(ext_edges, dtype=np.int64),
                "ext_nb": np.array(ext_nbrs, dtype=np.int64),
                "ext_w": np.array(ext_ws, dtype=np.float64),
                "ext_w_per_edge": np.array(ext_w_per_edge, dtype=np.float64),
                "ext_shared_weight": ext_shared_weight,
                "pen_records": tuple(pen_records),
            }
            self._populate_comp_canopy_records(rec)
            records.append(rec)
        return tuple(records)

    def shared_bounds(self, layers: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        if not len(self.group_offsets):
            empty = np.empty(0, dtype=np.int64)
            return empty, empty
        inc_layers = layers[self.incidence_edges]
        low = np.minimum.reduceat(inc_layers, self.group_offsets)
        high = np.maximum.reduceat(inc_layers, self.group_offsets)
        return low, high

    def penetration_count(
        self,
        layers: np.ndarray,
        bounds: tuple[np.ndarray, np.ndarray] | None = None,
    ) -> int:
        if not len(self.pen_nonmember_edges):
            return 0
        low, high = self.shared_bounds(layers) if bounds is None else bounds
        v_low = low[self.penetration_groups][self.pen_group_pos]
        v_high = high[self.penetration_groups][self.pen_group_pos]
        f_layers = layers[self.pen_nonmember_edges]
        valid = v_low < v_high
        if self.strict_pen:
            return int(np.count_nonzero(valid & (v_low < f_layers) & (f_layers < v_high)))
        return int(np.count_nonzero(valid & (v_low <= f_layers) & (f_layers <= v_high)))

    def omega_asym(self, layers: np.ndarray) -> float:
        if self.config.lam <= 0.0:
            return 0.0
        req_cap = int(layers.max()) + 1 if len(layers) else 1
        if req_cap > self.canopy_table.cap:
            self.ensure_canopy_cap(req_cap)
        table = self.canopy_table
        if not len(table.pair_a):
            return 0.0
        za = layers[table.pair_a]
        zb = layers[table.pair_b]
        diff = za - zb
        d = np.abs(diff)
        in_bounds = (diff != 0) & (d < table.cap)
        if not np.any(in_bounds):
            return 0.0
        rows = np.flatnonzero(in_bounds)
        d_sub = d[rows]
        areas = table.area_table[rows, d_sub]
        a_above = diff[rows] > 0
        if table.eta == 0.0:
            w = np.where(a_above, table.w_pos[rows], table.w_neg[rows])
            return float(np.dot(w, areas))
        inv_a = np.where(a_above, table.inv_area_b[rows], table.inv_area_a[rows])
        c_coef = np.where(a_above, table.c_pos[rows], table.c_neg[rows])
        rho = areas * inv_a
        return float(np.dot(c_coef, rho + table.eta * rho * rho))

    def breakdown(self, layers: np.ndarray) -> dict[str, Any]:
        lv = np.asarray(layers, dtype=np.int64)
        bounds = self.shared_bounds(lv)
        pillar = int((bounds[1] - bounds[0]).sum()) if len(bounds[0]) else 0

        if len(self.left):
            diffs = lv[self.left] - lv[self.right]
            energy = float(np.dot(self.pair_weights, diffs * diffs))
        else:
            energy = 0.0
        if self.config.reg:
            total_l = int(lv.sum())
            sq_gaps = self.n * int(np.dot(lv, lv)) - total_l * total_l
            energy += self.config.reg * sq_gaps
        l2_scaled = 2.0 * self.problem.scale * energy
        quad_term = self.config.alpha * l2_scaled

        pen = self.penetration_count(lv, bounds)
        pen_term = self.config.gamma * pen
        omega = self.omega_asym(lv)
        canopy_term = self.config.lam * omega
        total = float(pillar) + quad_term + pen_term + canopy_term

        if len(self.problem.edges):
            violations = int(np.count_nonzero(lv[self.problem.edges[:, 0]] == lv[self.problem.edges[:, 1]]))
        else:
            violations = 0
        used_layers = int(np.unique(lv).size) if len(lv) else 0
        return {
            "total": total,
            "pillar": pillar,
            "l2_scaled_qp": l2_scaled,
            "quadratic_term": quad_term,
            "penetration": pen,
            "penetration_term": pen_term,
            "omega_asym": omega,
            "canopy_term": canopy_term,
            "used_layer_count": used_layers,
            "overlap_violations": violations,
        }

    def value(self, layers: np.ndarray) -> float:
        return float(self.breakdown(layers)["total"])

    def edge_move_deltas(
        self,
        layers: np.ndarray,
        edge: int,
        targets: np.ndarray,
    ) -> np.ndarray:
        """Exact Delta J_vis for moving a free edge from layers[edge] to each target."""
        old = int(layers[edge])
        deltas = np.zeros(len(targets), dtype=np.float64)

        for others in self.coordinate_groups[edge]:
            levels = layers[others]
            lo, hi = int(levels.min()), int(levels.max())
            spans = np.maximum(hi, targets) - np.minimum(lo, targets)
            old_span = max(hi, old) - min(lo, old)
            deltas += spans - old_span

        if self.quadratic_factor:
            row_weights = self.problem.regularized[edge]
            deltas += self.quadratic_factor * (targets - old) * (
                (targets + old) * self.problem.row_sums[edge] - 2.0 * float(np.dot(row_weights, layers))
            )

        if self.config.gamma:
            gamma = self.config.gamma
            strict = self.strict_pen
            for others, nm_arr in self.pen_incident_updates[edge]:
                levels = layers[others]
                ol, oh = int(levels.min()), int(levels.max())
                nf_layers = layers[nm_arr]
                old_lo, old_hi = min(ol, old), max(oh, old)
                if old_lo < old_hi:
                    old_mask = (
                        (nf_layers > old_lo) & (nf_layers < old_hi)
                        if strict else (nf_layers >= old_lo) & (nf_layers <= old_hi)
                    )
                    old_cnt = int(np.count_nonzero(old_mask))
                else:
                    old_cnt = 0
                new_lo = np.minimum(ol, targets)
                new_hi = np.maximum(oh, targets)
                valid_span = (new_lo < new_hi)[:, None]
                hits = (
                    valid_span & (nf_layers[None, :] > new_lo[:, None]) & (nf_layers[None, :] < new_hi[:, None])
                    if strict else
                    valid_span & (nf_layers[None, :] >= new_lo[:, None]) & (nf_layers[None, :] <= new_hi[:, None])
                )
                deltas += gamma * (np.count_nonzero(hits, axis=1) - old_cnt)
            for inc_arr in self.pen_nonmember_updates[edge]:
                inc_levels = layers[inc_arr]
                vl, vh = int(inc_levels.min()), int(inc_levels.max())
                if vl < vh:
                    if strict:
                        was_in = 1 if vl < old < vh else 0
                        in_mask = ((targets > vl) & (targets < vh)).astype(np.int64)
                    else:
                        was_in = 1 if vl <= old <= vh else 0
                        in_mask = ((targets >= vl) & (targets <= vh)).astype(np.int64)
                    deltas += gamma * (in_mask - was_in)

        if self.config.lam > 0.0:
            req_cap = max(int(layers.max()), int(targets.max())) + 1
            if req_cap > self.canopy_table.cap:
                self.ensure_canopy_cap(req_cap)
            if len(self.canopy_table.pair_a):
                nbrs, rows, is_l = self.canopy_table.adj_slices[edge]
                if len(nbrs):
                    nb_layers = layers[nbrs]
                    old_cost = float(
                        _vectorized_canopy_costs(
                            self.canopy_table, rows, is_l, np.array([old], dtype=np.int64), nb_layers,
                        )[0]
                    )
                    new_costs = _vectorized_canopy_costs(
                        self.canopy_table, rows, is_l, targets, nb_layers,
                    )
                    deltas += self.config.lam * (new_costs - old_cost)
        return deltas

    def component_shift_deltas(
        self,
        layers: np.ndarray,
        record: dict,
        targets: np.ndarray,
        total_layer_sum: int,
    ) -> np.ndarray:
        """Exact Delta J_vis for shifting all edges in a free component to each target."""
        deltas = np.zeros(len(targets), dtype=np.float64)

        for comp_in, ext, _ in record["shared_groups"]:
            comp_levels = layers[comp_in]
            if len(ext):
                ext_levels = layers[ext]
                ext_lo, ext_hi = int(ext_levels.min()), int(ext_levels.max())
                old_lo = min(ext_lo, int(comp_levels.min()))
                old_hi = max(ext_hi, int(comp_levels.max()))
                new_spans = np.maximum(ext_hi, targets) - np.minimum(ext_lo, targets)
            else:
                old_lo, old_hi = int(comp_levels.min()), int(comp_levels.max())
                new_spans = np.zeros(len(targets), dtype=np.int64)
            deltas += new_spans - (old_hi - old_lo)

        if self.quadratic_factor:
            comp = record["comp"]
            m = len(comp)
            comp_layers = layers[comp]
            comp_sum = int(comp_layers.sum())
            comp_sq = int(np.dot(comp_layers, comp_layers))
            ext_weighted = float(
                np.dot(record["ext_w"], layers[record["ext_nb"]]) if len(record["ext_nb"]) else 0.0
            )
            ext_weighted += self.config.reg * m * (total_layer_sum - comp_sum)
            old_term = 0.0
            if len(record["int_w"]):
                gaps = layers[record["int_left"]] - layers[record["int_right"]]
                old_term += float(np.dot(record["int_w"], gaps * gaps))
            if len(record["ext_nb"]):
                old_term += float(np.dot(record["ext_w_per_edge"], comp_layers * comp_layers))
                old_term -= 2.0 * float(
                    np.dot(record["ext_w"], layers[record["ext_edge"]] * layers[record["ext_nb"]])
                )
            if self.config.reg:
                old_term += self.config.reg * (
                    self.n * comp_sq - comp_sum * (2 * total_layer_sum - comp_sum)
                )
            deltas += self.quadratic_factor * (
                record["ext_shared_weight"] * (targets * targets)
                - 2.0 * ext_weighted * targets
                - old_term
            )

        if self.config.gamma:
            gamma = self.config.gamma
            strict = self.strict_pen
            for inc_arr, nm_arr, in_inc, ext_inc, ext_nm, comp_nm_cnt in record["pen_records"]:
                inc_levels = layers[inc_arr]
                old_lo, old_hi = int(inc_levels.min()), int(inc_levels.max())
                nm_levels = layers[nm_arr]
                if old_lo < old_hi:
                    old_mask = (
                        (nm_levels > old_lo) & (nm_levels < old_hi)
                        if strict else (nm_levels >= old_lo) & (nm_levels <= old_hi)
                    )
                    old_cnt = int(np.count_nonzero(old_mask))
                else:
                    old_cnt = 0
                if in_inc:
                    if len(ext_inc):
                        el, eh = int(layers[ext_inc].min()), int(layers[ext_inc].max())
                        new_lo = np.minimum(el, targets)
                        new_hi = np.maximum(eh, targets)
                    else:
                        new_lo = targets
                        new_hi = targets
                else:
                    new_lo = np.full(len(targets), old_lo, dtype=np.int64)
                    new_hi = np.full(len(targets), old_hi, dtype=np.int64)
                valid_span = new_lo < new_hi
                new_cnts = np.zeros(len(targets), dtype=np.int64)
                if len(ext_nm):
                    ext_nm_levels = layers[ext_nm]
                    hits = (
                        valid_span[:, None] & (ext_nm_levels[None, :] > new_lo[:, None]) & (ext_nm_levels[None, :] < new_hi[:, None])
                        if strict else
                        valid_span[:, None] & (ext_nm_levels[None, :] >= new_lo[:, None]) & (ext_nm_levels[None, :] <= new_hi[:, None])
                    )
                    new_cnts += np.count_nonzero(hits, axis=1)
                if comp_nm_cnt:
                    hits_comp = (
                        valid_span & (targets > new_lo) & (targets < new_hi)
                        if strict else valid_span & (targets >= new_lo) & (targets <= new_hi)
                    )
                    new_cnts += comp_nm_cnt * hits_comp.astype(np.int64)
                deltas += gamma * (new_cnts - old_cnt)

        if self.config.lam > 0.0:
            req_cap = max(int(layers.max()), int(targets.max())) + 1
            if req_cap > self.canopy_table.cap:
                self.ensure_canopy_cap(req_cap)
            table = self.canopy_table
            if len(table.pair_a):
                int_u, int_v, int_r, int_l = record["canopy_int"]
                ext_u, ext_v, ext_r, ext_l = record["canopy_ext"]
                int_delta = 0.0
                if len(int_r):
                    # After shifting the whole component to one target layer, z_u == z_v -> new cost is 0.
                    old_int = 0.0
                    for u, v, r, isl in zip(int_u.tolist(), int_v.tolist(), int_r.tolist(), int_l.tolist(), strict=True):
                        old_int += _pair_canopy_cost_scalar(table, r, isl, int(layers[u]), int(layers[v]))
                    int_delta = -old_int
                ext_deltas = np.zeros(len(targets), dtype=np.float64)
                if len(ext_r):
                    old_ext = 0.0
                    for u, v, r, isl in zip(ext_u.tolist(), ext_v.tolist(), ext_r.tolist(), ext_l.tolist(), strict=True):
                        old_ext += _pair_canopy_cost_scalar(table, r, isl, int(layers[u]), int(layers[v]))
                    new_ext = _vectorized_canopy_costs(table, ext_r, ext_l, targets, layers[ext_v])
                    ext_deltas = new_ext - old_ext
                if int_delta != 0.0 or len(ext_r):
                    deltas += self.config.lam * (int_delta + ext_deltas)
        return deltas


def refine_free_edges_jvis(
    evaluator: JVisEvaluator,
    layers: np.ndarray,
    cap: int,
    *,
    compact_result: bool = True,
    max_rounds: int = 32,
) -> tuple[np.ndarray, int]:
    """Place free edges via exact coordinate descent and free-component shifts on J_vis."""
    lv = np.asarray(layers, dtype=np.int64).copy()
    if not evaluator.free_components or cap <= 1:
        return (compact(lv) if compact_result else lv), 0

    total_updates = 0
    for _ in range(max_rounds):
        cur_cap = max(int(lv.max()) + 1, cap) if not compact_result else int(lv.max()) + 1
        cur_cap = max(1, cur_cap)
        targets = np.arange(cur_cap, dtype=np.int64)
        round_updates = 0

        for component in evaluator.free_components:
            for edge in component:
                deltas = evaluator.edge_move_deltas(lv, edge, targets)
                best_target = int(np.argmin(deltas))
                if deltas[best_target] < -IMPROVEMENT_TOLERANCE:
                    lv[edge] = best_target
                    round_updates += 1

        total_sum = int(lv.sum())
        for record in evaluator._component_records:
            deltas = evaluator.component_shift_deltas(lv, record, targets, total_sum)
            best_target = int(np.argmin(deltas))
            if deltas[best_target] < -IMPROVEMENT_TOLERANCE:
                comp = record["comp"]
                old_sum = int(lv[comp].sum())
                changed = int(np.count_nonzero(lv[comp] != best_target))
                lv[comp] = best_target
                total_sum += len(comp) * best_target - old_sum
                round_updates += changed

        total_updates += round_updates
        if compact_result:
            compacted = compact(lv)
            if not round_updates and np.array_equal(lv, compacted):
                break
            lv = compacted
        elif not round_updates:
            break

    return (compact(lv) if compact_result else lv), total_updates


def extract_clique_core(
    adjacency: tuple[frozenset[int], ...] | list[set[int]],
    *,
    subset: list[int] | tuple[int, ...] | None = None,
    face_areas: np.ndarray | None = None,
    shared_weights: np.ndarray | None = None,
    mode: str = "auto",
    exact_max_edges: int = 200,
    exact_max_overlaps: int = 500,
) -> tuple[list[int], str]:
    """Extract maximum clique core Q* from overlap graph C (or an induced subset).

    Uses exact Bron-Kerbosch (experiments.visnotes_exact.maximal_cliques) when
    mode == 'exact' or when mode == 'auto' and |E_sub| <= exact_max_edges and
    |C_sub| <= exact_max_overlaps; otherwise uses solve_layers_compact.clique_witness.
    """
    if mode not in CLIQUE_MODES:
        raise ValueError(f"Unknown clique mode: {mode!r}")
    n_total = len(adjacency)
    if n_total == 0:
        return [], "witness"

    nodes = list(range(n_total)) if subset is None else sorted(set(int(v) for v in subset))
    if not nodes:
        return [], "witness"

    if subset is None:
        sub_adj = adjacency
        local_to_global = nodes
        overlap_count = sum(len(nbrs) for nbrs in adjacency) // 2
    else:
        sub_set = set(nodes)
        global_to_local = {g: idx for idx, g in enumerate(nodes)}
        sub_adj = tuple(
            frozenset(global_to_local[nb] for nb in adjacency[g] if nb in sub_set)
            for g in nodes
        )
        local_to_global = nodes
        overlap_count = sum(len(nbrs) for nbrs in sub_adj) // 2

    def _core_rank(clique_global: list[int] | tuple[int, ...]) -> tuple:
        deg_sum = sum(len(adjacency[e]) for e in clique_global)
        area_sum = float(sum(face_areas[e] for e in clique_global)) if face_areas is not None else 0.0
        w_sum = float(sum(shared_weights[e] for e in clique_global)) if shared_weights is not None else 0.0
        return (len(clique_global), deg_sum, area_sum, w_sum, tuple(-e for e in clique_global))

    if overlap_count == 0:
        best_single = max(
            nodes,
            key=lambda e: (
                float(face_areas[e]) if face_areas is not None else 0.0,
                float(shared_weights[e]) if shared_weights is not None else 0.0,
                -e,
            ),
        )
        use_exact = mode == "exact" or (
            mode == "auto" and len(nodes) <= exact_max_edges and overlap_count <= exact_max_overlaps
        )
        return [best_single], ("exact" if use_exact else "witness")

    use_exact = mode == "exact" or (
        mode == "auto" and len(nodes) <= exact_max_edges and overlap_count <= exact_max_overlaps
    )
    if use_exact:
        from experiments.visnotes_exact import maximal_cliques

        local_overlaps = [
            (u, v) for u, nbrs in enumerate(sub_adj) for v in nbrs if u < v
        ]
        _, cliques = maximal_cliques(len(nodes), local_overlaps)
        if cliques:
            global_cliques = [sorted(local_to_global[u] for u in q) for q in cliques]
            best = max(global_cliques, key=_core_rank)
            return best, "exact"

    witness_local = clique_witness(sub_adj, upper_bound=len(nodes))
    return sorted(local_to_global[u] for u in witness_local), "witness"


def _order_core_pyramid(
    core: list[int],
    adjacency: tuple[frozenset[int], ...],
    face_areas: np.ndarray,
    shared_weights: np.ndarray,
) -> list[int]:
    """Order core nodes descending by face area (tie-break: C-degree, W-sum, index)."""
    return sorted(
        core,
        key=lambda e: (
            -float(face_areas[e]),
            -len(adjacency[e]),
            -float(shared_weights[e]),
            int(e),
        ),
    )


def _optimize_core_permutation(
    core_initial_order: list[int],
    evaluator: JVisEvaluator,
    *,
    max_passes: int = 5,
    two_opt_window: int = 8,
    enable_local_search: bool = True,
) -> tuple[list[int], dict[str, Any]]:
    """Run first-improvement pairwise swap + bounded-window 2-opt on induced Q* subproblem."""
    q = len(core_initial_order)
    if q <= 1:
        return list(core_initial_order), {
            "core_cost_before": 0.0,
            "core_cost_after": 0.0,
            "core_cost_delta": 0.0,
            "core_passes": 0,
            "core_swap_moves": 0,
            "core_two_opt_moves": 0,
            "core_local_optimum_reached": True,
        }

    # Map core global indices <-> local indices 0..q-1.
    local_to_global = list(core_initial_order)
    global_to_local = {g: idx for idx, g in enumerate(local_to_global)}
    core_set = set(local_to_global)

    # Induced shared-vertex groups (size >= 2 within Q*).
    core_vert_edges: list[tuple[int, ...]] = []
    core_edge_to_verts: list[list[int]] = [[] for _ in range(q)]
    for group in evaluator.shared_groups:
        in_core = [global_to_local[e] for e in group if e in core_set]
        if len(in_core) >= 2:
            v_idx = len(core_vert_edges)
            core_vert_edges.append(tuple(in_core))
            for le in in_core:
                core_edge_to_verts[le].append(v_idx)

    # Induced W adjacency (undirected).
    core_w_adj: list[list[tuple[int, float]]] = [[] for _ in range(q)]
    for le, ge in enumerate(local_to_global):
        for nb_g, w in evaluator.w_adj[ge]:
            if nb_g in global_to_local:
                core_w_adj[le].append((global_to_local[nb_g], w))

    # Constant regularization energy over permutation of 0..q-1:
    # sum_{0 <= i < j < q} (i - j)^2 = q^2 * (q^2 - 1) / 12.
    reg_const = (
        evaluator.quadratic_factor * evaluator.config.reg * (q * q * (q * q - 1) / 12.0)
        if evaluator.quadratic_factor and evaluator.config.reg
        else 0.0
    )

    # Induced penetration groups (both >= 2 incident edges in Q* and >= 1 non-member in Q*).
    core_pen_groups: list[tuple[tuple[int, ...], tuple[int, ...]]] = []
    core_edge_to_pen: list[set[int]] = [set() for _ in range(q)]
    if evaluator.config.gamma > 0.0:
        for inc_t, nm_t in zip(evaluator.pen_inc_lists, evaluator.pen_nm_lists, strict=True):
            in_inc = tuple(global_to_local[e] for e in inc_t if e in core_set)
            if len(in_inc) < 2:
                continue
            in_nm = tuple(global_to_local[e] for e in nm_t if e in core_set)
            if not in_nm:
                continue
            g_idx = len(core_pen_groups)
            core_pen_groups.append((in_inc, in_nm))
            for le in in_inc:
                core_edge_to_pen[le].add(g_idx)
            for le in in_nm:
                core_edge_to_pen[le].add(g_idx)

    # Induced CanopyTable adjacency.
    evaluator.ensure_canopy_cap(q)
    table = evaluator.canopy_table
    core_canopy_adj: list[list[tuple[int, int, int]]] = [[] for _ in range(q)]
    if evaluator.config.lam > 0.0 and len(table.pair_a):
        for le, ge in enumerate(local_to_global):
            nbrs, rows, is_l = table.adj_slices[ge]
            for nb_g, r, isl in zip(nbrs.tolist(), rows.tolist(), is_l.tolist(), strict=True):
                nb_l = global_to_local.get(nb_g)
                if nb_l is not None:
                    core_canopy_adj[le].append((nb_l, r, isl))

    quad_factor = evaluator.quadratic_factor
    gamma = evaluator.config.gamma
    lam = evaluator.config.lam
    strict_pen = evaluator.strict_pen

    def eval_full(pos: list[int]) -> float:
        total = reg_const
        for v_edges in core_vert_edges:
            lo = min(pos[le] for le in v_edges)
            hi = max(pos[le] for le in v_edges)
            total += float(hi - lo)
        if quad_factor:
            f_sum = 0.0
            for u in range(q):
                pu = pos[u]
                for v, w_uv in core_w_adj[u]:
                    if u < v:
                        diff = pu - pos[v]
                        f_sum += w_uv * diff * diff
            total += quad_factor * f_sum
        if gamma > 0.0 and core_pen_groups:
            p_cnt = 0
            for inc_e, nm_e in core_pen_groups:
                lo = min(pos[le] for le in inc_e)
                hi = max(pos[le] for le in inc_e)
                if lo < hi:
                    if strict_pen:
                        p_cnt += sum(1 for f in nm_e if lo < pos[f] < hi)
                    else:
                        p_cnt += sum(1 for f in nm_e if lo <= pos[f] <= hi)
            total += gamma * p_cnt
        if lam > 0.0:
            omega = 0.0
            for u in range(q):
                pu = pos[u]
                for v, r, isl in core_canopy_adj[u]:
                    if u < v:
                        omega += _pair_canopy_cost_scalar(table, r, isl, pu, pos[v])
            total += lam * omega
        return total

    def eval_delta(pos: list[int], changed: dict[int, int]) -> float:
        delta = 0.0
        # 1. Pillar length B.
        affected_v: set[int] = set()
        for u in changed:
            affected_v.update(core_edge_to_verts[u])
        for v_idx in affected_v:
            v_edges = core_vert_edges[v_idx]
            old_lo = old_hi = pos[v_edges[0]]
            new_lo = new_hi = changed.get(v_edges[0], old_lo)
            for le in v_edges[1:]:
                op = pos[le]
                np_val = changed.get(le, op)
                if op < old_lo:
                    old_lo = op
                elif op > old_hi:
                    old_hi = op
                if np_val < new_lo:
                    new_lo = np_val
                elif np_val > new_hi:
                    new_hi = np_val
            delta += float((new_hi - new_lo) - (old_hi - old_lo))

        # 2. Quadratic cohesion alpha * F_scaled (reg term invariant under permutations).
        if quad_factor:
            df = 0.0
            for u, new_pu in changed.items():
                old_pu = pos[u]
                for v, w_uv in core_w_adj[u]:
                    if v in changed:
                        if v < u:
                            continue
                        old_pv = pos[v]
                        new_pv = changed[v]
                    else:
                        old_pv = new_pv = pos[v]
                    old_d = old_pu - old_pv
                    new_d = new_pu - new_pv
                    df += w_uv * (new_d * new_d - old_d * old_d)
            delta += quad_factor * df

        # 3. Non-member penetration gamma * P.
        if gamma > 0.0 and core_pen_groups:
            affected_g: set[int] = set()
            for u in changed:
                affected_g.update(core_edge_to_pen[u])
            dp = 0
            for g_idx in affected_g:
                inc_e, nm_e = core_pen_groups[g_idx]
                old_lo = min(pos[le] for le in inc_e)
                old_hi = max(pos[le] for le in inc_e)
                new_lo = min(changed.get(le, pos[le]) for le in inc_e)
                new_hi = max(changed.get(le, pos[le]) for le in inc_e)
                if strict_pen:
                    old_c = sum(1 for f in nm_e if old_lo < pos[f] < old_hi) if old_lo < old_hi else 0
                    new_c = sum(
                        1 for f in nm_e if new_lo < changed.get(f, pos[f]) < new_hi
                    ) if new_lo < new_hi else 0
                else:
                    old_c = sum(1 for f in nm_e if old_lo <= pos[f] <= old_hi) if old_lo < old_hi else 0
                    new_c = sum(
                        1 for f in nm_e if new_lo <= changed.get(f, pos[f]) <= new_hi
                    ) if new_lo < new_hi else 0
                dp += new_c - old_c
            delta += gamma * dp

        # 4. Asymmetric canopy occlusion lambda * Omega_asym.
        if lam > 0.0:
            d_omega = 0.0
            for u, new_pu in changed.items():
                old_pu = pos[u]
                for v, r, isl in core_canopy_adj[u]:
                    if v in changed:
                        if v < u:
                            continue
                        old_pv = pos[v]
                        new_pv = changed[v]
                    else:
                        old_pv = new_pv = pos[v]
                    d_omega += (
                        _pair_canopy_cost_scalar(table, r, isl, new_pu, new_pv)
                        - _pair_canopy_cost_scalar(table, r, isl, old_pu, old_pv)
                    )
            delta += lam * d_omega
        return delta

    perm = list(range(q))  # perm[layer] = local_edge
    pos = list(range(q))   # pos[local_edge] = layer
    cost_before = eval_full(pos)
    current_cost = cost_before

    passes_done = 0
    swap_moves = 0
    two_opt_moves = 0
    local_opt = not enable_local_search or max_passes == 0

    if enable_local_search and max_passes > 0:
        max_w = min(two_opt_window, q)
        for _ in range(max_passes):
            passes_done += 1
            improved = False

            # First-improvement pairwise swaps.
            for p1 in range(q - 1):
                for p2 in range(p1 + 1, q):
                    u = perm[p1]
                    v = perm[p2]
                    d = eval_delta(pos, {u: p2, v: p1})
                    if d < -IMPROVEMENT_TOLERANCE:
                        perm[p1], perm[p2] = v, u
                        pos[u], pos[v] = p2, p1
                        current_cost += d
                        swap_moves += 1
                        improved = True

            # First-improvement bounded-window 2-opt segment reversals (length 3..w).
            for seg_len in range(3, max_w + 1):
                for left in range(q - seg_len + 1):
                    right = left + seg_len - 1
                    changed = {
                        perm[k]: left + right - k
                        for k in range(left, right + 1)
                        if left + right - k != k
                    }
                    d = eval_delta(pos, changed)
                    if d < -IMPROVEMENT_TOLERANCE:
                        perm[left : right + 1] = reversed(perm[left : right + 1])
                        for le, new_p in changed.items():
                            pos[le] = new_p
                        current_cost += d
                        two_opt_moves += 1
                        improved = True

            current_cost = eval_full(pos)
            if not improved:
                local_opt = True
                break

    cost_after = eval_full(pos)
    ordered_global = [local_to_global[le] for le in perm]
    return ordered_global, {
        "core_cost_before": float(cost_before),
        "core_cost_after": float(cost_after),
        "core_cost_delta": float(cost_after - cost_before),
        "core_passes": passes_done,
        "core_swap_moves": swap_moves,
        "core_two_opt_moves": two_opt_moves,
        "core_local_optimum_reached": local_opt,
    }


def build_concentric_shells(
    n: int,
    adjacency: tuple[frozenset[int], ...],
    weights: np.ndarray,
    primary_core: list[int],
    *,
    face_areas: np.ndarray | None = None,
    shared_weights: np.ndarray | None = None,
    clique_mode: str = "auto",
    exact_max_edges: int = 200,
    exact_max_overlaps: int = 500,
) -> list[dict[str, Any]]:
    """Decompose C union W into connected components and BFS concentric shells.

    Component 0 is the component containing primary_core (shell 0 = primary_core).
    Any additional disconnected components extract their own clique core and
    expand BFS shells over C union W.
    """
    cw_adj: list[list[int]] = []
    for u in range(n):
        nbrs = set(adjacency[u])
        nbrs.update(int(v) for v in np.flatnonzero(weights[u] > 0.0))
        nbrs.discard(u)
        cw_adj.append(sorted(nbrs))

    visited = [False] * n
    components: list[list[int]] = []
    for start in range(n):
        if visited[start]:
            continue
        comp: list[int] = []
        queue = deque([start])
        visited[start] = True
        while queue:
            u = queue.popleft()
            comp.append(u)
            for nb in cw_adj[u]:
                if not visited[nb]:
                    visited[nb] = True
                    queue.append(nb)
        components.append(sorted(comp))

    primary_set = set(primary_core)
    primary_comp_idx = next(
        idx for idx, comp in enumerate(components) if primary_set.issubset(comp)
    )
    primary_comp = components[primary_comp_idx]
    other_comps = [comp for idx, comp in enumerate(components) if idx != primary_comp_idx]
    other_comps.sort(
        key=lambda comp: (
            -len(comp),
            -sum(len(adjacency[e]) for e in comp),
            -float(sum(face_areas[e] for e in comp)) if face_areas is not None else 0.0,
            comp[0],
        )
    )
    ordered_comps = [primary_comp, *other_comps]

    def bfs_shells(comp: list[int], core: list[int]) -> list[list[int]]:
        dist = {e: 0 for e in core}
        queue = deque(core)
        while queue:
            u = queue.popleft()
            du = dist[u]
            for nb in cw_adj[u]:
                if nb not in dist:
                    dist[nb] = du + 1
                    queue.append(nb)
        max_d = max(dist.values()) if dist else 0
        shells: list[list[int]] = [[] for _ in range(max_d + 1)]
        for e in comp:
            shells[dist[e]].append(e)
        return shells

    result: list[dict[str, Any]] = []
    for comp_idx, comp in enumerate(ordered_comps):
        if comp_idx == 0:
            core = list(primary_core)
            method = "primary"
        else:
            core, method = extract_clique_core(
                adjacency,
                subset=comp,
                face_areas=face_areas,
                shared_weights=shared_weights,
                mode=clique_mode,
                exact_max_edges=exact_max_edges,
                exact_max_overlaps=exact_max_overlaps,
            )
        shells = bfs_shells(comp, core)
        result.append({
            "component_index": comp_idx,
            "nodes": comp,
            "core": core,
            "core_method": method,
            "shells": shells,
            "max_depth": len(shells) - 1,
        })
    return result


class _PartialLayoutState:
    """Incremental partial-assignment state for fast Step 3 Delta J_vis queries."""

    def __init__(self, evaluator: JVisEvaluator) -> None:
        self.evaluator = evaluator
        self.problem = evaluator.problem
        self.n = evaluator.n
        self.layers = np.full(self.n, -1, dtype=np.int64)
        self.k_cur = 0

        # Dynamic in-shell priority tracking.
        self.c_neighbor_layers: list[set[int]] = [set() for _ in range(self.n)]
        self.sat_c = [0] * self.n
        self.placed_w_sum = np.zeros(self.n, dtype=np.float64)
        self.placed_wz_sum = np.zeros(self.n, dtype=np.float64)
        self.placed_wz2_sum = np.zeros(self.n, dtype=np.float64)

        # Global placed sums for regularization term in F_scaled.
        self.placed_count = 0
        self.placed_sum = 0.0
        self.placed_sq_sum = 0.0

        # Shared vertex group running bounds (pillar length B).
        n_groups = len(evaluator.shared_groups)
        self.v_count = np.zeros(n_groups, dtype=np.int64)
        self.v_min = np.zeros(n_groups, dtype=np.int64)
        self.v_max = np.zeros(n_groups, dtype=np.int64)

        # Placed non-member face layers per penetration group.
        self.placed_nm_layers: list[list[int]] = [[] for _ in range(len(evaluator.pen_inc_lists))]

    def place(self, edge: int, layer: int) -> None:
        if self.layers[edge] >= 0:
            raise RuntimeError(f"Edge {edge} is already placed.")
        layer_int = int(layer)
        self.layers[edge] = layer_int
        if layer_int + 1 > self.k_cur:
            self.k_cur = layer_int + 1
            self.evaluator.ensure_canopy_cap(self.k_cur)

        # Update overlap saturation for unplaced C-neighbors.
        for nb in self.problem.adjacency[edge]:
            if self.layers[nb] < 0:
                s = self.c_neighbor_layers[nb]
                if layer_int not in s:
                    s.add(layer_int)
                    self.sat_c[nb] = len(s)

        # Update W-moments for W-neighbors.
        lf = float(layer_int)
        lf2 = lf * lf
        for nb, w in self.evaluator.w_adj[edge]:
            self.placed_w_sum[nb] += w
            self.placed_wz_sum[nb] += w * lf
            self.placed_wz2_sum[nb] += w * lf2

        self.placed_count += 1
        self.placed_sum += lf
        self.placed_sq_sum += lf2

        # Update shared vertex bounds.
        for g_idx in self.evaluator.edge_to_shared_groups[edge]:
            cnt = int(self.v_count[g_idx])
            if cnt == 0:
                self.v_min[g_idx] = layer_int
                self.v_max[g_idx] = layer_int
            else:
                if layer_int < self.v_min[g_idx]:
                    self.v_min[g_idx] = layer_int
                if layer_int > self.v_max[g_idx]:
                    self.v_max[g_idx] = layer_int
            self.v_count[g_idx] = cnt + 1

        # Update placed non-member penetration lists.
        for p_idx in self.evaluator.edge_pen_nm_idx[edge]:
            self.placed_nm_layers[p_idx].append(layer_int)

    def feasible_layers(self, edge: int) -> np.ndarray:
        forbidden = self.c_neighbor_layers[edge]
        if self.k_cur == 0:
            return np.array([0], dtype=np.int64)
        feas = [lv for lv in range(self.k_cur) if lv not in forbidden]
        if not feas:
            return np.array([self.k_cur], dtype=np.int64)
        return np.array(feas, dtype=np.int64)

    def placement_deltas(self, edge: int, targets: np.ndarray) -> np.ndarray:
        """Compute exact Delta J_vis(edge <- target) relative to currently placed edges."""
        ev = self.evaluator
        deltas = np.zeros(len(targets), dtype=np.float64)
        if not len(targets):
            return deltas

        # 1. Pillar length delta B.
        for g_idx in ev.edge_to_shared_groups[edge]:
            if self.v_count[g_idx] > 0:
                lo = int(self.v_min[g_idx])
                hi = int(self.v_max[g_idx])
                new_span = np.maximum(hi, targets) - np.minimum(lo, targets)
                deltas += new_span - (hi - lo)

        # 2. Quadratic cohesion delta (alpha * F_scaled).
        if ev.quadratic_factor and self.placed_count > 0:
            reg = ev.config.reg
            a_coef = self.placed_w_sum[edge] + reg * self.placed_count
            b_coef = self.placed_wz_sum[edge] + reg * self.placed_sum
            c_coef = self.placed_wz2_sum[edge] + reg * self.placed_sq_sum
            tf = targets.astype(np.float64)
            deltas += ev.quadratic_factor * (a_coef * tf * tf - 2.0 * b_coef * tf + c_coef)

        # 3. Non-member penetration delta (gamma * P).
        if ev.config.gamma > 0.0:
            gamma = ev.config.gamma
            strict = ev.strict_pen
            for p_idx in ev.edge_pen_inc_idx[edge]:
                g_idx = int(ev.penetration_groups[p_idx])
                if self.v_count[g_idx] == 0:
                    continue
                nm_placed = self.placed_nm_layers[p_idx]
                if not nm_placed:
                    continue
                nm_arr = np.asarray(nm_placed, dtype=np.int64)
                lo = int(self.v_min[g_idx])
                hi = int(self.v_max[g_idx])
                if lo < hi:
                    old_mask = (
                        (nm_arr > lo) & (nm_arr < hi)
                        if strict else (nm_arr >= lo) & (nm_arr <= hi)
                    )
                    old_cnt = int(np.count_nonzero(old_mask))
                else:
                    old_cnt = 0
                new_lo = np.minimum(lo, targets)
                new_hi = np.maximum(hi, targets)
                valid_span = (new_lo < new_hi)[:, None]
                hits = (
                    valid_span & (nm_arr[None, :] > new_lo[:, None]) & (nm_arr[None, :] < new_hi[:, None])
                    if strict else
                    valid_span & (nm_arr[None, :] >= new_lo[:, None]) & (nm_arr[None, :] <= new_hi[:, None])
                )
                deltas += gamma * (np.count_nonzero(hits, axis=1) - old_cnt)

            for p_idx in ev.edge_pen_nm_idx[edge]:
                g_idx = int(ev.penetration_groups[p_idx])
                if self.v_count[g_idx] < 2:
                    continue
                lo = int(self.v_min[g_idx])
                hi = int(self.v_max[g_idx])
                if lo < hi:
                    hit_mask = (
                        ((targets > lo) & (targets < hi))
                        if strict else ((targets >= lo) & (targets <= hi))
                    )
                    deltas += gamma * hit_mask.astype(np.float64)

        # 4. Asymmetric canopy occlusion delta (lambda * Omega_asym).
        if ev.config.lam > 0.0:
            req_cap = max(self.k_cur, int(targets.max()) + 1)
            if req_cap > ev.canopy_table.cap:
                ev.ensure_canopy_cap(req_cap)
            if len(ev.canopy_table.pair_a):
                nbrs, rows, is_l = ev.canopy_table.adj_slices[edge]
                if len(nbrs):
                    nb_layers_all = self.layers[nbrs]
                    placed_mask = nb_layers_all >= 0
                    if np.any(placed_mask):
                        deltas += ev.config.lam * _vectorized_canopy_costs(
                            ev.canopy_table,
                            rows[placed_mask],
                            is_l[placed_mask],
                            targets,
                            nb_layers_all[placed_mask],
                        )
        return deltas

    def choose_best_layer(self, edge: int) -> int:
        targets = self.feasible_layers(edge)
        if len(targets) == 1:
            return int(targets[0])
        deltas = self.placement_deltas(edge, targets)
        return int(targets[int(np.argmin(deltas))])


def _resolve_problem(problem_or_data: Problem | dict, overlaps: Any, reg: float) -> Problem:
    if isinstance(problem_or_data, Problem):
        return problem_or_data
    if isinstance(problem_or_data, dict):
        pre_overlaps = extract_overlaps_strtree(problem_or_data) if overlaps is None else overlaps
        return prepare_problem(problem_or_data, reg=reg, overlaps=pre_overlaps)
    raise TypeError("Expected a solve_layers_tree.Problem or hypergraph data dict.")


def evaluate_j_vis(
    problem_or_data: Problem | dict,
    layers: np.ndarray | list[int] | tuple[int, ...],
    config: CliqueCoreShellConfig | None = None,
    *,
    overlaps: Any = None,
    canopy_table: Any = None,
    face_areas: np.ndarray | None = None,
) -> dict[str, Any]:
    """Evaluate full J_vis = B + alpha*F_scaled + gamma*P + lambda*Omega_asym on a layout."""
    cfg = config if config is not None else CliqueCoreShellConfig()
    problem = _resolve_problem(problem_or_data, overlaps, cfg.reg)
    lv = np.asarray(layers, dtype=np.int64)
    if lv.shape != (problem.n,):
        raise ValueError(f"Expected layers of shape ({problem.n},), got {lv.shape}.")
    table_cap = max(1, int(lv.max()) + 1) if len(lv) else 1
    evaluator = JVisEvaluator(
        problem,
        cfg,
        canopy_table=canopy_table,
        face_areas=face_areas,
        table_cap=table_cap,
    )
    return evaluator.breakdown(lv)


def clique_core_shell_layering(
    problem_or_data: Problem | dict,
    config: CliqueCoreShellConfig | None = None,
    *,
    overlaps: Any = None,
    canopy_table: Any = None,
    face_areas: np.ndarray | None = None,
    alpha: float | None = None,
    gamma: float | None = None,
    lam: float | None = None,
    mu: float | None = None,
    eta: float | None = None,
    penetration_mode: str | None = None,
    clique_mode: str | None = None,
    core_max_passes: int | None = None,
    core_2opt_window: int | None = None,
    enable_core_local_search: bool | None = None,
    refine_free_edges: bool | None = None,
    layer_cap: int | None = None,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Construct an initial feasible layout z^(0) via Clique-Core & Shell Layering.

    Returns:
      (layers, stats) where layers is a compacted int64 numpy array of shape (n,)
      with zero same-layer overlap violations, and stats reports q*, core local
      search before/after cost, shell structure, J_vis breakdown, and timing.
    """
    started_at = time.perf_counter()
    base = config if config is not None else CliqueCoreShellConfig()
    cfg = CliqueCoreShellConfig(
        alpha=base.alpha if alpha is None else alpha,
        gamma=base.gamma if gamma is None else gamma,
        lam=base.lam if lam is None else lam,
        mu=base.mu if mu is None else mu,
        eta=base.eta if eta is None else eta,
        reg=base.reg,
        penetration_mode=base.penetration_mode if penetration_mode is None else penetration_mode,
        kappa_prune_eps=base.kappa_prune_eps,
        clique_mode=base.clique_mode if clique_mode is None else clique_mode,
        exact_max_edges=base.exact_max_edges,
        exact_max_overlaps=base.exact_max_overlaps,
        core_max_passes=base.core_max_passes if core_max_passes is None else core_max_passes,
        core_2opt_window=base.core_2opt_window if core_2opt_window is None else core_2opt_window,
        enable_core_local_search=(
            base.enable_core_local_search
            if enable_core_local_search is None
            else enable_core_local_search
        ),
        refine_free_edges=base.refine_free_edges if refine_free_edges is None else refine_free_edges,
        layer_cap=base.layer_cap if layer_cap is None else layer_cap,
    )

    problem = _resolve_problem(problem_or_data, overlaps, cfg.reg)
    evaluator = JVisEvaluator(
        problem,
        cfg,
        canopy_table=canopy_table,
        face_areas=face_areas,
        table_cap=cfg.layer_cap,
    )

    # Step 1a: Extract primary maximum clique core Q*.
    t_core_ext0 = time.perf_counter()
    primary_core, core_method = extract_clique_core(
        problem.adjacency,
        face_areas=evaluator.face_areas,
        shared_weights=evaluator.shared_weight_per_edge,
        mode=cfg.clique_mode,
        exact_max_edges=cfg.exact_max_edges,
        exact_max_overlaps=cfg.exact_max_overlaps,
    )
    pyramid_core = _order_core_pyramid(
        primary_core,
        problem.adjacency,
        evaluator.face_areas,
        evaluator.shared_weight_per_edge,
    )
    t_core_ext = time.perf_counter() - t_core_ext0

    # Step 1b: Induced Q* permutation local search (pairwise swap + w<=8 2-opt).
    t_core_ls0 = time.perf_counter()
    optimized_core, core_ls_stats = _optimize_core_permutation(
        pyramid_core,
        evaluator,
        max_passes=cfg.core_max_passes,
        two_opt_window=cfg.core_2opt_window,
        enable_local_search=cfg.enable_core_local_search,
    )
    t_core_ls = time.perf_counter() - t_core_ls0

    # Step 2: Build concentric shells over C union W.
    t_shell_ord0 = time.perf_counter()
    comp_shells = build_concentric_shells(
        problem.n,
        problem.adjacency,
        problem.weights,
        optimized_core,
        face_areas=evaluator.face_areas,
        shared_weights=evaluator.shared_weight_per_edge,
        clique_mode=cfg.clique_mode,
        exact_max_edges=cfg.exact_max_edges,
        exact_max_overlaps=cfg.exact_max_overlaps,
    )
    t_shell_ord = time.perf_counter() - t_shell_ord0

    # Step 3a: Place primary core onto layers 0..q*-1, then expand shells by dynamic priority.
    t_place0 = time.perf_counter()
    state = _PartialLayoutState(evaluator)
    for layer_idx, edge in enumerate(optimized_core):
        state.place(edge, layer_idx)

    face_areas_arr = evaluator.face_areas
    shell_sizes: list[int] = [len(optimized_core)]
    max_shell_depth = 0

    for comp_info in comp_shells:
        comp_idx = comp_info["component_index"]
        shells = comp_info["shells"]
        if comp_info["max_depth"] > max_shell_depth:
            max_shell_depth = comp_info["max_depth"]

        start_shell = 1 if comp_idx == 0 else 0
        if comp_idx > 0:
            # Disconnected component: place its own clique core in pyramid order using Delta J_vis.
            comp_core_ordered = _order_core_pyramid(
                comp_info["core"],
                problem.adjacency,
                face_areas_arr,
                evaluator.shared_weight_per_edge,
            )
            shell_sizes.append(len(comp_core_ordered))
            for edge in comp_core_ordered:
                best_layer = state.choose_best_layer(edge)
                state.place(edge, best_layer)
            start_shell = 1

        for shell in shells[start_shell:]:
            if not shell:
                continue
            shell_sizes.append(len(shell))
            remaining = set(shell)
            # Max-heap via negated priority tuple: (sat_C(u), sum_{v in placed} W_uv, A_u, -u).
            heap: list[tuple[int, float, float, int]] = []
            for u in shell:
                heapq.heappush(
                    heap,
                    (-state.sat_c[u], -float(state.placed_w_sum[u]), -float(face_areas_arr[u]), u),
                )
            while remaining:
                neg_sat, neg_w, _, u = heapq.heappop(heap)
                if u not in remaining:
                    continue
                cur_sat = state.sat_c[u]
                cur_w = float(state.placed_w_sum[u])
                if -neg_sat != cur_sat or abs(-neg_w - cur_w) > 1e-12:
                    heapq.heappush(heap, (-cur_sat, -cur_w, -float(face_areas_arr[u]), u))
                    continue
                remaining.remove(u)
                best_layer = state.choose_best_layer(u)
                state.place(u, best_layer)
                # Push updated priorities for remaining nodes in the same shell affected by u.
                affected_in_shell: set[int] = set()
                for nb in problem.adjacency[u]:
                    if nb in remaining:
                        affected_in_shell.add(nb)
                for nb, _ in evaluator.w_adj[u]:
                    if nb in remaining:
                        affected_in_shell.add(nb)
                for nb in affected_in_shell:
                    heapq.heappush(
                        heap,
                        (-state.sat_c[nb], -float(state.placed_w_sum[nb]), -float(face_areas_arr[nb]), nb),
                    )
    t_place = time.perf_counter() - t_place0

    layers_before_free = compact(state.layers)
    breakdown_before_free = evaluator.breakdown(layers_before_free)
    used_before_free = int(layers_before_free.max()) + 1 if len(layers_before_free) else 0

    # Step 3b: Free-edge refinement (place_free_edges equivalent on J_vis).
    t_free0 = time.perf_counter()
    if cfg.refine_free_edges and evaluator.free_components:
        layers_final, free_updates = refine_free_edges_jvis(
            evaluator,
            layers_before_free,
            used_before_free,
            compact_result=True,
        )
    else:
        layers_final = layers_before_free
        free_updates = 0
    t_free = time.perf_counter() - t_free0

    final_breakdown = evaluator.breakdown(layers_final)
    if final_breakdown["overlap_violations"] != 0:
        raise RuntimeError(
            f"Clique-Core & Shell produced {final_breakdown['overlap_violations']} overlap violations."
        )

    elapsed = time.perf_counter() - started_at
    free_edge_count = problem.n - len(evaluator.constrained)
    stats = {
        "q_star": len(optimized_core),
        "core_nodes_initial_pyramid": pyramid_core,
        "core_nodes": optimized_core,
        "core_extraction_method": core_method,
        **core_ls_stats,
        "component_count": len(comp_shells),
        "shell_count": len(shell_sizes),
        "max_shell_depth": max_shell_depth,
        "shell_sizes": shell_sizes,
        "used_layer_count_before_free": used_before_free,
        "used_layer_count": int(layers_final.max()) + 1 if len(layers_final) else 0,
        "free_edge_count": free_edge_count,
        "free_edge_updates": free_updates,
        "overlap_violations": final_breakdown["overlap_violations"],
        "initial_j_vis_before_free": float(breakdown_before_free["total"]),
        "initial_j_vis": float(final_breakdown["total"]),
        "initial_breakdown": final_breakdown,
        "canopy_table_source": evaluator.canopy_table.source,
        "canopy_table_pairs": int(len(evaluator.canopy_table.pair_a)),
        "canopy_table_cap": int(evaluator.canopy_table.cap),
        "elapsed_seconds": elapsed,
        "timing_breakdown": {
            "canopy_table_seconds": evaluator.canopy_build_seconds,
            "core_extract_seconds": t_core_ext,
            "core_local_search_seconds": t_core_ls,
            "shell_ordering_seconds": t_shell_ord,
            "shell_placement_seconds": t_place,
            "free_refine_seconds": t_free,
        },
    }
    return layers_final, stats
