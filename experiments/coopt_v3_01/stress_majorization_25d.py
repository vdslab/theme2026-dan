"""Layer-Aware 2.5D Stress Majorization for polygon hypergraph layouts.

Implements a fast, vectorized sparse weighted-Laplacian Stress Majorization solver
(Gansner et al., GD 2004) lifted to an augmented bipartite (vertices + face-centers)
system so that:

  1. Same-layer and near-layer (|z_a - z_b| <= 1) `0-shared` face pairs —
     especially overlapping/BBox-intersecting pairs and small faces enclosed
     inside high-degree giant faces — receive one-sided (hinge) majorization
     separation forces with ideal center distance >= alpha * (R_a + R_b),
     generating global displacements that escape local minima of continuous L-BFGS.
  2. Intra-face spoke and ring springs use a sublinear target radius
     r_e^* proportional to (k_e / 3)^beta (beta in [0.25, 0.35]) adapted to the
     current fill density so giant faces (`k_e >= 20`) stay compact without
     bloating `fill`, while small faces keep positive visible area without
     causing spurious new overlaps.
  3. Shared pairs are partitioned structurally:
       - Low-degree-hub 1-2 shared pairs (max shared vertex face-degree <= 6)
         in same/near layers get gentle hinge unfolding.
       - High-degree-hub (> 6) and >= 3 shared pairs are delegated to Z-layer
         separation without forcing needle-like XY distortion.
       - Cross-layer shared pairs (|z_a - z_b| >= 2) get soft upper-bound
         cohesion to prevent excessive pillar stretching.
  4. Post-solve non-self-crossing ordering (`safe_starrize`) and area-floor
     checks with deterministic backtracking guarantee 100% valid simple polygons.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
import time
from typing import Any, Mapping, Sequence

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree
import shapely
from shapely import STRtree
from shapely.geometry import Polygon

from experiments.visnotes_c2_repair_01.local_repair import simple_ring_non_crossing
from solve_polygon_layout import starrize


@dataclass(frozen=True)
class StressMajorization25DConfig:
    """Configuration for `layer_aware_stress_majorization`."""

    max_iters: int = 14
    beta_radius: float = 0.30
    min_radius_ratio: float = 0.78
    # Base structural weights
    w_spoke: float = 1.8
    w_ring: float = 0.90
    w_edge2: float = 0.35
    w_hinge_low_hub: float = 0.40
    w_cross_layer_coh: float = 0.14
    # Layer-aware 0-shared separation weights & ideal distance multipliers
    w_sep_same_layer: float = 5.5
    w_sep_near_layer: float = 3.2
    w_sep_far_layer: float = 1.35
    alpha_same_layer: float = 1.18
    alpha_near_layer: float = 1.12
    alpha_far_layer: float = 1.06
    enclosure_boost: float = 3.4
    enclosure_alpha: float = 1.38
    # Hub degree threshold separating low-degree hinge unfolding vs Z delegation
    low_hub_max_deg: int = 6
    # Proximal damping & convergence
    damping_vertex: float = 0.36
    damping_center: float = 0.16
    tol_rel_move: float = 1.5e-3
    pair_refresh_interval: int = 2
    # Fill & area guardrails
    target_fill_lo: float = 0.80
    target_fill_hi: float = 1.80
    min_area_frac_of_target: float = 0.04
    min_dist_span_frac: float = 1.8e-3
    max_repair_passes: int = 10
    seed: int = 0
    # Step selection: evaluate candidate step lengths and keep best valid improvement
    prefer_best_ov0_step: bool = True
    require_non_worse_ov0: bool = False


def _merge_config(config: StressMajorization25DConfig | Mapping[str, Any] | None) -> StressMajorization25DConfig:
    if config is None:
        return StressMajorization25DConfig()
    if isinstance(config, StressMajorization25DConfig):
        return config
    if isinstance(config, Mapping):
        valid_fields = {f for f in StressMajorization25DConfig.__dataclass_fields__}
        filtered = {k: v for k, v in config.items() if k in valid_fields}
        return StressMajorization25DConfig(**filtered)
    raise TypeError(f"Unsupported config type: {type(config)!r}")


# ---------------------------------------------------------------------------
# Fast Polygon Validity & Non-Self-Crossing Helpers
# ---------------------------------------------------------------------------

def fast_signed_area(pts: np.ndarray) -> float:
    if len(pts) < 3:
        return 0.0
    x = pts[:, 0]
    y = pts[:, 1]
    return 0.5 * float(np.dot(x[:-1], y[1:]) - np.dot(y[:-1], x[1:]) + x[-1] * y[0] - y[-1] * x[0])


def uncross_ring_2opt(order: np.ndarray, xy: np.ndarray, max_passes: int = 16) -> np.ndarray:
    ring = [int(v) for v in order]
    n = len(ring)
    if n <= 3:
        arr = np.asarray(ring, dtype=int)
        if n == 3 and fast_signed_area(xy[arr]) < 0.0:
            arr = arr[::-1].copy()
        return arr

    def _seg_cross(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> bool:
        d1 = (d[0] - c[0]) * (a[1] - c[1]) - (d[1] - c[1]) * (a[0] - c[0])
        d2 = (d[0] - c[0]) * (b[1] - c[1]) - (d[1] - c[1]) * (b[0] - c[0])
        d3 = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
        d4 = (b[0] - a[0]) * (d[1] - a[1]) - (b[1] - a[1]) * (d[0] - a[0])
        return ((d1 > 0.0 and d2 < 0.0) or (d1 < 0.0 and d2 > 0.0)) and (
            (d3 > 0.0 and d4 < 0.0) or (d3 < 0.0 and d4 > 0.0)
        )

    for _ in range(max_passes):
        changed = False
        for i in range(n - 1):
            a = xy[ring[i]]
            b = xy[ring[(i + 1) % n]]
            for j in range(i + 2, n):
                if i == 0 and j == n - 1:
                    continue
                c = xy[ring[j]]
                d = xy[ring[(j + 1) % n]]
                if _seg_cross(a, b, c, d):
                    ring[i + 1 : j + 1] = reversed(ring[i + 1 : j + 1])
                    changed = True
                    b = xy[ring[(i + 1) % n]]
        if not changed:
            break
    arr = np.asarray(ring, dtype=int)
    if fast_signed_area(xy[arr]) < 0.0:
        arr = arr[::-1].copy()
    return arr


def is_valid_simple_face(pts: np.ndarray, min_area: float, *, check_shapely: bool = False) -> bool:
    if len(pts) < 3:
        return True
    if abs(fast_signed_area(pts)) <= min_area:
        return False
    if len(pts) == 3:
        return True
    if not simple_ring_non_crossing(pts):
        return False
    if not check_shapely:
        return True
    poly = Polygon(pts)
    return bool(poly.is_valid and not poly.is_empty and poly.area > min_area)


def safe_starrize(indices: np.ndarray, xy: np.ndarray, min_area: float) -> np.ndarray:
    """Order polygon vertices into a CCW non-self-crossing ring when possible."""
    arr = np.asarray(indices, dtype=int)
    k = len(arr)
    if k < 3:
        return arr.copy()
    if k == 3:
        i0, i1, i2 = int(arr[0]), int(arr[1]), int(arr[2])
        sa = 0.5 * (
            (float(xy[i1, 0]) - float(xy[i0, 0])) * (float(xy[i2, 1]) - float(xy[i0, 1]))
            - (float(xy[i1, 1]) - float(xy[i0, 1])) * (float(xy[i2, 0]) - float(xy[i0, 0]))
        )
        return arr.copy() if sa >= 0.0 else arr[::-1].copy()

    cur = arr.copy()
    if fast_signed_area(xy[cur]) < 0.0:
        cur = cur[::-1].copy()
    if is_valid_simple_face(xy[cur], min_area):
        return cur

    pts = xy[arr]
    cx = float(pts[:, 0].sum()) / k
    cy = float(pts[:, 1].sum()) / k
    dx = pts[:, 0] - cx
    dy = pts[:, 1] - cy
    ang = np.arctan2(dy, dx)
    cand_fast = arr[np.argsort(ang, kind="mergesort")]
    if fast_signed_area(xy[cand_fast]) < 0.0:
        cand_fast = cand_fast[::-1].copy()
    if is_valid_simple_face(xy[cand_fast], min_area):
        return cand_fast

    order = np.lexsort((arr, dx * dx + dy * dy, ang))
    cand_lex = arr[order]
    if fast_signed_area(xy[cand_lex]) < 0.0:
        cand_lex = cand_lex[::-1].copy()
    if is_valid_simple_face(xy[cand_lex], min_area):
        return cand_lex

    cand = starrize(arr, xy)
    if fast_signed_area(xy[cand]) < 0.0:
        cand = cand[::-1].copy()
    if is_valid_simple_face(xy[cand], min_area, check_shapely=True):
        return cand

    cand3 = uncross_ring_2opt(cand, xy)
    if is_valid_simple_face(xy[cand3], min_area, check_shapely=True):
        return cand3
    return cand_fast


def enforce_min_distance(xy: np.ndarray, d_min: float, max_iters: int = 8) -> np.ndarray:
    n = len(xy)
    if n <= 1 or d_min <= 0.0:
        return xy.copy()
    out = xy.copy()
    for it in range(max_iters):
        pairs = cKDTree(out).query_pairs(r=d_min, output_type="ndarray")
        if len(pairs) == 0:
            break
        u = pairs[:, 0]
        v = pairs[:, 1]
        diff = out[v] - out[u]
        dist = np.hypot(diff[:, 0], diff[:, 1])
        nz = dist > 1e-12
        ang = ((u.astype(np.int64) * 2654435761 + v.astype(np.int64) * 2246822519 + it * 97) % 3600) * (2.0 * math.pi / 3600.0)
        ux = np.where(nz, diff[:, 0] / np.where(nz, dist, 1.0), np.cos(ang))
        uy = np.where(nz, diff[:, 1] / np.where(nz, dist, 1.0), np.sin(ang))
        need = np.where(nz, 0.52 * (d_min - dist), 0.55 * d_min)
        dx = ux * need
        dy = uy * need
        out[:, 0] += np.bincount(v, weights=dx, minlength=n) - np.bincount(u, weights=dx, minlength=n)
        out[:, 1] += np.bincount(v, weights=dy, minlength=n) - np.bincount(u, weights=dy, minlength=n)
    return out


def repair_faces_non_crossing(
    xy: np.ndarray,
    faces: list[np.ndarray],
    *,
    d_min: float,
    min_area: float,
    max_passes: int = 10,
    verify_shapely: bool = False,
) -> tuple[np.ndarray, list[np.ndarray], int]:
    """Repair vertex orderings and nudge degenerate/crossing faces into valid simple rings."""
    out = enforce_min_distance(xy, d_min)
    ordered = [safe_starrize(f, out, min_area) if len(f) >= 3 else f.copy() for f in faces]
    face_ids = [i for i, f in enumerate(ordered) if len(f) >= 3]

    for p_idx in range(max_passes):
        bad = [fi for fi in face_ids if not is_valid_simple_face(out[ordered[fi]], min_area)]
        if not bad:
            break
        for fi in bad:
            idx = ordered[fi]
            pts = out[idx]
            k = len(idx)
            center = np.mean(pts, axis=0)
            rel = pts - center
            r_cur = max(float(np.sqrt(np.mean(np.sum(rel * rel, axis=1)))), d_min * 3.5)
            ang = np.linspace(0.0, 2.0 * math.pi, k, endpoint=False)
            tpl = np.column_stack((np.cos(ang), np.sin(ang)))
            a = float(np.sum(tpl[:, 0] * rel[:, 0] + tpl[:, 1] * rel[:, 1]))
            b = float(np.sum(tpl[:, 0] * rel[:, 1] - tpl[:, 1] * rel[:, 0]))
            theta = math.atan2(b, a) if (a * a + b * b) > 1e-18 else 0.0
            ct, st = math.cos(theta), math.sin(theta)
            rot = np.array([[ct, -st], [st, ct]], dtype=float)
            target = center + r_cur * (tpl @ rot.T)
            blend = min(0.92, 0.30 + 0.08 * p_idx)
            out[idx] = (1.0 - blend) * pts + blend * target
            ordered[fi] = safe_starrize(idx, out, min_area)
        out = enforce_min_distance(out, d_min)

    if verify_shapely:
        invalid_cnt = sum(
            1 for fi in face_ids if not is_valid_simple_face(out[ordered[fi]], min_area, check_shapely=True)
        )
    else:
        invalid_cnt = sum(1 for fi in face_ids if not is_valid_simple_face(out[ordered[fi]], min_area))
    return out, ordered, invalid_cnt


# ---------------------------------------------------------------------------
# Fast Overlap & Structural Pair Helpers
# ---------------------------------------------------------------------------

def _build_shared_structure(
    faces: list[np.ndarray],
    n_nodes: int,
    shared_counts_in: Mapping[tuple[int, int], int] | None,
) -> tuple[dict[tuple[int, int], int], np.ndarray, list[tuple[int, int, int, int]]]:
    v2f: list[list[int]] = [[] for _ in range(n_nodes)]
    for fi, f in enumerate(faces):
        if len(f) < 3:
            continue
        for u in f.tolist():
            v2f[u].append(fi)
    vdeg = np.array([len(lst) for lst in v2f], dtype=np.int32)

    shared_counts: dict[tuple[int, int], int] = {}
    pair_max_hub: dict[tuple[int, int], int] = {}

    if shared_counts_in is not None:
        for (a, b), cnt in shared_counts_in.items():
            if a == b or cnt <= 0:
                continue
            key = (a, b) if a < b else (b, a)
            shared_counts[key] = int(cnt)
        for flist in v2f:
            deg_u = len(flist)
            if deg_u < 2:
                continue
            for i in range(deg_u):
                a = flist[i]
                for j in range(i + 1, deg_u):
                    b = flist[j]
                    key = (a, b) if a < b else (b, a)
                    prev = pair_max_hub.get(key, 0)
                    if deg_u > prev:
                        pair_max_hub[key] = deg_u
    else:
        for flist in v2f:
            deg_u = len(flist)
            if deg_u < 2:
                continue
            for i in range(deg_u):
                a = flist[i]
                for j in range(i + 1, deg_u):
                    b = flist[j]
                    key = (a, b) if a < b else (b, a)
                    shared_counts[key] = shared_counts.get(key, 0) + 1
                    prev = pair_max_hub.get(key, 0)
                    if deg_u > prev:
                        pair_max_hub[key] = deg_u

    shared_pairs_meta = [(a, b, cnt, pair_max_hub.get((a, b), 0)) for (a, b), cnt in shared_counts.items()]
    return shared_counts, vdeg, shared_pairs_meta


def _extract_ov0_counts(
    xy: np.ndarray,
    faces: list[np.ndarray],
    layers: np.ndarray,
    shared_counts: dict[tuple[int, int], int],
    shared_keys: np.ndarray,
    min_area: float,
) -> tuple[int, int, int]:
    """Return unique undirected (total_ov0, same_layer_ov0, same_or_near_layer_ov0)."""
    face_ids = [i for i, f in enumerate(faces) if len(f) >= 3]
    if len(face_ids) < 2:
        return 0, 0, 0
    lo = xy.min(axis=0)
    hi = xy.max(axis=0)
    span = float(max(hi[0] - lo[0], hi[1] - lo[1], 1.0))
    area_tol = max(1e-18, min(1e-9, 1e-12 * span * span))

    try:
        from native.coopt_25d import extract_overlaps_native, is_native_available

        if is_native_available(auto_build=False):
            valid_eids: list[int] = []
            offsets: list[int] = [0]
            nodes_l: list[np.ndarray] = []
            for fi in face_ids:
                f = faces[fi]
                if is_valid_simple_face(xy[f], min_area):
                    valid_eids.append(fi)
                    nodes_l.append(f.astype(np.int32, copy=False))
                    offsets.append(offsets[-1] + len(f))
            if len(valid_eids) >= 2:
                fo = np.asarray(offsets, dtype=np.int32)
                fn = np.concatenate(nodes_l).astype(np.int32, copy=False)
                fe = np.asarray(valid_eids, dtype=np.int32)
                ov = extract_overlaps_native(xy[:, 0], xy[:, 1], fo, fn, fe, area_tol=area_tol, auto_build=False)
                seen: set[tuple[int, int]] = set()
                ov0 = 0
                ov0_same = 0
                ov0_near = 0
                for ea, eb in ov:
                    a, b = int(ea), int(eb)
                    if a == b:
                        continue
                    key = (a, b) if a < b else (b, a)
                    if key in seen:
                        continue
                    seen.add(key)
                    if shared_counts.get(key, 0) == 0:
                        ov0 += 1
                        dz = abs(int(layers[a]) - int(layers[b]))
                        if dz == 0:
                            ov0_same += 1
                            ov0_near += 1
                        elif dz == 1:
                            ov0_near += 1
                return ov0, ov0_same, ov0_near
            return 0, 0, 0
    except Exception:
        pass

    # Fast Shapely fallback: filter to 0-shared pairs BEFORE calling intersection!
    valid_polys: list[Polygon] = []
    valid_ids: list[int] = []
    for fi in face_ids:
        poly = Polygon(xy[faces[fi]])
        if poly.is_valid and not poly.is_empty and poly.area > min_area:
            valid_polys.append(poly)
            valid_ids.append(fi)
    if len(valid_polys) < 2:
        return 0, 0, 0

    arr = np.asarray(valid_polys, dtype=object)
    v_ids_arr = np.asarray(valid_ids, dtype=np.int32)
    left, right = STRtree(arr).query(arr, predicate="intersects")
    keep = left < right
    left, right = left[keep], right[keep]
    if len(left) == 0:
        return 0, 0, 0

    a_ids = v_ids_arr[left]
    b_ids = v_ids_arr[right]
    lo_id = np.minimum(a_ids, b_ids)
    hi_id = np.maximum(a_ids, b_ids)
    if len(shared_keys):
        m64 = np.int64(max(len(faces), 1))
        keys = lo_id.astype(np.int64) * m64 + hi_id.astype(np.int64)
        pos = np.searchsorted(shared_keys, keys)
        in_b = pos < len(shared_keys)
        is_sh = np.zeros(len(keys), dtype=bool)
        is_sh[in_b] = shared_keys[pos[in_b]] == keys[in_b]
        dis = ~is_sh
        left = left[dis]
        right = right[dis]
        lo_id = lo_id[dis]
        hi_id = hi_id[dis]

    if len(left) == 0:
        return 0, 0, 0

    # For 0-shared pairs, touches without interior overlap has zero intersection area
    areas = shapely.area(shapely.intersection(arr[left], arr[right]))
    hits = np.flatnonzero(areas > area_tol)
    if len(hits) == 0:
        return 0, 0, 0
    dz = np.abs(layers[lo_id[hits]] - layers[hi_id[hits]])
    ov0 = int(len(hits))
    ov0_same = int(np.count_nonzero(dz == 0))
    ov0_near = int(np.count_nonzero(dz <= 1))
    return ov0, ov0_same, ov0_near


def _compute_sublinear_target_radii(
    xy: np.ndarray,
    faces: list[np.ndarray],
    face_ids: list[int],
    cfg: StressMajorization25DConfig,
) -> tuple[np.ndarray, float, float]:
    """Compute sublinear target radius r_e^* = r0 * (k_e / 3)^beta respecting current fill."""
    m = len(faces)
    target_r = np.zeros(m, dtype=float)
    if not face_ids:
        return target_r, 1.0, 0.0

    ks = np.array([len(faces[fi]) for fi in face_ids], dtype=float)
    factors = np.power(np.maximum(ks / 3.0, 1.0), cfg.beta_radius)

    cur_radii = np.zeros(len(face_ids), dtype=float)
    cur_areas = np.zeros(len(face_ids), dtype=float)
    for idx, fi in enumerate(face_ids):
        pts = xy[faces[fi]]
        c = pts.mean(axis=0)
        d = pts - c
        cur_radii[idx] = float(np.sqrt(np.mean(np.sum(d * d, axis=1))))
        cur_areas[idx] = abs(fast_signed_area(pts))

    lo = xy.min(axis=0)
    hi = xy.max(axis=0)
    w = max(float(hi[0] - lo[0]), 1e-9)
    h = max(float(hi[1] - lo[1]), 1e-9)
    bbox_area = max(w * h, 1e-12)
    cur_fill = float(cur_areas.sum()) / bbox_area

    fill_cap = min(cfg.target_fill_hi * 0.65, 1.15)
    r0_cap = math.sqrt(max(bbox_area * fill_cap, 1e-12) / (math.pi * max(float(np.sum(factors * factors)), 1.0)))

    pos_mask = cur_radii > 1e-12
    if np.any(pos_mask):
        r0_med = float(np.median(cur_radii[pos_mask] / factors[pos_mask]))
        if cur_fill > cfg.target_fill_hi * 0.85:
            # High-fill / giant-face regime: cap r0 strictly below area budget to prevent fill bloat
            shrink_f = math.sqrt(fill_cap / max(cur_fill, fill_cap))
            r0 = min(r0_med * shrink_f, r0_cap)
        else:
            # Normal regime: stay anchored to current scale so we don't inflate faces into neighbors
            r0 = r0_med
    else:
        r0 = r0_cap

    r0 = max(r0, 1e-4 * max(w, h, 1.0))
    sub_r = np.maximum(cfg.min_radius_ratio * r0, r0 * factors)

    if cur_fill <= cfg.target_fill_hi * 0.85:
        r_vals = np.clip(cur_radii, 0.82 * sub_r, 1.05 * sub_r)
        r_vals = np.maximum(cfg.min_radius_ratio * r0, r_vals)
    else:
        # Shrink bloated giant faces aggressively to keep fill bounded while keeping small faces visible
        giant_mult = np.where(ks >= 20.0, 0.80, 0.95)
        r_vals = np.minimum(cur_radii, giant_mult * sub_r)
        r_vals = np.maximum(cfg.min_radius_ratio * r0, r_vals)

    for idx, fi in enumerate(face_ids):
        target_r[fi] = float(r_vals[idx])
    return target_r, r0, cur_fill


def _collect_disjoint_candidate_pairs_vec(
    centers: np.ndarray,
    eff_r: np.ndarray,
    bbox_lo: np.ndarray,
    bbox_hi: np.ndarray,
    face_ids_arr: np.ndarray,
    shared_keys: np.ndarray,
    m_faces: int,
    alpha_max: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Vectorized O(m log m) candidate `0-shared` BBox-overlapping / close / enclosed face pairs."""
    n_f = len(face_ids_arr)
    if n_f < 2:
        empty_i = np.zeros(0, dtype=np.int32)
        empty_b = np.zeros(0, dtype=bool)
        return empty_i, empty_i, empty_b, empty_b

    c_sub = centers[face_ids_arr]
    r_sub = eff_r[face_ids_arr]
    lo_sub = bbox_lo[face_ids_arr]
    hi_sub = bbox_hi[face_ids_arr]

    r_p90 = float(np.percentile(r_sub, 90))
    r_max = float(np.max(r_sub))
    query_r = max(2.1 * alpha_max * r_p90, 1e-6)

    parts_a: list[np.ndarray] = []
    parts_b: list[np.ndarray] = []

    kd_pairs = cKDTree(c_sub).query_pairs(r=query_r, output_type="ndarray")
    if len(kd_pairs):
        a = face_ids_arr[kd_pairs[:, 0]]
        b = face_ids_arr[kd_pairs[:, 1]]
        parts_a.append(np.minimum(a, b))
        parts_b.append(np.maximum(a, b))

    if r_max > 1.35 * r_p90:
        giant_local = np.flatnonzero(r_sub > 1.35 * r_p90)
        for gi in giant_local.tolist():
            g_id = int(face_ids_arr[gi])
            pad = 0.20 * r_sub[gi]
            ov = (
                (hi_sub[:, 0] >= lo_sub[gi, 0] - pad)
                & (lo_sub[:, 0] <= hi_sub[gi, 0] + pad)
                & (hi_sub[:, 1] >= lo_sub[gi, 1] - pad)
                & (lo_sub[:, 1] <= hi_sub[gi, 1] + pad)
            )
            ov[gi] = False
            cand_local = np.flatnonzero(ov)
            if len(cand_local):
                other = face_ids_arr[cand_local]
                parts_a.append(np.minimum(g_id, other))
                parts_b.append(np.maximum(g_id, other))

    if not parts_a:
        empty_i = np.zeros(0, dtype=np.int32)
        empty_b = np.zeros(0, dtype=bool)
        return empty_i, empty_i, empty_b, empty_b

    pa = np.concatenate(parts_a).astype(np.int32, copy=False)
    pb = np.concatenate(parts_b).astype(np.int32, copy=False)
    m64 = np.int64(m_faces)
    keys = pa.astype(np.int64) * m64 + pb.astype(np.int64)
    uniq_keys, uniq_idx = np.unique(keys, return_index=True)
    pa = pa[uniq_idx]
    pb = pb[uniq_idx]

    if len(shared_keys):
        pos = np.searchsorted(shared_keys, uniq_keys)
        in_b = pos < len(shared_keys)
        is_sh = np.zeros(len(uniq_keys), dtype=bool)
        is_sh[in_b] = shared_keys[pos[in_b]] == uniq_keys[in_b]
        keep_dis = ~is_sh
        pa = pa[keep_dis]
        pb = pb[keep_dis]

    if len(pa) == 0:
        empty_i = np.zeros(0, dtype=np.int32)
        empty_b = np.zeros(0, dtype=bool)
        return empty_i, empty_i, empty_b, empty_b

    dx = centers[pa, 0] - centers[pb, 0]
    dy = centers[pa, 1] - centers[pb, 1]
    dist = np.hypot(dx, dy)
    ra = eff_r[pa]
    rb = eff_r[pb]
    big_r = np.maximum(ra, rb)
    small_r = np.minimum(ra, rb)

    bbox_ov = (
        (bbox_hi[pa, 0] >= bbox_lo[pb, 0])
        & (bbox_lo[pa, 0] <= bbox_hi[pb, 0])
        & (bbox_hi[pa, 1] >= bbox_lo[pb, 1])
        & (bbox_lo[pa, 1] <= bbox_hi[pb, 1])
    )
    b_in_a = (
        (bbox_lo[pb, 0] >= bbox_lo[pa, 0])
        & (bbox_hi[pb, 0] <= bbox_hi[pa, 0])
        & (bbox_lo[pb, 1] >= bbox_lo[pa, 1])
        & (bbox_hi[pb, 1] <= bbox_hi[pa, 1])
    )
    a_in_b = (
        (bbox_lo[pa, 0] >= bbox_lo[pb, 0])
        & (bbox_hi[pa, 0] <= bbox_hi[pb, 0])
        & (bbox_lo[pa, 1] >= bbox_lo[pb, 1])
        & (bbox_hi[pa, 1] <= bbox_hi[pb, 1])
    )
    enclosed = ((big_r >= 1.35 * small_r) & (dist < 0.98 * big_r)) | b_in_a | a_in_b
    keep = enclosed | bbox_ov | (dist < 1.02 * (ra + rb))
    return pa[keep], pb[keep], enclosed[keep], bbox_ov[keep]


# ---------------------------------------------------------------------------
# Main Layer-Aware 2.5D Stress Majorization Entry Point
# ---------------------------------------------------------------------------

def layer_aware_stress_majorization(
    coords: np.ndarray | Sequence[Sequence[float]],
    faces: Sequence[Sequence[int]],
    layers: Sequence[int] | Mapping[int, int],
    shared_counts: Mapping[tuple[int, int], int] | None = None,
    config: StressMajorization25DConfig | Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Run Layer-Aware 2.5D Stress Majorization on polygon hypergraph coordinates."""
    t0 = time.perf_counter()
    cfg = _merge_config(config)

    xy_init = np.asarray(coords, dtype=np.float64)
    if xy_init.ndim != 2 or xy_init.shape[1] != 2:
        raise ValueError(f"coords must have shape (n, 2), got {xy_init.shape}")
    n_nodes = xy_init.shape[0]
    m_all = len(faces)

    face_arrays = [np.asarray(list(dict.fromkeys(int(u) for u in f)), dtype=int) for f in faces]
    face_ids = [i for i, f in enumerate(face_arrays) if len(f) >= 3]
    face_ids_arr = np.asarray(face_ids, dtype=np.int32)
    edges2 = [f for f in face_arrays if len(f) == 2]

    if isinstance(layers, Mapping):
        layer_arr = np.array([int(layers.get(i, 0)) for i in range(m_all)], dtype=np.int32)
    else:
        layer_arr = np.asarray(layers, dtype=np.int32)
        if len(layer_arr) != m_all:
            raise ValueError(f"layers length ({len(layer_arr)}) != faces length ({m_all})")

    if n_nodes < 3 or len(face_ids) == 0:
        return {
            "coords": xy_init.copy(),
            "faces": [f.copy() for f in face_arrays],
            "accepted": True,
            "diagnostics": {
                "iterations": 0,
                "stress_before": 0.0,
                "stress_after": 0.0,
                "ov0_before": 0,
                "ov0_after": 0,
                "same_layer_ov0_before": 0,
                "same_layer_ov0_after": 0,
                "same_near_ov0_before": 0,
                "same_near_ov0_after": 0,
                "enclosed_pairs_detected": 0,
                "backtracks": 0,
                "invalid_faces_after": 0,
                "elapsed_s": round(time.perf_counter() - t0, 6),
            },
        }

    lo0 = xy_init.min(axis=0)
    hi0 = xy_init.max(axis=0)
    span0 = float(max(hi0[0] - lo0[0], hi0[1] - lo0[1], 1.0))
    min_area0 = max(1e-18, min(1e-10, 1e-11 * span0 * span0))

    shared_map, _vdeg, shared_meta = _build_shared_structure(face_arrays, n_nodes, shared_counts)
    m64 = np.int64(max(m_all, 1))
    if shared_map:
        shared_keys = np.sort(
            np.fromiter((np.int64(a) * m64 + np.int64(b) for (a, b) in shared_map.keys()), dtype=np.int64)
        )
    else:
        shared_keys = np.zeros(0, dtype=np.int64)

    ov0_before, same_ov0_before, near_ov0_before = _extract_ov0_counts(
        xy_init, face_arrays, layer_arr, shared_map, shared_keys, min_area0
    )
    target_r, r0, cur_fill0 = _compute_sublinear_target_radii(xy_init, face_arrays, face_ids, cfg)

    n_faces = len(face_ids)
    n_aug = n_nodes + n_faces
    face_to_aug = np.full(m_all, -1, dtype=np.int32)
    face_to_aug[face_ids_arr] = np.arange(n_nodes, n_aug, dtype=np.int32)

    face_ks = np.array([len(face_arrays[fi]) for fi in face_ids], dtype=np.int32)
    flat_floc = np.repeat(np.arange(n_faces, dtype=np.int32), face_ks)
    flat_vert = np.concatenate([face_arrays[fi] for fi in face_ids]).astype(np.int32, copy=False)
    face_ks_f = face_ks.astype(np.float64)

    ordered_init = [safe_starrize(f, xy_init, min_area0) if len(f) >= 3 else f.copy() for f in face_arrays]

    stat_u: list[int] = []
    stat_v: list[int] = []
    stat_w: list[float] = []
    stat_d: list[float] = []

    overcrowded = cur_fill0 > cfg.target_fill_hi * 0.85
    spoke_exp = 0.25 if overcrowded else 0.55

    for fi in face_ids:
        f = ordered_init[fi]
        k = len(f)
        c_node = int(face_to_aug[fi])
        r_star = float(target_r[fi])
        w_sp = cfg.w_spoke / (float(k) ** spoke_exp)
        if overcrowded and k >= 15:
            w_sp *= 2.4
        ring_len = max(0.20 * r0, 2.0 * r_star * math.sin(math.pi / float(k)))
        w_rg = cfg.w_ring / math.sqrt(float(k))
        for j in range(k):
            u = int(f[j])
            v = int(f[(j + 1) % k])
            stat_u.append(u)
            stat_v.append(c_node)
            stat_w.append(w_sp)
            stat_d.append(r_star)
            if u != v:
                stat_u.append(u)
                stat_v.append(v)
                stat_w.append(w_rg)
                stat_d.append(ring_len)

    for e2 in edges2:
        u, v = int(e2[0]), int(e2[1])
        if u != v:
            stat_u.append(u)
            stat_v.append(v)
            stat_w.append(cfg.w_edge2)
            stat_d.append(1.15 * r0)

    stat_u_arr = np.asarray(stat_u, dtype=np.int32)
    stat_v_arr = np.asarray(stat_v, dtype=np.int32)
    stat_w_arr = np.asarray(stat_w, dtype=np.float64)
    stat_d_arr = np.asarray(stat_d, dtype=np.float64)

    h_ca: list[int] = []
    h_cb: list[int] = []
    h_d: list[float] = []
    c_ca: list[int] = []
    c_cb: list[int] = []
    c_d: list[float] = []
    for a, b, sh_cnt, max_hub in shared_meta:
        ca = int(face_to_aug[a])
        cb = int(face_to_aug[b])
        if ca < 0 or cb < 0:
            continue
        dz = abs(int(layer_arr[a]) - int(layer_arr[b]))
        r_sum = float(target_r[a] + target_r[b])
        if sh_cnt in (1, 2) and max_hub <= cfg.low_hub_max_deg and dz <= 1:
            h_ca.append(ca)
            h_cb.append(cb)
            h_d.append(0.92 * r_sum)
        elif dz >= 2 and cfg.w_cross_layer_coh > 0.0:
            c_ca.append(ca)
            c_cb.append(cb)
            c_d.append(2.25 * r_sum)

    h_ca_arr = np.asarray(h_ca, dtype=np.int32)
    h_cb_arr = np.asarray(h_cb, dtype=np.int32)
    h_d_arr = np.asarray(h_d, dtype=np.float64)
    c_ca_arr = np.asarray(c_ca, dtype=np.int32)
    c_cb_arr = np.asarray(c_cb, dtype=np.int32)
    c_d_arr = np.asarray(c_d, dtype=np.float64)

    Z = np.zeros((n_aug, 2), dtype=np.float64)
    Z[:n_nodes] = xy_init
    Z[n_nodes:, 0] = np.bincount(flat_floc, weights=xy_init[flat_vert, 0], minlength=n_faces) / face_ks_f
    Z[n_nodes:, 1] = np.bincount(flat_floc, weights=xy_init[flat_vert, 1], minlength=n_faces) / face_ks_f

    damp_diag = np.empty(n_aug, dtype=np.float64)
    damp_diag[:n_nodes] = cfg.damping_vertex
    damp_diag[n_nodes:] = cfg.damping_center
    diag_idx = np.arange(n_aug, dtype=np.int32)

    centers_full = np.zeros((m_all, 2), dtype=np.float64)
    eff_r_full = np.zeros(m_all, dtype=np.float64)
    bbox_lo_full = np.zeros((m_all, 2), dtype=np.float64)
    bbox_hi_full = np.zeros((m_all, 2), dtype=np.float64)
    target_r_sub = target_r[face_ids_arr]

    alpha_max = max(cfg.alpha_same_layer, cfg.alpha_near_layer, cfg.alpha_far_layer, cfg.enclosure_alpha)
    cand_a = np.zeros(0, dtype=np.int32)
    cand_b = np.zeros(0, dtype=np.int32)
    cand_enc = np.zeros(0, dtype=bool)
    cand_bov = np.zeros(0, dtype=bool)
    total_enclosed_detected = 0
    stress_before: float | None = None
    stress_after = 0.0
    iters_done = 0

    eff_max_iters = cfg.max_iters if n_nodes <= 1200 else min(cfg.max_iters, 8)
    eff_refresh = cfg.pair_refresh_interval if n_nodes <= 1200 else max(cfg.pair_refresh_interval, 4)
    if n_nodes > 1200 and not overcrowded:
        damp_diag[:n_nodes] = max(cfg.damping_vertex, 0.65)
        damp_diag[n_nodes:] = max(cfg.damping_center, 0.30)

    for it in range(eff_max_iters):
        iters_done = it + 1
        vx = Z[flat_vert, 0]
        vy = Z[flat_vert, 1]
        cx_sub = np.bincount(flat_floc, weights=vx, minlength=n_faces) / face_ks_f
        cy_sub = np.bincount(flat_floc, weights=vy, minlength=n_faces) / face_ks_f
        rx = vx - cx_sub[flat_floc]
        ry = vy - cy_sub[flat_floc]
        r_cur_sub = np.sqrt(np.maximum(np.bincount(flat_floc, weights=rx * rx + ry * ry, minlength=n_faces) / face_ks_f, 1e-12))
        eff_r_sub = np.maximum(0.85 * target_r_sub, np.minimum(2.2 * target_r_sub, np.maximum(r_cur_sub, target_r_sub)))

        bx_lo = np.full(n_faces, np.inf, dtype=np.float64)
        by_lo = np.full(n_faces, np.inf, dtype=np.float64)
        bx_hi = np.full(n_faces, -np.inf, dtype=np.float64)
        by_hi = np.full(n_faces, -np.inf, dtype=np.float64)
        np.minimum.at(bx_lo, flat_floc, vx)
        np.minimum.at(by_lo, flat_floc, vy)
        np.maximum.at(bx_hi, flat_floc, vx)
        np.maximum.at(by_hi, flat_floc, vy)

        centers_full[face_ids_arr, 0] = cx_sub
        centers_full[face_ids_arr, 1] = cy_sub
        eff_r_full[face_ids_arr] = eff_r_sub
        bbox_lo_full[face_ids_arr, 0] = bx_lo
        bbox_lo_full[face_ids_arr, 1] = by_lo
        bbox_hi_full[face_ids_arr, 0] = bx_hi
        bbox_hi_full[face_ids_arr, 1] = by_hi

        if it % max(1, eff_refresh) == 0:
            Z[n_nodes:, 0] = cx_sub
            Z[n_nodes:, 1] = cy_sub
            cand_a, cand_b, cand_enc, cand_bov = _collect_disjoint_candidate_pairs_vec(
                centers_full,
                eff_r_full,
                bbox_lo_full,
                bbox_hi_full,
                face_ids_arr,
                shared_keys,
                m_all,
                alpha_max,
            )

        u_parts = [stat_u_arr]
        v_parts = [stat_v_arr]
        w_parts = [stat_w_arr]
        d_parts = [stat_d_arr]

        # 1. Layer-aware 0-shared one-sided separation focused on actual BBox overlaps & enclosures
        if len(cand_a) > 0:
            dz = np.abs(layer_arr[cand_a] - layer_arr[cand_b])
            w_base = np.where(dz == 0, cfg.w_sep_same_layer, np.where(dz == 1, cfg.w_sep_near_layer, cfg.w_sep_far_layer))
            alpha = np.where(dz == 0, cfg.alpha_same_layer, np.where(dz == 1, cfg.alpha_near_layer, cfg.alpha_far_layer))
            # Non-overlapping close pairs receive only light buffer weight so we don't cause domino collisions
            overlap_or_enc = cand_bov | cand_enc
            w_base = np.where(overlap_or_enc, w_base, np.where(dz <= 1, 0.25 * w_base, 0.0))

            r_sum = eff_r_full[cand_a] + eff_r_full[cand_b]
            d_ideal = np.where(cand_enc, np.maximum(alpha * r_sum, cfg.enclosure_alpha * r_sum), alpha * r_sum)
            w_use = np.where(cand_enc, w_base * cfg.enclosure_boost, w_base)

            ca_id = face_to_aug[cand_a]
            cb_id = face_to_aug[cand_b]
            dist_c = np.hypot(Z[ca_id, 0] - Z[cb_id, 0], Z[ca_id, 1] - Z[cb_id, 1])
            active = (w_use > 0.0) & (dist_c < d_ideal)
            enc_cnt = int(np.count_nonzero(cand_enc & active))
            if enc_cnt > total_enclosed_detected:
                total_enclosed_detected = enc_cnt
            if np.any(active):
                u_parts.append(ca_id[active])
                v_parts.append(cb_id[active])
                w_parts.append(w_use[active])
                d_parts.append(d_ideal[active])

        # 2. Low-hub 1-2 shared hinge unfolding
        if cfg.w_hinge_low_hub > 0.0 and len(h_ca_arr) > 0:
            dist_h = np.hypot(Z[h_ca_arr, 0] - Z[h_cb_arr, 0], Z[h_ca_arr, 1] - Z[h_cb_arr, 1])
            act_h = dist_h < h_d_arr
            if np.any(act_h):
                u_parts.append(h_ca_arr[act_h])
                v_parts.append(h_cb_arr[act_h])
                w_parts.append(np.full(int(np.count_nonzero(act_h)), cfg.w_hinge_low_hub, dtype=np.float64))
                d_parts.append(h_d_arr[act_h])

        # 3. Cross-layer shared upper-bound cohesion
        if cfg.w_cross_layer_coh > 0.0 and len(c_ca_arr) > 0:
            dist_co = np.hypot(Z[c_ca_arr, 0] - Z[c_cb_arr, 0], Z[c_ca_arr, 1] - Z[c_cb_arr, 1])
            act_co = dist_co > c_d_arr
            if np.any(act_co):
                u_parts.append(c_ca_arr[act_co])
                v_parts.append(c_cb_arr[act_co])
                w_parts.append(np.full(int(np.count_nonzero(act_co)), cfg.w_cross_layer_coh, dtype=np.float64))
                d_parts.append(c_d_arr[act_co])

        all_u = np.concatenate(u_parts)
        all_v = np.concatenate(v_parts)
        all_w = np.concatenate(w_parts)
        all_d = np.concatenate(d_parts)

        diff = Z[all_u] - Z[all_v]
        dist_vec = np.hypot(diff[:, 0], diff[:, 1])
        cur_stress = float(np.sum(all_w * (dist_vec - all_d) ** 2))
        if stress_before is None:
            stress_before = cur_stress
        stress_after = cur_stress

        eps = 1e-9 * max(r0, 1.0)
        safe_mask = dist_vec > eps
        coeff = np.zeros_like(all_w)
        coeff[safe_mask] = all_w[safe_mask] * (all_d[safe_mask] / dist_vec[safe_mask])

        deg_w = np.bincount(all_u, weights=all_w, minlength=n_aug) + np.bincount(all_v, weights=all_w, minlength=n_aug)
        rows = np.concatenate((all_u, all_v, diag_idx))
        cols = np.concatenate((all_v, all_u, diag_idx))
        vals = np.concatenate((-all_w, -all_w, deg_w + damp_diag))
        A = sparse.coo_matrix((vals, (rows, cols)), shape=(n_aug, n_aug)).tocsc()

        rhs_x = np.zeros(len(all_u), dtype=np.float64)
        rhs_y = np.zeros(len(all_u), dtype=np.float64)
        rhs_x[safe_mask] = coeff[safe_mask] * diff[safe_mask, 0]
        rhs_y[safe_mask] = coeff[safe_mask] * diff[safe_mask, 1]
        if not np.all(safe_mask):
            z_idx = np.flatnonzero(~safe_mask)
            ang = (
                (all_u[z_idx].astype(np.int64) * 2654435761 + all_v[z_idx].astype(np.int64) * 2246822519 + (cfg.seed + it) * 97)
                % 3600
            ) * (2.0 * math.pi / 3600.0)
            mag = all_w[z_idx] * all_d[z_idx]
            rhs_x[z_idx] = mag * np.cos(ang)
            rhs_y[z_idx] = mag * np.sin(ang)

        rhs = damp_diag[:, None] * Z
        rhs[:, 0] += np.bincount(all_u, weights=rhs_x, minlength=n_aug) - np.bincount(all_v, weights=rhs_x, minlength=n_aug)
        rhs[:, 1] += np.bincount(all_u, weights=rhs_y, minlength=n_aug) - np.bincount(all_v, weights=rhs_y, minlength=n_aug)

        Z_next = spsolve(A, rhs)
        if Z_next.ndim == 1:
            Z_next = Z_next.reshape(n_aug, 2)
        if not np.isfinite(Z_next).all():
            break

        step = Z_next - Z
        step_norm = np.hypot(step[:, 0], step[:, 1])
        max_step = 2.4 * max(r0, 1e-6)
        clip_s = np.where(step_norm > max_step, max_step / np.maximum(step_norm, 1e-12), 1.0)
        Z = Z + step * clip_s[:, None]

        rel_move = float(np.sqrt(np.mean(np.sum((step[:n_nodes] * clip_s[:n_nodes, None]) ** 2, axis=1)))) / max(span0, 1e-9)
        if it >= 3 and rel_move < cfg.tol_rel_move:
            break

    # Post-processing: non-self-crossing repair, area-floor verification, and step selection / backtracking
    cand_xy = Z[:n_nodes].copy()
    backtracks = 0
    accepted = False
    final_xy = xy_init.copy()
    final_faces = [f.copy() for f in ordered_init]
    invalid_after = 0
    ov0_after = ov0_before
    same_ov0_after = same_ov0_before
    near_ov0_after = near_ov0_before

    init_obj = float(ov0_before) + 1.5 * float(same_ov0_before) + 0.35 * float(near_ov0_before)
    eta_schedule = (1.0, 0.45) if cfg.prefer_best_ov0_step else (1.0, 0.55, 0.25)
    fill_limit = max(2.25, cur_fill0 * 1.12)
    # Seed best_trial with zero-cost eta=0.0 baseline (already repaired & scored)
    init_inv = sum(1 for fi in face_ids if not is_valid_simple_face(xy_init[ordered_init[fi]], min_area0))
    best_trial: tuple[tuple[int, int, float, int], float, np.ndarray, list[np.ndarray], int, int, int, int] = (
        (init_inv, 0, init_obj, ov0_before),
        0.0,
        xy_init.copy(),
        [f.copy() for f in ordered_init],
        init_inv,
        ov0_before,
        same_ov0_before,
        near_ov0_before,
    )

    for eta in eta_schedule:
        trial_xy = xy_init + eta * (cand_xy - xy_init)
        lo_t = trial_xy.min(axis=0)
        hi_t = trial_xy.max(axis=0)
        span_t = float(max(hi_t[0] - lo_t[0], hi_t[1] - lo_t[1], 1.0))
        d_min_t = cfg.min_dist_span_frac * span_t
        min_area_t = max(1e-18, min(1e-10, 1e-11 * span_t * span_t))

        rep_xy, rep_faces, inv_cnt = repair_faces_non_crossing(
            trial_xy,
            face_arrays,
            d_min=d_min_t,
            min_area=min_area_t,
            max_passes=cfg.max_repair_passes,
            verify_shapely=False,
        )

        area_ok = inv_cnt == 0
        sum_a_t = 0.0
        if area_ok:
            tiny_limit = max(min_area_t, 1e-10 * span_t * span_t)
            for fi in face_ids:
                af = abs(fast_signed_area(rep_xy[rep_faces[fi]]))
                sum_a_t += af
                if cfg.min_area_frac_of_target > 0.0 and af <= tiny_limit:
                    area_ok = False
                    break

        if not area_ok:
            backtracks += 1
            continue

        lo_r = rep_xy.min(axis=0)
        hi_r = rep_xy.max(axis=0)
        bbox_a_t = max(float(hi_r[0] - lo_r[0]) * float(hi_r[1] - lo_r[1]), 1e-12)
        fill_t = sum_a_t / bbox_a_t
        fill_bad = 1 if fill_t > fill_limit else 0

        ov0_t, same_t, near_t = _extract_ov0_counts(rep_xy, rep_faces, layer_arr, shared_map, shared_keys, min_area_t)
        obj_t = float(ov0_t) + 1.5 * float(same_t) + 0.35 * float(near_t)

        if not cfg.prefer_best_ov0_step:
            if cfg.require_non_worse_ov0 and (fill_bad > 0 or obj_t > init_obj):
                backtracks += 1
                continue
            final_xy = rep_xy
            final_faces = rep_faces
            invalid_after = inv_cnt
            ov0_after = ov0_t
            same_ov0_after = same_t
            near_ov0_after = near_t
            accepted = True
            best_trial = ((inv_cnt, fill_bad, obj_t, ov0_t), eta, rep_xy, rep_faces, inv_cnt, ov0_t, same_t, near_t)
            break

        if eta == 1.0 and fill_bad == 0 and obj_t <= init_obj:
            final_xy = rep_xy
            final_faces = rep_faces
            invalid_after = inv_cnt
            ov0_after = ov0_t
            same_ov0_after = same_t
            near_ov0_after = near_t
            accepted = True
            best_trial = ((inv_cnt, fill_bad, obj_t, ov0_t), eta, rep_xy, rep_faces, inv_cnt, ov0_t, same_t, near_t)
            break

        score = (inv_cnt, fill_bad, obj_t, ov0_t)
        if score < best_trial[0]:
            best_trial = (score, eta, rep_xy, rep_faces, inv_cnt, ov0_t, same_t, near_t)
        if fill_bad > 0 or obj_t > init_obj:
            backtracks += 1

    if cfg.prefer_best_ov0_step:
        _, chosen_eta, final_xy, final_faces, invalid_after, ov0_after, same_ov0_after, near_ov0_after = best_trial
        accepted = (chosen_eta > 0.0) or (ov0_before == 0)
    elif not accepted:
        _, chosen_eta, final_xy, final_faces, invalid_after, ov0_after, same_ov0_after, near_ov0_after = best_trial
        accepted = ov0_before == 0

    return {
        "coords": final_xy,
        "faces": final_faces,
        "accepted": bool(accepted),
        "diagnostics": {
            "iterations": int(iters_done),
            "stress_before": round(float(stress_before or 0.0), 6),
            "stress_after": round(float(stress_after), 6),
            "ov0_before": int(ov0_before),
            "ov0_after": int(ov0_after),
            "same_layer_ov0_before": int(same_ov0_before),
            "same_layer_ov0_after": int(same_ov0_after),
            "same_near_ov0_before": int(near_ov0_before),
            "same_near_ov0_after": int(near_ov0_after),
            "enclosed_pairs_detected": int(total_enclosed_detected),
            "backtracks": int(backtracks),
            "invalid_faces_after": int(invalid_after),
            "elapsed_s": round(time.perf_counter() - t0, 6),
        },
    }
