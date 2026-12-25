#!/usr/bin/env python3
"""High-speed, low-RAM, parity-verified evaluators for visnotes_fixed_height_final_01.

Builds on fixed_height_core, visnotes_readability_metrics, and visnotes_visibility
without modifying past experiment modules (gap_01..gap_05 remain untouched).

Key improvements over gap_03/core_fast.py:
1. Compact window crossing table:
   - compute_window_crossing_table_fast(..., cap=...) builds dict rows sized
     d_max + 1 (not full cap) and supports truncate_to_window=True /
     effective_crossing_cap(k, w_vis) = min(k, w_vis + 1).
   - compute_congestion_at_delta_eff_fast injects fast crossing tables using
     cap = min(K, w_vis + 1) (columns 6..K-1 are strictly zero for w_vis=5) and
     optionally reuses a shared layout context (ctx) to avoid redundant face
     extraction, penetration queries, and per-polygon affine_transform calls.
   - Uses vectorized NumPy X-sorted sweep-line instead of STRtree(shapely.box).
2. Monotonic per-pair clipped occlusion prefix cache for 0.20H full-width windows:
   - Uses exact distributivity P_v cap (U_i P_i) = U_i (P_v cap P_i) with
     vectorized shapely.intersection(pv, uppers), early saturation at vis == 0,
     and layer-ordered prefix visibility arrays (O(log K) lookup per window).
   - Avoids storing heavy Shapely polygon band_cache objects across sliding
     windows while preserving exact parity (<= 1e-12) vs core_fast.
   - Keeps clipped-pair cache helper and fallback compatibility with legacy
     band_cache dicts.
3. Vectorized NumPy AABB + segment crossing evaluator for x25d:
   - Eliminates per-azimuth LineString creation and STRtree rebuilds via cached
     X-overlapping face pairs, dynamic Y-shift filtering, cumsum segment-pair
     expansion, vectorized integer same-layer shared-node filtering, and
     _segments_intersect_vec(..., skip_endpoint_touch=True).
4. Memory & redundancy controls for 7.83 GiB hosts:
   - _MAX_SEG_PAIRS_PER_BATCH = 500_000 (cuts temporary NumPy peak RAM ~180 MB).
   - SharedXYContextCache (LRU cap=2) shares layer-independent XY geometry
     across greedy / fixedxy identical XY and across spacings.
   - CrossingTableCache (LRU cap=4) caches crossing tables by exact IEEE-754 key.
   - include_5dv_band=False by default, skip unused 18-deg base_proj_rings
     unless requested, Vis35Cache max_band_entries=1 by default.
5. Clean WF layer_heights serialization helpers so plotting never recomputes Shapely.
"""

from __future__ import annotations

from bisect import bisect_right
from collections import OrderedDict
import math
import time
from typing import Any, Sequence

import numpy as np
import shapely
from shapely import STRtree
from shapely.geometry.base import BaseGeometry
from shapely.ops import unary_union

from experiments.visnotes_fixed_height_gap_01.fixed_height_core import (
    AZIMUTHS,
    DEFAULT_ALPHA_MAX,
    DEFAULT_ALPHA_MIN,
    ELEVATION_PRIMARY,
    ELEVATION_SECONDARY,
    compute_height_references,
    compute_s_factor,
    solve_normalized_water_filling,
)
from experiments.visnotes_readability_metrics import (
    DEFAULT_CONGESTION_WEIGHTS_V4,
    DEFAULT_W_VIS,
    _CHUNK_PAIRS,
    _SEG_EPS,
    _build_segment_arrays_from_rings,
    _extract_face_rings_xy,
    _project_ring_points,
    _resolve_canvas_data,
    _segments_intersect_vec,
    compute_gap_crossing_density,
)
from experiments.visnotes_visibility import (
    CLEAN_SLIVER_REL_EPS,
    DEFAULT_BETA_PIL,
    DEFAULT_BETA_REG,
    DEFAULT_CLEAN_THRESHOLD,
    DEFAULT_EPS_C,
    DEFAULT_ETA,
    DEFAULT_MU,
    DEFAULT_SEVERE_THRESHOLD,
    PROJ_AREA_EPS,
    _clean_polygonal,
    _count_significant_polygon_components,
    _vertex_incident_edges,
    compute_gap_congestion,
    compute_gap_pillars,
    compute_penetration_info,
    compute_physical_pillar_length,
    count_overlap_violations,
    extract_layers,
    extract_normalized_faces,
    extract_overlaps_independent,
    projection_matrix,
)

# Bounded segment-pair batch size to cut temporary NumPy RAM on ~7.8 GiB hosts.
_MAX_SEG_PAIRS_PER_BATCH = 500_000
_BAND_TOL = 1e-12


# ---------------------------------------------------------------------------
# 0. Canonical keys, bounds helpers, and layer_heights serialization
# ---------------------------------------------------------------------------

def effective_crossing_cap(k_count: int, w_vis: int = DEFAULT_W_VIS) -> int:
    """Return minimal crossing-table column width needed for w_vis windowing."""
    k_int = max(1, int(k_count))
    w_int = max(1, int(w_vis))
    return min(k_int, w_int + 1)


def _float_bytes(arr: np.ndarray) -> bytes:
    """Canonical IEEE-754 little-endian byte key (normalizing -0.0 to +0.0)."""
    norm = np.asarray(arr, dtype=np.float64) + 0.0
    return np.ascontiguousarray(norm, dtype="<f8").tobytes()


def _heights_bytes_key(heights: np.ndarray) -> bytes:
    return _float_bytes(heights)


def compute_xy_key(data: dict[str, Any]) -> tuple[bytes, tuple[tuple[Any, ...], ...]]:
    """Build exact collision-free key for layer-independent XY geometry + face rings."""
    nodes = data.get("nodes", ())
    coords = np.array(
        [[float(n["x"]), float(n["y"])] for n in nodes],
        dtype=np.float64,
    ) if nodes else np.zeros((0, 2), dtype=np.float64)
    node_id_key = tuple(n["id"] for n in nodes)
    rings = tuple(tuple(edge.get("nodes", ())) for edge in data.get("hyperedges", ()))
    return (_float_bytes(coords), (node_id_key, rings))


def serialize_layer_heights(
    layer_heights: Sequence[float] | np.ndarray,
    *,
    z_spacing: dict[str, Any] | None = None,
    k_count: int | None = None,
    delta_ref: float | None = None,
    h_ref: float | None = None,
    s_factor: float | None = None,
) -> dict[str, Any]:
    """Serialize continuous layer heights (~40 floats) for Shapely-free plotting."""
    arr = np.asarray(layer_heights, dtype=np.float64)
    if arr.ndim != 1 or not np.all(np.isfinite(arr)):
        raise ValueError("layer_heights must be a finite 1D sequence.")
    k_val = len(arr) if k_count is None else int(k_count)
    heights = arr[:k_val]
    dh = np.diff(heights) if k_val >= 2 else np.empty(0, dtype=np.float64)
    out: dict[str, Any] = {
        "num_layers": k_val,
        "layer_heights": [float(v) for v in heights.tolist()],
        "delta_h": [float(v) for v in dh.tolist()],
        "total_height_unit": float(heights[-1] - heights[0]) if k_val >= 2 else 0.0,
    }
    if delta_ref is not None:
        out["delta_ref"] = float(delta_ref)
        out["total_height_phys"] = float(out["total_height_unit"] * float(delta_ref))
    if h_ref is not None:
        out["h_ref"] = float(h_ref)
    if s_factor is not None:
        out["s_factor"] = float(s_factor)
    if z_spacing is not None:
        for key in ("alpha_min", "alpha_max", "beta_pil", "beta_reg", "u_min", "u_max", "gap_ratio_max_min"):
            if key in z_spacing:
                out[key] = float(z_spacing[key])
    return out


def extract_serialized_layer_heights(
    obj: dict[str, Any],
    *,
    k_count: int | None = None,
) -> np.ndarray:
    """Extract float64 layer_heights directly from a WF dict, eval dict, or layout JSON."""
    raw = obj.get("layer_heights")
    if raw is None and isinstance(obj.get("z_spacing"), dict):
        raw = obj["z_spacing"].get("layer_heights")
    if raw is None:
        if k_count is not None:
            return np.arange(max(0, int(k_count)), dtype=np.float64)
        raise KeyError("Missing 'layer_heights' key in object.")
    arr = np.asarray(raw, dtype=np.float64)
    if arr.ndim != 1 or not np.all(np.isfinite(arr)):
        raise ValueError("Serialized layer_heights must be a finite 1D sequence.")
    if k_count is not None:
        if len(arr) < int(k_count):
            raise ValueError(f"Serialized layer_heights length {len(arr)} < K={k_count}.")
        arr = arr[:int(k_count)]
    return arr


def attach_wf_layer_heights(
    layout: dict[str, Any],
    wf_result: dict[str, Any],
    *,
    delta_ref: float,
    h_ref: float | None = None,
    k_ref: int | None = None,
    mode: str = "fixed_height_wf",
) -> dict[str, Any]:
    """Return a shallow-copied layout dict carrying serialized WF layer_heights."""
    heights = extract_serialized_layer_heights(wf_result)
    out = dict(layout)
    out["layer_heights"] = [float(v) for v in heights.tolist()]
    z_sp = serialize_layer_heights(
        heights,
        z_spacing=wf_result,
        delta_ref=delta_ref,
        h_ref=h_ref,
        s_factor=wf_result.get("s_factor"),
    )
    z_sp["mode"] = str(mode)
    z_sp["z_step_ratio"] = float(delta_ref)
    if k_ref is not None:
        z_sp["k_ref"] = int(k_ref)
    out["z_spacing"] = z_sp
    return out


# ---------------------------------------------------------------------------
# 1. Vectorized sweep-line, cumsum segment counter, & compact crossing table
# ---------------------------------------------------------------------------

def _sorted_x_overlap_pairs(
    xmin: np.ndarray,
    xmax: np.ndarray,
    *,
    eps: float = 0.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Return all canonical face pairs (u, v) with u < v whose X intervals overlap within eps."""
    n = len(xmin)
    if n < 2:
        empty = np.empty(0, dtype=np.int64)
        return empty, empty
    order = np.argsort(xmin, kind="mergesort")
    sx0 = xmin[order]
    sx1 = xmax[order]
    hi_arr = np.searchsorted(sx0, sx1 + eps, side="right")

    u_chunks: list[np.ndarray] = []
    v_chunks: list[np.ndarray] = []
    for i in range(n - 1):
        hi = int(hi_arr[i])
        if hi <= i + 1:
            continue
        oi = int(order[i])
        js = order[i + 1 : hi]
        ua = np.full(len(js), oi, dtype=np.int64)
        flip = ua > js
        if np.any(flip):
            u_chunks.append(np.where(flip, js, ua))
            v_chunks.append(np.where(flip, ua, js))
        else:
            u_chunks.append(ua)
            v_chunks.append(js)
    if not u_chunks:
        empty = np.empty(0, dtype=np.int64)
        return empty, empty
    return np.concatenate(u_chunks), np.concatenate(v_chunks)


def batch_count_face_pair_crossings_fast(
    pair_u: np.ndarray,
    pair_v: np.ndarray,
    segs_x0: np.ndarray,
    segs_y0: np.ndarray,
    segs_x1: np.ndarray,
    segs_y1: np.ndarray,
    seg_offsets: np.ndarray,
    seg_counts: np.ndarray,
    y_shift_u: float,
    *,
    chunk_pairs: int = _CHUNK_PAIRS,
    max_seg_pairs: int = _MAX_SEG_PAIRS_PER_BATCH,
) -> np.ndarray:
    """Bit-exact vectorized contour crossing counts using NumPy cumsum indexing."""
    n_pairs = len(pair_u)
    counts = np.zeros(n_pairs, dtype=np.int32)
    if n_pairs == 0:
        return counts

    start = 0
    while start < n_pairs:
        stop = min(n_pairs, start + int(chunk_pairs))
        pu_all = pair_u[start:stop]
        pv_all = pair_v[start:stop]
        ku_all = seg_counts[pu_all].astype(np.int64, copy=False)
        kv_all = seg_counts[pv_all].astype(np.int64, copy=False)
        prod_all = ku_all * kv_all
        total = int(prod_all.sum())
        if total == 0:
            start = stop
            continue

        if total > max_seg_pairs and (stop - start) > 1:
            cum = np.cumsum(prod_all)
            cut = int(np.searchsorted(cum, max_seg_pairs, side="right"))
            if cut < 1:
                cut = 1
            stop = start + cut
            pu_all = pair_u[start:stop]
            pv_all = pair_v[start:stop]
            ku_all = seg_counts[pu_all].astype(np.int64, copy=False)
            kv_all = seg_counts[pv_all].astype(np.int64, copy=False)
            prod_all = ku_all * kv_all
            total = int(prod_all.sum())

        chunk_len = stop - start
        nz_mask = prod_all > 0
        if bool(np.all(nz_mask)):
            pu = pu_all
            pv = pv_all
            kv = kv_all
            prod = prod_all
            nz_idx: np.ndarray | None = None
        else:
            nz_idx = np.flatnonzero(nz_mask)
            pu = pu_all[nz_idx]
            pv = pv_all[nz_idx]
            kv = kv_all[nz_idx]
            prod = prod_all[nz_idx]

        n_active = len(prod)
        pair_starts = np.empty(n_active, dtype=np.int64)
        pair_starts[0] = 0
        if n_active > 1:
            np.cumsum(prod[:-1], out=pair_starts[1:])

        local_pid = np.zeros(total, dtype=np.int64)
        if n_active > 1:
            local_pid[pair_starts[1:]] = 1
            np.cumsum(local_pid, out=local_pid)

        offset_in_pair = np.arange(total, dtype=np.int64) - pair_starts[local_pid]
        kv_rep = kv[local_pid]
        u_local, v_local = np.divmod(offset_in_pair, kv_rep)
        u_seg_idx = seg_offsets[pu[local_pid]] + u_local
        v_seg_idx = seg_offsets[pv[local_pid]] + v_local

        ax0 = segs_x0[u_seg_idx]
        ay0 = segs_y0[u_seg_idx] + y_shift_u
        ax1 = segs_x1[u_seg_idx]
        ay1 = segs_y1[u_seg_idx] + y_shift_u
        bx0 = segs_x0[v_seg_idx]
        by0 = segs_y0[v_seg_idx]
        bx1 = segs_x1[v_seg_idx]
        by1 = segs_y1[v_seg_idx]

        aabb = (
            (np.maximum(ax0, ax1) >= np.minimum(bx0, bx1) - _SEG_EPS)
            & (np.maximum(bx0, bx1) >= np.minimum(ax0, ax1) - _SEG_EPS)
            & (np.maximum(ay0, ay1) >= np.minimum(by0, by1) - _SEG_EPS)
            & (np.maximum(by0, by1) >= np.minimum(ay0, ay1) - _SEG_EPS)
        )
        if np.any(aabb):
            sub = np.flatnonzero(aabb)
            hits = _segments_intersect_vec(
                ax0[sub], ay0[sub], ax1[sub], ay1[sub],
                bx0[sub], by0[sub], bx1[sub], by1[sub],
                skip_endpoint_touch=True,
            )
            if np.any(hits):
                hit_pids = local_pid[sub[hits]]
                if nz_idx is not None:
                    hit_pids = nz_idx[hit_pids]
                counts[start:stop] = np.bincount(hit_pids, minlength=chunk_len).astype(np.int32)
        start = stop
    return counts


class CrossingTableCache:
    """Bounded LRU cache for compact window crossing tables keyed by exact XY & delta_vis."""

    def __init__(self, *, max_entries: int = 4) -> None:
        self.max_entries = max(0, int(max_entries))
        self._store: OrderedDict[tuple[Any, ...], dict[str, Any]] = OrderedDict()
        self.hits = 0
        self.misses = 0

    def get(self, key: tuple[Any, ...]) -> dict[str, Any] | None:
        val = self._store.get(key)
        if val is not None:
            self._store.move_to_end(key)
            self.hits += 1
        else:
            self.misses += 1
        return val

    def put(self, key: tuple[Any, ...], value: dict[str, Any]) -> None:
        if self.max_entries <= 0:
            return
        if key in self._store:
            self._store.move_to_end(key)
        self._store[key] = value
        while len(self._store) > self.max_entries:
            self._store.popitem(last=False)

    def clear(self) -> None:
        self._store.clear()


def compute_window_crossing_table_fast(
    data: dict[str, Any],
    cap: int,
    delta_vis: float,
    w_vis: int = DEFAULT_W_VIS,
    *,
    azimuths: Sequence[float] = AZIMUTHS,
    elevation: float = ELEVATION_PRIMARY,
    normalize_canvas: str | bool = "auto",
    xy_cache: dict[str, Any] | None = None,
    table_cache: CrossingTableCache | None = None,
    truncate_to_window: bool = False,
    max_seg_pairs: int = _MAX_SEG_PAIRS_PER_BATCH,
) -> dict[str, Any]:
    """Fast drop-in replacement for compute_window_crossing_table.

    Internal accumulation rows have compact width (d_max + 1) even when the
    caller requests cap > w_vis + 1 (e.g. NativeSearchV4 bounds safety), cutting
    dict memory by >20x on K=135 stacks. Pass truncate_to_window=True (or
    cap=effective_crossing_cap(K, w_vis)) for congestion / WF / scoring callers.
    """
    started_at = time.perf_counter()
    cap_in = int(cap)
    w_int = int(w_vis)
    if cap_in < 1:
        raise ValueError(f"cap must be >= 1, got {cap_in}.")
    if w_int < 1:
        raise ValueError(f"w_vis must be >= 1, got {w_int}.")
    if not (math.isfinite(delta_vis) and delta_vis > 0.0):
        raise ValueError(f"delta_vis must be finite and positive, got {delta_vis!r}.")

    cap_int = effective_crossing_cap(cap_in, w_int) if truncate_to_window else cap_in
    az_tuple = tuple(float(a) for a in azimuths)
    elev_f = float(elevation)

    cache_key: tuple[Any, ...] | None = None
    if table_cache is not None:
        xy_key = xy_cache["xy_key"] if (xy_cache is not None and "xy_key" in xy_cache) else compute_xy_key(data)
        d_key = _float_bytes(np.array([float(delta_vis)], dtype=np.float64))
        cache_key = (xy_key, cap_int, d_key, w_int, az_tuple, elev_f, str(normalize_canvas))
        cached = table_cache.get(cache_key)
        if cached is not None:
            return cached

    can_reuse_xy = (
        xy_cache is not None
        and tuple(xy_cache.get("azimuths", ())) == az_tuple
        and elev_f in xy_cache.get("ring_geom_by_elev", {})
        and str(normalize_canvas) == "never"
    )
    if can_reuse_xy:
        assert xy_cache is not None
        n_edges = int(xy_cache["n_edges"])
        face_eids = np.asarray(xy_cache["ring_eids"], dtype=np.int64)
        seg_counts = np.asarray(xy_cache["seg_counts"], dtype=np.int64)
        n_faces = len(face_eids)
        elev_ring_data = xy_cache["ring_geom_by_elev"][elev_f]
    else:
        canvas_data = _resolve_canvas_data(data, normalize_canvas=normalize_canvas)
        n_edges = len(canvas_data.get("hyperedges", ()))
        faces = _extract_face_rings_xy(canvas_data)
        n_faces = len(faces)
        face_eids = np.array([eid for eid, _, _, _ in faces], dtype=np.int64)
        seg_counts = np.array([len(pts) for _, _, pts, _ in faces], dtype=np.int64)
        elev_ring_data = None

    d_max = min(w_int, cap_int - 1)
    if n_faces < 2 or d_max < 1:
        res = {
            "pair_a": np.empty(0, dtype=np.int64),
            "pair_b": np.empty(0, dtype=np.int64),
            "table": np.zeros((0, cap_int), dtype=np.int32),
            "cap": cap_int,
            "w_vis": w_int,
            "delta_vis": float(delta_vis),
            "n_edges": n_edges,
            "elapsed_seconds": time.perf_counter() - started_at,
        }
        if table_cache is not None and cache_key is not None:
            table_cache.put(cache_key, res)
        return res

    row_width = d_max + 1
    accum: dict[int, np.ndarray] = {}

    for az_idx, az in enumerate(az_tuple):
        z_step = math.cos(math.radians(elev_f)) * float(delta_vis)
        if elev_ring_data is not None:
            rd = elev_ring_data[az_idx]
            sx0 = rd["sx0"]
            sy0 = rd["sy0"]
            sx1 = rd["sx1"]
            sy1 = rd["sy1"]
            seg_offsets = rd["offsets"]
            u_xmin = rd["xmin"]
            u_xmax = rd["xmax"]
            u_ymin = rd["ymin"]
            u_ymax = rd["ymax"]
            base_boxes = rd["base_boxes"]
        else:
            a, b, d_coef, e_coef, z_step = projection_matrix(az, elev_f, delta_vis)
            proj_rings = [_project_ring_points(pts, 0.0, a, b, d_coef, e_coef, z_step) for _, _, pts, _ in faces]
            bounds = np.array(
                [
                    (
                        float(r[:, 0].min()), float(r[:, 1].min()),
                        float(r[:, 0].max()), float(r[:, 1].max()),
                    )
                    for r in proj_rings
                ],
                dtype=np.float64,
            )
            u_xmin, u_ymin, u_xmax, u_ymax = bounds[:, 0], bounds[:, 1], bounds[:, 2], bounds[:, 3]
            base_boxes = shapely.box(u_xmin, u_ymin, u_xmax, u_ymax)
            segs = _build_segment_arrays_from_rings(proj_rings, face_eids.tolist(), None)
            sx0, sy0, sx1, sy1 = segs["x0"], segs["y0"], segs["x1"], segs["y1"]
            seg_offsets = segs["offsets"]

        max_shift = float(d_max) * z_step
        expanded_boxes = shapely.box(u_xmin, u_ymin, u_xmax, u_ymax + max_shift)
        cand_u, cand_v = STRtree(base_boxes).query(expanded_boxes, predicate="intersects")
        keep = cand_u < cand_v
        cand_u = cand_u[keep].astype(np.int64, copy=False)
        cand_v = cand_v[keep].astype(np.int64, copy=False)
        if not len(cand_u):
            continue

        for dist in range(1, d_max + 1):
            sh = float(dist) * z_step
            y_ok = (u_ymin[cand_u] + sh <= u_ymax[cand_v] + _SEG_EPS) & (
                u_ymin[cand_v] <= u_ymax[cand_u] + sh + _SEG_EPS
            )
            active = np.flatnonzero(y_ok)
            if not len(active):
                continue
            au = cand_u[active]
            av = cand_v[active]
            cnts = batch_count_face_pair_crossings_fast(
                au, av, sx0, sy0, sx1, sy1, seg_offsets, seg_counts, sh,
                max_seg_pairs=max_seg_pairs,
            )
            nz = np.flatnonzero(cnts > 0)
            for idx in nz.tolist():
                ea = int(face_eids[au[idx]])
                eb = int(face_eids[av[idx]])
                key = ea * n_edges + eb
                row = accum.get(key)
                if row is None:
                    row = np.zeros(row_width, dtype=np.int32)
                    accum[key] = row
                row[dist] += int(cnts[idx])

    if not accum:
        res = {
            "pair_a": np.empty(0, dtype=np.int64),
            "pair_b": np.empty(0, dtype=np.int64),
            "table": np.zeros((0, cap_int), dtype=np.int32),
            "cap": cap_int,
            "w_vis": w_int,
            "delta_vis": float(delta_vis),
            "n_edges": n_edges,
            "elapsed_seconds": time.perf_counter() - started_at,
        }
        if table_cache is not None and cache_key is not None:
            table_cache.put(cache_key, res)
        return res

    sorted_keys = sorted(accum.keys())
    n_rows = len(sorted_keys)
    pair_a = np.array([k // n_edges for k in sorted_keys], dtype=np.int64)
    pair_b = np.array([k % n_edges for k in sorted_keys], dtype=np.int64)
    if cap_int == row_width:
        table = np.ascontiguousarray(np.vstack([accum[k] for k in sorted_keys]), dtype=np.int32)
    else:
        table = np.zeros((n_rows, cap_int), dtype=np.int32)
        table[:, :row_width] = np.vstack([accum[k] for k in sorted_keys])

    res = {
        "pair_a": pair_a,
        "pair_b": pair_b,
        "table": table,
        "cap": cap_int,
        "w_vis": w_int,
        "delta_vis": float(delta_vis),
        "n_edges": n_edges,
        "elapsed_seconds": time.perf_counter() - started_at,
    }
    if table_cache is not None and cache_key is not None:
        table_cache.put(cache_key, res)
    return res


# ---------------------------------------------------------------------------
# 2. Grouped shapely.transform helpers & SharedXYContextCache
# ---------------------------------------------------------------------------

def _transform_linear_2d(
    geoms: np.ndarray,
    a: float,
    b: float,
    d_coef: float,
    e_coef: float,
) -> np.ndarray:
    """Apply exact 2D linear transform [[a, b], [d_coef, e_coef]] via vectorized shapely.transform."""
    def _fn(coords: np.ndarray) -> np.ndarray:
        out = np.empty_like(coords)
        out[:, 0] = a * coords[:, 0] + b * coords[:, 1]
        out[:, 1] = d_coef * coords[:, 0] + e_coef * coords[:, 1]
        return out

    return shapely.transform(geoms, _fn)


def _transform_shift_y(geoms: np.ndarray, shift_y: float) -> np.ndarray:
    """Apply exact vertical translation y -> y + shift_y via vectorized shapely.transform."""
    if shift_y == 0.0:
        return geoms

    def _fn(coords: np.ndarray) -> np.ndarray:
        out = coords.copy()
        out[:, 1] += shift_y
        return out

    return shapely.transform(geoms, _fn)


def _build_layer_groups(face_layers: np.ndarray) -> list[tuple[int, np.ndarray]]:
    """Group face indices by integer layer id for batch shapely.transform shifts."""
    if len(face_layers) == 0:
        return []
    groups: list[tuple[int, np.ndarray]] = []
    for layer_id in np.unique(face_layers).tolist():
        idxs = np.flatnonzero(face_layers == layer_id).astype(np.int64, copy=False)
        groups.append((int(layer_id), idxs))
    return groups


def _compute_x2d_from_ring_data(
    ring_geom: list[dict[str, Any]],
    ring_eids: np.ndarray,
    seg_offsets: np.ndarray,
    seg_counts: np.ndarray,
    seg_u_int: np.ndarray,
    seg_v_int: np.ndarray,
    *,
    max_seg_pairs: int = _MAX_SEG_PAIRS_PER_BATCH,
) -> int:
    """Count exact 2D contour crossings via vectorized NumPy sweep-line on azimuth-0 projected rings."""
    # NOTE: Because oblique projection [[a,b],[d,e]] at sin(pitch) > 0 is invertible,
    # its crossings match 2D crossings exactly when we evaluate directly on original 2D ring coords.
    if len(ring_eids) < 2:
        return 0
    rd = ring_geom[0]
    return _count_crossings_vectorized_arrays(
        rd["sx0"], rd["sy0"], rd["sx1"], rd["sy1"],
        seg_offsets, seg_counts,
        rd["ymin"], rd["ymax"],
        rd["x_cand_u"], rd["x_cand_v"],
        ring_eids,
        face_layers=None,
        face_heights=None,
        z_step=0.0,
        seg_u_int=seg_u_int,
        seg_v_int=seg_v_int,
        max_seg_pairs=max_seg_pairs,
    )["all"]


def _count_crossings_vectorized_arrays(
    sx0: np.ndarray,
    sy0: np.ndarray,
    sx1: np.ndarray,
    sy1: np.ndarray,
    seg_offsets: np.ndarray,
    seg_counts: np.ndarray,
    base_ymin: np.ndarray,
    base_ymax: np.ndarray,
    cand_u: np.ndarray,
    cand_v: np.ndarray,
    face_eids: np.ndarray,
    *,
    face_layers: np.ndarray | None,
    face_heights: np.ndarray | None,
    z_step: float,
    seg_u_int: np.ndarray | None,
    seg_v_int: np.ndarray | None,
    delta_ref: float = 0.0,
    w_vis: int = DEFAULT_W_VIS,
    band_delta_5dv: float | None = None,
    band_delta_020h: float | None = None,
    max_seg_pairs: int = _MAX_SEG_PAIRS_PER_BATCH,
) -> dict[str, int]:
    """Exact vectorized segment crossing counter matching _query_segment_crossings_strtree.

    Enforces:
      - eid[u] < eid[v]
      - 2D (face_layers is None): excludes any pair sharing a vertex ID.
      - 2.5D (face_layers is not None): excludes shared vertex IDs ONLY when same_z.
      - Non-parallel strict/T-junction crossings via _segments_intersect_vec(..., skip_endpoint_touch=True).
    """
    n_cands = len(cand_u)
    if n_cands == 0:
        return {"all": 0, "w5": 0, "b5dv": 0, "b020h": 0}

    if face_heights is not None and z_step != 0.0:
        shifts = face_heights * z_step
        ymin = base_ymin + shifts
        ymax = base_ymax + shifts
    else:
        shifts = None
        ymin = base_ymin
        ymax = base_ymax

    y_ok = (ymin[cand_u] <= ymax[cand_v] + _SEG_EPS) & (
        ymin[cand_v] <= ymax[cand_u] + _SEG_EPS
    )
    active = np.flatnonzero(y_ok)
    if not len(active):
        return {"all": 0, "w5": 0, "b5dv": 0, "b020h": 0}

    pair_u = cand_u[active]
    pair_v = cand_v[active]
    # Keep canonical face_eids order (ring_eids is strictly increasing so u < v => eid[u] < eid[v]).
    if face_eids[pair_u[0]] >= face_eids[pair_v[0]]:
        eid_ok = face_eids[pair_u] < face_eids[pair_v]
        if not np.all(eid_ok):
            pair_u = pair_u[eid_ok]
            pair_v = pair_v[eid_ok]

    n_pairs = len(pair_u)
    if n_pairs == 0:
        return {"all": 0, "w5": 0, "b5dv": 0, "b020h": 0}

    sum_all = 0
    sum_w5 = 0
    sum_b5dv = 0
    sum_b020h = 0
    has_bands = face_layers is not None and face_heights is not None
    phys_h = (face_heights * delta_ref) if (has_bands and delta_ref > 0.0) else None
    check_shared = (seg_u_int is not None and seg_v_int is not None)

    start = 0
    while start < n_pairs:
        stop = min(n_pairs, start + _CHUNK_PAIRS)
        pu_all = pair_u[start:stop]
        pv_all = pair_v[start:stop]
        ku_all = seg_counts[pu_all].astype(np.int64, copy=False)
        kv_all = seg_counts[pv_all].astype(np.int64, copy=False)
        prod_all = ku_all * kv_all
        total = int(prod_all.sum())
        if total == 0:
            start = stop
            continue

        if total > max_seg_pairs and (stop - start) > 1:
            cum = np.cumsum(prod_all)
            cut = int(np.searchsorted(cum, max_seg_pairs, side="right"))
            if cut < 1:
                cut = 1
            stop = start + cut
            pu_all = pair_u[start:stop]
            pv_all = pair_v[start:stop]
            ku_all = seg_counts[pu_all].astype(np.int64, copy=False)
            kv_all = seg_counts[pv_all].astype(np.int64, copy=False)
            prod_all = ku_all * kv_all
            total = int(prod_all.sum())

        nz_mask = prod_all > 0
        if bool(np.all(nz_mask)):
            pu, pv, kv, prod = pu_all, pv_all, kv_all, prod_all
        else:
            nz_idx = np.flatnonzero(nz_mask)
            pu, pv, kv, prod = pu_all[nz_idx], pv_all[nz_idx], kv_all[nz_idx], prod_all[nz_idx]

        n_active = len(prod)
        pair_starts = np.empty(n_active, dtype=np.int64)
        pair_starts[0] = 0
        if n_active > 1:
            np.cumsum(prod[:-1], out=pair_starts[1:])

        local_pid = np.zeros(total, dtype=np.int64)
        if n_active > 1:
            local_pid[pair_starts[1:]] = 1
            np.cumsum(local_pid, out=local_pid)

        offset_in_pair = np.arange(total, dtype=np.int64) - pair_starts[local_pid]
        u_local, v_local = np.divmod(offset_in_pair, kv[local_pid])
        fu = pu[local_pid]
        fv = pv[local_pid]
        ui = seg_offsets[fu] + u_local
        vi = seg_offsets[fv] + v_local

        ax0 = sx0[ui]
        ax1 = sx1[ui]
        bx0 = sx0[vi]
        bx1 = sx1[vi]
        if shifts is not None:
            su = shifts[fu]
            sv = shifts[fv]
            ay0 = sy0[ui] + su
            ay1 = sy1[ui] + su
            by0 = sy0[vi] + sv
            by1 = sy1[vi] + sv
        else:
            ay0 = sy0[ui]
            ay1 = sy1[ui]
            by0 = sy0[vi]
            by1 = sy1[vi]

        aabb = (
            (np.maximum(ax0, ax1) >= np.minimum(bx0, bx1) - _SEG_EPS)
            & (np.maximum(bx0, bx1) >= np.minimum(ax0, ax1) - _SEG_EPS)
            & (np.maximum(ay0, ay1) >= np.minimum(by0, by1) - _SEG_EPS)
            & (np.maximum(by0, by1) >= np.minimum(ay0, ay1) - _SEG_EPS)
        )
        if np.any(aabb):
            sub = np.flatnonzero(aabb)
            ui_s = ui[sub]
            vi_s = vi[sub]
            fu_s = fu[sub]
            fv_s = fv[sub]

            if check_shared:
                assert seg_u_int is not None and seg_v_int is not None
                shared = (
                    (seg_u_int[ui_s] == seg_u_int[vi_s])
                    | (seg_u_int[ui_s] == seg_v_int[vi_s])
                    | (seg_v_int[ui_s] == seg_u_int[vi_s])
                    | (seg_v_int[ui_s] == seg_v_int[vi_s])
                )
                if face_layers is None:
                    keep_ns = ~shared
                else:
                    same_z = face_layers[fu_s] == face_layers[fv_s]
                    keep_ns = ~(same_z & shared)
                if not np.all(keep_ns):
                    keep_idx = np.flatnonzero(keep_ns)
                    if not len(keep_idx):
                        start = stop
                        continue
                    sub = sub[keep_idx]
                    fu_s = fu_s[keep_idx]
                    fv_s = fv_s[keep_idx]

            hits = _segments_intersect_vec(
                ax0[sub], ay0[sub], ax1[sub], ay1[sub],
                bx0[sub], by0[sub], bx1[sub], by1[sub],
                skip_endpoint_touch=True,
            )
            n_hits = int(np.count_nonzero(hits))
            if n_hits:
                sum_all += n_hits
                if has_bands:
                    assert face_layers is not None
                    h_fu = fu_s[hits]
                    h_fv = fv_s[hits]
                    dl = np.abs(face_layers[h_fu] - face_layers[h_fv])
                    sum_w5 += int(np.count_nonzero((dl >= 1) & (dl <= int(w_vis))))
                    if phys_h is not None:
                        dh_phys = np.abs(phys_h[h_fu] - phys_h[h_fv])
                        if band_delta_5dv is not None:
                            sum_b5dv += int(np.count_nonzero(dh_phys <= float(band_delta_5dv) + _BAND_TOL))
                        if band_delta_020h is not None:
                            sum_b020h += int(np.count_nonzero(dh_phys <= float(band_delta_020h) + _BAND_TOL))
        start = stop

    return {"all": sum_all, "w5": sum_w5, "b5dv": sum_b5dv, "b020h": sum_b020h}


def _build_ring_geom_for_elev(
    ring_pts: list[np.ndarray],
    ring_eids: list[int],
    azimuths: tuple[float, ...],
    elev: float,
    delta_ref: float,
    *,
    need_ink: bool = True,
) -> tuple[list[dict[str, Any]], float]:
    """Build projected ring segment arrays & X-sweep candidate pairs for one elevation."""
    az_inks: list[float] = []
    out: list[dict[str, Any]] = []
    for az in azimuths:
        a, b, d_coef, e_coef, z_step = projection_matrix(az, elev, delta_ref)
        proj_rings = [_project_ring_points(pts, 0.0, a, b, d_coef, e_coef, z_step) for pts in ring_pts]
        if need_ink:
            az_len = 0.0
            for pr in proj_rings:
                az_len += float(np.sum(np.linalg.norm(np.roll(pr, -1, axis=0) - pr, axis=1)))
            az_inks.append(az_len)
        if proj_rings:
            bounds = np.array(
                [
                    (
                        float(r[:, 0].min()), float(r[:, 1].min()),
                        float(r[:, 0].max()), float(r[:, 1].max()),
                    )
                    for r in proj_rings
                ],
                dtype=np.float64,
            )
            cand_u, cand_v = _sorted_x_overlap_pairs(bounds[:, 0], bounds[:, 2], eps=_SEG_EPS)
            base_boxes = shapely.box(bounds[:, 0], bounds[:, 1], bounds[:, 2], bounds[:, 3])
            segs = _build_segment_arrays_from_rings(proj_rings, ring_eids, None)
            out.append({
                "sx0": segs["x0"],
                "sy0": segs["y0"],
                "sx1": segs["x1"],
                "sy1": segs["y1"],
                "offsets": segs["offsets"],
                "xmin": bounds[:, 0],
                "xmax": bounds[:, 2],
                "ymin": bounds[:, 1],
                "ymax": bounds[:, 3],
                "base_boxes": base_boxes,
                "x_cand_u": cand_u,
                "x_cand_v": cand_v,
                "z_step": float(z_step),
            })
        else:
            empty_f = np.empty(0, dtype=np.float64)
            empty_i = np.empty(0, dtype=np.int64)
            out.append({
                "sx0": empty_f, "sy0": empty_f, "sx1": empty_f, "sy1": empty_f,
                "offsets": np.array([0], dtype=np.int64),
                "xmin": empty_f, "xmax": empty_f,
                "ymin": empty_f, "ymax": empty_f,
                "base_boxes": np.empty(0, dtype=object),
                "x_cand_u": empty_i, "x_cand_v": empty_i,
                "z_step": float(z_step),
            })
    ink = float(np.mean(az_inks)) if az_inks else 0.0
    return out, ink


def _build_base_polys_for_elev(
    face_polys_arr: np.ndarray,
    azimuths: tuple[float, ...],
    elev: float,
    delta_ref: float,
) -> list[tuple[np.ndarray, float]]:
    """Build base projected polygon arrays at z=0 for each azimuth."""
    out: list[tuple[np.ndarray, float]] = []
    for az in azimuths:
        a, b, d_coef, e_coef, z_step = projection_matrix(az, elev, delta_ref)
        if len(face_polys_arr):
            polys_0 = _transform_linear_2d(face_polys_arr, a, b, d_coef, e_coef)
        else:
            polys_0 = np.empty(0, dtype=object)
        out.append((polys_0, float(z_step)))
    return out


class SharedXYContextCache:
    """Bounded LRU cache sharing layer-independent XY geometry across layouts & spacings."""

    def __init__(self, *, max_entries: int = 2) -> None:
        self.max_entries = max(0, int(max_entries))
        self._store: OrderedDict[tuple[Any, ...], dict[str, Any]] = OrderedDict()
        self.hits = 0
        self.misses = 0

    def get(self, key: tuple[Any, ...]) -> dict[str, Any] | None:
        val = self._store.get(key)
        if val is not None:
            self._store.move_to_end(key)
            self.hits += 1
        else:
            self.misses += 1
        return val

    def put(self, key: tuple[Any, ...], value: dict[str, Any]) -> None:
        if self.max_entries <= 0:
            return
        if key in self._store:
            self._store.move_to_end(key)
        self._store[key] = value
        while len(self._store) > self.max_entries:
            self._store.popitem(last=False)

    def clear(self) -> None:
        self._store.clear()


def build_xy_geometry_cache(
    data: dict[str, Any],
    *,
    delta_ref: float,
    azimuths: Sequence[float] = AZIMUTHS,
    elevation_primary: float = ELEVATION_PRIMARY,
    elevation_secondary: float = ELEVATION_SECONDARY,
    include_secondary_elev: bool = True,
    include_secondary_rings: bool = False,
    shared_xy_cache: SharedXYContextCache | None = None,
) -> dict[str, Any]:
    """Precompute layer-independent XY geometry once (shared by greedy/fixedxy & spacings)."""
    az_tuple = tuple(float(a) for a in azimuths)
    elev_prim = float(elevation_primary)
    elev_sec = float(elevation_secondary)
    d_ref = float(delta_ref)
    xy_key = compute_xy_key(data)
    cache_key = (xy_key, az_tuple, elev_prim, elev_sec)

    xy_geom: dict[str, Any] | None = None
    if shared_xy_cache is not None:
        xy_geom = shared_xy_cache.get(cache_key)

    if xy_geom is None:
        overlaps = extract_overlaps_independent(data)
        n_shared_pillars = sum(1 for _, inc in _vertex_incident_edges(data) if len(inc) >= 2)
        faces = extract_normalized_faces(data)
        face_eids = [eid for eid, _, _ in faces]
        face_polys = [poly for _, poly, _ in faces]
        face_polys_arr = np.asarray(face_polys, dtype=object) if face_polys else np.empty(0, dtype=object)
        face_norm_areas = np.array([area for _, _, area in faces], dtype=np.float64)
        base_single_comp = np.array(
            [
                _count_significant_polygon_components(
                    poly, max(PROJ_AREA_EPS, CLEAN_SLIVER_REL_EPS * float(poly.area)),
                ) == 1
                for poly in face_polys
            ],
            dtype=bool,
        )
        med_face_area = float(np.median(face_norm_areas)) if len(face_norm_areas) else 0.0

        ring_faces = _extract_face_rings_xy(data)
        ring_eids = [eid for eid, _, _, _ in ring_faces]
        ring_rids = [rids for _, rids, _, _ in ring_faces]
        ring_pts = [pts for _, _, pts, _ in ring_faces]
        seg_counts = np.array([len(pts) for pts in ring_pts], dtype=np.int64)
        seg_offsets = np.zeros(len(ring_pts) + 1, dtype=np.int64)
        if len(seg_counts):
            np.cumsum(seg_counts, out=seg_offsets[1:])

        node_to_int = {n["id"]: idx for idx, n in enumerate(data.get("nodes", ()))}
        seg_u_list: list[int] = []
        seg_v_list: list[int] = []
        for rids in ring_rids:
            mapped = [node_to_int[nid] for nid in rids]
            seg_u_list.extend(mapped)
            seg_v_list.extend(mapped[1:] + mapped[:1])
        seg_u_int = np.asarray(seg_u_list, dtype=np.int32)
        seg_v_int = np.asarray(seg_v_list, dtype=np.int32)

        # Compute exact 2D crossings using original 2D ring coords with vectorized sweep-line.
        if len(ring_pts) >= 2:
            bounds_2d = np.array(
                [
                    (
                        float(r[:, 0].min()), float(r[:, 1].min()),
                        float(r[:, 0].max()), float(r[:, 1].max()),
                    )
                    for r in ring_pts
                ],
                dtype=np.float64,
            )
            cu_2d, cv_2d = _sorted_x_overlap_pairs(bounds_2d[:, 0], bounds_2d[:, 2], eps=_SEG_EPS)
            segs_2d = _build_segment_arrays_from_rings(ring_pts, ring_eids, None)
            x2d = _count_crossings_vectorized_arrays(
                segs_2d["x0"], segs_2d["y0"], segs_2d["x1"], segs_2d["y1"],
                segs_2d["offsets"], seg_counts,
                bounds_2d[:, 1], bounds_2d[:, 3],
                cu_2d, cv_2d,
                np.asarray(ring_eids, dtype=np.int64),
                face_layers=None,
                face_heights=None,
                z_step=0.0,
                seg_u_int=seg_u_int,
                seg_v_int=seg_v_int,
            )["all"]
        else:
            x2d = 0

        ring_geom_prim, ink_prim = _build_ring_geom_for_elev(
            ring_pts, ring_eids, az_tuple, elev_prim, d_ref, need_ink=True,
        )
        base_polys_prim = _build_base_polys_for_elev(face_polys_arr, az_tuple, elev_prim, d_ref)

        xy_geom = {
            "xy_key": xy_key,
            "n_edges": len(data.get("hyperedges", ())),
            "delta_ref_base": d_ref,
            "azimuths": az_tuple,
            "elevation_primary": elev_prim,
            "elevation_secondary": elev_sec,
            "overlaps": overlaps,
            "n_shared_pillars": int(n_shared_pillars),
            "face_eids": face_eids,
            "face_polys": face_polys,
            "face_polys_arr": face_polys_arr,
            "face_norm_areas": face_norm_areas,
            "base_single_comp": base_single_comp,
            "med_face_area": med_face_area,
            "ring_eids": ring_eids,
            "ring_rids": ring_rids,
            "ring_pts": ring_pts,
            "seg_counts": seg_counts,
            "seg_offsets": seg_offsets,
            "seg_u_int": seg_u_int,
            "seg_v_int": seg_v_int,
            "x2d": int(x2d),
            "edge_node_sets": [frozenset(edge.get("nodes", ())) for edge in data.get("hyperedges", ())],
            "contour_ink_by_elev": {elev_prim: ink_prim},
            "ring_geom_by_elev": {elev_prim: ring_geom_prim},
            "base_polys_by_elev": {elev_prim: base_polys_prim},
        }
        if shared_xy_cache is not None:
            shared_xy_cache.put(cache_key, xy_geom)

    # Lazily populate secondary 18-deg polygons / rings ONLY if requested.
    if include_secondary_elev and elev_sec not in xy_geom["base_polys_by_elev"]:
        xy_geom["base_polys_by_elev"][elev_sec] = _build_base_polys_for_elev(
            xy_geom["face_polys_arr"], az_tuple, elev_sec, float(xy_geom["delta_ref_base"]),
        )
    if include_secondary_rings and elev_sec not in xy_geom["ring_geom_by_elev"]:
        rg_sec, ink_sec = _build_ring_geom_for_elev(
            xy_geom["ring_pts"], xy_geom["ring_eids"], az_tuple, elev_sec,
            float(xy_geom["delta_ref_base"]), need_ink=True,
        )
        xy_geom["ring_geom_by_elev"][elev_sec] = rg_sec
        xy_geom["contour_ink_by_elev"][elev_sec] = ink_sec
    return xy_geom


def build_layout_context_fast(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    *,
    delta_ref: float,
    azimuths: Sequence[float] = AZIMUTHS,
    elevation_primary: float = ELEVATION_PRIMARY,
    elevation_secondary: float = ELEVATION_SECONDARY,
    penetration_mode: str = "inclusive",
    layout_key: str = "",
    shared_xy_cache: SharedXYContextCache | None = None,
    xy_cache: dict[str, Any] | None = None,
    include_secondary_elev: bool = True,
    include_secondary_rings: bool = False,
) -> dict[str, Any]:
    """Build layout context reusing shared XY geometry and skipping unused 18-deg rings."""
    d_ref = float(delta_ref)
    elev_prim = float(elevation_primary)
    elev_sec = float(elevation_secondary)
    az_tuple = tuple(float(a) for a in azimuths)

    xy_geom = (
        xy_cache
        if xy_cache is not None
        else build_xy_geometry_cache(
            data,
            delta_ref=d_ref,
            azimuths=az_tuple,
            elevation_primary=elev_prim,
            elevation_secondary=elev_sec,
            include_secondary_elev=include_secondary_elev,
            include_secondary_rings=include_secondary_rings,
            shared_xy_cache=shared_xy_cache,
        )
    )
    if include_secondary_elev and elev_sec not in xy_geom["base_polys_by_elev"]:
        xy_geom["base_polys_by_elev"][elev_sec] = _build_base_polys_for_elev(
            xy_geom["face_polys_arr"], az_tuple, elev_sec, float(xy_geom["delta_ref_base"]),
        )
    if include_secondary_rings and elev_sec not in xy_geom["ring_geom_by_elev"]:
        rg_sec, ink_sec = _build_ring_geom_for_elev(
            xy_geom["ring_pts"], xy_geom["ring_eids"], az_tuple, elev_sec,
            float(xy_geom["delta_ref_base"]), need_ink=True,
        )
        xy_geom["ring_geom_by_elev"][elev_sec] = rg_sec
        xy_geom["contour_ink_by_elev"][elev_sec] = ink_sec

    z = extract_layers(data, layers)
    n_edges = len(z)
    k_count = int(z.max()) + 1 if n_edges else 0
    used_layers = int(len(np.unique(z))) if n_edges else 0
    empty_layer_count = int(k_count - used_layers)

    overlaps = xy_geom["overlaps"]
    overlap_violations = count_overlap_violations(data, z, overlaps=overlaps)
    pen_info = compute_penetration_info(
        data, z, num_layers=k_count, penetration_mode=penetration_mode,
    )
    gap_pillars = compute_gap_pillars(data, z, num_layers=k_count)
    b_int = float(compute_physical_pillar_length(data, z, None))

    face_eids = xy_geom["face_eids"]
    face_layers = np.array([int(z[eid]) for eid in face_eids], dtype=np.int64)
    layer_groups = _build_layer_groups(face_layers)
    ring_eids = xy_geom["ring_eids"]
    ring_layers = np.array([int(z[eid]) for eid in ring_eids], dtype=np.int64)

    # Layer-grouped projected polygons at z=0 with z_step scaled strictly to this ctx's delta_ref.
    base_proj_polys_by_layer: dict[float, list[tuple[list[tuple[int, np.ndarray, np.ndarray]], float]]] = {}
    for elev in (elev_prim, elev_sec):
        if elev not in xy_geom["base_polys_by_elev"]:
            continue
        z_step_elev = math.cos(math.radians(elev)) * d_ref
        per_az_layered: list[tuple[list[tuple[int, np.ndarray, np.ndarray]], float]] = []
        for polys_0_arr, _ in xy_geom["base_polys_by_elev"][elev]:
            layered = (
                [(layer_id, idxs, polys_0_arr[idxs]) for layer_id, idxs in layer_groups]
                if len(polys_0_arr)
                else []
            )
            per_az_layered.append((layered, z_step_elev))
        base_proj_polys_by_layer[elev] = per_az_layered

    return {
        "data": data,
        "layout_key": str(layout_key),
        "xy_cache": xy_geom,
        "xy_key": xy_geom["xy_key"],
        "z": z,
        "n_edges": n_edges,
        "k_count": k_count,
        "used_layers": used_layers,
        "empty_layer_count": empty_layer_count,
        "delta_ref": d_ref,
        "azimuths": az_tuple,
        "elevation_primary": elev_prim,
        "elevation_secondary": elev_sec,
        "penetration_mode": str(penetration_mode),
        "overlaps": overlaps,
        "overlap_violations": int(overlap_violations),
        "pen_info": {
            "inclusive": int(pen_info["inclusive"]),
            "strict": int(pen_info["strict"]),
            "boundary": int(pen_info["boundary"]),
            "active": int(pen_info["active"]),
        },
        "gap_piercings": np.asarray(pen_info["gap_piercings"], dtype=np.float64),
        "gap_pillars": gap_pillars,
        "n_shared_pillars": xy_geom["n_shared_pillars"],
        "b_int": b_int,
        "face_eids": face_eids,
        "face_polys": xy_geom["face_polys"],
        "face_norm_areas": xy_geom["face_norm_areas"],
        "face_layers": face_layers,
        "layer_groups": layer_groups,
        "base_single_comp": xy_geom["base_single_comp"],
        "med_face_area": xy_geom["med_face_area"],
        "ring_eids": ring_eids,
        "ring_rids": xy_geom["ring_rids"],
        "ring_layers": ring_layers,
        "x2d": xy_geom["x2d"],
        "contour_ink_by_elev": dict(xy_geom["contour_ink_by_elev"]),
        "base_proj_polys_by_layer": base_proj_polys_by_layer,
    }


# ---------------------------------------------------------------------------
# 3. Fast congestion wrapper (ctx reuse + compact crossing table cap=min(K,w+1))
# ---------------------------------------------------------------------------

def _compute_gap_occlusion_density_from_ctx(
    ctx: dict[str, Any],
    *,
    num_layers: int,
    mu: float,
    eta: float,
    elevation: float,
    z_step_ratio: float,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Exact occlusion density reusing ctx base projected polygons & grouped shapely.transform."""
    n_gaps = max(0, int(num_layers) - 1)
    if n_gaps == 0 or len(ctx["z"]) == 0:
        empty = np.zeros(n_gaps, dtype=np.float64)
        return empty, empty.copy(), 0.0

    face_norm_areas = ctx["face_norm_areas"]
    n_faces = len(face_norm_areas)
    if n_faces < 2:
        zeros = np.zeros(n_gaps, dtype=np.float64)
        return zeros, zeros.copy(), 0.0

    elev = float(elevation)
    layered_by_az = ctx["base_proj_polys_by_layer"].get(elev)
    if layered_by_az is None:
        return (
            np.zeros(n_gaps, dtype=np.float64),
            np.zeros(n_gaps, dtype=np.float64),
            0.0,
        )

    face_eids = ctx["face_eids"]
    face_layers = ctx["face_layers"]
    edge_node_sets = ctx["xy_cache"]["edge_node_sets"]
    jacobian = math.sin(math.radians(elev))
    z_step_eff = math.cos(math.radians(elev)) * float(z_step_ratio)
    n_az = len(layered_by_az)

    pair_inter_sum: dict[tuple[int, int], float] = {}
    for layered, _ in layered_by_az:
        proj_polys = np.empty(n_faces, dtype=object)
        for layer_id, idxs, base_arr in layered:
            proj_polys[idxs] = _transform_shift_y(base_arr, float(layer_id) * z_step_eff)
        left, right = STRtree(proj_polys).query(proj_polys, predicate="intersects")
        if not len(left):
            continue
        mask = face_layers[left] > face_layers[right]
        up_idx = left[mask]
        lo_idx = right[mask]
        if not len(up_idx):
            continue
        inter_areas = shapely.area(shapely.intersection(proj_polys[up_idx], proj_polys[lo_idx]))
        for u_pos, v_pos, area_val in zip(up_idx.tolist(), lo_idx.tolist(), inter_areas.tolist(), strict=True):
            if area_val > PROJ_AREA_EPS:
                key = (u_pos, v_pos)
                pair_inter_sum[key] = pair_inter_sum.get(key, 0.0) + area_val

    diff = np.zeros(int(num_layers), dtype=np.float64)
    omega_total = 0.0
    for (u_pos, v_pos), area_sum in pair_inter_sum.items():
        bar_i = area_sum / float(n_az)
        denom = face_norm_areas[v_pos] * jacobian
        if denom <= 0.0:
            continue
        rho = min(1.0, max(0.0, bar_i / denom))
        psi = rho + float(eta) * (rho * rho)
        u_eid = face_eids[u_pos]
        v_eid = face_eids[v_pos]
        if edge_node_sets[u_eid].isdisjoint(edge_node_sets[v_eid]):
            coeff = 1.0
        else:
            kappa = max(0.0, 1.0 - (face_norm_areas[v_pos] / face_norm_areas[u_pos]))
            coeff = float(mu) * kappa
        contrib = coeff * psi
        if contrib <= 0.0:
            continue
        omega_total += contrib
        zu = int(face_layers[u_pos])
        zv = int(face_layers[v_pos])
        per_gap = contrib / float(zu - zv)
        diff[zv] += per_gap
        if zu < int(num_layers):
            diff[zu] -= per_gap

    raw_occ = np.maximum(0.0, np.cumsum(diff[:n_gaps], dtype=np.float64))
    mean_occ = float(raw_occ.mean()) if n_gaps > 0 else 0.0
    norm_occ = (raw_occ / mean_occ) if mean_occ > 0.0 else np.zeros(n_gaps, dtype=np.float64)
    return raw_occ, norm_occ, float(omega_total)


def compute_congestion_at_delta_eff_fast(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    *,
    delta_eff: float,
    num_layers: int | None = None,
    crossing_table: dict[str, Any] | None = None,
    ctx: dict[str, Any] | None = None,
    table_cache: CrossingTableCache | None = None,
    w_vis: int = DEFAULT_W_VIS,
    eps_c: float = DEFAULT_EPS_C,
    w_occ: float = DEFAULT_CONGESTION_WEIGHTS_V4[0],
    w_pierce: float = DEFAULT_CONGESTION_WEIGHTS_V4[1],
    w_dens: float = DEFAULT_CONGESTION_WEIGHTS_V4[2],
    w_xing: float = DEFAULT_CONGESTION_WEIGHTS_V4[3],
    mu: float = DEFAULT_MU,
    eta: float = DEFAULT_ETA,
    density_mode: str = "area",
    penetration_mode: str = "inclusive",
    use_crossing_density: bool = True,
    azimuths: Sequence[float] = AZIMUTHS,
    elevation: float = ELEVATION_PRIMARY,
) -> dict[str, Any]:
    """Fast bit-exact congestion wrapper with mandatory cap=min(K, w_vis+1) crossing table."""
    d_eff = float(delta_eff)
    if not math.isfinite(d_eff) or d_eff <= 0.0:
        raise ValueError(f"delta_eff must be finite and strictly positive, got {delta_eff!r}.")

    started_at = time.perf_counter()
    z = ctx["z"] if ctx is not None else extract_layers(data, layers)
    k_count = (int(z.max()) + 1 if len(z) else 0) if num_layers is None else int(num_layers)
    n_gaps = max(0, k_count - 1)
    if n_gaps == 0:
        empty_f: list[float] = []
        return {
            "num_layers": k_count,
            "delta_eff": d_eff,
            "pillars": [],
            "congestion": empty_f,
            "occlusion_raw": empty_f,
            "occlusion_density": empty_f,
            "occlusion_nonzero_gaps": 0,
            "omega_asym_total": 0.0,
            "piercing_raw": empty_f,
            "piercing_density": empty_f,
            "layer_density_raw": empty_f,
            "layer_density": empty_f,
            "crossing_raw": empty_f,
            "crossing_density": empty_f,
            "crossing_nonzero_gaps": 0,
            "window_crossing_total": 0.0,
            "max_norm_occ": 0.0,
            "max_norm_xing": 0.0,
            "crossing_table_seconds": 0.0,
            "elapsed_seconds": time.perf_counter() - started_at,
        }

    elev_f = float(elevation)
    az_tuple = tuple(float(a) for a in azimuths)
    can_use_ctx = (
        ctx is not None
        and int(ctx.get("k_count", -1)) == k_count
        and tuple(ctx.get("azimuths", ())) == az_tuple
        and elev_f in ctx.get("base_proj_polys_by_layer", {})
        and str(ctx.get("penetration_mode", "inclusive")) == str(penetration_mode)
    )

    if can_use_ctx:
        assert ctx is not None
        pillars = ctx["gap_pillars"]
        raw_occ, norm_occ, omega_total = _compute_gap_occlusion_density_from_ctx(
            ctx, num_layers=k_count, mu=mu, eta=eta, elevation=elev_f, z_step_ratio=d_eff,
        )
        raw_pierce = ctx["gap_piercings"]
        mean_pierce = float(raw_pierce.mean())
        norm_pierce = (raw_pierce / mean_pierce) if mean_pierce > 0.0 else np.zeros(n_gaps, dtype=np.float64)

        layer_load = np.zeros(k_count, dtype=np.float64)
        if density_mode == "area":
            np.add.at(layer_load, ctx["face_layers"], ctx["face_norm_areas"])
        else:
            np.add.at(layer_load, z, 1.0)
        raw_dens = np.sqrt(np.maximum(0.0, layer_load[:-1] * layer_load[1:]))
        mean_dens = float(raw_dens.mean())
        norm_dens = (raw_dens / mean_dens) if mean_dens > 0.0 else np.zeros(n_gaps, dtype=np.float64)
    else:
        gap_stats = compute_gap_congestion(
            data,
            z,
            num_layers=k_count,
            eps_c=eps_c,
            w_occ=w_occ,
            w_pierce=w_pierce,
            w_dens=w_dens,
            mu=mu,
            eta=eta,
            density_mode=density_mode,
            penetration_mode=penetration_mode,
            azimuths=az_tuple,
            elevation=elev_f,
            z_step_ratio=d_eff,
        )
        pillars = gap_stats["pillars"]
        raw_occ = gap_stats["occlusion_raw"]
        norm_occ = gap_stats["occlusion_density"]
        omega_total = float(gap_stats["omega_asym_total"])
        raw_pierce = gap_stats["piercing_raw"]
        norm_pierce = gap_stats["piercing_density"]
        raw_dens = gap_stats["layer_density_raw"]
        norm_dens = gap_stats["layer_density"]

    xing_table_sec = 0.0
    if use_crossing_density and w_xing > 0.0:
        cap_needed = effective_crossing_cap(k_count, w_vis)
        need_build = (
            crossing_table is None
            or int(crossing_table.get("cap", 0)) < cap_needed
            or not math.isclose(
                float(crossing_table.get("delta_vis", -1.0)),
                d_eff,
                rel_tol=1e-9,
                abs_tol=1e-12,
            )
            or int(crossing_table.get("w_vis", -1)) != int(w_vis)
        )
        if need_build:
            tbl = compute_window_crossing_table_fast(
                data,
                cap_needed,
                d_eff,
                w_vis=w_vis,
                azimuths=az_tuple,
                elevation=elev_f,
                normalize_canvas="never",
                xy_cache=(ctx.get("xy_cache") if ctx is not None else None),
                table_cache=table_cache,
                truncate_to_window=True,
            )
            xing_table_sec = float(tbl["elapsed_seconds"])
        else:
            tbl = crossing_table
        raw_x, norm_x, xing_total = compute_gap_crossing_density(tbl, z, num_layers=k_count)
    else:
        raw_x = np.zeros(n_gaps, dtype=np.float64)
        norm_x = np.zeros(n_gaps, dtype=np.float64)
        xing_total = 0.0

    congestion = (
        float(eps_c)
        + float(w_occ) * norm_occ
        + float(w_pierce) * norm_pierce
        + float(w_dens) * norm_dens
        + (float(w_xing) * norm_x if use_crossing_density else 0.0)
    )
    return {
        "num_layers": k_count,
        "delta_eff": d_eff,
        "pillars": [int(v) for v in np.asarray(pillars).tolist()],
        "congestion": congestion.tolist(),
        "occlusion_raw": raw_occ.tolist(),
        "occlusion_density": norm_occ.tolist(),
        "occlusion_nonzero_gaps": int(np.count_nonzero(raw_occ > 0.0)),
        "omega_asym_total": float(omega_total),
        "piercing_raw": raw_pierce.tolist(),
        "piercing_density": norm_pierce.tolist(),
        "layer_density_raw": raw_dens.tolist(),
        "layer_density": norm_dens.tolist(),
        "crossing_raw": raw_x.tolist(),
        "crossing_density": norm_x.tolist(),
        "crossing_nonzero_gaps": int(np.count_nonzero(raw_x > 0.0)),
        "window_crossing_total": float(xing_total),
        "max_norm_occ": float(np.max(norm_occ)) if len(norm_occ) else 0.0,
        "max_norm_xing": float(np.max(norm_x)) if len(norm_x) else 0.0,
        "crossing_table_seconds": xing_table_sec,
        "elapsed_seconds": time.perf_counter() - started_at,
    }


# ---------------------------------------------------------------------------
# 4. Vis35Cache (default max_band_entries=1)
# ---------------------------------------------------------------------------

class Vis35Cache:
    """Exact IEEE-754-keyed LRU cache for reusing vis35, vis18, band, and crossing evaluations."""

    def __init__(
        self,
        *,
        max_band_entries: int = 1,
        max_scalar_entries: int = 256,
    ) -> None:
        self.max_band_entries = max(0, int(max_band_entries))
        self.max_scalar_entries = max(1, int(max_scalar_entries))
        self._vis_scalars: OrderedDict[tuple[str, float, bytes], dict[str, Any]] = OrderedDict()
        self._band_caches: OrderedDict[tuple[str, float, bytes], dict[str, Any]] = OrderedDict()
        self._band_results: OrderedDict[tuple[str, float, bytes, float, bool], dict[str, Any]] = OrderedDict()
        self._crossing_results: OrderedDict[tuple[Any, ...], dict[str, float]] = OrderedDict()
        self.hits_vis35 = 0
        self.misses_vis35 = 0
        self.hits_vis18 = 0
        self.misses_vis18 = 0
        self.hits_band = 0
        self.misses_band = 0
        self.hits_xing = 0
        self.misses_xing = 0

    @staticmethod
    def make_heights_key(
        heights: Sequence[float] | np.ndarray,
        *,
        layout_key: str = "",
        elevation: float = ELEVATION_PRIMARY,
    ) -> tuple[str, float, bytes]:
        return (str(layout_key), float(elevation), _heights_bytes_key(np.asarray(heights, dtype=np.float64)))

    @staticmethod
    def make_gap_key(
        gaps_or_u: Sequence[float] | np.ndarray,
        *,
        layout_key: str = "",
        s_factor: float = 1.0,
    ) -> tuple[str, float, bytes]:
        arr = np.asarray(gaps_or_u, dtype=np.float64)
        return (str(layout_key), float(s_factor), _heights_bytes_key(arr * float(s_factor)))

    def _put_lru(self, store: OrderedDict[Any, Any], key: Any, value: Any, cap: int) -> None:
        if cap <= 0:
            return
        if key in store:
            store.move_to_end(key)
        store[key] = value
        while len(store) > cap:
            store.popitem(last=False)

    def get_vis(
        self,
        key: tuple[str, float, bytes],
        *,
        need_band_cache: bool,
    ) -> tuple[dict[str, Any] | None, dict[str, Any] | None]:
        vis = self._vis_scalars.get(key)
        if vis is None:
            return None, None
        self._vis_scalars.move_to_end(key)
        if not need_band_cache:
            return vis, None
        bc = self._band_caches.get(key)
        if bc is None:
            return vis, None
        self._band_caches.move_to_end(key)
        return vis, bc

    def put_vis(
        self,
        key: tuple[str, float, bytes],
        vis: dict[str, Any],
        band_cache: dict[str, Any] | None,
    ) -> None:
        self._put_lru(self._vis_scalars, key, vis, self.max_scalar_entries)
        if band_cache is not None:
            self._put_lru(self._band_caches, key, band_cache, self.max_band_entries)

    def get_band(self, key: tuple[str, float, bytes, float, bool]) -> dict[str, Any] | None:
        res = self._band_results.get(key)
        if res is not None:
            self._band_results.move_to_end(key)
            self.hits_band += 1
        else:
            self.misses_band += 1
        return res

    def put_band(self, key: tuple[str, float, bytes, float, bool], value: dict[str, Any]) -> None:
        self._put_lru(self._band_results, key, value, self.max_scalar_entries)

    def get_crossings(self, key: tuple[Any, ...]) -> dict[str, float] | None:
        res = self._crossing_results.get(key)
        if res is not None:
            self._crossing_results.move_to_end(key)
            self.hits_xing += 1
        else:
            self.misses_xing += 1
        return res

    def put_crossings(self, key: tuple[Any, ...], value: dict[str, float]) -> None:
        self._put_lru(self._crossing_results, key, value, self.max_scalar_entries)

    def stats(self) -> dict[str, int]:
        return {
            "hits_vis35": self.hits_vis35,
            "misses_vis35": self.misses_vis35,
            "hits_vis18": self.hits_vis18,
            "misses_vis18": self.misses_vis18,
            "hits_band": self.hits_band,
            "misses_band": self.misses_band,
            "hits_xing": self.hits_xing,
            "misses_xing": self.misses_xing,
            "vis_scalar_entries": len(self._vis_scalars),
            "band_cache_entries": len(self._band_caches),
            "band_result_entries": len(self._band_results),
            "crossing_entries": len(self._crossing_results),
        }

    def clear(self) -> None:
        self._vis_scalars.clear()
        self._band_caches.clear()
        self._band_results.clear()
        self._crossing_results.clear()


# ---------------------------------------------------------------------------
# 5. Per-pair clipped-occlusion prefix visibility (exact distributive identity)
# ---------------------------------------------------------------------------

def _project_polys_grouped(
    ctx: dict[str, Any],
    elev: float,
    az_idx: int,
    heights: np.ndarray,
    n_faces: int,
) -> np.ndarray:
    """Shift projected polygons per layer using grouped shapely.transform."""
    layered_map = ctx.get("base_proj_polys_by_layer")
    if layered_map is not None:
        layered, z_step = layered_map[elev][az_idx]
        proj_polys = np.empty(n_faces, dtype=object)
        for layer_id, idxs, base_arr in layered:
            proj_polys[idxs] = _transform_shift_y(base_arr, float(heights[layer_id]) * z_step)
        return proj_polys

    polys_0, z_step = ctx["base_proj_polys"][elev][az_idx]
    face_layers = ctx["face_layers"]
    proj_polys = np.empty(n_faces, dtype=object)
    polys_0_arr = np.asarray(polys_0, dtype=object)
    for layer_id, idxs in _build_layer_groups(face_layers):
        proj_polys[idxs] = _transform_shift_y(polys_0_arr[idxs], float(heights[layer_id]) * z_step)
    return proj_polys


def _evaluate_visibility_from_context_fast(
    ctx: dict[str, Any],
    heights: np.ndarray,
    *,
    elevation: float,
    severe_threshold: float = DEFAULT_SEVERE_THRESHOLD,
    clean_threshold: float = DEFAULT_CLEAN_THRESHOLD,
    keep_hits_for_bands: bool = False,
    max_band_delta_h: float | None = None,
) -> tuple[dict[str, Any], dict[str, Any] | None]:
    """Exact union visibility using per-pair clipped intersections & prefix caching.

    Uses P_v cap (U_{u in S} P_u) = U_{u in S} (P_v cap P_u) so each overlapping
    pair (v, u) is clipped ONCE, layers inside max_band_delta_h accumulate as
    lightweight (layer_ids, prefix_vis) float arrays, and saturation stops early
    as soon as occluded_area >= denom (vis == 0.0).
    """
    elev = float(elevation)
    azimuths = ctx["azimuths"]
    n_az = len(azimuths)
    face_norm_areas = ctx["face_norm_areas"]
    n_faces = len(face_norm_areas)
    if n_faces == 0:
        res = {
            "mvar": 1.0,
            "mvar_worst": 1.0,
            "mvar_area_weighted": 1.0,
            "mvar_area_weighted_worst": 1.0,
            "sop50": 0,
            "sop50_ratio": 0.0,
            "sop50_worst_azimuth": 0,
            "cvr80": 1.0,
            "cvr80_worst": 1.0,
        }
        return res, None

    face_layers = ctx["face_layers"]
    face_heights = heights[face_layers]
    delta_ref = float(ctx["delta_ref"])
    phys_heights = heights * delta_ref
    phys_face_h = face_heights * delta_ref
    is_strict_inc = (len(heights) < 2) or bool(np.all(np.diff(heights) > 0.0))

    jacobian = math.sin(math.radians(elev))
    face_proj_areas = face_norm_areas * jacobian
    total_proj_area = float(face_proj_areas.sum())
    base_single_comp = ctx["base_single_comp"]

    vis_matrix = np.ones((n_az, n_faces), dtype=np.float64)
    clean_matrix = np.ones((n_az, n_faces), dtype=np.float64)
    mvar_by_az: dict[float, float] = {}
    mvar_aw_by_az: dict[float, float] = {}
    sop50_by_az: dict[float, int] = {}
    cvr80_by_az: dict[float, float] = {}

    use_prefix = bool(keep_hits_for_bands and is_strict_inc)
    prefix_by_az: list[dict[int, tuple[list[int], list[float]]]] = []
    # Keep polygon band_cache ONLY for non-monotonic fallback (rare debug inputs).
    proj_polys_by_az: list[np.ndarray] = []
    hits_by_az: list[tuple[np.ndarray, np.ndarray]] = []
    occ_by_az_v: list[dict[int, tuple[int, ...]]] = []

    # Precompute max upper layer index within max_band_delta_h for each layer.
    max_band_upper_layer: np.ndarray | None = None
    recorded_max_dh = math.inf
    if use_prefix and max_band_delta_h is not None and math.isfinite(float(max_band_delta_h)):
        recorded_max_dh = float(max_band_delta_h)
        max_band_upper_layer = np.searchsorted(
            phys_heights, phys_heights + recorded_max_dh + _BAND_TOL, side="right",
        ) - 1

    for az_idx, az in enumerate(azimuths):
        clean_matrix[az_idx] = base_single_comp.astype(np.float64)
        proj_polys = _project_polys_grouped(ctx, elev, az_idx, heights, n_faces)
        az_prefix: dict[int, tuple[list[int], list[float]]] = {}
        up_hits = np.empty(0, dtype=np.int64)
        lo_hits = np.empty(0, dtype=np.int64)
        grouped_sorted: dict[int, tuple[int, ...]] = {}

        if n_faces >= 2:
            bboxes = shapely.bounds(proj_polys) if not use_prefix else None
            left, right = STRtree(proj_polys).query(proj_polys, predicate="intersects")
            if len(left):
                mask = face_layers[left] > face_layers[right]
                up_hits = left[mask].astype(np.int64, copy=False)
                lo_hits = right[mask].astype(np.int64, copy=False)
                occluders: dict[int, list[int]] = {}
                for u_pos, v_pos in zip(up_hits.tolist(), lo_hits.tolist(), strict=True):
                    occluders.setdefault(v_pos, []).append(u_pos)

                valid_poly_cache: dict[int, BaseGeometry] = {}

                def _get_valid(idx: int) -> BaseGeometry:
                    g = valid_poly_cache.get(idx)
                    if g is not None:
                        return g
                    raw_g = proj_polys[idx]
                    vg = raw_g if raw_g.is_valid else raw_g.buffer(0)
                    valid_poly_cache[idx] = vg
                    return vg

                for v_pos, u_list in occluders.items():
                    denom = float(face_proj_areas[v_pos])
                    if denom <= 0.0:
                        if keep_hits_for_bands and not use_prefix:
                            grouped_sorted[v_pos] = tuple(sorted(u_list))
                        continue

                    if keep_hits_for_bands and not use_prefix:
                        upper_union = (
                            proj_polys[u_list[0]]
                            if len(u_list) == 1
                            else unary_union([proj_polys[u] for u in u_list])
                        )
                        if not upper_union.is_valid:
                            upper_union = upper_union.buffer(0)
                        if upper_union is None or upper_union.is_empty:
                            grouped_sorted[v_pos] = tuple(sorted(u_list))
                            continue
                        inter = proj_polys[v_pos].intersection(upper_union)
                        occluded_area = float(inter.area) if inter is not None and not inter.is_empty else 0.0
                        vis_ratio = 1.0 - min(1.0, max(0.0, occluded_area / denom))
                        vis_matrix[az_idx, v_pos] = vis_ratio
                        grouped_sorted[v_pos] = tuple(sorted(u_list))
                        if vis_ratio + 1e-12 < clean_threshold:
                            clean_matrix[az_idx, v_pos] = 0.0
                        elif occluded_area > PROJ_AREA_EPS:
                            rem = _clean_polygonal(proj_polys[v_pos].difference(upper_union))
                            n_comp = _count_significant_polygon_components(
                                rem, max(PROJ_AREA_EPS, CLEAN_SLIVER_REL_EPS * denom),
                            )
                            clean_matrix[az_idx, v_pos] = 1.0 if n_comp == 1 else 0.0
                        continue

                    # Progressive remainder subtraction P_v \ U_k:
                    #   - starts small (P_v) and shrinks monotonically toward empty
                    #   - early-exits immediately once rem is empty / area == 0
                    #   - skips already-occluded upper polygons via shapely.intersects
                    #   - yields exact CVR_80 remainder without collinear-clip slivers or double union
                    #   - emits exact O(log K) prefix visibility arrays for 0.20H windows
                    rem = _get_valid(v_pos)
                    if not use_prefix:
                        # Non-prefix mode (e.g. 18 deg): largest bbox overlap first to hit empty early.
                        if len(u_list) > 2 and bboxes is not None:
                            vx0, vy0, vx1, vy1 = bboxes[v_pos]
                            u_arr_s = np.asarray(u_list, dtype=np.int64)
                            ow = np.maximum(0.0, np.minimum(vx1, bboxes[u_arr_s, 2]) - np.maximum(vx0, bboxes[u_arr_s, 0]))
                            oh = np.maximum(0.0, np.minimum(vy1, bboxes[u_arr_s, 3]) - np.maximum(vy0, bboxes[u_arr_s, 1]))
                            u_iter = u_arr_s[np.argsort(-(ow * oh))].tolist()
                        else:
                            u_iter = u_list
                        empty = False
                        for u in u_iter:
                            pu = _get_valid(u)
                            if not shapely.intersects(rem, pu):
                                continue
                            rem = rem.difference(pu)
                            if not rem.is_valid:
                                rem = rem.buffer(0)
                            if rem is None or rem.is_empty or rem.area <= 0.0:
                                empty = True
                                break
                        if empty:
                            vis_matrix[az_idx, v_pos] = 0.0
                            clean_matrix[az_idx, v_pos] = 0.0
                        else:
                            rem_area = float(rem.area)
                            vis_ratio = min(1.0, max(0.0, rem_area / denom))
                            vis_matrix[az_idx, v_pos] = vis_ratio
                            if vis_ratio + 1e-12 < clean_threshold:
                                clean_matrix[az_idx, v_pos] = 0.0
                            elif (denom - rem_area) > PROJ_AREA_EPS:
                                rem_c = _clean_polygonal(rem)
                                n_comp = _count_significant_polygon_components(
                                    rem_c, max(PROJ_AREA_EPS, CLEAN_SLIVER_REL_EPS * denom),
                                )
                                clean_matrix[az_idx, v_pos] = 1.0 if n_comp == 1 else 0.0
                        continue

                    v_layer = int(face_layers[v_pos])
                    max_l_pref = (
                        int(max_band_upper_layer[v_layer])
                        if max_band_upper_layer is not None
                        else int(face_layers.max())
                    )
                    by_layer: dict[int, list[int]] = {}
                    tail_u: list[int] = []
                    for u in u_list:
                        lu = int(face_layers[u])
                        if lu <= max_l_pref:
                            by_layer.setdefault(lu, []).append(u)
                        else:
                            tail_u.append(u)

                    p_layers: list[int] = []
                    p_vis: list[float] = []
                    prev_area = denom
                    empty = False

                    for lu in sorted(by_layer.keys()):
                        l_us = by_layer[lu]
                        changed = False
                        if len(l_us) >= 3:
                            hits_lu = [_get_valid(u) for u in l_us if shapely.intersects(rem, _get_valid(u))]
                            if hits_lu:
                                sub_g = hits_lu[0] if len(hits_lu) == 1 else shapely.union_all(hits_lu)
                                if not sub_g.is_valid:
                                    sub_g = sub_g.buffer(0)
                                rem = rem.difference(sub_g)
                                if not rem.is_valid:
                                    rem = rem.buffer(0)
                                changed = True
                                if rem is None or rem.is_empty:
                                    empty = True
                        else:
                            for u in l_us:
                                pu = _get_valid(u)
                                if not shapely.intersects(rem, pu):
                                    continue
                                rem = rem.difference(pu)
                                if not rem.is_valid:
                                    rem = rem.buffer(0)
                                changed = True
                                if rem is None or rem.is_empty:
                                    empty = True
                                    break
                        if empty:
                            p_layers.append(lu)
                            p_vis.append(0.0)
                            break
                        if changed:
                            rem_area = float(rem.area)
                            if rem_area <= 0.0:
                                p_layers.append(lu)
                                p_vis.append(0.0)
                                empty = True
                                break
                            if rem_area < prev_area:
                                p_layers.append(lu)
                                p_vis.append(min(1.0, max(0.0, rem_area / denom)))
                                prev_area = rem_area

                    if not empty and tail_u:
                        if len(tail_u) >= 3:
                            hits_tail = [_get_valid(u) for u in tail_u if shapely.intersects(rem, _get_valid(u))]
                            if hits_tail:
                                tail_g = hits_tail[0] if len(hits_tail) == 1 else shapely.union_all(hits_tail)
                                if not tail_g.is_valid:
                                    tail_g = tail_g.buffer(0)
                                rem = rem.difference(tail_g)
                                if not rem.is_valid:
                                    rem = rem.buffer(0)
                                if rem is None or rem.is_empty or rem.area <= 0.0:
                                    empty = True
                        else:
                            for u in tail_u:
                                pu = _get_valid(u)
                                if not shapely.intersects(rem, pu):
                                    continue
                                rem = rem.difference(pu)
                                if not rem.is_valid:
                                    rem = rem.buffer(0)
                                if rem is None or rem.is_empty or rem.area <= 0.0:
                                    empty = True
                                    break

                    if empty:
                        vis_matrix[az_idx, v_pos] = 0.0
                        clean_matrix[az_idx, v_pos] = 0.0
                    else:
                        rem_area = float(rem.area)
                        vis_cur = min(1.0, max(0.0, rem_area / denom))
                        vis_matrix[az_idx, v_pos] = vis_cur
                        if vis_cur + 1e-12 < clean_threshold:
                            clean_matrix[az_idx, v_pos] = 0.0
                        elif (denom - rem_area) > PROJ_AREA_EPS:
                            rem_c = _clean_polygonal(rem)
                            n_comp = _count_significant_polygon_components(
                                rem_c, max(PROJ_AREA_EPS, CLEAN_SLIVER_REL_EPS * denom),
                            )
                            clean_matrix[az_idx, v_pos] = 1.0 if n_comp == 1 else 0.0
                    if p_layers:
                        az_prefix[v_pos] = (p_layers, p_vis)

        if use_prefix:
            prefix_by_az.append(az_prefix)
        elif keep_hits_for_bands:
            proj_polys_by_az.append(proj_polys)
            hits_by_az.append((up_hits, lo_hits))
            occ_by_az_v.append(grouped_sorted)

        az_vis = vis_matrix[az_idx]
        az_clean = clean_matrix[az_idx]
        az_key = float(az)
        mvar_by_az[az_key] = float(az_vis.mean())
        mvar_aw_by_az[az_key] = (
            float(np.dot(face_proj_areas, az_vis) / total_proj_area)
            if total_proj_area > 0.0
            else 1.0
        )
        sop50_by_az[az_key] = int(np.count_nonzero(az_vis < severe_threshold))
        cvr80_by_az[az_key] = float(az_clean.mean())

    mean_vis_per_face = vis_matrix.mean(axis=0)
    sop50_mean = int(np.count_nonzero(mean_vis_per_face < severe_threshold))
    res = {
        "mvar": float(vis_matrix.mean()),
        "mvar_worst": float(min(mvar_by_az.values())),
        "mvar_area_weighted": float(np.mean(list(mvar_aw_by_az.values()))),
        "mvar_area_weighted_worst": float(min(mvar_aw_by_az.values())),
        "sop50": sop50_mean,
        "sop50_ratio": float(sop50_mean / n_faces),
        "sop50_worst_azimuth": int(max(sop50_by_az.values())),
        "cvr80": float(clean_matrix.mean()),
        "cvr80_worst": float(min(cvr80_by_az.values())),
    }
    if not keep_hits_for_bands:
        return res, None
    if use_prefix:
        return res, {
            "mode": "prefix",
            "prefix_by_az": prefix_by_az,
            "prefix_max_delta_h": recorded_max_dh,
            "face_layers": face_layers,
            "face_heights": face_heights,
            "phys_face_h": phys_face_h,
            "n_az": n_az,
        }
    return res, {
        "mode": "polygons",
        "proj_polys_by_az": proj_polys_by_az,
        "hits_by_az": hits_by_az,
        "occ_by_az_v": occ_by_az_v,
        "vis_matrix": vis_matrix,
        "vis_pair_cache": {},
        "face_proj_areas": face_proj_areas,
        "face_heights": face_heights,
    }


# ---------------------------------------------------------------------------
# 6. Full-width 0.2H (and truncated) sliding band MVAR via O(log K) prefix lookup
# ---------------------------------------------------------------------------

def _compute_band_windows(
    phys_face_h: np.ndarray,
    d_h: float,
    *,
    full_width_only: bool,
) -> tuple[np.ndarray, list[tuple[int, int, float, float]], int, bool, bool]:
    """Return (sorted_order, windows, truncated_skipped, early_single, is_full_width)."""
    h_min = float(np.min(phys_face_h))
    h_max = float(np.max(phys_face_h))
    span = h_max - h_min
    if d_h <= 0.0 or span <= d_h + _BAND_TOL:
        is_fw = bool(d_h <= 0.0 or abs(span - d_h) <= _BAND_TOL)
        return np.empty(0, dtype=np.int64), [], 0, True, is_fw

    unique_h = np.unique(phys_face_h)
    order = np.argsort(phys_face_h, kind="mergesort")
    sorted_h = phys_face_h[order]
    seen_ranges: set[tuple[int, int]] = set()
    skipped_ranges: set[tuple[int, int]] = set()
    windows: list[tuple[int, int, float, float]] = []

    for h0 in unique_h.tolist():
        is_truncated = (h0 + d_h) > (h_max + _BAND_TOL)
        lo_pos = int(np.searchsorted(sorted_h, h0 - _BAND_TOL, side="left"))
        hi_pos = int(np.searchsorted(sorted_h, h0 + d_h + _BAND_TOL, side="right"))
        if hi_pos <= lo_pos:
            continue
        key = (lo_pos, hi_pos)
        if full_width_only and is_truncated:
            if key not in seen_ranges:
                skipped_ranges.add(key)
            continue
        if key in seen_ranges:
            continue
        seen_ranges.add(key)
        skipped_ranges.discard(key)
        windows.append((lo_pos, hi_pos, float(sorted_h[lo_pos]), float(sorted_h[hi_pos - 1])))

    if not windows:
        return order, [], len(skipped_ranges), True, False
    return order, windows, len(skipped_ranges), False, True


def _evaluate_band_mvar_core(
    ctx: dict[str, Any],
    band_cache: dict[str, Any],
    band_delta_h: float,
    *,
    full_mvar: float,
    full_width_only: bool,
) -> dict[str, Any]:
    """Exact sliding band MVAR using O(log K) prefix lookup (or legacy polygon fallback)."""
    d_h = float(band_delta_h)
    delta_ref = float(ctx["delta_ref"])
    face_heights = band_cache["face_heights"]
    phys_face_h = band_cache.get("phys_face_h")
    if phys_face_h is None:
        phys_face_h = face_heights * delta_ref
    n_faces = len(phys_face_h)
    if n_faces == 0:
        return {
            "band_delta_h": d_h,
            "window_count": 0,
            "truncated_skipped": 0,
            "is_full_width": True,
            "full_width_only": bool(full_width_only),
            "mvar_mean": 1.0,
            "mvar_weighted": 1.0,
            "mvar_min": 1.0,
            "densest_mvar": 1.0,
            "densest_face_count": 0,
            "densest_h_start": 0.0,
            "densest_h_end": 0.0,
            "min_h_start": 0.0,
            "min_h_end": 0.0,
        }

    h_min = float(np.min(phys_face_h))
    h_max = float(np.max(phys_face_h))
    order, windows, skipped_cnt, early_single, is_fw = _compute_band_windows(
        phys_face_h, d_h, full_width_only=full_width_only,
    )
    if early_single:
        return {
            "band_delta_h": d_h,
            "window_count": 1,
            "truncated_skipped": skipped_cnt,
            "is_full_width": is_fw,
            "full_width_only": bool(full_width_only),
            "mvar_mean": float(full_mvar),
            "mvar_weighted": float(full_mvar),
            "mvar_min": float(full_mvar),
            "densest_mvar": float(full_mvar),
            "densest_face_count": int(n_faces),
            "densest_h_start": h_min,
            "densest_h_end": h_max,
            "min_h_start": h_min,
            "min_h_end": h_max,
        }

    win_mvars: list[float] = []
    win_counts: list[int] = []
    win_spans: list[tuple[float, float]] = []

    if band_cache.get("mode") == "prefix" and d_h <= float(band_cache["prefix_max_delta_h"]) + _BAND_TOL:
        prefix_by_az = band_cache["prefix_by_az"]
        face_layers = band_cache["face_layers"]
        n_az = int(band_cache["n_az"])
        for lo_pos, hi_pos, hs, he in windows:
            m_sub = hi_pos - lo_pos
            win_counts.append(m_sub)
            win_spans.append((hs, he))
            if m_sub <= 1:
                win_mvars.append(1.0)
                continue
            members = order[lo_pos:hi_pos].tolist()
            max_layer = int(face_layers[order[hi_pos - 1]])
            sub_sum = 0.0
            for az_idx in range(n_az):
                az_pref = prefix_by_az[az_idx]
                vis_sum_az = 0.0
                for v_pos in members:
                    entry = az_pref.get(v_pos)
                    if entry is None:
                        vis_sum_az += 1.0
                        continue
                    p_layers, p_vis = entry
                    idx = bisect_right(p_layers, max_layer) - 1
                    vis_sum_az += 1.0 if idx < 0 else p_vis[idx]
                sub_sum += vis_sum_az
            win_mvars.append(float(sub_sum / (n_az * m_sub)))
    else:
        # Legacy polygon fallback path (e.g. non-monotonic heights or external band_cache).
        proj_polys_by_az = band_cache["proj_polys_by_az"]
        face_proj_areas = band_cache["face_proj_areas"]
        n_az = len(proj_polys_by_az)
        occ_by_az_v = band_cache.get("occ_by_az_v")
        if occ_by_az_v is None:
            occ_by_az_v = []
            for up_hits, lo_hits in band_cache["hits_by_az"]:
                grouped: dict[int, list[int]] = {}
                for u_pos, v_pos in zip(up_hits.tolist(), lo_hits.tolist(), strict=True):
                    grouped.setdefault(v_pos, []).append(u_pos)
                occ_by_az_v.append({v: tuple(sorted(us)) for v, us in grouped.items()})
            band_cache["occ_by_az_v"] = occ_by_az_v
        vis_pair_cache = band_cache.setdefault("vis_pair_cache", {})
        vis_matrix = band_cache.get("vis_matrix")

        for lo_pos, hi_pos, hs, he in windows:
            m_sub = hi_pos - lo_pos
            win_counts.append(m_sub)
            win_spans.append((hs, he))
            if m_sub <= 1:
                win_mvars.append(1.0)
                continue
            members = order[lo_pos:hi_pos].tolist()
            member_set = set(members)
            sub_sum = 0.0
            for az_idx in range(n_az):
                grouped = occ_by_az_v[az_idx]
                proj_polys = proj_polys_by_az[az_idx]
                full_vis_az = vis_matrix[az_idx] if vis_matrix is not None else None
                vis_sum_az = 0.0
                for v_pos in members:
                    all_u = grouped.get(v_pos)
                    if all_u is None:
                        vis_sum_az += 1.0
                        continue
                    active_u = tuple(u for u in all_u if u in member_set)
                    if not active_u:
                        vis_sum_az += 1.0
                        continue
                    if len(active_u) == len(all_u) and full_vis_az is not None:
                        vis_sum_az += float(full_vis_az[v_pos])
                        continue
                    ckey = (az_idx, v_pos, active_u)
                    cached_vis = vis_pair_cache.get(ckey)
                    if cached_vis is not None:
                        vis_sum_az += cached_vis
                        continue
                    denom = float(face_proj_areas[v_pos])
                    if denom <= 0.0:
                        vis_val = 1.0
                    else:
                        upper_union = (
                            proj_polys[active_u[0]]
                            if len(active_u) == 1
                            else unary_union([proj_polys[u] for u in active_u])
                        )
                        if not upper_union.is_valid:
                            upper_union = upper_union.buffer(0)
                        if upper_union is None or upper_union.is_empty:
                            vis_val = 1.0
                        else:
                            inter = proj_polys[v_pos].intersection(upper_union)
                            occluded = float(inter.area) if inter is not None and not inter.is_empty else 0.0
                            vis_val = 1.0 - min(1.0, max(0.0, occluded / denom))
                    vis_pair_cache[ckey] = vis_val
                    vis_sum_az += vis_val
                sub_sum += vis_sum_az
            win_mvars.append(float(sub_sum / (n_az * m_sub)))

    total_w = sum(win_counts)
    mvar_mean = float(np.mean(win_mvars))
    mvar_weighted = float(sum(mv * c for mv, c in zip(win_mvars, win_counts, strict=True)) / max(1, total_w))
    min_idx = min(range(len(win_mvars)), key=lambda i: (win_mvars[i], -win_counts[i], i))
    best_idx = max(range(len(win_mvars)), key=lambda i: (win_counts[i], -win_mvars[i]))
    return {
        "band_delta_h": d_h,
        "window_count": len(windows),
        "truncated_skipped": skipped_cnt,
        "is_full_width": True,
        "full_width_only": bool(full_width_only),
        "mvar_mean": mvar_mean,
        "mvar_weighted": mvar_weighted,
        "mvar_min": float(win_mvars[min_idx]),
        "densest_mvar": float(win_mvars[best_idx]),
        "densest_face_count": int(win_counts[best_idx]),
        "densest_h_start": float(win_spans[best_idx][0]),
        "densest_h_end": float(win_spans[best_idx][1]),
        "min_h_start": float(win_spans[min_idx][0]),
        "min_h_end": float(win_spans[min_idx][1]),
    }


def evaluate_band_mvar_full_width(
    ctx: dict[str, Any],
    band_cache: dict[str, Any],
    band_delta_h: float,
    *,
    full_mvar: float,
) -> dict[str, Any]:
    """Full-width sliding band MVAR excluding truncated upper-tail windows."""
    return _evaluate_band_mvar_core(
        ctx, band_cache, band_delta_h, full_mvar=full_mvar, full_width_only=True,
    )


def evaluate_band_mvar_truncated(
    ctx: dict[str, Any],
    band_cache: dict[str, Any],
    band_delta_h: float,
    *,
    full_mvar: float,
) -> dict[str, Any]:
    """Legacy truncated-tail sliding band MVAR for comparison."""
    return _evaluate_band_mvar_core(
        ctx, band_cache, band_delta_h, full_mvar=full_mvar, full_width_only=False,
    )


# ---------------------------------------------------------------------------
# 7. Vectorized NumPy 2.5D contour crossings (zero LineString / STRtree rebuilds)
# ---------------------------------------------------------------------------

def evaluate_25d_crossings_fast(
    ctx: dict[str, Any],
    heights: np.ndarray,
    *,
    elevation: float = ELEVATION_PRIMARY,
    band_delta_5dv: float | None = None,
    band_delta_020h: float | None = None,
    w_vis: int = DEFAULT_W_VIS,
    max_seg_pairs: int = _MAX_SEG_PAIRS_PER_BATCH,
) -> dict[str, float]:
    """Vectorized NumPy 2.5D contour crossings matching fixed_height_core exactly."""
    ring_eids = ctx["ring_eids"]
    if len(ring_eids) < 2:
        return {
            "x25d": 0.0,
            "x25d_w5": 0.0,
            "x25d_band_5dv": (0.0 if band_delta_5dv is not None else None),
            "x25d_band_020h": (0.0 if band_delta_020h is not None else None),
        }

    elev = float(elevation)
    xy_geom = ctx["xy_cache"]
    if elev not in xy_geom["ring_geom_by_elev"]:
        rg, _ = _build_ring_geom_for_elev(
            xy_geom["ring_pts"], ring_eids, ctx["azimuths"], elev,
            float(xy_geom["delta_ref_base"]), need_ink=False,
        )
        xy_geom["ring_geom_by_elev"][elev] = rg

    elev_rings = xy_geom["ring_geom_by_elev"][elev]
    seg_offsets = xy_geom["seg_offsets"]
    seg_counts = xy_geom["seg_counts"]
    seg_u_int = xy_geom["seg_u_int"]
    seg_v_int = xy_geom["seg_v_int"]
    ring_eids_arr = np.asarray(ring_eids, dtype=np.int64)
    ring_layers = ctx["ring_layers"]
    ring_heights = heights[ring_layers]
    delta_ref = float(ctx["delta_ref"])
    z_step = math.cos(math.radians(elev)) * delta_ref
    n_az = float(len(elev_rings))

    sum_all = 0
    sum_w5 = 0
    sum_b5dv = 0
    sum_b020h = 0

    for rd in elev_rings:
        c = _count_crossings_vectorized_arrays(
            rd["sx0"], rd["sy0"], rd["sx1"], rd["sy1"],
            seg_offsets, seg_counts,
            rd["ymin"], rd["ymax"],
            rd["x_cand_u"], rd["x_cand_v"],
            ring_eids_arr,
            face_layers=ring_layers,
            face_heights=ring_heights,
            z_step=z_step,
            seg_u_int=seg_u_int,
            seg_v_int=seg_v_int,
            delta_ref=delta_ref,
            w_vis=w_vis,
            band_delta_5dv=band_delta_5dv,
            band_delta_020h=band_delta_020h,
            max_seg_pairs=max_seg_pairs,
        )
        sum_all += c["all"]
        sum_w5 += c["w5"]
        sum_b5dv += c["b5dv"]
        sum_b020h += c["b020h"]

    return {
        "x25d": float(sum_all / n_az),
        "x25d_w5": float(sum_w5 / n_az),
        "x25d_band_5dv": (float(sum_b5dv / n_az) if band_delta_5dv is not None else None),
        "x25d_band_020h": (float(sum_b020h / n_az) if band_delta_020h is not None else None),
    }


# ---------------------------------------------------------------------------
# 8. Fast full layout metric evaluator (clean defaults + serialized layer_heights)
# ---------------------------------------------------------------------------

def evaluate_gap_layout_metrics_fast(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None,
    layer_heights: Sequence[float] | np.ndarray | None,
    *,
    delta_ref: float,
    h_ref: float,
    ctx: dict[str, Any] | None = None,
    shared_xy_cache: SharedXYContextCache | None = None,
    vis35_cache: Vis35Cache | None = None,
    layout_key: str | None = None,
    include_secondary_elev: bool = True,
    include_band_metrics: bool = True,
    include_5dv_band: bool = False,
    include_crossings: bool = True,
    full_width_band: bool = True,
    w_vis: int = DEFAULT_W_VIS,
) -> dict[str, Any]:
    """Fast parity-verified layout metric evaluator returning serialized layer_heights."""
    d_ref = float(delta_ref)
    if ctx is None:
        ctx = build_layout_context_fast(
            data,
            layers,
            delta_ref=d_ref,
            layout_key=("" if layout_key is None else layout_key),
            shared_xy_cache=shared_xy_cache,
            include_secondary_elev=include_secondary_elev,
            include_secondary_rings=False,
        )
    lkey = str(ctx.get("layout_key", "") if layout_key is None else layout_key)
    z = ctx["z"]
    k_count = ctx["k_count"]
    if layer_heights is None:
        heights = np.arange(k_count, dtype=np.float64)
    else:
        heights = np.asarray(layer_heights, dtype=np.float64)
        if heights.ndim != 1 or len(heights) < k_count or not np.all(np.isfinite(heights)):
            raise ValueError(f"Invalid layer_heights for K={k_count}.")
        heights = heights[:k_count]

    total_height_unit = float(heights[-1] - heights[0]) if k_count >= 2 else 0.0
    total_height_phys = float(total_height_unit * d_ref)
    height_order_violations = int(np.count_nonzero(np.diff(heights) <= 0.0)) if k_count >= 2 else 0
    dh = np.diff(heights) if k_count >= 2 else np.empty(0, dtype=np.float64)
    gap_min = float(np.min(dh)) if len(dh) else 0.0
    gap_max = float(np.max(dh)) if len(dh) else 0.0
    gap_ratio = float(gap_max / gap_min) if len(dh) and gap_min > 0.0 else (1.0 if not len(dh) else math.inf)
    delta_eff_mean = float(total_height_phys / (k_count - 1)) if k_count >= 2 else d_ref
    s_eff_mean = float(delta_eff_mean / d_ref) if k_count >= 2 else 1.0

    # Internal decomposition quantities (excluded from primary paper evaluation tables).
    b_int = float(ctx["b_int"])
    b_unit_h = float(compute_physical_pillar_length(data, z, heights if k_count else None))
    b_phys = float(b_unit_h * d_ref)
    cos35 = math.cos(math.radians(ctx["elevation_primary"]))
    pillar_ink_35 = float(b_phys * cos35)
    contour_ink_35 = float(ctx["contour_ink_by_elev"][ctx["elevation_primary"]])
    ink_ratio_35 = float(pillar_ink_35 / contour_ink_35) if contour_ink_35 > 0.0 else 0.0
    n_shared = int(ctx["n_shared_pillars"])
    proj_mean_pillar_len = float(pillar_ink_35 / n_shared) if n_shared > 0 else 0.0

    cot35 = 1.0 / math.tan(math.radians(ctx["elevation_primary"]))
    med_area = float(ctx["med_face_area"])
    sqrt_med_a = math.sqrt(max(0.0, med_area))
    dz_cot35 = delta_eff_mean * cot35
    face_to_shift = float(sqrt_med_a / dz_cot35) if dz_cot35 > 0.0 else math.inf

    band_5dv = 5.0 * d_ref
    band_020h = 0.20 * float(h_ref)
    elev_prim = float(ctx["elevation_primary"])
    elev_sec = float(ctx["elevation_secondary"])

    h_bytes = _heights_bytes_key(heights)
    vis35_key = (lkey, elev_prim, h_bytes)
    b5_key = (lkey, elev_prim, h_bytes, band_5dv, bool(full_width_band))
    b20_key = (lkey, elev_prim, h_bytes, band_020h, bool(full_width_band))

    b5_res: dict[str, Any] | None = None
    b20_res: dict[str, Any] | None = None
    need_band_compute = False
    if include_band_metrics:
        if vis35_cache is not None:
            b20_res = vis35_cache.get_band(b20_key)
            if include_5dv_band:
                b5_res = vis35_cache.get_band(b5_key)
            need_band_compute = (b20_res is None) or (include_5dv_band and b5_res is None)
        else:
            need_band_compute = True

    max_band_dh = max(band_020h, band_5dv) if include_5dv_band else band_020h

    vis35: dict[str, Any] | None = None
    cache35: dict[str, Any] | None = None
    if vis35_cache is not None:
        vis35, cache35 = vis35_cache.get_vis(vis35_key, need_band_cache=need_band_compute)
        cache_covers = (
            cache35 is not None
            and (
                cache35.get("mode") != "prefix"
                or max_band_dh <= float(cache35.get("prefix_max_delta_h", -1.0)) + _BAND_TOL
            )
        )
        if vis35 is not None and (not need_band_compute or cache_covers):
            vis35_cache.hits_vis35 += 1
        else:
            vis35_cache.misses_vis35 += 1
            vis35, cache35 = _evaluate_visibility_from_context_fast(
                ctx,
                heights,
                elevation=elev_prim,
                keep_hits_for_bands=need_band_compute,
                max_band_delta_h=(max_band_dh if need_band_compute else None),
            )
            vis35_cache.put_vis(vis35_key, vis35, cache35)
    else:
        vis35, cache35 = _evaluate_visibility_from_context_fast(
            ctx,
            heights,
            elevation=elev_prim,
            keep_hits_for_bands=need_band_compute,
            max_band_delta_h=(max_band_dh if need_band_compute else None),
        )

    out: dict[str, Any] = {
        "num_layers": int(k_count),
        "used_layers": int(ctx["used_layers"]),
        "empty_layer_count": int(ctx["empty_layer_count"]),
        "delta_ref": d_ref,
        "delta_eff_mean": delta_eff_mean,
        "s_factor_mean": s_eff_mean,
        "total_height_unit": total_height_unit,
        "total_height_phys": total_height_phys,
        "layer_heights": [float(v) for v in heights.tolist()],
        "gap_min": gap_min,
        "gap_max": gap_max,
        "gap_ratio_max_min": gap_ratio,
        "overlap_violation_count": int(ctx["overlap_violations"]),
        "height_order_violation_count": int(height_order_violations),
        "penetration_inclusive": int(ctx["pen_info"]["inclusive"]),
        "penetration_strict": int(ctx["pen_info"]["strict"]),
        "penetration_boundary": int(ctx["pen_info"]["boundary"]),
        "b_int": b_int,
        "b_unit_h": b_unit_h,
        "b_phys": b_phys,
        "pillar_ink_length_35": pillar_ink_35,
        "contour_ink_length_35": contour_ink_35,
        "ink_ratio_35": ink_ratio_35,
        "projected_mean_pillar_len": proj_mean_pillar_len,
        "median_face_area": med_area,
        "sqrt_medA_over_dz_cot35": face_to_shift,
        "mvar_35": vis35["mvar"],
        "mvar_worst_35": vis35["mvar_worst"],
        "mvar_aw_35": vis35["mvar_area_weighted"],
        "mvar_aw_worst_35": vis35["mvar_area_weighted_worst"],
        "cvr80_35": vis35["cvr80"],
        "cvr80_worst_35": vis35["cvr80_worst"],
        "sop50_35": vis35["sop50"],
        "sop50_ratio_35": vis35["sop50_ratio"],
        "sop50_worst_az_35": vis35["sop50_worst_azimuth"],
        "x2d": int(ctx["x2d"]),
    }

    if include_secondary_elev:
        if elev_sec not in ctx["base_proj_polys_by_layer"]:
            xy_geom = ctx["xy_cache"]
            if elev_sec not in xy_geom["base_polys_by_elev"]:
                xy_geom["base_polys_by_elev"][elev_sec] = _build_base_polys_for_elev(
                    xy_geom["face_polys_arr"], ctx["azimuths"], elev_sec, float(xy_geom["delta_ref_base"]),
                )
            z_step_sec = math.cos(math.radians(elev_sec)) * d_ref
            ctx["base_proj_polys_by_layer"][elev_sec] = [
                (
                    [(lid, idxs, p0[idxs]) for lid, idxs in ctx["layer_groups"]] if len(p0) else [],
                    z_step_sec,
                )
                for p0, _ in xy_geom["base_polys_by_elev"][elev_sec]
            ]

        vis18_key = (lkey, elev_sec, h_bytes)
        vis18: dict[str, Any] | None = None
        if vis35_cache is not None:
            vis18, _ = vis35_cache.get_vis(vis18_key, need_band_cache=False)
            if vis18 is not None:
                vis35_cache.hits_vis18 += 1
            else:
                vis35_cache.misses_vis18 += 1
                vis18, _ = _evaluate_visibility_from_context_fast(
                    ctx, heights, elevation=elev_sec, keep_hits_for_bands=False,
                )
                vis35_cache.put_vis(vis18_key, vis18, None)
        else:
            vis18, _ = _evaluate_visibility_from_context_fast(
                ctx, heights, elevation=elev_sec, keep_hits_for_bands=False,
            )
        out.update({
            "mvar_18": vis18["mvar"],
            "mvar_worst_18": vis18["mvar_worst"],
            "mvar_aw_18": vis18["mvar_area_weighted"],
            "cvr80_18": vis18["cvr80"],
            "sop50_18": vis18["sop50"],
            "sop50_ratio_18": vis18["sop50_ratio"],
        })
    else:
        out.update({
            "mvar_18": None,
            "mvar_worst_18": None,
            "mvar_aw_18": None,
            "cvr80_18": None,
            "sop50_18": None,
            "sop50_ratio_18": None,
        })

    if include_band_metrics:
        band_fn = evaluate_band_mvar_full_width if full_width_band else evaluate_band_mvar_truncated
        if include_5dv_band:
            if b5_res is None:
                if cache35 is not None:
                    b5_res = band_fn(ctx, cache35, band_5dv, full_mvar=vis35["mvar"])
                else:
                    b5_res = {
                        "band_delta_h": band_5dv,
                        "window_count": 0,
                        "truncated_skipped": 0,
                        "is_full_width": True,
                        "full_width_only": bool(full_width_band),
                        "mvar_mean": 1.0,
                        "mvar_weighted": 1.0,
                        "mvar_min": 1.0,
                        "densest_mvar": 1.0,
                    }
                if vis35_cache is not None:
                    vis35_cache.put_band(b5_key, b5_res)
            out.update({
                "band_5dv": band_5dv,
                "mvar_band_5dv": b5_res["mvar_mean"],
                "mvar_band_5dv_mean": b5_res["mvar_mean"],
                "mvar_band_5dv_weighted": b5_res["mvar_weighted"],
                "mvar_band_5dv_densest": b5_res["densest_mvar"],
                "mvar_band_5dv_min": b5_res["mvar_min"],
                "mvar_band_5dv_windows": b5_res["window_count"],
                "mvar_band_5dv_truncated_skipped": b5_res["truncated_skipped"],
                "mvar_band_5dv_is_full_width": b5_res["is_full_width"],
            })
        else:
            out.update({
                "band_5dv": band_5dv,
                "mvar_band_5dv": None,
                "mvar_band_5dv_mean": None,
                "mvar_band_5dv_weighted": None,
                "mvar_band_5dv_densest": None,
                "mvar_band_5dv_min": None,
                "mvar_band_5dv_windows": None,
                "mvar_band_5dv_truncated_skipped": None,
                "mvar_band_5dv_is_full_width": None,
            })

        if b20_res is None:
            if cache35 is not None:
                b20_res = band_fn(ctx, cache35, band_020h, full_mvar=vis35["mvar"])
            else:
                b20_res = {
                    "band_delta_h": band_020h,
                    "window_count": 0,
                    "truncated_skipped": 0,
                    "is_full_width": True,
                    "full_width_only": bool(full_width_band),
                    "mvar_mean": 1.0,
                    "mvar_weighted": 1.0,
                    "mvar_min": 1.0,
                    "densest_mvar": 1.0,
                }
            if vis35_cache is not None:
                vis35_cache.put_band(b20_key, b20_res)

        out.update({
            "band_020h": band_020h,
            "mvar_band_020h": b20_res["mvar_mean"],
            "mvar_band_020h_mean": b20_res["mvar_mean"],
            "mvar_band_020h_weighted": b20_res["mvar_weighted"],
            "mvar_band_020h_densest": b20_res["densest_mvar"],
            "mvar_band_020h_min": b20_res["mvar_min"],
            "mvar_band_020h_windows": b20_res["window_count"],
            "mvar_band_020h_truncated_skipped": b20_res["truncated_skipped"],
            "mvar_band_020h_is_full_width": b20_res["is_full_width"],
        })
    else:
        out.update({
            "band_5dv": band_5dv,
            "mvar_band_5dv": None,
            "mvar_band_5dv_mean": None,
            "mvar_band_5dv_weighted": None,
            "mvar_band_5dv_densest": None,
            "mvar_band_5dv_min": None,
            "mvar_band_5dv_windows": None,
            "mvar_band_5dv_truncated_skipped": None,
            "mvar_band_5dv_is_full_width": None,
            "band_020h": band_020h,
            "mvar_band_020h": None,
            "mvar_band_020h_mean": None,
            "mvar_band_020h_weighted": None,
            "mvar_band_020h_densest": None,
            "mvar_band_020h_min": None,
            "mvar_band_020h_windows": None,
            "mvar_band_020h_truncated_skipped": None,
            "mvar_band_020h_is_full_width": None,
        })

    if include_crossings:
        xc_key = (lkey, elev_prim, h_bytes, band_5dv if include_5dv_band else None, band_020h, int(w_vis))
        xc: dict[str, float] | None = None
        if vis35_cache is not None:
            xc = vis35_cache.get_crossings(xc_key)
        if xc is None:
            xc = evaluate_25d_crossings_fast(
                ctx,
                heights,
                elevation=elev_prim,
                band_delta_5dv=(band_5dv if include_5dv_band else None),
                band_delta_020h=band_020h,
                w_vis=w_vis,
            )
            if vis35_cache is not None:
                vis35_cache.put_crossings(xc_key, xc)
        out.update(xc)
    else:
        out.update({
            "x25d": None,
            "x25d_w5": None,
            "x25d_band_5dv": None,
            "x25d_band_020h": None,
        })

    return out


# ---------------------------------------------------------------------------
# 9. Flexible normalized water-filling solver wrapper
# ---------------------------------------------------------------------------

def solve_normalized_wf_custom(
    congestion: Sequence[float] | np.ndarray,
    pillars: Sequence[float] | np.ndarray,
    *,
    s_factor: float = 1.0,
    alpha_min: float = DEFAULT_ALPHA_MIN,
    alpha_max: float = DEFAULT_ALPHA_MAX,
    beta_pil: float = DEFAULT_BETA_PIL,
    beta_reg: float = DEFAULT_BETA_REG,
    bisect_steps: int = 80,
    newton_iters: int = 30,
    tol: float = 1e-12,
    kkt_tol: float = 1e-12,
    strict_kkt: bool = False,
) -> dict[str, Any]:
    """Solve normalized WF for arbitrary alpha_min/alpha_max/beta_pil/beta_reg with KKT check."""
    a_min = float(alpha_min)
    a_max = float(alpha_max)
    if not (math.isfinite(a_min) and math.isfinite(a_max) and 0.0 < a_min <= 1.0 <= a_max):
        raise ValueError(
            f"alpha_min and alpha_max must satisfy 0 < alpha_min <= 1 <= alpha_max, got [{alpha_min!r}, {alpha_max!r}]."
        )
    if not (math.isfinite(kkt_tol) and kkt_tol > 0.0):
        raise ValueError(f"kkt_tol must be finite and positive, got {kkt_tol!r}.")

    res = solve_normalized_water_filling(
        congestion,
        pillars,
        s_factor=float(s_factor),
        alpha_min=a_min,
        alpha_max=a_max,
        beta_pil=float(beta_pil),
        beta_reg=float(beta_reg),
        bisect_steps=int(bisect_steps),
        newton_iters=int(newton_iters),
        tol=float(tol),
    )
    kkt_u_max = float(res["kkt_u"]["max_residual"])
    kkt_dh_max = float(res["kkt_dh"]["max_residual"])
    kkt_ok = bool(kkt_u_max <= float(kkt_tol) and kkt_dh_max <= float(kkt_tol))
    res["kkt_u_max"] = kkt_u_max
    res["kkt_dh_max"] = kkt_dh_max
    res["kkt_tol"] = float(kkt_tol)
    res["kkt_ok"] = kkt_ok
    if strict_kkt and not kkt_ok:
        raise RuntimeError(
            f"WF KKT residual exceeded {kkt_tol:.1e}: kkt_u={kkt_u_max:.3e}, kkt_dh={kkt_dh_max:.3e}."
        )
    return res


__all__ = [
    "_MAX_SEG_PAIRS_PER_BATCH",
    "CrossingTableCache",
    "SharedXYContextCache",
    "Vis35Cache",
    "attach_wf_layer_heights",
    "batch_count_face_pair_crossings_fast",
    "build_layout_context_fast",
    "build_xy_geometry_cache",
    "compute_congestion_at_delta_eff_fast",
    "compute_height_references",
    "compute_s_factor",
    "compute_window_crossing_table_fast",
    "compute_xy_key",
    "effective_crossing_cap",
    "evaluate_25d_crossings_fast",
    "evaluate_band_mvar_full_width",
    "evaluate_band_mvar_truncated",
    "evaluate_gap_layout_metrics_fast",
    "extract_serialized_layer_heights",
    "serialize_layer_heights",
    "solve_normalized_wf_custom",
]
