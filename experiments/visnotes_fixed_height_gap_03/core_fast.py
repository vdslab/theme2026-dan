#!/usr/bin/env python3
"""Bit-exact fast evaluators, full-width 0.2H band MVAR, WF cache, and custom WF wrapper.

Reuses experiments.visnotes_fixed_height_gap_01.fixed_height_core and
experiments.visnotes_readability_metrics without mutating them.

Phase A improvements (esa #9699):
1. Bit-exact speedups (zero approximation):
   - batch_count_face_pair_crossings_fast: vectorized NumPy cumsum indexing
     replacing the per-pair Python loop with np.repeat/np.tile.
   - Grouped shapely.transform per integer layer instead of per-polygon
     shapely.affinity.affine_transform calls.
   - Shared vis_pair_cache across full-stack vis35, b5, and b20 evaluations,
     plus exact single-occluder and full-occluder-set bypasses reusing vis35.
   - Vis35Cache keyed by exact IEEE-754 height bytes so WF grid configs with
     identical u / delta_h vectors never re-run Shapely visibility.
2. Full-width 0.2H sliding band window (evaluate_band_mvar_full_width):
   - Excludes truncated upper-tail windows where h0 + d_h > h_max + 1e-12.
   - Falls back cleanly with is_full_width=False when d_h > h_max - h_min + 1e-12.
   - Keeps evaluate_band_mvar_truncated callable for old-vs-new comparisons.
3. Flexible normalized WF wrapper (solve_normalized_wf_custom):
   - Arbitrary alpha_min (e.g., 0.45, 0.55, 0.65), alpha_max (default 2.25),
     beta_pil, beta_reg, K <= 1 zero-division guards, and KKT verification on
     both normalized u and physical delta_h.
"""

from __future__ import annotations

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
    _evaluate_25d_crossings_with_bands,
    _evaluate_band_mvar_from_cache,
    build_layout_context as _orig_build_layout_context,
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

# Cap segment-pair allocations per vectorized batch to keep peak RAM bounded.
_MAX_SEG_PAIRS_PER_BATCH = 2_000_000
_BAND_TOL = 1e-12


# ---------------------------------------------------------------------------
# 1. Bit-exact cumsum contour-crossing counter & fast table builder
# ---------------------------------------------------------------------------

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
    """Bit-exact vectorized contour crossing counts using NumPy cumsum indexing.

    Produces the exact same int32 array as
    visnotes_readability_metrics._batch_count_face_pair_crossings.
    """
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

        # Sub-split unusually large pair batches so temporary index arrays stay compact.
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
        if total != 0:
            nz_mask = prod_all > 0
            all_nonzero = bool(np.all(nz_mask))
            if all_nonzero:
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

            # Build flattened pair id via prefix sum (strictly increasing starts since prod > 0).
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


def compute_window_crossing_table_fast(
    data: dict[str, Any],
    cap: int,
    delta_vis: float,
    w_vis: int = DEFAULT_W_VIS,
    *,
    azimuths: Sequence[float] = AZIMUTHS,
    elevation: float = ELEVATION_PRIMARY,
    normalize_canvas: str | bool = "auto",
) -> dict[str, Any]:
    """Bit-exact fast drop-in replacement for compute_window_crossing_table."""
    started_at = time.perf_counter()
    cap_int = int(cap)
    w_int = int(w_vis)
    if cap_int < 1:
        raise ValueError(f"cap must be >= 1, got {cap_int}.")
    if w_int < 1:
        raise ValueError(f"w_vis must be >= 1, got {w_int}.")
    if not (math.isfinite(delta_vis) and delta_vis > 0.0):
        raise ValueError(f"delta_vis must be finite and positive, got {delta_vis!r}.")

    canvas_data = _resolve_canvas_data(data, normalize_canvas=normalize_canvas)
    n_edges = len(canvas_data.get("hyperedges", ()))
    faces = _extract_face_rings_xy(canvas_data)
    n_faces = len(faces)
    d_max = min(w_int, cap_int - 1)
    if n_faces < 2 or d_max < 1:
        return {
            "pair_a": np.empty(0, dtype=np.int64),
            "pair_b": np.empty(0, dtype=np.int64),
            "table": np.zeros((0, cap_int), dtype=np.int32),
            "cap": cap_int,
            "w_vis": w_int,
            "delta_vis": float(delta_vis),
            "n_edges": n_edges,
            "elapsed_seconds": time.perf_counter() - started_at,
        }

    face_eids = np.array([eid for eid, _, _, _ in faces], dtype=np.int64)
    seg_counts = np.array([len(pts) for _, _, pts, _ in faces], dtype=np.int64)
    accum: dict[int, np.ndarray] = {}

    for az in azimuths:
        a, b, d_coef, e_coef, z_step = projection_matrix(az, elevation, delta_vis)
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
        base_boxes = shapely.box(bounds[:, 0], bounds[:, 1], bounds[:, 2], bounds[:, 3])
        max_shift = float(d_max) * z_step
        expanded_boxes = shapely.box(
            bounds[:, 0], bounds[:, 1], bounds[:, 2], bounds[:, 3] + max_shift,
        )
        cand_u, cand_v = STRtree(base_boxes).query(expanded_boxes, predicate="intersects")
        keep = cand_u < cand_v
        cand_u = cand_u[keep].astype(np.int64, copy=False)
        cand_v = cand_v[keep].astype(np.int64, copy=False)
        if not len(cand_u):
            continue

        segs = _build_segment_arrays_from_rings(proj_rings, face_eids.tolist(), None)
        sx0, sy0, sx1, sy1 = segs["x0"], segs["y0"], segs["x1"], segs["y1"]
        seg_offsets = segs["offsets"]
        u_ymin, u_ymax = bounds[:, 1], bounds[:, 3]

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
            )
            nz = np.flatnonzero(cnts > 0)
            for idx in nz.tolist():
                ea = int(face_eids[au[idx]])
                eb = int(face_eids[av[idx]])
                key = ea * n_edges + eb
                row = accum.get(key)
                if row is None:
                    row = np.zeros(cap_int, dtype=np.int32)
                    accum[key] = row
                row[dist] += int(cnts[idx])

    if not accum:
        return {
            "pair_a": np.empty(0, dtype=np.int64),
            "pair_b": np.empty(0, dtype=np.int64),
            "table": np.zeros((0, cap_int), dtype=np.int32),
            "cap": cap_int,
            "w_vis": w_int,
            "delta_vis": float(delta_vis),
            "n_edges": n_edges,
            "elapsed_seconds": time.perf_counter() - started_at,
        }

    sorted_keys = sorted(accum.keys())
    pair_a = np.array([k // n_edges for k in sorted_keys], dtype=np.int64)
    pair_b = np.array([k % n_edges for k in sorted_keys], dtype=np.int64)
    table = np.ascontiguousarray(np.vstack([accum[k] for k in sorted_keys]), dtype=np.int32)
    return {
        "pair_a": pair_a,
        "pair_b": pair_b,
        "table": table,
        "cap": cap_int,
        "w_vis": w_int,
        "delta_vis": float(delta_vis),
        "n_edges": n_edges,
        "elapsed_seconds": time.perf_counter() - started_at,
    }


def compute_congestion_at_delta_eff_fast(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    *,
    delta_eff: float,
    num_layers: int | None = None,
    crossing_table: dict[str, Any] | None = None,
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
    """Bit-exact fast wrapper matching fixed_height_core.compute_congestion_at_delta_eff."""
    d_eff = float(delta_eff)
    if not math.isfinite(d_eff) or d_eff <= 0.0:
        raise ValueError(f"delta_eff must be finite and strictly positive, got {delta_eff!r}.")

    started_at = time.perf_counter()
    z = extract_layers(data, layers)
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
        azimuths=azimuths,
        elevation=elevation,
        z_step_ratio=d_eff,
    )

    xing_table_sec = 0.0
    if use_crossing_density and w_xing > 0.0:
        need_build = (
            crossing_table is None
            or int(crossing_table.get("cap", 0)) < k_count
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
                max(1, k_count),
                d_eff,
                w_vis=w_vis,
                azimuths=azimuths,
                elevation=elevation,
                normalize_canvas="never",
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
        + float(w_occ) * gap_stats["occlusion_density"]
        + float(w_pierce) * gap_stats["piercing_density"]
        + float(w_dens) * gap_stats["layer_density"]
        + (float(w_xing) * norm_x if use_crossing_density else 0.0)
    )
    occ_norm = gap_stats["occlusion_density"]
    return {
        "num_layers": k_count,
        "delta_eff": d_eff,
        "pillars": [int(v) for v in gap_stats["pillars"].tolist()],
        "congestion": congestion.tolist(),
        "occlusion_raw": gap_stats["occlusion_raw"].tolist(),
        "occlusion_density": occ_norm.tolist(),
        "occlusion_nonzero_gaps": int(np.count_nonzero(gap_stats["occlusion_raw"] > 0.0)),
        "omega_asym_total": float(gap_stats["omega_asym_total"]),
        "piercing_raw": gap_stats["piercing_raw"].tolist(),
        "piercing_density": gap_stats["piercing_density"].tolist(),
        "layer_density_raw": gap_stats["layer_density_raw"].tolist(),
        "layer_density": gap_stats["layer_density"].tolist(),
        "crossing_raw": raw_x.tolist(),
        "crossing_density": norm_x.tolist(),
        "crossing_nonzero_gaps": int(np.count_nonzero(raw_x > 0.0)),
        "window_crossing_total": float(xing_total),
        "max_norm_occ": float(np.max(occ_norm)) if len(occ_norm) else 0.0,
        "max_norm_xing": float(np.max(norm_x)) if len(norm_x) else 0.0,
        "crossing_table_seconds": xing_table_sec,
        "elapsed_seconds": time.perf_counter() - started_at,
    }


# ---------------------------------------------------------------------------
# 2. Grouped shapely.transform layout context & Vis35Cache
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
) -> dict[str, Any]:
    """Build layout context reusing fixed_height_core logic with grouped shapely.transform."""
    z = extract_layers(data, layers)
    n_edges = len(z)
    k_count = int(z.max()) + 1 if n_edges else 0
    used_layers = int(len(np.unique(z))) if n_edges else 0
    empty_layer_count = int(k_count - used_layers)

    overlaps = extract_overlaps_independent(data)
    overlap_violations = count_overlap_violations(data, z, overlaps=overlaps)
    pen_info = compute_penetration_info(
        data, z, num_layers=k_count, penetration_mode=penetration_mode,
    )
    gap_pillars = compute_gap_pillars(data, z, num_layers=k_count)
    b_int = float(compute_physical_pillar_length(data, z, None))
    n_shared_pillars = sum(1 for _, inc in _vertex_incident_edges(data) if len(inc) >= 2)

    faces = extract_normalized_faces(data)
    face_eids = [eid for eid, _, _ in faces]
    face_polys = [poly for _, poly, _ in faces]
    face_polys_arr = np.asarray(face_polys, dtype=object) if face_polys else np.empty(0, dtype=object)
    face_norm_areas = np.array([area for _, _, area in faces], dtype=np.float64)
    face_layers = np.array([int(z[eid]) for eid in face_eids], dtype=np.int64)
    layer_groups = _build_layer_groups(face_layers)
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

    # Rings and 2D crossings (bit-exact with fixed_height_core).
    ring_faces = _extract_face_rings_xy(data)
    ring_eids = [eid for eid, _, _, _ in ring_faces]
    ring_rids = [rids for _, rids, _, _ in ring_faces]
    ring_pts = [pts for _, _, pts, _ in ring_faces]
    ring_layers = np.array([int(z[eid]) for eid in ring_eids], dtype=np.int64)

    if len(ring_faces) >= 2:
        from experiments.visnotes_readability_metrics import _query_segment_crossings_strtree
        segs_2d = _build_segment_arrays_from_rings(ring_pts, ring_eids, ring_rids)
        si_2d, _ = _query_segment_crossings_strtree(segs_2d, face_layers=None, check_shared_node_ids=True)
        x2d = int(len(si_2d))
    else:
        x2d = 0

    contour_ink_by_elev: dict[float, float] = {}
    base_proj_rings: dict[float, list[tuple[list[np.ndarray], float]]] = {}
    base_proj_polys: dict[float, list[tuple[list[BaseGeometry], float]]] = {}
    base_proj_polys_by_layer: dict[float, list[tuple[list[tuple[int, np.ndarray, np.ndarray]], float]]] = {}

    for elev in (float(elevation_primary), float(elevation_secondary)):
        az_inks: list[float] = []
        per_az_rings: list[tuple[list[np.ndarray], float]] = []
        per_az_polys: list[tuple[list[BaseGeometry], float]] = []
        per_az_layered: list[tuple[list[tuple[int, np.ndarray, np.ndarray]], float]] = []
        for az in azimuths:
            a, b, d_coef, e_coef, z_step = projection_matrix(az, elev, float(delta_ref))
            p_rings = [_project_ring_points(pts, 0.0, a, b, d_coef, e_coef, z_step) for pts in ring_pts]
            az_len = 0.0
            for pr in p_rings:
                az_len += float(np.sum(np.linalg.norm(np.roll(pr, -1, axis=0) - pr, axis=1)))
            az_inks.append(az_len)
            per_az_rings.append((p_rings, z_step))

            if len(face_polys_arr):
                polys_0_arr = _transform_linear_2d(face_polys_arr, a, b, d_coef, e_coef)
                polys_0_list = polys_0_arr.tolist()
                layered = [
                    (layer_id, idxs, polys_0_arr[idxs])
                    for layer_id, idxs in layer_groups
                ]
            else:
                polys_0_list = []
                layered = []
            per_az_polys.append((polys_0_list, z_step))
            per_az_layered.append((layered, z_step))

        contour_ink_by_elev[elev] = float(np.mean(az_inks)) if az_inks else 0.0
        base_proj_rings[elev] = per_az_rings
        base_proj_polys[elev] = per_az_polys
        base_proj_polys_by_layer[elev] = per_az_layered

    return {
        "data": data,
        "layout_key": str(layout_key),
        "z": z,
        "n_edges": n_edges,
        "k_count": k_count,
        "used_layers": used_layers,
        "empty_layer_count": empty_layer_count,
        "delta_ref": float(delta_ref),
        "azimuths": tuple(float(a) for a in azimuths),
        "elevation_primary": float(elevation_primary),
        "elevation_secondary": float(elevation_secondary),
        "overlaps": overlaps,
        "overlap_violations": int(overlap_violations),
        "pen_info": {
            "inclusive": int(pen_info["inclusive"]),
            "strict": int(pen_info["strict"]),
            "boundary": int(pen_info["boundary"]),
            "active": int(pen_info["active"]),
        },
        "gap_pillars": gap_pillars,
        "n_shared_pillars": int(n_shared_pillars),
        "b_int": b_int,
        "face_eids": face_eids,
        "face_polys": face_polys,
        "face_norm_areas": face_norm_areas,
        "face_layers": face_layers,
        "layer_groups": layer_groups,
        "base_single_comp": base_single_comp,
        "med_face_area": med_face_area,
        "ring_eids": ring_eids,
        "ring_rids": ring_rids,
        "ring_layers": ring_layers,
        "x2d": x2d,
        "contour_ink_by_elev": contour_ink_by_elev,
        "base_proj_rings": base_proj_rings,
        "base_proj_polys": base_proj_polys,
        "base_proj_polys_by_layer": base_proj_polys_by_layer,
    }


def _heights_bytes_key(heights: np.ndarray) -> bytes:
    """Canonical IEEE-754 byte key for layer height vectors (normalizing -0.0 to +0.0)."""
    arr = np.asarray(heights, dtype=np.float64)
    norm = arr + 0.0
    return np.ascontiguousarray(norm, dtype="<f8").tobytes()


class Vis35Cache:
    """Exact IEEE-754-keyed LRU cache for reusing vis35, vis18, band, and crossing evaluations.

    Stores lightweight scalar dicts across all keys while bounding heavy Shapely
    band_cache retention via max_band_entries so RAM stays controlled across
    large WF parameter grids.
    """

    def __init__(
        self,
        *,
        max_band_entries: int = 8,
        max_scalar_entries: int = 256,
    ) -> None:
        self.max_band_entries = max(0, int(max_band_entries))
        self.max_scalar_entries = max(1, int(max_scalar_entries))
        self._vis_scalars: OrderedDict[tuple[str, float, bytes], dict[str, Any]] = OrderedDict()
        self._band_caches: OrderedDict[tuple[str, float, bytes], dict[str, Any]] = OrderedDict()
        self._band_results: OrderedDict[tuple[str, float, bytes, float, bool], dict[str, Any]] = OrderedDict()
        self._crossing_results: OrderedDict[tuple[str, float, bytes, float, float, int], dict[str, float]] = OrderedDict()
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
        """Build collision-free IEEE-754 key for a layout height vector."""
        return (str(layout_key), float(elevation), _heights_bytes_key(np.asarray(heights, dtype=np.float64)))

    @staticmethod
    def make_gap_key(
        gaps_or_u: Sequence[float] | np.ndarray,
        *,
        layout_key: str = "",
        s_factor: float = 1.0,
    ) -> tuple[str, float, bytes]:
        """Build collision-free key directly from normalized u or physical delta_h vector."""
        arr = np.asarray(gaps_or_u, dtype=np.float64)
        scaled = arr * float(s_factor)
        return (str(layout_key), float(s_factor), _heights_bytes_key(scaled))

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

    def get_crossings(self, key: tuple[str, float, bytes, float, float, int]) -> dict[str, float] | None:
        res = self._crossing_results.get(key)
        if res is not None:
            self._crossing_results.move_to_end(key)
            self.hits_xing += 1
        else:
            self.misses_xing += 1
        return res

    def put_crossings(self, key: tuple[str, float, bytes, float, float, int], value: dict[str, float]) -> None:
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
# 3. Fast visibility evaluator with shared vis_pair_cache & full-stack bypass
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
            sh = float(heights[layer_id]) * z_step
            proj_polys[idxs] = _transform_shift_y(base_arr, sh)
        return proj_polys

    # Fallback when caller passes a context produced by fixed_height_core.build_layout_context.
    polys_0, z_step = ctx["base_proj_polys"][elev][az_idx]
    face_layers = ctx["face_layers"]
    proj_polys = np.empty(n_faces, dtype=object)
    polys_0_arr = np.asarray(polys_0, dtype=object)
    for layer_id, idxs in _build_layer_groups(face_layers):
        sh = float(heights[layer_id]) * z_step
        proj_polys[idxs] = _transform_shift_y(polys_0_arr[idxs], sh)
    return proj_polys


def _evaluate_visibility_from_context_fast(
    ctx: dict[str, Any],
    heights: np.ndarray,
    *,
    elevation: float,
    severe_threshold: float = DEFAULT_SEVERE_THRESHOLD,
    clean_threshold: float = DEFAULT_CLEAN_THRESHOLD,
    keep_hits_for_bands: bool = False,
) -> tuple[dict[str, Any], dict[str, Any] | None]:
    """Exact union visibility using grouped shapely.transform and seeding shared vis_pair_cache."""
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

    proj_polys_by_az: list[np.ndarray] = []
    hits_by_az: list[tuple[np.ndarray, np.ndarray]] = []
    occ_by_az_v: list[dict[int, tuple[int, ...]]] = []
    vis_pair_cache: dict[tuple[int, int, tuple[int, ...]], float] = {}

    for az_idx, az in enumerate(azimuths):
        clean_matrix[az_idx] = base_single_comp.astype(np.float64)
        proj_polys = _project_polys_grouped(ctx, elev, az_idx, heights, n_faces)

        up_hits = np.empty(0, dtype=np.int64)
        lo_hits = np.empty(0, dtype=np.int64)
        grouped_sorted: dict[int, tuple[int, ...]] = {}
        if n_faces >= 2:
            left, right = STRtree(proj_polys).query(proj_polys, predicate="intersects")
            if len(left):
                mask = face_layers[left] > face_layers[right]
                up_hits = left[mask].astype(np.int64, copy=False)
                lo_hits = right[mask].astype(np.int64, copy=False)
                occluders: dict[int, list[int]] = {}
                for u_pos, v_pos in zip(up_hits.tolist(), lo_hits.tolist(), strict=True):
                    occluders.setdefault(v_pos, []).append(u_pos)
                for v_pos, u_list in occluders.items():
                    denom = float(face_proj_areas[v_pos])
                    if denom <= 0.0:
                        if keep_hits_for_bands:
                            u_tup = tuple(sorted(u_list))
                            grouped_sorted[v_pos] = u_tup
                            vis_pair_cache[(az_idx, v_pos, u_tup)] = 1.0
                        continue
                    upper_union = (
                        proj_polys[u_list[0]]
                        if len(u_list) == 1
                        else unary_union([proj_polys[u] for u in u_list])
                    )
                    if not upper_union.is_valid:
                        upper_union = upper_union.buffer(0)
                    if upper_union is None or upper_union.is_empty:
                        if keep_hits_for_bands:
                            u_tup = tuple(sorted(u_list))
                            grouped_sorted[v_pos] = u_tup
                            vis_pair_cache[(az_idx, v_pos, u_tup)] = 1.0
                        continue
                    inter = proj_polys[v_pos].intersection(upper_union)
                    occluded_area = float(inter.area) if inter is not None and not inter.is_empty else 0.0
                    cov = min(1.0, max(0.0, occluded_area / denom))
                    vis_ratio = 1.0 - cov
                    vis_matrix[az_idx, v_pos] = vis_ratio
                    if keep_hits_for_bands:
                        u_tup = tuple(sorted(u_list))
                        grouped_sorted[v_pos] = u_tup
                        vis_pair_cache[(az_idx, v_pos, u_tup)] = vis_ratio
                    if vis_ratio + 1e-12 < clean_threshold:
                        clean_matrix[az_idx, v_pos] = 0.0
                    elif occluded_area > PROJ_AREA_EPS:
                        rem = _clean_polygonal(proj_polys[v_pos].difference(upper_union))
                        n_comp = _count_significant_polygon_components(
                            rem, max(PROJ_AREA_EPS, CLEAN_SLIVER_REL_EPS * denom),
                        )
                        clean_matrix[az_idx, v_pos] = 1.0 if n_comp == 1 else 0.0

        if keep_hits_for_bands:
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
    cache = (
        {
            "proj_polys_by_az": proj_polys_by_az,
            "hits_by_az": hits_by_az,
            "occ_by_az_v": occ_by_az_v,
            "vis_matrix": vis_matrix,
            "vis_pair_cache": vis_pair_cache,
            "face_proj_areas": face_proj_areas,
            "face_heights": face_heights,
        }
        if keep_hits_for_bands
        else None
    )
    return res, cache


# ---------------------------------------------------------------------------
# 4. Full-width 0.2H (and truncated comparison) sliding band MVAR
# ---------------------------------------------------------------------------

def _ensure_band_cache_helpers(band_cache: dict[str, Any]) -> tuple[
    list[dict[int, tuple[int, ...]]],
    dict[tuple[int, int, tuple[int, ...]], float],
    np.ndarray | None,
]:
    """Attach occ_by_az_v and shared vis_pair_cache even if band_cache came from fixed_height_core."""
    occ_by_az_v = band_cache.get("occ_by_az_v")
    if occ_by_az_v is None:
        hits_by_az = band_cache["hits_by_az"]
        occ_by_az_v = []
        for up_hits, lo_hits in hits_by_az:
            grouped: dict[int, list[int]] = {}
            for u_pos, v_pos in zip(up_hits.tolist(), lo_hits.tolist(), strict=True):
                grouped.setdefault(v_pos, []).append(u_pos)
            occ_by_az_v.append({v: tuple(sorted(us)) for v, us in grouped.items()})
        band_cache["occ_by_az_v"] = occ_by_az_v

    vis_pair_cache = band_cache.get("vis_pair_cache")
    if vis_pair_cache is None:
        vis_pair_cache = {}
        band_cache["vis_pair_cache"] = vis_pair_cache

    vis_matrix = band_cache.get("vis_matrix")
    return occ_by_az_v, vis_pair_cache, vis_matrix


def _evaluate_band_mvar_core(
    ctx: dict[str, Any],
    band_cache: dict[str, Any],
    band_delta_h: float,
    *,
    full_mvar: float,
    full_width_only: bool,
    shared_vis_pair_cache: dict[tuple[int, int, tuple[int, ...]], float] | None = None,
) -> dict[str, Any]:
    """Exact sliding band MVAR evaluator sharing vis_pair_cache and full-stack bypasses."""
    d_h = float(band_delta_h)
    delta_ref = float(ctx["delta_ref"])
    face_heights = band_cache["face_heights"]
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
    span = h_max - h_min
    if d_h <= 0.0 or span <= d_h + _BAND_TOL:
        is_fw = bool(d_h <= 0.0 or abs(span - d_h) <= _BAND_TOL)
        return {
            "band_delta_h": d_h,
            "window_count": 1,
            "truncated_skipped": 0,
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

    # Defensive fallback if tolerance edge left zero full-width windows.
    if not windows:
        return {
            "band_delta_h": d_h,
            "window_count": 1,
            "truncated_skipped": len(skipped_ranges),
            "is_full_width": False,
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

    proj_polys_by_az = band_cache["proj_polys_by_az"]
    face_proj_areas = band_cache["face_proj_areas"]
    n_az = len(proj_polys_by_az)
    occ_by_az_v, cache_vis_pair, vis_matrix = _ensure_band_cache_helpers(band_cache)
    vis_pair_cache = cache_vis_pair if shared_vis_pair_cache is None else shared_vis_pair_cache

    win_mvars: list[float] = []
    win_counts: list[int] = []
    win_spans: list[tuple[float, float]] = []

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
                n_all = len(all_u)
                if n_all == 1:
                    if all_u[0] in member_set:
                        if full_vis_az is not None:
                            vis_sum_az += float(full_vis_az[v_pos])
                        else:
                            ckey = (az_idx, v_pos, all_u)
                            cached_vis = vis_pair_cache.get(ckey)
                            if cached_vis is None:
                                denom = float(face_proj_areas[v_pos])
                                if denom <= 0.0:
                                    cached_vis = 1.0
                                else:
                                    upper_geom = proj_polys[all_u[0]]
                                    if not upper_geom.is_valid:
                                        upper_geom = upper_geom.buffer(0)
                                    if upper_geom is None or upper_geom.is_empty:
                                        cached_vis = 1.0
                                    else:
                                        inter = proj_polys[v_pos].intersection(upper_geom)
                                        occluded = float(inter.area) if inter is not None and not inter.is_empty else 0.0
                                        cached_vis = 1.0 - min(1.0, max(0.0, occluded / denom))
                                vis_pair_cache[ckey] = cached_vis
                            vis_sum_az += cached_vis
                    else:
                        vis_sum_az += 1.0
                    continue

                active_list = [u for u in all_u if u in member_set]
                n_act = len(active_list)
                if n_act == 0:
                    vis_sum_az += 1.0
                    continue
                if n_act == n_all and full_vis_az is not None:
                    vis_sum_az += float(full_vis_az[v_pos])
                    continue

                active_u = tuple(active_list)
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
                        if n_act == 1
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
        "truncated_skipped": len(skipped_ranges),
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
    vis_pair_cache: dict[tuple[int, int, tuple[int, ...]], float] | None = None,
) -> dict[str, Any]:
    """Full-width sliding band MVAR excluding truncated upper-tail windows (h0 + d_h > h_max + 1e-12)."""
    return _evaluate_band_mvar_core(
        ctx,
        band_cache,
        band_delta_h,
        full_mvar=full_mvar,
        full_width_only=True,
        shared_vis_pair_cache=vis_pair_cache,
    )


def evaluate_band_mvar_truncated(
    ctx: dict[str, Any],
    band_cache: dict[str, Any],
    band_delta_h: float,
    *,
    full_mvar: float,
    vis_pair_cache: dict[tuple[int, int, tuple[int, ...]], float] | None = None,
) -> dict[str, Any]:
    """Legacy truncated-tail sliding band MVAR kept callable for old-vs-new comparisons."""
    return _evaluate_band_mvar_core(
        ctx,
        band_cache,
        band_delta_h,
        full_mvar=full_mvar,
        full_width_only=False,
        shared_vis_pair_cache=vis_pair_cache,
    )


# ---------------------------------------------------------------------------
# 5. Fast full layout metric evaluator with Vis35Cache & full-width 0.2H band
# ---------------------------------------------------------------------------

def evaluate_gap_layout_metrics_fast(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None,
    layer_heights: Sequence[float] | np.ndarray | None,
    *,
    delta_ref: float,
    h_ref: float,
    ctx: dict[str, Any] | None = None,
    vis35_cache: Vis35Cache | None = None,
    layout_key: str | None = None,
    include_secondary_elev: bool = True,
    include_band_metrics: bool = True,
    include_crossings: bool = True,
    full_width_band: bool = True,
    w_vis: int = DEFAULT_W_VIS,
) -> dict[str, Any]:
    """Fast bit-exact layout metrics evaluator with shared vis_pair_cache and full-width 0.2H bands."""
    d_ref = float(delta_ref)
    if ctx is None:
        ctx = build_layout_context_fast(
            data, layers, delta_ref=d_ref, layout_key=("" if layout_key is None else layout_key),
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
            b5_res = vis35_cache.get_band(b5_key)
            b20_res = vis35_cache.get_band(b20_key)
            need_band_compute = (b5_res is None) or (b20_res is None)
        else:
            need_band_compute = True

    vis35: dict[str, Any] | None = None
    cache35: dict[str, Any] | None = None
    if vis35_cache is not None:
        vis35, cache35 = vis35_cache.get_vis(vis35_key, need_band_cache=need_band_compute)
        if vis35 is not None and (not need_band_compute or cache35 is not None):
            vis35_cache.hits_vis35 += 1
        else:
            vis35_cache.misses_vis35 += 1
            vis35, cache35 = _evaluate_visibility_from_context_fast(
                ctx, heights, elevation=elev_prim, keep_hits_for_bands=need_band_compute,
            )
            vis35_cache.put_vis(vis35_key, vis35, cache35)
    else:
        vis35, cache35 = _evaluate_visibility_from_context_fast(
            ctx, heights, elevation=elev_prim, keep_hits_for_bands=need_band_compute,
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
        shared_pair_cache: dict[tuple[int, int, tuple[int, ...]], float] | None = None
        if cache35 is not None:
            _, shared_pair_cache, _ = _ensure_band_cache_helpers(cache35)
        if b5_res is None:
            if cache35 is not None:
                b5_res = band_fn(
                    ctx, cache35, band_5dv, full_mvar=vis35["mvar"], vis_pair_cache=shared_pair_cache,
                )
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
        if b20_res is None:
            if cache35 is not None:
                b20_res = band_fn(
                    ctx, cache35, band_020h, full_mvar=vis35["mvar"], vis_pair_cache=shared_pair_cache,
                )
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
            "band_5dv": band_5dv,
            "mvar_band_5dv": b5_res["mvar_mean"],
            "mvar_band_5dv_mean": b5_res["mvar_mean"],
            "mvar_band_5dv_weighted": b5_res["mvar_weighted"],
            "mvar_band_5dv_densest": b5_res["densest_mvar"],
            "mvar_band_5dv_min": b5_res["mvar_min"],
            "mvar_band_5dv_windows": b5_res["window_count"],
            "mvar_band_5dv_truncated_skipped": b5_res["truncated_skipped"],
            "mvar_band_5dv_is_full_width": b5_res["is_full_width"],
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
        xc_key = (lkey, elev_prim, h_bytes, band_5dv, band_020h, int(w_vis))
        xc: dict[str, float] | None = None
        if vis35_cache is not None:
            xc = vis35_cache.get_crossings(xc_key)
        if xc is None:
            xc = _evaluate_25d_crossings_with_bands(
                ctx,
                heights,
                elevation=elev_prim,
                band_delta_5dv=band_5dv,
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
# 6. Flexible normalized water-filling solver wrapper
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
    """Solve normalized WF for arbitrary alpha_min/alpha_max/beta_pil/beta_reg with KKT check.

    Supports u_min in {0.45, 0.55, 0.65} (or any 0 < alpha_min <= 1 <= alpha_max),
    safely guards K <= 1 (len(congestion) == 0), and verifies KKT residuals on both
    normalized u and physical delta_h = s * u.
    """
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
    "Vis35Cache",
    "batch_count_face_pair_crossings_fast",
    "build_layout_context_fast",
    "compute_congestion_at_delta_eff_fast",
    "compute_height_references",
    "compute_s_factor",
    "compute_window_crossing_table_fast",
    "evaluate_band_mvar_full_width",
    "evaluate_band_mvar_truncated",
    "evaluate_gap_layout_metrics_fast",
    "solve_normalized_wf_custom",
]
