"""Separated Z-step 4-Dir projection metrics and topological lower-bound diagnostics.

Implements Phase 0/1 evaluation components for `free_xy_coopt_01`:
  1. Intrinsic scale extraction (`xy_span`, `core_span_q5_95`, `median_edge_length`)
     and decoupled 4-direction oblique projection FP/TP metrics invariant to
     rigid scaling/translation and isolated outlier inflation.
  2. Separated overlap & lower-bound diagnostics:
     - (i)   Current/input XY overlap graph `omega(C_{>=1})` & DSatur `K(C_{>=1})`
             (plus full `C_{>=0}` and shared-vertex breakdown 0 / 1 / 2 / >=3).
     - (ii)  XY-independent convex-polygon clique lower bound `omega(C_{>=3}^{topo})`.
     - (iii) 2-adjacent bundle lower bound `ceil(q / 2)` for >=3 hyperedges sharing
             the same 2 vertices (Oliver 2024/2025 forbidden structure).
  3. Unified layout evaluation & independent Shapely `STRtree` verification.
"""

from __future__ import annotations

from collections import defaultdict
import hashlib
from itertools import combinations, groupby
import json
import math
from pathlib import Path
import time

import numpy as np
from scipy.spatial import cKDTree, procrustes
import shapely
from shapely import STRtree
from shapely.affinity import affine_transform
from shapely.geometry import Point, Polygon

from experiments.visnotes_c2_repair_01.local_repair import simple_ring_non_crossing
from solve_layers import dsatur_coloring
from solve_polygon_layout import PolygonProblem, face_metrics, signed_area

AREA_TOLERANCE = 1e-9
PROJ_AREA_EPS = 1e-12
AZIMUTHS_4DIR = (45, 135, 225, 315)
DEFAULT_SPAN_Z_FACTOR = 0.01
DEFAULT_CORE_Z_FACTOR = 0.01
DEFAULT_MEDIAN_EDGE_Z_FACTOR = 0.10


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def edge_ring_coords(nodes_by_id: dict, edge: dict) -> list[tuple[float, float]]:
    ring = [
        pt
        for pt, _ in groupby(
            (float(nodes_by_id[u]["x"]), float(nodes_by_id[u]["y"]))
            for u in edge["nodes"]
        )
    ]
    if len(ring) > 1 and ring[-1] == ring[0]:
        ring.pop()
    return ring


def all_interior_angles_degrees(pts: np.ndarray) -> np.ndarray:
    ring = pts
    if len(ring) < 3:
        return np.array([], dtype=np.float64)
    if signed_area(ring) < 0:
        ring = ring[::-1]
    prev_pts = np.roll(ring, 1, axis=0)
    next_pts = np.roll(ring, -1, axis=0)
    v_prev = prev_pts - ring
    v_next = next_pts - ring
    len_prev = np.linalg.norm(v_prev, axis=1)
    len_next = np.linalg.norm(v_next, axis=1)
    if np.min(len_prev) <= 1e-12 or np.min(len_next) <= 1e-12:
        return np.zeros(len(ring), dtype=np.float64)
    ang_next = np.arctan2(v_next[:, 1], v_next[:, 0])
    ang_prev = np.arctan2(v_prev[:, 1], v_prev[:, 0])
    interior = np.mod(ang_prev - ang_next, 2.0 * math.pi)
    interior = np.where(interior <= 1e-12, 2.0 * math.pi, interior)
    return np.degrees(interior)


def _extract_face_and_edge_lengths(payload: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (face_edge_lengths, all_edge_lengths, face_member_coords) in world coordinates."""
    nodes_by_id = {n["id"]: n for n in payload["nodes"]}
    face_lengths: list[float] = []
    all_lengths: list[float] = []
    face_vertex_ids: set = set()

    for edge in payload["hyperedges"]:
        uniq = list(dict.fromkeys(edge["nodes"]))
        ring = edge_ring_coords(nodes_by_id, edge)
        if len(uniq) >= 3 and len(ring) >= 3:
            face_vertex_ids.update(uniq)
            arr = np.asarray(ring, dtype=np.float64)
            diffs = np.roll(arr, -1, axis=0) - arr
            lens = np.linalg.norm(diffs, axis=1)
            nz = lens[lens > 1e-12]
            if len(nz):
                face_lengths.extend(nz.tolist())
                all_lengths.extend(nz.tolist())
        elif len(ring) >= 2:
            arr = np.asarray(ring, dtype=np.float64)
            diffs = arr[1:] - arr[:-1]
            lens = np.linalg.norm(diffs, axis=1)
            nz = lens[lens > 1e-12]
            if len(nz):
                all_lengths.extend(nz.tolist())

    if face_vertex_ids:
        face_pts = np.asarray(
            [(float(nodes_by_id[u]["x"]), float(nodes_by_id[u]["y"])) for u in sorted(face_vertex_ids, key=str)],
            dtype=np.float64,
        )
    else:
        face_pts = np.asarray(
            [(float(n["x"]), float(n["y"])) for n in payload["nodes"]],
            dtype=np.float64,
        )

    return (
        np.asarray(face_lengths, dtype=np.float64),
        np.asarray(all_lengths, dtype=np.float64),
        face_pts,
    )


def compute_xy_scales(
    payload: dict,
    *,
    span_z_factor: float = DEFAULT_SPAN_Z_FACTOR,
    core_z_factor: float = DEFAULT_CORE_Z_FACTOR,
    median_edge_z_factor: float = DEFAULT_MEDIAN_EDGE_Z_FACTOR,
) -> dict:
    """Compute span, 5-95% core span, median edge length, and corresponding z_step_world values."""
    nodes = payload["nodes"]
    if not nodes:
        return {
            "xy_span": 1.0,
            "core_span_q5_95": 1.0,
            "median_edge_length": 1.0,
            "edge_length_count": 0,
            "span_center": [0.0, 0.0],
            "core_center_q5_95": [0.0, 0.0],
            "median_edge_center": [0.0, 0.0],
            "core_fallback_used": True,
            "median_edge_fallback_used": True,
            "z_step_world_span": float(span_z_factor),
            "z_step_world_core_q5_95": float(core_z_factor),
            "z_step_world_median_edge": float(median_edge_z_factor),
        }

    pts = np.asarray([[float(n["x"]), float(n["y"])] for n in nodes], dtype=np.float64)
    p_min = pts.min(axis=0)
    p_max = pts.max(axis=0)
    span_center = ((p_max + p_min) / 2.0).tolist()
    xy_span = float(max(np.ptp(pts[:, 0]), np.ptp(pts[:, 1])))
    if xy_span <= 1e-12:
        xy_span = 1.0

    q5x, q95x = [float(v) for v in np.percentile(pts[:, 0], [5.0, 95.0])]
    q5y, q95y = [float(v) for v in np.percentile(pts[:, 1], [5.0, 95.0])]
    core_span = float(max(q95x - q5x, q95y - q5y))
    core_center = [0.5 * (q5x + q95x), 0.5 * (q5y + q95y)]
    core_fallback = False
    if core_span <= 1e-12:
        core_span = xy_span
        core_center = list(span_center)
        core_fallback = True

    face_lens, all_lens, face_pts = _extract_face_and_edge_lengths(payload)
    med_fallback = False
    if len(face_lens):
        l_med = float(np.median(face_lens))
        edge_count = int(len(face_lens))
    elif len(all_lens):
        l_med = float(np.median(all_lens))
        edge_count = int(len(all_lens))
    else:
        l_med = xy_span
        edge_count = 0
        med_fallback = True

    if l_med <= 1e-12:
        l_med = xy_span
        med_fallback = True

    if len(face_pts):
        med_center = [float(np.median(face_pts[:, 0])), float(np.median(face_pts[:, 1]))]
    else:
        med_center = list(span_center)

    return {
        "xy_span": xy_span,
        "core_span_q5_95": core_span,
        "median_edge_length": l_med,
        "edge_length_count": edge_count,
        "span_center": [float(span_center[0]), float(span_center[1])],
        "core_center_q5_95": [float(core_center[0]), float(core_center[1])],
        "median_edge_center": [float(med_center[0]), float(med_center[1])],
        "core_fallback_used": core_fallback,
        "median_edge_fallback_used": med_fallback,
        "z_step_world_span": float(span_z_factor * xy_span),
        "z_step_world_core_q5_95": float(core_z_factor * core_span),
        "z_step_world_median_edge": float(median_edge_z_factor * l_med),
    }


def compute_4dir_fp_tp_for_z_step(
    payload: dict,
    *,
    z_step_world: float,
    norm_scale: float | None = None,
    center: tuple[float, float] | list[float] | None = None,
    elevation: float = 35.0,
    azimuths: tuple[int, ...] = AZIMUTHS_4DIR,
) -> dict:
    """Evaluate 4-direction orthographic projection FP/TP at a specified world Z step.

    Coordinates are shifted by `center` and divided by `norm_scale` before affine
    projection so that `PROJ_AREA_EPS` remains scale-invariant under rigid scaling
    and outlier-insensitive when intrinsic center/scale are supplied.
    """
    nodes = payload["nodes"]
    edges = payload["hyperedges"]
    if not nodes or not edges:
        return {
            "mean_fp": 0.0,
            "max_fp": 0,
            "mean_tp": 0.0,
            "z_step_world": float(z_step_world),
            "norm_scale": float(norm_scale or 1.0),
            "z_step_norm": float(z_step_world) / float(norm_scale or 1.0),
            "per_dir": {},
        }

    xy = {n["id"]: (float(n["x"]), float(n["y"])) for n in nodes}
    pts = np.asarray(list(xy.values()), dtype=np.float64)
    if center is None:
        c = (pts.max(axis=0) + pts.min(axis=0)) / 2.0
        cx, cy = float(c[0]), float(c[1])
    else:
        cx, cy = float(center[0]), float(center[1])

    if norm_scale is None:
        scale = float(max(np.ptp(pts, axis=0))) or 1.0
    else:
        scale = float(norm_scale) if float(norm_scale) > 1e-12 else 1.0

    norm_xy = {nid: ((x - cx) / scale, (y - cy) / scale) for nid, (x, y) in xy.items()}
    levels = [int(e.get("layer", 0)) for e in edges]
    bottom = min(levels) if levels else 0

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

    z_step_norm = float(z_step_world) / scale
    n_faces = len(faces)
    if n_faces < 2:
        return {
            "mean_fp": 0.0,
            "max_fp": 0,
            "mean_tp": 0.0,
            "z_step_world": float(z_step_world),
            "norm_scale": scale,
            "z_step_norm": z_step_norm,
            "per_dir": {},
        }

    a_idx, b_idx = np.triu_indices(n_faces, k=1)
    truth = np.array(
        [bool(member_sets[faces[i][0]] & member_sets[faces[j][0]]) for i, j in zip(a_idx, b_idx)],
        dtype=bool,
    )

    pitch = math.radians(elevation)
    z_step_proj = math.cos(pitch) * z_step_norm
    fps: list[int] = []
    tps: list[int] = []
    per_dir: dict[str, dict[str, int]] = {}
    for az in azimuths:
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
        per_dir[f"az{az}"] = {"fp": fp, "tp": tp}
        fps.append(fp)
        tps.append(tp)

    return {
        "mean_fp": round(float(np.mean(fps)), 2),
        "max_fp": int(np.max(fps)),
        "mean_tp": round(float(np.mean(tps)), 2),
        "z_step_world": float(z_step_world),
        "norm_scale": scale,
        "z_step_norm": z_step_norm,
        "per_dir": per_dir,
    }


def compute_4dir_fp_tp_multi(
    payload: dict,
    *,
    elevation: float = 35.0,
    span_z_factor: float = DEFAULT_SPAN_Z_FACTOR,
    core_z_factor: float = DEFAULT_CORE_Z_FACTOR,
    median_edge_z_factor: float = DEFAULT_MEDIAN_EDGE_Z_FACTOR,
    fixed_z_step_world: float | None = None,
    fixed_norm_scale: float | None = None,
    fixed_center: tuple[float, float] | list[float] | None = None,
) -> dict:
    """Compute 4-Dir FP/TP separated across `span`, `median_edge`, `core_q5_95`, and optional `fixed_ref`."""
    scales = compute_xy_scales(
        payload,
        span_z_factor=span_z_factor,
        core_z_factor=core_z_factor,
        median_edge_z_factor=median_edge_z_factor,
    )
    span_res = compute_4dir_fp_tp_for_z_step(
        payload,
        z_step_world=scales["z_step_world_span"],
        norm_scale=scales["xy_span"],
        center=scales["span_center"],
        elevation=elevation,
    )
    med_res = compute_4dir_fp_tp_for_z_step(
        payload,
        z_step_world=scales["z_step_world_median_edge"],
        norm_scale=scales["median_edge_length"],
        center=scales["median_edge_center"],
        elevation=elevation,
    )
    core_res = compute_4dir_fp_tp_for_z_step(
        payload,
        z_step_world=scales["z_step_world_core_q5_95"],
        norm_scale=scales["core_span_q5_95"],
        center=scales["core_center_q5_95"],
        elevation=elevation,
    )

    out: dict[str, object] = {
        "elevation_degrees": float(elevation),
        "scales": scales,
        "span": span_res,
        "median_edge": med_res,
        "core_q5_95": core_res,
    }
    if fixed_z_step_world is not None:
        ref_scale = fixed_norm_scale if fixed_norm_scale is not None else scales["core_span_q5_95"]
        ref_center = fixed_center if fixed_center is not None else scales["core_center_q5_95"]
        out["fixed_ref"] = compute_4dir_fp_tp_for_z_step(
            payload,
            z_step_world=float(fixed_z_step_world),
            norm_scale=float(ref_scale),
            center=ref_center,
            elevation=elevation,
        )
    return out


def _greedy_clique_seed(adj: list[set[int]]) -> list[int]:
    n = len(adj)
    best: list[int] = []
    for seed in sorted(range(n), key=lambda i: (-len(adj[i]), i)):
        if len(adj[seed]) + 1 <= len(best):
            break
        candidates = set(adj[seed])
        clique = [seed]
        while len(clique) + len(candidates) > len(best) and candidates:
            v = max(candidates, key=lambda u: (len(candidates & adj[u]), len(adj[u]), -u))
            clique.append(v)
            candidates.intersection_update(adj[v])
        if len(clique) > len(best):
            best = clique
    return sorted(best)


def exact_or_bounded_clique(
    n_vertices: int,
    pairs: list[tuple[int, int]] | tuple[tuple[int, int], ...],
    *,
    time_limit_s: float = 1.0,
) -> dict:
    """Compute a verified maximum clique (Tomita branch-and-bound with color upper bound)."""
    if n_vertices <= 0:
        return {"clique_size": 0, "witness_indices": [], "is_exact": True}

    adj: list[set[int]] = [set() for _ in range(n_vertices)]
    for a, b in pairs:
        if a != b:
            adj[a].add(b)
            adj[b].add(a)

    if not pairs:
        return {"clique_size": 1, "witness_indices": [0], "is_exact": True}

    best = _greedy_clique_seed(adj)
    if not best:
        best = [0]

    deadline = time.monotonic() + max(0.01, float(time_limit_s))
    timed_out = False

    def color_sort(cands: list[int]) -> tuple[list[int], list[int]]:
        """Greedy color classes giving valid upper-bound labels."""
        order: list[int] = []
        bounds: list[int] = []
        color_sets: list[set[int]] = []
        for v in sorted(cands, key=lambda u: (-len(adj[u]), u)):
            c_idx = 0
            v_adj = adj[v]
            while c_idx < len(color_sets) and (color_sets[c_idx] & v_adj):
                c_idx += 1
            if c_idx == len(color_sets):
                color_sets.append(set())
            color_sets[c_idx].add(v)
            order.append(v)
            bounds.append(c_idx + 1)
        # Re-order by increasing color number so popping from end visits highest upper bounds first
        paired = sorted(zip(bounds, order), key=lambda t: (t[0], -len(adj[t[1]]), -t[1]))
        return [v for _, v in paired], [b for b, _ in paired]

    def expand(cur: list[int], cands: list[int]) -> None:
        nonlocal best, timed_out
        if timed_out or not cands:
            if len(cur) > len(best):
                best = list(cur)
            return
        if time.monotonic() >= deadline:
            timed_out = True
            return
        verts, upper_bounds = color_sort(cands)
        cand_set = set(verts)
        while verts:
            if time.monotonic() >= deadline:
                timed_out = True
                return
            ub = upper_bounds.pop()
            v = verts.pop()
            if len(cur) + ub <= len(best):
                return
            cand_set.remove(v)
            next_cands = [u for u in cand_set if u in adj[v]]
            if not next_cands:
                if len(cur) + 1 > len(best):
                    best = cur + [v]
            elif len(cur) + 1 + len(next_cands) > len(best):
                cur.append(v)
                expand(cur, next_cands)
                cur.pop()

    active_verts = [v for v in range(n_vertices) if len(adj[v]) + 1 > len(best)]
    if active_verts:
        expand([], active_verts)

    witness = sorted(best)
    if any(b not in adj[a] for a, b in combinations(witness, 2)):
        raise ValueError("Internal error: clique witness is not a valid clique")
    return {
        "clique_size": len(witness),
        "witness_indices": witness,
        "is_exact": not timed_out,
    }


def _graph_bounds(
    n_vertices: int,
    pairs: list[tuple[int, int]] | tuple[tuple[int, int], ...],
    *,
    time_limit_s: float = 1.0,
) -> dict:
    if n_vertices <= 0:
        return {
            "edge_count": 0,
            "omega": 0,
            "omega_is_exact": True,
            "clique_witness": [],
            "dsatur_K": 0,
        }
    pair_list = sorted({(min(a, b), max(a, b)) for a, b in pairs if a != b})
    clq = exact_or_bounded_clique(n_vertices, pair_list, time_limit_s=time_limit_s)
    colors = dsatur_coloring(n_vertices, pair_list)
    if any(colors[a] == colors[b] for a, b in pair_list):
        raise ValueError("DSatur returned an invalid coloring")
    k_dsatur = len(set(colors.values()))
    return {
        "edge_count": len(pair_list),
        "omega": int(clq["clique_size"]),
        "omega_is_exact": bool(clq["is_exact"]),
        "clique_witness": clq["witness_indices"],
        "dsatur_K": int(k_dsatur),
    }


def extract_valid_polygons(payload: dict) -> tuple[list[tuple[int, Polygon, set]], int]:
    """Build Shapely polygons for all >=3-vertex hyperedges and count self-crossing/invalid ones."""
    nodes_by_id = {n["id"]: n for n in payload["nodes"]}
    valid_faces: list[tuple[int, Polygon, set]] = []
    invalid_or_self_crossing = 0
    for idx, edge in enumerate(payload["hyperedges"]):
        mset = set(edge["nodes"])
        if len(mset) < 3:
            continue
        ring = edge_ring_coords(nodes_by_id, edge)
        if len(ring) < 3:
            invalid_or_self_crossing += 1
            continue
        pts_arr = np.asarray(ring, dtype=np.float64)
        poly = Polygon(ring)
        is_simple = bool(
            poly.is_valid
            and not poly.is_empty
            and poly.area > AREA_TOLERANCE
            and simple_ring_non_crossing(pts_arr)
        )
        if not is_simple:
            invalid_or_self_crossing += 1
            repaired = poly.buffer(0)
            if repaired is not None and not repaired.is_empty and repaired.area > AREA_TOLERANCE:
                valid_faces.append((idx, repaired, mset))
        else:
            valid_faces.append((idx, poly, mset))
    return valid_faces, invalid_or_self_crossing


def diagnose_overlaps_and_bounds(
    payload: dict,
    *,
    clique_time_limit_s: float = 1.0,
    top_bundles_limit: int = 10,
) -> dict:
    """Separate XY-dependent overlap bounds, XY-independent >=3-shared clique bounds, and 2-adjacent bundle bounds."""
    edges = payload["hyperedges"]
    n_edges = len(edges)
    face_edge_indices: list[int] = []
    face_member_sets: dict[int, set] = {}
    for idx, edge in enumerate(edges):
        mset = set(edge["nodes"])
        if len(mset) >= 3:
            face_edge_indices.append(idx)
            face_member_sets[idx] = mset

    # --- (1) Current / Input XY overlap graph via independent STRtree ---
    valid_faces, invalid_faces_count = extract_valid_polygons(payload)
    overlaps_all: list[tuple[int, int]] = []
    buckets: dict[str, list[tuple[int, int]]] = {"0": [], "1": [], "2": [], ">=3": []}

    if len(valid_faces) >= 2:
        shapes = np.asarray([p for _, p, _ in valid_faces], dtype=object)
        left, right = STRtree(shapes).query(shapes, predicate="intersects")
        keep = left < right
        left, right = left[keep], right[keep]
        if len(left):
            areas = shapely.area(shapely.intersection(shapes[left], shapes[right]))
            hits = np.flatnonzero(areas > AREA_TOLERANCE)
            for k in hits:
                ei, _, mi = valid_faces[int(left[k])]
                ej, _, mj = valid_faces[int(right[k])]
                pair = (min(ei, ej), max(ei, ej))
                overlaps_all.append(pair)
                sh = len(mi & mj)
                if sh == 0:
                    buckets["0"].append(pair)
                elif sh == 1:
                    buckets["1"].append(pair)
                elif sh == 2:
                    buckets["2"].append(pair)
                else:
                    buckets[">=3"].append(pair)

    overlaps_all = sorted(set(overlaps_all))
    for k in buckets:
        buckets[k] = sorted(set(buckets[k]))
    overlaps_ge1 = sorted(set(buckets["1"] + buckets["2"] + buckets[">=3"]))
    overlaps_ge2 = sorted(set(buckets["2"] + buckets[">=3"]))

    xy_all_bounds = _graph_bounds(n_edges, overlaps_all, time_limit_s=clique_time_limit_s)
    xy_ge1_bounds = _graph_bounds(n_edges, overlaps_ge1, time_limit_s=clique_time_limit_s)
    xy_ge2_bounds = _graph_bounds(n_edges, overlaps_ge2, time_limit_s=clique_time_limit_s)
    xy_0_bounds = _graph_bounds(n_edges, buckets["0"], time_limit_s=clique_time_limit_s)

    has_layers = all("layer" in e for e in edges) and n_edges > 0
    actual_k = len({int(e["layer"]) for e in edges}) if has_layers else None
    same_layer_violations = None
    if has_layers:
        levels = [int(e["layer"]) for e in edges]
        same_layer_violations = sum(1 for a, b in overlaps_all if levels[a] == levels[b])

    # --- (2) XY-independent >=3 shared-vertex topological clique lower bound ---
    topo_ge3_pairs: list[tuple[int, int]] = []
    for pos_i in range(len(face_edge_indices)):
        ei = face_edge_indices[pos_i]
        mi = face_member_sets[ei]
        for pos_j in range(pos_i + 1, len(face_edge_indices)):
            ej = face_edge_indices[pos_j]
            if len(mi & face_member_sets[ej]) >= 3:
                topo_ge3_pairs.append((ei, ej))

    # Solve clique on active face indices (or n_edges; using face subset keeps indexing identical if mapped to n_edges)
    if face_edge_indices:
        topo_ge3_bounds = _graph_bounds(n_edges, topo_ge3_pairs, time_limit_s=clique_time_limit_s)
    else:
        topo_ge3_bounds = {
            "edge_count": 0,
            "omega": 0,
            "omega_is_exact": True,
            "clique_witness": [],
            "dsatur_K": 0,
        }

    # --- (3) 2-adjacent bundle bound: >=3 face hyperedges sharing the same 2 vertices ---
    pair_to_edges: dict[tuple, list[int]] = defaultdict(list)
    for ei in face_edge_indices:
        verts = sorted(face_member_sets[ei], key=lambda v: (str(type(v)), str(v)))
        for u, v in combinations(verts, 2):
            pair_to_edges[(u, v)].append(ei)

    bundles_ge3 = []
    q_hist: dict[int, int] = defaultdict(int)
    max_q_all = 0
    for (u, v), e_list in pair_to_edges.items():
        q = len(e_list)
        if q > max_q_all:
            max_q_all = q
        if q >= 3:
            q_hist[q] += 1
            bundles_ge3.append({
                "u": u,
                "v": v,
                "q": q,
                "lower_bound": (q + 1) // 2,
                "edge_indices": e_list,
                "edge_ids": [edges[idx]["id"] for idx in e_list],
            })

    bundles_ge3.sort(key=lambda row: (-row["q"], str(row["u"]), str(row["v"])))
    max_q_ge3 = bundles_ge3[0]["q"] if bundles_ge3 else 0
    bundle_lb = (max_q_ge3 + 1) // 2 if max_q_ge3 >= 3 else (1 if face_edge_indices else 0)
    combined_topo_lb = max(int(topo_ge3_bounds["omega"]), int(bundle_lb))

    return {
        "graph_counts": {
            "node_count": len(payload["nodes"]),
            "hyperedge_count": n_edges,
            "face_hyperedge_count": len(face_edge_indices),
            "valid_polygon_count": len(valid_faces),
            "invalid_or_self_crossing_count": invalid_faces_count,
        },
        "xy_overlap_diagnosis": {
            "overlaps_total": len(overlaps_all),
            "overlaps_0_shared": len(buckets["0"]),
            "overlaps_1_shared": len(buckets["1"]),
            "overlaps_2_shared": len(buckets["2"]),
            "overlaps_ge3_shared": len(buckets[">=3"]),
            "overlaps_ge1_shared": len(overlaps_ge1),
            "C_all": xy_all_bounds,
            "C_ge1": xy_ge1_bounds,
            "C_ge2": xy_ge2_bounds,
            "C_0": xy_0_bounds,
            "actual_K": actual_k,
            "same_layer_violations": same_layer_violations,
        },
        "topo_ge3_diagnosis": {
            "pair_count": len(topo_ge3_pairs),
            "realized_in_xy_count": len(buckets[">=3"]),
            "unrealized_in_xy_count": len(set(topo_ge3_pairs) - set(buckets[">=3"])),
            "omega_topo_ge3": int(topo_ge3_bounds["omega"]),
            "omega_is_exact": bool(topo_ge3_bounds["omega_is_exact"]),
            "dsatur_K_topo_ge3": int(topo_ge3_bounds["dsatur_K"]),
            "witness_edge_indices": topo_ge3_bounds["clique_witness"],
            "witness_edge_ids": [edges[idx]["id"] for idx in topo_ge3_bounds["clique_witness"]],
        },
        "two_adjacent_bundle_diagnosis": {
            "bundle_count_q_ge_3": len(bundles_ge3),
            "max_q_all": max_q_all,
            "max_q_ge_3": max_q_ge3,
            "bundle_lower_bound": bundle_lb,
            "q_histogram": {str(k): q_hist[k] for k in sorted(q_hist)},
            "top_bundles": bundles_ge3[:max(0, int(top_bundles_limit))],
        },
        "summary": {
            "xy_omega_all": int(xy_all_bounds["omega"]),
            "xy_dsatur_K_all": int(xy_all_bounds["dsatur_K"]),
            "xy_omega_ge1": int(xy_ge1_bounds["omega"]),
            "xy_dsatur_K_ge1": int(xy_ge1_bounds["dsatur_K"]),
            "topo_omega_ge3": int(topo_ge3_bounds["omega"]),
            "bundle_lower_bound": int(bundle_lb),
            "combined_topo_lower_bound": int(combined_topo_lb),
            "actual_K": actual_k,
        },
    }


def compute_knn_preservation(xy_ref: np.ndarray, xy_cur: np.ndarray, ks: tuple[int, ...] = (5, 10)) -> dict[str, float]:
    n = len(xy_ref)
    if n <= 1:
        return {f"knn{k}": 1.0 for k in ks}
    max_k = min(max(ks), n - 1)
    tree_ref = cKDTree(xy_ref)
    tree_cur = cKDTree(xy_cur)
    _, idx_ref = tree_ref.query(xy_ref, k=max_k + 1)
    _, idx_cur = tree_cur.query(xy_cur, k=max_k + 1)
    out = {}
    for k in ks:
        kk = min(k, n - 1)
        if kk <= 0:
            out[f"knn{k}"] = 1.0
            continue
        scores = []
        for i in range(n):
            ref_nb = [int(j) for j in idx_ref[i] if int(j) != i][:kk]
            cur_nb_top = {int(j) for j in [x for x in idx_cur[i] if int(x) != i][:kk]}
            scores.append(len(set(ref_nb) & cur_nb_top) / kk)
        out[f"knn{k}"] = round(float(np.mean(scores)), 4)
    return out


def compute_procrustes_residual(xy_ref: np.ndarray, xy_cur: np.ndarray) -> float:
    if len(xy_ref) < 3:
        return 0.0
    if float(np.ptp(xy_ref)) <= 1e-12 or float(np.ptp(xy_cur)) <= 1e-12:
        return 0.0
    _, _, disparity = procrustes(xy_ref, xy_cur)
    return round(float(disparity), 6)


def evaluate_layout_unified(
    payload: dict,
    ref_payload: dict | None = None,
    *,
    dataset_name: str = "",
    method_id: str = "",
    elevation: float = 35.0,
    fixed_z_step_world: float | None = None,
    fixed_norm_scale: float | None = None,
    fixed_center: tuple[float, float] | list[float] | None = None,
) -> dict:
    """Unified evaluation of 3D metrics, separated 4-Dir FP/TP, topological bounds, 2D shape, and STRtree checks."""
    ref = ref_payload if ref_payload is not None else payload
    nodes = payload["nodes"]
    edges = payload["hyperedges"]
    nodes_by_id = {n["id"]: n for n in nodes}

    ref_node_ids = [n["id"] for n in ref["nodes"]]
    cur_node_ids = [n["id"] for n in nodes]
    node_ids_ok = set(ref_node_ids) == set(cur_node_ids) and len(ref_node_ids) == len(cur_node_ids)
    ref_edge_members = {e["id"]: frozenset(e["nodes"]) for e in ref["hyperedges"]}
    cur_edge_members = {e["id"]: frozenset(e["nodes"]) for e in edges}
    memberships_ok = ref_edge_members == cur_edge_members

    xy_ref = np.array([[float(n["x"]), float(n["y"])] for n in ref["nodes"]], dtype=np.float64)
    xy_cur = np.array(
        [[float(nodes_by_id[nid]["x"]), float(nodes_by_id[nid]["y"])] for nid in ref_node_ids],
        dtype=np.float64,
    ) if node_ids_ok else np.array([[float(n["x"]), float(n["y"])] for n in nodes], dtype=np.float64)

    ref_span = float(max(np.ptp(xy_ref[:, 0]), np.ptp(xy_ref[:, 1]))) if len(xy_ref) else 1.0
    ref_span = ref_span if ref_span > 1e-12 else 1.0

    if len(xy_cur) >= 2:
        dists, _ = cKDTree(xy_cur).query(xy_cur, k=2)
        min_vertex_dist = float(np.min(dists[:, 1]))
    else:
        min_vertex_dist = 0.0

    # Bounds and overlap graph diagnostics (includes independent STRtree polygon validation)
    bounds_diag = diagnose_overlaps_and_bounds(payload)
    valid_faces, invalid_or_self_crossing = extract_valid_polygons(payload)

    levels = [int(e.get("layer", 0)) for e in edges]
    k_layers = len(set(levels)) if edges else 0

    # Pillar length B and Pillar Penetration P(z) via STRtree
    incident: dict[object, list[int]] = defaultdict(list)
    for idx, edge in enumerate(edges):
        for u in set(edge["nodes"]):
            incident[u].append(idx)

    pillar_length_b = 0
    p_inclusive = 0
    p_strict = 0
    face_tree = STRtree([p for _, p, _ in valid_faces]) if valid_faces else None
    for node in nodes:
        vid = node["id"]
        inc = incident.get(vid, [])
        if len(inc) < 2:
            continue
        zs = [levels[i] for i in inc]
        lo, hi = min(zs), max(zs)
        span = hi - lo
        pillar_length_b += span
        if span > 0 and face_tree is not None:
            inc_set = set(inc)
            for pos in face_tree.query(Point(float(node["x"]), float(node["y"])), predicate="within"):
                f_idx = valid_faces[int(pos)][0]
                if f_idx in inc_set:
                    continue
                fz = levels[f_idx]
                if lo <= fz <= hi:
                    p_inclusive += 1
                    if lo < fz < hi:
                        p_strict += 1

    # Non-member False Inclusion (`contains` and `covers`)
    fi_contains = 0
    fi_covers = 0
    if valid_faces and nodes:
        pts_geom = [Point(float(n["x"]), float(n["y"])) for n in nodes]
        pt_tree = STRtree(pts_geom)
        polys_only = [p for _, p, _ in valid_faces]
        for pred_name in ("contains", "covers"):
            pairs = set()
            q = pt_tree.query(polys_only, predicate=pred_name)
            if q.size > 0:
                for p_idx, n_idx in q.T:
                    nid = nodes[int(n_idx)]["id"]
                    if nid not in valid_faces[int(p_idx)][2]:
                        pairs.add((valid_faces[int(p_idx)][0], nid))
            if pred_name == "contains":
                fi_contains = len(pairs)
            else:
                fi_covers = len(pairs)

    # 2D Shape Quality
    prob = PolygonProblem(payload)
    fmetrics = face_metrics(prob, prob.initial, reorder=False)
    regs = [float(f["regularity_ratio"]) for f in fmetrics]
    concave_count = sum(1 for f in fmetrics if float(f["hull_deficit"]) > 1e-6)

    min_angles = []
    acute_lt15_faces = 0
    acute_lt15_corners = 0
    for f_idx in prob.faces:
        pts_face = prob.initial[prob.members[f_idx]]
        angs = all_interior_angles_degrees(pts_face)
        if len(angs):
            m_ang = float(np.min(angs))
            min_angles.append(m_ang)
            n_ac = int(np.count_nonzero(angs < 15.0))
            if n_ac > 0:
                acute_lt15_faces += 1
                acute_lt15_corners += n_ac

    # Separated 4-Dir FP/TP across scales
    proj4 = compute_4dir_fp_tp_multi(
        payload,
        elevation=elevation,
        fixed_z_step_world=fixed_z_step_world,
        fixed_norm_scale=fixed_norm_scale,
        fixed_center=fixed_center,
    )

    # Mental-map metrics vs reference
    if node_ids_ok and len(xy_cur) == len(xy_ref) and len(xy_ref) > 0:
        disp_vec = np.linalg.norm(xy_cur - xy_ref, axis=1) / ref_span
        knn = compute_knn_preservation(xy_ref, xy_cur, ks=(5, 10))
        proc_res = compute_procrustes_residual(xy_ref, xy_cur)
        mm_metrics = {
            "max_disp_norm": round(float(np.max(disp_vec)), 5),
            "mean_disp_norm": round(float(np.mean(disp_vec)), 5),
            "p95_disp_norm": round(float(np.percentile(disp_vec, 95)), 5),
            "knn5_preservation": knn["knn5"],
            "knn10_preservation": knn["knn10"],
            "procrustes_residual": proc_res,
        }
    else:
        mm_metrics = {
            "max_disp_norm": None,
            "mean_disp_norm": None,
            "p95_disp_norm": None,
            "knn5_preservation": None,
            "knn10_preservation": None,
            "procrustes_residual": None,
        }

    same_layer_violations = int(bounds_diag["xy_overlap_diagnosis"]["same_layer_violations"] or 0)
    xy_ov = bounds_diag["xy_overlap_diagnosis"]
    scales = proj4["scales"]

    return {
        "dataset": dataset_name,
        "method_id": method_id,
        "metrics_3d": {
            "K": k_layers,
            "B": pillar_length_b,
            "P_inclusive": p_inclusive,
            "P_strict": p_strict,
            "overlaps_total": int(xy_ov["overlaps_total"]),
            "overlaps_0_shared": int(xy_ov["overlaps_0_shared"]),
            "overlaps_ge1_shared": int(xy_ov["overlaps_ge1_shared"]),
            "proj4_span_mean_fp": proj4["span"]["mean_fp"],
            "proj4_span_max_fp": proj4["span"]["max_fp"],
            "proj4_span_mean_tp": proj4["span"]["mean_tp"],
            "proj4_median_edge_mean_fp": proj4["median_edge"]["mean_fp"],
            "proj4_median_edge_max_fp": proj4["median_edge"]["max_fp"],
            "proj4_median_edge_mean_tp": proj4["median_edge"]["mean_tp"],
            "proj4_core_q5_95_mean_fp": proj4["core_q5_95"]["mean_fp"],
            "proj4_core_q5_95_max_fp": proj4["core_q5_95"]["max_fp"],
            "proj4_core_q5_95_mean_tp": proj4["core_q5_95"]["mean_tp"],
            "proj4_fixed_ref_mean_fp": proj4["fixed_ref"]["mean_fp"] if "fixed_ref" in proj4 else None,
            "proj4_fixed_ref_max_fp": proj4["fixed_ref"]["max_fp"] if "fixed_ref" in proj4 else None,
            "proj4_fixed_ref_mean_tp": proj4["fixed_ref"]["mean_tp"] if "fixed_ref" in proj4 else None,
        },
        "proj4_detail": proj4,
        "bounds_diagnosis": bounds_diag,
        "metrics_2d_shape": {
            "face_count": len(fmetrics),
            "regularity_mean": round(float(np.mean(regs)), 4) if regs else 1.0,
            "regularity_median": round(float(np.median(regs)), 4) if regs else 1.0,
            "regularity_max": round(float(np.max(regs)), 4) if regs else 1.0,
            "concave_faces": concave_count,
            "acute_lt15_faces": acute_lt15_faces,
            "acute_lt15_corners": acute_lt15_corners,
            "min_angle_median_deg": round(float(np.median(min_angles)), 2) if min_angles else 0.0,
            "min_angle_min_deg": round(float(np.min(min_angles)), 2) if min_angles else 0.0,
            "false_inclusion_contains": fi_contains,
            "false_inclusion_covers": fi_covers,
            "min_vertex_distance": round(min_vertex_dist, 6),
            "xy_span": round(float(scales["xy_span"]), 6),
            "core_span_q5_95": round(float(scales["core_span_q5_95"]), 6),
            "median_edge_length": round(float(scales["median_edge_length"]), 6),
        },
        "metrics_mental_map": mm_metrics,
        "verification": {
            "same_layer_overlap_violations": same_layer_violations,
            "invalid_or_self_intersecting_faces": invalid_or_self_crossing,
            "node_ids_preserved": node_ids_ok,
            "memberships_preserved": memberships_ok,
            "all_valid": bool(
                same_layer_violations == 0
                and invalid_or_self_crossing == 0
                and node_ids_ok
                and memberships_ok
            ),
        },
    }
