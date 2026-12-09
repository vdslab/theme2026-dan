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

from collections import defaultdict, deque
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
MIN_AREA_TOLERANCE = 1e-18
MIN_COORD_TOLERANCE = 1e-15
PROJ_AREA_EPS = 1e-12
AZIMUTHS_4DIR = (45, 135, 225, 315)
DEFAULT_SPAN_Z_FACTOR = 0.01
DEFAULT_CORE_Z_FACTOR = 0.01
DEFAULT_MEDIAN_EDGE_Z_FACTOR = 0.10


def compute_xy_span_raw(payload: dict) -> float:
    """Return raw bounding-box max span of `payload['nodes']`, falling back to 1.0."""
    nodes = payload.get("nodes", [])
    if len(nodes) < 2:
        return 1.0
    pts = np.asarray([[float(n["x"]), float(n["y"])] for n in nodes], dtype=np.float64)
    span = float(max(np.ptp(pts[:, 0]), np.ptp(pts[:, 1])))
    return span if span > 0.0 else 1.0


def compute_area_tolerance(payload: dict, span: float | None = None) -> float:
    """Span-normalized area tolerance to avoid missing overlaps at tiny coordinate scales."""
    s = compute_xy_span_raw(payload) if span is None else float(span)
    if not math.isfinite(s) or s <= 0.0:
        s = 1.0
    return max(MIN_AREA_TOLERANCE, min(AREA_TOLERANCE, 1e-12 * s * s))


def compute_coord_tolerance(payload: dict, span: float | None = None) -> float:
    """Span-normalized coordinate coincidence tolerance."""
    s = compute_xy_span_raw(payload) if span is None else float(span)
    if not math.isfinite(s) or s <= 0.0:
        s = 1.0
    return max(MIN_COORD_TOLERANCE, min(1e-9, 1e-12 * s))


def _validate_payload_references(payload: dict) -> tuple[dict, list[dict], list[dict]]:
    """Validate node ID uniqueness, finite coordinates, and hyperedge node references."""
    nodes = list(payload.get("nodes", []))
    edges = list(payload.get("hyperedges", []))
    nodes_by_id: dict = {}
    for node in nodes:
        nid = node["id"]
        if nid in nodes_by_id:
            raise ValueError("Node IDs must be unique")
        x = float(node["x"])
        y = float(node["y"])
        if not (math.isfinite(x) and math.isfinite(y)):
            raise ValueError(f"Node {nid} has non-finite coordinates")
        nodes_by_id[nid] = node

    seen_edge_ids: set = set()
    for idx, edge in enumerate(edges):
        eid = edge.get("id", idx)
        if eid in seen_edge_ids:
            raise ValueError("Hyperedge IDs must be unique")
        seen_edge_ids.add(eid)
        missing = [u for u in edge.get("nodes", []) if u not in nodes_by_id]
        if missing:
            raise ValueError(f"Edge {eid} references missing nodes: {set(missing)}")
    return nodes_by_id, nodes, edges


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


def detect_pinched_or_degenerate_ring(
    nodes_by_id: dict,
    edge: dict,
    *,
    coord_eps: float = 1e-12,
) -> tuple[bool, str | None]:
    """Detect degenerate/pinched face rings (e.g., adjacent or repeated coincident coords)."""
    raw_ids = list(edge["nodes"])
    uniq_ids = list(dict.fromkeys(raw_ids))
    if len(uniq_ids) < 3:
        return False, None
    if len(raw_ids) != len(uniq_ids):
        return True, "duplicate_node_id_in_edge"

    coords = [(float(nodes_by_id[u]["x"]), float(nodes_by_id[u]["y"])) for u in uniq_ids]
    n = len(coords)
    for i in range(n):
        x1, y1 = coords[i]
        x2, y2 = coords[(i + 1) % n]
        if math.hypot(x2 - x1, y2 - y1) <= coord_eps:
            return True, "adjacent_coincident_vertices"

    for i in range(n):
        xi, yi = coords[i]
        for j in range(i + 1, n):
            xj, yj = coords[j]
            if math.hypot(xj - xi, yj - yi) <= coord_eps:
                return True, "coincident_vertices"

    compressed = edge_ring_coords(nodes_by_id, edge)
    if len(compressed) < n:
        return True, "compressed_degenerate_ring"
    return False, None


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
    scale_len = max(float(np.max(len_prev)), float(np.max(len_next)), 0.0)
    len_tol = max(1e-15, min(1e-12, 1e-9 * scale_len)) if scale_len > 0.0 else 1e-15
    if np.min(len_prev) <= len_tol or np.min(len_next) <= len_tol:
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


def inspect_polygon_validity(payload: dict) -> dict:
    """Inspect all >=3-vertex hyperedges for area validity, crossing, and pinched rings."""
    nodes_by_id, _, edges = _validate_payload_references(payload)
    span = compute_xy_span_raw(payload)
    area_tol = compute_area_tolerance(payload, span=span)
    coord_tol = compute_coord_tolerance(payload, span=span)

    valid_faces: list[tuple[int, Polygon, set]] = []
    invalid_or_self_crossing = 0
    pinched_or_degenerate = 0
    pinched_details: list[dict] = []

    for idx, edge in enumerate(edges):
        mset = set(edge["nodes"])
        if len(mset) < 3:
            continue
        is_pinched, pinch_reason = detect_pinched_or_degenerate_ring(
            nodes_by_id,
            edge,
            coord_eps=coord_tol,
        )
        if is_pinched:
            pinched_or_degenerate += 1
            pinched_details.append({
                "edge_index": idx,
                "edge_id": edge.get("id", idx),
                "reason": pinch_reason,
            })

        ring = edge_ring_coords(nodes_by_id, edge)
        if len(ring) < 3:
            invalid_or_self_crossing += 1
            continue

        pts_arr = np.asarray(ring, dtype=np.float64)
        poly = Polygon(ring)
        is_simple = bool(
            (not is_pinched)
            and poly.is_valid
            and not poly.is_empty
            and poly.area > area_tol
            and simple_ring_non_crossing(pts_arr)
        )
        if not is_simple:
            invalid_or_self_crossing += 1
            repaired = poly.buffer(0)
            if repaired is not None and not repaired.is_empty and repaired.area > area_tol:
                valid_faces.append((idx, repaired, mset))
        else:
            valid_faces.append((idx, poly, mset))

    return {
        "valid_faces": valid_faces,
        "invalid_or_self_crossing": invalid_or_self_crossing,
        "pinched_or_degenerate": pinched_or_degenerate,
        "pinched_details": pinched_details,
        "area_tolerance": area_tol,
        "coord_tolerance": coord_tol,
        "xy_span_raw": span,
    }


def extract_valid_polygons(payload: dict) -> tuple[list[tuple[int, Polygon, set]], int]:
    """Build Shapely polygons for all >=3-vertex hyperedges and count self-crossing/invalid ones."""
    info = inspect_polygon_validity(payload)
    return info["valid_faces"], int(info["invalid_or_self_crossing"])


def _find_proper_subset_bipartite_cycle(
    left_adj: list[list[int]],
    right_adj: list[list[int]],
    total_left: int,
    *,
    max_visits: int = 2500,
) -> list[int] | None:
    """Find a bipartite simple cycle of length >= 6 using < total_left left-nodes.

    A cycle of length 4 on two left-nodes and two right-nodes corresponds to a
    3-adjacent 2-bundle (handled separately). A simple cycle of length >= 6 over
    a proper subset of `left_adj` identifies a strangled vertex / hyperedge candidate
    under Oliver et al. (2024/2025).
    """
    n_left = len(left_adj)
    n_right = len(right_adj)
    if total_left < 4 or n_left < 3 or n_right < 3:
        return None

    # 2-core peeling on the bipartite graph
    deg_l = [len(left_adj[i]) for i in range(n_left)]
    deg_r = [len(right_adj[j]) for j in range(n_right)]
    alive_l = [deg_l[i] >= 2 for i in range(n_left)]
    alive_r = [deg_r[j] >= 2 for j in range(n_right)]

    q_l = deque(i for i in range(n_left) if not alive_l[i])
    q_r = deque(j for j in range(n_right) if not alive_r[j])
    while q_l or q_r:
        while q_l:
            li = q_l.popleft()
            for rj in left_adj[li]:
                if alive_r[rj]:
                    deg_r[rj] -= 1
                    if deg_r[rj] < 2:
                        alive_r[rj] = False
                        q_r.append(rj)
        while q_r:
            rj = q_r.popleft()
            for li in right_adj[rj]:
                if alive_l[li]:
                    deg_l[li] -= 1
                    if deg_l[li] < 2:
                        alive_l[li] = False
                        q_l.append(li)

    core_left = [i for i in range(n_left) if alive_l[i]]
    if len(core_left) < 3:
        return None

    core_left_adj = [[rj for rj in left_adj[i] if alive_r[rj]] for i in range(n_left)]
    core_right_adj = [[li for li in right_adj[j] if alive_l[li]] for j in range(n_right)]
    max_cycle_left = total_left - 1
    visits = 0

    for start in core_left:
        used_r = [False] * n_right
        used_l = [False] * n_left
        used_l[start] = True
        path_l = [start]

        def dfs(cur_l: int) -> list[int] | None:
            nonlocal visits
            if visits >= max_visits:
                return None
            for rj in core_left_adj[cur_l]:
                if used_r[rj]:
                    continue
                used_r[rj] = True
                for nxt_l in core_right_adj[rj]:
                    if nxt_l == start:
                        if 3 <= len(path_l) <= max_cycle_left:
                            return list(path_l)
                        continue
                    if nxt_l < start or used_l[nxt_l]:
                        continue
                    if len(path_l) >= max_cycle_left:
                        continue
                    visits += 1
                    if visits >= max_visits:
                        used_r[rj] = False
                        return None
                    used_l[nxt_l] = True
                    path_l.append(nxt_l)
                    found = dfs(nxt_l)
                    if found is not None:
                        return found
                    path_l.pop()
                    used_l[nxt_l] = False
                used_r[rj] = False
            return None

        res = dfs(start)
        if res is not None:
            return res
        if visits >= max_visits:
            break
    return None


def diagnose_oliver_forbidden_structures(
    face_edge_indices: list[int],
    face_member_sets: dict[int, set],
    edges: list[dict],
    topo_ge3_pairs: list[tuple[int, int]],
    bundles_ge3: list[dict],
    *,
    sample_limit: int = 10,
) -> dict:
    """Detect Oliver (2024/2025) forbidden sub-hypergraphs on face hyperedges."""
    # (c) Strangled vertex candidates
    vert_to_faces: dict = defaultdict(list)
    for ei in face_edge_indices:
        for v in face_member_sets[ei]:
            vert_to_faces[v].append(ei)

    strangled_vertices: list[dict] = []
    for v, inc_faces in sorted(vert_to_faces.items(), key=lambda kv: (str(type(kv[0])), str(kv[0]))):
        if len(inc_faces) < 4:
            continue
        face_to_local = {ei: idx for idx, ei in enumerate(inc_faces)}
        right_map: dict = {}
        left_adj: list[list[int]] = [[] for _ in inc_faces]
        right_adj: list[list[int]] = []
        # Count occurrences across incident faces so degree-1 outer vertices are pruned early
        other_counts: dict = defaultdict(int)
        for ei in inc_faces:
            for u in face_member_sets[ei]:
                if u != v:
                    other_counts[u] += 1
        for ei in inc_faces:
            li = face_to_local[ei]
            for u in face_member_sets[ei]:
                if u == v or other_counts[u] < 2:
                    continue
                rj = right_map.get(u)
                if rj is None:
                    rj = len(right_adj)
                    right_map[u] = rj
                    right_adj.append([])
                left_adj[li].append(rj)
                right_adj[rj].append(li)
        cyc = _find_proper_subset_bipartite_cycle(left_adj, right_adj, len(inc_faces))
        if cyc is not None:
            cyc_edges = [inc_faces[li] for li in cyc]
            strangled_vertices.append({
                "vertex_id": v,
                "incident_face_count": len(inc_faces),
                "cycle_face_count": len(cyc_edges),
                "cycle_edge_indices": cyc_edges,
                "cycle_edge_ids": [edges[idx]["id"] for idx in cyc_edges],
            })

    # (d) Strangled hyperedge candidates (primal-dual symmetric)
    strangled_hyperedges: list[dict] = []
    # Precompute face pairs sharing >= 2 vertices using vertex->faces inverted index
    pair_shared_verts: dict[tuple[int, int], list] = defaultdict(list)
    for v, f_list in vert_to_faces.items():
        if len(f_list) < 2:
            continue
        for i in range(len(f_list)):
            fi = f_list[i]
            for j in range(i + 1, len(f_list)):
                fj = f_list[j]
                pair = (fi, fj) if fi < fj else (fj, fi)
                pair_shared_verts[pair].append(v)

    face_neighbor_shared: dict[int, list[tuple[int, list]]] = defaultdict(list)
    for (fi, fj), shared_vs in pair_shared_verts.items():
        if len(shared_vs) >= 2:
            face_neighbor_shared[fi].append((fj, shared_vs))
            face_neighbor_shared[fj].append((fi, shared_vs))

    for ei in face_edge_indices:
        verts = sorted(face_member_sets[ei], key=lambda x: (str(type(x)), str(x)))
        if len(verts) < 4:
            continue
        neighbors = face_neighbor_shared.get(ei, [])
        if len(neighbors) < 3:
            continue
        vert_to_local = {u: idx for idx, u in enumerate(verts)}
        left_adj = [[] for _ in verts]
        right_adj = []
        right_faces: list[int] = []
        for fj, shared_vs in neighbors:
            rj = len(right_adj)
            right_faces.append(fj)
            rlist = []
            for u in shared_vs:
                li = vert_to_local[u]
                left_adj[li].append(rj)
                rlist.append(li)
            right_adj.append(rlist)
        cyc = _find_proper_subset_bipartite_cycle(left_adj, right_adj, len(verts))
        if cyc is not None:
            cyc_verts = [verts[li] for li in cyc]
            strangled_hyperedges.append({
                "edge_index": ei,
                "edge_id": edges[ei]["id"],
                "vertex_count": len(verts),
                "cycle_vertex_count": len(cyc_verts),
                "cycle_vertex_ids": cyc_verts,
            })

    has_3adj_2bundle = len(topo_ge3_pairs) > 0
    has_2adj_3bundle = len(bundles_ge3) > 0
    has_strangled_v = len(strangled_vertices) > 0
    has_strangled_e = len(strangled_hyperedges) > 0
    any_forbidden = has_3adj_2bundle or has_2adj_3bundle or has_strangled_v or has_strangled_e

    lim = max(0, int(sample_limit))
    return {
        "three_adjacent_2_bundle_pair_count": len(topo_ge3_pairs),
        "two_adjacent_3_bundle_count": len(bundles_ge3),
        "strangled_vertex_candidate_count": len(strangled_vertices),
        "strangled_hyperedge_candidate_count": len(strangled_hyperedges),
        "has_forbidden_structure": any_forbidden,
        "convex_polygon_planar_necessary_ok": not any_forbidden,
        "oliver_min_layers_lb": 2 if (face_edge_indices and any_forbidden) else (1 if face_edge_indices else 0),
        "strangled_vertex_samples": strangled_vertices[:lim],
        "strangled_hyperedge_samples": strangled_hyperedges[:lim],
    }


def diagnose_overlaps_and_bounds(
    payload: dict,
    *,
    clique_time_limit_s: float = 1.0,
    top_bundles_limit: int = 10,
) -> dict:
    """Separate XY-dependent overlap bounds, XY-independent >=3-shared clique bounds, and 2-adjacent bundle bounds."""
    _, nodes, edges = _validate_payload_references(payload)
    n_edges = len(edges)
    face_edge_indices: list[int] = []
    face_member_sets: dict[int, set] = {}
    for idx, edge in enumerate(edges):
        mset = set(edge["nodes"])
        if len(mset) >= 3:
            face_edge_indices.append(idx)
            face_member_sets[idx] = mset

    # --- (1) Current / Input XY overlap graph via independent STRtree ---
    poly_info = inspect_polygon_validity(payload)
    valid_faces = poly_info["valid_faces"]
    invalid_faces_count = int(poly_info["invalid_or_self_crossing"])
    pinched_count = int(poly_info["pinched_or_degenerate"])
    area_tol = float(poly_info["area_tolerance"])

    overlaps_all: list[tuple[int, int]] = []
    buckets: dict[str, list[tuple[int, int]]] = {"0": [], "1": [], "2": [], ">=3": []}

    if len(valid_faces) >= 2:
        shapes = np.asarray([p for _, p, _ in valid_faces], dtype=object)
        left, right = STRtree(shapes).query(shapes, predicate="intersects")
        keep = left < right
        left, right = left[keep], right[keep]
        if len(left):
            areas = shapely.area(shapely.intersection(shapes[left], shapes[right]))
            hits = np.flatnonzero(areas > area_tol)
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

    # --- (4) Oliver (2024/2025) forbidden sub-hypergraph diagnostics ---
    oliver_diag = diagnose_oliver_forbidden_structures(
        face_edge_indices,
        face_member_sets,
        edges,
        topo_ge3_pairs,
        bundles_ge3,
        sample_limit=top_bundles_limit,
    )
    combined_topo_lb = max(
        int(topo_ge3_bounds["omega"]),
        int(bundle_lb),
        int(oliver_diag["oliver_min_layers_lb"]),
    )

    return {
        "graph_counts": {
            "node_count": len(nodes),
            "hyperedge_count": n_edges,
            "face_hyperedge_count": len(face_edge_indices),
            "valid_polygon_count": len(valid_faces),
            "invalid_or_self_crossing_count": invalid_faces_count,
            "pinched_or_degenerate_count": pinched_count,
            "empty_input": len(nodes) == 0,
            "area_tolerance_used": area_tol,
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
        "oliver_forbidden_diagnosis": oliver_diag,
        "summary": {
            "xy_omega_all": int(xy_all_bounds["omega"]),
            "xy_dsatur_K_all": int(xy_all_bounds["dsatur_K"]),
            "xy_omega_ge1": int(xy_ge1_bounds["omega"]),
            "xy_dsatur_K_ge1": int(xy_ge1_bounds["dsatur_K"]),
            "topo_omega_ge3": int(topo_ge3_bounds["omega"]),
            "bundle_lower_bound": int(bundle_lb),
            "oliver_min_layers_lb": int(oliver_diag["oliver_min_layers_lb"]),
            "strangled_vertex_count": int(oliver_diag["strangled_vertex_candidate_count"]),
            "strangled_hyperedge_count": int(oliver_diag["strangled_hyperedge_candidate_count"]),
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
    nodes_by_id, nodes, edges = _validate_payload_references(payload)
    ref = ref_payload if ref_payload is not None else payload

    ref_node_ids = [n["id"] for n in ref["nodes"]]
    cur_node_ids = [n["id"] for n in nodes]
    node_ids_ok = set(ref_node_ids) == set(cur_node_ids) and len(ref_node_ids) == len(cur_node_ids)
    ref_edge_members = {e["id"]: frozenset(e["nodes"]) for e in ref["hyperedges"]}
    cur_edge_members = {e["id"]: frozenset(e["nodes"]) for e in edges}
    memberships_ok = ref_edge_members == cur_edge_members

    xy_ref = (
        np.array([[float(n["x"]), float(n["y"])] for n in ref["nodes"]], dtype=np.float64)
        if ref["nodes"]
        else np.zeros((0, 2), dtype=np.float64)
    )
    if nodes and node_ids_ok:
        xy_cur = np.array(
            [[float(nodes_by_id[nid]["x"]), float(nodes_by_id[nid]["y"])] for nid in ref_node_ids],
            dtype=np.float64,
        )
    elif nodes:
        xy_cur = np.array([[float(n["x"]), float(n["y"])] for n in nodes], dtype=np.float64)
    else:
        xy_cur = np.zeros((0, 2), dtype=np.float64)

    ref_span = float(max(np.ptp(xy_ref[:, 0]), np.ptp(xy_ref[:, 1]))) if len(xy_ref) else 1.0
    ref_span = ref_span if ref_span > 1e-12 else 1.0

    if len(xy_cur) >= 2:
        dists, _ = cKDTree(xy_cur).query(xy_cur, k=2)
        min_vertex_dist = float(np.min(dists[:, 1]))
    else:
        min_vertex_dist = 0.0

    # Bounds and overlap graph diagnostics (includes independent STRtree polygon validation)
    bounds_diag = diagnose_overlaps_and_bounds(payload)
    poly_info = inspect_polygon_validity(payload)
    valid_faces = poly_info["valid_faces"]
    invalid_or_self_crossing = int(poly_info["invalid_or_self_crossing"])
    pinched_or_degenerate = int(poly_info["pinched_or_degenerate"])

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
    if nodes:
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
    else:
        fmetrics = []
        regs = []
        concave_count = 0
        min_angles = []
        acute_lt15_faces = 0
        acute_lt15_corners = 0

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
            "pinched_or_degenerate_faces": pinched_or_degenerate,
            "empty_input": len(nodes) == 0,
            "node_ids_preserved": node_ids_ok,
            "memberships_preserved": memberships_ok,
            "all_valid": bool(
                same_layer_violations == 0
                and invalid_or_self_crossing == 0
                and pinched_or_degenerate == 0
                and node_ids_ok
                and memberships_ok
            ),
        },
    }
