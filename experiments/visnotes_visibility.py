#!/usr/bin/env python3
"""Independent geometric-union visibility evaluator and adaptive Z-spacing solver.

Implements Phase 1A of the PacificVis 2027 VisNotes plan:
1. Exact 2.5D orthographic union-occlusion visibility metrics (MVAR, MVAR_worst,
   SOP_50, B_phys, overlap violations) at 35 deg elevation across 4 symmetric
   azimuths {45, 135, 225, 315} with Jacobian normalization sin(35 deg).
2. Stage-2 strongly convex water-filling adaptive Z-spacing solver under fixed
   total height H_total = K - 1 and box bounds [delta_min, delta_max].
"""

from __future__ import annotations

import argparse
from itertools import groupby
import json
import math
from pathlib import Path
import time
from typing import Any, Sequence

import numpy as np
import shapely
from shapely import STRtree
from shapely.affinity import affine_transform
from shapely.geometry import Point, Polygon
from shapely.geometry.base import BaseGeometry
from shapely.ops import unary_union


PROJ_ELEVATION = 35.0
PROJ_AZIMUTHS: tuple[float, ...] = (45.0, 135.0, 225.0, 315.0)
Z_STEP_RATIO = 0.01  # z_step = cos(elevation) / 100.0, matching solve_layers_compact.py
AREA_TOLERANCE = 1e-9
PROJ_AREA_EPS = 1e-12
DEFAULT_SEVERE_THRESHOLD = 0.50

DEFAULT_DELTA_MIN = 0.45
DEFAULT_DELTA_MAX = 2.25
DEFAULT_EPS_C = 1e-3
DEFAULT_CONGESTION_WEIGHTS: tuple[float, float, float] = (0.5, 0.3, 0.2)
DEFAULT_BETA_PIL = 0.25
DEFAULT_BETA_REG = 0.0
DEFAULT_MU = 0.5
DEFAULT_ETA = 0.0


def _clean_polygonal(geom: BaseGeometry | None) -> BaseGeometry | None:
    """Repair invalid geometries and keep only 2D polygonal components."""
    if geom is None or geom.is_empty:
        return None
    if not geom.is_valid:
        geom = geom.buffer(0)
    if geom is None or geom.is_empty:
        return None
    gtype = geom.geom_type
    if gtype in ("Polygon", "MultiPolygon"):
        return geom
    if gtype == "GeometryCollection":
        polys = [
            g for g in geom.geoms
            if g.geom_type in ("Polygon", "MultiPolygon") and not g.is_empty
        ]
        if not polys:
            return None
        merged = unary_union(polys)
        return None if merged is None or merged.is_empty else merged
    return None


def _is_int_like(value: Any) -> bool:
    if isinstance(value, bool):
        return False
    if isinstance(value, (int, np.integer)):
        return True
    if isinstance(value, (float, np.floating)):
        return math.isfinite(float(value)) and float(value).is_integer()
    return False


def extract_layers(data: dict[str, Any], layers: Sequence[int] | np.ndarray | None = None) -> np.ndarray:
    """Return validated non-negative int64 layer assignments for all hyperedges."""
    hyperedges = data.get("hyperedges", ())
    n_edges = len(hyperedges)
    if layers is None:
        raw = [edge.get("layer") for edge in hyperedges]
    else:
        raw = list(layers)
    if len(raw) != n_edges:
        raise ValueError(f"Expected {n_edges} layers, got {len(raw)}.")
    out = np.empty(n_edges, dtype=np.int64)
    for idx, val in enumerate(raw):
        if not _is_int_like(val):
            raise ValueError(f"Layer at index {idx} is not a finite integer: {val!r}.")
        ival = int(val)
        if ival < 0:
            raise ValueError(f"Layer at index {idx} must be non-negative, got {ival}.")
        out[idx] = ival
    return out


def _resolve_layer_heights(
    layers: np.ndarray,
    layer_heights: Sequence[float] | np.ndarray | None,
) -> tuple[np.ndarray, int, str]:
    """Resolve continuous layer heights h_0, ..., h_{K-1} and spacing mode."""
    if len(layers) == 0:
        if layer_heights is None:
            return np.empty(0, dtype=np.float64), 0, "uniform"
        arr = np.asarray(layer_heights, dtype=np.float64)
        if arr.ndim != 1 or not np.all(np.isfinite(arr)):
            raise ValueError("layer_heights must be a 1D sequence of finite floats.")
        return arr, int(len(arr)), "adaptive"

    min_required = int(layers.max()) + 1
    if layer_heights is None:
        heights = np.arange(min_required, dtype=np.float64)
        return heights, min_required, "uniform"

    heights = np.asarray(layer_heights, dtype=np.float64)
    if heights.ndim != 1 or len(heights) < min_required:
        raise ValueError(
            f"layer_heights length {len(heights)} is smaller than required layer count {min_required}."
        )
    if not np.all(np.isfinite(heights)):
        raise ValueError("layer_heights must contain only finite values.")
    return heights, int(len(heights)), "adaptive"


def extract_normalized_faces(data: dict[str, Any]) -> list[tuple[int, BaseGeometry, float]]:
    """Extract normalized Shapely faces matching solve_layers_compact._extract_normalized_faces."""
    nodes = data.get("nodes", ())
    if not nodes:
        return []
    xy = {node["id"]: (float(node["x"]), float(node["y"])) for node in nodes}
    pts = np.asarray(list(xy.values()), dtype=np.float64)
    center = (pts.max(axis=0) + pts.min(axis=0)) / 2.0
    span = float(max(np.ptp(pts, axis=0))) or 1.0
    normalized = {
        nid: ((x - center[0]) / span, (y - center[1]) / span)
        for nid, (x, y) in xy.items()
    }

    faces: list[tuple[int, BaseGeometry, float]] = []
    for idx, edge in enumerate(data.get("hyperedges", ())):
        edge_nodes = edge.get("nodes", ())
        if len(set(edge_nodes)) < 3:
            continue
        ring = [pt for pt, _ in groupby(normalized[nid] for nid in edge_nodes)]
        if ring and ring[-1] == ring[0]:
            ring.pop()
        if len(set(ring)) < 3:
            continue
        poly = _clean_polygonal(Polygon(ring))
        if poly is not None and poly.area > PROJ_AREA_EPS:
            faces.append((idx, poly, float(poly.area)))
    return faces


def _extract_raw_faces(data: dict[str, Any]) -> list[tuple[int, BaseGeometry, float]]:
    """Extract valid polygons in original XY coordinates (area > AREA_TOLERANCE)."""
    nodes = data.get("nodes", ())
    if not nodes:
        return []
    xy = {node["id"]: (float(node["x"]), float(node["y"])) for node in nodes}
    faces: list[tuple[int, BaseGeometry, float]] = []
    for idx, edge in enumerate(data.get("hyperedges", ())):
        edge_nodes = edge.get("nodes", ())
        ring = [pt for pt, _ in groupby(xy[nid] for nid in edge_nodes)]
        if ring and ring[-1] == ring[0]:
            ring.pop()
        if len(ring) < 3 or len(set(ring)) < 3:
            continue
        poly = _clean_polygonal(Polygon(ring))
        if poly is not None and poly.area > AREA_TOLERANCE:
            faces.append((idx, poly, float(poly.area)))
    return faces


def extract_overlaps_independent(data: dict[str, Any]) -> tuple[tuple[int, int], ...]:
    """Independently extract XY polygon overlaps (area > AREA_TOLERANCE) via STRtree."""
    raw_faces = _extract_raw_faces(data)
    if len(raw_faces) < 2:
        return ()
    polys = [poly for _, poly, _ in raw_faces]
    face_eids = [eid for eid, _, _ in raw_faces]
    left, right = STRtree(polys).query(polys, predicate="intersects")
    keep = left < right
    left, right = left[keep], right[keep]
    if not len(left):
        return ()
    shapes = np.asarray(polys, dtype=object)
    areas = shapely.area(shapely.intersection(shapes[left], shapes[right]))
    hits = np.flatnonzero(areas > AREA_TOLERANCE)
    return tuple(sorted((face_eids[int(left[k])], face_eids[int(right[k])]) for k in hits))


def count_overlap_violations(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    *,
    overlaps: Sequence[tuple[int, int]] | None = None,
) -> int:
    """Count same-layer overlap violations (layers[i] == layers[j] for overlapping (i, j))."""
    z = extract_layers(data, layers)
    pairs = extract_overlaps_independent(data) if overlaps is None else overlaps
    return sum(1 for a, b in pairs if int(z[a]) == int(z[b]))


def projection_matrix(
    azimuth: float,
    elevation: float = PROJ_ELEVATION,
    z_step_ratio: float = Z_STEP_RATIO,
) -> tuple[float, float, float, float, float]:
    """Return affine coefficients (a, b, d, e, z_step) matching solve_layers_compact.py L422-426."""
    yaw = math.radians(azimuth)
    pitch = math.radians(elevation)
    z_step = math.cos(pitch) * float(z_step_ratio)
    a = -math.sin(yaw)
    b = math.cos(yaw)
    d = -math.cos(yaw) * math.sin(pitch)
    e = -math.sin(yaw) * math.sin(pitch)
    return a, b, d, e, z_step


def project_polygon(
    poly: BaseGeometry,
    height: float,
    azimuth: float,
    *,
    elevation: float = PROJ_ELEVATION,
    z_step_ratio: float = Z_STEP_RATIO,
) -> BaseGeometry:
    """Apply the normalized orthographic projection Pi_theta(P, h)."""
    a, b, d, e, z_step = projection_matrix(azimuth, elevation, z_step_ratio)
    return affine_transform(poly, [a, b, d, e, 0.0, float(height) * z_step])


def pairwise_coverage_ratio(
    upper_proj: BaseGeometry,
    lower_proj: BaseGeometry,
    lower_norm_area: float,
    *,
    elevation: float = PROJ_ELEVATION,
) -> float:
    """Compute Jacobian-normalized coverage ratio rho_theta(u -> v) in [0, 1].

    Because det(J_theta) = sin(elevation), A_v^{proj} = lower_norm_area * sin(elevation),
    ensuring complete occlusion evaluates to exactly 1.0.
    """
    jacobian = math.sin(math.radians(elevation))
    denom = float(lower_norm_area) * jacobian
    if denom <= 0.0:
        return 0.0
    if upper_proj.is_empty or lower_proj.is_empty:
        return 0.0
    inter_area = float(upper_proj.intersection(lower_proj).area)
    return min(1.0, max(0.0, inter_area / denom))


def _vertex_incident_edges(data: dict[str, Any]) -> list[tuple[Any, tuple[int, ...]]]:
    """Return list of (node_id, incident_edge_indices) in node order."""
    by_node: dict[Any, list[int]] = {node["id"]: [] for node in data.get("nodes", ())}
    for edge_idx, edge in enumerate(data.get("hyperedges", ())):
        for nid in set(edge.get("nodes", ())):
            if nid in by_node:
                by_node[nid].append(edge_idx)
    return [(node["id"], tuple(by_node[node["id"]])) for node in data.get("nodes", ())]


def compute_gap_pillars(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    *,
    num_layers: int | None = None,
) -> np.ndarray:
    """Compute gap-wise passing pillar counts T_k = |{v in V : m_v <= k < M_v}|."""
    z = extract_layers(data, layers)
    if len(z) == 0:
        k_count = 0 if num_layers is None else int(num_layers)
        return np.zeros(max(0, k_count - 1), dtype=np.int64)
    k_count = (int(z.max()) + 1) if num_layers is None else int(num_layers)
    n_gaps = max(0, k_count - 1)
    if n_gaps == 0:
        return np.zeros(0, dtype=np.int64)
    diff = np.zeros(k_count, dtype=np.int64)
    for _, inc in _vertex_incident_edges(data):
        if len(inc) < 2:
            continue
        vals = [int(z[e]) for e in inc]
        low, high = min(vals), max(vals)
        if low < high:
            diff[low] += 1
            if high < k_count:
                diff[high] -= 1
    return np.cumsum(diff[:n_gaps], dtype=np.int64)


def compute_physical_pillar_length(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    layer_heights: Sequence[float] | np.ndarray | None = None,
) -> float:
    """Compute physical pillar length B_phys = sum_{v in V} (h_{M_v} - h_{m_v}) directly."""
    z = extract_layers(data, layers)
    if len(z) == 0:
        return 0.0
    heights, _, _ = _resolve_layer_heights(z, layer_heights)
    total = 0.0
    for _, inc in _vertex_incident_edges(data):
        if len(inc) < 2:
            continue
        low = min(int(z[e]) for e in inc)
        high = max(int(z[e]) for e in inc)
        if low < high:
            total += float(heights[high] - heights[low])
    return total


def compute_penetration_info(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    *,
    num_layers: int | None = None,
    penetration_mode: str = "inclusive",
) -> dict[str, Any]:
    """Independently compute non-member pillar penetrations and per-gap piercing counts."""
    if penetration_mode not in ("inclusive", "strict"):
        raise ValueError(f"Unknown penetration_mode: {penetration_mode!r}")
    z = extract_layers(data, layers)
    k_count = (int(z.max()) + 1 if len(z) else 0) if num_layers is None else int(num_layers)
    n_gaps = max(0, k_count - 1)
    gap_piercings = np.zeros(n_gaps, dtype=np.float64)

    raw_faces = _extract_raw_faces(data)
    if not raw_faces or len(z) == 0:
        return {
            "inclusive": 0,
            "strict": 0,
            "boundary": 0,
            "active": 0,
            "gap_piercings": gap_piercings,
        }

    tree = STRtree([poly for _, poly, _ in raw_faces])
    node_map = {node["id"]: node for node in data.get("nodes", ())}
    strict_count = 0
    boundary_count = 0

    for nid, inc in _vertex_incident_edges(data):
        if len(inc) < 2:
            continue
        inc_set = set(inc)
        low = min(int(z[e]) for e in inc)
        high = max(int(z[e]) for e in inc)
        if low >= high:
            continue
        node = node_map[nid]
        hits = tree.query(Point(float(node["x"]), float(node["y"])), predicate="within")
        for pos in hits:
            face_eid = raw_faces[int(pos)][0]
            if face_eid in inc_set:
                continue
            fz = int(z[face_eid])
            is_strict = low < fz < high
            is_boundary = (fz == low) or (fz == high)
            if is_strict:
                strict_count += 1
            elif is_boundary:
                boundary_count += 1
            active_hit = is_strict if penetration_mode == "strict" else (is_strict or is_boundary)
            if active_hit and n_gaps > 0:
                # Gap k has f on layer k (pillar passes gap k iff low <= k < high).
                if low <= fz < high and fz < n_gaps:
                    gap_piercings[fz] += 1.0
                # Gap k = fz - 1 has f on layer k + 1 (pillar passes gap fz - 1 iff low <= fz - 1 < high).
                if low <= fz - 1 < high and 0 <= fz - 1 < n_gaps:
                    gap_piercings[fz - 1] += 1.0

    inclusive_count = strict_count + boundary_count
    active_count = strict_count if penetration_mode == "strict" else inclusive_count
    return {
        "inclusive": inclusive_count,
        "strict": strict_count,
        "boundary": boundary_count,
        "active": active_count,
        "gap_piercings": gap_piercings,
    }


def compute_gap_occlusion_density(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    *,
    num_layers: int | None = None,
    mu: float = DEFAULT_MU,
    eta: float = DEFAULT_ETA,
    azimuths: Sequence[float] = PROJ_AZIMUTHS,
    elevation: float = PROJ_ELEVATION,
    z_step_ratio: float = Z_STEP_RATIO,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Compute per-gap residual asymmetric canopy occlusion density O_k and normalized O_tilde_k.

    Each ordered upper-over-lower pair (i -> j) with z_i > z_j contributes
    Omega_asym(i -> j) / (z_i - z_j) uniformly across gaps k in [z_j, z_i - 1].
    """
    z = extract_layers(data, layers)
    k_count = (int(z.max()) + 1 if len(z) else 0) if num_layers is None else int(num_layers)
    n_gaps = max(0, k_count - 1)
    if n_gaps == 0 or len(z) == 0:
        empty = np.zeros(n_gaps, dtype=np.float64)
        return empty, empty.copy(), 0.0

    faces = extract_normalized_faces(data)
    if len(faces) < 2:
        zeros = np.zeros(n_gaps, dtype=np.float64)
        return zeros, zeros.copy(), 0.0

    edge_node_sets = [frozenset(edge.get("nodes", ())) for edge in data.get("hyperedges", ())]
    face_eids = [eid for eid, _, _ in faces]
    face_areas = np.array([area for _, _, area in faces], dtype=np.float64)
    face_layers = np.array([int(z[eid]) for eid in face_eids], dtype=np.int64)
    jacobian = math.sin(math.radians(elevation))
    n_az = len(azimuths)
    if n_az == 0:
        raise ValueError("azimuths must be non-empty.")

    # Accumulate 4-azimuth intersection areas for ordered pairs (u_pos, v_pos) with z_u > z_v.
    pair_inter_sum: dict[tuple[int, int], float] = {}
    for az in azimuths:
        a, b, d, e, z_step = projection_matrix(az, elevation, z_step_ratio)
        proj_polys = [
            affine_transform(poly, [a, b, d, e, 0.0, float(face_layers[pos]) * z_step])
            for pos, (_, poly, _) in enumerate(faces)
        ]
        left, right = STRtree(proj_polys).query(proj_polys, predicate="intersects")
        if not len(left):
            continue
        # Keep strictly ordered upper-over-lower hits: face_layers[left] > face_layers[right].
        mask = face_layers[left] > face_layers[right]
        up_idx = left[mask]
        lo_idx = right[mask]
        if not len(up_idx):
            continue
        shapes = np.asarray(proj_polys, dtype=object)
        inter_areas = shapely.area(shapely.intersection(shapes[up_idx], shapes[lo_idx]))
        for u_pos, v_pos, area_val in zip(up_idx.tolist(), lo_idx.tolist(), inter_areas.tolist(), strict=True):
            if area_val > PROJ_AREA_EPS:
                key = (u_pos, v_pos)
                pair_inter_sum[key] = pair_inter_sum.get(key, 0.0) + area_val

    diff = np.zeros(k_count, dtype=np.float64)
    omega_total = 0.0
    for (u_pos, v_pos), area_sum in pair_inter_sum.items():
        bar_i = area_sum / float(n_az)
        denom = face_areas[v_pos] * jacobian
        if denom <= 0.0:
            continue
        rho = min(1.0, max(0.0, bar_i / denom))
        psi = rho + float(eta) * (rho * rho)
        u_eid = face_eids[u_pos]
        v_eid = face_eids[v_pos]
        shared = len(edge_node_sets[u_eid] & edge_node_sets[v_eid])
        if shared == 0:
            coeff = 1.0
        else:
            kappa = max(0.0, 1.0 - (face_areas[v_pos] / face_areas[u_pos]))
            coeff = float(mu) * kappa
        contrib = coeff * psi
        if contrib <= 0.0:
            continue
        omega_total += contrib
        zu = int(face_layers[u_pos])
        zv = int(face_layers[v_pos])
        span = zu - zv
        per_gap = contrib / float(span)
        diff[zv] += per_gap
        if zu < k_count:
            diff[zu] -= per_gap

    raw_occ = np.maximum(0.0, np.cumsum(diff[:n_gaps], dtype=np.float64))
    mean_occ = float(raw_occ.mean()) if n_gaps > 0 else 0.0
    norm_occ = (raw_occ / mean_occ) if mean_occ > 0.0 else np.zeros(n_gaps, dtype=np.float64)
    return raw_occ, norm_occ, float(omega_total)


def compute_gap_congestion(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    *,
    num_layers: int | None = None,
    eps_c: float = DEFAULT_EPS_C,
    w_occ: float = DEFAULT_CONGESTION_WEIGHTS[0],
    w_pierce: float = DEFAULT_CONGESTION_WEIGHTS[1],
    w_dens: float = DEFAULT_CONGESTION_WEIGHTS[2],
    mu: float = DEFAULT_MU,
    eta: float = DEFAULT_ETA,
    density_mode: str = "area",
    penetration_mode: str = "inclusive",
    azimuths: Sequence[float] = PROJ_AZIMUTHS,
    elevation: float = PROJ_ELEVATION,
    z_step_ratio: float = Z_STEP_RATIO,
) -> dict[str, Any]:
    """Compute per-gap congestion C_k, passing pillars T_k, and component densities."""
    if density_mode not in ("area", "count"):
        raise ValueError(f"Unknown density_mode: {density_mode!r}")
    if eps_c <= 0.0 or not math.isfinite(eps_c):
        raise ValueError("eps_c must be finite and strictly positive.")
    if any(w < 0.0 or not math.isfinite(w) for w in (w_occ, w_pierce, w_dens)):
        raise ValueError("Congestion weights must be finite and non-negative.")

    z = extract_layers(data, layers)
    k_count = (int(z.max()) + 1 if len(z) else 0) if num_layers is None else int(num_layers)
    n_gaps = max(0, k_count - 1)

    pillars = compute_gap_pillars(data, z, num_layers=k_count)
    if n_gaps == 0:
        empty_f = np.zeros(0, dtype=np.float64)
        return {
            "num_layers": k_count,
            "pillars": pillars,
            "congestion": empty_f,
            "occlusion_raw": empty_f,
            "occlusion_density": empty_f,
            "omega_asym_total": 0.0,
            "piercing_raw": empty_f,
            "piercing_density": empty_f,
            "layer_density_raw": empty_f,
            "layer_density": empty_f,
            "penetration_counts": {"inclusive": 0, "strict": 0, "boundary": 0, "active": 0},
        }

    raw_occ, norm_occ, omega_total = compute_gap_occlusion_density(
        data,
        z,
        num_layers=k_count,
        mu=mu,
        eta=eta,
        azimuths=azimuths,
        elevation=elevation,
        z_step_ratio=z_step_ratio,
    )

    pen_info = compute_penetration_info(
        data, z, num_layers=k_count, penetration_mode=penetration_mode,
    )
    raw_pierce = pen_info["gap_piercings"]
    mean_pierce = float(raw_pierce.mean())
    norm_pierce = (raw_pierce / mean_pierce) if mean_pierce > 0.0 else np.zeros(n_gaps, dtype=np.float64)

    layer_load = np.zeros(k_count, dtype=np.float64)
    if density_mode == "area":
        for eid, _, area in extract_normalized_faces(data):
            layer_load[int(z[eid])] += area
    else:
        for lv in z.tolist():
            layer_load[lv] += 1.0
    raw_dens = np.sqrt(np.maximum(0.0, layer_load[:-1] * layer_load[1:]))
    mean_dens = float(raw_dens.mean())
    norm_dens = (raw_dens / mean_dens) if mean_dens > 0.0 else np.zeros(n_gaps, dtype=np.float64)

    congestion = (
        float(eps_c)
        + float(w_occ) * norm_occ
        + float(w_pierce) * norm_pierce
        + float(w_dens) * norm_dens
    )
    return {
        "num_layers": k_count,
        "pillars": pillars,
        "congestion": congestion,
        "occlusion_raw": raw_occ,
        "occlusion_density": norm_occ,
        "omega_asym_total": omega_total,
        "piercing_raw": raw_pierce,
        "piercing_density": norm_pierce,
        "layer_density_raw": raw_dens,
        "layer_density": norm_dens,
        "penetration_counts": {
            "inclusive": pen_info["inclusive"],
            "strict": pen_info["strict"],
            "boundary": pen_info["boundary"],
            "active": pen_info["active"],
        },
    }


def evaluate_visibility(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    layer_heights: Sequence[float] | np.ndarray | None = None,
    *,
    azimuths: Sequence[float] = PROJ_AZIMUTHS,
    elevation: float = PROJ_ELEVATION,
    z_step_ratio: float = Z_STEP_RATIO,
    severe_threshold: float = DEFAULT_SEVERE_THRESHOLD,
    overlaps: Sequence[tuple[int, int]] | None = None,
    penetration_mode: str = "inclusive",
    include_per_face: bool = False,
) -> dict[str, Any]:
    """Evaluate exact 2.5D union-occlusion visibility and structural metrics.

    For each valid face P_j and each azimuth theta, constructs the exact Shapely
    unary_union U_{theta, j} of all projected upper-layer faces (z_i > z_j) at
    their continuous heights h_{z_i}, and computes:
        v_theta(j) = 1 - area(Pi_theta(P_j, h_{z_j}) cap U_{theta, j}) / (A_j^{norm} * sin(elevation)).
    """
    if not azimuths:
        raise ValueError("azimuths must be non-empty.")
    if not (0.0 < elevation < 90.0):
        raise ValueError("elevation must lie strictly in (0, 90) degrees.")
    if not (0.0 <= severe_threshold <= 1.0):
        raise ValueError("severe_threshold must lie in [0, 1].")

    z = extract_layers(data, layers)
    heights, k_count, spacing_mode = _resolve_layer_heights(z, layer_heights)
    used_layers = int(len(np.unique(z))) if len(z) else 0
    total_height = float(heights[-1] - heights[0]) if len(heights) >= 2 else 0.0
    height_order_violations = int(np.count_nonzero(np.diff(heights) <= 0.0)) if len(heights) >= 2 else 0

    overlap_violations = count_overlap_violations(data, z, overlaps=overlaps)
    b_phys = compute_physical_pillar_length(data, z, heights if len(heights) else None)
    b_uniform = compute_physical_pillar_length(data, z, None)
    pen_info = compute_penetration_info(
        data, z, num_layers=k_count, penetration_mode=penetration_mode,
    )

    faces = extract_normalized_faces(data)
    n_faces = len(faces)
    n_az = len(azimuths)
    if n_faces == 0:
        result: dict[str, Any] = {
            "mvar": 1.0,
            "mvar_worst": 1.0,
            "mvar_by_azimuth": {float(az): 1.0 for az in azimuths},
            "mvar_area_weighted": 1.0,
            "mvar_area_weighted_worst": 1.0,
            "sop50": 0,
            "sop50_ratio": 0.0,
            "sop50_worst": 0,
            "sop50_worst_azimuth": 0,
            "sop50_by_azimuth": {float(az): 0 for az in azimuths},
            "b_phys": b_phys,
            "b_uniform": b_uniform,
            "total_height": total_height,
            "num_layers": k_count,
            "used_layer_count": used_layers,
            "overlap_violation_count": overlap_violations,
            "height_order_violation_count": height_order_violations,
            "penetration_count": pen_info["inclusive"],
            "strict_penetration_count": pen_info["strict"],
            "boundary_penetration_count": pen_info["boundary"],
            "valid_face_count": 0,
            "total_edge_count": int(len(z)),
            "elevation_degrees": float(elevation),
            "azimuths_degrees": [float(az) for az in azimuths],
            "severe_threshold": float(severe_threshold),
            "spacing_mode": spacing_mode,
        }
        if include_per_face:
            result["per_face_edge_indices"] = []
            result["per_face_visibility_mean"] = []
            result["per_face_visibility_min"] = []
            result["per_face_visibility_by_azimuth"] = {float(az): [] for az in azimuths}
        return result

    face_eids = [eid for eid, _, _ in faces]
    face_norm_areas = np.array([area for _, _, area in faces], dtype=np.float64)
    face_layers = np.array([int(z[eid]) for eid in face_eids], dtype=np.int64)
    face_heights = np.array([float(heights[int(z[eid])]) for eid in face_eids], dtype=np.float64)

    jacobian = math.sin(math.radians(elevation))
    face_proj_areas = face_norm_areas * jacobian
    total_proj_area = float(face_proj_areas.sum())

    vis_matrix = np.ones((n_az, n_faces), dtype=np.float64)
    mvar_by_az: dict[float, float] = {}
    mvar_aw_by_az: dict[float, float] = {}
    sop50_by_az: dict[float, int] = {}

    for az_idx, az in enumerate(azimuths):
        a, b, d, e, z_step = projection_matrix(az, elevation, z_step_ratio)
        proj_polys = [
            affine_transform(poly, [a, b, d, e, 0.0, float(face_heights[pos]) * z_step])
            for pos, (_, poly, _) in enumerate(faces)
        ]

        if n_faces >= 2:
            left, right = STRtree(proj_polys).query(proj_polys, predicate="intersects")
            if len(left):
                # left = upper polygon, right = lower polygon (z_left > z_right).
                mask = face_layers[left] > face_layers[right]
                up_hits = left[mask]
                lo_hits = right[mask]
                occluders: dict[int, list[BaseGeometry]] = {}
                for u_pos, v_pos in zip(up_hits.tolist(), lo_hits.tolist(), strict=True):
                    occluders.setdefault(v_pos, []).append(proj_polys[u_pos])

                for v_pos, upper_list in occluders.items():
                    denom = float(face_proj_areas[v_pos])
                    if denom <= 0.0:
                        continue
                    upper_union = upper_list[0] if len(upper_list) == 1 else unary_union(upper_list)
                    if not upper_union.is_valid:
                        upper_union = upper_union.buffer(0)
                    if upper_union is None or upper_union.is_empty:
                        continue
                    inter = proj_polys[v_pos].intersection(upper_union)
                    occluded_area = float(inter.area) if inter is not None and not inter.is_empty else 0.0
                    cov = min(1.0, max(0.0, occluded_area / denom))
                    vis_matrix[az_idx, v_pos] = 1.0 - cov

        az_vis = vis_matrix[az_idx]
        az_key = float(az)
        mvar_by_az[az_key] = float(az_vis.mean())
        mvar_aw_by_az[az_key] = (
            float(np.dot(face_proj_areas, az_vis) / total_proj_area)
            if total_proj_area > 0.0
            else 1.0
        )
        sop50_by_az[az_key] = int(np.count_nonzero(az_vis < severe_threshold))

    mean_vis_per_face = vis_matrix.mean(axis=0)
    min_vis_per_face = vis_matrix.min(axis=0)
    sop50_mean = int(np.count_nonzero(mean_vis_per_face < severe_threshold))
    sop50_worst_face = int(np.count_nonzero(min_vis_per_face < severe_threshold))
    sop50_worst_az = max(sop50_by_az.values())

    result = {
        "mvar": float(vis_matrix.mean()),
        "mvar_worst": float(min(mvar_by_az.values())),
        "mvar_by_azimuth": mvar_by_az,
        "mvar_area_weighted": float(np.mean(list(mvar_aw_by_az.values()))),
        "mvar_area_weighted_worst": float(min(mvar_aw_by_az.values())),
        "sop50": sop50_mean,
        "sop50_ratio": float(sop50_mean / n_faces),
        "sop50_worst": sop50_worst_face,
        "sop50_worst_azimuth": int(sop50_worst_az),
        "sop50_by_azimuth": sop50_by_az,
        "b_phys": float(b_phys),
        "b_uniform": float(b_uniform),
        "total_height": float(total_height),
        "num_layers": int(k_count),
        "used_layer_count": int(used_layers),
        "overlap_violation_count": int(overlap_violations),
        "height_order_violation_count": int(height_order_violations),
        "penetration_count": int(pen_info["inclusive"]),
        "strict_penetration_count": int(pen_info["strict"]),
        "boundary_penetration_count": int(pen_info["boundary"]),
        "valid_face_count": int(n_faces),
        "total_edge_count": int(len(z)),
        "elevation_degrees": float(elevation),
        "azimuths_degrees": [float(az) for az in azimuths],
        "severe_threshold": float(severe_threshold),
        "spacing_mode": spacing_mode,
    }
    if include_per_face:
        result["per_face_edge_indices"] = list(face_eids)
        result["per_face_visibility_mean"] = mean_vis_per_face.tolist()
        result["per_face_visibility_min"] = min_vis_per_face.tolist()
        result["per_face_visibility_by_azimuth"] = {
            float(az): vis_matrix[i].tolist() for i, az in enumerate(azimuths)
        }
    return result


def water_filling_objective(
    delta_h: Sequence[float] | np.ndarray,
    congestion: Sequence[float] | np.ndarray,
    normalized_pillars: Sequence[float] | np.ndarray,
    *,
    beta_pil: float = DEFAULT_BETA_PIL,
    beta_reg: float = DEFAULT_BETA_REG,
) -> float:
    """Evaluate Phi(delta_h) = sum_k [C_k/delta_h_k + beta_pil*T_tilde_k*delta_h_k + 0.5*beta_reg*(delta_h_k-1)^2]."""
    dh = np.asarray(delta_h, dtype=np.float64)
    c = np.asarray(congestion, dtype=np.float64)
    t = np.asarray(normalized_pillars, dtype=np.float64)
    if len(dh) == 0:
        return 0.0
    return float(np.sum(c / dh + float(beta_pil) * t * dh + 0.5 * float(beta_reg) * (dh - 1.0) ** 2))


def compute_kkt_residual(
    delta_h: Sequence[float] | np.ndarray,
    nu: float,
    congestion: Sequence[float] | np.ndarray,
    normalized_pillars: Sequence[float] | np.ndarray,
    *,
    total_height: float,
    delta_min: float = DEFAULT_DELTA_MIN,
    delta_max: float = DEFAULT_DELTA_MAX,
    beta_pil: float = DEFAULT_BETA_PIL,
    beta_reg: float = DEFAULT_BETA_REG,
) -> dict[str, float]:
    """Compute exact KKT optimality residuals for the box-constrained water-filling problem."""
    dh = np.asarray(delta_h, dtype=np.float64)
    c = np.asarray(congestion, dtype=np.float64)
    t = np.asarray(normalized_pillars, dtype=np.float64)
    m = len(dh)
    if m == 0:
        return {
            "equality_residual": abs(float(total_height)),
            "box_residual": 0.0,
            "stationarity_residual": 0.0,
            "projected_gradient_norm": 0.0,
            "max_residual": abs(float(total_height)),
        }

    eq_res = abs(float(dh.sum()) - float(total_height))
    box_res = float(max(0.0, np.max(delta_min - dh), np.max(dh - delta_max)))
    if m == 1 or math.isclose(delta_min, delta_max, rel_tol=0.0, abs_tol=1e-15):
        return {
            "equality_residual": eq_res,
            "box_residual": box_res,
            "stationarity_residual": 0.0,
            "projected_gradient_norm": 0.0,
            "max_residual": max(eq_res, box_res),
        }

    grad = -c / (dh * dh) + float(beta_pil) * t + float(beta_reg) * (dh - 1.0) + float(nu)
    # Necessary and sufficient KKT condition on [delta_min, delta_max]: x == clip(x - grad, lo, hi).
    proj_grad = dh - np.clip(dh - grad, delta_min, delta_max)
    proj_grad_norm = float(np.max(np.abs(proj_grad)))

    bound_tol = 1e-11
    stat_res = 0.0
    for x_val, g_val in zip(dh.tolist(), grad.tolist(), strict=True):
        if x_val <= delta_min + bound_tol:
            stat_res = max(stat_res, max(0.0, -g_val))
        elif x_val >= delta_max - bound_tol:
            stat_res = max(stat_res, max(0.0, g_val))
        else:
            stat_res = max(stat_res, abs(g_val))

    return {
        "equality_residual": float(eq_res),
        "box_residual": float(box_res),
        "stationarity_residual": float(stat_res),
        "projected_gradient_norm": float(proj_grad_norm),
        "max_residual": float(max(eq_res, box_res, stat_res, proj_grad_norm)),
    }


def _solve_gap_given_nu(
    c_k: float,
    a_k: float,
    beta_reg: float,
    delta_min: float,
    delta_max: float,
    newton_iters: int,
    tol: float,
) -> float:
    """Solve -c_k / x^2 + a_k + beta_reg * (x - 1) = 0 projected onto [delta_min, delta_max]."""
    g_lo = -c_k / (delta_min * delta_min) + a_k + beta_reg * (delta_min - 1.0)
    if g_lo >= 0.0:
        return delta_min
    g_hi = -c_k / (delta_max * delta_max) + a_k + beta_reg * (delta_max - 1.0)
    if g_hi <= 0.0:
        return delta_max

    if beta_reg == 0.0:
        # Strictly inside (delta_min, delta_max) guarantees a_k > c_k / delta_max^2 > 0.
        x = math.sqrt(c_k / a_k)
        return min(delta_max, max(delta_min, x))

    lo, hi = delta_min, delta_max
    if a_k > 0.0:
        x = min(hi, max(lo, math.sqrt(c_k / a_k)))
    else:
        x = 0.5 * (lo + hi)
    if x <= lo or x >= hi:
        x = 0.5 * (lo + hi)

    inner_tol = min(tol * 1e-2, 1e-14)
    for _ in range(newton_iters):
        inv_x2 = 1.0 / (x * x)
        g = -c_k * inv_x2 + a_k + beta_reg * (x - 1.0)
        scale = max(1.0, c_k * inv_x2 + beta_reg * x + abs(a_k))
        if abs(g) <= inner_tol * scale:
            break
        if g < 0.0:
            lo = x
        else:
            hi = x
        dg = 2.0 * c_k * inv_x2 / x + beta_reg
        cand = x - g / dg
        if lo < cand < hi:
            x = cand
        else:
            x = 0.5 * (lo + hi)
        if hi - lo <= inner_tol * max(1.0, x):
            break
    return min(delta_max, max(delta_min, x))


def solve_water_filling(
    congestion: Sequence[float] | np.ndarray,
    pillars: Sequence[float] | np.ndarray,
    *,
    delta_min: float = DEFAULT_DELTA_MIN,
    delta_max: float = DEFAULT_DELTA_MAX,
    beta_pil: float = DEFAULT_BETA_PIL,
    beta_reg: float = DEFAULT_BETA_REG,
    total_height: float | None = None,
    bisect_steps: int = 80,
    newton_iters: int = 30,
    tol: float = 1e-12,
) -> dict[str, Any]:
    """Solve the strongly convex fixed-height water-filling problem to global optimality.

    Minimizes:
        Phi(delta_h) = sum_{k=0}^{m-1} (C_k / delta_h_k + beta_pil * T_tilde_k * delta_h_k
                                        + 0.5 * beta_reg * (delta_h_k - 1)^2)
    subject to sum_k delta_h_k = H_total (default m = K - 1) and delta_min <= delta_h_k <= delta_max.
    """
    started_at = time.perf_counter()
    c = np.asarray(congestion, dtype=np.float64)
    p = np.asarray(pillars, dtype=np.float64)
    if c.ndim != 1 or p.ndim != 1 or len(c) != len(p):
        raise ValueError("congestion and pillars must be 1D sequences of equal length.")
    if not (math.isfinite(delta_min) and math.isfinite(delta_max) and 0.0 < delta_min <= delta_max):
        raise ValueError("Require 0 < delta_min <= delta_max.")
    if not (math.isfinite(beta_pil) and beta_pil >= 0.0):
        raise ValueError("beta_pil must be finite and non-negative.")
    if not (math.isfinite(beta_reg) and beta_reg >= 0.0):
        raise ValueError("beta_reg must be finite and non-negative.")
    if bisect_steps < 1 or newton_iters < 1:
        raise ValueError("bisect_steps and newton_iters must be positive integers.")

    m = len(c)
    h_total = float(m) if total_height is None else float(total_height)
    if not math.isfinite(h_total) or h_total < 0.0:
        raise ValueError("total_height must be finite and non-negative.")

    if m == 0:
        if h_total > tol:
            raise ValueError("Zero gaps cannot achieve positive total_height.")
        kkt = compute_kkt_residual([], 0.0, [], [], total_height=0.0, delta_min=delta_min, delta_max=delta_max)
        return {
            "num_layers": 1,
            "delta_h": [],
            "layer_heights": [0.0],
            "congestion": [],
            "pillars": [],
            "normalized_pillars": [],
            "total_height": 0.0,
            "delta_min": float(delta_min),
            "delta_max": float(delta_max),
            "beta_pil": float(beta_pil),
            "beta_reg": float(beta_reg),
            "nu": 0.0,
            "objective": 0.0,
            "kkt_residual": kkt,
            "trivial": True,
            "solve_seconds": time.perf_counter() - started_at,
        }

    if np.any(~np.isfinite(c)) or np.any(c <= 0.0):
        raise ValueError("All congestion entries C_k must be finite and strictly positive.")
    if np.any(~np.isfinite(p)) or np.any(p < 0.0):
        raise ValueError("All pillar entries T_k must be finite and non-negative.")

    min_sum = m * float(delta_min)
    max_sum = m * float(delta_max)
    if h_total < min_sum - 1e-12 or h_total > max_sum + 1e-12:
        raise ValueError(
            f"Infeasible box/height constraint: total_height={h_total} not in [{min_sum}, {max_sum}]."
        )

    mean_t = float(p.mean())
    t_norm = p / max(1.0, mean_t)

    # Boundary case K = 2 (m = 1): zero degrees of freedom.
    if m == 1:
        dh = np.array([h_total], dtype=np.float64)
        nu = float(c[0] / (h_total * h_total) - float(beta_pil) * t_norm[0] - float(beta_reg) * (h_total - 1.0))
        obj = water_filling_objective(dh, c, t_norm, beta_pil=beta_pil, beta_reg=beta_reg)
        kkt = compute_kkt_residual(
            dh, nu, c, t_norm,
            total_height=h_total, delta_min=delta_min, delta_max=delta_max,
            beta_pil=beta_pil, beta_reg=beta_reg,
        )
        return {
            "num_layers": 2,
            "delta_h": [float(h_total)],
            "layer_heights": [0.0, float(h_total)],
            "congestion": c.tolist(),
            "pillars": p.tolist(),
            "normalized_pillars": t_norm.tolist(),
            "total_height": float(h_total),
            "delta_min": float(delta_min),
            "delta_max": float(delta_max),
            "beta_pil": float(beta_pil),
            "beta_reg": float(beta_reg),
            "nu": nu,
            "objective": obj,
            "kkt_residual": kkt,
            "trivial": True,
            "solve_seconds": time.perf_counter() - started_at,
        }

    # Exact analytical bracket [nu_lo, nu_hi] such that S(nu_lo) = m*delta_max and S(nu_hi) = m*delta_min.
    c_list = c.tolist()
    bt_list = (float(beta_pil) * t_norm).tolist()
    inv_dmax2 = 1.0 / (delta_max * delta_max)
    inv_dmin2 = 1.0 / (delta_min * delta_min)
    nu_lo = min(c_k * inv_dmax2 - bt_k - beta_reg * (delta_max - 1.0) for c_k, bt_k in zip(c_list, bt_list)) - 1.0
    nu_hi = max(c_k * inv_dmin2 - bt_k - beta_reg * (delta_min - 1.0) for c_k, bt_k in zip(c_list, bt_list)) + 1.0

    def eval_delta(nu_val: float) -> list[float]:
        return [
            _solve_gap_given_nu(c_k, bt_k + nu_val, float(beta_reg), delta_min, delta_max, newton_iters, tol)
            for c_k, bt_k in zip(c_list, bt_list)
        ]

    # S(nu) is continuous and monotonically non-increasing in nu.
    eq_tol = min(tol * 1e-2, 1e-14)
    nu_mid = 0.5 * (nu_lo + nu_hi)
    dh_list: list[float] = []
    for _ in range(bisect_steps):
        nu_mid = 0.5 * (nu_lo + nu_hi)
        dh_list = eval_delta(nu_mid)
        s_val = math.fsum(dh_list)
        if abs(s_val - h_total) <= eq_tol or (nu_hi - nu_lo) <= 1e-15 * max(1.0, abs(nu_mid)):
            break
        if s_val > h_total:
            nu_lo = nu_mid
        else:
            nu_hi = nu_mid

    dh = np.asarray(dh_list, dtype=np.float64)
    heights = np.empty(m + 1, dtype=np.float64)
    heights[0] = 0.0
    np.cumsum(dh, out=heights[1:])

    obj = water_filling_objective(dh, c, t_norm, beta_pil=beta_pil, beta_reg=beta_reg)
    kkt = compute_kkt_residual(
        dh, nu_mid, c, t_norm,
        total_height=h_total, delta_min=delta_min, delta_max=delta_max,
        beta_pil=beta_pil, beta_reg=beta_reg,
    )
    return {
        "num_layers": m + 1,
        "delta_h": dh.tolist(),
        "layer_heights": heights.tolist(),
        "congestion": c.tolist(),
        "pillars": p.tolist(),
        "normalized_pillars": t_norm.tolist(),
        "total_height": float(h_total),
        "delta_min": float(delta_min),
        "delta_max": float(delta_max),
        "beta_pil": float(beta_pil),
        "beta_reg": float(beta_reg),
        "nu": float(nu_mid),
        "objective": float(obj),
        "kkt_residual": kkt,
        "trivial": False,
        "solve_seconds": time.perf_counter() - started_at,
    }


def solve_adaptive_z_spacing(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    *,
    delta_min: float = DEFAULT_DELTA_MIN,
    delta_max: float = DEFAULT_DELTA_MAX,
    beta_pil: float = DEFAULT_BETA_PIL,
    beta_reg: float = DEFAULT_BETA_REG,
    eps_c: float = DEFAULT_EPS_C,
    w_occ: float = DEFAULT_CONGESTION_WEIGHTS[0],
    w_pierce: float = DEFAULT_CONGESTION_WEIGHTS[1],
    w_dens: float = DEFAULT_CONGESTION_WEIGHTS[2],
    mu: float = DEFAULT_MU,
    eta: float = DEFAULT_ETA,
    density_mode: str = "area",
    penetration_mode: str = "inclusive",
    azimuths: Sequence[float] = PROJ_AZIMUTHS,
    elevation: float = PROJ_ELEVATION,
    z_step_ratio: float = Z_STEP_RATIO,
    bisect_steps: int = 80,
    newton_iters: int = 30,
    tol: float = 1e-12,
) -> dict[str, Any]:
    """Compute congestion C_k, passing pillars T_k, and solve Stage-2 adaptive Z-spacing."""
    started_at = time.perf_counter()
    z = extract_layers(data, layers)
    if len(z) == 0:
        return {
            "num_layers": 0,
            "used_layer_count": 0,
            "delta_h": [],
            "layer_heights": [],
            "congestion": [],
            "pillars": [],
            "normalized_pillars": [],
            "occlusion_density": [],
            "piercing_density": [],
            "layer_density": [],
            "omega_asym_total": 0.0,
            "total_height": 0.0,
            "delta_min": float(delta_min),
            "delta_max": float(delta_max),
            "beta_pil": float(beta_pil),
            "beta_reg": float(beta_reg),
            "nu": 0.0,
            "objective": 0.0,
            "kkt_residual": compute_kkt_residual([], 0.0, [], [], total_height=0.0),
            "b_uniform": 0.0,
            "b_phys": 0.0,
            "trivial": True,
            "solve_seconds": time.perf_counter() - started_at,
            "total_seconds": time.perf_counter() - started_at,
        }

    k_count = int(z.max()) + 1
    used_layers = int(len(np.unique(z)))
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
        z_step_ratio=z_step_ratio,
    )

    wf = solve_water_filling(
        gap_stats["congestion"],
        gap_stats["pillars"],
        delta_min=delta_min,
        delta_max=delta_max,
        beta_pil=beta_pil,
        beta_reg=beta_reg,
        total_height=float(max(0, k_count - 1)),
        bisect_steps=bisect_steps,
        newton_iters=newton_iters,
        tol=tol,
    )

    layer_heights = wf["layer_heights"]
    b_uniform = compute_physical_pillar_length(data, z, None)
    b_phys = compute_physical_pillar_length(data, z, layer_heights)

    wf["num_layers"] = k_count
    wf["used_layer_count"] = used_layers
    wf["pillars"] = [int(v) for v in gap_stats["pillars"].tolist()]
    wf["occlusion_density"] = gap_stats["occlusion_density"].tolist()
    wf["piercing_density"] = gap_stats["piercing_density"].tolist()
    wf["layer_density"] = gap_stats["layer_density"].tolist()
    wf["omega_asym_total"] = float(gap_stats["omega_asym_total"])
    wf["b_uniform"] = float(b_uniform)
    wf["b_phys"] = float(b_phys)
    wf["total_seconds"] = time.perf_counter() - started_at
    return wf


def build_z_spacing_payload(
    spacing_result: dict[str, Any],
    *,
    mode: str | None = None,
) -> dict[str, Any]:
    """Build backward-compatible JSON fields ('layer_heights' and 'z_spacing') per plan §4.4."""
    resolved_mode = mode if mode is not None else "adaptive"
    return {
        "layer_heights": [float(h) for h in spacing_result["layer_heights"]],
        "z_spacing": {
            "mode": resolved_mode,
            "delta_h": [float(d) for d in spacing_result["delta_h"]],
            "congestion": [float(c) for c in spacing_result["congestion"]],
            "pillars": [int(round(t)) for t in spacing_result["pillars"]],
            "normalized_pillars": [float(t) for t in spacing_result.get("normalized_pillars", ())],
            "occlusion_density": [float(v) for v in spacing_result.get("occlusion_density", ())],
            "piercing_density": [float(v) for v in spacing_result.get("piercing_density", ())],
            "layer_density": [float(v) for v in spacing_result.get("layer_density", ())],
            "total_height": float(spacing_result["total_height"]),
            "delta_min": float(spacing_result["delta_min"]),
            "delta_max": float(spacing_result["delta_max"]),
            "beta_pil": float(spacing_result["beta_pil"]),
            "beta_reg": float(spacing_result["beta_reg"]),
            "nu": float(spacing_result["nu"]),
            "objective": float(spacing_result["objective"]),
            "kkt_residual": dict(spacing_result["kkt_residual"]),
            "b_uniform": float(spacing_result.get("b_uniform", 0.0)),
            "b_phys": float(spacing_result.get("b_phys", 0.0)),
            "trivial": bool(spacing_result.get("trivial", False)),
            "solve_seconds": float(spacing_result.get("solve_seconds", 0.0)),
        },
    }


def attach_z_spacing_to_layout(
    layout: dict[str, Any],
    spacing_result: dict[str, Any],
    *,
    mode: str | None = None,
) -> dict[str, Any]:
    """Return a shallow copy of layout JSON augmented with 'layer_heights' and 'z_spacing'."""
    out = dict(layout)
    out.update(build_z_spacing_payload(spacing_result, mode=mode))
    return out


def compare_uniform_vs_adaptive(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    *,
    spacing_kwargs: dict[str, Any] | None = None,
    visibility_kwargs: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Evaluate Uniform vs Adaptive Z-Spacing on the same integer layer assignment."""
    z = extract_layers(data, layers)
    s_kw = dict(spacing_kwargs or {})
    v_kw = dict(visibility_kwargs or {})

    overlaps = v_kw.pop("overlaps", None)
    if overlaps is None:
        overlaps = extract_overlaps_independent(data)

    spacing = solve_adaptive_z_spacing(data, z, **s_kw)
    uniform_vis = evaluate_visibility(data, z, None, overlaps=overlaps, **v_kw)
    adaptive_vis = evaluate_visibility(
        data, z, spacing["layer_heights"], overlaps=overlaps, **v_kw,
    )
    return {
        "uniform": uniform_vis,
        "adaptive": adaptive_vis,
        "spacing": spacing,
        "delta": {
            "mvar": float(adaptive_vis["mvar"] - uniform_vis["mvar"]),
            "mvar_worst": float(adaptive_vis["mvar_worst"] - uniform_vis["mvar_worst"]),
            "mvar_area_weighted": float(
                adaptive_vis["mvar_area_weighted"] - uniform_vis["mvar_area_weighted"]
            ),
            "sop50": int(adaptive_vis["sop50"] - uniform_vis["sop50"]),
            "sop50_worst": int(adaptive_vis["sop50_worst"] - uniform_vis["sop50_worst"]),
            "sop50_worst_azimuth": int(
                adaptive_vis["sop50_worst_azimuth"] - uniform_vis["sop50_worst_azimuth"]
            ),
            "b_phys": float(adaptive_vis["b_phys"] - uniform_vis["b_phys"]),
        },
    }


def _parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Evaluate independent union visibility and adaptive Z-spacing on a layout JSON."
    )
    parser.add_argument("layout", type=Path, help="Path to a layered hypergraph JSON.")
    parser.add_argument("--delta-min", type=float, default=DEFAULT_DELTA_MIN)
    parser.add_argument("--delta-max", type=float, default=DEFAULT_DELTA_MAX)
    parser.add_argument("--beta-pil", type=float, default=DEFAULT_BETA_PIL)
    parser.add_argument("--beta-reg", type=float, default=DEFAULT_BETA_REG)
    parser.add_argument("--mu", type=float, default=DEFAULT_MU)
    parser.add_argument("--eta", type=float, default=DEFAULT_ETA)
    parser.add_argument("--density-mode", choices=("area", "count"), default="area")
    parser.add_argument("--penetration-mode", choices=("inclusive", "strict"), default="inclusive")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = _parse_args(argv)
    data = json.loads(args.layout.read_text(encoding="utf-8-sig"))
    report = compare_uniform_vs_adaptive(
        data,
        spacing_kwargs={
            "delta_min": args.delta_min,
            "delta_max": args.delta_max,
            "beta_pil": args.beta_pil,
            "beta_reg": args.beta_reg,
            "mu": args.mu,
            "eta": args.eta,
            "density_mode": args.density_mode,
            "penetration_mode": args.penetration_mode,
        },
        visibility_kwargs={
            "penetration_mode": args.penetration_mode,
        },
    )
    summary = {
        "layout": str(args.layout),
        "num_layers": report["spacing"]["num_layers"],
        "used_layer_count": report["uniform"]["used_layer_count"],
        "overlap_violation_count": report["uniform"]["overlap_violation_count"],
        "uniform": {
            "mvar": report["uniform"]["mvar"],
            "mvar_worst": report["uniform"]["mvar_worst"],
            "mvar_area_weighted": report["uniform"]["mvar_area_weighted"],
            "sop50": report["uniform"]["sop50"],
            "sop50_worst": report["uniform"]["sop50_worst"],
            "sop50_worst_azimuth": report["uniform"]["sop50_worst_azimuth"],
            "b_phys": report["uniform"]["b_phys"],
            "total_height": report["uniform"]["total_height"],
        },
        "adaptive": {
            "mvar": report["adaptive"]["mvar"],
            "mvar_worst": report["adaptive"]["mvar_worst"],
            "mvar_area_weighted": report["adaptive"]["mvar_area_weighted"],
            "sop50": report["adaptive"]["sop50"],
            "sop50_worst": report["adaptive"]["sop50_worst"],
            "sop50_worst_azimuth": report["adaptive"]["sop50_worst_azimuth"],
            "b_phys": report["adaptive"]["b_phys"],
            "total_height": report["adaptive"]["total_height"],
            "kkt_max_residual": report["spacing"]["kkt_residual"]["max_residual"],
            "delta_h_min": min(report["spacing"]["delta_h"], default=0.0),
            "delta_h_max": max(report["spacing"]["delta_h"], default=0.0),
            "solve_seconds": report["spacing"]["solve_seconds"],
        },
        "delta": report["delta"],
    }
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
