#!/usr/bin/env python3
"""3D oblique pillar metrics, fixed-canvas visibility/readability evaluators,
and Five-Invariant fairness auditor for Rev. 5 Phase 5A.

Strictly implements research_plan_revision.md (Rev. 5):
  - §2.2: Layer-indexed vertex instances (v, k), sparse layer_node_coords,
          and 3D oblique pillar segment geometry.
  - §2.3: Exact 3D oblique penetration (Strict + Boundary, 100% identical to
          visnotes_visibility.compute_penetration_info on vertical layouts),
          4-azimuth pillar-to-pillar crossings X_{pil,2.5D}, and tilt / bend /
          VPR / B_{3D} / rho_B statistics.
  - §2.4 & §4.1: Fixed unit-canvas projection (center=(0.5, 0.5), span=1.0)
          without per-layout bbox re-normalization, layer-aware readability
          metrics (cross-layer same-ID contour crossing detection), and the
          Five-Invariant fairness auditor (Invariants 1-5).
  - §3.5(1): Backward-compatible sparse JSON schema utilities.
"""

from __future__ import annotations

from itertools import groupby
import math
from typing import Any, Iterable, Mapping, Sequence

import numpy as np
from scipy.spatial import cKDTree
import shapely
from shapely import STRtree, contains_xy
from shapely.affinity import affine_transform
from shapely.geometry import Point, Polygon
from shapely.geometry.base import BaseGeometry
from shapely.ops import unary_union

from experiments.visnotes_readability_metrics import (
    DEFAULT_ETA_MAX,
    DEFAULT_FIGURE_WIDTH_PT,
    DEFAULT_GRID_N,
    DEFAULT_RASTER_RES,
    DEFAULT_RHO_MIN,
    DEFAULT_STROKE_WIDTH_PT,
    DEFAULT_W_VIS,
    compute_target_face_scales,
    normalize_to_unit_canvas,
)
from experiments.visnotes_visibility import (
    AREA_TOLERANCE,
    CLEAN_SLIVER_REL_EPS,
    DEFAULT_CLEAN_THRESHOLD,
    DEFAULT_SEVERE_THRESHOLD,
    PROJ_AREA_EPS,
    PROJ_AZIMUTHS,
    PROJ_ELEVATION,
    Z_STEP_RATIO,
    canonical_z_step,
    extract_layers,
    projection_matrix,
)
from solve_layers import dsatur_coloring


FIXED_CANVAS_CENTER: tuple[float, float] = (0.5, 0.5)
FIXED_CANVAS_SPAN: float = 1.0
DEFAULT_SPARSE_COORD_TOL: float = 1e-9
DEFAULT_VERTICAL_ANGLE_DEG: float = 0.5
VERTICAL_ANGLE_THRESHOLD_DEG: float = DEFAULT_VERTICAL_ANGLE_DEG
DEFAULT_ALPHA_CAP_DEG: float = 35.0
DEFAULT_TAU_LAYER: float = 0.22

_FACE_POS_AREA_EPS: float = 1e-12
_SEG_EPS: float = 1e-9
_LEN2_EPS: float = 1e-24


# ---------------------------------------------------------------------------
# 1. Backward-Compatible Sparse layer_node_coords Utilities (§3.5(1))
# ---------------------------------------------------------------------------

def _dedup_ring_ids(node_ids: Sequence[Any]) -> list[Any]:
    ring = [nid for nid, _ in groupby(node_ids)]
    if len(ring) > 1 and ring[-1] == ring[0]:
        ring.pop()
    return ring


def _signed_area_xy(pts: np.ndarray) -> float:
    if len(pts) < 3:
        return 0.0
    x = pts[:, 0]
    y = pts[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y))


def _clean_polygonal(geom: BaseGeometry | None) -> BaseGeometry | None:
    if geom is None or geom.is_empty:
        return None
    if not geom.is_valid:
        geom = geom.buffer(0)
    if geom is None or geom.is_empty:
        return None
    if geom.geom_type in ("Polygon", "MultiPolygon"):
        return geom
    if geom.geom_type == "GeometryCollection":
        polys = [
            g for g in geom.geoms
            if g.geom_type in ("Polygon", "MultiPolygon") and not g.is_empty
        ]
        if not polys:
            return None
        merged = unary_union(polys)
        return None if merged is None or merged.is_empty else merged
    return None


def _count_significant_polygon_components(geom: BaseGeometry | None, min_area: float) -> int:
    if geom is None or geom.is_empty:
        return 0
    if geom.geom_type == "Polygon":
        return 1 if float(geom.area) > min_area else 0
    if geom.geom_type in ("MultiPolygon", "GeometryCollection"):
        return sum(_count_significant_polygon_components(sub, min_area) for sub in geom.geoms)
    return 0


def _base_xy_by_str(layout: Mapping[str, Any]) -> dict[str, tuple[float, float]]:
    out: dict[str, tuple[float, float]] = {}
    for node in layout.get("nodes", ()):
        out[str(node["id"])] = (float(node["x"]), float(node["y"]))
    return out


def extract_layer_node_coords(
    layout: Mapping[str, Any],
) -> dict[int, dict[str, tuple[float, float]]]:
    """Safely extract sparse layer_node_coords -> {layer_int: {str(node_id): (x, y)}}.

    When 'layer_node_coords' is absent or None, returns an empty dict (strict vertical fallback).
    Supports both string and integer keys safely.
    """
    raw = layout.get("layer_node_coords")
    if raw is None:
        return {}
    if not isinstance(raw, Mapping):
        raise ValueError("layer_node_coords must be a mapping when provided.")
    parsed: dict[int, dict[str, tuple[float, float]]] = {}
    for layer_key, node_map in raw.items():
        if isinstance(layer_key, bool):
            raise ValueError(f"Invalid layer key in layer_node_coords: {layer_key!r}")
        try:
            layer_int = int(layer_key)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"Invalid layer key in layer_node_coords: {layer_key!r}") from exc
        if layer_int < 0:
            raise ValueError(f"Layer key must be non-negative, got {layer_int}.")
        if not isinstance(node_map, Mapping):
            raise ValueError(f"layer_node_coords[{layer_key!r}] must be a mapping.")
        layer_dict: dict[str, tuple[float, float]] = {}
        for nid_key, coords in node_map.items():
            if not isinstance(coords, Sequence) or len(coords) != 2:
                raise ValueError(
                    f"layer_node_coords[{layer_key!r}][{nid_key!r}] must be a 2-element [x, y] sequence."
                )
            x, y = float(coords[0]), float(coords[1])
            if not (math.isfinite(x) and math.isfinite(y)):
                raise ValueError(
                    f"Non-finite coordinate in layer_node_coords[{layer_key!r}][{nid_key!r}]: {(x, y)!r}"
                )
            layer_dict[str(nid_key)] = (x, y)
        if layer_dict:
            parsed[layer_int] = layer_dict
    return parsed


def node_xy_at_layer(
    base_xy: Mapping[str, tuple[float, float]],
    layer_coords: Mapping[int, Mapping[str, tuple[float, float]]],
    node_id: Any,
    layer: int,
) -> tuple[float, float]:
    """Look up (x, y) for (node_id, layer) with automatic fallback to base P^{base}."""
    nkey = str(node_id)
    lmap = layer_coords.get(int(layer))
    if lmap is not None and nkey in lmap:
        return lmap[nkey]
    return base_xy[nkey]


def attach_layer_node_coords(
    layout: Mapping[str, Any],
    layer_xy_map: Mapping[Any, Any],
    *,
    tol: float = DEFAULT_SPARSE_COORD_TOL,
    oblique_meta: Mapping[str, Any] | None = None,
    omit_if_empty: bool = True,
) -> dict[str, Any]:
    """Return a non-destructive copy of layout with sparse 'layer_node_coords' attached.

    Strictly preserves 'nodes' (P^{base}) and only stores instances with
    ||p_{v,k} - p_v^{base}||_2 > tol using stringified JSON keys str(layer) / str(node_id).
    Accepts layer_xy_map as either {layer: {node_id: (x, y)}} or {(node_id, layer): (x, y)}.
    """
    if not (math.isfinite(tol) and tol >= 0.0):
        raise ValueError(f"tol must be finite and non-negative, got {tol!r}.")
    base_xy = _base_xy_by_str(layout)
    entries: dict[int, dict[str, tuple[float, float]]] = {}

    for key, val in layer_xy_map.items():
        if isinstance(key, tuple) and len(key) == 2:
            nid, layer_raw = key
            layer_int = int(layer_raw)
            x, y = float(val[0]), float(val[1])
            if not (math.isfinite(x) and math.isfinite(y)):
                raise ValueError(f"Non-finite coordinate for ({nid!r}, {layer_int}): {(x, y)!r}")
            nkey = str(nid)
            if nkey not in base_xy:
                raise KeyError(f"Unknown node_id {nid!r} in layer_xy_map.")
            bx, by = base_xy[nkey]
            if math.hypot(x - bx, y - by) > tol:
                entries.setdefault(layer_int, {})[nkey] = (x, y)
        else:
            layer_int = int(key)
            if not isinstance(val, Mapping):
                raise ValueError(f"Expected mapping for layer {key!r}, got {type(val).__name__}.")
            for nid, coords in val.items():
                x, y = float(coords[0]), float(coords[1])
                if not (math.isfinite(x) and math.isfinite(y)):
                    raise ValueError(f"Non-finite coordinate for ({nid!r}, {layer_int}): {(x, y)!r}")
                nkey = str(nid)
                if nkey not in base_xy:
                    raise KeyError(f"Unknown node_id {nid!r} in layer_xy_map.")
                bx, by = base_xy[nkey]
                if math.hypot(x - bx, y - by) > tol:
                    entries.setdefault(layer_int, {})[nkey] = (x, y)

    sparse_json: dict[str, dict[str, list[float]]] = {}
    for layer_int in sorted(entries.keys()):
        node_dict = entries[layer_int]
        if not node_dict:
            continue
        sparse_json[str(layer_int)] = {
            nkey: [float(xy[0]), float(xy[1])]
            for nkey, xy in sorted(node_dict.items())
        }

    out = {
        **layout,
        "nodes": [dict(n) for n in layout.get("nodes", ())],
        "hyperedges": [dict(e) for e in layout.get("hyperedges", ())],
    }
    if sparse_json:
        out["layer_node_coords"] = sparse_json
    elif omit_if_empty:
        out.pop("layer_node_coords", None)
    else:
        out["layer_node_coords"] = {}

    if oblique_meta is not None:
        out["oblique_meta"] = dict(oblique_meta)
    return out


# ---------------------------------------------------------------------------
# Internal Resolution Helpers (Canvas, Heights, Layer-Indexed Faces)
# ---------------------------------------------------------------------------

def _all_coords_within_unit_canvas(
    layout: Mapping[str, Any],
    layer_coords: Mapping[int, Mapping[str, tuple[float, float]]],
    tol: float = 1e-6,
) -> bool:
    for node in layout.get("nodes", ()):
        x, y = float(node["x"]), float(node["y"])
        if x < -tol or x > 1.0 + tol or y < -tol or y > 1.0 + tol:
            return False
    for lmap in layer_coords.values():
        for x, y in lmap.values():
            if x < -tol or x > 1.0 + tol or y < -tol or y > 1.0 + tol:
                return False
    return True


def _normalize_layout_with_layer_coords(
    layout: Mapping[str, Any],
    layer_coords: Mapping[int, Mapping[str, tuple[float, float]]],
) -> tuple[dict[str, Any], dict[int, dict[str, tuple[float, float]]]]:
    """Isotropically map both base nodes and layer_node_coords into [0, 1]^2."""
    xs: list[float] = []
    ys: list[float] = []
    for node in layout.get("nodes", ()):
        xs.append(float(node["x"]))
        ys.append(float(node["y"]))
    for lmap in layer_coords.values():
        for x, y in lmap.values():
            xs.append(float(x))
            ys.append(float(y))
    if not xs:
        return dict(layout), {}

    x_min, x_max = min(xs), max(xs)
    y_min, y_max = min(ys), max(ys)
    x_mid = 0.5 * (x_min + x_max)
    y_mid = 0.5 * (y_min + y_max)
    span = max(x_max - x_min, y_max - y_min)
    scale = (1.0 / span) if span > 0.0 else 0.0

    def _map_pt(x: float, y: float) -> tuple[float, float]:
        if span <= 0.0:
            return 0.5, 0.5
        return 0.5 + (x - x_mid) * scale, 0.5 + (y - y_mid) * scale

    new_nodes = []
    for node in layout.get("nodes", ()):
        nx, ny = _map_pt(float(node["x"]), float(node["y"]))
        new_nodes.append({**node, "x": nx, "y": ny})
    new_lcoords: dict[int, dict[str, tuple[float, float]]] = {}
    for layer_int, lmap in layer_coords.items():
        new_lcoords[layer_int] = {
            nkey: _map_pt(x, y) for nkey, (x, y) in lmap.items()
        }
    out = {
        **layout,
        "nodes": new_nodes,
        "hyperedges": [dict(e) for e in layout.get("hyperedges", ())],
    }
    if new_lcoords:
        out["layer_node_coords"] = {
            str(k): {nk: [xy[0], xy[1]] for nk, xy in lmap.items()}
            for k, lmap in sorted(new_lcoords.items())
        }
    return out, new_lcoords


def _resolve_heights_and_delta(
    layout: Mapping[str, Any],
    z: np.ndarray,
    layer_heights: Sequence[float] | np.ndarray | str | None,
    delta_vis: float | None,
) -> tuple[np.ndarray, int, float, str]:
    """Resolve continuous layer heights h_0..h_{K-1}, K, delta_vis, and spacing_mode."""
    k_req = (int(z.max()) + 1) if len(z) > 0 else 0

    if isinstance(layer_heights, str):
        if layer_heights != "uniform":
            raise ValueError(f"Unknown layer_heights specifier: {layer_heights!r}")
        heights = np.arange(k_req, dtype=np.float64)
        spacing_mode = "uniform"
    elif layer_heights is not None:
        heights = np.asarray(layer_heights, dtype=np.float64)
        if heights.ndim != 1 or len(heights) < k_req or not np.all(np.isfinite(heights)):
            raise ValueError(
                f"Invalid layer_heights: expected finite 1D length >= {k_req}, got shape {heights.shape}."
            )
        spacing_mode = (
            "uniform"
            if (len(heights) <= 1 or np.allclose(heights, np.arange(len(heights), dtype=np.float64), atol=1e-12))
            else "adaptive"
        )
    else:
        raw_h = layout.get("layer_heights")
        if isinstance(raw_h, Sequence) and len(raw_h) >= k_req and len(raw_h) > 0:
            cand = np.asarray(raw_h, dtype=np.float64)
            if cand.ndim == 1 and np.all(np.isfinite(cand)):
                heights = cand
                spacing_mode = (
                    "uniform"
                    if (len(heights) <= 1 or np.allclose(heights, np.arange(len(heights), dtype=np.float64), atol=1e-12))
                    else "adaptive"
                )
            else:
                heights = np.arange(k_req, dtype=np.float64)
                spacing_mode = "uniform"
        else:
            heights = np.arange(k_req, dtype=np.float64)
            spacing_mode = "uniform"

    if delta_vis is not None:
        resolved_delta = float(delta_vis)
    else:
        z_sp = layout.get("z_spacing")
        if isinstance(z_sp, Mapping) and z_sp.get("z_step_ratio") is not None:
            resolved_delta = float(z_sp["z_step_ratio"])
        else:
            resolved_delta = float(Z_STEP_RATIO)
    if not (math.isfinite(resolved_delta) and resolved_delta > 0.0):
        raise ValueError(f"delta_vis must be finite and strictly positive, got {resolved_delta!r}.")

    k_count = int(len(heights)) if len(heights) >= k_req else k_req
    return heights, k_count, resolved_delta, spacing_mode


def _fixed_canvas_project_polygon(
    poly: BaseGeometry,
    height: float,
    azimuth: float,
    delta_vis: float,
    elevation: float = PROJ_ELEVATION,
) -> BaseGeometry:
    """Apply fixed unit-canvas projection Pi_theta(P - (0.5, 0.5), delta_vis * h)."""
    a, b, d, e, z_step = projection_matrix(azimuth, elevation, delta_vis)
    cx, cy = FIXED_CANVAS_CENTER
    xoff = -(a * cx + b * cy)
    yoff = -(d * cx + e * cy) + float(height) * z_step
    return affine_transform(poly, [a, b, d, e, xoff, yoff])


def _fixed_canvas_project_points(
    pts: np.ndarray,
    height: float,
    azimuth: float,
    delta_vis: float,
    elevation: float = PROJ_ELEVATION,
) -> np.ndarray:
    """Apply fixed unit-canvas projection to an Nx2 float64 array."""
    a, b, d, e, z_step = projection_matrix(azimuth, elevation, delta_vis)
    cx, cy = FIXED_CANVAS_CENTER
    dx = pts[:, 0] - cx
    dy = pts[:, 1] - cy
    out = np.empty_like(pts)
    out[:, 0] = a * dx + b * dy
    out[:, 1] = d * dx + e * dy + float(height) * z_step
    return out


def _extract_layer_faces(
    layout: Mapping[str, Any],
    z: np.ndarray,
    layer_coords: Mapping[int, Mapping[str, tuple[float, float]]],
    *,
    area_eps: float = _FACE_POS_AREA_EPS,
    clean_invalid: bool = True,
) -> list[dict[str, Any]]:
    """Extract valid faces using layer-specific coordinates P_{z_f}."""
    base_xy = _base_xy_by_str(layout)
    faces: list[dict[str, Any]] = []
    for eid, edge in enumerate(layout.get("hyperedges", ())):
        ring_ids = _dedup_ring_ids(edge.get("nodes", ()))
        if len(ring_ids) < 3 or len(set(ring_ids)) < 3:
            continue
        layer_int = int(z[eid])
        pts = np.array(
            [node_xy_at_layer(base_xy, layer_coords, nid, layer_int) for nid in ring_ids],
            dtype=np.float64,
        )
        signed_area = _signed_area_xy(pts)
        raw_poly = Polygon(pts)
        is_valid_simple = bool(
            raw_poly.is_valid and not raw_poly.is_empty and raw_poly.exterior.is_simple
        )
        poly = _clean_polygonal(raw_poly) if (clean_invalid and not is_valid_simple) else raw_poly
        area = float(poly.area) if (poly is not None and not poly.is_empty and poly.is_valid) else 0.0
        if area > area_eps:
            faces.append({
                "eid": eid,
                "layer": layer_int,
                "ring_ids": ring_ids,
                "ring_str_ids": [str(nid) for nid in ring_ids],
                "pts": pts,
                "raw_poly": raw_poly,
                "poly": poly,
                "area": area,
                "signed_area": signed_area,
                "is_valid_simple": is_valid_simple,
            })
    return faces


def _vertex_layer_incidences(
    layout: Mapping[str, Any],
    z: np.ndarray,
) -> tuple[list[dict[str, Any]], dict[str, set[int]], dict[str, list[int]]]:
    """Return node list, incident edge sets (all hyperedges incl. 2-edges), and sorted L(v)."""
    nodes = list(layout.get("nodes", ()))
    inc_edges: dict[str, set[int]] = {str(n["id"]): set() for n in nodes}
    layer_sets: dict[str, set[int]] = {str(n["id"]): set() for n in nodes}
    for eid, edge in enumerate(layout.get("hyperedges", ())):
        lv = int(z[eid])
        for nid in set(edge.get("nodes", ())):
            nkey = str(nid)
            if nkey in inc_edges:
                inc_edges[nkey].add(eid)
                layer_sets[nkey].add(lv)
    vertex_layers = {nkey: sorted(lset) for nkey, lset in layer_sets.items()}
    return nodes, inc_edges, vertex_layers


def _segments_intersect_vec(
    ax0: np.ndarray,
    ay0: np.ndarray,
    ax1: np.ndarray,
    ay1: np.ndarray,
    bx0: np.ndarray,
    by0: np.ndarray,
    bx1: np.ndarray,
    by1: np.ndarray,
    *,
    strict_interior_only: bool = False,
    skip_endpoint_touch: bool = True,
) -> np.ndarray:
    """Vectorized non-parallel segment intersection predicate.

    - strict_interior_only=True: proper interior crossing (t in (eps, 1-eps) and u in (eps, 1-eps)).
    - strict_interior_only=False, skip_endpoint_touch=True: excludes endpoint-to-endpoint touch
      while retaining X-crossings and T-junctions.
    """
    rx = ax1 - ax0
    ry = ay1 - ay0
    sx = bx1 - bx0
    sy = by1 - by0
    r2 = rx * rx + ry * ry
    s2 = sx * sx + sy * sy
    valid = (r2 > _LEN2_EPS) & (s2 > _LEN2_EPS)

    denom = rx * sy - ry * sx
    scale = np.sqrt(np.maximum(0.0, r2 * s2))
    non_parallel = valid & (np.abs(denom) > 1e-12 * scale)
    if not np.any(non_parallel):
        return np.zeros(len(ax0), dtype=bool)

    safe_denom = np.where(non_parallel, denom, 1.0)
    qpx = bx0 - ax0
    qpy = by0 - ay0
    t = (qpx * sy - qpy * sx) / safe_denom
    u = (qpx * ry - qpy * rx) / safe_denom

    eps = _SEG_EPS
    if strict_interior_only:
        return (
            non_parallel
            & (t > eps) & (t < 1.0 - eps)
            & (u > eps) & (u < 1.0 - eps)
        )

    in_seg = (
        non_parallel
        & (t >= -eps) & (t <= 1.0 + eps)
        & (u >= -eps) & (u <= 1.0 + eps)
    )
    if not skip_endpoint_touch:
        return in_seg
    t_end = (t <= eps) | (t >= 1.0 - eps)
    u_end = (u <= eps) | (u >= 1.0 - eps)
    return in_seg & ~(t_end & u_end)


# ---------------------------------------------------------------------------
# 2. Exact 3D Oblique Pillar Segments, Penetration, Crossings & Stats (§2.2-2.3)
# ---------------------------------------------------------------------------

def extract_oblique_pillar_segments(
    layout: Mapping[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    layer_heights: Sequence[float] | np.ndarray | str | None = None,
    delta_vis: float | None = None,
) -> dict[str, Any]:
    """Extract all consecutive-layer 3D pillar segments S from L(v) and layer_node_coords."""
    z = extract_layers(layout, layers)
    heights, k_count, resolved_delta, spacing_mode = _resolve_heights_and_delta(
        layout, z, layer_heights, delta_vis,
    )
    base_xy = _base_xy_by_str(layout)
    layer_coords = extract_layer_node_coords(layout)
    nodes, _, vertex_layers = _vertex_layer_incidences(layout, z)

    segments: list[dict[str, Any]] = []
    vertex_segments: dict[str, list[int]] = {}
    shared_vertex_count = 0

    for node_idx, node in enumerate(nodes):
        nid = node["id"]
        nkey = str(nid)
        l_seq = vertex_layers.get(nkey, [])
        if len(l_seq) < 2:
            continue
        shared_vertex_count += 1
        seg_ids: list[int] = []
        for r in range(len(l_seq) - 1):
            ka = l_seq[r]
            kb = l_seq[r + 1]
            pa = node_xy_at_layer(base_xy, layer_coords, nid, ka)
            pb = node_xy_at_layer(base_xy, layer_coords, nid, kb)
            ha = float(heights[ka])
            hb = float(heights[kb])
            za = resolved_delta * ha
            zb = resolved_delta * hb
            dx = pb[0] - pa[0]
            dy = pb[1] - pa[1]
            dz = zb - za
            dh = hb - ha
            horiz = math.hypot(dx, dy)
            len_3d = math.sqrt(dx * dx + dy * dy + dz * dz)
            if dz > 0.0:
                alpha_rad = math.atan2(horiz, dz)
            else:
                alpha_rad = 0.5 * math.pi if horiz > 0.0 else 0.0
            if len_3d > 0.0:
                unit_dir = (dx / len_3d, dy / len_3d, dz / len_3d)
            else:
                unit_dir = (0.0, 0.0, 1.0)
            seg_idx = len(segments)
            segments.append({
                "segment_index": seg_idx,
                "node_id": nid,
                "node_key": nkey,
                "node_index": node_idx,
                "segment_index_in_vertex": r,
                "layer_a": int(ka),
                "layer_b": int(kb),
                "p_a": pa,
                "p_b": pb,
                "h_a": ha,
                "h_b": hb,
                "z_a": za,
                "z_b": zb,
                "dx": float(dx),
                "dy": float(dy),
                "horiz_dist": float(horiz),
                "dh": float(dh),
                "dz": float(dz),
                "len_3d": float(len_3d),
                "alpha_rad": float(alpha_rad),
                "alpha_deg": float(math.degrees(alpha_rad)),
                "unit_dir": unit_dir,
            })
            seg_ids.append(seg_idx)
        vertex_segments[nkey] = seg_ids

    return {
        "segments": segments,
        "vertex_layers": vertex_layers,
        "vertex_segments": vertex_segments,
        "layer_heights": heights.tolist(),
        "delta_vis": float(resolved_delta),
        "num_layers": int(k_count),
        "spacing_mode": spacing_mode,
        "shared_vertex_count": int(shared_vertex_count),
        "segment_count": int(len(segments)),
    }


def compute_oblique_penetration_3d(
    layout: Mapping[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    layer_heights: Sequence[float] | np.ndarray | str | None = None,
    delta_vis: float | None = None,
    *,
    penetration_mode: str = "inclusive",
    area_eps: float = AREA_TOLERANCE,
    include_events: bool = False,
) -> dict[str, Any]:
    """Compute exact 3D oblique pillar penetrations (Strict + Boundary) via independent Shapely.

    For each shared vertex v with sorted layers L(v) = (k_1 < ... < k_m) (including
    2-vertex hyperedge endpoints), intersects the piecewise-linear 3D pillar polyline
    with every horizontal plane z = Z_k (k_1 <= k <= k_m) to obtain the unique point x_v(k),
    and tests Point(x_v(k)).within(P_f) against all non-member faces f on layer k.
    On vertical layouts this matches visnotes_visibility.compute_penetration_info 100%.
    """
    if penetration_mode not in ("inclusive", "strict"):
        raise ValueError(f"Unknown penetration_mode: {penetration_mode!r}")

    z = extract_layers(layout, layers)
    heights, k_count, resolved_delta, _ = _resolve_heights_and_delta(
        layout, z, layer_heights, delta_vis,
    )
    n_gaps = max(0, k_count - 1)
    gap_piercings = np.zeros(n_gaps, dtype=np.float64)

    if len(z) == 0 or k_count == 0:
        res: dict[str, Any] = {
            "strict": 0,
            "boundary": 0,
            "inclusive": 0,
            "active": 0,
            "strict_segment_interior": 0,
            "strict_intermediate_node": 0,
            "gap_piercings": gap_piercings,
        }
        if include_events:
            res["events"] = []
        return res

    base_xy = _base_xy_by_str(layout)
    layer_coords = extract_layer_node_coords(layout)
    faces = _extract_layer_faces(layout, z, layer_coords, area_eps=area_eps, clean_invalid=True)

    # Build per-layer STRtree of valid faces.
    faces_by_layer: dict[int, list[tuple[int, BaseGeometry]]] = {}
    for f in faces:
        faces_by_layer.setdefault(f["layer"], []).append((f["eid"], f["poly"]))
    trees_by_layer: dict[int, tuple[STRtree, list[int]]] = {
        lv: (STRtree([poly for _, poly in flist]), [eid for eid, _ in flist])
        for lv, flist in faces_by_layer.items()
    }

    nodes, inc_edges, vertex_layers = _vertex_layer_incidences(layout, z)
    strict_count = 0
    strict_seg_int = 0
    strict_mid_node = 0
    boundary_count = 0
    events: list[dict[str, Any]] = []

    for node in nodes:
        nid = node["id"]
        nkey = str(nid)
        l_seq = vertex_layers.get(nkey, [])
        if len(l_seq) < 2:
            continue
        low = l_seq[0]
        high = l_seq[-1]
        if low >= high:
            continue
        inc_set = inc_edges[nkey]
        l_pos_map = {lv: idx for idx, lv in enumerate(l_seq)}

        # Walk each segment (k_a, k_b) covering k in [k_a, k_b], visiting shared internal k_r once.
        for r in range(len(l_seq) - 1):
            ka = l_seq[r]
            kb = l_seq[r + 1]
            pa = node_xy_at_layer(base_xy, layer_coords, nid, ka)
            pb = node_xy_at_layer(base_xy, layer_coords, nid, kb)
            za = resolved_delta * float(heights[ka])
            zb = resolved_delta * float(heights[kb])
            dz = zb - za

            k_start = ka if r == 0 else ka + 1
            for k in range(k_start, kb + 1):
                entry = trees_by_layer.get(k)
                if entry is None:
                    continue
                if k == ka:
                    px, py = pa
                elif k == kb:
                    px, py = pb
                else:
                    zk = resolved_delta * float(heights[k])
                    t = (zk - za) / dz if dz > 0.0 else 0.5
                    px = (1.0 - t) * pa[0] + t * pb[0]
                    py = (1.0 - t) * pa[1] + t * pb[1]

                tree_k, eids_k = entry
                hits = tree_k.query(Point(px, py), predicate="within")
                if not len(hits):
                    continue
                is_strict = low < k < high
                is_boundary = (k == low) or (k == high)
                on_vertex_layer = k in l_pos_map
                for pos in hits:
                    feid = eids_k[int(pos)]
                    if feid in inc_set:
                        continue
                    if is_strict:
                        strict_count += 1
                        if on_vertex_layer:
                            strict_mid_node += 1
                        else:
                            strict_seg_int += 1
                        kind = "strict"
                    else:
                        boundary_count += 1
                        kind = "boundary"
                    active_hit = is_strict if penetration_mode == "strict" else (is_strict or is_boundary)
                    if active_hit and n_gaps > 0:
                        if low <= k < high and k < n_gaps:
                            gap_piercings[k] += 1.0
                        if low <= k - 1 < high and 0 <= k - 1 < n_gaps:
                            gap_piercings[k - 1] += 1.0
                    if include_events:
                        events.append({
                            "node_id": nid,
                            "face_eid": int(feid),
                            "layer": int(k),
                            "kind": kind,
                            "x": float(px),
                            "y": float(py),
                        })

    inclusive_count = strict_count + boundary_count
    active_count = strict_count if penetration_mode == "strict" else inclusive_count
    res = {
        "strict": int(strict_count),
        "boundary": int(boundary_count),
        "inclusive": int(inclusive_count),
        "active": int(active_count),
        "strict_segment_interior": int(strict_seg_int),
        "strict_intermediate_node": int(strict_mid_node),
        "gap_piercings": gap_piercings,
    }
    if include_events:
        res["events"] = events
    return res


def compute_pillar_crossings_25d(
    layout: Mapping[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    layer_heights: Sequence[float] | np.ndarray | str | None = None,
    delta_vis: float | None = None,
    *,
    azimuths: Sequence[float] = PROJ_AZIMUTHS,
    elevation: float = PROJ_ELEVATION,
    segments_info: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Compute 4-azimuth mean proper interior crossings X_{pil,2.5D} across different-vertex pillars."""
    if not azimuths:
        raise ValueError("azimuths must be non-empty.")
    seg_data = (
        extract_oblique_pillar_segments(layout, layers, layer_heights, delta_vis)
        if segments_info is None
        else segments_info
    )
    segs = seg_data["segments"]
    n_segs = len(segs)
    if n_segs < 2:
        return {
            "x_pil_25d": 0.0,
            "x_pil_25d_worst": 0,
            "x_pil_25d_by_azimuth": {float(az): 0 for az in azimuths},
            "segment_count": int(n_segs),
        }

    resolved_delta = float(seg_data["delta_vis"])
    node_indices = np.array([s["node_index"] for s in segs], dtype=np.int64)
    pa_arr = np.array([s["p_a"] for s in segs], dtype=np.float64)
    pb_arr = np.array([s["p_b"] for s in segs], dtype=np.float64)
    ha_arr = np.array([s["h_a"] for s in segs], dtype=np.float64)
    hb_arr = np.array([s["h_b"] for s in segs], dtype=np.float64)

    cx, cy = FIXED_CANVAS_CENTER
    dx_a, dy_a = pa_arr[:, 0] - cx, pa_arr[:, 1] - cy
    dx_b, dy_b = pb_arr[:, 0] - cx, pb_arr[:, 1] - cy

    by_az: dict[float, int] = {}
    for az in azimuths:
        a, b, d, e, z_step = projection_matrix(az, elevation, resolved_delta)
        ax0 = a * dx_a + b * dy_a
        ay0 = d * dx_a + e * dy_a + ha_arr * z_step
        ax1 = a * dx_b + b * dy_b
        ay1 = d * dx_b + e * dy_b + hb_arr * z_step

        coords = np.empty((n_segs, 2, 2), dtype=np.float64)
        coords[:, 0, 0] = ax0
        coords[:, 0, 1] = ay0
        coords[:, 1, 0] = ax1
        coords[:, 1, 1] = ay1
        lines = shapely.linestrings(coords)
        left, right = STRtree(lines).query(lines, predicate="intersects")
        if not len(left):
            by_az[float(az)] = 0
            continue
        # Only distinct vertices (node_index[left] < node_index[right]) so unordered pairs counted once.
        keep = node_indices[left] < node_indices[right]
        left = left[keep]
        right = right[keep]
        if not len(left):
            by_az[float(az)] = 0
            continue
        hits = _segments_intersect_vec(
            ax0[left], ay0[left], ax1[left], ay1[left],
            ax0[right], ay0[right], ax1[right], ay1[right],
            strict_interior_only=True,
        )
        by_az[float(az)] = int(np.count_nonzero(hits))

    return {
        "x_pil_25d": float(sum(by_az.values()) / float(len(azimuths))),
        "x_pil_25d_worst": int(max(by_az.values())),
        "x_pil_25d_by_azimuth": by_az,
        "segment_count": int(n_segs),
    }


def compute_pillar_geometry_stats(
    layout: Mapping[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    layer_heights: Sequence[float] | np.ndarray | str | None = None,
    delta_vis: float | None = None,
    *,
    vertical_tol_deg: float = DEFAULT_VERTICAL_ANGLE_DEG,
    segments_info: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Compute VPR, VPR_V, alpha_max, alpha_mean^obq, alpha_p90^obq, beta_mean/max, B_phys, B_3D, rho_B."""
    seg_data = (
        extract_oblique_pillar_segments(layout, layers, layer_heights, delta_vis)
        if segments_info is None
        else segments_info
    )
    segs = seg_data["segments"]
    resolved_delta = float(seg_data["delta_vis"])
    n_segs = len(segs)
    n_shared = int(seg_data["shared_vertex_count"])

    # Compute max shift from base position across all active instances (v, k) in I.
    base_xy = _base_xy_by_str(layout)
    layer_coords = extract_layer_node_coords(layout)
    max_shift = 0.0
    for nkey, l_seq in seg_data["vertex_layers"].items():
        bx, by = base_xy[nkey]
        for lv in l_seq:
            lmap = layer_coords.get(lv)
            if lmap is not None and nkey in lmap:
                px, py = lmap[nkey]
                max_shift = max(max_shift, math.hypot(px - bx, py - by))

    if n_segs == 0:
        return {
            "segment_count": 0,
            "shared_vertex_count": n_shared,
            "vertical_segment_count": 0,
            "oblique_segment_count": 0,
            "vpr": 1.0,
            "vpr_v": 1.0,
            "vertical_tol_deg": float(vertical_tol_deg),
            "alpha_max_deg": 0.0,
            "alpha_mean_all_deg": 0.0,
            "alpha_mean_obq_deg": 0.0,
            "alpha_p90_obq_deg": 0.0,
            "bend_count": 0,
            "beta_mean_deg": 0.0,
            "beta_max_deg": 0.0,
            "b_phys": 0.0,
            "b_3d": 0.0,
            "rho_b": 1.0,
            "max_base_shift": float(max_shift),
            "delta_vis": float(resolved_delta),
        }

    alphas = np.array([s["alpha_deg"] for s in segs], dtype=np.float64)
    vert_mask = alphas <= float(vertical_tol_deg) + 1e-12
    vert_cnt = int(np.count_nonzero(vert_mask))
    obq_alphas = alphas[~vert_mask]
    obq_cnt = int(len(obq_alphas))

    vert_vertices = 0
    bends_deg: list[float] = []
    for seg_ids in seg_data["vertex_segments"].values():
        if all(bool(vert_mask[sid]) for sid in seg_ids):
            vert_vertices += 1
        for i in range(len(seg_ids) - 1):
            u1 = segs[seg_ids[i]]["unit_dir"]
            u2 = segs[seg_ids[i + 1]]["unit_dir"]
            dot = max(-1.0, min(1.0, u1[0] * u2[0] + u1[1] * u2[1] + u1[2] * u2[2]))
            bends_deg.append(math.degrees(math.acos(dot)))

    b_phys = float(sum(s["dh"] for s in segs))
    b_3d = float(sum(s["len_3d"] for s in segs) / resolved_delta)
    rho_b = (b_3d / b_phys) if b_phys > 0.0 else 1.0

    return {
        "segment_count": int(n_segs),
        "shared_vertex_count": int(n_shared),
        "vertical_segment_count": int(vert_cnt),
        "oblique_segment_count": int(obq_cnt),
        "vpr": float(vert_cnt / n_segs),
        "vpr_v": float(vert_vertices / n_shared) if n_shared > 0 else 1.0,
        "vertical_tol_deg": float(vertical_tol_deg),
        "alpha_max_deg": float(np.max(alphas)),
        "alpha_mean_all_deg": float(np.mean(alphas)),
        "alpha_mean_obq_deg": float(np.mean(obq_alphas)) if obq_cnt > 0 else 0.0,
        "alpha_p90_obq_deg": float(np.percentile(obq_alphas, 90)) if obq_cnt > 0 else 0.0,
        "bend_count": int(len(bends_deg)),
        "beta_mean_deg": float(np.mean(bends_deg)) if bends_deg else 0.0,
        "beta_max_deg": float(np.max(bends_deg)) if bends_deg else 0.0,
        "b_phys": float(b_phys),
        "b_3d": float(b_3d),
        "rho_b": float(rho_b),
        "max_base_shift": float(max_shift),
        "delta_vis": float(resolved_delta),
    }


# ---------------------------------------------------------------------------
# 3. Fixed Unit-Canvas Visibility, Layer-Aware Readability & Five Invariants
# ---------------------------------------------------------------------------

def _count_same_layer_overlaps_oblique(
    faces: list[dict[str, Any]],
    *,
    area_eps: float = AREA_TOLERANCE,
) -> int:
    """Count same-layer polygon overlap violations (area > area_eps) using layer coordinates."""
    by_layer: dict[int, list[BaseGeometry]] = {}
    for f in faces:
        by_layer.setdefault(f["layer"], []).append(f["poly"])
    violations = 0
    for polys in by_layer.values():
        if len(polys) < 2:
            continue
        left, right = STRtree(polys).query(polys, predicate="intersects")
        keep = left < right
        left, right = left[keep], right[keep]
        if not len(left):
            continue
        shapes = np.asarray(polys, dtype=object)
        areas = shapely.area(shapely.intersection(shapes[left], shapes[right]))
        violations += int(np.count_nonzero(areas > area_eps))
    return int(violations)


def _flatten_layer_face_segments(
    faces: list[dict[str, Any]],
    rings_pts: list[np.ndarray],
) -> dict[str, Any]:
    seg_x0: list[np.ndarray] = []
    seg_y0: list[np.ndarray] = []
    seg_x1: list[np.ndarray] = []
    seg_y1: list[np.ndarray] = []
    seg_fpos: list[np.ndarray] = []
    seg_eid: list[np.ndarray] = []
    seg_layer: list[np.ndarray] = []
    seg_u: list[str] = []
    seg_v: list[str] = []

    for pos, (f, pts) in enumerate(zip(faces, rings_pts, strict=True)):
        k = len(pts)
        nxt = np.roll(pts, -1, axis=0)
        seg_x0.append(pts[:, 0])
        seg_y0.append(pts[:, 1])
        seg_x1.append(nxt[:, 0])
        seg_y1.append(nxt[:, 1])
        seg_fpos.append(np.full(k, pos, dtype=np.int64))
        seg_eid.append(np.full(k, f["eid"], dtype=np.int64))
        seg_layer.append(np.full(k, f["layer"], dtype=np.int64))
        rids = f["ring_str_ids"]
        seg_u.extend(rids)
        seg_v.extend(rids[1:] + rids[:1])

    if not seg_x0:
        empty_f = np.empty(0, dtype=np.float64)
        empty_i = np.empty(0, dtype=np.int64)
        return {
            "x0": empty_f, "y0": empty_f, "x1": empty_f, "y1": empty_f,
            "face_pos": empty_i, "eid": empty_i, "layer": empty_i,
            "u_ids": [], "v_ids": [],
        }
    return {
        "x0": np.concatenate(seg_x0),
        "y0": np.concatenate(seg_y0),
        "x1": np.concatenate(seg_x1),
        "y1": np.concatenate(seg_y1),
        "face_pos": np.concatenate(seg_fpos),
        "eid": np.concatenate(seg_eid),
        "layer": np.concatenate(seg_layer),
        "u_ids": seg_u,
        "v_ids": seg_v,
    }


def _query_layer_aware_contour_crossings(
    segs: dict[str, Any],
) -> tuple[np.ndarray, np.ndarray]:
    """Query contour crossings where shared-ID exclusion applies ONLY to same-layer face pairs.

    For cross-layer face pairs (z_a != z_b), identical vertex IDs may have moved to
    different XY coordinates, so only geometric endpoint-to-endpoint touches are excluded.
    """
    n_segs = len(segs["x0"])
    if n_segs < 2:
        empty = np.empty(0, dtype=np.int64)
        return empty, empty

    x0, y0, x1, y1 = segs["x0"], segs["y0"], segs["x1"], segs["y1"]
    coords = np.empty((n_segs, 2, 2), dtype=np.float64)
    coords[:, 0, 0] = x0
    coords[:, 0, 1] = y0
    coords[:, 1, 0] = x1
    coords[:, 1, 1] = y1
    lines = shapely.linestrings(coords)
    left, right = STRtree(lines).query(lines, predicate="intersects")
    if not len(left):
        empty = np.empty(0, dtype=np.int64)
        return empty, empty

    eid = segs["eid"]
    keep = eid[left] < eid[right]
    left = left[keep]
    right = right[keep]
    if not len(left):
        empty = np.empty(0, dtype=np.int64)
        return empty, empty

    # Exclude shared vertex IDs ONLY when both faces reside on the same layer.
    layers_arr = segs["layer"]
    same_z = layers_arr[left] == layers_arr[right]
    if np.any(same_z):
        u_ids = segs["u_ids"]
        v_ids = segs["v_ids"]
        non_shared = np.ones(len(left), dtype=bool)
        for idx in np.flatnonzero(same_z).tolist():
            i = int(left[idx])
            j = int(right[idx])
            if (
                u_ids[i] == u_ids[j]
                or u_ids[i] == v_ids[j]
                or v_ids[i] == u_ids[j]
                or v_ids[i] == v_ids[j]
            ):
                non_shared[idx] = False
        left = left[non_shared]
        right = right[non_shared]
        if not len(left):
            empty = np.empty(0, dtype=np.int64)
            return empty, empty

    hits = _segments_intersect_vec(
        x0[left], y0[left], x1[left], y1[left],
        x0[right], y0[right], x1[right], y1[right],
        strict_interior_only=False,
        skip_endpoint_touch=True,
    )
    return left[hits].astype(np.int64, copy=False), right[hits].astype(np.int64, copy=False)


def evaluate_oblique_visibility_fixed_canvas(
    layout: Mapping[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    layer_heights: Sequence[float] | np.ndarray | str | None = None,
    *,
    delta_vis: float | None = None,
    w_vis: int = DEFAULT_W_VIS,
    azimuths: Sequence[float] = PROJ_AZIMUTHS,
    elevation: float = PROJ_ELEVATION,
    severe_threshold: float = DEFAULT_SEVERE_THRESHOLD,
    clean_threshold: float = DEFAULT_CLEAN_THRESHOLD,
    normalize_if_outside: bool = True,
    include_pillar_metrics: bool = True,
    include_per_face: bool = False,
) -> dict[str, Any]:
    """Evaluate exact 2.5D union visibility and contour crossings under fixed unit-canvas projection.

    Always projects using fixed frame (center=(0.5, 0.5), span=1.0) without per-layout
    bbox re-normalization so all methods share an identical physical scale (§2.4, §4.1).
    """
    if not azimuths:
        raise ValueError("azimuths must be non-empty.")
    if not (0.0 < elevation < 90.0):
        raise ValueError("elevation must lie strictly in (0, 90) degrees.")
    if w_vis < 1:
        raise ValueError("w_vis must be >= 1.")

    layer_coords = extract_layer_node_coords(layout)
    auto_normalized = False
    work_layout: Mapping[str, Any] = layout
    if normalize_if_outside and not _all_coords_within_unit_canvas(layout, layer_coords):
        work_layout, layer_coords = _normalize_layout_with_layer_coords(layout, layer_coords)
        auto_normalized = True

    z = extract_layers(work_layout, layers)
    heights, k_count, resolved_delta, spacing_mode = _resolve_heights_and_delta(
        work_layout, z, layer_heights, delta_vis,
    )
    used_layers = int(len(np.unique(z))) if len(z) else 0
    total_height = float(heights[-1] - heights[0]) if len(heights) >= 2 else 0.0
    height_order_violations = int(np.count_nonzero(np.diff(heights) <= 0.0)) if len(heights) >= 2 else 0

    faces = _extract_layer_faces(work_layout, z, layer_coords, area_eps=_FACE_POS_AREA_EPS, clean_invalid=True)
    n_faces = len(faces)
    overlap_violations = _count_same_layer_overlaps_oblique(faces, area_eps=AREA_TOLERANCE)

    if n_faces == 0:
        res: dict[str, Any] = {
            "mvar": 1.0,
            "mvar_worst": 1.0,
            "mvar_by_azimuth": {float(az): 1.0 for az in azimuths},
            "mvar_area_weighted": 1.0,
            "mvar_area_weighted_worst": 1.0,
            "cvr80": 1.0,
            "cvr80_worst": 1.0,
            "cvr80_by_azimuth": {float(az): 1.0 for az in azimuths},
            "sop50": 0,
            "sop50_ratio": 0.0,
            "sop50_worst": 0,
            "sop50_worst_ratio": 0.0,
            "sop50_worst_azimuth": 0,
            "sop50_by_azimuth": {float(az): 0 for az in azimuths},
            "mvar_w5": 1.0,
            "mvar_w5_weighted": 1.0,
            "mvar_w5_min": 1.0,
            "cvr80_w5": 1.0,
            "sop50_w5_ratio": 0.0,
            "x_25d": 0.0,
            "x_25d_w5": 0.0,
            "x_25d_by_azimuth": {float(az): 0 for az in azimuths},
            "x_25d_w5_by_azimuth": {float(az): 0 for az in azimuths},
            "total_height": total_height,
            "num_layers": k_count,
            "used_layer_count": used_layers,
            "overlap_violation_count": overlap_violations,
            "height_order_violation_count": height_order_violations,
            "valid_face_count": 0,
            "total_edge_count": int(len(z)),
            "delta_vis": float(resolved_delta),
            "w_vis": int(w_vis),
            "projection_frame": "fixed_unit_canvas",
            "projection_center": list(FIXED_CANVAS_CENTER),
            "projection_span": FIXED_CANVAS_SPAN,
            "bbox_auto_normalized": auto_normalized,
            "spacing_mode": spacing_mode,
        }
        if include_pillar_metrics:
            seg_data = extract_oblique_pillar_segments(work_layout, z, heights, resolved_delta)
            res["pillar_stats"] = compute_pillar_geometry_stats(work_layout, z, heights, resolved_delta, segments_info=seg_data)
            res["penetration_3d"] = compute_oblique_penetration_3d(work_layout, z, heights, resolved_delta)
            res["pillar_crossings_25d"] = compute_pillar_crossings_25d(
                work_layout, z, heights, resolved_delta, azimuths=azimuths, elevation=elevation, segments_info=seg_data,
            )
        if include_per_face:
            res["per_face_edge_indices"] = []
            res["per_face_visibility_mean"] = []
            res["per_face_visibility_min"] = []
            res["per_face_clean_mean"] = []
        return res

    face_eids = [f["eid"] for f in faces]
    face_layers = np.array([f["layer"] for f in faces], dtype=np.int64)
    face_heights = np.array([float(heights[f["layer"]]) for f in faces], dtype=np.float64)
    face_areas = np.array([f["area"] for f in faces], dtype=np.float64)
    jacobian = math.sin(math.radians(elevation))
    face_proj_areas = face_areas * jacobian
    total_proj_area = float(face_proj_areas.sum())
    base_single_comp = np.array(
        [
            _count_significant_polygon_components(
                f["poly"], max(PROJ_AREA_EPS, CLEAN_SLIVER_REL_EPS * float(f["area"]))
            ) == 1
            for f in faces
        ],
        dtype=bool,
    )

    n_az = len(azimuths)
    vis_matrix = np.ones((n_az, n_faces), dtype=np.float64)
    clean_matrix = np.broadcast_to(base_single_comp.astype(np.float64), (n_az, n_faces)).copy()
    mvar_by_az: dict[float, float] = {}
    mvar_aw_by_az: dict[float, float] = {}
    cvr80_by_az: dict[float, float] = {}
    sop50_by_az: dict[float, int] = {}
    x25d_by_az: dict[float, int] = {}
    x25d_w_by_az: dict[float, int] = {}
    proj_by_az: list[list[BaseGeometry]] = []

    for az_idx, az in enumerate(azimuths):
        proj_polys = [
            _fixed_canvas_project_polygon(f["poly"], face_heights[pos], az, resolved_delta, elevation)
            for pos, f in enumerate(faces)
        ]
        proj_by_az.append(proj_polys)

        # Full-stack exact union occlusion.
        if n_faces >= 2:
            left, right = STRtree(proj_polys).query(proj_polys, predicate="intersects")
            if len(left):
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
                    vis_ratio = 1.0 - cov
                    vis_matrix[az_idx, v_pos] = vis_ratio
                    if vis_ratio + 1e-12 < clean_threshold:
                        clean_matrix[az_idx, v_pos] = 0.0
                    elif occluded_area > PROJ_AREA_EPS:
                        rem = _clean_polygonal(proj_polys[v_pos].difference(upper_union))
                        n_comp = _count_significant_polygon_components(
                            rem, max(PROJ_AREA_EPS, CLEAN_SLIVER_REL_EPS * denom),
                        )
                        clean_matrix[az_idx, v_pos] = 1.0 if n_comp == 1 else 0.0

        # 2.5D screen contour crossings X_2.5D and X_2.5D,w under the exact same fixed projection.
        proj_rings = [
            _fixed_canvas_project_points(f["pts"], face_heights[pos], az, resolved_delta, elevation)
            for pos, f in enumerate(faces)
        ]
        segs = _flatten_layer_face_segments(faces, proj_rings)
        si, sj = _query_layer_aware_contour_crossings(segs)
        az_key = float(az)
        x25d_by_az[az_key] = int(len(si))
        if len(si):
            dz = np.abs(segs["layer"][si] - segs["layer"][sj])
            x25d_w_by_az[az_key] = int(np.count_nonzero((dz >= 1) & (dz <= w_vis)))
        else:
            x25d_w_by_az[az_key] = 0

        az_vis = vis_matrix[az_idx]
        mvar_by_az[az_key] = float(az_vis.mean())
        mvar_aw_by_az[az_key] = (
            float(np.dot(face_proj_areas, az_vis) / total_proj_area) if total_proj_area > 0.0 else 1.0
        )
        cvr80_by_az[az_key] = float(clean_matrix[az_idx].mean())
        sop50_by_az[az_key] = int(np.count_nonzero(az_vis < severe_threshold))

    # Sliding contiguous w_vis-layer window visibility (MVAR_w5, CVR80_w5).
    starts = [0] if k_count <= w_vis else list(range(0, k_count - w_vis + 1))
    window_records: list[dict[str, Any]] = []
    for start_l in starts:
        end_l = min(k_count - 1, start_l + w_vis - 1)
        idx = np.flatnonzero((face_layers >= start_l) & (face_layers <= end_l))
        m_sub = int(len(idx))
        if m_sub == 0:
            continue
        sub_layers = face_layers[idx]
        sub_areas = face_proj_areas[idx]
        sub_base_clean = base_single_comp[idx]
        w_vis_mat = np.ones((n_az, m_sub), dtype=np.float64)
        w_clean_mat = np.broadcast_to(sub_base_clean.astype(np.float64), (n_az, m_sub)).copy()

        if m_sub >= 2:
            idx_list = idx.tolist()
            for az_idx in range(n_az):
                sub_polys = [proj_by_az[az_idx][p] for p in idx_list]
                left, right = STRtree(sub_polys).query(sub_polys, predicate="intersects")
                if not len(left):
                    continue
                mask = sub_layers[left] > sub_layers[right]
                up_hits = left[mask]
                lo_hits = right[mask]
                occluders = {}
                for u_pos, v_pos in zip(up_hits.tolist(), lo_hits.tolist(), strict=True):
                    occluders.setdefault(v_pos, []).append(sub_polys[u_pos])
                for v_pos, upper_list in occluders.items():
                    denom = float(sub_areas[v_pos])
                    if denom <= 0.0:
                        continue
                    upper_union = upper_list[0] if len(upper_list) == 1 else unary_union(upper_list)
                    if not upper_union.is_valid:
                        upper_union = upper_union.buffer(0)
                    if upper_union is None or upper_union.is_empty:
                        continue
                    inter = sub_polys[v_pos].intersection(upper_union)
                    occluded_area = float(inter.area) if inter is not None and not inter.is_empty else 0.0
                    cov = min(1.0, max(0.0, occluded_area / denom))
                    vis_ratio = 1.0 - cov
                    w_vis_mat[az_idx, v_pos] = vis_ratio
                    if vis_ratio + 1e-12 < clean_threshold:
                        w_clean_mat[az_idx, v_pos] = 0.0
                    elif occluded_area > PROJ_AREA_EPS:
                        rem = _clean_polygonal(sub_polys[v_pos].difference(upper_union))
                        n_comp = _count_significant_polygon_components(
                            rem, max(PROJ_AREA_EPS, CLEAN_SLIVER_REL_EPS * denom),
                        )
                        w_clean_mat[az_idx, v_pos] = 1.0 if n_comp == 1 else 0.0

        w_mean_vis = w_vis_mat.mean(axis=0)
        w_sop = int(np.count_nonzero(w_mean_vis < severe_threshold))
        window_records.append({
            "start_layer": int(start_l),
            "end_layer": int(end_l),
            "face_count": m_sub,
            "mvar": float(w_vis_mat.mean()),
            "cvr80": float(w_clean_mat.mean()),
            "sop50": w_sop,
            "sop50_ratio": float(w_sop / m_sub),
        })

    if window_records:
        total_w_faces = sum(r["face_count"] for r in window_records)
        mvar_w5 = float(np.mean([r["mvar"] for r in window_records]))
        mvar_w5_weighted = float(
            sum(r["mvar"] * r["face_count"] for r in window_records) / max(1, total_w_faces)
        )
        mvar_w5_min = float(min(r["mvar"] for r in window_records))
        cvr80_w5 = float(np.mean([r["cvr80"] for r in window_records]))
        sop50_w5_ratio = float(np.mean([r["sop50_ratio"] for r in window_records]))
        densest = max(window_records, key=lambda r: (r["face_count"], -r["mvar"]))
    else:
        mvar_w5 = mvar_w5_weighted = mvar_w5_min = cvr80_w5 = 1.0
        sop50_w5_ratio = 0.0
        densest = {"start_layer": 0, "end_layer": 0, "face_count": 0, "mvar": 1.0}

    mean_vis_per_face = vis_matrix.mean(axis=0)
    min_vis_per_face = vis_matrix.min(axis=0)
    mean_clean_per_face = clean_matrix.mean(axis=0)
    sop50_mean = int(np.count_nonzero(mean_vis_per_face < severe_threshold))
    sop50_worst_face = int(np.count_nonzero(min_vis_per_face < severe_threshold))

    res = {
        "mvar": float(vis_matrix.mean()),
        "mvar_worst": float(min(mvar_by_az.values())),
        "mvar_by_azimuth": mvar_by_az,
        "mvar_area_weighted": float(np.mean(list(mvar_aw_by_az.values()))),
        "mvar_area_weighted_worst": float(min(mvar_aw_by_az.values())),
        "cvr80": float(clean_matrix.mean()),
        "cvr80_worst": float(min(cvr80_by_az.values())),
        "cvr80_by_azimuth": cvr80_by_az,
        "sop50": sop50_mean,
        "sop50_ratio": float(sop50_mean / n_faces),
        "sop50_worst": sop50_worst_face,
        "sop50_worst_ratio": float(sop50_worst_face / n_faces),
        "sop50_worst_azimuth": int(max(sop50_by_az.values())),
        "sop50_by_azimuth": sop50_by_az,
        "mvar_w5": mvar_w5,
        "mvar_w5_weighted": mvar_w5_weighted,
        "mvar_w5_min": mvar_w5_min,
        "cvr80_w5": cvr80_w5,
        "sop50_w5_ratio": sop50_w5_ratio,
        "densest_window_start": int(densest["start_layer"]),
        "densest_window_end": int(densest["end_layer"]),
        "densest_window_face_count": int(densest["face_count"]),
        "densest_window_mvar": float(densest["mvar"]),
        "x_25d": float(sum(x25d_by_az.values()) / float(n_az)),
        "x_25d_w5": float(sum(x25d_w_by_az.values()) / float(n_az)),
        "x_25d_by_azimuth": x25d_by_az,
        "x_25d_w5_by_azimuth": x25d_w_by_az,
        "total_height": float(total_height),
        "num_layers": int(k_count),
        "used_layer_count": int(used_layers),
        "overlap_violation_count": int(overlap_violations),
        "height_order_violation_count": int(height_order_violations),
        "valid_face_count": int(n_faces),
        "total_edge_count": int(len(z)),
        "delta_vis": float(resolved_delta),
        "w_vis": int(w_vis),
        "projection_frame": "fixed_unit_canvas",
        "projection_center": list(FIXED_CANVAS_CENTER),
        "projection_span": FIXED_CANVAS_SPAN,
        "bbox_auto_normalized": auto_normalized,
        "spacing_mode": spacing_mode,
    }
    if include_pillar_metrics:
        seg_data = extract_oblique_pillar_segments(work_layout, z, heights, resolved_delta)
        res["pillar_stats"] = compute_pillar_geometry_stats(
            work_layout, z, heights, resolved_delta, segments_info=seg_data,
        )
        res["penetration_3d"] = compute_oblique_penetration_3d(work_layout, z, heights, resolved_delta)
        res["pillar_crossings_25d"] = compute_pillar_crossings_25d(
            work_layout, z, heights, resolved_delta,
            azimuths=azimuths, elevation=elevation, segments_info=seg_data,
        )
    if include_per_face:
        res["per_face_edge_indices"] = list(face_eids)
        res["per_face_visibility_mean"] = mean_vis_per_face.tolist()
        res["per_face_visibility_min"] = min_vis_per_face.tolist()
        res["per_face_clean_mean"] = mean_clean_per_face.tolist()
    return res


def _polygon_interior_angles_deg(pts: np.ndarray) -> np.ndarray:
    ring = pts if _signed_area_xy(pts) >= 0.0 else pts[::-1]
    prev_v = np.roll(ring, 1, axis=0) - ring
    next_v = np.roll(ring, -1, axis=0) - ring
    cross = next_v[:, 0] * prev_v[:, 1] - next_v[:, 1] * prev_v[:, 0]
    dot = next_v[:, 0] * prev_v[:, 0] + next_v[:, 1] * prev_v[:, 1]
    angles = np.arctan2(cross, dot)
    angles = np.where(angles <= 0.0, angles + 2.0 * math.pi, angles)
    return np.degrees(angles)


def evaluate_oblique_readability(
    layout: Mapping[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    layer_heights: Sequence[float] | np.ndarray | str | None = None,
    *,
    delta_vis: float | None = None,
    figure_width_pt: float = DEFAULT_FIGURE_WIDTH_PT,
    stroke_width_pt: float = DEFAULT_STROKE_WIDTH_PT,
    grid_n: int = DEFAULT_GRID_N,
    raster_res: int = DEFAULT_RASTER_RES,
    azimuths: Sequence[float] = PROJ_AZIMUTHS,
    elevation: float = PROJ_ELEVATION,
    normalize_if_outside: bool = True,
) -> dict[str, Any]:
    """Evaluate layer-aware readability metrics on layer-indexed face polygons.

    Crucially, for 2D contour crossings X_2D on layer-shifted faces, shared vertex ID
    exclusion applies ONLY to same-layer face pairs; cross-layer face pairs sharing
    a vertex ID are excluded only on geometric endpoint-to-endpoint touch (§2.4).
    """
    layer_coords = extract_layer_node_coords(layout)
    auto_normalized = False
    work_layout: Mapping[str, Any] = layout
    if normalize_if_outside and not _all_coords_within_unit_canvas(layout, layer_coords):
        work_layout, layer_coords = _normalize_layout_with_layer_coords(layout, layer_coords)
        auto_normalized = True

    z = extract_layers(work_layout, layers)
    heights, _, resolved_delta, _ = _resolve_heights_and_delta(
        work_layout, z, layer_heights, delta_vis,
    )
    faces = _extract_layer_faces(
        work_layout, z, layer_coords, area_eps=_FACE_POS_AREA_EPS, clean_invalid=True,
    )
    if not faces:
        return {
            "x_2d": 0,
            "contour_crossings_2d": 0,
            "canvas_coverage_ratio": 0.0,
            "empty_cell_ratio_16x16": 1.0,
            "top15_area_face_concentration": 0.0,
            "median_radius_pt": 0.0,
            "p10_radius_pt": 0.0,
            "stroke_coalescence_ratio": 0.0,
            "non_convex_ratio": 0.0,
            "min_angle_p10_deg": 0.0,
            "min_angle_median_deg": 0.0,
            "mean_solidity": 1.0,
            "iso_mean": 1.0,
            "self_intersection_count": 0,
            "non_ccw_face_count": 0,
            "same_layer_min_clearance_median": None,
            "same_layer_min_clearance_p10": None,
            "same_layer_clearance_sample_count": 0,
            "pillar_ink_length": 0.0,
            "contour_ink_length": 0.0,
            "pillar_to_contour_ink_ratio": 0.0,
            "valid_face_count": 0,
            "bbox_auto_normalized": auto_normalized,
        }

    # 1. Layer-aware 2D contour crossings X_2D.
    segs_2d = _flatten_layer_face_segments(faces, [f["pts"] for f in faces])
    si_2d, _ = _query_layer_aware_contour_crossings(segs_2d)
    x_2d = int(len(si_2d))

    # 2. Effective unit-canvas raster coverage, 16x16 empty cells, top-15% concentration.
    covered = np.zeros((raster_res, raster_res), dtype=bool)
    centers_1d = (np.arange(raster_res, dtype=np.float64) + 0.5) / float(raster_res)
    cell_counts = np.zeros((grid_n, grid_n), dtype=np.int64)

    radii_pt: list[float] = []
    min_angles_deg: list[float] = []
    solidities: list[float] = []
    isos: list[float] = []
    non_convex_count = 0
    self_inter_count = 0
    non_ccw_count = 0

    for f in faces:
        poly = f["poly"]
        pts = f["pts"]
        if not f["is_valid_simple"]:
            self_inter_count += 1
        if f["signed_area"] <= _FACE_POS_AREA_EPS:
            non_ccw_count += 1

        x0, y0, x1, y1 = poly.bounds
        ix0 = max(0, int(math.floor(x0 * raster_res)))
        ix1 = min(raster_res - 1, int(math.floor(x1 * raster_res)))
        iy0 = max(0, int(math.floor(y0 * raster_res)))
        iy1 = min(raster_res - 1, int(math.floor(y1 * raster_res)))
        if ix0 <= ix1 and iy0 <= iy1:
            gx = centers_1d[ix0:ix1 + 1][None, :]
            gy = centers_1d[iy0:iy1 + 1][:, None]
            covered[iy0:iy1 + 1, ix0:ix1 + 1] |= contains_xy(poly, gx, gy)

        c = poly.centroid
        gx_idx = min(grid_n - 1, max(0, int(math.floor(float(c.x) * grid_n))))
        gy_idx = min(grid_n - 1, max(0, int(math.floor(float(c.y) * grid_n))))
        cell_counts[gy_idx, gx_idx] += 1

        area = float(f["area"])
        radii_pt.append(math.sqrt(max(0.0, area) / math.pi) * float(figure_width_pt))
        hull_area = float(poly.convex_hull.area)
        sol = min(1.0, area / hull_area) if hull_area > 0.0 else 0.0
        solidities.append(sol)

        angles = _polygon_interior_angles_deg(pts)
        min_angles_deg.append(float(np.min(angles)))
        if sol < 1.0 - 1e-6 or bool(np.any(angles > 180.0 + 1e-4)):
            non_convex_count += 1

        k = len(pts)
        perim = float(np.sum(np.linalg.norm(np.roll(pts, -1, axis=0) - pts, axis=1)))
        denom = 4.0 * float(k) * math.tan(math.pi / float(k)) * area
        iso = (perim * perim / denom) if denom > 1e-18 else float("inf")
        if math.isfinite(iso):
            isos.append(max(1.0, iso))

    n_cells = grid_n * grid_n
    empty_ratio = float(np.count_nonzero(cell_counts == 0) / n_cells)
    flat_sorted = np.sort(cell_counts.ravel())[::-1]
    top_exact = 0.15 * float(n_cells)
    k_full = int(math.floor(top_exact))
    frac = top_exact - float(k_full)
    top_sum = float(flat_sorted[:k_full].sum())
    if k_full < n_cells and frac > 0.0:
        top_sum += frac * float(flat_sorted[k_full])
    total_centroids = float(cell_counts.sum())
    top15_conc = (top_sum / total_centroids) if total_centroids > 0.0 else 0.0

    # 3. Same-layer non-sharing minimum clearance d_clr.
    by_layer: dict[int, list[tuple[frozenset[str], BaseGeometry, tuple[float, float, float, float]]]] = {}
    for f in faces:
        by_layer.setdefault(f["layer"], []).append(
            (frozenset(f["ring_str_ids"]), f["poly"], f["poly"].bounds)
        )
    clearances: list[float] = []
    for layer_items in by_layer.values():
        m = len(layer_items)
        if m < 2:
            continue
        bounds = np.array([item[2] for item in layer_items], dtype=np.float64)
        dx = np.maximum(0.0, np.maximum(bounds[:, None, 0] - bounds[None, :, 2], bounds[None, :, 0] - bounds[:, None, 2]))
        dy = np.maximum(0.0, np.maximum(bounds[:, None, 1] - bounds[None, :, 3], bounds[None, :, 1] - bounds[:, None, 3]))
        bbox_dist = np.hypot(dx, dy)
        for i in range(m):
            best = math.inf
            ns_i = layer_items[i][0]
            gi = layer_items[i][1]
            for j in np.argsort(bbox_dist[i]).tolist():
                if j == i:
                    continue
                if bbox_dist[i, j] >= best:
                    break
                if ns_i & layer_items[j][0]:
                    continue
                dist = float(gi.distance(layer_items[j][1]))
                if dist < best:
                    best = dist
                    if best <= 0.0:
                        break
            if math.isfinite(best):
                clearances.append(best)

    # 4. 4-azimuth projected pillar-to-contour ink length ratio (handles oblique segments).
    seg_data = extract_oblique_pillar_segments(work_layout, z, heights, resolved_delta)
    segs_3d = seg_data["segments"]
    pillar_inks: list[float] = []
    contour_inks: list[float] = []
    for az in azimuths:
        a, b, d, e, z_step = projection_matrix(az, elevation, resolved_delta)
        c_len = 0.0
        for f in faces:
            proj = _fixed_canvas_project_points(f["pts"], 0.0, az, resolved_delta, elevation)
            c_len += float(np.sum(np.linalg.norm(np.roll(proj, -1, axis=0) - proj, axis=1)))
        contour_inks.append(c_len)

        p_len = 0.0
        for s in segs_3d:
            du = a * s["dx"] + b * s["dy"]
            dv = d * s["dx"] + e * s["dy"] + s["dh"] * z_step
            p_len += math.hypot(du, dv)
        pillar_inks.append(p_len)

    pillar_ink = float(np.mean(pillar_inks)) if pillar_inks else 0.0
    contour_ink = float(np.mean(contour_inks)) if contour_inks else 0.0
    ink_ratio = (pillar_ink / contour_ink) if contour_ink > 0.0 else 0.0

    r_arr = np.asarray(radii_pt, dtype=np.float64)
    ang_arr = np.asarray(min_angles_deg, dtype=np.float64)
    med_r_pt = float(np.median(r_arr))
    return {
        "x_2d": x_2d,
        "contour_crossings_2d": x_2d,
        "canvas_coverage_ratio": float(covered.mean()),
        "empty_cell_ratio_16x16": float(empty_ratio),
        "top15_area_face_concentration": float(top15_conc),
        "median_radius_pt": med_r_pt,
        "p10_radius_pt": float(np.percentile(r_arr, 10)),
        "stroke_coalescence_ratio": float(med_r_pt / float(stroke_width_pt)),
        "non_convex_ratio": float(non_convex_count / len(faces)),
        "min_angle_p10_deg": float(np.percentile(ang_arr, 10)),
        "min_angle_median_deg": float(np.median(ang_arr)),
        "mean_solidity": float(np.mean(solidities)),
        "iso_mean": float(np.mean(isos)) if isos else 1.0,
        "self_intersection_count": int(self_inter_count),
        "non_ccw_face_count": int(non_ccw_count),
        "same_layer_min_clearance_median": float(np.median(clearances)) if clearances else None,
        "same_layer_min_clearance_p10": float(np.percentile(clearances, 10)) if clearances else None,
        "same_layer_clearance_sample_count": int(len(clearances)),
        "pillar_ink_length": float(pillar_ink),
        "contour_ink_length": float(contour_ink),
        "pillar_to_contour_ink_ratio": float(ink_ratio),
        "valid_face_count": int(len(faces)),
        "bbox_auto_normalized": auto_normalized,
    }


def _min_pairwise_dist_pts(pts: np.ndarray) -> float:
    if len(pts) < 2:
        return math.inf
    tree = cKDTree(pts)
    dists, _ = tree.query(pts, k=2)
    return float(np.min(dists[:, 1]))


def _reference_face_area(xy: Mapping[str, tuple[float, float]], edge: Mapping[str, Any]) -> float:
    ring_ids = _dedup_ring_ids(edge.get("nodes", ()))
    if len(ring_ids) < 3 or len(set(ring_ids)) < 3:
        return 0.0
    pts = [xy[str(nid)] for nid in ring_ids]
    poly = Polygon(pts)
    if not poly.is_valid:
        poly = poly.buffer(0)
    if poly is None or poly.is_empty:
        return 0.0
    return float(poly.area)


def compute_shape_retention_diagnostics(
    stage1_readability: Mapping[str, Any],
    final_readability: Mapping[str, Any],
    *,
    min_radius_ratio: float = 0.95,
    max_angle_drop_deg: float = 2.0,
) -> dict[str, Any]:
    """Compare Stage 2 readability/shape metrics against Stage 1 baseline (Rev. 6 §2.1).

    Records r_med_pt / r_med_pt_s1, theta_p10 / theta_p10_s1 (and delta deg),
    and X_2D / X_2D_s1 so shape degradation cannot hide behind MVAR changes.
    """
    r_s1 = float(stage1_readability.get("median_radius_pt", stage1_readability.get("r_med_pt", 0.0)))
    r_fin = float(final_readability.get("median_radius_pt", final_readability.get("r_med_pt", 0.0)))
    t_s1 = float(stage1_readability.get("min_angle_p10_deg", stage1_readability.get("theta_p10_deg", 0.0)))
    t_fin = float(final_readability.get("min_angle_p10_deg", final_readability.get("theta_p10_deg", 0.0)))
    x_s1 = float(stage1_readability.get("x_2d", 0.0))
    x_fin = float(final_readability.get("x_2d", 0.0))

    r_ratio = (r_fin / r_s1) if r_s1 > 1e-12 else (1.0 if r_fin <= 1e-12 else math.inf)
    t_ratio = (t_fin / t_s1) if t_s1 > 1e-12 else (1.0 if t_fin <= 1e-12 else math.inf)
    t_delta = t_fin - t_s1
    x_ratio = (x_fin / x_s1) if x_s1 > 1e-12 else (1.0 if x_fin <= 1e-12 else math.inf)

    r_ok = bool(r_ratio >= float(min_radius_ratio) - 1e-12)
    t_ok = bool(t_delta >= -float(max_angle_drop_deg) - 1e-12)
    return {
        "r_med_pt_s1": r_s1,
        "r_med_pt_final": r_fin,
        "r_med_pt_ratio": float(r_ratio),
        "theta_p10_deg_s1": t_s1,
        "theta_p10_deg_final": t_fin,
        "theta_p10_deg_ratio": float(t_ratio),
        "theta_p10_deg_delta": float(t_delta),
        "x_2d_s1": x_s1,
        "x_2d_final": x_fin,
        "x_2d_ratio": float(x_ratio),
        "min_radius_ratio_required": float(min_radius_ratio),
        "max_angle_drop_deg_allowed": float(max_angle_drop_deg),
        "r_med_pt_ge_required": r_ok,
        "theta_p10_drop_within_limit": t_ok,
        "shape_non_degraded": bool(r_ok and t_ok),
    }


def evaluate_five_invariants(
    ref_data: Mapping[str, Any],
    cur_layout: Mapping[str, Any],
    *,
    mode: str = "free",
    tau: float | None = None,
    k_ref: int | None = None,
    delta_vis: float | None = None,
    layers: Sequence[int] | np.ndarray | None = None,
    layer_heights: Sequence[float] | np.ndarray | str | None = None,
    alpha_cap_deg: float = DEFAULT_ALPHA_CAP_DEG,
    tau_layer: float = DEFAULT_TAU_LAYER,
    vert_fixed_instances: Iterable[tuple[Any, int]] | None = None,
    stage1_readability: Mapping[str, Any] | None = None,
    final_readability: Mapping[str, Any] | None = None,
    rho_min: float = DEFAULT_RHO_MIN,
    eta_max: float = DEFAULT_ETA_MAX,
    tol: float = 1e-9,
) -> dict[str, Any]:
    """Strictly audit all Five Fairness Invariants (§2.4) for vertical and selective-oblique layouts."""
    if mode not in ("fixed", "anchored", "free"):
        raise ValueError(f"mode must be 'fixed', 'anchored', or 'free', got {mode!r}.")
    if not (math.isfinite(alpha_cap_deg) and 0.0 <= alpha_cap_deg < 90.0):
        raise ValueError(f"alpha_cap_deg must lie in [0, 90), got {alpha_cap_deg!r}.")
    if not (math.isfinite(tau_layer) and tau_layer >= 0.0):
        raise ValueError(f"tau_layer must be finite and non-negative, got {tau_layer!r}.")

    violations: list[str] = []
    ref_norm = normalize_to_unit_canvas(dict(ref_data), margin=0.0)
    ref_nodes = list(ref_norm.get("nodes", ()))
    cur_nodes = list(cur_layout.get("nodes", ()))
    ref_edges = list(ref_norm.get("hyperedges", ()))
    cur_edges = list(cur_layout.get("hyperedges", ()))

    # Structural node/edge ID & membership checks (part of Invariant 3, checked first for safety).
    ref_node_keys = [str(n["id"]) for n in ref_nodes]
    cur_node_keys = [str(n["id"]) for n in cur_nodes]
    node_ids_match = (
        len(ref_node_keys) == len(cur_node_keys)
        and len(set(cur_node_keys)) == len(cur_node_keys)
        and set(ref_node_keys) == set(cur_node_keys)
    )
    if not node_ids_match:
        violations.append("Invariant 3: vertex ID set differs or contains duplicates.")

    cur_base_xy = _base_xy_by_str(cur_layout)
    ref_base_xy = _base_xy_by_str(ref_norm)
    finite_base = all(math.isfinite(x) and math.isfinite(y) for x, y in cur_base_xy.values())

    layer_coords_valid = True
    layer_coords: dict[int, dict[str, tuple[float, float]]] = {}
    unknown_layer_coord_nodes = 0
    try:
        layer_coords = extract_layer_node_coords(cur_layout)
        for lmap in layer_coords.values():
            for nkey in lmap.keys():
                if nkey not in cur_base_xy:
                    unknown_layer_coord_nodes += 1
    except ValueError as exc:
        layer_coords_valid = False
        violations.append(f"Invariant 3: invalid layer_node_coords ({exc}).")
    if unknown_layer_coord_nodes:
        layer_coords_valid = False
        violations.append(
            f"Invariant 3: layer_node_coords references {unknown_layer_coord_nodes} unknown node IDs."
        )
    if not finite_base:
        violations.append("Invariant 3: non-finite base coordinates detected.")

    edge_count_match = len(ref_edges) == len(cur_edges)
    edge_id_mismatch = 0
    membership_mismatch = 0
    if not edge_count_match:
        violations.append(f"Invariant 3: hyperedge count mismatch ({len(cur_edges)} vs {len(ref_edges)}).")
    else:
        for e_ref, e_cur in zip(ref_edges, cur_edges, strict=True):
            if str(e_ref.get("id")) != str(e_cur.get("id")):
                edge_id_mismatch += 1
            if {str(v) for v in e_ref.get("nodes", ())} != {str(v) for v in e_cur.get("nodes", ())}:
                membership_mismatch += 1
        if edge_id_mismatch:
            violations.append(f"Invariant 3: {edge_id_mismatch} hyperedge IDs changed.")
        if membership_mismatch:
            violations.append(f"Invariant 3: {membership_mismatch} hyperedges altered vertex memberships.")

    z = extract_layers(cur_layout, layers) if edge_count_match else np.empty(0, dtype=np.int64)
    _, _, vertex_layers = _vertex_layer_incidences(cur_layout, z) if (node_ids_match and edge_count_match) else ([], {}, {})

    # ---- Invariant 1: Unit-canvas containment across all base + active layer instances ----
    all_pts_list: list[tuple[float, float]] = []
    if finite_base:
        for nkey in cur_node_keys:
            all_pts_list.append(cur_base_xy[nkey])
        if layer_coords_valid:
            for nkey, l_seq in vertex_layers.items():
                for lv in l_seq:
                    all_pts_list.append(node_xy_at_layer(cur_base_xy, layer_coords, nkey, lv))
            for lmap in layer_coords.values():
                for xy in lmap.values():
                    all_pts_list.append(xy)

    if all_pts_list and finite_base and layer_coords_valid:
        all_pts = np.asarray(all_pts_list, dtype=np.float64)
        x_min, y_min = float(all_pts[:, 0].min()), float(all_pts[:, 1].min())
        x_max, y_max = float(all_pts[:, 0].max()), float(all_pts[:, 1].max())
        span = max(x_max - x_min, y_max - y_min)
        in_unit_box = (
            x_min >= -tol and x_max <= 1.0 + tol
            and y_min >= -tol and y_max <= 1.0 + tol
        )
        span_ok = span <= 1.0 + tol
    else:
        x_min = y_min = x_max = y_max = span = 0.0
        in_unit_box = finite_base and layer_coords_valid
        span_ok = finite_base and layer_coords_valid

    if not in_unit_box:
        violations.append(
            f"Invariant 1: active coordinates escape [0, 1]^2 (x in [{x_min:.6g}, {x_max:.6g}], "
            f"y in [{y_min:.6g}, {y_max:.6g}])."
        )
    if not span_ok:
        violations.append(f"Invariant 1: coordinate span {span:.6g} exceeds 1.0.")

    effective_tau = (0.0 if tau is None else float(tau)) if mode == "fixed" else (
        None if tau is None else float(tau)
    )
    max_ref_disp = 0.0
    disp_ok = True
    if node_ids_match and finite_base and layer_coords_valid and cur_nodes:
        for nkey in ref_node_keys:
            rx, ry = ref_base_xy[nkey]
            bx, by = cur_base_xy[nkey]
            max_ref_disp = max(max_ref_disp, math.hypot(bx - rx, by - ry))
            for lv in vertex_layers.get(nkey, ()):
                px, py = node_xy_at_layer(cur_base_xy, layer_coords, nkey, lv)
                max_ref_disp = max(max_ref_disp, math.hypot(px - rx, py - ry))
        if effective_tau is not None and math.isfinite(effective_tau):
            disp_ok = max_ref_disp <= effective_tau + max(tol, 1e-7)
            if not disp_ok:
                violations.append(
                    f"Invariant 1 ({mode}): max displacement from normalized input {max_ref_disp:.6g} > tau {effective_tau:.6g}."
                )
    inv1_passed = bool(in_unit_box and span_ok and disp_ok)

    # ---- Invariant 2 & Invariant 3 geometry checks on layer-indexed faces ----
    scales = compute_target_face_scales(ref_norm)
    face_indices = scales["face_indices"]
    r_base = scales["r_base"]
    r_star = scales["r_star"]
    area_star = scales["area_star"]

    ref_areas = np.zeros(len(face_indices), dtype=np.float64)
    cur_areas = np.zeros(len(face_indices), dtype=np.float64)
    invalid_face_count = 0
    self_intersection_count = 0
    non_ccw_face_count = 0
    strict_faces_for_overlap: list[dict[str, Any]] = []

    if node_ids_match and edge_count_match and finite_base and layer_coords_valid and membership_mismatch == 0:
        for pos, fidx in enumerate(face_indices):
            ref_areas[pos] = _reference_face_area(ref_base_xy, ref_edges[fidx])
            ring_ids = _dedup_ring_ids(cur_edges[fidx].get("nodes", ()))
            layer_int = int(z[fidx])
            if len(ring_ids) < 3 or len(set(ring_ids)) < 3:
                invalid_face_count += 1
                non_ccw_face_count += 1
                continue
            pts = np.array(
                [node_xy_at_layer(cur_base_xy, layer_coords, nid, layer_int) for nid in ring_ids],
                dtype=np.float64,
            )
            signed_area = _signed_area_xy(pts)
            poly = Polygon(pts)
            is_valid_simple = bool(poly.is_valid and not poly.is_empty and poly.exterior.is_simple)
            if not is_valid_simple:
                invalid_face_count += 1
                self_intersection_count += 1
            if signed_area <= _FACE_POS_AREA_EPS:
                non_ccw_face_count += 1
            cur_areas[pos] = max(0.0, signed_area) if is_valid_simple else (
                float(poly.area) if (not poly.is_empty and poly.is_valid) else 0.0
            )
            clean_p = poly if is_valid_simple else _clean_polygonal(poly)
            if clean_p is not None and clean_p.area > AREA_TOLERANCE:
                strict_faces_for_overlap.append({"layer": layer_int, "poly": clean_p})
    else:
        invalid_face_count = len(face_indices)

    same_layer_overlap_violations = _count_same_layer_overlaps_oblique(
        strict_faces_for_overlap, area_eps=AREA_TOLERANCE,
    )
    if invalid_face_count:
        violations.append(
            f"Invariant 3: {invalid_face_count} valid faces failed strict simplicity "
            f"(self_intersections={self_intersection_count})."
        )
    if non_ccw_face_count:
        violations.append(f"Invariant 3: {non_ccw_face_count} faces lack strictly positive CCW area.")
    if same_layer_overlap_violations:
        violations.append(
            f"Invariant 3: {same_layer_overlap_violations} same-layer polygon overlap violations."
        )

    inv3_passed = bool(
        node_ids_match
        and finite_base
        and layer_coords_valid
        and edge_count_match
        and edge_id_mismatch == 0
        and membership_mismatch == 0
        and invalid_face_count == 0
        and self_intersection_count == 0
        and non_ccw_face_count == 0
        and same_layer_overlap_violations == 0
    )

    # Invariant 2: Two-tier area bounds + same-layer minimum vertex distance.
    a_star_f = area_star[face_indices] if face_indices else np.empty(0, dtype=np.float64)
    r_star_f = r_star[face_indices] if face_indices else np.empty(0, dtype=np.float64)
    cur_r_f = np.sqrt(np.maximum(0.0, cur_areas) / math.pi) if face_indices else np.empty(0, dtype=np.float64)

    indiv_min_violations = 0
    indiv_max_violations = 0
    med_ok = True
    sum_ok = True
    cur_med_area = float(np.median(cur_areas)) if len(cur_areas) else 0.0
    ref_med_area = float(np.median(ref_areas)) if len(ref_areas) else 0.0
    star_med_area = float(np.median(a_star_f)) if len(a_star_f) else 0.0
    cur_sum_area = float(cur_areas.sum()) if len(cur_areas) else 0.0
    ref_sum_area = float(ref_areas.sum()) if len(ref_areas) else 0.0
    star_sum_area = float(a_star_f.sum()) if len(a_star_f) else 0.0

    if len(face_indices) > 0:
        if mode in ("fixed", "anchored"):
            indiv_lb = np.minimum((rho_min ** 2) * a_star_f, 0.55 * ref_areas)
            indiv_ub = np.maximum(eta_max * a_star_f, 2.0 * ref_areas)
            med_lb = 0.85 * ref_med_area
            sum_lb = 0.85 * ref_sum_area
        else:
            indiv_lb = (rho_min ** 2) * a_star_f
            indiv_ub = eta_max * a_star_f
            med_lb = max(0.65 * star_med_area, 0.85 * ref_med_area)
            sum_lb = 0.55 * star_sum_area

        indiv_min_violations = int(np.count_nonzero(cur_areas < indiv_lb - tol))
        indiv_max_violations = int(np.count_nonzero(cur_areas > indiv_ub + tol))
        med_ok = cur_med_area >= med_lb - tol
        sum_ok = cur_sum_area >= sum_lb - tol
        if indiv_min_violations:
            violations.append(
                f"Invariant 2 ({mode}): {indiv_min_violations} faces below minimum readable area bound."
            )
        if indiv_max_violations:
            violations.append(
                f"Invariant 2 ({mode}): {indiv_max_violations} faces exceed maximum area bound."
            )
        if not med_ok:
            violations.append(
                f"Invariant 2 ({mode}): median area {cur_med_area:.6g} < required {med_lb:.6g}."
            )
        if not sum_ok:
            violations.append(
                f"Invariant 2 ({mode}): total area {cur_sum_area:.6g} < required {sum_lb:.6g}."
            )
    else:
        med_lb = 0.0
        sum_lb = 0.0

    # Same-layer minimum pairwise vertex distance min_k min_{u != v in V_k} ||p_{u,k} - p_{v,k}||_2.
    ref_pts_all = (
        np.array([ref_base_xy[nk] for nk in ref_node_keys], dtype=np.float64)
        if ref_nodes
        else np.empty((0, 2), dtype=np.float64)
    )
    d_min_ref = _min_pairwise_dist_pts(ref_pts_all)
    same_layer_nodes: dict[int, set[str]] = {}
    for nkey, l_seq in vertex_layers.items():
        for lv in l_seq:
            same_layer_nodes.setdefault(lv, set()).add(nkey)

    same_layer_min_vdist = math.inf
    if finite_base and layer_coords_valid:
        for lv, nkeys in same_layer_nodes.items():
            if len(nkeys) < 2:
                continue
            pts_k = np.array(
                [node_xy_at_layer(cur_base_xy, layer_coords, nk, lv) for nk in sorted(nkeys)],
                dtype=np.float64,
            )
            same_layer_min_vdist = min(same_layer_min_vdist, _min_pairwise_dist_pts(pts_k))

    if math.isfinite(same_layer_min_vdist):
        if mode == "free":
            d_v_min = 0.12 * r_base
            min_dist_ok = same_layer_min_vdist >= d_v_min - tol
        elif mode == "anchored":
            d_v_min = min(0.12 * r_base, 0.35 * d_min_ref)
            min_dist_ok = same_layer_min_vdist >= d_v_min - tol
        else:
            d_v_min = d_min_ref
            min_dist_ok = same_layer_min_vdist >= d_min_ref - max(tol, 1e-7)
        if not min_dist_ok:
            violations.append(
                f"Invariant 2 ({mode}): same-layer min vertex distance "
                f"{same_layer_min_vdist:.6g} < required {d_v_min:.6g}."
            )
    else:
        d_v_min = 0.0
        min_dist_ok = True

    inv2_passed = bool(
        indiv_min_violations == 0
        and indiv_max_violations == 0
        and med_ok
        and sum_ok
        and min_dist_ok
    )

    # ---- Invariant 4: Fixed dataset delta_vis & monotonic layer heights ----
    heights, k_count, resolved_delta, spacing_mode = _resolve_heights_and_delta(
        cur_layout, z, layer_heights, delta_vis,
    )
    resolved_k_ref = k_ref
    if resolved_k_ref is None and delta_vis is not None and ref_edges:
        ref_faces_raw = _extract_layer_faces(
            ref_norm, np.zeros(len(ref_edges), dtype=np.int64), {}, area_eps=AREA_TOLERANCE,
        )
        ref_ov_pairs: list[tuple[int, int]] = []
        if len(ref_faces_raw) >= 2:
            r_polys = [f["poly"] for f in ref_faces_raw]
            r_eids = [f["eid"] for f in ref_faces_raw]
            rl, rr = STRtree(r_polys).query(r_polys, predicate="intersects")
            kp = rl < rr
            rl, rr = rl[kp], rr[kp]
            if len(rl):
                sh = np.asarray(r_polys, dtype=object)
                ar = shapely.area(shapely.intersection(sh[rl], sh[rr]))
                for idx_hit in np.flatnonzero(ar > AREA_TOLERANCE).tolist():
                    ref_ov_pairs.append((r_eids[int(rl[idx_hit])], r_eids[int(rr[idx_hit])]))
        colors = dsatur_coloring(len(ref_edges), ref_ov_pairs)
        resolved_k_ref = (max(colors.values()) + 1) if colors else 0

    expected_delta_vis = canonical_z_step(resolved_k_ref) if resolved_k_ref is not None else None
    observed_delta_vis: float | None = delta_vis
    if observed_delta_vis is None:
        z_sp = cur_layout.get("z_spacing")
        if isinstance(z_sp, Mapping) and z_sp.get("z_step_ratio") is not None:
            observed_delta_vis = float(z_sp["z_step_ratio"])

    delta_match_ok = True
    if expected_delta_vis is not None:
        if observed_delta_vis is None:
            delta_match_ok = False
            violations.append(
                f"Invariant 4: k_ref={resolved_k_ref} provided but delta_vis is missing."
            )
        else:
            delta_match_ok = math.isclose(
                float(observed_delta_vis),
                float(expected_delta_vis),
                rel_tol=1e-9,
                abs_tol=1e-12,
            )
            if not delta_match_ok:
                violations.append(
                    f"Invariant 4: delta_vis {float(observed_delta_vis):.8g} != "
                    f"canonical_z_step({resolved_k_ref})={expected_delta_vis:.8g}."
                )

    monotonic_heights_ok = (len(heights) < 2) or bool(np.all(np.diff(heights) > 0.0))
    total_height = float(heights[-1] - heights[0]) if len(heights) >= 2 else 0.0
    expected_total_h = float(max(0, len(heights) - 1))
    total_height_ok = (len(heights) < 2) or abs(total_height - expected_total_h) <= 1e-7
    if not monotonic_heights_ok:
        violations.append("Invariant 4: layer_heights is not strictly increasing.")
    if not total_height_ok:
        violations.append(
            f"Invariant 4: total_height {total_height:.8g} != K - 1 ({expected_total_h:.8g})."
        )
    inv4_passed = bool(delta_match_ok and monotonic_heights_ok and total_height_ok)

    # ---- Invariant 5: Oblique Pillar Integrity (alpha <= alpha_cap, ||delta|| <= tau_layer, I_vert == 0) ----
    if node_ids_match and edge_count_match and finite_base and layer_coords_valid:
        seg_data = extract_oblique_pillar_segments(cur_layout, z, heights, resolved_delta)
        p_stats = compute_pillar_geometry_stats(cur_layout, z, heights, resolved_delta, segments_info=seg_data)
        pen_3d = compute_oblique_penetration_3d(cur_layout, z, heights, resolved_delta)

        tilt_tol = 1e-6
        tilt_violations = sum(
            1 for s in seg_data["segments"] if s["alpha_deg"] > float(alpha_cap_deg) + tilt_tol
        )
        shift_violations = 0
        max_shift = 0.0
        for nkey, l_seq in vertex_layers.items():
            bx, by = cur_base_xy[nkey]
            for lv in l_seq:
                px, py = node_xy_at_layer(cur_base_xy, layer_coords, nkey, lv)
                sh_dist = math.hypot(px - bx, py - by)
                max_shift = max(max_shift, sh_dist)
                if sh_dist > float(tau_layer) + max(tol, 1e-9):
                    shift_violations += 1

        # Resolve I_vert from explicit argument or optional oblique_meta.
        resolved_vert_fixed: list[tuple[str, int]] = []
        if vert_fixed_instances is not None:
            resolved_vert_fixed = [(str(nid), int(lv)) for nid, lv in vert_fixed_instances]
        else:
            meta = cur_layout.get("oblique_meta")
            if isinstance(meta, Mapping) and isinstance(meta.get("vert_fixed_instances"), Sequence):
                resolved_vert_fixed = [
                    (str(item[0]), int(item[1])) for item in meta["vert_fixed_instances"]
                ]

        vert_fixed_violations = 0
        max_vert_fixed_shift = 0.0
        for nkey, lv in resolved_vert_fixed:
            if nkey not in cur_base_xy:
                vert_fixed_violations += 1
                continue
            bx, by = cur_base_xy[nkey]
            px, py = node_xy_at_layer(cur_base_xy, layer_coords, nkey, lv)
            sh_dist = math.hypot(px - bx, py - by)
            max_vert_fixed_shift = max(max_vert_fixed_shift, sh_dist)
            if sh_dist > max(tol, 1e-9):
                vert_fixed_violations += 1
    else:
        p_stats = {}
        pen_3d = {}
        tilt_violations = 0
        shift_violations = 0
        vert_fixed_violations = 0
        max_shift = 0.0
        max_vert_fixed_shift = 0.0
        resolved_vert_fixed = []

    if tilt_violations:
        violations.append(
            f"Invariant 5: {tilt_violations} pillar segments exceed alpha_cap={alpha_cap_deg:.3g} deg "
            f"(alpha_max={p_stats.get('alpha_max_deg', 0.0):.4g} deg)."
        )
    if shift_violations:
        violations.append(
            f"Invariant 5: {shift_violations} active instances exceed tau_layer={tau_layer:.4g} "
            f"(max_shift={max_shift:.6g})."
        )
    if vert_fixed_violations:
        violations.append(
            f"Invariant 5: {vert_fixed_violations} I_vert instances moved from P^base "
            f"(max_vert_fixed_shift={max_vert_fixed_shift:.6g})."
        )
    inv5_passed = bool(
        node_ids_match
        and edge_count_match
        and finite_base
        and layer_coords_valid
        and tilt_violations == 0
        and shift_violations == 0
        and vert_fixed_violations == 0
    )

    passed = bool(inv1_passed and inv2_passed and inv3_passed and inv4_passed and inv5_passed)
    result: dict[str, Any] = {
        "passed": passed,
        "mode": mode,
        "tau": effective_tau,
        "vertical_tol_deg": float(DEFAULT_VERTICAL_ANGLE_DEG),
        "violations": violations,
        "invariants": {
            "invariant_1": {
                "passed": inv1_passed,
                "in_unit_box": in_unit_box,
                "span": float(span),
                "max_displacement_from_ref": float(max_ref_disp),
                "tau": effective_tau,
            },
            "invariant_2": {
                "passed": inv2_passed,
                "r_base": float(r_base),
                "indiv_min_violations": int(indiv_min_violations),
                "indiv_max_violations": int(indiv_max_violations),
                "median_area": float(cur_med_area),
                "median_area_required": float(med_lb),
                "total_area": float(cur_sum_area),
                "total_area_required": float(sum_lb),
                "min_radius_ratio_to_target": (
                    float(np.min(cur_r_f / np.maximum(r_star_f, 1e-15)))
                    if len(face_indices) else 1.0
                ),
                "same_layer_min_vertex_distance": (
                    float(same_layer_min_vdist) if math.isfinite(same_layer_min_vdist) else None
                ),
                "same_layer_min_vertex_distance_required": (
                    float(d_v_min) if math.isfinite(d_v_min) else None
                ),
            },
            "invariant_3": {
                "passed": inv3_passed,
                "node_ids_match": node_ids_match,
                "finite_base": finite_base,
                "layer_coords_valid": layer_coords_valid,
                "edge_count_match": edge_count_match,
                "edge_id_mismatch_count": int(edge_id_mismatch),
                "membership_mismatch_count": int(membership_mismatch),
                "invalid_face_count": int(invalid_face_count),
                "self_intersection_count": int(self_intersection_count),
                "non_ccw_face_count": int(non_ccw_face_count),
                "same_layer_overlap_violations": int(same_layer_overlap_violations),
            },
            "invariant_4": {
                "passed": inv4_passed,
                "k_ref": resolved_k_ref,
                "expected_delta_vis": expected_delta_vis,
                "observed_delta_vis": (
                    float(observed_delta_vis) if observed_delta_vis is not None else None
                ),
                "monotonic_heights": monotonic_heights_ok,
                "total_height": float(total_height),
                "expected_total_height": float(expected_total_h),
                "spacing_mode": spacing_mode,
            },
            "invariant_5": {
                "passed": inv5_passed,
                "alpha_cap_deg": float(alpha_cap_deg),
                "alpha_max_deg": float(p_stats.get("alpha_max_deg", 0.0)),
                "tilt_violation_count": int(tilt_violations),
                "tau_layer": float(tau_layer),
                "max_base_shift": float(max_shift),
                "shift_violation_count": int(shift_violations),
                "vert_fixed_checked_count": int(len(resolved_vert_fixed)),
                "vert_fixed_violation_count": int(vert_fixed_violations),
                "max_vert_fixed_shift": float(max_vert_fixed_shift),
            },
        },
        "pillar_stats": p_stats,
        "penetration_3d": pen_3d,
    }
    if stage1_readability is not None:
        fin_read_diag = (
            final_readability
            if final_readability is not None
            else evaluate_oblique_readability(
                cur_layout, z, heights, delta_vis=resolved_delta,
            )
        )
        result["shape_retention"] = compute_shape_retention_diagnostics(
            stage1_readability, fin_read_diag,
        )
    return result


__all__ = [
    "FIXED_CANVAS_CENTER",
    "FIXED_CANVAS_SPAN",
    "DEFAULT_SPARSE_COORD_TOL",
    "DEFAULT_VERTICAL_ANGLE_DEG",
    "VERTICAL_ANGLE_THRESHOLD_DEG",
    "DEFAULT_ALPHA_CAP_DEG",
    "DEFAULT_TAU_LAYER",
    "extract_layer_node_coords",
    "node_xy_at_layer",
    "attach_layer_node_coords",
    "extract_oblique_pillar_segments",
    "compute_oblique_penetration_3d",
    "compute_pillar_crossings_25d",
    "compute_pillar_geometry_stats",
    "compute_shape_retention_diagnostics",
    "evaluate_oblique_visibility_fixed_canvas",
    "evaluate_oblique_readability",
    "evaluate_five_invariants",
]
