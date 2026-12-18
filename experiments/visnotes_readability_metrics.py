#!/usr/bin/env python3
"""Readability metrics, two-tier fairness auditor, triple geometric bounds,
and exact 4-azimuth window contour-crossing Z-layering integration (Rev. 4 Phase 1A).

Strictly follows research_plan_revision.md (Rev. 4, 2026-12-18):
  - §2.1-§2.2: Unit-canvas normalization, topology-derived target face scales,
               and two-tier scale-invariant fairness audit (Invariants 1-4).
  - §2.3:      Triple Geometric Lower Bound theorem (K_ang, K_pack, omega_sh^conv)
               and 3-regime classification (Regime I / II / III).
  - §2.4 SP3 & §3.5: Windowed 4-azimuth contour crossing table T_{ij}(d) injected
               verbatim into SearchInputV4 (proj_mode=0, proj_offset=0,
               proj_stride=cap, proj_weight=lambda_xing) without modifying C++,
               plus CCS initialization, Guided SA, and crossing-aware Water-Filling.
  - §4.2:      Six anti-clumping perceptual readability metrics
               (X_2D, X_2.5D / X_2.5D,w=5, canvas coverage / empty cells / top-15%,
                113pt median radius & coalescence ratio, shape quality,
                same-layer min clearance & pillar-to-contour ink ratio).
"""

from __future__ import annotations

from itertools import groupby
import math
from pathlib import Path
import random
import time
from typing import Any, Sequence

import numpy as np
from scipy.spatial import cKDTree
import shapely
from shapely import STRtree, contains_xy
from shapely.geometry import Polygon

from experiments.clique_core_shell import CliqueCoreShellConfig, clique_core_shell_layering
from experiments.visnotes_visibility import (
    AREA_TOLERANCE,
    DEFAULT_BETA_PIL,
    DEFAULT_BETA_REG,
    DEFAULT_DELTA_MAX,
    DEFAULT_DELTA_MIN,
    DEFAULT_EPS_C,
    DEFAULT_ETA,
    DEFAULT_MU,
    PROJ_AZIMUTHS,
    PROJ_ELEVATION,
    Z_STEP_RATIO,
    attach_z_spacing_to_layout,
    canonical_z_step,
    compute_gap_congestion,
    compute_physical_pillar_length,
    count_overlap_violations,
    evaluate_visibility,
    extract_layers,
    extract_overlaps_independent,
    projection_matrix,
    solve_water_filling,
)
from solve_layers import dsatur_coloring
from solve_layers_compact import (
    Config,
    DEFAULT_LIBRARY,
    MOVES,
    NativeSearchV4,
    Objective,
    _supports_v4_native,
    clique_witness,
    compact,
    extract_overlaps_strtree,
    finish_stage,
    initial_coloring,
    search_stage,
)
from solve_layers_tree import prepare_problem


# §2.2 default target-scale and fairness constants.
DEFAULT_BETA_K = 0.40
DEFAULT_R_MIN_C = 0.016
DEFAULT_R_MAX_C = 0.065
DEFAULT_RHO_MIN = 0.45
DEFAULT_ETA_MAX = 4.0
DEFAULT_RHO_THETA = 0.70

# §4.2 default perceptual metric constants.
DEFAULT_W_VIS = 5
DEFAULT_FIGURE_WIDTH_PT = 113.0
DEFAULT_STROKE_WIDTH_PT = 0.50
DEFAULT_GRID_N = 16
DEFAULT_RASTER_RES = 256
DEFAULT_CONGESTION_WEIGHTS_V4: tuple[float, float, float, float] = (0.35, 0.25, 0.15, 0.25)

_SEG_EPS = 1e-9
_LEN2_EPS = 1e-24
_FACE_POS_AREA_EPS = 1e-12
_CHUNK_PAIRS = 4096


# ---------------------------------------------------------------------------
# 1. Unit-Canvas Normalization & Topology-Derived Target Face Scales (§2.1-§2.2)
# ---------------------------------------------------------------------------

def _node_coords_dict(data: dict[str, Any]) -> dict[Any, tuple[float, float]]:
    return {node["id"]: (float(node["x"]), float(node["y"])) for node in data.get("nodes", ())}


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


def _is_within_unit_canvas(data: dict[str, Any], tol: float = 1e-9) -> bool:
    nodes = data.get("nodes", ())
    if not nodes:
        return True
    xs = [float(n["x"]) for n in nodes]
    ys = [float(n["y"]) for n in nodes]
    return (
        min(xs) >= -tol and max(xs) <= 1.0 + tol
        and min(ys) >= -tol and max(ys) <= 1.0 + tol
    )


def normalize_to_unit_canvas_with_transform(
    data: dict[str, Any],
    margin: float = 0.0,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Isotropically map all node coordinates into [margin, 1 - margin]^2."""
    if not (math.isfinite(margin) and 0.0 <= margin < 0.5):
        raise ValueError(f"margin must lie in [0, 0.5), got {margin!r}.")
    nodes = data.get("nodes", ())
    if not nodes:
        out = {
            **data,
            "nodes": [],
            "hyperedges": [dict(e) for e in data.get("hyperedges", ())],
        }
        return out, {
            "x_min": 0.0, "x_max": 0.0, "y_min": 0.0, "y_max": 0.0,
            "x_mid": 0.0, "y_mid": 0.0, "span": 1.0, "scale": 1.0, "margin": float(margin),
        }

    xs = np.array([float(n["x"]) for n in nodes], dtype=np.float64)
    ys = np.array([float(n["y"]) for n in nodes], dtype=np.float64)
    if not (np.all(np.isfinite(xs)) and np.all(np.isfinite(ys))):
        raise ValueError("Node coordinates must be finite.")

    x_min, x_max = float(xs.min()), float(xs.max())
    y_min, y_max = float(ys.min()), float(ys.max())
    x_mid = 0.5 * (x_min + x_max)
    y_mid = 0.5 * (y_min + y_max)
    span = max(x_max - x_min, y_max - y_min)
    usable = 1.0 - 2.0 * float(margin)
    scale = (usable / span) if span > 0.0 else 0.0

    new_nodes = []
    for node, x, y in zip(nodes, xs.tolist(), ys.tolist(), strict=True):
        nx = 0.5 + (x - x_mid) * scale if span > 0.0 else 0.5
        ny = 0.5 + (y - y_mid) * scale if span > 0.0 else 0.5
        new_nodes.append({**node, "x": float(nx), "y": float(ny)})

    out = {
        **data,
        "nodes": new_nodes,
        "hyperedges": [dict(e) for e in data.get("hyperedges", ())],
    }
    return out, {
        "x_min": x_min,
        "x_max": x_max,
        "y_min": y_min,
        "y_max": y_max,
        "x_mid": x_mid,
        "y_mid": y_mid,
        "span": float(span if span > 0.0 else 1.0),
        "scale": float(scale),
        "margin": float(margin),
    }


def normalize_to_unit_canvas(data: dict[str, Any], margin: float = 0.0) -> dict[str, Any]:
    """Return a non-destructive copy of data isotropically mapped into [margin, 1 - margin]^2."""
    out, _ = normalize_to_unit_canvas_with_transform(data, margin=margin)
    return out


def _resolve_canvas_data(data: dict[str, Any], normalize_canvas: str | bool = "auto") -> dict[str, Any]:
    if normalize_canvas is True or normalize_canvas == "always":
        return normalize_to_unit_canvas(data, margin=0.0)
    if normalize_canvas is False or normalize_canvas == "never":
        return data
    if normalize_canvas == "auto":
        return data if _is_within_unit_canvas(data) else normalize_to_unit_canvas(data, margin=0.0)
    raise ValueError(f"Unknown normalize_canvas option: {normalize_canvas!r}")


def compute_target_face_scales(
    data: dict[str, Any],
    *,
    beta_k: float = DEFAULT_BETA_K,
    r_min_c: float = DEFAULT_R_MIN_C,
    r_max_c: float = DEFAULT_R_MAX_C,
    eta_fill: float | None = None,
) -> dict[str, Any]:
    """Compute coordinate-independent target readable scales (r_base, r_f*, A_f*, R_f*) per §2.2."""
    hyperedges = data.get("hyperedges", ())
    n_edges = len(hyperedges)
    k_per_edge = np.array([len(set(edge.get("nodes", ()))) for edge in hyperedges], dtype=np.int64)
    face_indices = [idx for idx, k in enumerate(k_per_edge.tolist()) if k >= 3]
    n_faces = len(face_indices)

    r_star = np.zeros(n_edges, dtype=np.float64)
    area_star = np.zeros(n_edges, dtype=np.float64)
    circum_star = np.zeros(n_edges, dtype=np.float64)
    edge_len_star = np.zeros(n_edges, dtype=np.float64)

    if n_faces == 0:
        resolved_eta = 0.85 if eta_fill is None else float(eta_fill)
        return {
            "n_faces": 0,
            "eta_fill": resolved_eta,
            "r_base": float(r_max_c),
            "k_mean": 0.0,
            "face_indices": [],
            "k_per_edge": k_per_edge,
            "r_star": r_star,
            "area_star": area_star,
            "R_star": circum_star,
            "edge_len_star": edge_len_star,
            "r_star_faces": np.empty(0, dtype=np.float64),
            "area_star_faces": np.empty(0, dtype=np.float64),
            "R_star_faces": np.empty(0, dtype=np.float64),
        }

    resolved_eta = (
        min(1.60, max(0.85, 0.0013 * float(n_faces)))
        if eta_fill is None
        else float(eta_fill)
    )
    r_base = float(min(r_max_c, max(r_min_c, math.sqrt(resolved_eta / (math.pi * n_faces)))))
    face_ks = k_per_edge[face_indices].astype(np.float64)
    k_mean = float(face_ks.mean())

    r_faces = r_base * np.power(face_ks / k_mean, float(beta_k))
    area_faces = math.pi * (r_faces * r_faces)
    circum_faces = np.sqrt((2.0 * area_faces) / (face_ks * np.sin(2.0 * math.pi / face_ks)))
    edge_len_faces = 2.0 * circum_faces * np.sin(math.pi / face_ks)

    r_star[face_indices] = r_faces
    area_star[face_indices] = area_faces
    circum_star[face_indices] = circum_faces
    edge_len_star[face_indices] = edge_len_faces

    return {
        "n_faces": int(n_faces),
        "eta_fill": float(resolved_eta),
        "r_base": float(r_base),
        "k_mean": float(k_mean),
        "face_indices": face_indices,
        "k_per_edge": k_per_edge,
        "r_star": r_star,
        "area_star": area_star,
        "R_star": circum_star,
        "edge_len_star": edge_len_star,
        "r_star_faces": r_faces,
        "area_star_faces": area_faces,
        "R_star_faces": circum_faces,
    }


# ---------------------------------------------------------------------------
# 2. Two-Tier Scale-Invariant Goldilocks Fairness Auditor (§2.2 Invariants 1-4)
# ---------------------------------------------------------------------------

def _min_pairwise_distance(pts: np.ndarray) -> float:
    if len(pts) < 2:
        return math.inf
    tree = cKDTree(pts)
    dists, _ = tree.query(pts, k=2)
    return float(np.min(dists[:, 1]))


def _extract_face_polygon_strict(
    xy: dict[Any, tuple[float, float]],
    edge: dict[str, Any],
) -> tuple[Polygon | None, float, bool, bool]:
    """Build raw cyclic Polygon without buffer(0) masking.

    Returns (poly, signed_area, is_valid_simple, is_positive_ccw).
    """
    ring_ids = _dedup_ring_ids(edge.get("nodes", ()))
    if len(ring_ids) < 3 or len(set(ring_ids)) < 3:
        return None, 0.0, False, False
    pts = np.array([xy[nid] for nid in ring_ids], dtype=np.float64)
    signed_area = _signed_area_xy(pts)
    poly = Polygon(pts)
    is_simple = bool(poly.is_valid and not poly.is_empty and poly.exterior.is_simple)
    is_ccw = bool(signed_area > _FACE_POS_AREA_EPS)
    return poly, signed_area, is_simple, is_ccw


def _reference_face_area(xy: dict[Any, tuple[float, float]], edge: dict[str, Any]) -> float:
    """Compute reference face area in normalized initial coordinates (tolerates raw invalid rings)."""
    ring_ids = _dedup_ring_ids(edge.get("nodes", ()))
    if len(ring_ids) < 3 or len(set(ring_ids)) < 3:
        return 0.0
    pts = [xy[nid] for nid in ring_ids]
    poly = Polygon(pts)
    if not poly.is_valid:
        poly = poly.buffer(0)
    if poly is None or poly.is_empty:
        return 0.0
    return float(poly.area)


def evaluate_goldilocks_fairness(
    ref_data: dict[str, Any],
    cur_data: dict[str, Any],
    *,
    mode: str = "free",
    tau: float | None = None,
    k_ref: int | None = None,
    delta_vis: float | None = None,
    layers: Sequence[int] | np.ndarray | None = None,
    rho_min: float = DEFAULT_RHO_MIN,
    eta_max: float = DEFAULT_ETA_MAX,
    tol: float = 1e-9,
) -> dict[str, Any]:
    """Strictly audit Rev. 4 two-tier scale-invariant fairness (Invariants 1-4)."""
    if mode not in ("fixed", "anchored", "free"):
        raise ValueError(f"mode must be 'fixed', 'anchored', or 'free', got {mode!r}.")

    violations: list[str] = []
    ref_norm = normalize_to_unit_canvas(ref_data, margin=0.0)
    ref_nodes = ref_norm.get("nodes", ())
    cur_nodes = cur_data.get("nodes", ())
    ref_edges = ref_norm.get("hyperedges", ())
    cur_edges = cur_data.get("hyperedges", ())

    # ---- Invariant 3 (structural incidence check first so node lookup is safe) ----
    ref_node_ids = [n["id"] for n in ref_nodes]
    cur_node_ids = [n["id"] for n in cur_nodes]
    node_ids_match = (
        len(ref_node_ids) == len(cur_node_ids)
        and len(set(cur_node_ids)) == len(cur_node_ids)
        and set(ref_node_ids) == set(cur_node_ids)
    )
    if not node_ids_match:
        violations.append("Invariant 3: vertex ID set differs or contains duplicates.")

    cur_xy = _node_coords_dict(cur_data)
    ref_xy = _node_coords_dict(ref_norm)
    finite_coords = all(
        math.isfinite(x) and math.isfinite(y) for x, y in cur_xy.values()
    )
    if not finite_coords:
        violations.append("Invariant 3: non-finite vertex coordinates detected.")

    edge_count_match = len(ref_edges) == len(cur_edges)
    membership_mismatch_count = 0
    edge_id_mismatch_count = 0
    if not edge_count_match:
        violations.append(
            f"Invariant 3: hyperedge count mismatch ({len(cur_edges)} vs {len(ref_edges)})."
        )
    else:
        for e_ref, e_cur in zip(ref_edges, cur_edges, strict=True):
            if e_ref.get("id") != e_cur.get("id"):
                edge_id_mismatch_count += 1
            if set(e_ref.get("nodes", ())) != set(e_cur.get("nodes", ())):
                membership_mismatch_count += 1
        if edge_id_mismatch_count:
            violations.append(f"Invariant 3: {edge_id_mismatch_count} hyperedge IDs changed.")
        if membership_mismatch_count:
            violations.append(
                f"Invariant 3: {membership_mismatch_count} hyperedges lost/altered vertex memberships."
            )

    # ---- Invariant 1: Unit canvas containment & bounded displacement ----
    if cur_nodes and finite_coords:
        cur_pts = np.array([cur_xy[nid] for nid in cur_node_ids], dtype=np.float64)
        x_min, y_min = float(cur_pts[:, 0].min()), float(cur_pts[:, 1].min())
        x_max, y_max = float(cur_pts[:, 0].max()), float(cur_pts[:, 1].max())
        span = max(x_max - x_min, y_max - y_min)
        in_unit_box = (
            x_min >= -tol and x_max <= 1.0 + tol
            and y_min >= -tol and y_max <= 1.0 + tol
        )
        span_ok = span <= 1.0 + tol
    else:
        cur_pts = np.empty((0, 2), dtype=np.float64)
        x_min = y_min = x_max = y_max = span = 0.0
        in_unit_box = finite_coords
        span_ok = finite_coords

    if not in_unit_box:
        violations.append(
            f"Invariant 1: coordinates escape [0, 1]^2 (x in [{x_min:.6g}, {x_max:.6g}], "
            f"y in [{y_min:.6g}, {y_max:.6g}])."
        )
    if not span_ok:
        violations.append(f"Invariant 1: coordinate span {span:.6g} exceeds 1.0.")

    effective_tau: float | None
    if mode == "fixed":
        effective_tau = 0.0 if tau is None else float(tau)
    elif mode == "anchored":
        effective_tau = None if tau is None else float(tau)
    else:
        effective_tau = None

    max_disp = 0.0
    disp_ok = True
    if node_ids_match and finite_coords and cur_nodes:
        disps = np.array(
            [
                math.hypot(cur_xy[nid][0] - ref_xy[nid][0], cur_xy[nid][1] - ref_xy[nid][1])
                for nid in ref_node_ids
            ],
            dtype=np.float64,
        )
        max_disp = float(disps.max()) if len(disps) else 0.0
        if effective_tau is not None and math.isfinite(effective_tau):
            disp_ok = max_disp <= effective_tau + max(tol, 1e-7)
            if not disp_ok:
                violations.append(
                    f"Invariant 1 ({mode}): max vertex displacement {max_disp:.6g} > tau {effective_tau:.6g}."
                )
    inv1_passed = bool(in_unit_box and span_ok and disp_ok)

    # ---- Invariant 2 & Invariant 3 geometry checks over E_face ----
    scales = compute_target_face_scales(ref_norm)
    face_indices = scales["face_indices"]
    r_base = scales["r_base"]
    r_star = scales["r_star"]
    area_star = scales["area_star"]

    ref_areas = np.zeros(len(face_indices), dtype=np.float64)
    cur_areas = np.zeros(len(face_indices), dtype=np.float64)
    cur_signed_areas = np.zeros(len(face_indices), dtype=np.float64)
    invalid_face_count = 0
    self_intersection_count = 0
    non_ccw_face_count = 0

    if node_ids_match and edge_count_match and finite_coords and membership_mismatch_count == 0:
        for pos, fidx in enumerate(face_indices):
            ref_areas[pos] = _reference_face_area(ref_xy, ref_edges[fidx])
            poly, signed_area, is_valid_simple, is_ccw = _extract_face_polygon_strict(
                cur_xy, cur_edges[fidx],
            )
            cur_signed_areas[pos] = signed_area
            if not is_valid_simple:
                invalid_face_count += 1
                if poly is not None and not poly.is_empty and not poly.exterior.is_simple:
                    self_intersection_count += 1
                elif poly is not None and not poly.is_valid:
                    self_intersection_count += 1
            if not is_ccw:
                non_ccw_face_count += 1
            cur_areas[pos] = max(0.0, signed_area) if is_valid_simple else (
                float(poly.area) if (poly is not None and poly.is_valid) else 0.0
            )
    else:
        invalid_face_count = len(face_indices)

    if invalid_face_count:
        violations.append(
            f"Invariant 3: {invalid_face_count} valid faces failed strict simplicity/validity "
            f"(self_intersections={self_intersection_count})."
        )
    if non_ccw_face_count:
        violations.append(
            f"Invariant 3: {non_ccw_face_count} faces do not have strictly positive CCW area."
        )

    overlap_violations = 0
    if layers is not None or (cur_edges and all("layer" in e for e in cur_edges)):
        if node_ids_match and edge_count_match and finite_coords:
            overlap_violations = count_overlap_violations(cur_data, layers)
            if overlap_violations:
                violations.append(
                    f"Invariant 3: {overlap_violations} same-layer polygon overlap violations."
                )

    inv3_passed = bool(
        node_ids_match
        and finite_coords
        and edge_count_match
        and edge_id_mismatch_count == 0
        and membership_mismatch_count == 0
        and invalid_face_count == 0
        and self_intersection_count == 0
        and non_ccw_face_count == 0
        and overlap_violations == 0
    )

    # ---- Invariant 2: Two-tier no-shrink & anti-coalescence bounds ----
    a_star_f = area_star[face_indices] if face_indices else np.empty(0, dtype=np.float64)
    r_star_f = r_star[face_indices] if face_indices else np.empty(0, dtype=np.float64)
    cur_r_f = np.sqrt(np.maximum(0.0, cur_areas) / math.pi) if face_indices else np.empty(0, dtype=np.float64)

    indiv_min_violations = 0
    indiv_max_violations = 0
    med_ok = True
    sum_ok = True
    min_dist_ok = True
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
            # Free-2.5D strengthened topology-target bounds.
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
                f"Invariant 2 ({mode}): {indiv_max_violations} faces exceed maximum bloat area bound."
            )
        if not med_ok:
            violations.append(
                f"Invariant 2 ({mode}): median face area {cur_med_area:.6g} < required {med_lb:.6g}."
            )
        if not sum_ok:
            violations.append(
                f"Invariant 2 ({mode}): total face area {cur_sum_area:.6g} < required {sum_lb:.6g}."
            )
    else:
        med_lb = 0.0
        sum_lb = 0.0

    ref_pts = (
        np.array([ref_xy[nid] for nid in ref_node_ids], dtype=np.float64)
        if ref_nodes
        else np.empty((0, 2), dtype=np.float64)
    )
    d_min_ref = _min_pairwise_distance(ref_pts)
    d_min_cur = _min_pairwise_distance(cur_pts) if finite_coords else 0.0
    if len(cur_pts) >= 2:
        if mode == "free":
            d_v_min = 0.12 * r_base
            min_dist_ok = d_min_cur >= d_v_min - tol
        elif mode == "anchored":
            d_v_min = min(0.12 * r_base, 0.35 * d_min_ref)
            min_dist_ok = d_min_cur >= d_v_min - tol
        else:
            # Fixed-XY has no moving vertices; preserve input minimum distance.
            d_v_min = d_min_ref
            min_dist_ok = d_min_cur >= d_min_ref - max(tol, 1e-7)
        if not min_dist_ok:
            violations.append(
                f"Invariant 2 ({mode}): min pairwise vertex distance {d_min_cur:.6g} < {d_v_min:.6g}."
            )
    else:
        d_v_min = 0.0

    inv2_passed = bool(
        indiv_min_violations == 0
        and indiv_max_violations == 0
        and med_ok
        and sum_ok
        and min_dist_ok
    )

    # ---- Invariant 4: Dataset-fixed WYSIWYG z-step consistency ----
    resolved_k_ref = k_ref
    if resolved_k_ref is None and delta_vis is not None and ref_edges:
        ref_ov = extract_overlaps_independent(ref_norm)
        colors = dsatur_coloring(len(ref_edges), ref_ov)
        resolved_k_ref = (max(colors.values()) + 1) if colors else 0
    expected_delta_vis = (
        canonical_z_step(resolved_k_ref) if resolved_k_ref is not None else None
    )
    observed_delta_vis = delta_vis
    if observed_delta_vis is None:
        z_sp = cur_data.get("z_spacing")
        if isinstance(z_sp, dict) and "z_step_ratio" in z_sp:
            observed_delta_vis = float(z_sp["z_step_ratio"])

    if expected_delta_vis is not None and observed_delta_vis is not None:
        inv4_passed = math.isclose(
            float(observed_delta_vis),
            float(expected_delta_vis),
            rel_tol=1e-9,
            abs_tol=1e-12,
        )
        if not inv4_passed:
            violations.append(
                f"Invariant 4: delta_vis {float(observed_delta_vis):.8g} != "
                f"canonical_z_step({resolved_k_ref})={expected_delta_vis:.8g}."
            )
    elif expected_delta_vis is not None and observed_delta_vis is None:
        inv4_passed = False
        violations.append(
            f"Invariant 4: k_ref={resolved_k_ref} provided but delta_vis is missing."
        )
    else:
        inv4_passed = True

    passed = bool(inv1_passed and inv2_passed and inv3_passed and inv4_passed)
    return {
        "passed": passed,
        "mode": mode,
        "tau": effective_tau,
        "violations": violations,
        "invariants": {
            "invariant_1": {
                "passed": inv1_passed,
                "in_unit_box": in_unit_box,
                "span": float(span),
                "max_displacement": float(max_disp),
                "tau": effective_tau,
            },
            "invariant_2": {
                "passed": inv2_passed,
                "r_base": float(r_base),
                "indiv_min_violations": int(indiv_min_violations),
                "indiv_max_violations": int(indiv_max_violations),
                "median_area": float(cur_med_area),
                "median_area_required": float(med_lb),
                "median_area_ref": float(ref_med_area),
                "median_area_target": float(star_med_area),
                "total_area": float(cur_sum_area),
                "total_area_required": float(sum_lb),
                "total_area_ref": float(ref_sum_area),
                "total_area_target": float(star_sum_area),
                "min_radius_ratio_to_target": (
                    float(np.min(cur_r_f / np.maximum(r_star_f, 1e-15)))
                    if len(face_indices) else 1.0
                ),
                "min_vertex_distance": float(d_min_cur) if math.isfinite(d_min_cur) else None,
                "min_vertex_distance_required": float(d_v_min) if math.isfinite(d_v_min) else None,
            },
            "invariant_3": {
                "passed": inv3_passed,
                "node_ids_match": node_ids_match,
                "finite_coords": finite_coords,
                "edge_count_match": edge_count_match,
                "edge_id_mismatch_count": int(edge_id_mismatch_count),
                "membership_mismatch_count": int(membership_mismatch_count),
                "invalid_face_count": int(invalid_face_count),
                "self_intersection_count": int(self_intersection_count),
                "non_ccw_face_count": int(non_ccw_face_count),
                "overlap_violation_count": int(overlap_violations),
            },
            "invariant_4": {
                "passed": inv4_passed,
                "k_ref": resolved_k_ref,
                "expected_delta_vis": expected_delta_vis,
                "observed_delta_vis": (
                    float(observed_delta_vis) if observed_delta_vis is not None else None
                ),
            },
        },
    }


# ---------------------------------------------------------------------------
# 3. Triple Geometric Lower Bound Theorem & 3-Regime Classification (§2.3)
# ---------------------------------------------------------------------------

def _exact_max_clique(adj: list[set[int]]) -> list[int]:
    """Exact maximum clique via pivoted Bron-Kerbosch with branch-and-bound pruning."""
    n = len(adj)
    if n == 0:
        return []
    best: list[int] = []

    def bk(r_list: list[int], p_set: set[int], x_set: set[int]) -> None:
        nonlocal best
        if len(r_list) + len(p_set) <= len(best):
            return
        if not p_set and not x_set:
            if len(r_list) > len(best):
                best = sorted(r_list)
            return
        if not p_set:
            return
        pivot = max(p_set | x_set, key=lambda v: len(p_set & adj[v]))
        candidates = sorted(p_set - adj[pivot], key=lambda v: (-len(p_set & adj[v]), v))
        for v in candidates:
            if len(r_list) + len(p_set) <= len(best):
                return
            r_list.append(v)
            bk(r_list, p_set & adj[v], x_set & adj[v])
            r_list.pop()
            p_set.remove(v)
            x_set.add(v)

    bk([], set(range(n)), set())
    return best


def compute_triple_geometric_bounds(
    data: dict[str, Any],
    *,
    rho_theta: float = DEFAULT_RHO_THETA,
    rho_min: float = DEFAULT_RHO_MIN,
    clique_exact_max_edges: int = 200,
    clique_exact_max_overlaps: int = 1500,
    overlaps: Sequence[tuple[int, int]] | None = None,
) -> dict[str, Any]:
    """Compute Proposition 1 triple geometric lower bounds and classify Regime I / II / III.

    Returns:
      - k_ang: unconditional simple-polygon angular pigeonhole bound K_ang(H; rho_theta)
      - k_ang_regular: regular-polygon reference bound K_ang(H; rho_theta=1.0)
      - k_pack: current unit-canvas area packing bound K_pack(P)
      - k_pack_min: topology-only minimum readable area packing floor ceil(sum rho_min^2 A_f*)
      - k_pack_target: target readable area packing bound ceil(sum A_f*)
      - omega_sh_conv: convex-drawing shared-3-vertex clique bound omega(C_sh)
      - omega_0: current overlap-graph clique lower bound omega(C(P))
      - simple_lower_bound: max(k_ang, k_pack_min)
      - convex_lower_bound: max(omega_sh_conv, k_ang, k_pack_min)
      - regime: 'Regime I' | 'Regime II' | 'Regime III'
    """
    if not (0.0 < rho_theta <= 1.0):
        raise ValueError(f"rho_theta must lie in (0, 1], got {rho_theta!r}.")

    norm_data = _resolve_canvas_data(data, normalize_canvas="auto")
    scales = compute_target_face_scales(norm_data)
    face_indices = scales["face_indices"]
    k_per_edge = scales["k_per_edge"]
    n_faces = len(face_indices)

    if n_faces == 0:
        return {
            "n_faces": 0,
            "k_ang": 0,
            "k_ang_regular": 0,
            "rho_theta": float(rho_theta),
            "bottleneck_vertex_id": None,
            "max_face_degree": 0,
            "top_angular_hubs": [],
            "k_pack": 0,
            "k_pack_min": 0,
            "k_pack_target": 0,
            "total_current_area": 0.0,
            "total_target_area": 0.0,
            "omega_sh_conv": 0,
            "omega_sh_pair_count": 0,
            "omega_sh_is_exact": True,
            "omega_sh_witness": [],
            "omega_0": 0,
            "simple_lower_bound": 0,
            "convex_lower_bound": 0,
            "regime": "Regime III",
        }

    # 1. Angular pigeonhole bound K_ang(H; theta_min)
    face_set = set(face_indices)
    node_faces: dict[Any, list[int]] = {node["id"]: [] for node in norm_data.get("nodes", ())}
    for fidx in face_indices:
        for nid in set(norm_data["hyperedges"][fidx].get("nodes", ())):
            if nid in node_faces:
                node_faces[nid].append(fidx)

    hub_rows = []
    for nid, inc_faces in node_faces.items():
        if not inc_faces:
            continue
        ang_reg_sum = sum((1.0 - 2.0 / float(k_per_edge[f])) * math.pi for f in inc_faces)
        ang_min_sum = float(rho_theta) * ang_reg_sum
        k_v = int(math.ceil(ang_min_sum / (2.0 * math.pi) - 1e-12))
        k_v_reg = int(math.ceil(ang_reg_sum / (2.0 * math.pi) - 1e-12))
        hub_rows.append({
            "node_id": nid,
            "face_degree": len(inc_faces),
            "k_ang": max(1, k_v),
            "k_ang_regular": max(1, k_v_reg),
            "angle_sum_rad": float(ang_min_sum),
            "angle_sum_regular_rad": float(ang_reg_sum),
        })

    hub_rows.sort(key=lambda r: (-r["k_ang"], -r["angle_sum_rad"], -r["face_degree"]))
    k_ang = max((r["k_ang"] for r in hub_rows), default=1)
    k_ang_regular = max((r["k_ang_regular"] for r in hub_rows), default=1)
    bottleneck_vid = hub_rows[0]["node_id"] if hub_rows else None
    max_face_deg = max((r["face_degree"] for r in hub_rows), default=0)

    # 2. Area packing lower bound K_pack(P) on unit canvas A(U) = 1.0
    norm_xy = _node_coords_dict(norm_data)
    total_cur_area = sum(
        _reference_face_area(norm_xy, norm_data["hyperedges"][fidx]) for fidx in face_indices
    )
    total_target_area = float(scales["area_star_faces"].sum())
    total_min_area = float((rho_min ** 2) * total_target_area)

    k_pack_cur = int(math.ceil(total_cur_area - 1e-12)) if total_cur_area > AREA_TOLERANCE else 1
    k_pack_min = int(math.ceil(total_min_area - 1e-12)) if total_min_area > AREA_TOLERANCE else 1
    k_pack_target = int(math.ceil(total_target_area - 1e-12)) if total_target_area > AREA_TOLERANCE else 1

    # 3. Convex shared-3-vertex clique bound omega_sh^conv(H)
    fidx_to_pos = {fidx: pos for pos, fidx in enumerate(face_indices)}
    shared_pair_counts: dict[tuple[int, int], int] = {}
    for inc_faces in node_faces.values():
        m = len(inc_faces)
        if m < 2:
            continue
        pos_list = sorted(fidx_to_pos[f] for f in inc_faces)
        for i in range(m):
            pi = pos_list[i]
            for j in range(i + 1, m):
                key = (pi, pos_list[j])
                shared_pair_counts[key] = shared_pair_counts.get(key, 0) + 1

    c_sh_adj: list[set[int]] = [set() for _ in range(n_faces)]
    c_sh_pairs = 0
    for (pi, pj), cnt in shared_pair_counts.items():
        if cnt >= 3:
            c_sh_adj[pi].add(pj)
            c_sh_adj[pj].add(pi)
            c_sh_pairs += 1

    if c_sh_pairs == 0:
        omega_sh_witness_pos = [0]
        omega_sh_is_exact = True
    elif n_faces <= clique_exact_max_edges and c_sh_pairs <= clique_exact_max_overlaps:
        omega_sh_witness_pos = _exact_max_clique(c_sh_adj)
        omega_sh_is_exact = True
    else:
        omega_sh_witness_pos = clique_witness(c_sh_adj, n_faces)
        omega_sh_is_exact = False
    omega_sh_conv = len(omega_sh_witness_pos)
    omega_sh_witness = [face_indices[pos] for pos in omega_sh_witness_pos]

    # 4. Current overlap-graph clique lower bound omega_0
    ov_pairs = extract_overlaps_independent(norm_data) if overlaps is None else overlaps
    ov_adj: list[set[int]] = [set() for _ in range(n_faces)]
    ov_in_faces = 0
    for a, b in ov_pairs:
        if a in face_set and b in face_set:
            pa, pb = fidx_to_pos[a], fidx_to_pos[b]
            ov_adj[pa].add(pb)
            ov_adj[pb].add(pa)
            ov_in_faces += 1
    if ov_in_faces == 0:
        omega_0 = 1
    elif n_faces <= clique_exact_max_edges and ov_in_faces <= clique_exact_max_overlaps:
        omega_0 = len(_exact_max_clique(ov_adj))
    else:
        omega_0 = len(clique_witness(ov_adj, n_faces))

    simple_lb = max(k_ang, k_pack_min)
    convex_lb = max(omega_sh_conv, k_ang, k_pack_min)

    # 5. Analytical 3-regime classification (§2.3)
    if k_ang_regular >= 8 or (k_ang >= 6 and k_ang >= 0.35 * max(1, omega_0)):
        regime = "Regime II"
    elif omega_0 >= 6 and omega_0 >= 2.0 * max(1, convex_lb):
        regime = "Regime I"
    else:
        regime = "Regime III"

    return {
        "n_faces": int(n_faces),
        "k_ang": int(k_ang),
        "k_ang_regular": int(k_ang_regular),
        "rho_theta": float(rho_theta),
        "bottleneck_vertex_id": bottleneck_vid,
        "max_face_degree": int(max_face_deg),
        "top_angular_hubs": hub_rows[:5],
        "k_pack": int(k_pack_cur),
        "k_pack_min": int(k_pack_min),
        "k_pack_target": int(k_pack_target),
        "total_current_area": float(total_cur_area),
        "total_target_area": float(total_target_area),
        "omega_sh_conv": int(omega_sh_conv),
        "omega_sh_pair_count": int(c_sh_pairs),
        "omega_sh_is_exact": bool(omega_sh_is_exact),
        "omega_sh_witness": omega_sh_witness,
        "omega_0": int(omega_0),
        "simple_lower_bound": int(simple_lb),
        "convex_lower_bound": int(convex_lb),
        "regime": regime,
    }


# ---------------------------------------------------------------------------
# 4. Vectorized Segment Crossings & Six Anti-Clumping Readability Metrics (§4.2)
# ---------------------------------------------------------------------------

def _extract_face_rings_xy(
    data: dict[str, Any],
) -> list[tuple[int, list[Any], np.ndarray, Polygon]]:
    """Extract valid faces with vertex IDs, Nx2 float64 ring coords, and Shapely Polygon."""
    xy = _node_coords_dict(data)
    out: list[tuple[int, list[Any], np.ndarray, Polygon]] = []
    for idx, edge in enumerate(data.get("hyperedges", ())):
        ring_ids = _dedup_ring_ids(edge.get("nodes", ()))
        if len(ring_ids) < 3 or len(set(ring_ids)) < 3:
            continue
        pts = np.array([xy[nid] for nid in ring_ids], dtype=np.float64)
        poly = Polygon(pts)
        area_check = float(poly.area) if poly.is_valid else float(poly.buffer(0).area)
        if area_check > _FACE_POS_AREA_EPS:
            out.append((idx, ring_ids, pts, poly))
    return out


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
    skip_endpoint_touch: bool = True,
) -> np.ndarray:
    """Vectorized strict/T-junction non-parallel segment crossing predicate.

    Excludes parallel/collinear overlaps and (when skip_endpoint_touch=True)
    endpoint-to-endpoint touches (t in {0, 1} and u in {0, 1}).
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


def _build_segment_arrays_from_rings(
    rings_pts: list[np.ndarray],
    face_eids: list[int],
    rings_node_ids: list[list[Any]] | None = None,
) -> dict[str, Any]:
    """Flatten polygon boundary segments into contiguous arrays for STRtree + numpy."""
    seg_x0: list[np.ndarray] = []
    seg_y0: list[np.ndarray] = []
    seg_x1: list[np.ndarray] = []
    seg_y1: list[np.ndarray] = []
    seg_face_pos: list[np.ndarray] = []
    seg_eid: list[np.ndarray] = []
    seg_u: list[Any] = []
    seg_v: list[Any] = []
    offsets = [0]

    for pos, (eid, pts) in enumerate(zip(face_eids, rings_pts, strict=True)):
        k = len(pts)
        nxt = np.roll(pts, -1, axis=0)
        seg_x0.append(pts[:, 0])
        seg_y0.append(pts[:, 1])
        seg_x1.append(nxt[:, 0])
        seg_y1.append(nxt[:, 1])
        seg_face_pos.append(np.full(k, pos, dtype=np.int64))
        seg_eid.append(np.full(k, eid, dtype=np.int64))
        if rings_node_ids is not None:
            rids = rings_node_ids[pos]
            seg_u.extend(rids)
            seg_v.extend(rids[1:] + rids[:1])
        offsets.append(offsets[-1] + k)

    if not seg_x0:
        empty_f = np.empty(0, dtype=np.float64)
        empty_i = np.empty(0, dtype=np.int64)
        return {
            "x0": empty_f, "y0": empty_f, "x1": empty_f, "y1": empty_f,
            "face_pos": empty_i, "eid": empty_i, "offsets": np.array([0], dtype=np.int64),
            "u_ids": [], "v_ids": [],
        }
    return {
        "x0": np.concatenate(seg_x0),
        "y0": np.concatenate(seg_y0),
        "x1": np.concatenate(seg_x1),
        "y1": np.concatenate(seg_y1),
        "face_pos": np.concatenate(seg_face_pos),
        "eid": np.concatenate(seg_eid),
        "offsets": np.asarray(offsets, dtype=np.int64),
        "u_ids": seg_u,
        "v_ids": seg_v,
    }


def _query_segment_crossings_strtree(
    segs: dict[str, Any],
    *,
    face_layers: np.ndarray | None = None,
    check_shared_node_ids: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """Return arrays (seg_i, seg_j) of crossing segment pairs with eid[seg_i] < eid[seg_j]."""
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

    if check_shared_node_ids and segs["u_ids"]:
        u_ids = segs["u_ids"]
        v_ids = segs["v_ids"]
        fpos = segs["face_pos"]
        if face_layers is None:
            # 2D: always exclude pairs sharing a vertex ID.
            non_shared = np.fromiter(
                (
                    u_ids[i] != u_ids[j]
                    and u_ids[i] != v_ids[j]
                    and v_ids[i] != u_ids[j]
                    and v_ids[i] != v_ids[j]
                    for i, j in zip(left.tolist(), right.tolist(), strict=True)
                ),
                dtype=bool,
                count=len(left),
            )
        else:
            # 2.5D: only same-layer pairs share a projected vertex endpoint.
            same_z = face_layers[fpos[left]] == face_layers[fpos[right]]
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
        skip_endpoint_touch=True,
    )
    return left[hits].astype(np.int64, copy=False), right[hits].astype(np.int64, copy=False)


def count_2d_contour_crossings(
    data: dict[str, Any],
    *,
    normalize_canvas: str | bool = "auto",
) -> dict[str, Any]:
    """Count exact 2D polygon boundary contour crossings X_2D (excluding shared endpoints)."""
    canvas_data = _resolve_canvas_data(data, normalize_canvas=normalize_canvas)
    faces = _extract_face_rings_xy(canvas_data)
    if len(faces) < 2:
        return {"contour_crossings_2d": 0, "valid_face_count": len(faces)}
    segs = _build_segment_arrays_from_rings(
        [pts for _, _, pts, _ in faces],
        [eid for eid, _, _, _ in faces],
        [rids for _, rids, _, _ in faces],
    )
    si, _ = _query_segment_crossings_strtree(segs, face_layers=None, check_shared_node_ids=True)
    return {"contour_crossings_2d": int(len(si)), "valid_face_count": len(faces)}


def _project_ring_points(
    pts: np.ndarray,
    height: float,
    a: float,
    b: float,
    d: float,
    e: float,
    z_step: float,
) -> np.ndarray:
    out = np.empty_like(pts)
    out[:, 0] = a * pts[:, 0] + b * pts[:, 1]
    out[:, 1] = d * pts[:, 0] + e * pts[:, 1] + float(height) * z_step
    return out


def count_25d_contour_crossings(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    layer_heights: Sequence[float] | np.ndarray | None = None,
    *,
    delta_vis: float | None = None,
    w_vis: int = DEFAULT_W_VIS,
    azimuths: Sequence[float] = PROJ_AZIMUTHS,
    elevation: float = PROJ_ELEVATION,
    normalize_canvas: str | bool = "auto",
) -> dict[str, Any]:
    """Count 4-azimuth 2.5D screen contour crossings X_2.5D and window crossings X_2.5D,w."""
    if not azimuths:
        raise ValueError("azimuths must be non-empty.")
    if w_vis < 1:
        raise ValueError("w_vis must be >= 1.")

    canvas_data = _resolve_canvas_data(data, normalize_canvas=normalize_canvas)
    z = extract_layers(canvas_data, layers)
    z_step_ratio = Z_STEP_RATIO if delta_vis is None else float(delta_vis)
    faces = _extract_face_rings_xy(canvas_data)
    if len(faces) < 2:
        return {
            "contour_crossings_25d": 0.0,
            "contour_crossings_25d_window": 0.0,
            "contour_crossings_25d_by_azimuth": {float(az): 0 for az in azimuths},
            "contour_crossings_25d_window_by_azimuth": {float(az): 0 for az in azimuths},
            "w_vis": int(w_vis),
            "delta_vis": float(z_step_ratio),
        }

    k_req = int(z.max()) + 1
    if layer_heights is None:
        heights = np.arange(k_req, dtype=np.float64)
    else:
        heights = np.asarray(layer_heights, dtype=np.float64)
        if heights.ndim != 1 or len(heights) < k_req or not np.all(np.isfinite(heights)):
            raise ValueError("Invalid layer_heights.")

    face_eids = [eid for eid, _, _, _ in faces]
    face_rids = [rids for _, rids, _, _ in faces]
    face_layers = np.array([int(z[eid]) for eid in face_eids], dtype=np.int64)
    face_heights = np.array([float(heights[int(z[eid])]) for eid in face_eids], dtype=np.float64)

    all_by_az: dict[float, int] = {}
    win_by_az: dict[float, int] = {}
    for az in azimuths:
        a, b, d, e, z_step = projection_matrix(az, elevation, z_step_ratio)
        proj_rings = [
            _project_ring_points(pts, face_heights[pos], a, b, d, e, z_step)
            for pos, (_, _, pts, _) in enumerate(faces)
        ]
        segs = _build_segment_arrays_from_rings(proj_rings, face_eids, face_rids)
        si, sj = _query_segment_crossings_strtree(
            segs, face_layers=face_layers, check_shared_node_ids=True,
        )
        az_key = float(az)
        all_by_az[az_key] = int(len(si))
        if len(si):
            dz = np.abs(face_layers[segs["face_pos"][si]] - face_layers[segs["face_pos"][sj]])
            win_by_az[az_key] = int(np.count_nonzero((dz >= 1) & (dz <= w_vis)))
        else:
            win_by_az[az_key] = 0

    n_az = float(len(azimuths))
    return {
        "contour_crossings_25d": float(sum(all_by_az.values()) / n_az),
        "contour_crossings_25d_window": float(sum(win_by_az.values()) / n_az),
        "contour_crossings_25d_by_azimuth": all_by_az,
        "contour_crossings_25d_window_by_azimuth": win_by_az,
        "w_vis": int(w_vis),
        "delta_vis": float(z_step_ratio),
    }


def compute_canvas_coverage_metrics(
    data: dict[str, Any],
    *,
    grid_n: int = DEFAULT_GRID_N,
    raster_res: int = DEFAULT_RASTER_RES,
    normalize_canvas: str | bool = "auto",
) -> dict[str, Any]:
    """Compute raster canvas coverage Cov_canvas, 16x16 empty-cell ratio, and top-15% concentration."""
    if grid_n < 1 or raster_res < 1:
        raise ValueError("grid_n and raster_res must be >= 1.")
    canvas_data = _resolve_canvas_data(data, normalize_canvas=normalize_canvas)
    faces = _extract_face_rings_xy(canvas_data)
    if not faces:
        return {
            "canvas_coverage_ratio": 0.0,
            "empty_cell_ratio_16x16": 1.0,
            "top15_area_face_concentration": 0.0,
            "grid_n": int(grid_n),
            "raster_res": int(raster_res),
        }

    covered = np.zeros((raster_res, raster_res), dtype=bool)
    centers_1d = (np.arange(raster_res, dtype=np.float64) + 0.5) / float(raster_res)
    cell_counts = np.zeros((grid_n, grid_n), dtype=np.int64)

    for _, _, _, poly in faces:
        geom = poly if poly.is_valid else poly.buffer(0)
        if geom is None or geom.is_empty:
            continue
        x0, y0, x1, y1 = geom.bounds
        ix0 = max(0, int(math.floor(x0 * raster_res)))
        ix1 = min(raster_res - 1, int(math.floor(x1 * raster_res)))
        iy0 = max(0, int(math.floor(y0 * raster_res)))
        iy1 = min(raster_res - 1, int(math.floor(y1 * raster_res)))
        if ix0 <= ix1 and iy0 <= iy1:
            gx = centers_1d[ix0:ix1 + 1][None, :]
            gy = centers_1d[iy0:iy1 + 1][:, None]
            covered[iy0:iy1 + 1, ix0:ix1 + 1] |= contains_xy(geom, gx, gy)

        c = geom.centroid
        gx_idx = min(grid_n - 1, max(0, int(math.floor(float(c.x) * grid_n))))
        gy_idx = min(grid_n - 1, max(0, int(math.floor(float(c.y) * grid_n))))
        cell_counts[gy_idx, gx_idx] += 1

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

    return {
        "canvas_coverage_ratio": float(covered.mean()),
        "empty_cell_ratio_16x16": float(empty_ratio),
        "top15_area_face_concentration": float(top15_conc),
        "grid_n": int(grid_n),
        "raster_res": int(raster_res),
    }


def _polygon_interior_angles_deg(pts: np.ndarray) -> np.ndarray:
    """Compute exact interior angles (in degrees, in (0, 360]) for a simple polygon ring."""
    ring = pts if _signed_area_xy(pts) >= 0.0 else pts[::-1]
    prev_v = np.roll(ring, 1, axis=0) - ring
    next_v = np.roll(ring, -1, axis=0) - ring
    cross = next_v[:, 0] * prev_v[:, 1] - next_v[:, 1] * prev_v[:, 0]
    dot = next_v[:, 0] * prev_v[:, 0] + next_v[:, 1] * prev_v[:, 1]
    angles = np.arctan2(cross, dot)
    angles = np.where(angles <= 0.0, angles + 2.0 * math.pi, angles)
    return np.degrees(angles)


def compute_shape_quality_metrics(
    data: dict[str, Any],
    *,
    figure_width_pt: float = DEFAULT_FIGURE_WIDTH_PT,
    stroke_width_pt: float = DEFAULT_STROKE_WIDTH_PT,
    normalize_canvas: str | bool = "auto",
) -> dict[str, Any]:
    """Compute 113pt radius/coalescence metrics and polygon shape quality (non-convex, p10 angle, Solidity, Iso)."""
    canvas_data = _resolve_canvas_data(data, normalize_canvas=normalize_canvas)
    faces = _extract_face_rings_xy(canvas_data)
    if not faces:
        return {
            "median_radius_pt": 0.0,
            "p10_radius_pt": 0.0,
            "stroke_coalescence_ratio": 0.0,
            "coalesced_face_ratio": 0.0,
            "non_convex_ratio": 0.0,
            "min_angle_p10_deg": 0.0,
            "min_angle_median_deg": 0.0,
            "mean_solidity": 1.0,
            "iso_mean": 1.0,
            "iso_median": 1.0,
            "self_intersection_count": 0,
            "figure_width_pt": float(figure_width_pt),
            "stroke_width_pt": float(stroke_width_pt),
        }

    radii_pt: list[float] = []
    min_angles_deg: list[float] = []
    solidities: list[float] = []
    isos: list[float] = []
    non_convex_count = 0
    self_inter_count = 0

    for _, _, pts, poly in faces:
        is_valid_simple = bool(poly.is_valid and not poly.is_empty and poly.exterior.is_simple)
        if not is_valid_simple:
            self_inter_count += 1
        geom = poly if is_valid_simple else poly.buffer(0)
        area = float(geom.area) if geom is not None and not geom.is_empty else 0.0
        r_eq = math.sqrt(max(0.0, area) / math.pi)
        radii_pt.append(r_eq * float(figure_width_pt))

        hull_area = float(geom.convex_hull.area) if geom is not None and not geom.is_empty else 0.0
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

    r_arr = np.asarray(radii_pt, dtype=np.float64)
    ang_arr = np.asarray(min_angles_deg, dtype=np.float64)
    med_r_pt = float(np.median(r_arr))
    p10_r_pt = float(np.percentile(r_arr, 10))
    return {
        "median_radius_pt": med_r_pt,
        "p10_radius_pt": p10_r_pt,
        "stroke_coalescence_ratio": float(med_r_pt / float(stroke_width_pt)),
        "coalesced_face_ratio": float(np.mean(r_arr < 2.0 * float(stroke_width_pt))),
        "non_convex_ratio": float(non_convex_count / len(faces)),
        "min_angle_p10_deg": float(np.percentile(ang_arr, 10)),
        "min_angle_median_deg": float(np.median(ang_arr)),
        "mean_solidity": float(np.mean(solidities)),
        "iso_mean": float(np.mean(isos)) if isos else 1.0,
        "iso_median": float(np.median(isos)) if isos else 1.0,
        "self_intersection_count": int(self_inter_count),
        "figure_width_pt": float(figure_width_pt),
        "stroke_width_pt": float(stroke_width_pt),
    }


def compute_same_layer_clearance_and_ink(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    layer_heights: Sequence[float] | np.ndarray | None = None,
    *,
    delta_vis: float | None = None,
    azimuths: Sequence[float] = PROJ_AZIMUTHS,
    elevation: float = PROJ_ELEVATION,
    normalize_canvas: str | bool = "auto",
) -> dict[str, Any]:
    """Compute median same-layer non-sharing clearance d_clr,med^same and pillar-to-contour ink ratio."""
    canvas_data = _resolve_canvas_data(data, normalize_canvas=normalize_canvas)
    z = extract_layers(canvas_data, layers)
    z_step_ratio = Z_STEP_RATIO if delta_vis is None else float(delta_vis)
    faces = _extract_face_rings_xy(canvas_data)
    if not faces:
        return {
            "same_layer_min_clearance_median": None,
            "same_layer_min_clearance_p10": None,
            "same_layer_clearance_sample_count": 0,
            "pillar_ink_length": 0.0,
            "contour_ink_length": 0.0,
            "pillar_to_contour_ink_ratio": 0.0,
        }

    # Group faces by integer layer and measure nearest non-sharing same-layer polygon distance.
    node_sets = {eid: frozenset(rids) for eid, rids, _, _ in faces}
    by_layer: dict[int, list[tuple[int, Polygon, tuple[float, float, float, float]]]] = {}
    for eid, _, _, poly in faces:
        geom = poly if poly.is_valid else poly.buffer(0)
        if geom is None or geom.is_empty:
            continue
        by_layer.setdefault(int(z[eid]), []).append((eid, geom, geom.bounds))

    clearances: list[float] = []
    for layer_items in by_layer.values():
        m = len(layer_items)
        if m < 2:
            continue
        bounds = np.array([item[2] for item in layer_items], dtype=np.float64)
        eids = [item[0] for item in layer_items]
        geoms = [item[1] for item in layer_items]
        # Pairwise axis-aligned BBox lower-bound distance matrix.
        dx = np.maximum(0.0, np.maximum(bounds[:, None, 0] - bounds[None, :, 2], bounds[None, :, 0] - bounds[:, None, 2]))
        dy = np.maximum(0.0, np.maximum(bounds[:, None, 1] - bounds[None, :, 3], bounds[None, :, 1] - bounds[:, None, 3]))
        bbox_dist = np.hypot(dx, dy)
        for i in range(m):
            best = math.inf
            ns_i = node_sets[eids[i]]
            order = np.argsort(bbox_dist[i])
            for j in order.tolist():
                if j == i:
                    continue
                if bbox_dist[i, j] >= best:
                    break
                if ns_i & node_sets[eids[j]]:
                    continue
                dist = float(geoms[i].distance(geoms[j]))
                if dist < best:
                    best = dist
                    if best <= 0.0:
                        break
            if math.isfinite(best):
                clearances.append(best)

    # Pillar-to-contour ink length ratio across the 4 oblique azimuths.
    k_req = int(z.max()) + 1 if len(z) else 0
    heights = (
        np.arange(k_req, dtype=np.float64)
        if layer_heights is None
        else np.asarray(layer_heights, dtype=np.float64)
    )
    b_phys = compute_physical_pillar_length(canvas_data, z, heights if len(heights) else None)
    pitch = math.radians(elevation)
    z_step = math.cos(pitch) * z_step_ratio
    pillar_ink = float(b_phys * z_step)

    contour_inks: list[float] = []
    for az in azimuths:
        a, b, d, e, _ = projection_matrix(az, elevation, z_step_ratio)
        az_len = 0.0
        for _, _, pts, _ in faces:
            proj = _project_ring_points(pts, 0.0, a, b, d, e, z_step)
            az_len += float(np.sum(np.linalg.norm(np.roll(proj, -1, axis=0) - proj, axis=1)))
        contour_inks.append(az_len)
    contour_ink = float(np.mean(contour_inks)) if contour_inks else 0.0
    ink_ratio = (pillar_ink / contour_ink) if contour_ink > 0.0 else 0.0

    return {
        "same_layer_min_clearance_median": (
            float(np.median(clearances)) if clearances else None
        ),
        "same_layer_min_clearance_p10": (
            float(np.percentile(clearances, 10)) if clearances else None
        ),
        "same_layer_clearance_sample_count": int(len(clearances)),
        "pillar_ink_length": float(pillar_ink),
        "contour_ink_length": float(contour_ink),
        "pillar_to_contour_ink_ratio": float(ink_ratio),
    }


def evaluate_readability_metrics(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    layer_heights: Sequence[float] | np.ndarray | None = None,
    *,
    delta_vis: float | None = None,
    ref_data: dict[str, Any] | None = None,
    w_vis: int = DEFAULT_W_VIS,
    figure_width_pt: float = DEFAULT_FIGURE_WIDTH_PT,
    stroke_width_pt: float = DEFAULT_STROKE_WIDTH_PT,
    grid_n: int = DEFAULT_GRID_N,
    raster_res: int = DEFAULT_RASTER_RES,
    azimuths: Sequence[float] = PROJ_AZIMUTHS,
    elevation: float = PROJ_ELEVATION,
    normalize_canvas: str | bool = "auto",
    include_visibility: bool = False,
) -> dict[str, Any]:
    """Compute all 6 anti-clumping perceptual readability metrics from §4.2."""
    canvas_data = _resolve_canvas_data(data, normalize_canvas=normalize_canvas)
    z = extract_layers(canvas_data, layers)
    z_step_ratio = Z_STEP_RATIO if delta_vis is None else float(delta_vis)

    m_2d = count_2d_contour_crossings(canvas_data, normalize_canvas="never")
    m_25d = count_25d_contour_crossings(
        canvas_data, z, layer_heights,
        delta_vis=z_step_ratio, w_vis=w_vis,
        azimuths=azimuths, elevation=elevation, normalize_canvas="never",
    )
    m_cov = compute_canvas_coverage_metrics(
        canvas_data, grid_n=grid_n, raster_res=raster_res, normalize_canvas="never",
    )
    m_shape = compute_shape_quality_metrics(
        canvas_data, figure_width_pt=figure_width_pt, stroke_width_pt=stroke_width_pt,
        normalize_canvas="never",
    )
    m_clr = compute_same_layer_clearance_and_ink(
        canvas_data, z, layer_heights,
        delta_vis=z_step_ratio, azimuths=azimuths, elevation=elevation,
        normalize_canvas="never",
    )

    result: dict[str, Any] = {
        # (1) 2D contour crossings
        "contour_crossings_2d": m_2d["contour_crossings_2d"],
        # (2) 2.5D 4-azimuth screen contour crossings (all & w-layer window)
        "contour_crossings_25d": m_25d["contour_crossings_25d"],
        "contour_crossings_25d_window": m_25d["contour_crossings_25d_window"],
        "contour_crossings_25d_by_azimuth": m_25d["contour_crossings_25d_by_azimuth"],
        "contour_crossings_25d_window_by_azimuth": m_25d["contour_crossings_25d_window_by_azimuth"],
        # (3) Effective canvas coverage & spatial uniformity
        "canvas_coverage_ratio": m_cov["canvas_coverage_ratio"],
        "empty_cell_ratio_16x16": m_cov["empty_cell_ratio_16x16"],
        "top15_area_face_concentration": m_cov["top15_area_face_concentration"],
        # (4) 113pt print-width equivalent radius & stroke coalescence
        "median_radius_pt": m_shape["median_radius_pt"],
        "p10_radius_pt": m_shape["p10_radius_pt"],
        "stroke_coalescence_ratio": m_shape["stroke_coalescence_ratio"],
        "coalesced_face_ratio": m_shape["coalesced_face_ratio"],
        # (5) Shape quality
        "non_convex_ratio": m_shape["non_convex_ratio"],
        "min_angle_p10_deg": m_shape["min_angle_p10_deg"],
        "min_angle_median_deg": m_shape["min_angle_median_deg"],
        "mean_solidity": m_shape["mean_solidity"],
        "iso_mean": m_shape["iso_mean"],
        "iso_median": m_shape["iso_median"],
        "self_intersection_count": m_shape["self_intersection_count"],
        # (6) Same-layer min clearance & pillar-to-contour ink ratio
        "same_layer_min_clearance_median": m_clr["same_layer_min_clearance_median"],
        "same_layer_min_clearance_p10": m_clr["same_layer_min_clearance_p10"],
        "same_layer_clearance_sample_count": m_clr["same_layer_clearance_sample_count"],
        "pillar_ink_length": m_clr["pillar_ink_length"],
        "contour_ink_length": m_clr["contour_ink_length"],
        "pillar_to_contour_ink_ratio": m_clr["pillar_to_contour_ink_ratio"],
        # Metadata
        "valid_face_count": m_2d["valid_face_count"],
        "w_vis": int(w_vis),
        "delta_vis": float(z_step_ratio),
    }

    if ref_data is not None:
        ref_2d = count_2d_contour_crossings(ref_data, normalize_canvas="auto")["contour_crossings_2d"]
        result["contour_crossings_2d_ref"] = int(ref_2d)
        result["contour_crossings_2d_reduction_pct"] = (
            100.0 * float(ref_2d - result["contour_crossings_2d"]) / float(ref_2d)
            if ref_2d > 0
            else 0.0
        )

    if include_visibility:
        result["visibility"] = evaluate_visibility(
            canvas_data, z, layer_heights,
            azimuths=azimuths, elevation=elevation, z_step_ratio=z_step_ratio,
        )
    return result


# ---------------------------------------------------------------------------
# 5. Windowed 4-Azimuth Contour-Crossing Table T_{ij}(d) & SearchInputV4 (§2.4 SP3)
# ---------------------------------------------------------------------------

def _batch_count_face_pair_crossings(
    pair_u: np.ndarray,
    pair_v: np.ndarray,
    segs_x0: np.ndarray,
    segs_y0: np.ndarray,
    segs_x1: np.ndarray,
    segs_y1: np.ndarray,
    seg_offsets: np.ndarray,
    seg_counts: np.ndarray,
    y_shift_u: float,
) -> np.ndarray:
    """Vectorized contour segment crossing counts between shifted face u (+y_shift_u) and face v."""
    n_pairs = len(pair_u)
    counts = np.zeros(n_pairs, dtype=np.int32)
    if n_pairs == 0:
        return counts

    for start in range(0, n_pairs, _CHUNK_PAIRS):
        stop = min(n_pairs, start + _CHUNK_PAIRS)
        pu = pair_u[start:stop]
        pv = pair_v[start:stop]
        ku = seg_counts[pu]
        kv = seg_counts[pv]
        prod = ku * kv
        total = int(prod.sum())
        if total == 0:
            continue

        # Build flattened index arrays mapping each (u-seg, v-seg) pair to its local pair id.
        local_pid = np.repeat(np.arange(stop - start, dtype=np.int64), prod)
        u_seg_idx = np.empty(total, dtype=np.int64)
        v_seg_idx = np.empty(total, dtype=np.int64)
        cursor = 0
        for lp in range(stop - start):
            n_u = int(ku[lp])
            n_v = int(kv[lp])
            ou = int(seg_offsets[pu[lp]])
            ov = int(seg_offsets[pv[lp]])
            sz = n_u * n_v
            u_seg_idx[cursor:cursor + sz] = np.repeat(np.arange(ou, ou + n_u, dtype=np.int64), n_v)
            v_seg_idx[cursor:cursor + sz] = np.tile(np.arange(ov, ov + n_v, dtype=np.int64), n_u)
            cursor += sz

        ax0 = segs_x0[u_seg_idx]
        ay0 = segs_y0[u_seg_idx] + y_shift_u
        ax1 = segs_x1[u_seg_idx]
        ay1 = segs_y1[u_seg_idx] + y_shift_u
        bx0 = segs_x0[v_seg_idx]
        by0 = segs_y0[v_seg_idx]
        bx1 = segs_x1[v_seg_idx]
        by1 = segs_y1[v_seg_idx]

        # Fast AABB pre-filter before orientation/cross checks.
        aabb = (
            (np.maximum(ax0, ax1) >= np.minimum(bx0, bx1) - _SEG_EPS)
            & (np.maximum(bx0, bx1) >= np.minimum(ax0, ax1) - _SEG_EPS)
            & (np.maximum(ay0, ay1) >= np.minimum(by0, by1) - _SEG_EPS)
            & (np.maximum(by0, by1) >= np.minimum(ay0, ay1) - _SEG_EPS)
        )
        if not np.any(aabb):
            continue
        sub = np.flatnonzero(aabb)
        hits = _segments_intersect_vec(
            ax0[sub], ay0[sub], ax1[sub], ay1[sub],
            bx0[sub], by0[sub], bx1[sub], by1[sub],
            skip_endpoint_touch=True,
        )
        if np.any(hits):
            hit_pids = local_pid[sub[hits]]
            counts[start:stop] = np.bincount(hit_pids, minlength=stop - start).astype(np.int32)
    return counts


def compute_window_crossing_table(
    data: dict[str, Any],
    cap: int,
    delta_vis: float,
    w_vis: int = DEFAULT_W_VIS,
    *,
    azimuths: Sequence[float] = PROJ_AZIMUTHS,
    elevation: float = PROJ_ELEVATION,
    normalize_canvas: str | bool = "auto",
) -> dict[str, Any]:
    """Build exact 4-azimuth windowed contour crossing table T_{ij}(d) for SearchInputV4 (proj_mode=0).

    For each unordered face pair (a < b), table[row, d] holds the integer 4-azimuth sum:
        T_{ab}(d) = sum_{theta in Theta} |dPi_theta(P_a, d) cap dPi_theta(P_b, 0)|
    for d in {1, ..., min(w_vis, cap - 1)}, and 0 for d = 0 or d > w_vis.
    By 180-deg reflection symmetry across {45, 135, 225, 315}, T_{ab}(d) == T_{ba}(d)
    depends strictly on d = |z_a - z_b|, matching SearchInputV4 proj_mode=0 identically.
    """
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

    # Accumulate per-pair table rows keyed by canonical edge key (ea * n_edges + eb).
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
        # Only u shifted upward by +d * z_step (d in [1, d_max]) relative to v.
        expanded_boxes = shapely.box(
            bounds[:, 0], bounds[:, 1], bounds[:, 2], bounds[:, 3] + max_shift,
        )
        # tree = base_boxes (v), query = expanded_boxes (u) -> (u, v) where u shifted up hits v.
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
            cnts = _batch_count_face_pair_crossings(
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


def evaluate_window_crossing_penalty(
    table_data: dict[str, Any],
    layers: Sequence[int] | np.ndarray,
    lambda_xing: float = 1.0,
) -> tuple[int, float]:
    """Independently compute raw sum sum_{i<j} T_{ij}(|z_i - z_j|) and 0.25 * lambda_xing * sum."""
    z = np.asarray(layers, dtype=np.int64)
    pair_a = table_data["pair_a"]
    pair_b = table_data["pair_b"]
    table = table_data["table"]
    if len(pair_a) == 0:
        return 0, 0.0
    dz = np.abs(z[pair_a] - z[pair_b])
    valid = dz < table.shape[1]
    if not np.any(valid):
        return 0, 0.0
    rows = np.flatnonzero(valid)
    raw_sum = int(np.sum(table[rows, dz[valid]], dtype=np.int64))
    return raw_sum, float(0.25 * float(lambda_xing) * float(raw_sum))


def inject_crossing_table_into_objective(
    objective: Objective,
    table_data: dict[str, Any],
    lambda_xing: float,
) -> None:
    """Inject T_{ij}(d) directly into solve_layers_compact.Objective for SearchInputV4 (proj_mode=0)."""
    n = objective.problem.n
    pair_a = np.ascontiguousarray(table_data["pair_a"], dtype=np.int64)
    pair_b = np.ascontiguousarray(table_data["pair_b"], dtype=np.int64)
    table = np.ascontiguousarray(table_data["table"], dtype=np.int32)
    cap = int(table_data["cap"])

    objective.proj_weight = float(lambda_xing)
    objective.proj_mode = "4dir"  # Mapped to proj_mode = 0 in NativeSearchV4
    objective.proj_scale = 0.25 * float(lambda_xing)
    objective.proj_cap = cap
    objective.proj_offset = 0
    objective.proj_a = pair_a
    objective.proj_b = pair_b
    objective.proj_table = table
    objective.proj_rows = np.arange(len(pair_a), dtype=np.int64)
    objective.supports_shift_cache = False

    if not len(pair_a):
        objective.proj_adj_offsets = np.zeros(n + 1, dtype=np.int32)
        objective.proj_adj_neighbors = np.empty(0, dtype=np.int32)
        objective.proj_adj_row = np.empty(0, dtype=np.int32)
        objective.proj_adj_is_left = np.empty(0, dtype=np.int32)
        objective._proj_adj_slices = [
            (np.empty(0, dtype=np.int32), np.empty(0, dtype=np.int32), np.empty(0, dtype=np.int32))
            for _ in range(n)
        ]
    else:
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
        objective.proj_adj_offsets = offsets
        objective.proj_adj_neighbors = neighbors
        objective.proj_adj_row = rows
        objective.proj_adj_is_left = is_left
        objective._proj_adj_slices = [
            (
                neighbors[offsets[i]:offsets[i + 1]],
                rows[offsets[i]:offsets[i + 1]],
                is_left[offsets[i]:offsets[i + 1]],
            )
            for i in range(n)
        ]

    for rec in objective._component_records:
        objective._populate_comp_proj_records(rec)


def compute_gap_crossing_density(
    table_data: dict[str, Any],
    layers: Sequence[int] | np.ndarray,
    *,
    num_layers: int | None = None,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Distribute 4-azimuth mean window contour crossings across spanned Z gaps to get x_k."""
    z = np.asarray(layers, dtype=np.int64)
    k_count = (int(z.max()) + 1 if len(z) else 0) if num_layers is None else int(num_layers)
    n_gaps = max(0, k_count - 1)
    if n_gaps == 0 or len(table_data["pair_a"]) == 0:
        empty = np.zeros(n_gaps, dtype=np.float64)
        return empty, empty.copy(), 0.0

    pair_a = table_data["pair_a"]
    pair_b = table_data["pair_b"]
    table = table_data["table"]
    za = z[pair_a]
    zb = z[pair_b]
    dz = np.abs(za - zb)
    valid = (dz >= 1) & (dz < table.shape[1])
    if not np.any(valid):
        zeros = np.zeros(n_gaps, dtype=np.float64)
        return zeros, zeros.copy(), 0.0

    rows = np.flatnonzero(valid)
    cnts = table[rows, dz[valid]]
    nz = np.flatnonzero(cnts > 0)
    if not len(nz):
        zeros = np.zeros(n_gaps, dtype=np.float64)
        return zeros, zeros.copy(), 0.0

    diff = np.zeros(k_count, dtype=np.float64)
    total_mean_xings = 0.0
    for pos in nz.tolist():
        r = int(rows[pos])
        c4 = float(cnts[pos]) * 0.25
        total_mean_xings += c4
        lo = int(min(za[r], zb[r]))
        hi = int(max(za[r], zb[r]))
        per_gap = c4 / float(hi - lo)
        diff[lo] += per_gap
        if hi < k_count:
            diff[hi] -= per_gap

    raw_x = np.maximum(0.0, np.cumsum(diff[:n_gaps], dtype=np.float64))
    mean_x = float(raw_x.mean())
    norm_x = (raw_x / mean_x) if mean_x > 0.0 else np.zeros(n_gaps, dtype=np.float64)
    return raw_x, norm_x, float(total_mean_xings)


def solve_adaptive_z_spacing_with_crossings(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    *,
    delta_vis: float | None = None,
    crossing_table: dict[str, Any] | None = None,
    w_vis: int = DEFAULT_W_VIS,
    delta_min: float = DEFAULT_DELTA_MIN,
    delta_max: float = DEFAULT_DELTA_MAX,
    beta_pil: float = DEFAULT_BETA_PIL,
    beta_reg: float = DEFAULT_BETA_REG,
    eps_c: float = DEFAULT_EPS_C,
    w_occ: float = DEFAULT_CONGESTION_WEIGHTS_V4[0],
    w_pierce: float = DEFAULT_CONGESTION_WEIGHTS_V4[1],
    w_dens: float = DEFAULT_CONGESTION_WEIGHTS_V4[2],
    w_xing: float = DEFAULT_CONGESTION_WEIGHTS_V4[3],
    mu: float = DEFAULT_MU,
    eta: float = DEFAULT_ETA,
    density_mode: str = "area",
    penetration_mode: str = "inclusive",
    azimuths: Sequence[float] = PROJ_AZIMUTHS,
    elevation: float = PROJ_ELEVATION,
    bisect_steps: int = 80,
    newton_iters: int = 30,
    tol: float = 1e-12,
    normalize_canvas: str | bool = "auto",
) -> dict[str, Any]:
    """Solve Stage-3B strongly convex Water-Filling with inter-layer contour crossing density x_k."""
    started_at = time.perf_counter()
    canvas_data = _resolve_canvas_data(data, normalize_canvas=normalize_canvas)
    z = extract_layers(canvas_data, layers)
    z_step_ratio = Z_STEP_RATIO if delta_vis is None else float(delta_vis)
    if len(z) == 0:
        wf = solve_water_filling(
            [], [], delta_min=delta_min, delta_max=delta_max,
            beta_pil=beta_pil, beta_reg=beta_reg, total_height=0.0,
        )
        wf.update(
            num_layers=0, used_layer_count=0, layer_heights=[], delta_h=[],
            occlusion_density=[], piercing_density=[], layer_density=[], crossing_density=[],
            omega_asym_total=0.0, window_crossing_total=0.0, b_uniform=0.0, b_phys=0.0,
            total_seconds=time.perf_counter() - started_at,
        )
        return wf

    k_count = int(z.max()) + 1
    used_layers = int(len(np.unique(z)))
    gap_stats = compute_gap_congestion(
        canvas_data,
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

    if crossing_table is None or crossing_table.get("cap", 0) < k_count:
        tbl = compute_window_crossing_table(
            canvas_data, max(1, k_count), z_step_ratio, w_vis=w_vis,
            azimuths=azimuths, elevation=elevation, normalize_canvas="never",
        )
    else:
        tbl = crossing_table

    raw_x, norm_x, xing_total = compute_gap_crossing_density(tbl, z, num_layers=k_count)
    congestion = (
        float(eps_c)
        + float(w_occ) * gap_stats["occlusion_density"]
        + float(w_pierce) * gap_stats["piercing_density"]
        + float(w_dens) * gap_stats["layer_density"]
        + float(w_xing) * norm_x
    )

    wf = solve_water_filling(
        congestion,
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
    b_uniform = compute_physical_pillar_length(canvas_data, z, None)
    b_phys = compute_physical_pillar_length(canvas_data, z, wf["layer_heights"])
    wf["num_layers"] = k_count
    wf["used_layer_count"] = used_layers
    wf["pillars"] = [int(v) for v in gap_stats["pillars"].tolist()]
    wf["occlusion_density"] = gap_stats["occlusion_density"].tolist()
    wf["piercing_density"] = gap_stats["piercing_density"].tolist()
    wf["layer_density"] = gap_stats["layer_density"].tolist()
    wf["crossing_density"] = norm_x.tolist()
    wf["crossing_raw"] = raw_x.tolist()
    wf["omega_asym_total"] = float(gap_stats["omega_asym_total"])
    wf["window_crossing_total"] = float(xing_total)
    wf["b_uniform"] = float(b_uniform)
    wf["b_phys"] = float(b_phys)
    wf["total_seconds"] = time.perf_counter() - started_at
    return wf


def solve_z_with_canopy_and_crossings(
    data: dict[str, Any],
    *,
    delta_vis: float,
    budget: int = 8000,
    lambda_xing: float = 0.05,
    w_vis: int = DEFAULT_W_VIS,
    seed: int = 0,
    alpha: float = 0.25,
    gamma: float = 0.25,
    lambda_canopy: float = 1.0,
    mu: float = DEFAULT_MU,
    eta: float = DEFAULT_ETA,
    p_def: float = 0.50,
    reg: float = 1e-5,
    layer_cap: int | None = None,
    initial_layers: Sequence[int] | np.ndarray | None = None,
    use_ccs: bool = True,
    optimize_free_edges: bool | None = None,
    penetration_mode: str = "inclusive",
    backend: str = "auto",
    native_library: Path | None = None,
    adaptive_z: bool = True,
    adaptive_z_kwargs: dict[str, Any] | None = None,
    k_ref: int | None = None,
    normalize_canvas: str | bool = "auto",
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Solve SP3 Z-layering combining Canopy-Free Omega_asym and 4-azimuth window crossings Xi_w.

    Injects T_{ij}(d) verbatim into existing C++17 SearchInputV4 (proj_mode=0,
    proj_stride=cap, proj_offset=0, proj_weight=lambda_xing) without modifying
    native/compact_search.{h,cpp}, initializes via Clique-Core & Shell (CCS),
    runs Visual-Defect-Driven Guided SA, and solves crossing-aware Water-Filling.
    """
    started_at = time.perf_counter()
    if backend not in ("auto", "native", "python"):
        raise ValueError(f"Unknown backend: {backend!r}")
    if not (math.isfinite(delta_vis) and delta_vis > 0.0):
        raise ValueError(f"delta_vis must be finite and positive, got {delta_vis!r}.")
    if not (math.isfinite(lambda_xing) and lambda_xing >= 0.0):
        raise ValueError(f"lambda_xing must be finite and non-negative, got {lambda_xing!r}.")

    canvas_data = _resolve_canvas_data(data, normalize_canvas=normalize_canvas)
    n_edges = len(canvas_data.get("hyperedges", ()))
    if n_edges == 0:
        out_empty = {
            "nodes": canvas_data.get("nodes", []),
            "hyperedges": [],
            "overlaps": (),
            "layer_heights": [],
            "z_spacing": {"mode": "uniform", "delta_h": [], "congestion": [], "pillars": [], "z_step_ratio": float(delta_vis)},
        }
        return out_empty, {"backend": "none", "layers": [], "elapsed_seconds": 0.0}

    library = Path(native_library) if native_library is not None else DEFAULT_LIBRARY
    use_native = backend == "native" or (
        backend == "auto" and library.is_file() and _supports_v4_native(library)
    )
    if backend == "native" and not (library.is_file() and _supports_v4_native(library)):
        raise FileNotFoundError(
            f"Native compact_search_v4 library not available at: {library}"
        )

    pre_overlaps = extract_overlaps_strtree(canvas_data)
    problem = prepare_problem(canvas_data, reg=reg, overlaps=pre_overlaps)

    # Determine initial cap estimate before building tables.
    if initial_layers is not None:
        init_arr = np.asarray(initial_layers, dtype=np.int64).copy()
        if init_arr.ndim != 1 or len(init_arr) != problem.n or int(init_arr.min()) < 0:
            raise ValueError("Invalid initial_layers.")
        if len(problem.edges) and np.any(init_arr[problem.edges[:, 0]] == init_arr[problem.edges[:, 1]]):
            raise ValueError("Provided initial_layers violates same-layer overlap constraint.")
        init_arr = compact(init_arr)
        est_cap = int(init_arr.max()) + 1
    else:
        dsatur_init = initial_coloring(problem, "dsatur")
        est_cap = int(dsatur_init.max()) + 1

    target_cap = min(layer_cap or est_cap, problem.n)
    if target_cap < est_cap and initial_layers is not None:
        raise ValueError(f"layer_cap={target_cap} smaller than initial_layers count {est_cap}.")
    table_cap = max(est_cap, target_cap)

    # Build Objective with proj_weight=0.0 first to avoid legacy 0/1 projection table construction,
    # while building the native C++ canopy table once.
    config = Config(
        method="anneal",
        objective="hybrid",
        alpha=alpha,
        gamma=gamma,
        seed=seed,
        reg=reg,
        max_iterations=int(budget),
        layer_cap=target_cap,
        optimize_free_edges=optimize_free_edges,
        penetration_mode=penetration_mode,
        proj_weight=0.0,
        proj_mode="4dir",
        canopy_weight=lambda_canopy,
        canopy_mu=mu,
        canopy_eta=eta,
        z_step_ratio=float(delta_vis),
        guided_prob=float(p_def),
        z_align=False,
    )
    objective = Objective(
        problem,
        config,
        proj_cap=table_cap,
        canopy_cap=table_cap,
        native_library=library if use_native else None,
    )

    ccs_stats: dict[str, Any] | None = None
    if initial_layers is not None:
        initial = init_arr
        init_source = "external"
    elif use_ccs:
        ccs_cfg = CliqueCoreShellConfig(
            alpha=alpha,
            gamma=gamma,
            lam=lambda_canopy,
            mu=mu,
            eta=eta,
            reg=reg,
            penetration_mode=penetration_mode,
            layer_cap=layer_cap,
            z_step_ratio=float(delta_vis),
        )
        initial, ccs_stats = clique_core_shell_layering(
            problem, ccs_cfg, canopy_table=objective if lambda_canopy > 0.0 else None,
        )
        initial = compact(np.asarray(initial, dtype=np.int64))
        init_source = "ccs"
    else:
        initial = compact(dsatur_init)
        init_source = "dsatur"

    colors = int(initial.max()) + 1
    cap = min(layer_cap or colors, problem.n)
    if cap < colors:
        raise ValueError(f"Cannot initialize at cap {cap}; {init_source} produced {colors} layers.")
    if lambda_canopy > 0.0 and cap > objective.canopy_cap:
        objective._ensure_canopy_cap(cap)

    # Build and inject exact 4-azimuth windowed contour crossing table T_{ij}(d).
    crossing_table = compute_window_crossing_table(
        canvas_data, cap, float(delta_vis), w_vis=w_vis, normalize_canvas="never",
    )
    if lambda_xing > 0.0:
        inject_crossing_table_into_objective(objective, crossing_table, float(lambda_xing))

    rng = random.Random(seed)
    search_started_at = time.perf_counter()
    preprocessing_seconds = search_started_at - started_at

    if use_native:
        native = NativeSearchV4(objective, MOVES, library)
        raw_best, stats, raw_native_value, timed_out = native.run(
            initial, cap, int(budget), 0, rng, started_at, None, is_warm_start=False,
        )
        best_layers, stage = finish_stage(
            objective, initial, raw_best, raw_native_value, cap, int(budget), None, stats, timed_out,
        )
        backend_used = "native_v4"
    else:
        best_layers, stage = search_stage(
            objective, initial, cap, int(budget), 0, rng, started_at, None, is_warm_start=False,
        )
        raw_best = best_layers.copy()
        raw_native_value = float(stage["optimized_value"])
        backend_used = "python"

    search_seconds = time.perf_counter() - search_started_at

    # Independent parity check between C++ SearchInputV4 and Python window crossing formula.
    raw_xing_sum, independent_xing_penalty = evaluate_window_crossing_penalty(
        crossing_table, raw_best, lambda_xing=float(lambda_xing),
    )
    objective_value_raw = float(objective.value(raw_best))
    cpp_python_parity_diff = abs(float(raw_native_value) - objective_value_raw)
    xing_parity_diff = abs(float(objective.proj_penalty(raw_best)) - independent_xing_penalty)

    final_layers = compact(best_layers)
    final_xing_sum, final_xing_penalty = evaluate_window_crossing_penalty(
        crossing_table, final_layers, lambda_xing=float(lambda_xing),
    )

    output: dict[str, Any] = {
        "nodes": canvas_data["nodes"],
        "hyperedges": [
            {**edge, "layer": int(lv)}
            for edge, lv in zip(canvas_data["hyperedges"], final_layers.tolist(), strict=True)
        ],
        "overlaps": list(problem.overlaps),
    }

    spacing_res: dict[str, Any] | None = None
    if adaptive_z:
        az_kw = dict(adaptive_z_kwargs or {})
        spacing_res = solve_adaptive_z_spacing_with_crossings(
            canvas_data,
            final_layers,
            delta_vis=float(delta_vis),
            crossing_table=crossing_table,
            w_vis=w_vis,
            penetration_mode=penetration_mode,
            normalize_canvas="never",
            **az_kw,
        )
        output = attach_z_spacing_to_layout(
            output,
            spacing_res,
            mode="adaptive",
            z_step_ratio=float(delta_vis),
            k_ref=k_ref,
        )
        output["z_spacing"]["crossing_density"] = list(spacing_res["crossing_density"])
        output["z_spacing"]["window_crossing_total"] = float(spacing_res["window_crossing_total"])

    report = {
        "backend": backend_used,
        "initial_source": init_source,
        "ccs_stats": ccs_stats,
        "cap": int(cap),
        "used_layer_count": int(len(np.unique(final_layers))),
        "layers": final_layers.tolist(),
        "raw_best_layers": raw_best.tolist(),
        "raw_native_value": float(raw_native_value),
        "objective_value_raw": float(objective_value_raw),
        "cpp_python_parity_diff": float(cpp_python_parity_diff),
        "raw_window_crossing_sum_4az": int(raw_xing_sum),
        "independent_xing_penalty": float(independent_xing_penalty),
        "xing_parity_diff": float(xing_parity_diff),
        "final_window_crossing_sum_4az": int(final_xing_sum),
        "final_window_crossing_mean_4az": float(0.25 * final_xing_sum),
        "final_xing_penalty": float(final_xing_penalty),
        "crossing_table_pair_count": int(len(crossing_table["pair_a"])),
        "crossing_table_seconds": float(crossing_table["elapsed_seconds"]),
        "lambda_xing": float(lambda_xing),
        "lambda_canopy": float(lambda_canopy),
        "w_vis": int(w_vis),
        "delta_vis": float(delta_vis),
        "stage": stage,
        "spacing": spacing_res,
        "overlap_violation_count": count_overlap_violations(canvas_data, final_layers),
        "preprocessing_seconds": float(preprocessing_seconds),
        "search_seconds": float(search_seconds),
        "elapsed_seconds": float(time.perf_counter() - started_at),
    }
    return output, report


__all__ = [
    "DEFAULT_BETA_K",
    "DEFAULT_R_MIN_C",
    "DEFAULT_R_MAX_C",
    "DEFAULT_RHO_MIN",
    "DEFAULT_ETA_MAX",
    "DEFAULT_RHO_THETA",
    "DEFAULT_W_VIS",
    "DEFAULT_FIGURE_WIDTH_PT",
    "DEFAULT_STROKE_WIDTH_PT",
    "DEFAULT_GRID_N",
    "DEFAULT_RASTER_RES",
    "DEFAULT_CONGESTION_WEIGHTS_V4",
    "normalize_to_unit_canvas",
    "normalize_to_unit_canvas_with_transform",
    "compute_target_face_scales",
    "evaluate_goldilocks_fairness",
    "compute_triple_geometric_bounds",
    "count_2d_contour_crossings",
    "count_25d_contour_crossings",
    "compute_canvas_coverage_metrics",
    "compute_shape_quality_metrics",
    "compute_same_layer_clearance_and_ink",
    "evaluate_readability_metrics",
    "compute_window_crossing_table",
    "evaluate_window_crossing_penalty",
    "inject_crossing_table_into_objective",
    "compute_gap_crossing_density",
    "solve_adaptive_z_spacing_with_crossings",
    "solve_z_with_canopy_and_crossings",
]
