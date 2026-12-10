"""Similarity-invariant area/visibility fairness metrics and `B0_fair` baseline.

Implements Stage 2 Phase 1 components for `coopt_v3_01`:
  1. `compute_scale_fair_metrics(layout_dict, ref_layout_dict=None)`:
     Similarity-invariant (scale & translation invariant) polygon area, fill,
     edge length, outlier expansion, and minimum-visible-area violation metrics.
  2. `build_b0_fair_layout(input_layout, b0_layout, seed=0)`:
     Eliminates tiny-polygon shrinkage ("bean-shrinking cheat") in `B0_sfdp_4dir`
     by packing disconnected components and restoring local/global polygon areas
     toward the reference (`A1_fixed_l0` / `B2_published`) `med_area_norm` and
     `p10_area_norm` levels under strict non-self-crossing preservation, then
     running unified C1 4-Dir Z-SA (`solve_layers_compact`) and verifying zero
     same-layer overlaps via an independent Shapely `STRtree` check.
"""

from __future__ import annotations

import copy
import math
from pathlib import Path
import time
from typing import Any

import numpy as np
from scipy.spatial import cKDTree
import shapely
from shapely.geometry import Polygon

from experiments.free_xy_coopt_01.coopt_v2 import (
    _build_flat_face_arrays,
    _enforce_min_distance,
    _find_invalid_faces_fast,
    _repair_any_invalid_faces,
    is_valid_face,
    resolve_native_library as resolve_compact_dll,
    safe_starrize,
)
from experiments.free_xy_coopt_01.metrics_and_bounds import (
    compute_area_tolerance,
    compute_coord_tolerance,
    compute_xy_span_raw,
    detect_pinched_or_degenerate_ring,
    edge_ring_coords,
    simple_ring_non_crossing,
)
from experiments.visnotes_ab_comparison_01.run_experiment import (
    independent_strtree_verify,
    make_c1_layer_config,
    resolve_native_dll,
    strip_to_clean_input,
)
from experiments.visnotes_xy_constraint_study_01.pack_components import pack_components
from solve_layers_compact import solve as solve_layers_compact
from solve_polygon_layout import PolygonProblem, assert_preserved, signed_area

DEFAULT_ABS_VISIBLE_AREA_FLOOR = 1e-5
DEFAULT_REF_P10_FLOOR_FACTOR = 0.25
DEFAULT_Z_MAX_ITERATIONS = 20_000
DEFAULT_SEARCH_TIME_BUDGET = 60.0


# ---------------------------------------------------------------------------
# Similarity-Invariant Scale-Fair Metrics
# ---------------------------------------------------------------------------

def _extract_face_areas_and_edge_lengths(
    layout_dict: dict[str, Any],
    diag: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Extract polygon areas and perimeter edge lengths with scale-relative tolerances."""
    nodes = layout_dict.get("nodes", [])
    edges = layout_dict.get("hyperedges", [])
    nodes_by_id = {n["id"]: n for n in nodes}

    len_eps = 1e-15 * diag if diag > 0.0 else 0.0
    areas: list[float] = []
    edge_lengths: list[float] = []

    for edge in edges:
        raw_nodes = edge.get("nodes", [])
        if len(set(raw_nodes)) < 3:
            continue
        ring = edge_ring_coords(nodes_by_id, edge)
        if len(ring) < 3:
            areas.append(0.0)
            continue
        arr = np.asarray(ring, dtype=np.float64)
        poly = Polygon(arr)
        if not poly.is_valid:
            poly = poly.buffer(0)
        area = float(poly.area) if (poly is not None and not poly.is_empty) else 0.0
        areas.append(max(0.0, area))

        diffs = np.roll(arr, -1, axis=0) - arr
        lens = np.linalg.norm(diffs, axis=1)
        nz = lens[lens > len_eps]
        if len(nz):
            edge_lengths.extend(nz.tolist())

    return (
        np.asarray(areas, dtype=np.float64),
        np.asarray(edge_lengths, dtype=np.float64),
    )


def compute_scale_fair_metrics(
    layout_dict: dict[str, Any],
    ref_layout_dict: dict[str, Any] | None = None,
    *,
    min_visible_area_norm: float | None = None,
    abs_visible_area_floor: float = DEFAULT_ABS_VISIBLE_AREA_FLOOR,
    ref_p10_floor_factor: float = DEFAULT_REF_P10_FLOOR_FACTOR,
) -> dict[str, Any]:
    """Compute similarity-invariant polygon area, fill, and visibility metrics.

    Every normalized quantity (`fill`, `med_area_norm`, `p10_area_norm`,
    `min_area_norm`, `med_len_norm`, `outlier_expansion_ratio`, ratio metrics,
    and `min_visible_area_violations`) is invariant under uniform scaling and
    rigid translation of vertex coordinates.
    """
    nodes = layout_dict.get("nodes", [])
    if not nodes:
        ref_m = (
            compute_scale_fair_metrics(
                ref_layout_dict,
                ref_layout_dict=None,
                min_visible_area_norm=min_visible_area_norm,
                abs_visible_area_floor=abs_visible_area_floor,
                ref_p10_floor_factor=ref_p10_floor_factor,
            )
            if ref_layout_dict is not None
            else None
        )
        thresh = (
            float(min_visible_area_norm)
            if min_visible_area_norm is not None
            else (
                max(float(abs_visible_area_floor), float(ref_p10_floor_factor) * float(ref_m["p10_area_norm"]))
                if ref_m is not None
                else float(abs_visible_area_floor)
            )
        )
        return {
            "face_count": 0,
            "bbox_w": 0.0,
            "bbox_h": 0.0,
            "bbox_area": 0.0,
            "diag": 0.0,
            "xy_span": 0.0,
            "core_span_q5_95": 0.0,
            "outlier_expansion_ratio": 1.0,
            "sum_poly_area": 0.0,
            "fill": 0.0,
            "med_area": 0.0,
            "p10_area": 0.0,
            "min_area": 0.0,
            "med_len": 0.0,
            "med_area_norm": 0.0,
            "p10_area_norm": 0.0,
            "min_area_norm": 0.0,
            "mean_area_norm": 0.0,
            "p90_area_norm": 0.0,
            "med_len_norm": 0.0,
            "med_area_ratio_vs_ref": None,
            "p10_area_ratio_vs_ref": None,
            "fill_ratio_vs_ref": None,
            "med_len_ratio_vs_ref": None,
            "min_visible_area_threshold": thresh,
            "min_visible_area_violations": 0,
            "min_visible_area_violation_rate": 0.0,
            "area_shrinkage_detected": False,
        }

    pts = np.asarray([[float(n["x"]), float(n["y"])] for n in nodes], dtype=np.float64)
    bbox_w = float(np.ptp(pts[:, 0]))
    bbox_h = float(np.ptp(pts[:, 1]))
    bbox_area = float(bbox_w * bbox_h)
    diag = float(math.hypot(bbox_w, bbox_h))
    diag2 = diag * diag
    xy_span = float(max(bbox_w, bbox_h))

    q5x, q95x = (float(v) for v in np.percentile(pts[:, 0], [5.0, 95.0]))
    q5y, q95y = (float(v) for v in np.percentile(pts[:, 1], [5.0, 95.0]))
    core_span = float(max(q95x - q5x, q95y - q5y))
    if xy_span <= 0.0 or core_span <= 1e-15 * max(xy_span, 1.0):
        outlier_expansion_ratio = 1.0
    else:
        outlier_expansion_ratio = float(xy_span / core_span)

    areas, edge_lengths = _extract_face_areas_and_edge_lengths(layout_dict, diag)
    face_count = int(len(areas))

    if face_count > 0:
        sum_poly_area = float(np.sum(areas))
        med_area = float(np.median(areas))
        p10_area = float(np.percentile(areas, 10.0))
        p90_area = float(np.percentile(areas, 90.0))
        min_area = float(np.min(areas))
        mean_area = float(np.mean(areas))
    else:
        sum_poly_area = med_area = p10_area = p90_area = min_area = mean_area = 0.0

    med_len = float(np.median(edge_lengths)) if len(edge_lengths) > 0 else 0.0

    fill = float(sum_poly_area / bbox_area) if bbox_area > 0.0 else 0.0
    if diag2 > 0.0:
        areas_norm = areas / diag2
        med_area_norm = float(med_area / diag2)
        p10_area_norm = float(p10_area / diag2)
        p90_area_norm = float(p90_area / diag2)
        min_area_norm = float(min_area / diag2)
        mean_area_norm = float(mean_area / diag2)
        med_len_norm = float(med_len / diag)
    else:
        areas_norm = np.zeros_like(areas)
        med_area_norm = p10_area_norm = p90_area_norm = min_area_norm = mean_area_norm = 0.0
        med_len_norm = 0.0

    med_area_ratio_vs_ref: float | None = None
    p10_area_ratio_vs_ref: float | None = None
    fill_ratio_vs_ref: float | None = None
    med_len_ratio_vs_ref: float | None = None
    ref_p10_norm: float | None = None

    if ref_layout_dict is not None:
        ref_m = compute_scale_fair_metrics(
            ref_layout_dict,
            ref_layout_dict=None,
            min_visible_area_norm=min_visible_area_norm,
            abs_visible_area_floor=abs_visible_area_floor,
            ref_p10_floor_factor=ref_p10_floor_factor,
        )
        ref_p10_norm = float(ref_m["p10_area_norm"])
        if ref_m["med_area_norm"] > 0.0:
            med_area_ratio_vs_ref = float(med_area_norm / ref_m["med_area_norm"])
        if ref_m["p10_area_norm"] > 0.0:
            p10_area_ratio_vs_ref = float(p10_area_norm / ref_m["p10_area_norm"])
        if ref_m["fill"] > 0.0:
            fill_ratio_vs_ref = float(fill / ref_m["fill"])
        if ref_m["med_len_norm"] > 0.0:
            med_len_ratio_vs_ref = float(med_len_norm / ref_m["med_len_norm"])

    if min_visible_area_norm is not None:
        threshold = float(min_visible_area_norm)
    elif ref_p10_norm is not None:
        threshold = float(max(abs_visible_area_floor, ref_p10_floor_factor * ref_p10_norm))
    else:
        threshold = float(abs_visible_area_floor)

    violations = int(np.count_nonzero(areas_norm < threshold)) if face_count > 0 else 0
    violation_rate = float(violations / face_count) if face_count > 0 else 0.0

    shrinkage_detected = bool(
        (med_area_ratio_vs_ref is not None and med_area_ratio_vs_ref < 0.5)
        or (p10_area_ratio_vs_ref is not None and p10_area_ratio_vs_ref < 0.5)
        or (violations > 0 and (ref_layout_dict is None or (p10_area_ratio_vs_ref is not None and p10_area_ratio_vs_ref < 0.75)))
    )

    return {
        "face_count": face_count,
        "bbox_w": bbox_w,
        "bbox_h": bbox_h,
        "bbox_area": bbox_area,
        "diag": diag,
        "xy_span": xy_span,
        "core_span_q5_95": core_span,
        "outlier_expansion_ratio": outlier_expansion_ratio,
        "sum_poly_area": sum_poly_area,
        "fill": fill,
        "med_area": med_area,
        "p10_area": p10_area,
        "min_area": min_area,
        "med_len": med_len,
        "med_area_norm": med_area_norm,
        "p10_area_norm": p10_area_norm,
        "min_area_norm": min_area_norm,
        "mean_area_norm": mean_area_norm,
        "p90_area_norm": p90_area_norm,
        "med_len_norm": med_len_norm,
        "med_area_ratio_vs_ref": med_area_ratio_vs_ref,
        "p10_area_ratio_vs_ref": p10_area_ratio_vs_ref,
        "fill_ratio_vs_ref": fill_ratio_vs_ref,
        "med_len_ratio_vs_ref": med_len_ratio_vs_ref,
        "min_visible_area_threshold": threshold,
        "min_visible_area_violations": violations,
        "min_visible_area_violation_rate": violation_rate,
        "area_shrinkage_detected": shrinkage_detected,
    }


# ---------------------------------------------------------------------------
# Scale-Fair `B0_fair` Baseline Construction
# ---------------------------------------------------------------------------

def _normalize_to_unit_diag(xy: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    if len(xy) == 0:
        return xy.copy(), np.zeros(2, dtype=np.float64), 1.0
    p_min = xy.min(axis=0)
    p_max = xy.max(axis=0)
    center = 0.5 * (p_min + p_max)
    diag = float(math.hypot(float(p_max[0] - p_min[0]), float(p_max[1] - p_min[1])))
    if diag <= 1e-12:
        diag = 1.0
    return (xy - center) / diag, center, diag


def _compute_flat_areas(pos: np.ndarray, flat) -> tuple[np.ndarray, np.ndarray]:
    if flat.m_faces == 0:
        empty = np.zeros(0, dtype=np.float64)
        return empty, empty
    P = pos[flat.pt_vert]
    Pn = pos[flat.pt_next]
    cross = P[:, 0] * Pn[:, 1] - P[:, 1] * Pn[:, 0]
    sa = 0.5 * np.bincount(flat.pt_edge, weights=cross, minlength=flat.m_faces)
    return sa, np.abs(sa)


def _align_b0_to_clean_input(clean_input: dict[str, Any], b0_layout: dict[str, Any]) -> dict[str, Any]:
    """Align `b0_layout` coordinates and member ordering strictly to `clean_input` IDs/memberships."""
    b0_nodes_by_id = {n["id"]: n for n in b0_layout["nodes"]}
    b0_edges_by_id = {e["id"]: e for e in b0_layout["hyperedges"]}

    aligned_nodes = []
    for n in clean_input["nodes"]:
        nid = n["id"]
        if nid not in b0_nodes_by_id:
            raise ValueError(f"b0_layout missing node id {nid!r}")
        bn = b0_nodes_by_id[nid]
        aligned_nodes.append({**dict(n), "x": float(bn["x"]), "y": float(bn["y"])})

    aligned_edges = []
    for e in clean_input["hyperedges"]:
        eid = e["id"]
        if eid not in b0_edges_by_id:
            raise ValueError(f"b0_layout missing hyperedge id {eid!r}")
        be = b0_edges_by_id[eid]
        if set(be["nodes"]) != set(e["nodes"]) or len(be["nodes"]) != len(e["nodes"]):
            raise ValueError(f"b0_layout membership mismatch on hyperedge {eid!r}")
        aligned_edges.append({**{k: copy.deepcopy(v) for k, v in e.items() if k != "layer"}, "nodes": list(be["nodes"])})

    return {"nodes": aligned_nodes, "hyperedges": aligned_edges}


def _build_payload_from_xy(
    clean_input: dict[str, Any],
    xy: np.ndarray,
    members: list[np.ndarray],
    ids: list[Any],
) -> dict[str, Any]:
    return {
        "nodes": [
            {**dict(n), "x": float(xy[i, 0]), "y": float(xy[i, 1])}
            for i, n in enumerate(clean_input["nodes"])
        ],
        "hyperedges": [
            {
                **{k: copy.deepcopy(v) for k, v in e.items() if k != "layer"},
                "nodes": [ids[int(v)] for v in mem.tolist()],
            }
            for e, mem in zip(clean_input["hyperedges"], members, strict=True)
        ],
    }


def _radial_fisheye_precondition(
    pos: np.ndarray,
    members: list[np.ndarray],
    face_indices: list[int],
    flat,
    *,
    target_med_area: float,
    vis_floor: float,
    d_min: float,
) -> tuple[np.ndarray, list[np.ndarray], float]:
    """Smooth diffeomorphic radial compression (r -> r^gamma) to lift core polygon areas.

    Unlike uniform scaling (which leaves A_f / diag^2 invariant), radial compression
    preserves global topology and relative angles while enlarging core polygons
    relative to the bounding-box diagonal without shared-vertex force cancellation.
    Returns `(new_pos, new_members, gamma_used)`.
    """
    if not face_indices or target_med_area <= 0.0:
        return pos, members, 1.0

    pos_u, _, _ = _normalize_to_unit_diag(pos)
    _, abs_a0 = _compute_flat_areas(pos_u, flat)
    med0 = float(np.median(abs_a0))
    if med0 >= 0.70 * target_med_area:
        return pos_u, members, 1.0

    # Anchor at median of face vertices so dense core receives uniform magnification
    face_verts = np.unique(flat.pt_vert)
    anchor = np.median(pos_u[face_verts], axis=0) if len(face_verts) else np.zeros(2, dtype=np.float64)
    rel = pos_u - anchor
    r = np.linalg.norm(rel, axis=1)
    r_max = float(np.max(r))
    if r_max <= 1e-12:
        return pos_u, members, 1.0

    eps = 0.03 * r_max
    unit_dir = np.zeros_like(rel)
    nz = r > 1e-15
    unit_dir[nz] = rel[nz] / r[nz, None]

    best_pos = pos_u
    best_mem = members
    best_gamma = 1.0
    best_med = med0

    for gamma in (0.88, 0.78, 0.68, 0.58, 0.48, 0.40, 0.34, 0.28):
        num = np.power(r * r + eps * eps, 0.5 * gamma) - (eps ** gamma)
        den = ((r_max * r_max + eps * eps) ** (0.5 * gamma)) - (eps ** gamma)
        if den <= 1e-15:
            continue
        r_new = (num / den) * r_max
        cand = anchor + unit_dir * r_new[:, None]
        cand, _, _ = _normalize_to_unit_diag(cand)

        # Verify/starrize faces; only accept if distortion stays low and faces remain valid
        cand_mem = [m.copy() for m in members]
        cand_sa, cand_abs = _compute_flat_areas(cand, flat)
        bad_initial = int(np.count_nonzero(cand_abs <= 1e-11))
        if bad_initial > max(3, int(0.10 * flat.m_faces)):
            continue
        cand_rep, cand_mem = _repair_any_invalid_faces(cand, cand_mem, face_indices, d_min=d_min, min_area=1e-11)
        cand_rep, _, _ = _normalize_to_unit_diag(cand_rep)
        flat_c = _build_flat_face_arrays(cand_mem, face_indices)
        _, abs_ac = _compute_flat_areas(cand_rep, flat_c)
        med_c = float(np.median(abs_ac))

        if med_c > best_med:
            best_pos = cand_rep
            best_mem = cand_mem
            best_gamma = float(gamma)
            best_med = med_c
        if med_c >= 0.90 * target_med_area:
            break

    return best_pos, best_mem, best_gamma


def _rescue_subfloor_faces(
    pos: np.ndarray,
    members: list[np.ndarray],
    face_indices: list[int],
    *,
    vis_floor: float,
    d_min: float,
    max_rounds: int = 12,
) -> tuple[np.ndarray, list[np.ndarray]]:
    """Locally expand remaining sub-floor polygons while preserving non-self-crossing."""
    if not face_indices or vis_floor <= 0.0:
        return pos, members

    out = pos.copy()
    mem = [m.copy() for m in members]
    v2f: list[list[int]] = [[] for _ in range(len(out))]
    for fi in face_indices:
        for v in mem[fi]:
            v2f[int(v)].append(fi)

    min_area_valid = 1e-11
    for _round in range(max_rounds):
        out, _, _ = _normalize_to_unit_diag(out)
        sub_faces = []
        for fi in face_indices:
            a = abs(float(signed_area(out[mem[fi]])))
            if a < vis_floor:
                sub_faces.append((a, fi))
        if not sub_faces:
            break
        sub_faces.sort(key=lambda t: t[0])
        moved_any = False

        for cur_a, fi in sub_faces:
            idx = mem[fi]
            pts = out[idx]
            k = len(idx)
            center = np.mean(pts, axis=0)
            rel = pts - center

            # Target regular polygon radius giving area ~= 1.15 * vis_floor
            target_a = 1.15 * vis_floor
            reg_r = math.sqrt((2.0 * target_a) / max(k * math.sin(2.0 * math.pi / k), 1e-9))
            cur_r = float(np.sqrt(np.mean(np.sum(rel * rel, axis=1))))
            scale_factor = min(2.2, max(1.12, reg_r / max(cur_r, 1e-6)))

            ang = np.linspace(0.0, 2.0 * math.pi, k, endpoint=False)
            tpl = np.stack([np.cos(ang), np.sin(ang)], axis=1)
            a_rot = float(np.sum(tpl[:, 0] * rel[:, 0] + tpl[:, 1] * rel[:, 1]))
            b_rot = float(np.sum(tpl[:, 0] * rel[:, 1] - tpl[:, 1] * rel[:, 0]))
            theta = math.atan2(b_rot, a_rot) if (a_rot * a_rot + b_rot * b_rot) > 1e-18 else 0.0
            c_th, s_th = math.cos(theta), math.sin(theta)
            rot = np.array([[c_th, -s_th], [s_th, c_th]], dtype=np.float64)
            reg_target = center + max(reg_r, cur_r * scale_factor) * (tpl @ rot.T)
            rad_target = center + rel * scale_factor
            target = 0.65 * rad_target + 0.35 * reg_target

            affected = sorted({af for v in idx for af in v2f[int(v)]})
            old_pts = out[idx].copy()
            accepted = False
            for blend in (0.75, 0.45, 0.25, 0.12):
                out[idx] = (1.0 - blend) * old_pts + blend * target
                ok = True
                for af in affected:
                    apts = out[mem[af]]
                    if not is_valid_face(apts, min_area=min_area_valid) or not simple_ring_non_crossing(apts):
                        ok = False
                        break
                if ok and abs(float(signed_area(out[idx]))) > cur_a:
                    accepted = True
                    moved_any = True
                    break
            if not accepted:
                out[idx] = old_pts

        if not moved_any:
            break
    out, mem = _repair_any_invalid_faces(out, mem, face_indices, d_min=d_min, min_area=1e-11)
    return out, mem


def _adjust_xy_for_scale_fairness(
    clean_input: dict[str, Any],
    aligned_b0: dict[str, Any],
    ref_layout: dict[str, Any],
    *,
    target_med_ratio: float = 0.95,
    target_p10_ratio: float = 0.90,
    max_xy_iters: int = 120,
    abs_visible_area_floor: float = DEFAULT_ABS_VISIBLE_AREA_FLOOR,
    ref_p10_floor_factor: float = DEFAULT_REF_P10_FLOOR_FACTOR,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Restore polygon areas in `aligned_b0` toward `ref_layout` without self-crossings."""
    ref_metrics = compute_scale_fair_metrics(
        ref_layout,
        ref_layout_dict=None,
        abs_visible_area_floor=abs_visible_area_floor,
        ref_p10_floor_factor=ref_p10_floor_factor,
    )
    b0_metrics = compute_scale_fair_metrics(
        aligned_b0,
        ref_layout_dict=ref_layout,
        abs_visible_area_floor=abs_visible_area_floor,
        ref_p10_floor_factor=ref_p10_floor_factor,
    )

    ref_med = float(ref_metrics["med_area_norm"])
    ref_p10 = float(ref_metrics["p10_area_norm"])
    vis_floor = float(max(abs_visible_area_floor, ref_p10_floor_factor * ref_p10))

    # Step 1: Optional disconnected-component rigid packing if it improves normalized area.
    work_payload = copy.deepcopy(aligned_b0)
    packed_used = False
    try:
        packed_cand, pack_info = pack_components(work_payload)
        if pack_info.get("packed", False):
            packed_m = compute_scale_fair_metrics(packed_cand, ref_layout_dict=ref_layout)
            if (
                packed_m["med_area_norm"] > b0_metrics["med_area_norm"] * 1.02
                or packed_m["outlier_expansion_ratio"] < b0_metrics["outlier_expansion_ratio"] * 0.95
            ):
                work_payload = packed_cand
                packed_used = True
    except Exception:
        packed_used = False

    prob = PolygonProblem(work_payload)
    xy_raw = prob.initial.copy()
    members = [m.copy() for m in prob.members]
    face_indices = list(prob.faces)

    if not face_indices or len(xy_raw) < 3:
        return work_payload, {
            "packed_used": packed_used,
            "xy_iters_run": 0,
            "xy_converged": True,
            "ref_med_area_norm": ref_med,
            "ref_p10_area_norm": ref_p10,
            "vis_floor": vis_floor,
        }

    # Normalize to unit diagonal and guarantee valid starting rings.
    pos, _, _ = _normalize_to_unit_diag(xy_raw)
    d_min = max(1e-4, min(1.5e-3, 0.25 / math.sqrt(max(len(pos), 10))))
    for fi in face_indices:
        members[fi] = safe_starrize(members[fi], pos, min_area=1e-11)
    pos, members = _repair_any_invalid_faces(pos, members, face_indices, d_min=d_min, min_area=1e-11)
    pos, _, _ = _normalize_to_unit_diag(pos)

    flat = _build_flat_face_arrays(members, face_indices)
    pos, members, fisheye_gamma = _radial_fisheye_precondition(
        pos,
        members,
        face_indices,
        flat,
        target_med_area=target_med_ratio * ref_med,
        vis_floor=vis_floor,
        d_min=d_min,
    )
    flat = _build_flat_face_arrays(members, face_indices)
    sa0, abs_a0 = _compute_flat_areas(pos, flat)
    ref_sa_signs = np.where(sa0 >= 0.0, 1.0, -1.0)

    cur_med0 = float(np.median(abs_a0))
    cur_p10_0 = float(np.percentile(abs_a0, 10.0))
    cur_viol0 = int(np.count_nonzero(abs_a0 < vis_floor))

    # Check whether area restoration is needed at all.
    need_med = ref_med > 0.0 and cur_med0 < target_med_ratio * ref_med
    need_p10 = ref_p10 > 0.0 and cur_p10_0 < target_p10_ratio * ref_p10
    need_floor = cur_viol0 > 0

    iters_run = 0
    converged = not (need_med or need_p10 or need_floor)

    if not converged:
        # Per-face target normalized area: lift median & p10 to reference while preserving
        # relative hierarchy and preventing extreme single-face blowups.
        scale_med = max(1.0, (1.08 * ref_med) / max(cur_med0, 1e-12)) if ref_med > 0.0 else 1.0
        scale_p10 = max(1.0, (1.05 * ref_p10) / max(cur_p10_0, 1e-12)) if ref_p10 > 0.0 else 1.0
        global_scale = max(scale_med, min(scale_p10, 2.5 * scale_med))

        target_areas = np.maximum(
            1.15 * vis_floor,
            np.minimum(abs_a0 * global_scale, np.maximum(abs_a0, 4.0 * max(ref_med, vis_floor))),
        )
        # Ensure lower-quartile faces are lifted at least toward ref_p10
        if ref_p10 > 0.0:
            p25_cut = float(np.percentile(abs_a0, 25.0))
            small_mask = abs_a0 <= p25_cut
            target_areas[small_mask] = np.maximum(target_areas[small_mask], max(1.15 * vis_floor, target_p10_ratio * ref_p10))

        # Regular polygon templates per face (for stable non-degenerate expansion).
        tpl_list = []
        for fi in face_indices:
            k = len(members[fi])
            ang = np.linspace(0.0, 2.0 * math.pi, k, endpoint=False)
            tpl_list.append(np.stack([np.cos(ang), np.sin(ang)], axis=1))
        face_tpl = np.vstack(tpl_list)
        face_reg_area_coeff = 0.5 * flat.face_k * np.sin(2.0 * math.pi / flat.face_k)
        target_r = np.sqrt(target_areas / np.maximum(face_reg_area_coeff, 1e-9))

        # Vertex degrees (number of incident faces) to balance per-vertex updates.
        v_deg = np.bincount(flat.pt_vert, minlength=len(pos)).astype(np.float64)
        v_deg_safe = np.maximum(v_deg, 1.0)
        is_face_vert = v_deg > 0.0

        # Non-face binary edge endpoints (if any) for coherent contraction.
        edges2 = [m for m in members if len(m) == 2]
        e2_u = np.array([int(m[0]) for m in edges2], dtype=np.int64) if edges2 else np.zeros(0, dtype=np.int64)
        e2_v = np.array([int(m[1]) for m in edges2], dtype=np.int64) if edges2 else np.zeros(0, dtype=np.int64)

        best_pos = pos.copy()
        best_score = (
            min(1.0, cur_med0 / max(target_med_ratio * ref_med, 1e-12))
            + min(1.0, cur_p10_0 / max(target_p10_ratio * ref_p10, 1e-12))
            - 0.5 * (cur_viol0 / max(flat.m_faces, 1))
        )

        # Contraction strength scales with how aggressively areas must be lifted.
        need_linear = math.sqrt(max(1.0, scale_med))
        box_pull_base = min(0.24, max(0.05, 0.10 * math.log1p(need_linear)))

        def _apply_safe_disp(cur_pos: np.ndarray, disp_vec: np.ndarray, step_cap: float) -> tuple[np.ndarray, bool]:
            norms = np.linalg.norm(disp_vec, axis=1)
            clip = np.where(norms > step_cap, step_cap / np.maximum(norms, 1e-12), 1.0)
            dv = disp_vec * clip[:, None]
            for alpha in (1.0, 0.5, 0.25, 0.12, 0.05, 0.02):
                cand = cur_pos + alpha * dv
                bad = _find_invalid_faces_fast(cand, flat, ref_sa_signs, min_area=1e-11)
                if len(bad) == 0:
                    return cand, True
                if len(bad) <= max(5, int(0.20 * flat.m_faces)):
                    cand_fix = cand.copy()
                    for b_i in bad:
                        v_idx = members[face_indices[int(b_i)]]
                        cand_fix[v_idx] = cur_pos[v_idx]
                    if len(_find_invalid_faces_fast(cand_fix, flat, ref_sa_signs, min_area=1e-11)) == 0:
                        return cand_fix, True
            return cur_pos, False

        for it in range(max_xy_iters):
            iters_run = it + 1
            pos, _, _ = _normalize_to_unit_diag(pos)
            sa, abs_a = _compute_flat_areas(pos, flat)
            cur_med = float(np.median(abs_a))
            cur_p10 = float(np.percentile(abs_a, 10.0))
            cur_viol = int(np.count_nonzero(abs_a < vis_floor))

            score = (
                min(1.0, cur_med / max(target_med_ratio * ref_med, 1e-12))
                + min(1.0, cur_p10 / max(target_p10_ratio * ref_p10, 1e-12))
                - 0.5 * (cur_viol / max(flat.m_faces, 1))
            )
            if score > best_score:
                best_score = score
                best_pos = pos.copy()

            med_ok = (ref_med <= 0.0) or (cur_med >= target_med_ratio * ref_med)
            p10_ok = (ref_p10 <= 0.0) or (cur_p10 >= target_p10_ratio * ref_p10)
            if med_ok and p10_ok and cur_viol == 0:
                converged = True
                break

            # --- Substep A: Face-centroid-only bounding-box contraction ---
            # Translating each face by -pull * center_f contracts global diag WITHOUT
            # shrinking individual polygon areas (unlike -pull * pos_i, which is similarity scaling).
            need_global = (not med_ok) or (not p10_ok)
            moved_a = False
            if need_global or np.any(~is_face_vert):
                P0 = pos[flat.pt_vert]
                cx0 = np.bincount(flat.pt_edge, weights=P0[:, 0], minlength=flat.m_faces) / flat.face_k
                cy0 = np.bincount(flat.pt_edge, weights=P0[:, 1], minlength=flat.m_faces) / flat.face_k
                centers0 = np.column_stack((cx0, cy0))

                disp_pull = np.zeros_like(pos)
                if need_global:
                    med_gap = max(0.0, 1.0 - cur_med / max(target_med_ratio * ref_med, 1e-12))
                    p10_gap = max(0.0, 1.0 - cur_p10 / max(target_p10_ratio * ref_p10, 1e-12))
                    pull = box_pull_base * (0.40 + 0.85 * max(med_gap, p10_gap))
                    np.add.at(disp_pull[:, 0], flat.pt_vert, -(pull * centers0[:, 0])[flat.pt_edge])
                    np.add.at(disp_pull[:, 1], flat.pt_vert, -(pull * centers0[:, 1])[flat.pt_edge])
                    disp_pull /= v_deg_safe[:, None]
                if np.any(~is_face_vert):
                    nf_pull = 0.28 if need_global else 0.14
                    disp_pull[~is_face_vert] -= nf_pull * pos[~is_face_vert]
                pos, moved_a = _apply_safe_disp(pos, disp_pull, step_cap=0.12)
                if moved_a:
                    pos, _, _ = _normalize_to_unit_diag(pos)
                    sa, abs_a = _compute_flat_areas(pos, flat)

            # --- Substep B: Local polygon expansion toward target_areas ---
            P = pos[flat.pt_vert]
            Pn = pos[flat.pt_next]
            Pp = pos[flat.pt_prev]

            cx = np.bincount(flat.pt_edge, weights=P[:, 0], minlength=flat.m_faces) / flat.face_k
            cy = np.bincount(flat.pt_edge, weights=P[:, 1], minlength=flat.m_faces) / flat.face_k
            centers = np.column_stack((cx, cy))
            rel = P - centers[flat.pt_edge]

            # Best-fit rotation of regular k-gon template for each face
            a_rot = np.bincount(
                flat.pt_edge,
                weights=face_tpl[:, 0] * rel[:, 0] + face_tpl[:, 1] * rel[:, 1],
                minlength=flat.m_faces,
            )
            b_rot = np.bincount(
                flat.pt_edge,
                weights=face_tpl[:, 0] * rel[:, 1] - face_tpl[:, 1] * rel[:, 0],
                minlength=flat.m_faces,
            )
            theta = np.arctan2(b_rot, a_rot)
            ct = np.cos(theta)[flat.pt_edge]
            st = np.sin(theta)[flat.pt_edge]
            rot_x = ct * face_tpl[:, 0] - st * face_tpl[:, 1]
            rot_y = st * face_tpl[:, 0] + ct * face_tpl[:, 1]

            # Deficit weight per face
            area_ratio = abs_a / np.maximum(target_areas, 1e-15)
            deficit = np.maximum(0.0, 1.0 - area_ratio)
            floor_boost = np.where(abs_a < vis_floor, 2.2, 1.0)
            face_w = deficit * floor_boost

            lin_gain = np.clip(np.sqrt(1.0 / np.maximum(area_ratio, 0.04)) - 1.0, 0.0, 0.90)
            lin_gain_pt = (lin_gain * floor_boost)[flat.pt_edge]

            r_target_pt = target_r[flat.pt_edge]
            tpl_delta_x = r_target_pt * rot_x - rel[:, 0]
            tpl_delta_y = r_target_pt * rot_y - rel[:, 1]

            w_pt = face_w[flat.pt_edge]
            exp_x = 0.65 * lin_gain_pt * rel[:, 0] + 0.35 * w_pt * tpl_delta_x
            exp_y = 0.65 * lin_gain_pt * rel[:, 1] + 0.35 * w_pt * tpl_delta_y

            # Normalized signed-area ascent term for very thin/flat polygons
            sa_sign = np.where(sa >= 0.0, 1.0, -1.0)[flat.pt_edge]
            ga_x = 0.5 * sa_sign * (Pn[:, 1] - Pp[:, 1])
            ga_y = 0.5 * sa_sign * (Pp[:, 0] - Pn[:, 0])
            ga_norm = np.hypot(ga_x, ga_y)
            ga_scale = (0.15 * w_pt * r_target_pt) / np.maximum(ga_norm, 1e-9)
            ga_scale = np.minimum(ga_scale, 0.35 * r_target_pt)

            disp_exp = np.zeros_like(pos)
            np.add.at(disp_exp[:, 0], flat.pt_vert, exp_x + ga_scale * ga_x)
            np.add.at(disp_exp[:, 1], flat.pt_vert, exp_y + ga_scale * ga_y)
            disp_exp /= v_deg_safe[:, None]

            max_step = 0.065 * (1.0 - 0.35 * (it / max(1, max_xy_iters)))
            pos, moved_b = _apply_safe_disp(pos, disp_exp, step_cap=max_step)

            if not moved_a and not moved_b:
                pos = _enforce_min_distance(pos, d_min, max_iters=3)
                if len(_find_invalid_faces_fast(pos, flat, ref_sa_signs, min_area=1e-11)) > 0:
                    pos = best_pos.copy()
                    break

        # Choose the highest-scoring valid iterate
        pos, _, _ = _normalize_to_unit_diag(pos)
        _, abs_a_end = _compute_flat_areas(pos, flat)
        end_score = (
            min(1.0, float(np.median(abs_a_end)) / max(target_med_ratio * ref_med, 1e-12))
            + min(1.0, float(np.percentile(abs_a_end, 10.0)) / max(target_p10_ratio * ref_p10, 1e-12))
            - 0.5 * (int(np.count_nonzero(abs_a_end < vis_floor)) / max(flat.m_faces, 1))
        )
        if best_score > end_score:
            pos = best_pos.copy()

        # Local rescue pass for any faces still below visibility floor
        pos, members = _rescue_subfloor_faces(
            pos,
            members,
            face_indices,
            vis_floor=vis_floor,
            d_min=d_min,
            max_rounds=10,
        )

    # Final strict non-self-crossing / non-pinched repair in normalized space
    pos, _, _ = _normalize_to_unit_diag(pos)
    pos, members = _repair_any_invalid_faces(pos, members, face_indices, d_min=d_min, min_area=1e-11)

    # Restore reference world scale & center (exact similarity transform -> metrics unchanged)
    ref_pts = np.asarray([[float(n["x"]), float(n["y"])] for n in ref_layout["nodes"]], dtype=np.float64)
    _, ref_center, ref_diag = _normalize_to_unit_diag(ref_pts)
    pos_unit, _, _ = _normalize_to_unit_diag(pos)
    xy_world = ref_center + ref_diag * pos_unit

    xy_payload = _build_payload_from_xy(clean_input, xy_world, members, prob.ids)
    # Verify exact validity in world space; fallback repair if numerical rounding occurred
    nodes_by_id = {n["id"]: n for n in xy_payload["nodes"]}
    span = compute_xy_span_raw(xy_payload)
    area_tol = compute_area_tolerance(xy_payload, span=span)
    coord_tol = compute_coord_tolerance(xy_payload, span=span)
    any_bad = False
    for ei in face_indices:
        edge = xy_payload["hyperedges"][ei]
        pinched, _ = detect_pinched_or_degenerate_ring(nodes_by_id, edge, coord_eps=coord_tol)
        pts_e = np.asarray([(float(nodes_by_id[u]["x"]), float(nodes_by_id[u]["y"])) for u in edge["nodes"]], dtype=float)
        if pinched or not is_valid_face(pts_e, min_area=area_tol) or not simple_ring_non_crossing(pts_e):
            any_bad = True
            break
    if any_bad:
        xy_world, members = _repair_any_invalid_faces(
            xy_world,
            members,
            face_indices,
            d_min=max(coord_tol * 20.0, d_min * ref_diag),
            min_area=max(area_tol * 10.0, 1e-11 * ref_diag * ref_diag),
        )
        xy_payload = _build_payload_from_xy(clean_input, xy_world, members, prob.ids)

    return xy_payload, {
        "packed_used": packed_used,
        "fisheye_gamma": fisheye_gamma,
        "xy_iters_run": iters_run,
        "xy_converged": converged,
        "ref_med_area_norm": ref_med,
        "ref_p10_area_norm": ref_p10,
        "vis_floor": vis_floor,
    }


def build_b0_fair_layout(
    input_layout: dict[str, Any],
    b0_layout: dict[str, Any],
    seed: int = 0,
    *,
    ref_layout: dict[str, Any] | None = None,
    z_max_iterations: int = DEFAULT_Z_MAX_ITERATIONS,
    search_time_budget: float = DEFAULT_SEARCH_TIME_BUDGET,
    compact_dll: Path | None = None,
    target_med_ratio: float = 0.95,
    target_p10_ratio: float = 0.90,
    max_xy_iters: int = 120,
    return_diagnostics: bool = False,
) -> dict[str, Any] | tuple[dict[str, Any], dict[str, Any]]:
    """Build the area-fair `B0_fair` baseline from `b0_layout` and assign Z layers via C1 4-Dir Z-SA.

    Args:
        input_layout: Reference input hypergraph (defines node IDs, edge IDs, and memberships).
        b0_layout: Raw `B0_sfdp_4dir` (or SFDP) layout whose polygons may be overly shrunk.
        seed: Random seed for C1 4-Dir Z-SA.
        ref_layout: Optional scale reference layout (defaults to `input_layout`, e.g., `A1_fixed_l0` / `B2_published`).
        z_max_iterations: Unified C1 Z-SA iteration budget (default 20,000).
        search_time_budget: Search-only Z-SA wall-clock limit in seconds (default 60.0).
        compact_dll: Optional path to `compact_search.dll/.so` (auto-resolved if None).
        target_med_ratio: Target `med_area_norm / ref.med_area_norm` threshold.
        target_p10_ratio: Target `p10_area_norm / ref.p10_area_norm` threshold.
        max_xy_iters: Maximum XY area-restoration iterations.
        return_diagnostics: If True, return `(layout, diagnostics_dict)` instead of `layout`.

    Returns:
        Verified layout dictionary with integer `layer` assignments on every hyperedge
        (or `(layout, diagnostics)` when `return_diagnostics=True`).
    """
    clean_input = strip_to_clean_input(input_layout)
    scale_ref = ref_layout if ref_layout is not None else clean_input
    aligned_b0 = _align_b0_to_clean_input(clean_input, b0_layout)

    t_xy0 = time.perf_counter()
    xy_payload, xy_diag = _adjust_xy_for_scale_fairness(
        clean_input,
        aligned_b0,
        scale_ref,
        target_med_ratio=target_med_ratio,
        target_p10_ratio=target_p10_ratio,
        max_xy_iters=max_xy_iters,
    )
    xy_elapsed = time.perf_counter() - t_xy0

    assert_preserved(clean_input, xy_payload)

    dll = compact_dll or resolve_compact_dll() or resolve_native_dll("compact_search.dll")
    backend = "native" if dll is not None else "python"
    z_cfg = make_c1_layer_config(
        seed=int(seed),
        max_iterations=int(z_max_iterations),
        search_time_budget=float(search_time_budget),
    )

    t_z0 = time.perf_counter()
    layout, z_report = solve_layers_compact(
        xy_payload,
        z_cfg,
        backend=backend,
        native_library=dll,
    )
    z_elapsed = time.perf_counter() - t_z0

    indep_ver = independent_strtree_verify(layout, clean_input)
    if not indep_ver["passed"]:
        raise RuntimeError(f"B0_fair independent STRtree verification FAILED: {indep_ver}")

    if not return_diagnostics:
        return layout

    scale_after = compute_scale_fair_metrics(layout, ref_layout_dict=scale_ref)
    scale_before = compute_scale_fair_metrics(aligned_b0, ref_layout_dict=scale_ref)
    diag = {
        "xy_stage_s": round(xy_elapsed, 4),
        "z_stage_s": round(z_elapsed, 4),
        "total_s": round(xy_elapsed + z_elapsed, 4),
        "z_iterations": int(z_report.get("sa_iterations", z_report.get("iterations", 0))),
        "z_termination_reason": z_report.get("termination_reason"),
        "compact_backend": z_report.get("backend", backend),
        "xy_adjustment": xy_diag,
        "independent_verification": indep_ver,
        "scale_before": scale_before,
        "scale_after": scale_after,
    }
    return layout, diag
