#!/usr/bin/env python3
"""Level 1 Monotonic Relaxation XY Repair (C2+) with C++17 kernel acceleration.

Breaks the three bottlenecks of strict C2 repair while enforcing 5 hard constraints:
  (i)   Monotonic non-increasing overlaps: C_after <= C_before (0 new overlaps > 1e-9;
        removing existing 0-shared overlaps is unlocked and strongly rewarded).
  (ii)  Zero new non-member containments under BOTH Shapely `covers` and `contains`.
  (iii) Bounded mental-map displacement ||x_v - x_v^(0)||_2 <= r_max * span_core
        plus minimum vertex separation floor max(1e-3 * span_core, 0.25 * d_min_0).
  (iv)  Simple valid polygons, area ratio in [0.45, 2.2], and minimum interior angle
        floor (12 deg for faces starting >= 12 deg; (1 - tau_tol) * theta_0 with
        tau_tol <= 0.02 for already-acute faces).
  (v)   Strong objective penalty on excessive area expansion A / A^(0) > 1.35 to
        prevent 4-Dir projected false-positive blow-up.

Uses 3 move operators implemented in native/xy_repair_kernel.cpp:
  Op 1: Single-vertex multi-direction move (0-shared separation, FI escape,
        shape/angle gradient, regular-polygon target, centroid, compass).
  Op 2: Boundary vertex order local safe starrize / adjacent 2-opt (zero drift).
  Op 3: Small-group (2-4 vertex) cooperative cluster translation, micro-scale,
        and micro-rotation.
"""

from __future__ import annotations

import argparse
from collections import Counter
import copy
from ctypes import CDLL, POINTER, Structure, byref, c_double, c_int32
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from hashlib import sha256
from itertools import groupby
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
from types import SimpleNamespace
import time

import numpy as np
from scipy.spatial import cKDTree
import shapely
from shapely.geometry import Point, Polygon
from shapely.strtree import STRtree

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.tree_optimization_comparison_01.review_results import (
    make_geometry,
    overlap_pairs,
)
from experiments.visnotes_c2_repair_01.local_repair import (
    interior_min_angle_degrees,
    simple_ring_non_crossing,
)
from experiments.visnotes_final_bench_01.run_experiment import (
    independent_penetration_and_spans,
    independent_strtree_overlaps,
    prepare_projection_context,
    projected_crossing_counts,
)
from experiments.visnotes_metrics import overlap_bounds
from native.compact_search import DEFAULT_LIBRARY as COMPACT_NATIVE_LIB
from solve_layers import dsatur_coloring
import solve_layers_compact as slc
from solve_polygon_layout import PolygonProblem, face_metrics, hull_indices, signed_area

AREA_THRESHOLD = 1e-9
DEFAULT_DATASETS = (
    "cleaned_masuta_separated",
    "marseille_fixed",
    "dblp_tvcg",
    "dblp_tpami_2020",
)
DEFAULT_R_LEVELS = (
    ("r03", 0.03),
    ("r06", 0.06),
    ("r10", 0.10),
)


@dataclass(frozen=True)
class MonotonicRepairConfig:
    r_max: float = 0.06
    area_ratio_min: float = 0.45
    area_ratio_max: float = 2.20
    area_penalty_thresh: float = 1.35
    angle_floor_deg: float = 12.0
    angle_tol: float = 0.02
    angle_target_deg: float = 20.0
    w_ov0: float = 18.0
    w_ov_shared: float = 2.0
    w_fi: float = 4.0
    w_reg: float = 1.0
    w_ang: float = 0.05
    w_anch: float = 2.0
    w_area: float = 60.0
    max_sweeps: int = 40
    time_budget: float = 35.0
    enable_op1: bool = True
    enable_op2: bool = True
    enable_op3: bool = True


class _RepairInputC(Structure):
    _fields_ = [
        ("n_nodes", c_int32),
        ("m_faces", c_int32),
        ("x0", POINTER(c_double)),
        ("y0", POINTER(c_double)),
        ("face_offsets", POINTER(c_int32)),
        ("face_nodes", POINTER(c_int32)),
        ("init_ov_count", c_int32),
        ("init_ov_left", POINTER(c_int32)),
        ("init_ov_right", POINTER(c_int32)),
        ("init_ov_zero_shared", POINTER(c_int32)),
        ("init_cov_count", c_int32),
        ("init_cov_face", POINTER(c_int32)),
        ("init_cov_node", POINTER(c_int32)),
        ("init_con_count", c_int32),
        ("init_con_face", POINTER(c_int32)),
        ("init_con_node", POINTER(c_int32)),
        ("r_max", c_double),
        ("span_core", c_double),
        ("min_dist_floor", c_double),
        ("area_ratio_min", c_double),
        ("area_ratio_max", c_double),
        ("area_penalty_thresh", c_double),
        ("angle_floor_deg", c_double),
        ("angle_tol", c_double),
        ("angle_target_deg", c_double),
        ("w_ov0", c_double),
        ("w_ov_shared", c_double),
        ("w_fi", c_double),
        ("w_reg", c_double),
        ("w_ang", c_double),
        ("w_anch", c_double),
        ("w_area", c_double),
        ("max_sweeps", c_int32),
        ("time_budget", c_double),
        ("enable_op1", c_int32),
        ("enable_op2", c_int32),
        ("enable_op3", c_int32),
    ]


class _RepairOutputC(Structure):
    _fields_ = [
        ("out_x", POINTER(c_double)),
        ("out_y", POINTER(c_double)),
        ("out_face_nodes", POINTER(c_int32)),
        ("sweeps_completed", c_int32),
        ("op1_accepted", c_int32),
        ("op2_accepted", c_int32),
        ("op3_accepted", c_int32),
        ("op1_attempted", c_int32),
        ("op2_attempted", c_int32),
        ("op3_attempted", c_int32),
        ("energy_before", c_double),
        ("energy_after", c_double),
        ("ov0_before", c_int32),
        ("ov0_after", c_int32),
        ("ov_all_before", c_int32),
        ("ov_all_after", c_int32),
        ("cov_before", c_int32),
        ("cov_after", c_int32),
        ("con_before", c_int32),
        ("con_after", c_int32),
        ("elapsed_seconds", c_double),
    ]


_CACHED_KERNEL: CDLL | None = None


def default_kernel_path() -> Path:
    name = {
        "win32": "xy_repair_kernel.dll",
        "darwin": "libxy_repair_kernel.dylib",
    }.get(sys.platform, "libxy_repair_kernel.so")
    return REPO_ROOT / "native" / "build" / name


def ensure_native_kernel(force_rebuild: bool = False) -> CDLL:
    """Ensure native/xy_repair_kernel.cpp is compiled and load the shared library."""
    global _CACHED_KERNEL
    if _CACHED_KERNEL is not None and not force_rebuild:
        return _CACHED_KERNEL

    src = REPO_ROOT / "native" / "xy_repair_kernel.cpp"
    lib_path = default_kernel_path()
    needs_build = force_rebuild or not lib_path.exists()
    if not needs_build and src.exists():
        needs_build = src.stat().st_mtime > lib_path.stat().st_mtime

    if needs_build:
        compiler = shutil.which("c++" if sys.platform == "darwin" else "g++")
        if compiler is None:
            raise FileNotFoundError("C++ compiler (g++ / c++) not found to build xy_repair_kernel.")
        lib_path.parent.mkdir(parents=True, exist_ok=True)
        cmd = [compiler, "-O3", "-DNDEBUG", "-std=c++17"]
        if sys.platform == "win32":
            cmd.extend(["-shared", "-static-libstdc++", "-static-libgcc"])
        elif sys.platform == "darwin":
            cmd.append("-dynamiclib")
        else:
            cmd.extend(["-fPIC", "-shared"])
        cmd.extend([str(src), "-o", str(lib_path)])
        subprocess.run(cmd, check=True)

    lib = CDLL(str(lib_path))
    lib.run_monotonic_repair.argtypes = [POINTER(_RepairInputC), POINTER(_RepairOutputC)]
    lib.run_monotonic_repair.restype = c_int32
    _CACHED_KERNEL = lib
    return lib


def compute_span_stats(xy: np.ndarray) -> dict[str, float]:
    """Compute full XY span and outlier-robust 5-95% core span."""
    if len(xy) == 0:
        return {"x_span": 1.0, "y_span": 1.0, "span_full": 1.0, "core_span_q5_95": 1.0}
    x_span = float(np.ptp(xy[:, 0]))
    y_span = float(np.ptp(xy[:, 1]))
    span_full = max(x_span, y_span, 1e-9)
    q05, q95 = np.percentile(xy, [5, 95], axis=0)
    core_span = float(max(q95[0] - q05[0], q95[1] - q05[1]))
    if core_span <= 1e-9:
        core_span = span_full
    return {
        "x_span": x_span,
        "y_span": y_span,
        "span_full": span_full,
        "core_span_q5_95": core_span,
    }


def compute_nonmember_containments(data: dict) -> tuple[set[tuple[int, int]], set[tuple[int, int]]]:
    """Return (covers_pairs, contains_pairs) of {(hyperedge_idx, node_id)} via Shapely STRtree."""
    nodes = data["nodes"]
    xy = {n["id"]: (float(n["x"]), float(n["y"])) for n in nodes}
    node_ids = [n["id"] for n in nodes]
    points = [Point(float(n["x"]), float(n["y"])) for n in nodes]

    polygons: list[Polygon] = []
    poly_edge_indices: list[int] = []
    member_sets: list[set] = []
    for ei, edge in enumerate(data["hyperedges"]):
        ring_ids = list(dict.fromkeys(edge["nodes"]))
        if len(ring_ids) < 3:
            continue
        geom = Polygon([xy[nid] for nid in ring_ids])
        if not geom.is_valid:
            geom = geom.buffer(0)
        if geom is not None and not geom.is_empty and geom.area > AREA_THRESHOLD:
            polygons.append(geom)
            poly_edge_indices.append(ei)
            member_sets.append(set(ring_ids))

    if not polygons or not points:
        return set(), set()

    pt_tree = STRtree(points)
    covers_pairs: set[tuple[int, int]] = set()
    for p_idx, n_idx in pt_tree.query(polygons, predicate="covers").T:
        nid = node_ids[int(n_idx)]
        if nid not in member_sets[int(p_idx)]:
            covers_pairs.add((poly_edge_indices[int(p_idx)], nid))

    contains_pairs: set[tuple[int, int]] = set()
    for p_idx, n_idx in pt_tree.query(polygons, predicate="contains").T:
        nid = node_ids[int(n_idx)]
        if nid not in member_sets[int(p_idx)]:
            contains_pairs.add((poly_edge_indices[int(p_idx)], nid))

    return covers_pairs, contains_pairs


def compute_overlap_breakdown(data: dict) -> dict:
    """Compute exact overlap pairs split into 0-shared and >=1-shared via Shapely STRtree."""
    overlaps = independent_strtree_overlaps(data)
    edge_sets = [set(e["nodes"]) for e in data["hyperedges"]]
    zero_shared = tuple((a, b) for a, b in overlaps if not (edge_sets[a] & edge_sets[b]))
    shared = tuple((a, b) for a, b in overlaps if (edge_sets[a] & edge_sets[b]))
    bounds = overlap_bounds(len(data["hyperedges"]), overlaps)
    return {
        "overlaps": overlaps,
        "zero_shared": zero_shared,
        "shared": shared,
        "total_count": len(overlaps),
        "zero_shared_count": len(zero_shared),
        "shared_count": len(shared),
        "bounds": bounds,
    }


def compute_knn_preservation(xy0: np.ndarray, xy1: np.ndarray, k: int) -> float:
    """Fraction of k-nearest neighbors preserved per vertex (averaged over all vertices)."""
    n = len(xy0)
    if n <= 1:
        return 1.0
    k_eff = min(k, n - 1)
    idx0 = cKDTree(xy0).query(xy0, k=k_eff + 1)[1][:, 1:]
    idx1 = cKDTree(xy1).query(xy1, k=k_eff + 1)[1][:, 1:]
    if k_eff == 1:
        idx0 = idx0.reshape(n, 1)
        idx1 = idx1.reshape(n, 1)
    preserved = 0.0
    for i in range(n):
        preserved += len(set(idx0[i].tolist()) & set(idx1[i].tolist())) / k_eff
    return float(preserved / n)


def compute_procrustes_residual(xy0: np.ndarray, xy1: np.ndarray) -> float:
    """Normalized orthogonal Procrustes disparity in [0, 1] between xy0 and xy1."""
    if len(xy0) < 2:
        return 0.0
    a = xy0 - xy0.mean(axis=0, keepdims=True)
    b = xy1 - xy1.mean(axis=0, keepdims=True)
    na = float(np.linalg.norm(a))
    nb = float(np.linalg.norm(b))
    if na <= 1e-12 or nb <= 1e-12:
        return 0.0
    a /= na
    b /= nb
    u, s, vt = np.linalg.svd(a.T @ b)
    r = u @ vt
    aligned = b @ r.T
    return float(np.sum((a - aligned) ** 2))


def compute_mental_map_metrics(
    xy0: np.ndarray,
    xy1: np.ndarray,
    span_core: float,
    span_full: float,
    min_dist_floor: float,
) -> dict:
    disp = np.linalg.norm(xy1 - xy0, axis=1) if len(xy0) else np.zeros(1)
    dmin0 = float(cKDTree(xy0).query(xy0, k=2)[0][:, 1].min()) if len(xy0) > 1 else math.inf
    dmin1 = float(cKDTree(xy1).query(xy1, k=2)[0][:, 1].min()) if len(xy1) > 1 else math.inf
    return {
        "max_disp_world": float(np.max(disp)),
        "p95_disp_world": float(np.percentile(disp, 95)),
        "mean_disp_world": float(np.mean(disp)),
        "max_disp_norm_core": float(np.max(disp) / max(span_core, 1e-9)),
        "p95_disp_norm_core": float(np.percentile(disp, 95) / max(span_core, 1e-9)),
        "mean_disp_norm_core": float(np.mean(disp) / max(span_core, 1e-9)),
        "max_disp_norm_full": float(np.max(disp) / max(span_full, 1e-9)),
        "mean_disp_norm_full": float(np.mean(disp) / max(span_full, 1e-9)),
        "moved_vertex_count": int(np.count_nonzero(disp > 1e-9)),
        "knn_preservation_k5": compute_knn_preservation(xy0, xy1, 5),
        "knn_preservation_k10": compute_knn_preservation(xy0, xy1, 10),
        "procrustes_residual": compute_procrustes_residual(xy0, xy1),
        "min_node_distance_before": dmin0 if math.isfinite(dmin0) else None,
        "min_node_distance_after": dmin1 if math.isfinite(dmin1) else None,
        "min_dist_floor": float(min_dist_floor),
    }


def compute_shape_summary(data: dict, base_areas: dict[int, float] | None = None) -> dict:
    prob = PolygonProblem(data)
    xy = prob.initial
    regs: list[float] = []
    deficits: list[float] = []
    min_angles: list[float] = []
    area_ratios: list[float] = []
    invalid_faces = 0
    degenerate_faces = 0
    concave_faces = 0
    acute_lt15 = 0
    faces_area_gt_135 = 0

    for fi in prob.faces:
        pts = xy[prob.members[fi]]
        poly = Polygon(pts)
        if not poly.is_valid or poly.is_empty or not simple_ring_non_crossing(pts):
            invalid_faces += 1
        area = abs(float(signed_area(pts)))
        if area < 1e-12:
            degenerate_faces += 1
        hull_area = abs(float(signed_area(pts[hull_indices(pts)])))
        deficit = max(0.0, 1.0 - area / max(hull_area, 1e-15))
        if deficit > 1e-7:
            concave_faces += 1
        perim = float(np.linalg.norm(pts - np.roll(pts, -1, axis=0), axis=1).sum())
        n = len(pts)
        reg = float(perim * perim / max(4.0 * n * math.tan(math.pi / n) * area, 1e-15))
        ang = interior_min_angle_degrees(pts)
        if ang < 15.0:
            acute_lt15 += 1
        regs.append(reg)
        deficits.append(deficit)
        min_angles.append(ang)
        if base_areas is not None and fi in base_areas and base_areas[fi] > 1e-15:
            ar = area / base_areas[fi]
            area_ratios.append(ar)
            if ar > 1.35:
                faces_area_gt_135 += 1

    return {
        "face_count": len(prob.faces),
        "invalid_faces": invalid_faces,
        "degenerate_faces": degenerate_faces,
        "concave_faces": concave_faces,
        "acute_lt15_count": acute_lt15,
        "mean_regularity_ratio": float(np.mean(regs)) if regs else 1.0,
        "median_regularity_ratio": float(np.median(regs)) if regs else 1.0,
        "max_regularity_ratio": float(np.max(regs)) if regs else 1.0,
        "mean_hull_deficit": float(np.mean(deficits)) if deficits else 0.0,
        "min_angle_min_deg": float(np.min(min_angles)) if min_angles else 0.0,
        "min_angle_median_deg": float(np.median(min_angles)) if min_angles else 0.0,
        "min_angle_mean_deg": float(np.mean(min_angles)) if min_angles else 0.0,
        "area_ratio_min": float(np.min(area_ratios)) if area_ratios else 1.0,
        "area_ratio_max": float(np.max(area_ratios)) if area_ratios else 1.0,
        "faces_area_gt_135": faces_area_gt_135,
    }


def verify_monotonic_invariants(
    before_data: dict,
    after_data: dict,
    *,
    r_max: float,
    span_core: float | None = None,
    min_dist_floor: float | None = None,
    area_ratio_min: float = 0.45,
    area_ratio_max: float = 2.20,
    angle_floor_deg: float = 12.0,
    angle_tol: float = 0.02,
) -> dict:
    """Independently verify all 5 hard constraints using Shapely STRtree & exact geometry."""
    p0 = PolygonProblem(before_data)
    p1 = PolygonProblem(after_data)

    # 1. Exact node IDs, edge IDs, and hyperedge membership multiset preservation
    membership_ok = (
        p0.ids == p1.ids
        and len(before_data["hyperedges"]) == len(after_data["hyperedges"])
        and all(
            e0["id"] == e1["id"] and Counter(e0["nodes"]) == Counter(e1["nodes"])
            for e0, e1 in zip(before_data["hyperedges"], after_data["hyperedges"])
        )
    )

    xy0 = p0.initial
    xy1 = p1.initial
    spans0 = compute_span_stats(xy0)
    sc = spans0["core_span_q5_95"] if span_core is None else float(span_core)
    dmin0 = float(cKDTree(xy0).query(xy0, k=2)[0][:, 1].min()) if len(xy0) > 1 else math.inf
    floor = max(1e-3 * sc, 0.25 * dmin0) if min_dist_floor is None else float(min_dist_floor)

    # 2. Monotonic non-increasing overlaps: C_after <= C_before
    ov0_info = compute_overlap_breakdown(before_data)
    ov1_info = compute_overlap_breakdown(after_data)
    ov0_set = set(ov0_info["overlaps"])
    ov1_set = set(ov1_info["overlaps"])
    added_ov = sorted(ov1_set - ov0_set)
    removed_ov = sorted(ov0_set - ov1_set)
    edge_sets = [set(e["nodes"]) for e in before_data["hyperedges"]]
    removed_ov0 = [pair for pair in removed_ov if not (edge_sets[pair[0]] & edge_sets[pair[1]])]
    added_ov0 = [pair for pair in added_ov if not (edge_sets[pair[0]] & edge_sets[pair[1]])]

    # 3. Zero added non-member containments (BOTH covers and contains)
    cov0, con0 = compute_nonmember_containments(before_data)
    cov1, con1 = compute_nonmember_containments(after_data)
    added_cov = sorted(cov1 - cov0)
    removed_cov = sorted(cov0 - cov1)
    added_con = sorted(con1 - con0)
    removed_con = sorted(con0 - con1)

    # 4. Displacement bound & vertex separation guard
    disps = np.linalg.norm(xy1 - xy0, axis=1) if len(xy0) else np.zeros(1)
    max_disp = float(np.max(disps))
    max_disp_allowed = r_max * sc
    disp_ok = max_disp <= max_disp_allowed + 1e-8

    dist_guard_ok = True
    if len(xy0) > 1:
        # Check every pair closer than `floor` in after layout
        tree1 = cKDTree(xy1)
        close_pairs = tree1.query_pairs(r=floor - 1e-9)
        for u, v in close_pairs:
            d_before = float(np.linalg.norm(xy0[u] - xy0[v]))
            d_after = float(np.linalg.norm(xy1[u] - xy1[v]))
            if d_before >= floor - 1e-12:
                dist_guard_ok = False
                break
            if d_after < d_before - 1e-9:
                dist_guard_ok = False
                break

    # 5. Simplicity, area ratio [0.45, 2.2], minimum interior angle floor
    base_areas: dict[int, float] = {}
    all_valid = True
    area_ok = True
    angle_ok = True
    reordered_faces = 0
    worst_angle_violation = 0.0
    for fi in p0.faces:
        if before_data["hyperedges"][fi]["nodes"] != after_data["hyperedges"][fi]["nodes"]:
            reordered_faces += 1
        pts0 = xy0[p0.members[fi]]
        pts1 = xy1[p1.members[fi]]
        a0 = abs(float(signed_area(pts0)))
        a1 = abs(float(signed_area(pts1)))
        base_areas[fi] = a0
        poly1 = Polygon(pts1)
        if not poly1.is_valid or poly1.is_empty or a1 < 1e-12 or not simple_ring_non_crossing(pts1):
            all_valid = False
        if a0 > 1e-15:
            ar = a1 / a0
            if ar < area_ratio_min - 1e-6 or ar > area_ratio_max + 1e-6:
                area_ok = False
        ang0 = interior_min_angle_degrees(pts0)
        ang1 = interior_min_angle_degrees(pts1)
        req_ang = angle_floor_deg if ang0 >= angle_floor_deg else ang0 * (1.0 - angle_tol)
        if ang1 < req_ang - 1e-5:
            angle_ok = False
            worst_angle_violation = max(worst_angle_violation, req_ang - ang1)

    checks = {
        "membership_preserved": membership_ok,
        "overlap_monotone_nonincreasing": len(added_ov) == 0,
        "zero_added_nonmember_covers": len(added_cov) == 0,
        "zero_added_nonmember_contains": len(added_con) == 0,
        "bounded_displacement": disp_ok,
        "min_node_distance_guarded": dist_guard_ok,
        "all_faces_simple_and_valid": all_valid,
        "area_ratio_within_bounds": area_ok,
        "min_angle_floor_satisfied": angle_ok,
    }

    shape_before = compute_shape_summary(before_data, base_areas)
    shape_after = compute_shape_summary(after_data, base_areas)
    mental_map = compute_mental_map_metrics(xy0, xy1, sc, spans0["span_full"], floor)

    return {
        "passed": all(checks.values()),
        "checks": checks,
        "reordered_faces_count": reordered_faces,
        "worst_angle_violation_deg": worst_angle_violation,
        "overlap_changes": {
            "total_before": ov0_info["total_count"],
            "total_after": ov1_info["total_count"],
            "total_removed": len(removed_ov),
            "total_added": len(added_ov),
            "zero_shared_before": ov0_info["zero_shared_count"],
            "zero_shared_after": ov1_info["zero_shared_count"],
            "zero_shared_removed": len(removed_ov0),
            "zero_shared_added": len(added_ov0),
            "shared_before": ov0_info["shared_count"],
            "shared_after": ov1_info["shared_count"],
            "shared_removed": len(removed_ov) - len(removed_ov0),
            "clique_lower_bound_before": ov0_info["bounds"]["clique_lower_bound"],
            "clique_lower_bound_after": ov1_info["bounds"]["clique_lower_bound"],
            "dsatur_k_before": ov0_info["bounds"]["dsatur_upper_bound"],
            "dsatur_k_after": ov1_info["bounds"]["dsatur_upper_bound"],
            "added_sample": added_ov[:10],
        },
        "nonmember_containment": {
            "covers_before": len(cov0),
            "covers_after": len(cov1),
            "covers_removed": len(removed_cov),
            "covers_added": len(added_cov),
            "contains_before": len(con0),
            "contains_after": len(con1),
            "contains_removed": len(removed_con),
            "contains_added": len(added_con),
            "added_covers_sample": added_cov[:10],
            "added_contains_sample": added_con[:10],
        },
        "shape_quality": {
            "before": shape_before,
            "after": shape_after,
        },
        "mental_map": mental_map,
    }


def repair_monotonic_xy(
    data: dict,
    config: MonotonicRepairConfig | None = None,
) -> tuple[dict, dict]:
    """Run Level 1 Monotonic Relaxation XY Repair (C2+) via C++17 kernel + Shapely verification."""
    cfg = MonotonicRepairConfig() if config is None else config
    t_all = time.perf_counter()

    prob = PolygonProblem(data)
    xy0 = prob.initial
    n_nodes = prob.n
    faces = prob.faces
    m_faces = len(faces)
    edge_to_face = {ei: fi for fi, ei in enumerate(faces)}

    spans = compute_span_stats(xy0)
    span_core = spans["core_span_q5_95"]
    dmin0 = float(cKDTree(xy0).query(xy0, k=2)[0][:, 1].min()) if n_nodes > 1 else math.inf
    min_dist_floor = max(1e-3 * span_core, 0.25 * dmin0) if math.isfinite(dmin0) else 1e-3 * span_core

    # Precompute exact initial overlaps & non-member containments with Shapely STRtree
    t_pre = time.perf_counter()
    ov_info = compute_overlap_breakdown(data)
    cov0, con0 = compute_nonmember_containments(data)
    pre_seconds = time.perf_counter() - t_pre

    # Flatten face rings for C++ ABI
    face_offsets = [0]
    face_nodes_flat: list[int] = []
    for ei in faces:
        mems = prob.members[ei].tolist()
        face_nodes_flat.extend(mems)
        face_offsets.append(len(face_nodes_flat))

    # Map overlaps (hyperedge indices -> face indices 0..m_faces-1)
    edge_sets = [set(e["nodes"]) for e in data["hyperedges"]]
    ov_left, ov_right, ov_z0 = [], [], []
    for a, b in ov_info["overlaps"]:
        if a in edge_to_face and b in edge_to_face:
            fa, fb = edge_to_face[a], edge_to_face[b]
            if fa > fb:
                fa, fb = fb, fa
            ov_left.append(fa)
            ov_right.append(fb)
            ov_z0.append(0 if (edge_sets[a] & edge_sets[b]) else 1)

    cov_face, cov_node = [], []
    for ei, nid in sorted(cov0):
        if ei in edge_to_face:
            cov_face.append(edge_to_face[ei])
            cov_node.append(prob.index[nid])

    con_face, con_node = [], []
    for ei, nid in sorted(con0):
        if ei in edge_to_face:
            con_face.append(edge_to_face[ei])
            con_node.append(prob.index[nid])

    # Prepare contiguous numpy buffers
    x0_arr = np.ascontiguousarray(xy0[:, 0], dtype=np.float64)
    y0_arr = np.ascontiguousarray(xy0[:, 1], dtype=np.float64)
    foff_arr = np.ascontiguousarray(face_offsets, dtype=np.int32)
    fnod_arr = np.ascontiguousarray(face_nodes_flat, dtype=np.int32)
    ovl_arr = np.ascontiguousarray(ov_left, dtype=np.int32)
    ovr_arr = np.ascontiguousarray(ov_right, dtype=np.int32)
    ovz_arr = np.ascontiguousarray(ov_z0, dtype=np.int32)
    covf_arr = np.ascontiguousarray(cov_face, dtype=np.int32)
    covn_arr = np.ascontiguousarray(cov_node, dtype=np.int32)
    conf_arr = np.ascontiguousarray(con_face, dtype=np.int32)
    conn_arr = np.ascontiguousarray(con_node, dtype=np.int32)

    out_x = np.empty(n_nodes, dtype=np.float64)
    out_y = np.empty(n_nodes, dtype=np.float64)
    out_fnod = np.empty(max(len(face_nodes_flat), 1), dtype=np.int32)

    def _ptr_d(arr: np.ndarray):
        return arr.ctypes.data_as(POINTER(c_double)) if arr.size > 0 else None

    def _ptr_i(arr: np.ndarray):
        return arr.ctypes.data_as(POINTER(c_int32)) if arr.size > 0 else None

    c_in = _RepairInputC(
        n_nodes=n_nodes,
        m_faces=m_faces,
        x0=_ptr_d(x0_arr),
        y0=_ptr_d(y0_arr),
        face_offsets=_ptr_i(foff_arr),
        face_nodes=_ptr_i(fnod_arr),
        init_ov_count=len(ov_left),
        init_ov_left=_ptr_i(ovl_arr),
        init_ov_right=_ptr_i(ovr_arr),
        init_ov_zero_shared=_ptr_i(ovz_arr),
        init_cov_count=len(cov_face),
        init_cov_face=_ptr_i(covf_arr),
        init_cov_node=_ptr_i(covn_arr),
        init_con_count=len(con_face),
        init_con_face=_ptr_i(conf_arr),
        init_con_node=_ptr_i(conn_arr),
        r_max=float(cfg.r_max),
        span_core=float(span_core),
        min_dist_floor=float(min_dist_floor),
        area_ratio_min=float(cfg.area_ratio_min),
        area_ratio_max=float(cfg.area_ratio_max),
        area_penalty_thresh=float(cfg.area_penalty_thresh),
        angle_floor_deg=float(cfg.angle_floor_deg),
        angle_tol=float(cfg.angle_tol),
        angle_target_deg=float(cfg.angle_target_deg),
        w_ov0=float(cfg.w_ov0),
        w_ov_shared=float(cfg.w_ov_shared),
        w_fi=float(cfg.w_fi),
        w_reg=float(cfg.w_reg),
        w_ang=float(cfg.w_ang),
        w_anch=float(cfg.w_anch),
        w_area=float(cfg.w_area),
        max_sweeps=int(cfg.max_sweeps),
        time_budget=float(cfg.time_budget),
        enable_op1=1 if cfg.enable_op1 else 0,
        enable_op2=1 if cfg.enable_op2 else 0,
        enable_op3=1 if cfg.enable_op3 else 0,
    )
    c_out = _RepairOutputC(
        out_x=_ptr_d(out_x),
        out_y=_ptr_d(out_y),
        out_face_nodes=_ptr_i(out_fnod),
    )

    lib = ensure_native_kernel()
    rc = lib.run_monotonic_repair(byref(c_in), byref(c_out))
    if rc != 0:
        raise RuntimeError(f"Native xy_repair_kernel failed with exit code {rc}")

    # Reconstruct repaired hypergraph JSON (preserving all metadata & strip stale layers/overlaps)
    repaired = copy.deepcopy(data)
    repaired.pop("overlaps", None)
    for idx, node in enumerate(repaired["nodes"]):
        node["x"] = float(out_x[idx])
        node["y"] = float(out_y[idx])
    for fi, ei in enumerate(faces):
        s, e = face_offsets[fi], face_offsets[fi + 1]
        new_node_ids = [prob.ids[int(u)] for u in out_fnod[s:e]]
        repaired["hyperedges"][ei]["nodes"] = new_node_ids
    for edge in repaired["hyperedges"]:
        edge.pop("layer", None)

    # Independent Shapely verification of all 5 hard constraints
    t_ver = time.perf_counter()
    verification = verify_monotonic_invariants(
        data,
        repaired,
        r_max=cfg.r_max,
        span_core=span_core,
        min_dist_floor=min_dist_floor,
        area_ratio_min=cfg.area_ratio_min,
        area_ratio_max=cfg.area_ratio_max,
        angle_floor_deg=cfg.angle_floor_deg,
        angle_tol=cfg.angle_tol,
    )
    ver_seconds = time.perf_counter() - t_ver
    if not verification["passed"]:
        raise RuntimeError(
            f"Monotonic repair post-verification FAILED: {verification['checks']} "
            f"(ov_added={verification['overlap_changes']['added_sample']}, "
            f"cov_added={verification['nonmember_containment']['added_covers_sample']}, "
            f"con_added={verification['nonmember_containment']['added_contains_sample']}, "
            f"worst_angle_viol={verification['worst_angle_violation_deg']})"
        )

    repair_report = {
        "backend": "native_cpp",
        "config": {
            **asdict(cfg),
            "span_core": float(span_core),
            "span_full": float(spans["span_full"]),
            "max_displacement_world": float(cfg.r_max * span_core),
            "min_dist_floor": float(min_dist_floor),
        },
        "timing": {
            "preprocessing_seconds": pre_seconds,
            "kernel_seconds": float(c_out.elapsed_seconds),
            "verification_seconds": ver_seconds,
            "total_xy_seconds": time.perf_counter() - t_all,
        },
        "sweeps_completed": int(c_out.sweeps_completed),
        "op_accepted_counts": {
            "op1_single_vertex": int(c_out.op1_accepted),
            "op2_boundary_reorder": int(c_out.op2_accepted),
            "op3_cluster_move": int(c_out.op3_accepted),
            "total": int(c_out.op1_accepted + c_out.op2_accepted + c_out.op3_accepted),
        },
        "op_attempted_counts": {
            "op1_single_vertex": int(c_out.op1_attempted),
            "op2_boundary_reorder": int(c_out.op2_attempted),
            "op3_cluster_move": int(c_out.op3_attempted),
            "total": int(c_out.op1_attempted + c_out.op2_attempted + c_out.op3_attempted),
        },
        "energy": {
            "before": float(c_out.energy_before),
            "after": float(c_out.energy_after),
            "delta": float(c_out.energy_after - c_out.energy_before),
        },
        "kernel_counts": {
            "ov0_before": int(c_out.ov0_before),
            "ov0_after": int(c_out.ov0_after),
            "ov_all_before": int(c_out.ov_all_before),
            "ov_all_after": int(c_out.ov_all_after),
            "cov_before": int(c_out.cov_before),
            "cov_after": int(c_out.cov_after),
            "con_before": int(c_out.con_before),
            "con_after": int(c_out.con_after),
        },
        "verification": verification,
    }
    return repaired, repair_report


def solve_layers_proj35_4dir(
    data: dict,
    *,
    proj_weight: float = 1.0,
    seed: int = 0,
    time_budget: float = 15.0,
    max_iterations: int = 20_000,
) -> tuple[dict, dict, dict]:
    """Run C1 layer assignment (`proj35_4dir`, native backend) and independently verify."""
    cfg = slc.Config(
        method="anneal",
        objective="hybrid",
        alpha=0.25,
        gamma=0.25,
        seed=seed,
        reg=1e-5,
        max_iterations=max_iterations,
        time_budget=time_budget,
        z_align=True,
        penetration_mode="inclusive",
        proj_weight=proj_weight,
        proj_mode="4dir",
    )
    layout, solver_report = slc.solve(
        data,
        cfg,
        backend="native",
        native_library=COMPACT_NATIVE_LIB,
    )

    # Independent verification of layer feasibility + P(z) + 4-dir projected FP/TP
    overlaps = independent_strtree_overlaps(layout)
    levels = tuple(int(e["layer"]) for e in layout["hyperedges"])
    same_layer_violations = sum(1 for a, b in overlaps if levels[a] == levels[b])
    if same_layer_violations != 0:
        raise RuntimeError(f"C1 layer assignment has {same_layer_violations} same-layer overlap violations!")

    pen = independent_penetration_and_spans(layout, levels)
    edge_sets = [set(e["nodes"]) for e in layout["hyperedges"]]
    n_edges = len(edge_sets)
    pair_counts = [
        (i, j, len(edge_sets[i] & edge_sets[j]))
        for i in range(n_edges)
        for j in range(i + 1, n_edges)
        if edge_sets[i] & edge_sets[j]
    ]
    geom = SimpleNamespace(data=layout, size=n_edges, pair_counts=pair_counts)
    proj_ctx = prepare_projection_context(geom)
    fps, tps = [], []
    for az in (45, 135, 225, 315):
        c = projected_crossing_counts(proj_ctx, levels, elevation=35, azimuth=float(az))
        fps.append(c["projected_crossing_fp"])
        tps.append(c["projected_crossing_tp"])

    m = solver_report["metrics"]
    summary = {
        "K": int(m["used_layer_count"]),
        "B": float(m["pillar_length"]),
        "P": int(pen["pillar_penetration_count"]),
        "P_strict": int(pen["strict_interior_penetration_count"]),
        "P_boundary": int(pen["boundary_layer_coincidence_count"]),
        "l2_scaled_qp": float(m["l2_scaled_qp"]),
        "worst_vertex_span": int(pen["worst_vertex_span"]),
        "proj35_4dir_mean_fp": float(np.mean(fps)),
        "proj35_4dir_max_fp": int(max(fps)),
        "proj35_4dir_mean_tp": float(np.mean(tps)),
        "overlap_violation_count": int(same_layer_violations),
        "solver_backend": solver_report["backend"],
        "solver_iterations": int(solver_report["iterations"]),
        "solver_elapsed_seconds": float(solver_report["elapsed_seconds"]),
        "solver_termination_reason": solver_report["termination_reason"],
    }
    return layout, solver_report, summary


def _root_rel(path: Path) -> str:
    resolved = path.resolve()
    root = REPO_ROOT.resolve()
    return resolved.relative_to(root).as_posix() if resolved.is_relative_to(root) else str(resolved)


def run_level1_case(
    input_path: Path,
    output_dir: Path,
    *,
    dataset: str,
    level_id: str,
    config: MonotonicRepairConfig,
    solver_time_budget: float = 15.0,
    solver_seed: int = 0,
    proj_weight: float = 1.0,
    overwrite: bool = False,
) -> dict:
    """Execute Level 1 monotonic repair + C1 proj35_4dir layer assignment and write outputs."""
    layout_path = output_dir / "layout.json"
    report_path = output_dir / "report.json"
    if not overwrite and (layout_path.exists() or report_path.exists()):
        raise FileExistsError(f"Output already exists in {output_dir}; pass --overwrite to replace.")

    raw_bytes = input_path.read_bytes()
    data = json.loads(raw_bytes.decode("utf-8-sig"))

    repaired_xy, repair_report = repair_monotonic_xy(data, config)
    layout, solver_report, layer_summary = solve_layers_proj35_4dir(
        repaired_xy,
        proj_weight=proj_weight,
        seed=solver_seed,
        time_budget=solver_time_budget,
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    layout_text = json.dumps(layout, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    layout_path.write_text(layout_text, encoding="utf-8", newline="\n")

    ver = repair_report["verification"]
    full_report = {
        "dataset": dataset,
        "level_id": level_id,
        "r_max": config.r_max,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "input_path": _root_rel(input_path),
        "input_sha256": sha256(raw_bytes).hexdigest(),
        "layout_path": _root_rel(layout_path),
        "layout_sha256": sha256(layout_text.encode("utf-8")).hexdigest(),
        "backend": repair_report["backend"],
        "config": repair_report["config"],
        "timing": {
            **repair_report["timing"],
            "solver_seconds": layer_summary["solver_elapsed_seconds"],
            "total_seconds": repair_report["timing"]["total_xy_seconds"] + layer_summary["solver_elapsed_seconds"],
        },
        "sweeps_completed": repair_report["sweeps_completed"],
        "op_accepted_counts": repair_report["op_accepted_counts"],
        "op_attempted_counts": repair_report["op_attempted_counts"],
        "energy": repair_report["energy"],
        "overlap_changes": ver["overlap_changes"],
        "nonmember_containment": ver["nonmember_containment"],
        "shape_quality": ver["shape_quality"],
        "mental_map": ver["mental_map"],
        "layer_solution": layer_summary,
        "metrics": {
            **solver_report["metrics"],
            "proj35_4dir_mean_fp": layer_summary["proj35_4dir_mean_fp"],
            "proj35_4dir_max_fp": layer_summary["proj35_4dir_max_fp"],
            "proj35_4dir_mean_tp": layer_summary["proj35_4dir_mean_tp"],
        },
        "verification": {
            "passed": ver["passed"],
            "checks": ver["checks"],
            "reordered_faces_count": ver["reordered_faces_count"],
            "worst_angle_violation_deg": ver["worst_angle_violation_deg"],
        },
        "solver": {
            "backend": solver_report["backend"],
            "settings": solver_report["settings"],
            "iterations": solver_report["iterations"],
            "elapsed_seconds": solver_report["elapsed_seconds"],
            "termination_reason": solver_report["termination_reason"],
            "optimized_value": solver_report["optimized_value"],
            "clique_lower_bound": solver_report["clique_lower_bound"],
            "dsatur_upper_bound": solver_report["dsatur_upper_bound"],
        },
    }

    report_text = json.dumps(full_report, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    report_path.write_text(report_text, encoding="utf-8", newline="\n")
    return full_report


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, help="Single input JSON file (optional; omit for batch mode).")
    parser.add_argument("--output-dir", type=Path, help="Output directory for single-case mode.")
    parser.add_argument("--dataset", type=str, default="custom", help="Dataset label for single-case mode.")
    parser.add_argument("--level-id", type=str, default=None, help="Level ID for single-case mode.")
    parser.add_argument("--r-max", type=float, default=0.06, help="Max displacement ratio (single-case mode).")
    parser.add_argument("--datasets", nargs="+", default=list(DEFAULT_DATASETS), help="Datasets for batch mode.")
    parser.add_argument(
        "--r-levels",
        nargs="+",
        default=["0.03", "0.06", "0.10"],
        help="r_max levels for batch mode (e.g. 0.03 0.06 0.10).",
    )
    parser.add_argument(
        "--levels-root",
        type=Path,
        default=REPO_ROOT / "results" / "experiments" / "visnotes_xy_constraint_study_01" / "levels",
    )
    parser.add_argument("--time-budget", type=float, default=35.0, help="XY repair time budget (seconds).")
    parser.add_argument("--tpami-time-budget", type=float, default=55.0, help="XY repair budget for dblp_tpami_2020.")
    parser.add_argument("--max-sweeps", type=int, default=40)
    parser.add_argument("--solver-time-budget", type=float, default=15.0)
    parser.add_argument("--solver-seed", type=int, default=0)
    parser.add_argument("--proj-weight", type=float, default=1.0)
    parser.add_argument("--overwrite", action="store_true")
    return parser.parse_args(argv)


def _format_r_tag(r_max: float) -> str:
    return f"r{int(round(r_max * 100)):02d}"


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    ensure_native_kernel()

    if args.input is not None:
        if args.output_dir is None:
            raise ValueError("--output-dir is required when --input is specified.")
        level_id = args.level_id or f"L1_mono_{_format_r_tag(args.r_max)}"
        cfg = MonotonicRepairConfig(
            r_max=args.r_max,
            max_sweeps=args.max_sweeps,
            time_budget=args.time_budget,
        )
        rep = run_level1_case(
            args.input,
            args.output_dir,
            dataset=args.dataset,
            level_id=level_id,
            config=cfg,
            solver_time_budget=args.solver_time_budget,
            solver_seed=args.solver_seed,
            proj_weight=args.proj_weight,
            overwrite=args.overwrite,
        )
        _print_summary(rep)
        return 0

    # Batch mode over L05_packed inputs
    r_values = [float(v) for v in args.r_levels]
    for ds in args.datasets:
        packed_in = args.levels_root / ds / "L05_packed" / "input_packed.json"
        if not packed_in.exists():
            raise FileNotFoundError(f"Missing L05_packed input: {packed_in}")
        budget = args.tpami_time_budget if ds == "dblp_tpami_2020" else args.time_budget
        for r_val in r_values:
            tag = _format_r_tag(r_val)
            level_id = f"L1_mono_{tag}"
            out_dir = args.levels_root / ds / level_id
            cfg = MonotonicRepairConfig(
                r_max=r_val,
                max_sweeps=args.max_sweeps,
                time_budget=budget,
            )
            print(f"=== Running {ds} / {level_id} (r_max={r_val:.2f}, budget={budget:.0f}s) ===", flush=True)
            rep = run_level1_case(
                packed_in,
                out_dir,
                dataset=ds,
                level_id=level_id,
                config=cfg,
                solver_time_budget=args.solver_time_budget,
                solver_seed=args.solver_seed,
                proj_weight=args.proj_weight,
                overwrite=args.overwrite,
            )
            _print_summary(rep)
    return 0


def _print_summary(rep: dict) -> None:
    ov = rep["overlap_changes"]
    nc = rep["nonmember_containment"]
    sb = rep["shape_quality"]["before"]
    sa = rep["shape_quality"]["after"]
    mm = rep["mental_map"]
    ls = rep["layer_solution"]
    ops = rep["op_accepted_counts"]
    print(
        f"  [{rep['dataset']} / {rep['level_id']}] "
        f"PASS={rep['verification']['passed']} sweeps={rep['sweeps_completed']} "
        f"t_xy={rep['timing']['kernel_seconds']:.2f}s "
        f"ops=(1:{ops['op1_single_vertex']}, 2:{ops['op2_boundary_reorder']}, 3:{ops['op3_cluster_move']}) | "
        f"|C|:{ov['total_before']}->{ov['total_after']} (-{ov['total_removed']}, C0:-{ov['zero_shared_removed']}) | "
        f"FI(cov/con):{nc['covers_before']}->{nc['covers_after']}/{nc['contains_before']}->{nc['contains_after']} | "
        f"reg:{sb['mean_regularity_ratio']:.3f}->{sa['mean_regularity_ratio']:.3f} (max:{sb['max_regularity_ratio']:.1f}->{sa['max_regularity_ratio']:.1f}) | "
        f"<15°:{sb['acute_lt15_count']}->{sa['acute_lt15_count']} minAng:{sb['min_angle_min_deg']:.2f}->{sa['min_angle_min_deg']:.2f} | "
        f"disp_core={mm['max_disp_norm_core']:.4f} kNN5={mm['knn_preservation_k5']:.3f} | "
        f"K={ls['K']} B={ls['B']:.0f} P={ls['P']} FP4={ls['proj35_4dir_mean_fp']:.1f}",
        flush=True,
    )


if __name__ == "__main__":
    raise SystemExit(main())
