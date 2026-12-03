"""Three-constraint safe local XY shape repair grounded in Qu et al. (2017) §4.

Hard invariants enforced on every accepted vertex move and verified globally:
  1. Exact invariance of polygon overlap graph C (0 added, 0 removed edges).
  2. Exact invariance of layer count K and existing coloring/assignment
     (0 layer conflicts) plus 0 newly added non-member vertex-face containments.
  3. Zero polygon quality regression (shape-tolerance = 0.0: 0 worsened faces,
     0 invalid/degenerate/self-crossing faces, minimum_node_distance > 0).
"""

from __future__ import annotations

import copy
from dataclasses import dataclass
import math
from pathlib import Path
import sys
import time

import numpy as np
from scipy.spatial import cKDTree
import shapely
from shapely.geometry import Point, Polygon
from shapely.strtree import STRtree

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.tree_optimization_comparison_01.review_results import overlap_pairs
from experiments.visnotes_metrics import overlap_bounds
from experiments.visnotes_revision_01.data.clean_masuta import separate_coordinate_collisions
from polygon_layout.polygon_quality import all_face_judgment, judge_face_metrics
from solve_layers import dsatur_coloring
from solve_polygon_layout import PolygonProblem, face_metrics, measure, signed_area

AREA_THRESHOLD = 1e-9
DEFAULT_MIN_NODE_DIST_FLOOR = 1e-4


@dataclass(frozen=True)
class RepairConfig:
    max_sweeps: int = 12
    time_budget: float = 30.0
    shape_tolerance: float = 0.0
    min_node_distance_floor: float | None = None
    separate_collisions: bool = True
    collision_separation_distance: float = 1e-4
    area_ratio_min: float = 0.5
    area_ratio_max: float = 2.0
    min_edge_length: float = 1e-9


def interior_min_angle_degrees(pts: np.ndarray) -> float:
    """Compute the minimum interior angle (in degrees) of a simple polygon ring."""
    ring = pts
    if len(ring) < 3:
        return 0.0
    if signed_area(ring) < 0:
        ring = ring[::-1]
    prev_pts = np.roll(ring, 1, axis=0)
    next_pts = np.roll(ring, -1, axis=0)
    v_prev = prev_pts - ring
    v_next = next_pts - ring
    len_prev = np.linalg.norm(v_prev, axis=1)
    len_next = np.linalg.norm(v_next, axis=1)
    if np.min(len_prev) <= 1e-12 or np.min(len_next) <= 1e-12:
        return 0.0
    # For a CCW polygon, interior angle turns from v_next to v_prev.
    ang_next = np.arctan2(v_next[:, 1], v_next[:, 0])
    ang_prev = np.arctan2(v_prev[:, 1], v_prev[:, 0])
    interior = np.mod(ang_prev - ang_next, 2.0 * math.pi)
    interior = np.where(interior <= 1e-12, 2.0 * math.pi, interior)
    return float(np.degrees(np.min(interior)))


def simple_ring_non_crossing(points: np.ndarray) -> bool:
    """Verify ring has no self-crossing or overlapping non-adjacent segments."""
    n = len(points)
    if n < 3:
        return True

    def orient(ax, ay, bx, by, cx, cy):
        return (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)

    pts = points.tolist()
    for i in range(n):
        ax, ay = pts[i]
        bx, by = pts[(i + 1) % n]
        min_ab_x, max_ab_x = (ax, bx) if ax <= bx else (bx, ax)
        min_ab_y, max_ab_y = (ay, by) if ay <= by else (by, ay)
        for j in range(i + 2, n):
            if i == 0 and j == n - 1:
                continue
            cx, cy = pts[j]
            dx, dy = pts[(j + 1) % n]
            if (
                max_ab_x < min(cx, dx)
                or max(cx, dx) < min_ab_x
                or max_ab_y < min(cy, dy)
                or max(cy, dy) < min_ab_y
            ):
                continue
            o1 = orient(ax, ay, bx, by, cx, cy)
            o2 = orient(ax, ay, bx, by, dx, dy)
            o3 = orient(cx, cy, dx, dy, ax, ay)
            o4 = orient(cx, cy, dx, dy, bx, by)
            if o1 * o2 <= 0.0 and o3 * o4 <= 0.0:
                return False
    return True


def _fast_face_eval(pts: np.ndarray) -> tuple[float, float, float, float, float]:
    n = len(pts)
    sa = float(signed_area(pts))
    area = abs(sa)
    diffs = pts - np.roll(pts, -1, axis=0)
    lengths = np.linalg.norm(diffs, axis=1)
    perim = float(lengths.sum())
    reg = float(perim * perim / max(4.0 * n * math.tan(math.pi / n) * area, 1e-15))
    return reg, perim, area, sa, float(lengths.min())


def nonmember_containment_pairs(data: dict) -> set[tuple[int, int]]:
    """Return {(hyperedge_index, node_id)} where non-member node is covered by face."""
    nodes = data["nodes"]
    xy = {n["id"]: (n["x"], n["y"]) for n in nodes}
    node_ids = [n["id"] for n in nodes]
    points = [Point(n["x"], n["y"]) for n in nodes]

    polygons = []
    poly_edge_indices = []
    member_sets = []
    for ei, edge in enumerate(data["hyperedges"]):
        if len(edge["nodes"]) < 3:
            continue
        geom = Polygon([xy[nid] for nid in edge["nodes"]])
        if not geom.is_valid:
            geom = geom.buffer(0)
        if not geom.is_empty:
            polygons.append(geom)
            poly_edge_indices.append(ei)
            member_sets.append(set(edge["nodes"]))

    if not polygons or not points:
        return set()
    pt_tree = STRtree(points)
    pairs: set[tuple[int, int]] = set()
    for p_idx, n_idx in pt_tree.query(polygons, predicate="covers").T:
        nid = node_ids[int(n_idx)]
        if nid not in member_sets[int(p_idx)]:
            pairs.add((poly_edge_indices[int(p_idx)], nid))
    return pairs


def summarize_geometry_quality(data: dict) -> dict:
    """Compute exhaustive shape, angle, perimeter, overlap, and containment metrics."""
    prob = PolygonProblem(data)
    xy = prob.initial
    shape = measure(prob, xy, reorder=False)
    faces = face_metrics(prob, xy, reorder=False)
    perims = [f["perimeter"] for f in faces]
    regs = [f["regularity_ratio"] for f in faces]
    deficits = [f["hull_deficit"] for f in faces]
    min_angles = [interior_min_angle_degrees(xy[prob.members[f]]) for f in prob.faces]
    overlaps = overlap_pairs(data["nodes"], [e["nodes"] for e in data["hyperedges"]])
    bounds = overlap_bounds(len(data["hyperedges"]), overlaps)
    containment = nonmember_containment_pairs(data)
    coincident_faces = 0
    for f in prob.faces:
        pts = xy[prob.members[f]]
        diffs = np.linalg.norm(pts - np.roll(pts, -1, axis=0), axis=1)
        if float(diffs.min()) <= 1e-9:
            coincident_faces += 1
    return {
        "vertex_count": len(data["nodes"]),
        "hyperedge_count": len(data["hyperedges"]),
        "face_count": len(prob.faces),
        "shape_metrics": shape,
        "coincident_segment_faces": coincident_faces,
        "regularity_ratio": {
            "mean": float(np.mean(regs)) if regs else 1.0,
            "median": float(np.median(regs)) if regs else 1.0,
            "min": float(np.min(regs)) if regs else 1.0,
            "max": float(np.max(regs)) if regs else 1.0,
        },
        "perimeter": {
            "total": float(np.sum(perims)) if perims else 0.0,
            "mean": float(np.mean(perims)) if perims else 0.0,
            "median": float(np.median(perims)) if perims else 0.0,
        },
        "minimum_angle_degrees": {
            "mean": float(np.mean(min_angles)) if min_angles else 0.0,
            "median": float(np.median(min_angles)) if min_angles else 0.0,
            "min": float(np.min(min_angles)) if min_angles else 0.0,
            "max": float(np.max(min_angles)) if min_angles else 0.0,
        },
        "hull_deficit": {
            "mean": float(np.mean(deficits)) if deficits else 0.0,
            "median": float(np.median(deficits)) if deficits else 0.0,
        },
        "overlap_bounds": bounds,
        "nonmember_containment_count": len(containment),
    }


def verify_repair_invariants(
    before_data: dict,
    after_data: dict,
    *,
    shape_tolerance: float = 0.0,
) -> dict:
    """Independently verify all 3 hard constraints between input and repaired JSON."""
    if not np.isclose(shape_tolerance, 0.0, atol=1e-12):
        raise ValueError(f"Expected shape_tolerance=0.0, got {shape_tolerance}")

    before_prob = PolygonProblem(before_data)
    after_prob = PolygonProblem(after_data)
    judgment = all_face_judgment(before_prob, after_prob, relative_tolerance=shape_tolerance)

    before_ov = set(overlap_pairs(before_data["nodes"], [e["nodes"] for e in before_data["hyperedges"]]))
    after_ov = set(overlap_pairs(after_data["nodes"], [e["nodes"] for e in after_data["hyperedges"]]))
    added_overlaps = sorted(after_ov - before_ov)
    removed_overlaps = sorted(before_ov - after_ov)

    before_colors = dsatur_coloring(len(before_data["hyperedges"]), sorted(before_ov))
    after_colors = dsatur_coloring(len(after_data["hyperedges"]), sorted(after_ov))
    k_before = len(set(before_colors.values()))
    k_after = len(set(after_colors.values()))
    original_coloring_conflicts = sum(before_colors[a] == before_colors[b] for a, b in after_ov)

    before_cont = nonmember_containment_pairs(before_data)
    after_cont = nonmember_containment_pairs(after_data)
    added_cont = sorted(after_cont - before_cont)
    removed_cont = sorted(before_cont - after_cont)

    after_summary = summarize_geometry_quality(after_data)
    before_summary = summarize_geometry_quality(before_data)

    min_dist = after_summary["shape_metrics"]["minimum_node_distance"]
    all_simple = all(
        simple_ring_non_crossing(after_prob.initial[after_prob.members[f]])
        for f in after_prob.faces
    )

    checks = {
        "overlap_graph_c_invariant": len(added_overlaps) == 0 and len(removed_overlaps) == 0,
        "layer_count_k_invariant": k_after == k_before,
        "existing_coloring_zero_conflicts": original_coloring_conflicts == 0,
        "zero_added_nonmember_containments": len(added_cont) == 0,
        "zero_worsened_faces": judgment["regression_count"] == 0,
        "zero_invalid_or_degenerate_faces": (
            after_summary["shape_metrics"]["invalid_faces"] == 0
            and after_summary["shape_metrics"]["degenerate_faces"] == 0
            and all_simple
        ),
        "positive_minimum_node_distance": min_dist is not None and min_dist > 0.0,
    }
    return {
        "passed": all(checks.values()),
        "checks": checks,
        "overlap_changes": {
            "added_count": len(added_overlaps),
            "removed_count": len(removed_overlaps),
            "added_sample": added_overlaps[:10],
            "removed_sample": removed_overlaps[:10],
        },
        "coloring": {
            "dsatur_k_before": k_before,
            "dsatur_k_after": k_after,
            "existing_coloring_conflicts_after": original_coloring_conflicts,
        },
        "nonmember_containment": {
            "before_count": len(before_cont),
            "after_count": len(after_cont),
            "added_count": len(added_cont),
            "removed_count": len(removed_cont),
            "added_sample": added_cont[:10],
            "removed_sample": removed_cont[:10],
        },
        "face_judgment_summary": {
            "checked_faces": judgment["checked_faces"],
            "regression_count": judgment["regression_count"],
            "regressed_face_ids": judgment["regressed_face_ids"],
            "changes": judgment["changes"],
            "worst_regularity_before": max(
                (r["before"]["regularity_ratio"] for r in judgment["faces"]), default=1.0
            ),
            "worst_regularity_after": judgment["worst_regularity_ratio"],
        },
        "before_summary": before_summary,
        "after_summary": after_summary,
    }


def repair_local_shapes(
    data: dict,
    config: RepairConfig | None = None,
) -> tuple[dict, dict]:
    """Perform deterministic 3-constraint safe local vertex repair on hypergraph XY."""
    cfg = RepairConfig() if config is None else config
    if not np.isclose(cfg.shape_tolerance, 0.0, atol=1e-12):
        raise ValueError("3-constraint safe repair requires shape_tolerance=0.0")

    started = time.perf_counter()
    raw_prob = PolygonProblem(data)
    separation_log = None
    working_data = data
    if raw_prob.n > 1:
        raw_min_dist = float(cKDTree(raw_prob.initial).query(raw_prob.initial, k=2)[0][:, 1].min())
        if raw_min_dist <= 0.0:
            if not cfg.separate_collisions:
                raise ValueError(
                    f"Input has minimum_node_distance={raw_min_dist}; separate vertex collisions first."
                )
            working_data, separation_log = separate_coordinate_collisions(
                data, target_separation=cfg.collision_separation_distance
            )

    prob = PolygonProblem(working_data)
    xy = prob.initial.copy()
    n_nodes = prob.n
    faces = prob.faces
    m_faces = len(faces)

    if n_nodes > 1:
        init_min_dist = float(cKDTree(xy).query(xy, k=2)[0][:, 1].min())
    else:
        init_min_dist = math.inf

    min_dist_floor = (
        cfg.min_node_distance_floor
        if cfg.min_node_distance_floor is not None
        else max(DEFAULT_MIN_NODE_DIST_FLOOR, min(init_min_dist * 0.5, 1e-3))
    )
    if init_min_dist < min_dist_floor:
        min_dist_floor = init_min_dist * 0.9

    face_members = [prob.members[f] for f in faces]
    face_member_sets = [set(m.tolist()) for m in face_members]
    node_ids = prob.ids
    id_to_idx = prob.index

    inc_faces: list[list[int]] = [[] for _ in range(n_nodes)]
    for fi, mems in enumerate(face_members):
        for u in mems:
            inc_faces[int(u)].append(fi)

    polys = [Polygon(xy[m]) for m in face_members]
    if any((not p.is_valid or p.is_empty) for p in polys):
        raise ValueError("Input contains invalid or empty polygon faces")
    bboxes = np.array([p.bounds for p in polys], dtype=float)

    base_regs = np.zeros(m_faces, dtype=float)
    base_sa_sign = np.zeros(m_faces, dtype=float)
    base_areas = np.zeros(m_faces, dtype=float)
    for fi, mems in enumerate(face_members):
        reg, _, area, sa, min_elen = _fast_face_eval(xy[mems])
        if area <= 1e-12 or min_elen <= cfg.min_edge_length:
            raise ValueError(f"Input face index {faces[fi]} is degenerate")
        base_regs[fi] = reg
        base_sa_sign[fi] = 1.0 if sa >= 0.0 else -1.0
        base_areas[fi] = area
    curr_regs = base_regs.copy()

    # Overlap graph C on polygon faces (0-..m_faces-1).
    tree0 = STRtree(polys)
    ov_adj: list[set[int]] = [set() for _ in range(m_faces)]
    for l_idx, r_idx in tree0.query(polys, predicate="intersects").T:
        l_i, r_i = int(l_idx), int(r_idx)
        if l_i < r_i and polys[l_i].intersection(polys[r_i]).area > AREA_THRESHOLD:
            ov_adj[l_i].add(r_i)
            ov_adj[r_i].add(l_i)

    # Initial non-member containment set using node indices (0..n_nodes-1).
    pts0 = [Point(xy[u]) for u in range(n_nodes)]
    pt_tree0 = STRtree(pts0)
    cont0: set[tuple[int, int]] = set()
    for fi_raw, u_raw in pt_tree0.query(polys, predicate="covers").T:
        fi, u = int(fi_raw), int(u_raw)
        if u not in face_member_sets[fi]:
            cont0.add((fi, u))

    # Neighbor vertices along polygon boundaries for proposal generation.
    nbrs: list[list[int]] = []
    adj_sets: list[set[int]] = [set() for _ in range(n_nodes)]
    prev_next_pairs: list[list[tuple[int, int, int]]] = [[] for _ in range(n_nodes)]
    for fi, mems in enumerate(face_members):
        k = len(mems)
        for pos_idx in range(k):
            u = int(mems[pos_idx])
            p_u = int(mems[(pos_idx - 1) % k])
            n_u = int(mems[(pos_idx + 1) % k])
            adj_sets[u].add(p_u)
            adj_sets[u].add(n_u)
            prev_next_pairs[u].append((fi, p_u, n_u))
    for u in range(n_nodes):
        nbrs.append(sorted(adj_sets[u]))

    polys_arr = np.asarray(polys, dtype=object)

    def try_move(u: int, cand_pt: np.ndarray) -> bool:
        if not np.isfinite(cand_pt).all():
            return False
        f_list = inc_faces[u]
        if not f_list:
            return False

        # Check fast geometry & non-worsening BEFORE spatial queries.
        old_pt = xy[u].copy()
        xy[u] = cand_pt
        cand_regs = {}
        total_gain = 0.0
        for fi in f_list:
            pts = xy[face_members[fi]]
            reg, _, area, sa, min_elen = _fast_face_eval(pts)
            if (
                area <= 1e-12
                or min_elen <= cfg.min_edge_length
                or (1.0 if sa >= 0.0 else -1.0) != base_sa_sign[fi]
                or area < cfg.area_ratio_min * base_areas[fi]
                or area > cfg.area_ratio_max * base_areas[fi]
                or reg > curr_regs[fi]
            ):
                xy[u] = old_pt
                return False
            cand_regs[fi] = reg
            total_gain += curr_regs[fi] - reg

        if total_gain <= 1e-10:
            xy[u] = old_pt
            return False

        # Node separation guard.
        dists = np.linalg.norm(xy - cand_pt, axis=1)
        dists[u] = math.inf
        if float(dists.min()) < min_dist_floor:
            xy[u] = old_pt
            return False

        # Construct candidate polygons and verify validity in GEOS (catches self-crossings).
        new_polys = {}
        new_bboxes = {}
        for fi in f_list:
            pts = xy[face_members[fi]]
            poly = Polygon(pts)
            if not poly.is_valid or poly.is_empty:
                xy[u] = old_pt
                return False
            new_polys[fi] = poly
            new_bboxes[fi] = poly.bounds

        # Type B containment: moving u must not enter a non-incident face unless already in cont0.
        cand_geom = Point(cand_pt)
        hit_faces = np.where(
            (bboxes[:, 0] <= cand_pt[0])
            & (cand_pt[0] <= bboxes[:, 2])
            & (bboxes[:, 1] <= cand_pt[1])
            & (cand_pt[1] <= bboxes[:, 3])
        )[0]
        for fi_raw in hit_faces:
            fi = int(fi_raw)
            if u not in face_member_sets[fi] and (fi, u) not in cont0:
                if polys[fi].covers(cand_geom):
                    xy[u] = old_pt
                    return False

        # Type A containment: deformed incident faces must not newly cover any non-member node.
        for fi in f_list:
            b = new_bboxes[fi]
            hit_nodes = np.where(
                (xy[:, 0] >= b[0])
                & (xy[:, 0] <= b[2])
                & (xy[:, 1] >= b[1])
                & (xy[:, 1] <= b[3])
            )[0]
            poly = new_polys[fi]
            mset = face_member_sets[fi]
            for v_raw in hit_nodes:
                v = int(v_raw)
                if v not in mset and (fi, v) not in cont0:
                    if poly.covers(Point(xy[v])):
                        xy[u] = old_pt
                        return False

        # Overlap graph C complete invariance: 0 added, 0 removed overlaps.
        f_set = set(f_list)
        for fi in f_list:
            poly = new_polys[fi]
            b = new_bboxes[fi]
            for g in ov_adj[fi]:
                if g in f_set and g < fi:
                    continue
                pg = new_polys[g] if g in f_set else polys[g]
                if not (poly.intersects(pg) and poly.intersection(pg).area > AREA_THRESHOLD):
                    xy[u] = old_pt
                    return False

            cand_g = np.where(
                (bboxes[:, 0] <= b[2])
                & (bboxes[:, 2] >= b[0])
                & (bboxes[:, 1] <= b[3])
                & (bboxes[:, 3] >= b[1])
            )[0]
            non_nbrs = [
                int(g)
                for g in cand_g
                if int(g) != fi and int(g) not in ov_adj[fi] and not (int(g) in f_set and int(g) < fi)
            ]
            if non_nbrs:
                other_geoms = np.asarray(
                    [new_polys[g] if g in f_set else polys[g] for g in non_nbrs],
                    dtype=object,
                )
                hits = shapely.intersects(poly, other_geoms)
                if np.any(hits):
                    hit_geoms = other_geoms[hits]
                    if np.any(shapely.area(shapely.intersection(poly, hit_geoms)) > AREA_THRESHOLD):
                        xy[u] = old_pt
                        return False

        # Commit accepted move.
        for fi in f_list:
            polys[fi] = new_polys[fi]
            polys_arr[fi] = new_polys[fi]
            curr_regs[fi] = cand_regs[fi]
            bboxes[fi] = new_bboxes[fi]
        return True

    compass = [
        np.array([math.cos(a * math.pi / 4.0), math.sin(a * math.pi / 4.0)], dtype=float)
        for a in range(8)
    ]
    step_fractions = (0.5, 0.25, 0.125, 0.0625, 0.03125, 0.015625, 0.005)
    sweep_logs = []
    total_moves = 0

    for sweep in range(cfg.max_sweeps):
        if time.perf_counter() - started >= cfg.time_budget:
            break
        moved_in_sweep = 0
        # Deterministic priority: worst incident regularity ratio first, then node id.
        order = sorted(
            (u for u in range(n_nodes) if inc_faces[u]),
            key=lambda u: (-max(curr_regs[fi] for fi in inc_faces[u]), u),
        )
        for u in order:
            if time.perf_counter() - started >= cfg.time_budget:
                break
            f_list = inc_faces[u]
            old_pt = xy[u].copy()
            nb_pts = xy[nbrs[u]]
            step_scale = float(np.median(np.linalg.norm(nb_pts - old_pt, axis=1)))
            if step_scale < 1e-6:
                step_scale = prob.unit

            # Central finite-difference gradient of sum(regularity_ratio(f)) over F(u).
            eps = 1e-5 * max(step_scale, 1e-3)
            grad = np.zeros(2, dtype=float)
            for ax in range(2):
                for sgn in (1.0, -1.0):
                    xy[u] = old_pt.copy()
                    xy[u, ax] += sgn * eps
                    val = sum(_fast_face_eval(xy[face_members[fi]])[0] for fi in f_list)
                    grad[ax] += sgn * val / (2.0 * eps)
            xy[u] = old_pt

            directions: list[np.ndarray] = []
            gnorm = float(np.linalg.norm(grad))
            if gnorm > 1e-12:
                directions.append(-grad / gnorm)

            # Ideal regular-polygon midpoint target for worst incident face.
            worst_fi, p_prev_id, p_next_id = max(
                prev_next_pairs[u], key=lambda item: curr_regs[item[0]]
            )
            k_poly = len(face_members[worst_fi])
            p_prev = xy[p_prev_id]
            p_next = xy[p_next_id]
            chord = p_next - p_prev
            chord_len = float(np.linalg.norm(chord))
            if chord_len > 1e-12:
                # Outward normal for CCW ring: rotate chord right by 90 deg.
                sign_f = base_sa_sign[worst_fi]
                normal = sign_f * np.array([chord[1], -chord[0]], dtype=float) / chord_len
                apothem_off = (0.5 * chord_len) * math.tan(math.pi / k_poly)
                ideal_pt = 0.5 * (p_prev + p_next) + apothem_off * normal
                ideal_vec = ideal_pt - old_pt
                inorm = float(np.linalg.norm(ideal_vec))
                if inorm > 1e-12:
                    directions.append(ideal_vec / inorm)

            c_vec = nb_pts.mean(axis=0) - old_pt
            cnorm = float(np.linalg.norm(c_vec))
            if cnorm > 1e-12:
                directions.append(c_vec / cnorm)

            directions.extend(compass)

            # Limit compass fallbacks on very high-degree hubs to keep sweeps balanced.
            max_dirs = 6 if len(f_list) <= 8 else 4
            moved = False
            for d in directions[:max_dirs]:
                for frac in step_fractions:
                    if try_move(u, old_pt + frac * step_scale * d):
                        total_moves += 1
                        moved_in_sweep += 1
                        moved = True
                        break
                if moved:
                    break

        sweep_logs.append({
            "sweep": sweep,
            "accepted_moves": moved_in_sweep,
            "mean_regularity_ratio": float(curr_regs.mean()) if m_faces else 1.0,
            "median_regularity_ratio": float(np.median(curr_regs)) if m_faces else 1.0,
            "elapsed_seconds": time.perf_counter() - started,
        })
        if moved_in_sweep == 0:
            break

    elapsed = time.perf_counter() - started
    repaired = copy.deepcopy(working_data)
    for idx, node in enumerate(repaired["nodes"]):
        node["x"] = float(xy[idx, 0])
        node["y"] = float(xy[idx, 1])

    # Verify against raw input (all 3 hard constraints must hold end-to-end).
    verification = verify_repair_invariants(data, repaired, shape_tolerance=cfg.shape_tolerance)
    if not verification["passed"]:
        raise RuntimeError(f"Post-repair invariant verification failed: {verification['checks']}")

    report = {
        "config": {
            "max_sweeps": cfg.max_sweeps,
            "time_budget": cfg.time_budget,
            "shape_tolerance": cfg.shape_tolerance,
            "min_node_distance_floor": min_dist_floor,
            "separate_collisions": cfg.separate_collisions,
            "collision_separation_distance": cfg.collision_separation_distance,
            "area_ratio_bounds": [cfg.area_ratio_min, cfg.area_ratio_max],
        },
        "collision_separation": separation_log,
        "elapsed_seconds": elapsed,
        "sweeps_completed": len(sweep_logs),
        "accepted_moves": total_moves,
        "sweeps": sweep_logs,
        "verification": verification,
    }
    return repaired, report
