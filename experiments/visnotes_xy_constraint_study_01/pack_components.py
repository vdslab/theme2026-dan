#!/usr/bin/env python3
"""Deterministic rigid-translation packing of disconnected hypergraph components (Level 0.5).

Generalizes the Marseille `deterministic_2d_grid_translation_preserving_component_shape`
strategy to arbitrary hypergraphs:
  - Decomposes the hypergraph into connected components (merging any pair of
    components whose polygons already overlap in C so that overlap graph C is
    guaranteed strictly invariant).
  - Keeps the largest main core component fixed at its exact original coordinates.
  - Deterministically packs all remaining components (including unary/binary-only
    outlier clusters) around the main core's bounding box by pure rigid translation
    with zero inter-component overlap and a positive safety margin.
  - Verifies exact invariance (< 1e-13 drift) of intra-component pairwise distances,
    face interior angles, polygon shapes, overlap graph C, and zero added
    non-member containments (under both `covers` and `contains`).
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import copy
from datetime import datetime, timezone
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import sys
import time

THREAD_LIMITS = dict.fromkeys(
    ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"),
    "1",
)
os.environ.update(THREAD_LIMITS)

import numpy as np
from shapely.geometry import Point, Polygon
from shapely.strtree import STRtree

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.tree_optimization_comparison_01.review_results import overlap_pairs
from solve_layers_compact import Config as CompactConfig, solve as solve_compact
from solve_polygon_layout import PolygonProblem, assert_preserved, signed_area

DEFAULT_DATASETS = (
    "cleaned_masuta_separated",
    "marseille_fixed",
    "dblp_tpami_2020",
    "dblp_tvcg",
)
DATA_DIR = REPO_ROOT / "experiments" / "visnotes_revision_01" / "data"
FALLBACK_BENCH_DIR = REPO_ROOT / "results" / "experiments" / "visnotes_final_bench_01" / "cases"
DEFAULT_LEVELS_ROOT = REPO_ROOT / "results" / "experiments" / "visnotes_xy_constraint_study_01" / "levels"


def resolve_benchmark_input(dataset: str) -> tuple[Path, dict]:
    """Load clean Z-free input dict from revision data or fallback benchmark layout."""
    primary = DATA_DIR / f"{dataset}.json"
    if primary.is_file():
        raw = json.loads(primary.read_text(encoding="utf-8-sig"))
        return primary, strip_layout_to_input(raw)
    fallback = FALLBACK_BENCH_DIR / dataset / "proj35_4dir_w10" / "seed-0" / "layout.json"
    if fallback.is_file():
        raw = json.loads(fallback.read_text(encoding="utf-8-sig"))
        return fallback, strip_layout_to_input(raw)
    raise FileNotFoundError(f"Cannot locate input dataset for {dataset!r}")


def strip_layout_to_input(data: dict) -> dict:
    return {
        "nodes": copy.deepcopy(data["nodes"]),
        "hyperedges": [
            {k: copy.deepcopy(v) for k, v in edge.items() if k != "layer"}
            for edge in data["hyperedges"]
        ],
    }


def _interior_angles_degrees(pts: np.ndarray) -> np.ndarray:
    ring = pts
    if len(ring) < 3:
        return np.zeros(0, dtype=float)
    if signed_area(ring) < 0:
        ring = ring[::-1]
    prev_pts = np.roll(ring, 1, axis=0)
    next_pts = np.roll(ring, -1, axis=0)
    v_prev = prev_pts - ring
    v_next = next_pts - ring
    ang_next = np.arctan2(v_next[:, 1], v_next[:, 0])
    ang_prev = np.arctan2(v_prev[:, 1], v_prev[:, 0])
    interior = np.mod(ang_prev - ang_next, 2.0 * math.pi)
    interior = np.where(interior <= 1e-12, 2.0 * math.pi, interior)
    return np.degrees(interior)


def _nonmember_containment_sets(data: dict) -> tuple[set[tuple[int, int]], set[tuple[int, int]]]:
    """Return (covers_pairs, contains_pairs) of (hyperedge_index, node_id)."""
    nodes = data["nodes"]
    xy = {n["id"]: (float(n["x"]), float(n["y"])) for n in nodes}
    node_ids = [n["id"] for n in nodes]
    points = [Point(xy[nid]) for nid in node_ids]

    polygons = []
    poly_edge_indices = []
    member_sets = []
    for ei, edge in enumerate(data["hyperedges"]):
        uniq = list(dict.fromkeys(edge["nodes"]))
        if len(uniq) < 3:
            continue
        geom = Polygon([xy[nid] for nid in uniq])
        if not geom.is_valid:
            geom = geom.buffer(0)
        if not geom.is_empty:
            polygons.append(geom)
            poly_edge_indices.append(ei)
            member_sets.append(set(uniq))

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


def hypergraph_connected_components(data: dict) -> list[list[int]]:
    """Return hypergraph vertex connected components sorted by (-size, -faces, min_id)."""
    adj: dict[int, set[int]] = defaultdict(set)
    face_count_by_node: dict[int, int] = defaultdict(int)
    for edge in data["hyperedges"]:
        members = list(dict.fromkeys(edge["nodes"]))
        is_face = len(members) >= 3
        for u in members:
            if is_face:
                face_count_by_node[u] += 1
            adj[u].update(members)

    seen: set[int] = set()
    components: list[list[int]] = []
    for node in data["nodes"]:
        nid = node["id"]
        if nid in seen:
            continue
        stack = [nid]
        seen.add(nid)
        comp = []
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in sorted(adj[u]):
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
        components.append(sorted(comp))

    def sort_key(comp: list[int]) -> tuple[int, int, int]:
        faces_score = sum(face_count_by_node[u] for u in comp)
        return (-len(comp), -faces_score, comp[0])

    components.sort(key=sort_key)
    return components


def _merge_overlapping_components(
    data: dict,
    components: list[list[int]],
    overlaps: list[tuple[int, int]],
) -> list[list[int]]:
    """Merge any components whose hyperedge faces already overlap in C."""
    if len(components) <= 1 or not overlaps:
        return components

    node_to_comp: dict[int, int] = {}
    for cid, comp in enumerate(components):
        for nid in comp:
            node_to_comp[nid] = cid

    parent = list(range(len(components)))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb

    edges = data["hyperedges"]
    for ei, ej in overlaps:
        if not edges[ei]["nodes"] or not edges[ej]["nodes"]:
            continue
        ci = node_to_comp[edges[ei]["nodes"][0]]
        cj = node_to_comp[edges[ej]["nodes"][0]]
        if ci != cj:
            union(ci, cj)

    merged_map: dict[int, list[int]] = defaultdict(list)
    for cid, comp in enumerate(components):
        merged_map[find(cid)].extend(comp)

    face_count_by_node: dict[int, int] = defaultdict(int)
    for edge in edges:
        members = list(dict.fromkeys(edge["nodes"]))
        if len(members) >= 3:
            for u in members:
                face_count_by_node[u] += 1

    merged = [sorted(nodes) for nodes in merged_map.values()]
    merged.sort(key=lambda c: (-len(c), -sum(face_count_by_node[u] for u in c), c[0]))
    return merged


def _bbox_of_nodes(node_ids: list[int], xy: dict[int, tuple[float, float]]) -> tuple[float, float, float, float]:
    xs = [xy[u][0] for u in node_ids]
    ys = [xy[u][1] for u in node_ids]
    return (min(xs), min(ys), max(xs), max(ys))


def _boxes_clear(
    a: tuple[float, float, float, float],
    b: tuple[float, float, float, float],
    margin: float,
    eps: float = 1e-12,
) -> bool:
    """True iff axis-aligned boxes a and b are separated by at least margin."""
    ax0, ay0, ax1, ay1 = a
    bx0, by0, bx1, by1 = b
    req = margin - eps
    return (ax1 + req <= bx0) or (bx1 + req <= ax0) or (ay1 + req <= by0) or (by1 + req <= ay0)


def _box_clearance(
    a: tuple[float, float, float, float],
    b: tuple[float, float, float, float],
) -> float:
    ax0, ay0, ax1, ay1 = a
    bx0, by0, bx1, by1 = b
    dx = max(bx0 - ax1, ax0 - bx1, 0.0)
    dy = max(by0 - ay1, ay0 - by1, 0.0)
    return max(dx, dy) if (dx > 0.0 or dy > 0.0) else -min(min(ax1, bx1) - max(ax0, bx0), min(ay1, by1) - max(ay0, by0))


def _layout_bbox_stats(data: dict) -> dict:
    xs = np.array([float(n["x"]) for n in data["nodes"]], dtype=float)
    ys = np.array([float(n["y"]) for n in data["nodes"]], dtype=float)
    x_min, x_max = float(xs.min()), float(xs.max())
    y_min, y_max = float(ys.min()), float(ys.max())
    x_span = x_max - x_min
    y_span = y_max - y_min
    xy_span = max(x_span, y_span)
    q5x, q95x = [float(v) for v in np.percentile(xs, [5, 95])]
    q5y, q95y = [float(v) for v in np.percentile(ys, [5, 95])]
    core_span = max(q95x - q5x, q95y - q5y)
    return {
        "x_bounds": [x_min, x_max],
        "y_bounds": [y_min, y_max],
        "x_span": x_span,
        "y_span": y_span,
        "xy_span": xy_span,
        "aspect_ratio": xy_span / max(min(x_span, y_span), 1e-12),
        "q5_95_x": [q5x, q95x],
        "q5_95_y": [q5y, q95y],
        "core_span_q5_95": core_span,
        "xy_span_inflation": xy_span / max(core_span, 1e-12),
    }


def pack_components(
    raw_data: dict,
    *,
    margin: float | None = None,
    margin_frac: float = 0.05,
    min_margin_edge_frac: float = 0.25,
) -> tuple[dict, dict]:
    """Deterministically pack disconnected components around the main core via rigid translation."""
    started = time.perf_counter()
    data = strip_layout_to_input(raw_data)
    old_overlaps = overlap_pairs(data["nodes"], [e["nodes"] for e in data["hyperedges"]])
    raw_components = hypergraph_connected_components(data)
    components = _merge_overlapping_components(data, raw_components, old_overlaps)

    before_stats = _layout_bbox_stats(data)
    before_covers, before_contains = _nonmember_containment_sets(data)

    # Single-component hypergraph: exact identity (0 drift).
    if len(components) <= 1:
        packed = copy.deepcopy(data)
        elapsed = time.perf_counter() - started
        info = {
            "strategy": "deterministic_core_perimeter_rigid_translation",
            "packed": False,
            "reason": "single_connected_component",
            "raw_component_count": len(raw_components),
            "super_component_count": len(components),
            "margin": 0.0,
            "before_bbox": before_stats,
            "after_bbox": before_stats,
            "xy_span_before": before_stats["xy_span"],
            "xy_span_after": before_stats["xy_span"],
            "xy_span_ratio": 1.0,
            "aspect_ratio_before": before_stats["aspect_ratio"],
            "aspect_ratio_after": before_stats["aspect_ratio"],
            "max_intracomponent_distance_drift": 0.0,
            "max_face_angle_drift_deg": 0.0,
            "overlap_count_before": len(old_overlaps),
            "overlap_count_after": len(old_overlaps),
            "overlap_c_invariant": True,
            "nonmember_covers_before": len(before_covers),
            "nonmember_covers_after": len(before_covers),
            "added_nonmember_covers": 0,
            "removed_nonmember_covers": 0,
            "nonmember_contains_before": len(before_contains),
            "nonmember_contains_after": len(before_contains),
            "added_nonmember_contains": 0,
            "removed_nonmember_contains": 0,
            "min_intercomponent_clearance": None,
            "elapsed_seconds": elapsed,
            "components": [
                {
                    "component_index": 0,
                    "vertex_count": len(components[0]) if components else 0,
                    "dx": 0.0,
                    "dy": 0.0,
                    "old_bbox": list(_bbox_of_nodes(components[0], {n["id"]: (float(n["x"]), float(n["y"])) for n in data["nodes"]}))
                    if components
                    else [0.0, 0.0, 0.0, 0.0],
                    "new_bbox": list(_bbox_of_nodes(components[0], {n["id"]: (float(n["x"]), float(n["y"])) for n in data["nodes"]}))
                    if components
                    else [0.0, 0.0, 0.0, 0.0],
                }
            ],
        }
        return packed, info

    xy_old = {n["id"]: (float(n["x"]), float(n["y"])) for n in data["nodes"]}
    prob = PolygonProblem(data)
    core_bbox = _bbox_of_nodes(components[0], xy_old)
    core_w = core_bbox[2] - core_bbox[0]
    core_h = core_bbox[3] - core_bbox[1]
    core_span = max(core_w, core_h, 1.0)
    core_cx = 0.5 * (core_bbox[0] + core_bbox[2])
    core_cy = 0.5 * (core_bbox[1] + core_bbox[3])

    if margin is None:
        resolved_margin = max(margin_frac * core_span, min_margin_edge_frac * prob.unit, 0.05)
    else:
        resolved_margin = float(margin)
    if resolved_margin <= 0.0 or not math.isfinite(resolved_margin):
        raise ValueError(f"Margin must be finite and positive, got {resolved_margin}")

    # Compute component edge/face counts for reporting.
    node_to_cid = {u: cid for cid, comp in enumerate(components) for u in comp}
    comp_edge_counts = [0] * len(components)
    comp_face_counts = [0] * len(components)
    for edge in data["hyperedges"]:
        if not edge["nodes"]:
            continue
        cid = node_to_cid[edge["nodes"][0]]
        comp_edge_counts[cid] += 1
        if len(set(edge["nodes"])) >= 3:
            comp_face_counts[cid] += 1

    # Greedy deterministic perimeter packing around component 0 (which stays fixed).
    placed_boxes: list[tuple[float, float, float, float]] = [core_bbox]
    translations: list[tuple[float, float]] = [(0.0, 0.0)]
    old_bboxes: list[tuple[float, float, float, float]] = [core_bbox]
    gx0, gy0, gx1, gy1 = core_bbox

    for cid in range(1, len(components)):
        comp = components[cid]
        ob = _bbox_of_nodes(comp, xy_old)
        old_bboxes.append(ob)
        w = ob[2] - ob[0]
        h = ob[3] - ob[1]

        # Generate deterministic candidate bottom-left anchors (x0, y0) touching
        # the margin-expanded boundary of existing placed boxes or the global box.
        xs_cand: set[float] = {
            gx0,
            gx1 - w,
            gx0 - resolved_margin - w,
            gx1 + resolved_margin,
            core_cx - 0.5 * w,
        }
        ys_cand: set[float] = {
            gy0,
            gy1 - h,
            gy0 - resolved_margin - h,
            gy1 + resolved_margin,
            core_cy - 0.5 * h,
        }
        for bx0, by0, bx1, by1 in placed_boxes:
            xs_cand.update((bx0, bx1 - w, bx0 - resolved_margin - w, bx1 + resolved_margin))
            ys_cand.update((by0, by1 - h, by0 - resolved_margin - h, by1 + resolved_margin))

        best_key = None
        best_box = None
        for cx0 in sorted(xs_cand):
            cx1 = cx0 + w
            for cy0 in sorted(ys_cand):
                cy1 = cy0 + h
                cand_box = (cx0, cy0, cx1, cy1)
                if not all(_boxes_clear(cand_box, pb, resolved_margin) for pb in placed_boxes):
                    continue
                nx0 = min(gx0, cx0)
                ny0 = min(gy0, cy0)
                nx1 = max(gx1, cx1)
                ny1 = max(gy1, cy1)
                nw = nx1 - nx0
                nh = ny1 - ny0
                nspan = max(nw, nh)
                narea = nw * nh
                naspect = nspan / max(min(nw, nh), 1e-12)
                bcx = 0.5 * (cx0 + cx1)
                bcy = 0.5 * (cy0 + cy1)
                dist_core = math.hypot(bcx - core_cx, bcy - core_cy)
                # Prefer placements that do not grow xy_span, then minimize bbox area & aspect,
                # then keep close to the core center.
                key = (
                    round(nspan, 9),
                    round(narea, 9),
                    round(naspect, 9),
                    round(dist_core, 9),
                    round(cx0, 9),
                    round(cy0, 9),
                )
                if best_key is None or key < best_key:
                    best_key = key
                    best_box = cand_box

        if best_box is None:
            # Guaranteed fallback: place strictly to the right of the global box.
            best_box = (gx1 + resolved_margin, gy0, gx1 + resolved_margin + w, gy0 + h)

        dx = best_box[0] - ob[0]
        dy = best_box[1] - ob[1]
        placed_boxes.append(best_box)
        translations.append((dx, dy))
        gx0 = min(gx0, best_box[0])
        gy0 = min(gy0, best_box[1])
        gx1 = max(gx1, best_box[2])
        gy1 = max(gy1, best_box[3])

    # Apply exact rigid translations (no rounding loss).
    packed = copy.deepcopy(data)
    for node in packed["nodes"]:
        cid = node_to_cid[node["id"]]
        dx, dy = translations[cid]
        if dx != 0.0 or dy != 0.0:
            node["x"] = float(node["x"]) + dx
            node["y"] = float(node["y"]) + dy

    # Exhaustive invariant verification.
    assert_preserved(data, packed)
    xy_new = {n["id"]: (float(n["x"]), float(n["y"])) for n in packed["nodes"]}

    # 1. Intra-component pairwise distance drift (< 1e-13).
    max_dist_drift = 0.0
    for cid, comp in enumerate(components):
        if cid == 0 and translations[0] == (0.0, 0.0):
            # Component 0 is bit-for-bit identical; verify anyway via exact equality.
            for u in comp:
                if xy_old[u] != xy_new[u]:
                    raise RuntimeError("Main core coordinates unexpectedly changed")
            continue
        coords_old = np.array([xy_old[u] for u in comp], dtype=float)
        coords_new = np.array([xy_new[u] for u in comp], dtype=float)
        if len(comp) >= 2:
            d_old = np.linalg.norm(coords_old[:, None, :] - coords_old[None, :, :], axis=2)
            d_new = np.linalg.norm(coords_new[:, None, :] - coords_new[None, :, :], axis=2)
            max_dist_drift = max(max_dist_drift, float(np.max(np.abs(d_old - d_new))))

    # 2. Face interior angle drift (< 1e-13).
    max_angle_drift = 0.0
    for edge in data["hyperedges"]:
        uniq = list(dict.fromkeys(edge["nodes"]))
        if len(uniq) < 3:
            continue
        pts_old = np.array([xy_old[u] for u in uniq], dtype=float)
        pts_new = np.array([xy_new[u] for u in uniq], dtype=float)
        ang_old = _interior_angles_degrees(pts_old)
        ang_new = _interior_angles_degrees(pts_new)
        max_angle_drift = max(max_angle_drift, float(np.max(np.abs(ang_old - ang_new))))

    if max_dist_drift >= 1e-13:
        raise RuntimeError(f"Intra-component distance drift exceeded 1e-13: {max_dist_drift}")
    if max_angle_drift >= 1e-13:
        raise RuntimeError(f"Face interior angle drift exceeded 1e-13: {max_angle_drift}")

    # 3. Exact overlap graph C invariance.
    new_overlaps = overlap_pairs(packed["nodes"], [e["nodes"] for e in packed["hyperedges"]])
    if old_overlaps != new_overlaps:
        raise RuntimeError(
            f"Packing altered overlap graph C: {len(old_overlaps)} -> {len(new_overlaps)}"
        )

    # 4. Zero newly added non-member containments (both covers & contains).
    after_covers, after_contains = _nonmember_containment_sets(packed)
    added_covers = after_covers - before_covers
    removed_covers = before_covers - after_covers
    added_contains = after_contains - before_contains
    removed_contains = before_contains - after_contains
    if added_covers or added_contains:
        raise RuntimeError(
            f"Packing introduced new non-member containments: covers={len(added_covers)}, contains={len(added_contains)}"
        )

    # 5. Minimum inter-component bounding-box clearance.
    min_clearance = math.inf
    for i in range(len(placed_boxes)):
        for j in range(i + 1, len(placed_boxes)):
            min_clearance = min(min_clearance, _box_clearance(placed_boxes[i], placed_boxes[j]))
    if min_clearance < resolved_margin - 1e-11:
        raise RuntimeError(
            f"Inter-component clearance {min_clearance} < required margin {resolved_margin}"
        )

    after_stats = _layout_bbox_stats(packed)
    elapsed = time.perf_counter() - started
    comp_records = []
    for cid, comp in enumerate(components):
        comp_records.append({
            "component_index": cid,
            "vertex_count": len(comp),
            "hyperedge_count": comp_edge_counts[cid],
            "face_count": comp_face_counts[cid],
            "dx": translations[cid][0],
            "dy": translations[cid][1],
            "old_bbox": list(old_bboxes[cid]),
            "new_bbox": list(placed_boxes[cid]),
        })

    info = {
        "strategy": "deterministic_core_perimeter_rigid_translation",
        "packed": True,
        "raw_component_count": len(raw_components),
        "super_component_count": len(components),
        "margin": resolved_margin,
        "before_bbox": before_stats,
        "after_bbox": after_stats,
        "xy_span_before": before_stats["xy_span"],
        "xy_span_after": after_stats["xy_span"],
        "xy_span_ratio": after_stats["xy_span"] / max(before_stats["xy_span"], 1e-12),
        "aspect_ratio_before": before_stats["aspect_ratio"],
        "aspect_ratio_after": after_stats["aspect_ratio"],
        "max_intracomponent_distance_drift": max_dist_drift,
        "max_face_angle_drift_deg": max_angle_drift,
        "overlap_count_before": len(old_overlaps),
        "overlap_count_after": len(new_overlaps),
        "overlap_c_invariant": True,
        "nonmember_covers_before": len(before_covers),
        "nonmember_covers_after": len(after_covers),
        "added_nonmember_covers": len(added_covers),
        "removed_nonmember_covers": len(removed_covers),
        "nonmember_contains_before": len(before_contains),
        "nonmember_contains_after": len(after_contains),
        "added_nonmember_contains": len(added_contains),
        "removed_nonmember_contains": len(removed_contains),
        "min_intercomponent_clearance": float(min_clearance),
        "elapsed_seconds": elapsed,
        "components": comp_records,
    }
    return packed, info


def _write_json(path: Path, payload: object) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = (json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n").encode("utf-8")
    path.write_bytes(raw)
    return sha256(raw).hexdigest()


def run_l05_level(
    datasets: tuple[str, ...] = DEFAULT_DATASETS,
    levels_root: Path = DEFAULT_LEVELS_ROOT,
    *,
    seed: int = 0,
    time_budget: float = 15.0,
    proj_weight: float = 1.0,
    gamma: float = 0.25,
    max_iterations: int = 20_000,
    backend: str = "auto",
) -> dict[str, dict]:
    """Generate L05_packed/{input_packed.json, layout.json, report.json} for each dataset."""
    results: dict[str, dict] = {}
    solver_cfg = CompactConfig(
        method="anneal",
        objective="hybrid",
        alpha=0.25,
        beta=0.005,
        gamma=gamma,
        penetration_mode="inclusive",
        proj_weight=proj_weight,
        proj_mode="4dir",
        z_align=True,
        seed=seed,
        max_iterations=max_iterations,
        time_budget=time_budget,
    )

    for ds in datasets:
        in_path, raw_data = resolve_benchmark_input(ds)
        in_sha = sha256(in_path.read_bytes()).hexdigest()
        packed_input, pack_info = pack_components(raw_data)

        out_dir = levels_root / ds / "L05_packed"
        input_packed_path = out_dir / "input_packed.json"
        layout_path = out_dir / "layout.json"
        report_path = out_dir / "report.json"

        packed_sha = _write_json(input_packed_path, packed_input)
        layout_out, solver_report = solve_compact(packed_input, solver_cfg, backend=backend)
        layout_sha = _write_json(layout_path, layout_out)

        combined_report = {
            "dataset": ds,
            "level_id": "L05_packed",
            "generated_utc": datetime.now(timezone.utc).isoformat(),
            "input_path": in_path.relative_to(REPO_ROOT).as_posix(),
            "input_sha256": in_sha,
            "input_packed_path": input_packed_path.relative_to(REPO_ROOT).as_posix(),
            "input_packed_sha256": packed_sha,
            "layout_path": layout_path.relative_to(REPO_ROOT).as_posix(),
            "layout_sha256": layout_sha,
            "packing": pack_info,
            "metrics": solver_report["metrics"],
            "solver": solver_report,
        }
        _write_json(report_path, combined_report)

        m = solver_report["metrics"]
        print(
            f"[L05_packed] {ds}: comps={pack_info['super_component_count']} packed={pack_info['packed']} "
            f"xy_span={pack_info['xy_span_before']:.3f}->{pack_info['xy_span_after']:.3f} "
            f"drift={pack_info['max_intracomponent_distance_drift']:.2e} "
            f"K={m['used_layer_count']} B={m['pillar_length']:.0f} P={m['pillar_penetration_count']} "
            f"FP4={m.get('proj35_4dir_mean_fp', m.get('proj35_penalty', 0.0)):.2f} "
            f"backend={solver_report['backend']} ({solver_report['elapsed_seconds']:.2f}s)",
            flush=True,
        )
        results[ds] = combined_report
    return results


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--datasets", nargs="+", default=list(DEFAULT_DATASETS))
    parser.add_argument("--levels-root", type=Path, default=DEFAULT_LEVELS_ROOT)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--time-budget", type=float, default=15.0)
    parser.add_argument("--proj-weight", type=float, default=1.0)
    parser.add_argument("--gamma", type=float, default=0.25)
    parser.add_argument("--max-iterations", type=int, default=20_000)
    parser.add_argument("--backend", choices=("auto", "native", "python"), default="auto")
    args = parser.parse_args(argv)
    run_l05_level(
        datasets=tuple(args.datasets),
        levels_root=args.levels_root,
        seed=args.seed,
        time_budget=args.time_budget,
        proj_weight=args.proj_weight,
        gamma=args.gamma,
        max_iterations=args.max_iterations,
        backend=args.backend,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
