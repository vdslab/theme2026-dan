"""Option 1: 1-hop Focus+Context 35-degree projection metrics on saved layouts."""

from __future__ import annotations

from collections import defaultdict
import csv
from itertools import combinations, groupby
import math
from pathlib import Path
from statistics import mean, median, pstdev
import sys
from typing import Sequence

import numpy as np
import shapely
from shapely import STRtree, contains_xy
from shapely.affinity import affine_transform
from shapely.geometry import Point, Polygon

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.tree_optimization_comparison_01.review_results import make_geometry, read_json
from experiments.visnotes_metrics import clique_lower_bound, read_layout_metrics
from experiments.visnotes_revision_bench_01.run_experiment import (
    AREA_TOLERANCE,
    AZIMUTH,
    DATASETS,
    PROJ_AREA_EPS,
    prepare_projection_context,
)
from solve_layers import dsatur_coloring

BENCH_CASES = ROOT / "results" / "experiments" / "visnotes_revision_bench_01" / "cases"

OPTION1_DATASETS: dict[str, tuple[int, ...]] = {
    "dblp_tvcg": (103, 48, 162, 120, 29, 232),
    "organ_hematolymphoid": (7, 0, 9),
    "organ_urologic": (1, 5, 11),
    "organ_gynecologic": (13, 8, 9),
    "cleaned_masuta": (90, 181),
}

OPTION1_CONDITIONS: tuple[tuple[str, tuple[int | None, ...]], ...] = (
    ("greedy-input", (None,)),
    ("dsatur", (None,)),
    ("proposed_gamma025", (0, 1, 2, 3, 4)),
)


def select_1hop_viewer_style(
    nodes_by_id: dict[int, dict],
    edges: list[dict],
    hub_id: int,
    xy_span: float,
    pad_norm: float = 0.02,
) -> tuple[list[int], list[int], set[int], tuple[float, float, float, float]]:
    """Select 1-hop Focus and Context edge indices matching viewer_visnotes.js."""
    focus_indices: list[int] = []
    nbr_verts: set[int] = set()
    for idx, edge in enumerate(edges):
        if hub_id in set(edge["nodes"]):
            focus_indices.append(idx)
            nbr_verts.update(edge["nodes"])
    if not focus_indices:
        raise ValueError(f"Hub vertex V{hub_id} has no incident hyperedges.")

    focus_set = set(focus_indices)
    fxs = [float(nodes_by_id[u]["x"]) for u in nbr_verts]
    fys = [float(nodes_by_id[u]["y"]) for u in nbr_verts]
    f_minx, f_maxx = min(fxs), max(fxs)
    f_miny, f_maxy = min(fys), max(fys)
    pad = pad_norm * xy_span

    context_indices: list[int] = []
    for idx, edge in enumerate(edges):
        if idx in focus_set:
            continue
        members = edge["nodes"]
        if any(u in nbr_verts for u in members):
            context_indices.append(idx)
            continue
        exs = [float(nodes_by_id[u]["x"]) for u in members]
        eys = [float(nodes_by_id[u]["y"]) for u in members]
        if (
            max(exs) >= f_minx - pad
            and min(exs) <= f_maxx + pad
            and max(eys) >= f_miny - pad
            and min(eys) <= f_maxy + pad
        ):
            context_indices.append(idx)

    local_box = (f_minx - pad, f_maxx + pad, f_miny - pad, f_maxy + pad)
    return focus_indices, context_indices, nbr_verts, local_box


def _rasterize_groups(
    polygons_with_group: list[tuple[Polygon, bool]],
    xy_center: tuple[float, float],
    lattice_span: float,
    full_xy_span: float,
    levels: tuple[int, ...] | list[int],
    edge_indices: list[int],
    azimuth: float,
    elevation: float,
    spacing_mult: float,
    pixels_per_span: int = 384,
) -> dict:
    """Rasterize projected polygons on an orthographic pixel lattice and track Focus/Context hits."""
    if not polygons_with_group:
        return {
            "focus_covered_px": 0,
            "focus_overdraw_px": 0,
            "focus_overdraw_samples": 0,
            "union_covered_px": 0,
            "union_overdraw_px": 0,
            "union_overdraw_samples": 0,
            "fc_overlap_px": 0,
            "focus_occluded_by_context_px": 0,
            "height_in_pixels": 0.0,
        }

    minimum = min(levels)
    factor = pixels_per_span / (lattice_span if lattice_span > 0 else 1.0)
    z_step = spacing_mult * (full_xy_span / 100.0)
    yaw, pitch = map(math.radians, (azimuth, elevation))
    a, b = -math.sin(yaw) * factor, math.cos(yaw) * factor
    d, e = -math.cos(yaw) * math.sin(pitch) * factor, -math.sin(yaw) * math.sin(pitch) * factor
    height_in_pixels = 0.0 if elevation == 90 else math.cos(pitch) * z_step * factor
    x_mid, y_mid = xy_center

    # Sparse pixel maps: (u, v) encoded as scanlines[v][u] = [focus_cnt, ctx_cnt, focus_min_z, ctx_max_z]
    focus_scans: dict[int, dict[int, int]] = {}
    ctx_scans: dict[int, dict[int, int]] = {}
    focus_min_z: dict[tuple[int, int], int] = {}
    ctx_max_z: dict[tuple[int, int], int] = {}

    for (poly, is_focus), eid in zip(polygons_with_group, edge_indices):
        z_val = int(levels[eid])
        proj = affine_transform(
            poly,
            [a, b, d, e, -a * x_mid - b * y_mid, -d * x_mid - e * y_mid + (z_val - minimum) * height_in_pixels],
        )
        left, top, right, bottom = proj.bounds
        u0, u1 = math.ceil(left - 0.5), math.floor(right - 0.5)
        v0, v1 = math.ceil(top - 0.5), math.floor(bottom - 0.5)
        if u1 < u0 or v1 < v0:
            continue
        screen_x = np.arange(u0, u1 + 1) + 0.5
        covered = contains_xy(proj, screen_x[None, :], np.arange(v0, v1 + 1)[:, None] + 0.5)
        target_scan = focus_scans if is_focus else ctx_scans
        for v, row in zip(range(v0, v1 + 1), covered):
            if not row.any():
                continue
            row_map = target_scan.setdefault(v, {})
            for u in np.flatnonzero(row) + u0:
                u_int = int(u)
                row_map[u_int] = row_map.get(u_int, 0) + 1
                key = (u_int, v)
                if is_focus:
                    prev = focus_min_z.get(key)
                    if prev is None or z_val < prev:
                        focus_min_z[key] = z_val
                else:
                    prev = ctx_max_z.get(key)
                    if prev is None or z_val > prev:
                        ctx_max_z[key] = z_val

    focus_counts = [cnt for row in focus_scans.values() for cnt in row.values()]
    union_pixels: dict[tuple[int, int], int] = {}
    for v, row in focus_scans.items():
        for u, cnt in row.items():
            union_pixels[(u, v)] = cnt
    for v, row in ctx_scans.items():
        for u, cnt in row.items():
            union_pixels[(u, v)] = union_pixels.get((u, v), 0) + cnt

    fc_overlap_px = 0
    focus_occluded_by_context_px = 0
    for key, f_z in focus_min_z.items():
        c_z = ctx_max_z.get(key)
        if c_z is not None:
            fc_overlap_px += 1
            if c_z > f_z:
                focus_occluded_by_context_px += 1

    union_counts = list(union_pixels.values())
    return {
        "focus_covered_px": len(focus_counts),
        "focus_overdraw_px": sum(c > 1 for c in focus_counts),
        "focus_overdraw_samples": sum(c - 1 for c in focus_counts),
        "union_covered_px": len(union_counts),
        "union_overdraw_px": sum(c > 1 for c in union_counts),
        "union_overdraw_samples": sum(c - 1 for c in union_counts),
        "fc_overlap_px": fc_overlap_px,
        "focus_occluded_by_context_px": focus_occluded_by_context_px,
        "height_in_pixels": height_in_pixels,
    }


DEFAULT_FOUR_AZIMUTHS: tuple[float, ...] = (45.0, 135.0, 225.0, 315.0)


def _xy_span_of_data(data: dict) -> float:
    xs = [float(n["x"]) for n in data["nodes"]]
    ys = [float(n["y"]) for n in data["nodes"]]
    return max(max(xs) - min(xs), max(ys) - min(ys)) or 1.0


def verify_xy_preservation(geometry, candidate_layout: dict | None = None, tol: float = 1e-12) -> dict:
    """Verify 100% preservation of input XY vertex coordinates and hyperedge memberships."""
    ref_nodes = geometry.data["nodes"]
    ref_edges = geometry.data["hyperedges"]
    cand = geometry.data if candidate_layout is None else candidate_layout
    cand_nodes = cand.get("nodes", [])
    cand_edges = cand.get("hyperedges", [])

    ref_by_id = {n["id"]: (float(n["x"]), float(n["y"])) for n in ref_nodes}
    cand_by_id = {n["id"]: (float(n["x"]), float(n["y"])) for n in cand_nodes}
    same_node_ids = [n["id"] for n in ref_nodes] == [n.get("id") for n in cand_nodes]

    matched_xy = 0
    max_dev = 0.0
    for nid, (rx, ry) in ref_by_id.items():
        pt = cand_by_id.get(nid)
        if pt is None:
            max_dev = float("inf")
            continue
        dev = math.hypot(pt[0] - rx, pt[1] - ry)
        if dev > max_dev:
            max_dev = dev
        if dev <= tol:
            matched_xy += 1

    xy_pct = (matched_xy / len(ref_by_id) * 100.0) if ref_by_id else 100.0
    xy_preserved = (
        len(ref_nodes) == len(cand_nodes)
        and same_node_ids
        and matched_xy == len(ref_by_id)
        and max_dev <= tol
    )

    membership_preserved = len(ref_edges) == len(cand_edges) and all(
        re["id"] == ce.get("id") and list(re["nodes"]) == list(ce.get("nodes", []))
        for re, ce in zip(ref_edges, cand_edges)
    )
    return {
        "xy_preserved": xy_preserved,
        "membership_preserved": membership_preserved,
        "xy_preservation_pct": xy_pct,
        "max_xy_deviation": max_dev,
        "vertex_count": len(ref_nodes),
        "hyperedge_count": len(ref_edges),
    }


def local_overlap_bounds(geometry, local_eids: Sequence[int] | set[int]) -> dict:
    """Compute induced overlap graph, clique lower bound, and DSatur upper bound on a 1-hop subset."""
    local_sorted = sorted(set(local_eids))
    remap = {eid: pos for pos, eid in enumerate(local_sorted)}
    local_overlaps = [
        (remap[a], remap[b])
        for a, b in geometry.overlaps
        if a in remap and b in remap
    ]
    n_local = len(local_sorted)
    if n_local == 0:
        return {
            "local_sorted": local_sorted,
            "local_overlaps": local_overlaps,
            "local_edge_count": 0,
            "local_overlap_count": 0,
            "local_clique_lb": 0,
            "local_clique_witness": [],
            "local_dsatur_K": 0,
        }
    witness = clique_lower_bound(n_local, local_overlaps)
    ds_colors = dsatur_coloring(n_local, local_overlaps)
    return {
        "local_sorted": local_sorted,
        "local_overlaps": local_overlaps,
        "local_edge_count": n_local,
        "local_overlap_count": len(local_overlaps),
        "local_clique_lb": len(witness),
        "local_clique_witness": [local_sorted[idx] for idx in witness],
        "local_dsatur_K": len(set(ds_colors.values())),
    }


def local_recolor_1hop(
    geometry,
    local_eids: Sequence[int] | set[int],
    method: str = "dsatur",
    seed: int = 0,
) -> dict[int, int]:
    """Independently re-assign Z layers on the induced 1-hop overlap subgraph."""
    local_sorted = sorted(set(local_eids))
    n_local = len(local_sorted)
    if n_local == 0:
        return {}
    remap = {eid: pos for pos, eid in enumerate(local_sorted)}
    local_overlaps = [
        (remap[a], remap[b])
        for a, b in geometry.overlaps
        if a in remap and b in remap
    ]
    if method == "dsatur":
        colors = dsatur_coloring(n_local, local_overlaps)
        return {local_sorted[pos]: int(colors[pos]) for pos in range(n_local)}
    if method == "greedy-input":
        adj: list[list[int]] = [[] for _ in range(n_local)]
        for a, b in local_overlaps:
            adj[a].append(b)
            adj[b].append(a)
        assigned = [-1] * n_local
        for pos in range(n_local):
            forbidden = {assigned[nb] for nb in adj[pos] if assigned[nb] >= 0}
            c = 0
            while c in forbidden:
                c += 1
            assigned[pos] = c
        return {local_sorted[pos]: int(assigned[pos]) for pos in range(n_local)}
    if method == "compact-anneal":
        from solve_layers_compact import Config as CompactConfig, solve as solve_compact

        edges = geometry.data["hyperedges"]
        sub_edges = [dict(edges[eid]) for eid in local_sorted]
        used_nodes = {u for e in sub_edges for u in e["nodes"]}
        sub_nodes = [n for n in geometry.data["nodes"] if n["id"] in used_nodes]
        sub_data = {"nodes": sub_nodes, "hyperedges": sub_edges}
        cfg = CompactConfig(method="anneal", objective="hybrid", alpha=0.25, gamma=0.25, seed=seed, max_iterations=2000)
        layout, _ = solve_compact(sub_data, cfg)
        return {local_sorted[pos]: int(edge["layer"]) for pos, edge in enumerate(layout["hyperedges"])}
    raise ValueError(f"Unsupported local_recolor_1hop method: {method!r}")


def _compare_z_assignments(
    shared_eids: list[int],
    z_map_a: dict[int, int] | Sequence[int],
    z_map_b: dict[int, int] | Sequence[int],
) -> dict:
    """Measure exact Z match, pairwise relative-order match, and absolute Z shift on shared edges."""
    if not shared_eids:
        return {
            "shared_count": 0,
            "exact_matches": 0,
            "exact_z_match_rate": None,
            "pairwise_total": 0,
            "pairwise_order_matches": 0,
            "pairwise_order_match_rate": None,
            "mean_abs_z_shift": None,
            "max_abs_z_shift": None,
        }
    za = [int(z_map_a[eid]) for eid in shared_eids]
    zb = [int(z_map_b[eid]) for eid in shared_eids]
    diffs = [abs(a - b) for a, b in zip(za, zb)]
    exact_matches = sum(d == 0 for d in diffs)

    pair_total = 0
    pair_matches = 0
    for i in range(len(shared_eids)):
        for j in range(i + 1, len(shared_eids)):
            pair_total += 1
            da = za[i] - za[j]
            db = zb[i] - zb[j]
            sa = (da > 0) - (da < 0)
            sb = (db > 0) - (db < 0)
            if sa == sb:
                pair_matches += 1

    return {
        "shared_count": len(shared_eids),
        "exact_matches": exact_matches,
        "exact_z_match_rate": exact_matches / len(shared_eids),
        "pairwise_total": pair_total,
        "pairwise_order_matches": pair_matches,
        "pairwise_order_match_rate": (pair_matches / pair_total) if pair_total > 0 else 1.0,
        "mean_abs_z_shift": mean(diffs),
        "max_abs_z_shift": max(diffs),
    }


def measure_hub_switch_z_consistency(
    geometry,
    global_levels: Sequence[int],
    hub_ids: Sequence[int],
    hub_pairs: Sequence[tuple[int, int]] | None = None,
    local_recolor_method: str = "dsatur",
    pad_norm: float = 0.02,
) -> dict:
    """Measure context-face Z-layer consistency across hub switches (global Z vs 1-hop independent re-layout)."""
    data = geometry.data
    nodes_by_id = {n["id"]: n for n in data["nodes"]}
    edges = data["hyperedges"]
    xy_span = _xy_span_of_data(data)

    hub_list = list(dict.fromkeys(hub_ids))
    extracts: dict[int, dict] = {}
    indep_maps: dict[int, dict[int, int]] = {}
    hub_stats: list[dict] = []

    for hub_id in hub_list:
        focus_eids, ctx_eids, nbr_verts, _ = select_1hop_viewer_style(
            nodes_by_id, edges, hub_id, xy_span, pad_norm=pad_norm,
        )
        focus_set = set(focus_eids)
        ctx_set = set(ctx_eids)
        local_sorted = sorted(focus_set | ctx_set)
        bounds = local_overlap_bounds(geometry, local_sorted)
        indep_z = local_recolor_1hop(geometry, local_sorted, method=local_recolor_method)
        vs_global_local = _compare_z_assignments(local_sorted, global_levels, indep_z)
        vs_global_ctx = _compare_z_assignments(sorted(ctx_set), global_levels, indep_z)
        extracts[hub_id] = {
            "focus_set": focus_set,
            "ctx_set": ctx_set,
            "local_sorted": local_sorted,
            "local_set": focus_set | ctx_set,
        }
        indep_maps[hub_id] = indep_z
        hub_stats.append({
            "hub_id": hub_id,
            "hub_label": str(nodes_by_id[hub_id].get("label", f"V{hub_id}")),
            "focus_edge_count": len(focus_set),
            "context_edge_count": len(ctx_set),
            "local_edge_count": len(local_sorted),
            "nbr_vertex_count": len(nbr_verts),
            "local_overlap_count": bounds["local_overlap_count"],
            "local_clique_lb": bounds["local_clique_lb"],
            "local_dsatur_K": bounds["local_dsatur_K"],
            "independent_K": (max(indep_z.values()) + 1) if indep_z else 0,
            "global_vs_independent_local_match_rate": vs_global_local["exact_z_match_rate"],
            "global_vs_independent_context_match_rate": vs_global_ctx["exact_z_match_rate"],
        })

    pairs = list(hub_pairs) if hub_pairs is not None else list(combinations(hub_list, 2))
    pair_records: list[dict] = []
    for u1, u2 in pairs:
        e1 = extracts[u1]
        e2 = extracts[u2]
        shared_local = sorted(e1["local_set"] & e2["local_set"])
        shared_ctx = sorted(e1["ctx_set"] & e2["ctx_set"])
        to_ctx = sorted(e1["local_set"] & e2["ctx_set"])

        global_local = _compare_z_assignments(shared_local, global_levels, global_levels)
        global_ctx = _compare_z_assignments(shared_ctx, global_levels, global_levels)
        indep_local = _compare_z_assignments(shared_local, indep_maps[u1], indep_maps[u2])
        indep_ctx = _compare_z_assignments(shared_ctx, indep_maps[u1], indep_maps[u2])
        indep_to_ctx = _compare_z_assignments(to_ctx, indep_maps[u1], indep_maps[u2])

        pair_records.append({
            "hub_from": u1,
            "hub_to": u2,
            "shared_local_count": len(shared_local),
            "shared_context_count": len(shared_ctx),
            "switch_to_context_count": len(to_ctx),
            "global_local": global_local,
            "global_context": global_ctx,
            "independent_local": indep_local,
            "independent_context": indep_ctx,
            "independent_switch_to_context": indep_to_ctx,
        })

    ov_local = [r for r in pair_records if r["shared_local_count"] > 0]
    ov_ctx = [r for r in pair_records if r["shared_context_count"] > 0]

    def _weighted_exact(recs: list[dict], key: str) -> float | None:
        tot = sum(r[key]["shared_count"] for r in recs)
        if tot == 0:
            return None
        return sum(r[key]["exact_matches"] for r in recs) / tot

    def _weighted_order(recs: list[dict], key: str) -> float | None:
        tot = sum(r[key]["pairwise_total"] for r in recs)
        if tot == 0:
            return None
        return sum(r[key]["pairwise_order_matches"] for r in recs) / tot

    summary = {
        "pair_count": len(pair_records),
        "overlap_pair_count": len(ov_local),
        "context_overlap_pair_count": len(ov_ctx),
        "global_local_exact_z_match_rate": 1.0,
        "global_context_exact_z_match_rate": 1.0,
        "global_pairwise_order_match_rate": 1.0,
        "global_mean_abs_z_shift": 0.0,
        "global_max_abs_z_shift": 0,
        "independent_local_mean_z_match_rate": (
            mean(r["independent_local"]["exact_z_match_rate"] for r in ov_local) if ov_local else None
        ),
        "independent_local_weighted_z_match_rate": _weighted_exact(ov_local, "independent_local"),
        "independent_context_mean_z_match_rate": (
            mean(r["independent_context"]["exact_z_match_rate"] for r in ov_ctx) if ov_ctx else None
        ),
        "independent_context_weighted_z_match_rate": _weighted_exact(ov_ctx, "independent_context"),
        "independent_pairwise_order_match_rate": _weighted_order(ov_local, "independent_local"),
        "independent_mean_abs_z_shift": (
            sum(r["independent_local"]["mean_abs_z_shift"] * r["shared_local_count"] for r in ov_local)
            / sum(r["shared_local_count"] for r in ov_local)
            if ov_local
            else None
        ),
        "independent_max_abs_z_shift": (
            max(r["independent_local"]["max_abs_z_shift"] for r in ov_local) if ov_local else None
        ),
    }

    return {
        "local_recolor_method": local_recolor_method,
        "pad_norm": pad_norm,
        "hub_stats": hub_stats,
        "pair_records": pair_records,
        "summary": summary,
    }


def compute_subset_penetration(
    geometry,
    levels: Sequence[int],
    edge_subset: set[int] | None = None,
    hub_id: int | None = None,
) -> dict:
    """Compute non-member vertical-pillar penetration P(z) over all edges or a 1-hop subset via STRtree."""
    data = geometry.data
    nodes_by_id = {n["id"]: n for n in data["nodes"]}
    edges = data["hyperedges"]
    active_eids = range(len(edges)) if edge_subset is None else sorted(edge_subset)

    incident: dict[int, list[int]] = defaultdict(list)
    valid_faces: list[tuple[int, Polygon]] = []
    for eid in active_eids:
        edge = edges[eid]
        for u in set(edge["nodes"]):
            incident[u].append(eid)
        ring = [
            pt
            for pt, _ in groupby((float(nodes_by_id[u]["x"]), float(nodes_by_id[u]["y"])) for u in edge["nodes"])
        ]
        if len(ring) > 1 and ring[-1] == ring[0]:
            ring.pop()
        if len(ring) < 3:
            continue
        poly = Polygon(ring)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly is not None and not poly.is_empty and poly.area > AREA_TOLERANCE:
            valid_faces.append((eid, poly))

    if not valid_faces:
        return {
            "penetration_count": 0,
            "strict_internal_penetration_count": 0,
            "affected_pillars": 0,
            "hub_penetration_count": 0,
            "hub_strict_internal_penetration_count": 0,
        }

    tree = STRtree([poly for _, poly in valid_faces])
    total_p = 0
    strict_p = 0
    affected = 0
    hub_p = 0
    hub_strict_p = 0

    for vid, inc_list in incident.items():
        if len(inc_list) < 2:
            continue
        v_layers = [int(levels[eid]) for eid in inc_list]
        v_low, v_high = min(v_layers), max(v_layers)
        if v_low >= v_high:
            continue
        inc_set = set(inc_list)
        node = nodes_by_id[vid]
        hits = tree.query(Point(float(node["x"]), float(node["y"])), predicate="within")
        cnt = 0
        strict_cnt = 0
        for pos in hits:
            f_eid = valid_faces[int(pos)][0]
            if f_eid in inc_set:
                continue
            fz = int(levels[f_eid])
            if v_low <= fz <= v_high:
                cnt += 1
                if v_low < fz < v_high:
                    strict_cnt += 1
        total_p += cnt
        strict_p += strict_cnt
        if cnt > 0:
            affected += 1
        if hub_id is not None and vid == hub_id:
            hub_p = cnt
            hub_strict_p = strict_cnt

    return {
        "penetration_count": total_p,
        "strict_internal_penetration_count": strict_p,
        "affected_pillars": affected,
        "hub_penetration_count": hub_p,
        "hub_strict_internal_penetration_count": hub_strict_p,
    }


def _shared_matrix_of(geometry) -> np.ndarray:
    shared = np.zeros((geometry.size, geometry.size), dtype=bool)
    for i, j, cnt in geometry.pair_counts:
        if cnt:
            shared[i, j] = True
            shared[j, i] = True
    return shared


def compute_subset_tp_fp_multi_azimuth(
    geometry,
    proj_ctx: dict,
    levels: Sequence[int],
    focus_set: set[int] | None = None,
    context_set: set[int] | None = None,
    azimuths: tuple[float, ...] = DEFAULT_FOUR_AZIMUTHS,
    elevation: float = 35.0,
    spacing_mult: float = 1.0,
    shared_matrix: np.ndarray | None = None,
) -> dict:
    """Compute TP/FP-separated oblique projection crossing metrics across one or more azimuths."""
    faces_norm = proj_ctx["faces"]
    if focus_set is None and context_set is None:
        sub_faces = faces_norm
        is_local = False
        f_set: set[int] = set()
    else:
        f_set = set() if focus_set is None else set(focus_set)
        c_set = set() if context_set is None else set(context_set)
        local_set = f_set | c_set
        sub_faces = [(eid, poly) for eid, poly in faces_norm if eid in local_set]
        is_local = True

    shared = _shared_matrix_of(geometry) if shared_matrix is None else shared_matrix
    bottom = min(levels) if len(levels) else 0
    pitch = math.radians(elevation)
    z_step_norm = 0.0 if elevation == 90 else spacing_mult * math.cos(pitch) / 100.0
    sub_eids = [eid for eid, _ in sub_faces]

    az_details: dict[int, dict] = {}
    for az in azimuths:
        yaw = math.radians(az)
        a, b = -math.sin(yaw), math.cos(yaw)
        d, e = -math.cos(yaw) * math.sin(pitch), -math.sin(yaw) * math.sin(pitch)
        ff_tp = ff_fp = fc_tp = fc_fp = cc_tp = cc_fp = 0
        total_tp = total_fp = 0

        if len(sub_faces) >= 2:
            shapes = np.asarray(
                [
                    affine_transform(poly, [a, b, d, e, 0.0, (int(levels[eid]) - bottom) * z_step_norm])
                    for eid, poly in sub_faces
                ],
                dtype=object,
            )
            left, right = STRtree(shapes).query(shapes, predicate="intersects")
            keep = left < right
            left, right = left[keep], right[keep]
            if len(left):
                inter = shapely.intersection(shapes[left], shapes[right])
                areas = shapely.area(inter)
                for li, ri, area in zip(left, right, areas):
                    if area <= PROJ_AREA_EPS:
                        continue
                    ea, eb = sub_eids[int(li)], sub_eids[int(ri)]
                    is_true = bool(shared[ea, eb])
                    total_tp += int(is_true)
                    total_fp += int(not is_true)
                    if is_local:
                        fa, fb = ea in f_set, eb in f_set
                        if fa and fb:
                            ff_tp += int(is_true)
                            ff_fp += int(not is_true)
                        elif fa or fb:
                            fc_tp += int(is_true)
                            fc_fp += int(not is_true)
                        else:
                            cc_tp += int(is_true)
                            cc_fp += int(not is_true)

        rec = {
            "azimuth_deg": float(az),
            "crossing_pairs": total_tp + total_fp,
            "crossing_tp": total_tp,
            "crossing_fp": total_fp,
        }
        if is_local:
            rec.update({
                "focus_tp": ff_tp,
                "focus_fp": ff_fp,
                "fc_cross_tp": fc_tp,
                "fc_cross_fp": fc_fp,
                "context_tp": cc_tp,
                "context_fp": cc_fp,
            })
        az_details[int(round(az))] = rec

    fp_vals = [rec["crossing_fp"] for rec in az_details.values()]
    tp_vals = [rec["crossing_tp"] for rec in az_details.values()]
    out = {
        "faces_measured": len(sub_faces),
        "az_details": az_details,
        "four_dir_mean_tp": mean(tp_vals) if tp_vals else 0.0,
        "four_dir_mean_fp": mean(fp_vals) if fp_vals else 0.0,
        "four_dir_max_fp": max(fp_vals) if fp_vals else 0,
        "four_dir_std_fp": pstdev(fp_vals) if len(fp_vals) >= 2 else 0.0,
    }
    if 45 in az_details:
        out["az45_crossing_pairs"] = az_details[45]["crossing_pairs"]
        out["az45_tp"] = az_details[45]["crossing_tp"]
        out["az45_fp"] = az_details[45]["crossing_fp"]
    if is_local:
        fc_fp_vals = [rec["fc_cross_fp"] for rec in az_details.values()]
        fc_tp_vals = [rec["fc_cross_tp"] for rec in az_details.values()]
        ff_fp_vals = [rec["focus_fp"] for rec in az_details.values()]
        out.update({
            "four_dir_fc_mean_tp": mean(fc_tp_vals) if fc_tp_vals else 0.0,
            "four_dir_fc_mean_fp": mean(fc_fp_vals) if fc_fp_vals else 0.0,
            "four_dir_fc_max_fp": max(fc_fp_vals) if fc_fp_vals else 0,
            "four_dir_focus_mean_fp": mean(ff_fp_vals) if ff_fp_vals else 0.0,
        })
    return out


def evaluate_counterfactual_1hop(
    geometry,
    proj_ctx: dict,
    layouts_by_condition: dict[str, Sequence[int]],
    hub_id: int,
    switch_hub_ids: Sequence[int] | None = None,
    candidate_payloads: dict[str, dict] | None = None,
    local_recolor_method: str = "dsatur",
    pad_norm: float = 0.02,
    azimuths: tuple[float, ...] = DEFAULT_FOUR_AZIMUTHS,
    elevation: float = 35.0,
    spacing_mult: float = 1.0,
    strict_constraints: bool = True,
) -> dict:
    """Evaluate counterfactual comparisons across (full vs 1-hop) and (greedy-input, base, proj35_4dir)."""
    data = geometry.data
    nodes_by_id = {n["id"]: n for n in data["nodes"]}
    edges = data["hyperedges"]
    xy_span = _xy_span_of_data(data)

    focus_eids, ctx_eids, nbr_verts, local_box = select_1hop_viewer_style(
        nodes_by_id, edges, hub_id, xy_span, pad_norm=pad_norm,
    )
    focus_set = set(focus_eids)
    ctx_set = set(ctx_eids)
    local_set = focus_set | ctx_set
    local_bounds = local_overlap_bounds(geometry, local_set)
    shared = _shared_matrix_of(geometry)

    hub_switch_list = list(switch_hub_ids) if switch_hub_ids is not None else [hub_id]
    rows: list[dict] = []
    by_cond_scope: dict[tuple[str, str], dict] = {}
    mental_map_by_condition: dict[str, dict] = {}

    for cond_name, levels in layouts_by_condition.items():
        if len(levels) != geometry.size:
            raise ValueError(f"{cond_name}: expected {geometry.size} layers, got {len(levels)}")
        violations = sum(1 for a, b in geometry.overlaps if int(levels[a]) == int(levels[b]))
        if strict_constraints and violations > 0:
            raise ValueError(f"{cond_name}: overlap constraint violated ({violations} pairs)")

        xy_check = verify_xy_preservation(
            geometry,
            candidate_payloads.get(cond_name) if candidate_payloads else None,
        )
        hub_layers = [int(levels[eid]) for eid in focus_eids]
        hub_span = (max(hub_layers) - min(hub_layers)) if hub_layers else 0
        global_b = total_pillar_length(edges, {edges[i]["id"]: int(levels[i]) for i in range(len(edges))})
        global_k = len({int(z) for z in levels})
        local_k = len({int(levels[eid]) for eid in local_set})

        focus_v_layers: dict[int, list[int]] = {}
        for eid in focus_eids:
            for u in set(edges[eid]["nodes"]):
                focus_v_layers.setdefault(u, []).append(int(levels[eid]))
        focus_b = sum(max(zs) - min(zs) for zs in focus_v_layers.values() if len(zs) >= 2)

        full_pen = compute_subset_penetration(geometry, levels, edge_subset=None, hub_id=hub_id)
        local_pen = compute_subset_penetration(geometry, levels, edge_subset=local_set, hub_id=hub_id)

        full_proj = compute_subset_tp_fp_multi_azimuth(
            geometry,
            proj_ctx,
            levels,
            focus_set=None,
            context_set=None,
            azimuths=azimuths,
            elevation=elevation,
            spacing_mult=spacing_mult,
            shared_matrix=shared,
        )
        local_proj = compute_subset_tp_fp_multi_azimuth(
            geometry,
            proj_ctx,
            levels,
            focus_set=focus_set,
            context_set=ctx_set,
            azimuths=azimuths,
            elevation=elevation,
            spacing_mult=spacing_mult,
            shared_matrix=shared,
        )

        if len(hub_switch_list) >= 2:
            mm = measure_hub_switch_z_consistency(
                geometry,
                levels,
                hub_switch_list,
                local_recolor_method=local_recolor_method,
                pad_norm=pad_norm,
            )
            mm_match_rate = mm["summary"]["global_local_exact_z_match_rate"]
            indep_match_rate = mm["summary"]["independent_local_mean_z_match_rate"]
            mental_map_by_condition[cond_name] = mm
        else:
            mm_match_rate = 1.0
            indep_match_rate = None

        full_row = {
            "condition": cond_name,
            "scope": "full",
            "hub_id": hub_id,
            "overlap_violation_count": violations,
            "edge_count": len(edges),
            "used_layer_count": global_k,
            "total_pillar_length": global_b,
            "hub_span": hub_span,
            "xy_preserved": xy_check["xy_preserved"],
            "membership_preserved": xy_check["membership_preserved"],
            "xy_preservation_pct": xy_check["xy_preservation_pct"],
            "max_xy_deviation": xy_check["max_xy_deviation"],
            "context_z_consistency_rate": 1.0,
            "independent_relayout_z_match_rate": None,
            **full_pen,
            **full_proj,
        }
        local_row = {
            "condition": cond_name,
            "scope": "1hop",
            "hub_id": hub_id,
            "overlap_violation_count": violations,
            "edge_count": len(local_set),
            "focus_edge_count": len(focus_set),
            "context_edge_count": len(ctx_set),
            "local_clique_lb": local_bounds["local_clique_lb"],
            "local_dsatur_K": local_bounds["local_dsatur_K"],
            "used_layer_count": local_k,
            "total_pillar_length": focus_b,
            "hub_span": hub_span,
            "xy_preserved": xy_check["xy_preserved"],
            "membership_preserved": xy_check["membership_preserved"],
            "xy_preservation_pct": xy_check["xy_preservation_pct"],
            "max_xy_deviation": xy_check["max_xy_deviation"],
            "context_z_consistency_rate": mm_match_rate,
            "independent_relayout_z_match_rate": indep_match_rate,
            **local_pen,
            **local_proj,
        }
        rows.extend([full_row, local_row])
        by_cond_scope[(cond_name, "full")] = full_row
        by_cond_scope[(cond_name, "1hop")] = local_row

    return {
        "hub_id": hub_id,
        "hub_label": str(nodes_by_id[hub_id].get("label", f"V{hub_id}")),
        "pad_norm": pad_norm,
        "local_box": local_box,
        "focus_edge_count": len(focus_set),
        "context_edge_count": len(ctx_set),
        "local_edge_count": len(local_set),
        "nbr_vertex_count": len(nbr_verts),
        "local_clique_lb": local_bounds["local_clique_lb"],
        "local_dsatur_K": local_bounds["local_dsatur_K"],
        "rows": rows,
        "by_condition_scope": by_cond_scope,
        "mental_map_by_condition": mental_map_by_condition,
    }


def total_pillar_length(edges: list[dict], layer_map: dict[int, int]) -> int:
    by_node: dict[int, list[int]] = {}
    for edge in edges:
        z = layer_map[edge["id"]]
        for u in set(edge["nodes"]):
            by_node.setdefault(u, []).append(z)
    return sum((max(zs) - min(zs)) for zs in by_node.values() if len(zs) >= 2)


def measure_1hop_projection(
    geometry,
    proj_ctx: dict,
    levels: tuple[int, ...] | list[int],
    hub_id: int,
    azimuth: float = AZIMUTH,
    elevation: float = 35.0,
    spacing_mult: float = 1.0,
) -> dict:
    """Measure Focus-only, Focus-Context cross, and local-union 35-deg projection metrics."""
    data = geometry.data
    nodes_by_id = {n["id"]: n for n in data["nodes"]}
    edges = data["hyperedges"]
    xs = [float(n["x"]) for n in data["nodes"]]
    ys = [float(n["y"]) for n in data["nodes"]]
    full_span = max(max(xs) - min(xs), max(ys) - min(ys)) or 1.0
    x_mid, y_mid = (min(xs) + max(xs)) / 2.0, (min(ys) + max(ys)) / 2.0

    focus_eids, ctx_eids, nbr_verts, local_box = select_1hop_viewer_style(
        nodes_by_id, edges, hub_id, full_span, pad_norm=0.02,
    )
    focus_set = set(focus_eids)
    ctx_set = set(ctx_eids)
    local_set = focus_set | ctx_set

    # Map valid faces from proj_ctx (normalized space) and raw polygons
    faces_norm = proj_ctx["faces"]
    local_face_eids = [eid for eid, _ in faces_norm if eid in local_set]

    tp_fp = compute_subset_tp_fp_multi_azimuth(
        geometry,
        proj_ctx,
        levels,
        focus_set=focus_set,
        context_set=ctx_set,
        azimuths=(azimuth,),
        elevation=elevation,
        spacing_mult=spacing_mult,
    )
    az_rec = next(iter(tp_fp["az_details"].values()))
    ff_tp, ff_fp = az_rec["focus_tp"], az_rec["focus_fp"]
    ff_pairs = ff_tp + ff_fp
    fc_tp, fc_fp = az_rec["fc_cross_tp"], az_rec["fc_cross_fp"]
    fc_pairs = fc_tp + fc_fp
    cc_tp, cc_fp = az_rec["context_tp"], az_rec["context_fp"]
    cc_pairs = cc_tp + cc_fp

    # Build raw polygons for local faces for pixel rasterization (matching visnotes_metrics.projection_metrics)
    xy = {n["id"]: (float(n["x"]), float(n["y"])) for n in data["nodes"]}
    raw_polys_with_group: list[tuple[Polygon, bool]] = []
    raw_eids: list[int] = []
    for eid in local_face_eids:
        edge = edges[eid]
        ring = [pt for pt, _ in groupby(xy[nid] for nid in edge["nodes"])]
        if ring and ring[-1] == ring[0]:
            ring.pop()
        if len(ring) < 3:
            continue
        poly = Polygon(ring)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if not poly.is_empty and poly.area > 0:
            raw_polys_with_group.append((poly, eid in focus_set))
            raw_eids.append(eid)

    global_raster = _rasterize_groups(
        raw_polys_with_group,
        (x_mid, y_mid),
        full_span,
        full_span,
        levels,
        raw_eids,
        azimuth,
        elevation,
        spacing_mult,
    )
    local_span = max(local_box[1] - local_box[0], local_box[3] - local_box[2]) or full_span
    local_center = ((local_box[0] + local_box[1]) / 2.0, (local_box[2] + local_box[3]) / 2.0)
    zoomed_raster = _rasterize_groups(
        raw_polys_with_group,
        local_center,
        local_span,
        full_span,
        levels,
        raw_eids,
        azimuth,
        elevation,
        spacing_mult,
    )

    # Pillar spans: hub pillar, focus-edges span over neighbor vertices, local-edges span over local vertices
    hub_layers = [int(levels[eid]) for eid in focus_eids]
    hub_span = max(hub_layers) - min(hub_layers) if hub_layers else 0

    focus_v_layers: dict[int, list[int]] = {}
    for eid in focus_eids:
        for u in set(edges[eid]["nodes"]):
            focus_v_layers.setdefault(u, []).append(int(levels[eid]))
    focus_only_b = sum(max(zs) - min(zs) for zs in focus_v_layers.values() if len(zs) >= 2)

    local_v_layers: dict[int, list[int]] = {}
    for eid in local_set:
        for u in set(edges[eid]["nodes"]):
            if u in nbr_verts:
                local_v_layers.setdefault(u, []).append(int(levels[eid]))
    nbr_local_b = sum(max(zs) - min(zs) for zs in local_v_layers.values() if len(zs) >= 2)

    px_per_layer_global = global_raster["height_in_pixels"]
    px_per_layer_zoomed = zoomed_raster["height_in_pixels"]

    return {
        "hub_id": hub_id,
        "hub_label": str(nodes_by_id[hub_id].get("label", f"V{hub_id}")),
        "focus_edge_count": len(focus_eids),
        "context_edge_count": len(ctx_eids),
        "local_edge_count": len(local_set),
        "nbr_vertex_count": len(nbr_verts),
        "hub_span": hub_span,
        "focus_only_pillar_length": focus_only_b,
        "nbr_local_pillar_length": nbr_local_b,
        "hub_proj_pillar_px_global": hub_span * px_per_layer_global,
        "focus_only_proj_pillar_px_global": focus_only_b * px_per_layer_global,
        "nbr_local_proj_pillar_px_global": nbr_local_b * px_per_layer_global,
        "hub_proj_pillar_px_zoomed": hub_span * px_per_layer_zoomed,
        "focus_only_proj_pillar_px_zoomed": focus_only_b * px_per_layer_zoomed,
        "nbr_local_proj_pillar_px_zoomed": nbr_local_b * px_per_layer_zoomed,
        "zoom_factor": full_span / local_span,
        "focus_crossing_pairs": ff_pairs,
        "focus_crossing_tp": ff_tp,
        "focus_crossing_fp": ff_fp,
        "fc_cross_crossing_pairs": fc_pairs,
        "fc_cross_crossing_tp": fc_tp,
        "fc_cross_crossing_fp": fc_fp,
        "context_crossing_pairs": cc_pairs,
        "context_crossing_tp": cc_tp,
        "context_crossing_fp": cc_fp,
        "union_crossing_pairs": ff_pairs + fc_pairs + cc_pairs,
        "union_crossing_tp": ff_tp + fc_tp + cc_tp,
        "union_crossing_fp": ff_fp + fc_fp + cc_fp,
        "global_focus_covered_px": global_raster["focus_covered_px"],
        "global_focus_overdraw_px": global_raster["focus_overdraw_px"],
        "global_focus_overdraw_samples": global_raster["focus_overdraw_samples"],
        "global_union_covered_px": global_raster["union_covered_px"],
        "global_union_overdraw_px": global_raster["union_overdraw_px"],
        "global_union_overdraw_samples": global_raster["union_overdraw_samples"],
        "global_fc_overlap_px": global_raster["fc_overlap_px"],
        "global_focus_occluded_by_context_px": global_raster["focus_occluded_by_context_px"],
        "zoomed_focus_covered_px": zoomed_raster["focus_covered_px"],
        "zoomed_focus_overdraw_px": zoomed_raster["focus_overdraw_px"],
        "zoomed_focus_overdraw_samples": zoomed_raster["focus_overdraw_samples"],
        "zoomed_union_covered_px": zoomed_raster["union_covered_px"],
        "zoomed_union_overdraw_px": zoomed_raster["union_overdraw_px"],
        "zoomed_union_overdraw_samples": zoomed_raster["union_overdraw_samples"],
        "zoomed_fc_overlap_px": zoomed_raster["fc_overlap_px"],
        "zoomed_focus_occluded_by_context_px": zoomed_raster["focus_occluded_by_context_px"],
    }


def run_option1(
    output_dir: Path,
    bench_cases_dir: Path = BENCH_CASES,
    extra_case_sources: tuple[tuple[str, Path, tuple[int | None, ...]], ...] = (),
    include_counterfactual: bool = True,
) -> dict:
    """Evaluate all Option 1 datasets, hubs, and saved conditions."""
    output_dir.mkdir(parents=True, exist_ok=True)
    rows: list[dict] = []
    mental_map_rows: list[dict] = []
    counterfactual_rows: list[dict] = []
    all_conditions: list[tuple[str, Path, tuple[int | None, ...]]] = [
        (cond_name, bench_cases_dir, seeds) for cond_name, seeds in OPTION1_CONDITIONS
    ]
    all_conditions.extend(extra_case_sources)

    for dataset_name, hubs in OPTION1_DATASETS.items():
        _, source_path = DATASETS[dataset_name]
        geom = make_geometry(source_path, 1e-5)
        proj_ctx = prepare_projection_context(geom)
        rep_levels: dict[str, tuple[int, ...]] = {}
        rep_payloads: dict[str, dict] = {}

        for cond_name, cases_root, seeds in all_conditions:
            for seed in seeds:
                tag = "deterministic" if seed is None else f"seed-{seed}"
                layout_path = cases_root / dataset_name / cond_name / tag / "layout.json"
                case_path = cases_root / dataset_name / cond_name / tag / "case.json"
                if not layout_path.is_file():
                    continue
                layout = read_json(layout_path)
                levels, metrics = read_layout_metrics(layout, geom, f"{dataset_name}/{cond_name}/{tag}")
                if include_counterfactual and cond_name not in rep_levels and seed in (None, 0):
                    rep_levels[cond_name] = levels
                    rep_payloads[cond_name] = layout
                case_info = read_json(case_path) if case_path.is_file() else {}
                global_p35 = case_info.get("projections", {}).get("35", {})
                global_ov = global_p35.get("overdraw_pixel_count", case_info.get("proj35_overdraw_px"))
                global_cr = global_p35.get("projected_crossing_pairs", case_info.get("proj35_crossing_pairs"))
                global_fp = global_p35.get("projected_crossing_fp", case_info.get("proj35_crossing_fp"))

                for hub_id in hubs:
                    res = measure_1hop_projection(geom, proj_ctx, levels, hub_id, azimuth=AZIMUTH, elevation=35.0, spacing_mult=1.0)
                    rows.append({
                        "dataset": dataset_name,
                        "condition": cond_name,
                        "seed": tag,
                        "global_K": metrics["used_layer_count"],
                        "global_B": metrics["pillar_length"],
                        "global_35_overdraw_px": global_ov,
                        "global_35_crossing_pairs": global_cr,
                        "global_35_crossing_fp": global_fp,
                        **res,
                    })

        if include_counterfactual and rep_levels:
            cf = evaluate_counterfactual_1hop(
                geom,
                proj_ctx,
                rep_levels,
                hub_id=hubs[0],
                switch_hub_ids=hubs,
                candidate_payloads=rep_payloads,
            )
            for row in cf["rows"]:
                counterfactual_rows.append({"dataset": dataset_name, **row})
            for cond_name, mm in cf["mental_map_by_condition"].items():
                mental_map_rows.append({
                    "dataset": dataset_name,
                    "condition": cond_name,
                    **mm["summary"],
                })

    # Aggregate median across seeds per (dataset, hub_id, condition)
    numeric_keys = [
        "hub_span",
        "focus_only_pillar_length",
        "nbr_local_pillar_length",
        "hub_proj_pillar_px_global",
        "focus_only_proj_pillar_px_global",
        "nbr_local_proj_pillar_px_global",
        "hub_proj_pillar_px_zoomed",
        "focus_only_proj_pillar_px_zoomed",
        "nbr_local_proj_pillar_px_zoomed",
        "focus_crossing_pairs",
        "focus_crossing_tp",
        "focus_crossing_fp",
        "fc_cross_crossing_pairs",
        "fc_cross_crossing_tp",
        "fc_cross_crossing_fp",
        "context_crossing_pairs",
        "context_crossing_tp",
        "context_crossing_fp",
        "union_crossing_pairs",
        "union_crossing_tp",
        "union_crossing_fp",
        "global_focus_overdraw_px",
        "global_focus_overdraw_samples",
        "global_union_overdraw_px",
        "global_union_overdraw_samples",
        "global_fc_overlap_px",
        "global_focus_occluded_by_context_px",
        "zoomed_focus_overdraw_px",
        "zoomed_focus_overdraw_samples",
        "zoomed_union_overdraw_px",
        "zoomed_union_overdraw_samples",
        "zoomed_fc_overlap_px",
        "zoomed_focus_occluded_by_context_px",
        "global_35_overdraw_px",
        "global_35_crossing_pairs",
        "global_35_crossing_fp",
    ]
    aggregated: list[dict] = []
    for dataset_name, hubs in OPTION1_DATASETS.items():
        for hub_id in hubs:
            for cond_name, _, _ in all_conditions:
                grp = [
                    r for r in rows
                    if r["dataset"] == dataset_name and r["hub_id"] == hub_id and r["condition"] == cond_name
                ]
                if not grp:
                    continue
                agg = {
                    "dataset": dataset_name,
                    "hub_id": hub_id,
                    "hub_label": grp[0]["hub_label"],
                    "condition": cond_name,
                    "n_seeds": len(grp),
                    "focus_edge_count": grp[0]["focus_edge_count"],
                    "context_edge_count": grp[0]["context_edge_count"],
                    "local_edge_count": grp[0]["local_edge_count"],
                }
                for key in numeric_keys:
                    vals = [r[key] for r in grp if r.get(key) is not None]
                    if vals:
                        agg[key] = {
                            "median": float(median(vals)),
                            "min": float(min(vals)),
                            "max": float(max(vals)),
                        }
                aggregated.append(agg)

    if rows:
        csv_path = output_dir / "option1_results.csv"
        fieldnames = list(rows[0].keys())
        with csv_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(rows)

    if counterfactual_rows:
        cf_csv_path = output_dir / "option1_counterfactual.csv"
        flat_cf = []
        for r in counterfactual_rows:
            rec = {k: v for k, v in r.items() if k != "az_details"}
            flat_cf.append(rec)
        cf_fields = list(flat_cf[0].keys())
        with cf_csv_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=cf_fields)
            writer.writeheader()
            writer.writerows(flat_cf)

    return {
        "rows": rows,
        "aggregated": aggregated,
        "mental_map": mental_map_rows,
        "counterfactual": counterfactual_rows,
    }
