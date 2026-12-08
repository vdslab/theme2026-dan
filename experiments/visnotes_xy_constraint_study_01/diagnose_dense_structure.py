#!/usr/bin/env python3
"""Phase 0A: Structural diagnosis of dense hypergraphs and legacy C2 repair bugs.

Analyzes the 4 benchmark datasets (`cleaned_masuta_separated`, `marseille_fixed`,
`dblp_tpami_2020`, `dblp_tvcg`) and produces:
  - results/experiments/visnotes_xy_constraint_study_01/diagnosis.json
  - results/experiments/visnotes_xy_constraint_study_01/diagnosis.md

Covers:
  1. Overlap decomposition by shared vertex count (0 / 1 / 2 / >=3), clique lower
     bound, and DSatur upper bound.
  2. Connected components, 5-95% quantile outliers, and xy_span inflation ratio.
  3. Existing C2 repair (`results/experiments/visnotes_c2_repair_01/`) audit:
     vertex displacement stats (max/p95/mean), k-NN preservation (k=5, 10),
     complete list of min-interior-angle regressions, hull-deficit regressions,
     minimum node distance collapse pairs, and newly added strict `contains`
     non-member intrusions.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import sys

THREAD_LIMITS = dict.fromkeys(
    ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"),
    "1",
)
os.environ.update(THREAD_LIMITS)

import numpy as np
from scipy.spatial import cKDTree
from shapely.geometry import Point, Polygon
from shapely.strtree import STRtree

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.tree_optimization_comparison_01.review_results import overlap_pairs
from experiments.visnotes_c2_repair_01.local_repair import interior_min_angle_degrees
from experiments.visnotes_metrics import overlap_bounds
from experiments.visnotes_xy_constraint_study_01.pack_components import (
    DEFAULT_DATASETS,
    hypergraph_connected_components,
    resolve_benchmark_input,
)
from solve_polygon_layout import PolygonProblem, face_metrics, hull_indices, signed_area

LEGACY_C2_CASES_DIR = REPO_ROOT / "results" / "experiments" / "visnotes_c2_repair_01" / "cases"
DEFAULT_OUT_DIR = REPO_ROOT / "results" / "experiments" / "visnotes_xy_constraint_study_01"


def compute_overlap_breakdown(data: dict) -> dict:
    """Overlap counts, clique lower bounds, and DSatur upper bounds by shared vertex count."""
    nodes = data["nodes"]
    edges = data["hyperedges"]
    overlaps = overlap_pairs(nodes, [e["nodes"] for e in edges])
    member_sets = [set(e["nodes"]) for e in edges]
    n_edges = len(edges)

    buckets: dict[str, list[tuple[int, int]]] = {"0": [], "1": [], "2": [], ">=3": []}
    for a, b in overlaps:
        sh = len(member_sets[a] & member_sets[b])
        if sh == 0:
            buckets["0"].append((a, b))
        elif sh == 1:
            buckets["1"].append((a, b))
        elif sh == 2:
            buckets["2"].append((a, b))
        else:
            buckets[">=3"].append((a, b))

    cumulative = {
        ">=0": overlaps,
        ">=1": buckets["1"] + buckets["2"] + buckets[">=3"],
        ">=2": buckets["2"] + buckets[">=3"],
        ">=3": buckets[">=3"],
    }

    exact_bounds = {k: overlap_bounds(n_edges, pairs) for k, pairs in buckets.items()}
    cum_bounds = {k: overlap_bounds(n_edges, pairs) for k, pairs in cumulative.items()}
    total_ov = len(overlaps)
    shares = {
        k: (len(pairs) / total_ov if total_ov > 0 else 0.0)
        for k, pairs in buckets.items()
    }
    return {
        "total_overlaps": total_ov,
        "exact_shared_vertices": exact_bounds,
        "cumulative_shared_vertices": cum_bounds,
        "bucket_shares": shares,
    }


def compute_component_and_outlier_diagnosis(data: dict) -> dict:
    """Analyze connected components, 5-95% quantile outliers, and xy_span inflation."""
    nodes = data["nodes"]
    edges = data["hyperedges"]
    xs = np.array([float(n["x"]) for n in nodes], dtype=float)
    ys = np.array([float(n["y"]) for n in nodes], dtype=float)
    x_min, x_max = float(xs.min()), float(xs.max())
    y_min, y_max = float(ys.min()), float(ys.max())
    x_span = x_max - x_min
    y_span = y_max - y_min
    xy_span = max(x_span, y_span)
    aspect_ratio = xy_span / max(min(x_span, y_span), 1e-12)

    q5x, q95x = [float(v) for v in np.percentile(xs, [5, 95])]
    q5y, q95y = [float(v) for v in np.percentile(ys, [5, 95])]
    core_span_x = q95x - q5x
    core_span_y = q95y - q5y
    core_span = max(core_span_x, core_span_y)
    xy_span_inflation = xy_span / max(core_span, 1e-12)

    comps = hypergraph_connected_components(data)
    node_to_cid = {u: cid for cid, comp in enumerate(comps) for u in comp}
    edge_deg: dict[int, int] = defaultdict(int)
    face_deg: dict[int, int] = defaultdict(int)
    comp_faces = [0] * len(comps)
    comp_edges = [0] * len(comps)
    for edge in edges:
        uniq = list(dict.fromkeys(edge["nodes"]))
        if not uniq:
            continue
        cid = node_to_cid[uniq[0]]
        comp_edges[cid] += 1
        if len(uniq) >= 3:
            comp_faces[cid] += 1
        for u in uniq:
            edge_deg[u] += 1
            if len(uniq) >= 3:
                face_deg[u] += 1

    id_to_xy = {n["id"]: (float(n["x"]), float(n["y"])) for n in nodes}
    main_comp_xs = [id_to_xy[u][0] for u in comps[0]]
    main_comp_ys = [id_to_xy[u][1] for u in comps[0]]
    main_comp_span = max(max(main_comp_xs) - min(main_comp_xs), max(main_comp_ys) - min(main_comp_ys))

    outliers = []
    for n in nodes:
        x, y = float(n["x"]), float(n["y"])
        if x < q5x or x > q95x or y < q5y or y > q95y:
            nid = n["id"]
            outliers.append({
                "node_id": nid,
                "label": n.get("label", ""),
                "x": x,
                "y": y,
                "component_index": node_to_cid[nid],
                "in_main_component": node_to_cid[nid] == 0,
                "edge_degree": edge_deg[nid],
                "face_degree": face_deg[nid],
            })

    non_main_outliers = [o for o in outliers if not o["in_main_component"]]
    comp_summaries = []
    for cid, comp in enumerate(comps):
        cxs = [id_to_xy[u][0] for u in comp]
        cys = [id_to_xy[u][1] for u in comp]
        comp_summaries.append({
            "component_index": cid,
            "vertex_count": len(comp),
            "hyperedge_count": comp_edges[cid],
            "face_count": comp_faces[cid],
            "x_bounds": [min(cxs), max(cxs)],
            "y_bounds": [min(cys), max(cys)],
        })

    return {
        "component_count": len(comps),
        "component_sizes": [len(c) for c in comps],
        "components": comp_summaries,
        "x_bounds": [x_min, x_max],
        "y_bounds": [y_min, y_max],
        "x_span": x_span,
        "y_span": y_span,
        "xy_span": xy_span,
        "aspect_ratio_xy": aspect_ratio,
        "q5_95_x": [q5x, q95x],
        "q5_95_y": [q5y, q95y],
        "core_span_q5_95": core_span,
        "xy_span_inflation_vs_q5_95": xy_span_inflation,
        "main_component_span": main_comp_span,
        "xy_span_inflation_vs_main_component": xy_span / max(main_comp_span, 1e-12),
        "outlier_q5_95_count": len(outliers),
        "outlier_q5_95_in_main_count": len(outliers) - len(non_main_outliers),
        "outlier_q5_95_non_main_count": len(non_main_outliers),
        "non_main_outliers": non_main_outliers,
        "outlier_q5_95_sample": outliers[:25],
    }


def knn_preservation_rate(xy_before: np.ndarray, xy_after: np.ndarray, k: int) -> float:
    """Mean fraction of each vertex's k nearest neighbors preserved from before to after."""
    n = len(xy_before)
    if n <= 1:
        return 1.0
    k_eff = min(k, n - 1)
    _, idx_before = cKDTree(xy_before).query(xy_before, k=k_eff + 1)
    _, idx_after = cKDTree(xy_after).query(xy_after, k=k_eff + 1)
    if k_eff == 1:
        nb_b = idx_before[:, 1:2]
        nb_a = idx_after[:, 1:2]
    else:
        nb_b = idx_before[:, 1:]
        nb_a = idx_after[:, 1:]
    preserved = 0.0
    for i in range(n):
        s_b = set(int(v) for v in nb_b[i] if int(v) != i)
        s_a = set(int(v) for v in nb_a[i] if int(v) != i)
        preserved += len(s_b & s_a) / float(k_eff)
    return float(preserved / n)


def containment_sets(data: dict) -> tuple[set[tuple[int, int]], set[tuple[int, int]]]:
    """Return (covers_set, contains_set) of (hyperedge_index, node_id)."""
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
    covers: set[tuple[int, int]] = set()
    for p_idx, n_idx in pt_tree.query(polygons, predicate="covers").T:
        nid = node_ids[int(n_idx)]
        if nid not in member_sets[int(p_idx)]:
            covers.add((poly_edge_indices[int(p_idx)], nid))

    contains: set[tuple[int, int]] = set()
    for p_idx, n_idx in pt_tree.query(polygons, predicate="contains").T:
        nid = node_ids[int(n_idx)]
        if nid not in member_sets[int(p_idx)]:
            contains.add((poly_edge_indices[int(p_idx)], nid))

    return covers, contains


def baseline_geometry_snapshot(data: dict) -> dict:
    """Compute baseline shape, angle, containment, and min-distance metrics."""
    prob = PolygonProblem(data)
    xy = prob.initial
    faces = face_metrics(prob, xy, reorder=False)
    regs = [f["regularity_ratio"] for f in faces]
    deficits = [f["hull_deficit"] for f in faces]
    min_angles = [interior_min_angle_degrees(xy[prob.members[f]]) for f in prob.faces]
    covers, contains = containment_sets(data)
    d_min = float(cKDTree(xy).query(xy, k=2)[0][:, 1].min()) if prob.n > 1 else None
    return {
        "vertex_count": prob.n,
        "hyperedge_count": len(data["hyperedges"]),
        "face_count": len(prob.faces),
        "mean_regularity_ratio": float(np.mean(regs)) if regs else 1.0,
        "median_regularity_ratio": float(np.median(regs)) if regs else 1.0,
        "worst_regularity_ratio": float(np.max(regs)) if regs else 1.0,
        "concave_face_count": int(sum(d > 1e-7 for d in deficits)),
        "mean_hull_deficit": float(np.mean(deficits)) if deficits else 0.0,
        "acute_lt15_face_count": int(sum(a < 15.0 for a in min_angles)),
        "min_angle_median_deg": float(np.median(min_angles)) if min_angles else 0.0,
        "min_angle_min_deg": float(np.min(min_angles)) if min_angles else 0.0,
        "nonmember_covers_count": len(covers),
        "nonmember_contains_count": len(contains),
        "minimum_node_distance": d_min,
    }


def audit_legacy_c2(before_data: dict, after_data: dict) -> dict:
    """Exhaustive audit of existing C2 repair result against raw input."""
    pb = PolygonProblem(before_data)
    pa = PolygonProblem(after_data)
    xy_b = pb.initial
    xy_a = pa.initial

    xs = xy_b[:, 0]
    ys = xy_b[:, 1]
    xy_span = float(max(xs.max() - xs.min(), ys.max() - ys.min()))
    q5x, q95x = np.percentile(xs, [5, 95])
    q5y, q95y = np.percentile(ys, [5, 95])
    core_span = float(max(q95x - q5x, q95y - q5y))

    disp = np.linalg.norm(xy_a - xy_b, axis=1)
    moved_mask = disp > 1e-12
    disp_stats = {
        "max_raw": float(disp.max()),
        "p95_raw": float(np.percentile(disp, 95)),
        "mean_raw": float(disp.mean()),
        "median_raw": float(np.median(disp)),
        "max_norm_xy_span": float(disp.max() / max(xy_span, 1e-12)),
        "p95_norm_xy_span": float(np.percentile(disp, 95) / max(xy_span, 1e-12)),
        "mean_norm_xy_span": float(disp.mean() / max(xy_span, 1e-12)),
        "max_norm_core_span": float(disp.max() / max(core_span, 1e-12)),
        "p95_norm_core_span": float(np.percentile(disp, 95) / max(core_span, 1e-12)),
        "mean_norm_core_span": float(disp.mean() / max(core_span, 1e-12)),
        "moved_vertex_count": int(moved_mask.sum()),
        "moved_vertex_fraction": float(moved_mask.mean()),
        "knn_preservation_k5": knn_preservation_rate(xy_b, xy_a, 5),
        "knn_preservation_k10": knn_preservation_rate(xy_b, xy_a, 10),
    }

    # Per-face angle & hull deficit regression audit.
    fm_b = {f["id"]: f for f in face_metrics(pb, xy_b, reorder=False)}
    fm_a = {f["id"]: f for f in face_metrics(pa, xy_a, reorder=False)}
    min_angle_regressions = []
    hull_deficit_regressions = []
    for fi in pb.faces:
        edge = before_data["hyperedges"][fi]
        eid = edge["id"]
        ang_b = interior_min_angle_degrees(xy_b[pb.members[fi]])
        ang_a = interior_min_angle_degrees(xy_a[pa.members[fi]])
        def_b = fm_b[eid]["hull_deficit"]
        def_a = fm_a[eid]["hull_deficit"]
        reg_b = fm_b[eid]["regularity_ratio"]
        reg_a = fm_a[eid]["regularity_ratio"]
        if ang_a < ang_b - 1e-9:
            min_angle_regressions.append({
                "hyperedge_index": fi,
                "edge_id": eid,
                "label": edge.get("label", ""),
                "vertices": len(pb.members[fi]),
                "min_angle_before_deg": ang_b,
                "min_angle_after_deg": ang_a,
                "delta_deg": ang_a - ang_b,
                "regularity_before": reg_b,
                "regularity_after": reg_a,
                "hull_deficit_before": def_b,
                "hull_deficit_after": def_a,
            })
        if def_a > def_b + 1e-9:
            hull_deficit_regressions.append({
                "hyperedge_index": fi,
                "edge_id": eid,
                "label": edge.get("label", ""),
                "vertices": len(pb.members[fi]),
                "hull_deficit_before": def_b,
                "hull_deficit_after": def_a,
                "delta_deficit": def_a - def_b,
                "regularity_before": reg_b,
                "regularity_after": reg_a,
            })
    min_angle_regressions.sort(key=lambda r: r["delta_deg"])
    hull_deficit_regressions.sort(key=lambda r: -r["delta_deficit"])

    # Minimum node distance collapse audit.
    dists_b, nn_b = cKDTree(xy_b).query(xy_b, k=2)
    dists_a, nn_a = cKDTree(xy_a).query(xy_a, k=2)
    d_min_b = float(dists_b[:, 1].min())
    d_min_a = float(dists_a[:, 1].min())
    collapse_ratio = d_min_b / max(d_min_a, 1e-15)

    # List all distinct pairs whose after distance < max(1e-3 * xy_span, 0.25 * d_min_b).
    threshold_collapse = max(1e-3 * xy_span, 0.25 * d_min_b)
    collapsed_pairs = []
    seen_pairs: set[tuple[int, int]] = set()
    tree_a = cKDTree(xy_a)
    for u, v in tree_a.query_pairs(r=threshold_collapse):
        pair = (min(u, v), max(u, v))
        if pair in seen_pairs:
            continue
        seen_pairs.add(pair)
        da = float(np.linalg.norm(xy_a[u] - xy_a[v]))
        db = float(np.linalg.norm(xy_b[u] - xy_b[v]))
        if da < db - 1e-12:
            collapsed_pairs.append({
                "node_u": pb.ids[u],
                "node_v": pb.ids[v],
                "dist_before": db,
                "dist_after": da,
                "shrink_factor": db / max(da, 1e-15),
            })
    collapsed_pairs.sort(key=lambda r: r["dist_after"])

    # Strict contains vs covers non-member intrusion audit.
    cov_b, con_b = containment_sets(before_data)
    cov_a, con_a = containment_sets(after_data)
    added_covers = sorted(cov_a - cov_b)
    removed_covers = sorted(cov_b - cov_a)
    added_contains = sorted(con_a - con_b)
    removed_contains = sorted(con_b - con_a)

    node_labels = {n["id"]: n.get("label", "") for n in before_data["nodes"]}
    new_strict_contains_list = []
    for ei, nid in added_contains:
        edge = before_data["hyperedges"][ei]
        new_strict_contains_list.append({
            "hyperedge_index": ei,
            "edge_id": edge["id"],
            "edge_label": edge.get("label", ""),
            "node_id": nid,
            "node_label": node_labels.get(nid, ""),
            "was_in_covers_before": (ei, nid) in cov_b,
        })

    return {
        "available": True,
        "displacement": disp_stats,
        "min_angle_regression_count": len(min_angle_regressions),
        "worst_min_angle_delta_deg": min_angle_regressions[0]["delta_deg"] if min_angle_regressions else 0.0,
        "min_angle_regressions": min_angle_regressions,
        "hull_deficit_regression_count": len(hull_deficit_regressions),
        "worst_hull_deficit_delta": hull_deficit_regressions[0]["delta_deficit"] if hull_deficit_regressions else 0.0,
        "hull_deficit_regressions": hull_deficit_regressions,
        "node_distance_collapse": {
            "d_min_before": d_min_b,
            "d_min_after": d_min_a,
            "collapse_factor_before_over_after": collapse_ratio,
            "recommended_floor_max_1e3span_025dmin": threshold_collapse,
            "collapsed_pairs_count": len(collapsed_pairs),
            "collapsed_pairs": collapsed_pairs,
        },
        "nonmember_containment": {
            "covers_before": len(cov_b),
            "covers_after": len(cov_a),
            "covers_added": len(added_covers),
            "covers_removed": len(removed_covers),
            "contains_before": len(con_b),
            "contains_after": len(con_a),
            "contains_added": len(added_contains),
            "contains_removed": len(removed_contains),
            "new_strict_contains_list": new_strict_contains_list,
        },
    }


def render_markdown(report: dict) -> str:
    lines = [
        "# Phase 0A: Dense Hypergraph Structural Diagnosis & Legacy C2 Audit",
        "",
        f"Generated UTC: `{report['generated_utc']}`",
        "",
        "## 1. Overlap Decomposition by Shared Vertices (0 / 1 / 2 / >=3)",
        "",
        "| Dataset | V | E | Faces | Total |C| | 0-sh | 1-sh | 2-sh | >=3-sh | ω(C) | K_DSatur | ω(0-sh) | K(0-sh) | ω(>=1) | K(>=1) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for ds, info in report["datasets"].items():
        b = info["baseline_geometry"]
        ov = info["overlap_breakdown"]
        ex = ov["exact_shared_vertices"]
        cu = ov["cumulative_shared_vertices"]
        lines.append(
            f"| `{ds}` | {b['vertex_count']} | {b['hyperedge_count']} | {b['face_count']} | "
            f"{ov['total_overlaps']} | {ex['0']['overlap_count']} ({ov['bucket_shares']['0']*100:.1f}%) | "
            f"{ex['1']['overlap_count']} | {ex['2']['overlap_count']} | {ex['>=3']['overlap_count']} | "
            f"{cu['>=0']['clique_lower_bound']} | {cu['>=0']['dsatur_upper_bound']} | "
            f"{ex['0']['clique_lower_bound']} | {ex['0']['dsatur_upper_bound']} | "
            f"{cu['>=1']['clique_lower_bound']} | {cu['>=1']['dsatur_upper_bound']} |"
        )

    lines += [
        "",
        "## 2. Connected Components, 5–95% Outliers & `xy_span` Inflation",
        "",
        "| Dataset | Components | Main Comp V | xy_span | Aspect | Core Span (5–95%) | Inflation (vs 5–95%) | Inflation (vs Main) | Outliers (5–95%) | Non-Main Outliers |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for ds, info in report["datasets"].items():
        co = info["components_and_outliers"]
        lines.append(
            f"| `{ds}` | {co['component_count']} | {co['component_sizes'][0]} | "
            f"{co['xy_span']:.3f} | {co['aspect_ratio_xy']:.2f}:1 | {co['core_span_q5_95']:.3f} | "
            f"{co['xy_span_inflation_vs_q5_95']:.2f}x | {co['xy_span_inflation_vs_main_component']:.2f}x | "
            f"{co['outlier_q5_95_count']} | {co['outlier_q5_95_non_main_count']} |"
        )

    lines += [
        "",
        "## 3. Legacy C2 Repair Audit (`results/experiments/visnotes_c2_repair_01/`)",
        "",
        "| Dataset | Available | Disp Max/p95/Mean (norm xy_span) | k-NN (k=5 / k=10) | Min-Angle Worsened Faces (Worst Δ) | Hull-Deficit Worsened | d_min Before→After (Collapse) | New `covers` / New `contains` |",
        "|---|---|---|---|---:|---:|---|---|",
    ]
    for ds, info in report["datasets"].items():
        c2 = info["legacy_c2_audit"]
        if not c2["available"]:
            lines.append(f"| `{ds}` | No | — | — | — | — | — | — |")
            continue
        dp = c2["displacement"]
        dc = c2["node_distance_collapse"]
        ct = c2["nonmember_containment"]
        lines.append(
            f"| `{ds}` | Yes | "
            f"{dp['max_norm_xy_span']:.4f} / {dp['p95_norm_xy_span']:.4f} / {dp['mean_norm_xy_span']:.4f} | "
            f"{dp['knn_preservation_k5']:.4f} / {dp['knn_preservation_k10']:.4f} | "
            f"{c2['min_angle_regression_count']} ({c2['worst_min_angle_delta_deg']:+.2f}°) | "
            f"{c2['hull_deficit_regression_count']} | "
            f"{dc['d_min_before']:.5f}→{dc['d_min_after']:.5f} ({dc['collapse_factor_before_over_after']:.1f}×) | "
            f"{ct['covers_added']} / {ct['contains_added']} |"
        )

    lines += ["", "### Detailed Legacy C2 Violation Lists", ""]
    for ds, info in report["datasets"].items():
        c2 = info["legacy_c2_audit"]
        if not c2["available"]:
            continue
        lines.append(f"#### `{ds}`")
        lines.append(
            f"- **Min-angle worsened faces**: {c2['min_angle_regression_count']} "
            f"(worst: {c2['worst_min_angle_delta_deg']:+.2f}°)"
        )
        for item in c2["min_angle_regressions"][:10]:
            lines.append(
                f"  - Edge `{item['edge_id']}` ({item['label']}): "
                f"{item['min_angle_before_deg']:.2f}° → {item['min_angle_after_deg']:.2f}° "
                f"({item['delta_deg']:+.2f}°), reg {item['regularity_before']:.3f}→{item['regularity_after']:.3f}"
            )
        if c2["min_angle_regression_count"] > 10:
            lines.append(f"  - ... ({c2['min_angle_regression_count'] - 10} more in `diagnosis.json`)")
        lines.append(
            f"- **Hull-deficit worsened faces**: {c2['hull_deficit_regression_count']} "
            f"(worst Δ: {c2['worst_hull_deficit_delta']:+.5f})"
        )
        dc = c2["node_distance_collapse"]
        lines.append(
            f"- **Collapsed vertex pairs** (< `max(1e-3*span, 0.25*d_min_0)` = {dc['recommended_floor_max_1e3span_025dmin']:.5f}): "
            f"{dc['collapsed_pairs_count']} pairs"
        )
        for p in dc["collapsed_pairs"][:10]:
            lines.append(
                f"  - ({p['node_u']}, {p['node_v']}): {p['dist_before']:.5f} → {p['dist_after']:.5f} "
                f"({p['shrink_factor']:.1f}× shrink)"
            )
        ct = c2["nonmember_containment"]
        lines.append(
            f"- **New strict `contains` intrusions**: {ct['contains_added']} "
            f"(out of {ct['contains_before']}→{ct['contains_after']})"
        )
        for item in ct["new_strict_contains_list"]:
            lines.append(
                f"  - Edge `{item['edge_id']}` ({item['edge_label']}) ← Node `{item['node_id']}` ({item['node_label']}), "
                f"was_in_covers_before={item['was_in_covers_before']}"
            )
        lines.append("")
    return "\n".join(lines) + "\n"


def run_diagnosis(
    datasets: tuple[str, ...] = DEFAULT_DATASETS,
    out_dir: Path = DEFAULT_OUT_DIR,
) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    results: dict[str, dict] = {}

    for ds in datasets:
        in_path, raw_data = resolve_benchmark_input(ds)
        ov_breakdown = compute_overlap_breakdown(raw_data)
        comp_out = compute_component_and_outlier_diagnosis(raw_data)
        base_geom = baseline_geometry_snapshot(raw_data)

        legacy_path = LEGACY_C2_CASES_DIR / ds / "repaired_layout.json"
        if legacy_path.is_file():
            legacy_after = json.loads(legacy_path.read_text(encoding="utf-8-sig"))
            c2_audit = audit_legacy_c2(raw_data, legacy_after)
            c2_audit["legacy_path"] = legacy_path.relative_to(REPO_ROOT).as_posix()
        else:
            c2_audit = {
                "available": False,
                "reason": f"No legacy C2 output under {LEGACY_C2_CASES_DIR.relative_to(REPO_ROOT).as_posix()}/{ds}",
            }

        results[ds] = {
            "input_path": in_path.relative_to(REPO_ROOT).as_posix(),
            "baseline_geometry": base_geom,
            "overlap_breakdown": ov_breakdown,
            "components_and_outliers": comp_out,
            "legacy_c2_audit": c2_audit,
        }
        print(
            f"[diag] {ds}: |C|={ov_breakdown['total_overlaps']} "
            f"(0-sh={ov_breakdown['exact_shared_vertices']['0']['overlap_count']}, "
            f"K={ov_breakdown['cumulative_shared_vertices']['>=0']['dsatur_upper_bound']}), "
            f"comps={comp_out['component_count']}, xy_span={comp_out['xy_span']:.2f} "
            f"(infl={comp_out['xy_span_inflation_vs_q5_95']:.2f}x), "
            f"legacy_c2={c2_audit['available']}",
            flush=True,
        )

    payload = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "datasets": results,
    }
    json_path = out_dir / "diagnosis.json"
    md_path = out_dir / "diagnosis.md"
    json_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    md_path.write_text(render_markdown(payload), encoding="utf-8", newline="\n")
    return payload


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--datasets", nargs="+", default=list(DEFAULT_DATASETS))
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    args = parser.parse_args(argv)
    run_diagnosis(datasets=tuple(args.datasets), out_dir=args.out_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
