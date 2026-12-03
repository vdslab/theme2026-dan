"""Option 1: 1-hop Focus+Context 35-degree projection metrics on saved layouts."""

from __future__ import annotations

import csv
from itertools import groupby
import math
from pathlib import Path
from statistics import median
import sys

import numpy as np
import shapely
from shapely import STRtree, contains_xy
from shapely.affinity import affine_transform
from shapely.geometry import Polygon

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.tree_optimization_comparison_01.review_results import make_geometry, read_json
from experiments.visnotes_metrics import read_layout_metrics
from experiments.visnotes_revision_bench_01.run_experiment import (
    AZIMUTH,
    DATASETS,
    PROJ_AREA_EPS,
    prepare_projection_context,
)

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
    face_pos_by_eid = {eid: pos for pos, (eid, _) in enumerate(faces_norm)}
    local_face_positions = [pos for pos, (eid, _) in enumerate(faces_norm) if eid in local_set]
    local_face_eids = [faces_norm[pos][0] for pos in local_face_positions]

    # Exact projected crossing breakdown within local_set
    yaw, pitch = math.radians(azimuth), math.radians(elevation)
    bottom = min(levels)
    z_step_norm = 0.0 if elevation == 90 else spacing_mult * math.cos(pitch) / 100.0
    a, b = -math.sin(yaw), math.cos(yaw)
    d, e = -math.cos(yaw) * math.sin(pitch), -math.sin(yaw) * math.sin(pitch)

    proj_shapes = [
        affine_transform(faces_norm[pos][1], [a, b, d, e, 0.0, (levels[faces_norm[pos][0]] - bottom) * z_step_norm])
        for pos in local_face_positions
    ]
    n_local = len(proj_shapes)
    shared = np.zeros((geometry.size, geometry.size), dtype=bool)
    for i, j, cnt in geometry.pair_counts:
        if cnt:
            shared[i, j] = True
            shared[j, i] = True

    ff_pairs = ff_tp = ff_fp = 0
    fc_pairs = fc_tp = fc_fp = 0
    cc_pairs = cc_tp = cc_fp = 0
    if n_local >= 2:
        arr = np.asarray(proj_shapes, dtype=object)
        left, right = STRtree(arr).query(arr, predicate="intersects")
        keep = left < right
        left, right = left[keep], right[keep]
        if len(left):
            inter = shapely.intersection(arr[left], arr[right])
            areas = shapely.area(inter)
            for li, ri, area in zip(left, right, areas):
                if area <= PROJ_AREA_EPS:
                    continue
                ea, eb = local_face_eids[int(li)], local_face_eids[int(ri)]
                is_true = bool(shared[ea, eb])
                fa, fb = ea in focus_set, eb in focus_set
                if fa and fb:
                    ff_pairs += 1
                    ff_tp += int(is_true)
                    ff_fp += int(not is_true)
                elif fa or fb:
                    fc_pairs += 1
                    fc_tp += int(is_true)
                    fc_fp += int(not is_true)
                else:
                    cc_pairs += 1
                    cc_tp += int(is_true)
                    cc_fp += int(not is_true)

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
) -> dict:
    """Evaluate all Option 1 datasets, hubs, and saved conditions."""
    output_dir.mkdir(parents=True, exist_ok=True)
    rows: list[dict] = []
    all_conditions: list[tuple[str, Path, tuple[int | None, ...]]] = [
        (cond_name, bench_cases_dir, seeds) for cond_name, seeds in OPTION1_CONDITIONS
    ]
    all_conditions.extend(extra_case_sources)

    for dataset_name, hubs in OPTION1_DATASETS.items():
        _, source_path = DATASETS[dataset_name]
        geom = make_geometry(source_path, 1e-5)
        proj_ctx = prepare_projection_context(geom)

        for cond_name, cases_root, seeds in all_conditions:
            for seed in seeds:
                tag = "deterministic" if seed is None else f"seed-{seed}"
                layout_path = cases_root / dataset_name / cond_name / tag / "layout.json"
                case_path = cases_root / dataset_name / cond_name / tag / "case.json"
                if not layout_path.is_file():
                    continue
                layout = read_json(layout_path)
                levels, metrics = read_layout_metrics(layout, geom, f"{dataset_name}/{cond_name}/{tag}")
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

    return {
        "rows": rows,
        "aggregated": aggregated,
    }
