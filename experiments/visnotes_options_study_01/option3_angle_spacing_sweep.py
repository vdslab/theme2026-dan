"""Option 3: Camera elevation and layer-spacing sweep on saved bench_01 layouts."""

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

from experiments.tree_optimization_comparison_01.review_results import evaluate, make_geometry, read_json
from experiments.visnotes_metrics import read_layout_metrics
from experiments.visnotes_revision_bench_01.run_experiment import (
    AZIMUTH,
    DATASETS,
    PROJ_AREA_EPS,
    prepare_projection_context,
)

BENCH_CASES = ROOT / "results" / "experiments" / "visnotes_revision_bench_01" / "cases"

OPTION3_DATASETS: tuple[str, ...] = (
    "dblp_tvcg",
    "cleaned_masuta",
    "organ_hematolymphoid",
    "organ_urologic",
    "organ_gynecologic",
    "marseille_fixed",
)

OPTION3_CONDITIONS: tuple[tuple[str, tuple[int | None, ...]], ...] = (
    ("greedy-input", (None,)),
    ("dsatur", (None,)),
    ("proposed_gamma025", (0, 1, 2, 3, 4)),
)

ELEVATIONS: tuple[int, ...] = (35, 45, 55, 60, 75, 90)
SPACING_MULTS: tuple[float, ...] = (0.5, 1.0, 2.0, 3.0)


def projection_metrics_with_spacing(
    geometry,
    levels: tuple[int, ...] | list[int],
    azimuth: float = AZIMUTH,
    elevation: float = 35.0,
    spacing_mult: float = 1.0,
) -> dict:
    """Exact match to visnotes_metrics.projection_metrics, parameterized by layer spacing multiplier."""
    xy = {node["id"]: (node["x"], node["y"]) for node in geometry.data["nodes"]}
    minimum = min(levels)
    x, y = zip(*xy.values())
    span = max(max(x) - min(x), max(y) - min(y))
    xy_span = span if span > 0 else 1.0
    pixels_per_span = 384
    factor = pixels_per_span / xy_span
    x_mid, y_mid = (min(x) + max(x)) / 2, (min(y) + max(y)) / 2
    z_step = spacing_mult * (xy_span / 100.0)
    yaw, pitch = map(math.radians, (azimuth, elevation))
    a, b = -math.sin(yaw) * factor, math.cos(yaw) * factor
    d, e = -math.cos(yaw) * math.sin(pitch) * factor, -math.sin(yaw) * math.sin(pitch) * factor
    height_in_pixels = 0.0 if elevation == 90 else math.cos(pitch) * z_step * factor

    projected = []
    for edge, level in zip(geometry.data["hyperedges"], levels):
        ring = [point for point, _ in groupby(xy[nid] for nid in edge["nodes"])]
        if ring and ring[-1] == ring[0]:
            ring.pop()
        if len(ring) < 3:
            continue
        polygon = Polygon(ring)
        if not polygon.is_valid:
            polygon = polygon.buffer(0)
        if not polygon.is_empty and polygon.area > 0:
            projected.append(affine_transform(
                polygon,
                [a, b, d, e, -a * x_mid - b * y_mid,
                 -d * x_mid - e * y_mid + (level - minimum) * height_in_pixels],
            ))

    scanlines: dict[int, dict[int, int]] = {}
    for polygon in projected:
        left, top, right, bottom = polygon.bounds
        u0, u1 = math.ceil(left - 0.5), math.floor(right - 0.5)
        v0, v1 = math.ceil(top - 0.5), math.floor(bottom - 0.5)
        if u1 < u0 or v1 < v0:
            continue
        screen_x = np.arange(u0, u1 + 1) + 0.5
        covered = contains_xy(polygon, screen_x[None, :], np.arange(v0, v1 + 1)[:, None] + 0.5)
        for v, row in zip(range(v0, v1 + 1), covered):
            if not row.any():
                continue
            values = scanlines.setdefault(v, {})
            for u in np.flatnonzero(row) + u0:
                values[int(u)] = values.get(int(u), 0) + 1
    counts = [count for row in scanlines.values() for count in row.values()]
    pillar_len = evaluate(geometry, levels)["pillar_length"]
    return {
        "covered_pixel_count": len(counts),
        "overdraw_pixel_count": sum(count > 1 for count in counts),
        "overdraw_sample_count": sum(count - 1 for count in counts),
        "max_face_depth": max(counts, default=0),
        "projected_pillar_length_px": 0.0 if elevation == 90 else pillar_len * height_in_pixels,
    }


def projected_crossing_counts_with_spacing(
    proj_ctx: dict,
    levels: tuple[int, ...] | list[int],
    elevation: int,
    spacing_mult: float = 1.0,
) -> dict:
    """Exact match to visnotes_revision_bench_01.projected_crossing_counts, with spacing_mult."""
    faces = proj_ctx["faces"]
    n_faces = len(faces)
    if n_faces < 2:
        return {
            "projected_crossing_pairs": 0,
            "projected_crossing_tp": 0,
            "projected_crossing_fp": 0,
        }
    yaw = math.radians(AZIMUTH)
    pitch = math.radians(float(elevation))
    bottom = min(levels)
    z_step_norm = 0.0 if elevation == 90 else spacing_mult * math.cos(pitch) / 100.0
    a = -math.sin(yaw)
    b = math.cos(yaw)
    d = -math.cos(yaw) * math.sin(pitch)
    e = -math.sin(yaw) * math.sin(pitch)

    projected = [
        affine_transform(poly, [a, b, d, e, 0.0, (levels[idx] - bottom) * z_step_norm])
        for idx, poly in faces
    ]
    shapes = np.asarray(projected, dtype=object)
    overlap = np.zeros((n_faces, n_faces), dtype=bool)
    left, right = STRtree(shapes).query(shapes, predicate="intersects")
    keep = left < right
    left, right = left[keep], right[keep]
    if len(left):
        inter = shapely.intersection(shapes[left], shapes[right])
        overlap[left, right] = shapely.area(inter) > PROJ_AREA_EPS

    hit = overlap[proj_ctx["a_idx"], proj_ctx["b_idx"]]
    truth = proj_ctx["truth"]
    tp = int(np.count_nonzero(hit & truth))
    fp = int(np.count_nonzero(hit & ~truth))
    return {
        "projected_crossing_pairs": tp + fp,
        "projected_crossing_tp": tp,
        "projected_crossing_fp": fp,
    }


def compute_critical_thresholds(
    aggregated: list[dict],
    elevations: tuple[int, ...] = ELEVATIONS,
    datasets: tuple[str, ...] = OPTION3_DATASETS,
    spacing_mults: tuple[float, ...] = SPACING_MULTS,
) -> list[dict]:
    """Identify beating elevation lists, monotonicity, and first-beating angles vs baselines."""
    agg_lookup = {
        (r["dataset"], r["spacing_mult"], r["elevation_deg"], r["condition"]): r
        for r in aggregated
    }
    sorted_els = tuple(sorted(elevations))
    non_90_els = tuple(el for el in sorted_els if el < 90)
    critical_thresholds: list[dict] = []
    for dataset_name in datasets:
        for sp in spacing_mults:
            for baseline in ("greedy-input", "dsatur"):
                crit = {
                    "dataset": dataset_name,
                    "spacing_mult": sp,
                    "baseline": baseline,
                }
                for mkey in ("overdraw_pixel_count", "projected_crossing_pairs", "projected_crossing_fp", "projected_pillar_length_px"):
                    beating_angles = [
                        el for el in sorted_els
                        if agg_lookup[(dataset_name, sp, el, "proposed_gamma025")][mkey]["median"]
                        <= agg_lookup[(dataset_name, sp, el, baseline)][mkey]["median"]
                    ]
                    non_90_beating = [el for el in beating_angles if el < 90]
                    is_mono = bool(non_90_beating) and non_90_beating == [
                        el for el in non_90_els if el >= non_90_beating[0]
                    ]
                    crit[f"{mkey}_first_angle_incl90"] = min(beating_angles) if beating_angles else None
                    crit[f"{mkey}_first_angle_lt90"] = min(non_90_beating) if non_90_beating else None
                    crit[f"{mkey}_winning_angles_lt90"] = non_90_beating
                    crit[f"{mkey}_is_monotonic_lt90"] = is_mono
                both_lt90 = [
                    el for el in non_90_els
                    if agg_lookup[(dataset_name, sp, el, "proposed_gamma025")]["overdraw_pixel_count"]["median"]
                    <= agg_lookup[(dataset_name, sp, el, baseline)]["overdraw_pixel_count"]["median"]
                    and agg_lookup[(dataset_name, sp, el, "proposed_gamma025")]["projected_crossing_fp"]["median"]
                    <= agg_lookup[(dataset_name, sp, el, baseline)]["projected_crossing_fp"]["median"]
                ]
                both_is_mono = bool(both_lt90) and both_lt90 == [
                    el for el in non_90_els if el >= both_lt90[0]
                ]
                crit["both_overdraw_and_fp_first_lt90"] = min(both_lt90) if both_lt90 else None
                crit["both_overdraw_and_fp_winning_angles_lt90"] = both_lt90
                crit["both_overdraw_and_fp_is_monotonic_lt90"] = both_is_mono
                critical_thresholds.append(crit)
    return critical_thresholds


def run_option3(
    output_dir: Path,
    bench_cases_dir: Path = BENCH_CASES,
    datasets: tuple[str, ...] = OPTION3_DATASETS,
    elevations: tuple[int, ...] = ELEVATIONS,
    spacing_mults: tuple[float, ...] = SPACING_MULTS,
) -> dict:
    """Sweep camera elevation and layer spacing across saved layouts and identify critical thresholds."""
    output_dir.mkdir(parents=True, exist_ok=True)
    rows: list[dict] = []

    for dataset_name in datasets:
        _, source_path = DATASETS[dataset_name]
        geom = make_geometry(source_path, 1e-5)
        proj_ctx = prepare_projection_context(geom)

        for cond_name, seeds in OPTION3_CONDITIONS:
            for seed in seeds:
                tag = "deterministic" if seed is None else f"seed-{seed}"
                layout_path = bench_cases_dir / dataset_name / cond_name / tag / "layout.json"
                layout = read_json(layout_path)
                levels, metrics = read_layout_metrics(layout, geom, f"opt3/{dataset_name}/{cond_name}/{tag}")

                # 90-deg is spacing-invariant; compute once per layout
                cache_90 = None
                if 90 in elevations:
                    r90 = projection_metrics_with_spacing(geom, levels, AZIMUTH, 90.0, 1.0)
                    c90 = projected_crossing_counts_with_spacing(proj_ctx, levels, 90, 1.0)
                    cache_90 = {**r90, **c90}

                for sp in spacing_mults:
                    for el in elevations:
                        if el == 90 and cache_90 is not None:
                            res = cache_90
                        else:
                            r = projection_metrics_with_spacing(geom, levels, AZIMUTH, float(el), sp)
                            c = projected_crossing_counts_with_spacing(proj_ctx, levels, el, sp)
                            res = {**r, **c}
                        rows.append({
                            "dataset": dataset_name,
                            "condition": cond_name,
                            "seed": tag,
                            "spacing_mult": sp,
                            "elevation_deg": el,
                            "K": metrics["used_layer_count"],
                            "B": metrics["pillar_length"],
                            **res,
                        })

    # Aggregate median across seeds per (dataset, spacing_mult, elevation_deg, condition)
    metric_keys = (
        "overdraw_pixel_count",
        "overdraw_sample_count",
        "covered_pixel_count",
        "projected_crossing_pairs",
        "projected_crossing_tp",
        "projected_crossing_fp",
        "projected_pillar_length_px",
    )
    aggregated: list[dict] = []
    agg_lookup: dict[tuple[str, float, int, str], dict] = {}
    for dataset_name in datasets:
        for sp in spacing_mults:
            for el in elevations:
                for cond_name, _ in OPTION3_CONDITIONS:
                    grp = [
                        r for r in rows
                        if r["dataset"] == dataset_name
                        and r["spacing_mult"] == sp
                        and r["elevation_deg"] == el
                        and r["condition"] == cond_name
                    ]
                    entry = {
                        "dataset": dataset_name,
                        "spacing_mult": sp,
                        "elevation_deg": el,
                        "condition": cond_name,
                        "n_seeds": len(grp),
                    }
                    for k in metric_keys:
                        vals = [r[k] for r in grp]
                        entry[k] = {
                            "median": float(median(vals)),
                            "min": float(min(vals)),
                            "max": float(max(vals)),
                        }
                    aggregated.append(entry)
                    agg_lookup[(dataset_name, sp, el, cond_name)] = entry

    # Identify winning angle sets, monotonicity, and first-beating elevation
    critical_thresholds = compute_critical_thresholds(
        aggregated,
        elevations=elevations,
        datasets=datasets,
        spacing_mults=spacing_mults,
    )

    if rows:
        csv_path = output_dir / "option3_results.csv"
        fieldnames = list(rows[0].keys())
        with csv_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(rows)

    return {
        "rows": rows,
        "aggregated": aggregated,
        "critical_thresholds": critical_thresholds,
    }
