#!/usr/bin/env python3
"""Sequential single-threaded Phase 2 benchmark for VisNotes (C1/C2/C3)."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from itertools import groupby
import json
import math
import os
from pathlib import Path
import platform
import shutil
from statistics import median
import subprocess
import sys
from time import monotonic

THREAD_LIMITS = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "BLIS_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
}
os.environ.update(THREAD_LIMITS)

import numpy as np
import scipy
import shapely
from shapely import STRtree
from shapely.affinity import affine_transform
from shapely.geometry import Point, Polygon

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.tree_optimization_comparison_01.review_results import (
    close,
    evaluate,
    file_hash,
    make_geometry,
    read_json,
)
from experiments.visnotes_final_bench_01.report_builder import build_report
from experiments.visnotes_metrics import (
    check_report_metrics,
    projection_metrics,
    read_layout_metrics,
)

EXPERIMENT_ID = "visnotes_final_bench_01"
REG = 1e-5
AREA_TOLERANCE = 1e-9
PROJ_AREA_EPS = 1e-12
ELEVATIONS = (35, 75, 90)
AZIMUTH = 45.0
AZIMUTHS_4DIR = (45, 135, 225, 315)
DEFAULT_LIBRARY = ROOT / "native" / "build" / "compact_search.dll"
DEFAULT_OUTPUT = ROOT / "results" / "experiments" / EXPERIMENT_ID

DATASETS: dict[str, tuple[str, Path]] = {
    # Masuta family (4)
    "cleaned_masuta_separated": ("masuta", ROOT / "experiments" / "visnotes_revision_01" / "data" / "cleaned_masuta_separated.json"),
    "organ_hematolymphoid": ("masuta", ROOT / "experiments" / "visnotes_revision_01" / "data" / "organ_hematolymphoid.json"),
    "organ_urologic": ("masuta", ROOT / "experiments" / "visnotes_revision_01" / "data" / "organ_urologic.json"),
    "organ_gynecologic": ("masuta", ROOT / "experiments" / "visnotes_revision_01" / "data" / "organ_gynecologic.json"),
    # Public benchmarks (6)
    "dblp_tvcg": ("public", ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tvcg.json"),
    "dblp_tpami": ("public", ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami.json"),
    "marseille_fixed": ("public", ROOT / "experiments" / "visnotes_revision_01" / "data" / "marseille_fixed.json"),
    "dblp_tor_2020": ("public", ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tor_2020.json"),
    "dblp_thms_2023": ("public", ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_thms_2023.json"),
    "dblp_tpami_2020": ("public", ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami_2020.json"),
    # Legacy XY-Z reference (1)
    "original": ("legacy", ROOT / "original.json"),
    # C2 local-repair comparisons (2)
    "dblp_tvcg_c2_repaired": (
        "c2_repaired",
        ROOT / "results" / "experiments" / "visnotes_c2_repair_01" / "cases" / "dblp_tvcg" / "repaired_layout.json",
    ),
    "cleaned_masuta_separated_c2_repaired": (
        "c2_repaired",
        ROOT / "results" / "experiments" / "visnotes_c2_repair_01" / "cases" / "cleaned_masuta_separated" / "repaired_layout.json",
    ),
}

REP_SINGLE_INPUTS = (
    "dblp_tvcg",
    "cleaned_masuta_separated",
    "organ_hematolymphoid",
    "organ_urologic",
    "organ_gynecologic",
    "dblp_thms_2023",
    "dblp_tpami_2020",
)

REP_ABLATION_INPUTS = (
    "dblp_tvcg",
    "cleaned_masuta_separated",
    "organ_urologic",
    "dblp_thms_2023",
)

TREE_INPUTS = (
    "dblp_tvcg",
    "dblp_tor_2020",
    "organ_urologic",
)


@dataclass(frozen=True)
class ConditionSpec:
    name: str
    solver: str
    method: str
    objective: str
    alpha: float = 0.25
    gamma: float = 0.25
    z_align: bool = True
    proj_mode: str = "4dir"
    proj_weight: float = 0.0
    penetration_mode: str = "inclusive"
    moves: tuple[str, ...] = ("move", "kempe", "swap", "shift")
    warm_start_extra_layers: int = 0
    warm_start_budget_mode: str = "even"
    optimize_free_edges: bool | None = None
    deterministic: bool = False
    only_inputs: tuple[str, ...] | None = None
    seeds_override: tuple[int, ...] | None = None
    case_budget_override: float | None = None
    internal_budget_override: float | None = None


CONDITIONS: tuple[ConditionSpec, ...] = (
    # Deterministic baselines (5)
    ConditionSpec(
        "greedy-input", "solve_layers_compact.py", "greedy-input", "hybrid",
        alpha=0.25, gamma=0.25, z_align=False, optimize_free_edges=False, deterministic=True,
    ),
    ConditionSpec(
        "greedy-size", "solve_layers_compact.py", "greedy-size", "hybrid",
        alpha=0.25, gamma=0.25, z_align=False, optimize_free_edges=False, deterministic=True,
    ),
    ConditionSpec(
        "greedy-degree", "solve_layers_compact.py", "greedy-degree", "hybrid",
        alpha=0.25, gamma=0.25, z_align=False, optimize_free_edges=False, deterministic=True,
    ),
    ConditionSpec(
        "dsatur", "solve_layers_compact.py", "dsatur", "hybrid",
        alpha=0.25, gamma=0.25, z_align=False, optimize_free_edges=False, deterministic=True,
    ),
    ConditionSpec(
        "dsatur+free", "solve_layers_compact.py", "dsatur", "hybrid",
        alpha=0.25, gamma=0.25, z_align=False, optimize_free_edges=True, deterministic=True,
    ),
    # Proposed native C++ methods (4)
    ConditionSpec(
        "base_3d", "solve_layers_compact.py", "anneal", "hybrid",
        alpha=0.25, gamma=0.25, z_align=True, proj_mode="4dir", proj_weight=0.0,
    ),
    ConditionSpec(
        "proj35_4dir_w05", "solve_layers_compact.py", "anneal", "hybrid",
        alpha=0.25, gamma=0.25, z_align=True, proj_mode="4dir", proj_weight=0.5,
    ),
    ConditionSpec(
        "proj35_4dir_w10", "solve_layers_compact.py", "anneal", "hybrid",
        alpha=0.25, gamma=0.25, z_align=True, proj_mode="4dir", proj_weight=1.0,
    ),
    ConditionSpec(
        "proj35_single_w05", "solve_layers_compact.py", "anneal", "hybrid",
        alpha=0.25, gamma=0.25, z_align=False, proj_mode="single", proj_weight=0.5,
        only_inputs=REP_SINGLE_INPUTS,
    ),
    # Search ablations (2)
    ConditionSpec(
        "no_shift", "solve_layers_compact.py", "anneal", "hybrid",
        alpha=0.25, gamma=0.25, z_align=True, proj_mode="4dir", proj_weight=1.0,
        moves=("move", "kempe", "swap"),
        only_inputs=REP_ABLATION_INPUTS,
    ),
    ConditionSpec(
        "warm_plus1_per_stage", "solve_layers_compact.py", "anneal", "hybrid",
        alpha=0.25, gamma=0.25, z_align=True, proj_mode="4dir", proj_weight=1.0,
        warm_start_extra_layers=1, warm_start_budget_mode="per-stage",
        only_inputs=REP_ABLATION_INPUTS,
    ),
    # Legacy tree SA baseline (1)
    ConditionSpec(
        "tree_sa", "solve_layers_tree.py", "anneal", "squared",
        alpha=1.0, gamma=0.0, z_align=False,
        only_inputs=TREE_INPUTS,
        seeds_override=(0, 1, 2),
        case_budget_override=36.0,
        internal_budget_override=30.0,
    ),
)

ALL_CONDITIONS: dict[str, ConditionSpec] = {spec.name: spec for spec in CONDITIONS}


def root_relative(path: Path) -> str:
    resolved = path.resolve()
    return resolved.relative_to(ROOT.resolve()).as_posix() if resolved.is_relative_to(ROOT.resolve()) else str(resolved)


def save_json(path: Path, payload: object, *, overwrite: bool = False) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    mode = "w" if overwrite else "x"
    with path.open(mode, encoding="utf-8", newline="\n") as handle:
        json.dump(payload, handle, indent=2, ensure_ascii=False, allow_nan=False)
        handle.write("\n")


def compute_git_commit() -> str:
    return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()


def independent_strtree_overlaps(data: dict) -> tuple[tuple[int, int], ...]:
    """Independently compute polygon overlap pairs via Shapely STRtree."""
    xy = {node["id"]: (float(node["x"]), float(node["y"])) for node in data["nodes"]}
    polys: list[Polygon] = []
    poly_indices: list[int] = []
    for edge_idx, edge in enumerate(data["hyperedges"]):
        ring = [pt for pt, _ in groupby(xy[nid] for nid in edge["nodes"])]
        if ring and ring[-1] == ring[0]:
            ring.pop()
        if len(ring) < 3:
            continue
        poly = Polygon(ring)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly is not None and not poly.is_empty and poly.area > AREA_TOLERANCE:
            polys.append(poly)
            poly_indices.append(edge_idx)
    if len(polys) < 2:
        return ()
    shapes = np.asarray(polys, dtype=object)
    left, right = STRtree(shapes).query(shapes, predicate="intersects")
    keep = left < right
    left, right = left[keep], right[keep]
    if not len(left):
        return ()
    areas = shapely.area(shapely.intersection(shapes[left], shapes[right]))
    hits = np.flatnonzero(areas > AREA_TOLERANCE)
    return tuple(sorted((poly_indices[int(left[k])], poly_indices[int(right[k])]) for k in hits))


def independent_penetration_and_spans(data: dict, levels: tuple[int, ...] | list[int]) -> dict:
    """Independently compute P(z) (inclusive, strict interior, boundary coincidence) and vertex spans via STRtree."""
    nodes = data["nodes"]
    xy = {node["id"]: (float(node["x"]), float(node["y"])) for node in nodes}
    incident: dict[int, list[int]] = {node["id"]: [] for node in nodes}
    polys: list[Polygon] = []
    poly_edges: list[int] = []
    for edge_idx, edge in enumerate(data["hyperedges"]):
        for nid in set(edge["nodes"]):
            incident[nid].append(edge_idx)
        ring = [pt for pt, _ in groupby(xy[nid] for nid in edge["nodes"])]
        if ring and ring[-1] == ring[0]:
            ring.pop()
        if len(ring) < 3:
            continue
        poly = Polygon(ring)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly is not None and not poly.is_empty and poly.area > AREA_TOLERANCE:
            polys.append(poly)
            poly_edges.append(edge_idx)

    tree = STRtree(polys) if polys else None
    strict_pen = 0
    boundary_pen = 0
    worst_span = 0
    for node in nodes:
        inc = incident[node["id"]]
        if len(inc) < 2:
            continue
        inc_layers = [int(levels[e]) for e in inc]
        lo, hi = min(inc_layers), max(inc_layers)
        span = hi - lo
        if span > worst_span:
            worst_span = span
        if lo < hi and tree is not None:
            inc_set = set(inc)
            for pos in tree.query(Point(xy[node["id"]]), predicate="within"):
                eid = poly_edges[pos]
                if eid not in inc_set:
                    fz = int(levels[eid])
                    if lo < fz < hi:
                        strict_pen += 1
                    elif fz == lo or fz == hi:
                        boundary_pen += 1

    return {
        "pillar_penetration_count": strict_pen + boundary_pen,
        "strict_interior_penetration_count": strict_pen,
        "boundary_layer_coincidence_count": boundary_pen,
        "worst_vertex_span": worst_span,
    }


def prepare_projection_context(geometry) -> dict:
    """Precompute normalized face polygons and vertex-sharing matrix once per input."""
    data = geometry.data
    xy = {node["id"]: (float(node["x"]), float(node["y"])) for node in data["nodes"]}
    pts = np.asarray(list(xy.values()), dtype=float)
    center = (pts.max(axis=0) + pts.min(axis=0)) / 2.0
    span = float(max(np.ptp(pts, axis=0))) or 1.0
    normalized = {nid: ((x - center[0]) / span, (y - center[1]) / span) for nid, (x, y) in xy.items()}

    faces: list[tuple[int, Polygon]] = []
    for idx, edge in enumerate(data["hyperedges"]):
        if len(set(edge["nodes"])) < 3:
            continue
        ring = [pt for pt, _ in groupby(normalized[nid] for nid in edge["nodes"])]
        if ring and ring[-1] == ring[0]:
            ring.pop()
        if len(set(ring)) < 3:
            continue
        poly = Polygon(ring)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly is not None and not poly.is_empty and poly.area > 0.0:
            faces.append((idx, poly))

    shared = np.zeros((geometry.size, geometry.size), dtype=bool)
    for i, j, count in geometry.pair_counts:
        if count:
            shared[i, j] = True
            shared[j, i] = True

    indices = np.asarray([idx for idx, _ in faces], dtype=int)
    a_idx, b_idx = np.triu_indices(len(faces), k=1)
    truth = shared[indices[a_idx], indices[b_idx]] if len(a_idx) else np.empty(0, dtype=bool)
    return {
        "faces": faces,
        "a_idx": a_idx,
        "b_idx": b_idx,
        "truth": truth,
    }


def projected_crossing_counts(
    proj_ctx: dict,
    levels: tuple[int, ...] | list[int],
    elevation: int,
    azimuth: float = AZIMUTH,
) -> dict:
    """Count projected polygon-pair overlaps (total = tp + fp, plus tp/fp/fn/tn)."""
    faces = proj_ctx["faces"]
    n_faces = len(faces)
    if n_faces < 2:
        return {
            "faces_measured": n_faces,
            "face_pairs": 0,
            "projected_crossing_pairs": 0,
            "projected_crossing_tp": 0,
            "projected_crossing_fp": 0,
            "projected_crossing_fn": 0,
            "projected_crossing_tn": 0,
        }
    yaw = math.radians(azimuth)
    pitch = math.radians(float(elevation))
    bottom = min(levels)
    z_step_norm = 0.0 if elevation == 90 else math.cos(pitch) / 100.0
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
    fn = int(np.count_nonzero(~hit & truth))
    tn = int(np.count_nonzero(~hit & ~truth))
    return {
        "faces_measured": n_faces,
        "face_pairs": len(hit),
        "projected_crossing_pairs": tp + fp,
        "projected_crossing_tp": tp,
        "projected_crossing_fp": fp,
        "projected_crossing_fn": fn,
        "projected_crossing_tn": tn,
    }


def compute_all_projections(
    geometry,
    proj_ctx: dict,
    levels: tuple[int, ...] | list[int],
    elevations: tuple[int, ...] = ELEVATIONS,
) -> dict:
    result = {}
    for deg in elevations:
        raster = projection_metrics(geometry, levels, azimuth=AZIMUTH, elevation=float(deg))
        crossings = projected_crossing_counts(proj_ctx, levels, deg, azimuth=AZIMUTH)
        pillar_px = 0.0 if deg == 90 else raster["projected_pillar_length_px"]
        result[str(deg)] = {
            "elevation_degrees": deg,
            "azimuth_degrees": AZIMUTH,
            "covered_pixel_count": raster["covered_pixel_count"],
            "overdraw_pixel_count": raster["overdraw_pixel_count"],
            "overdraw_sample_count": raster["overdraw_sample_count"],
            "max_face_depth": raster["max_face_depth"],
            "projected_pillar_length_px": pillar_px,
            **crossings,
        }
    return result


def compute_35_4dir_crossings(proj_ctx: dict, levels: tuple[int, ...] | list[int]) -> dict:
    """Compute exact 35-deg TP and FP across all 4 azimuths (45, 135, 225, 315) plus mean/max_dir/std."""
    per_dir = {
        az: projected_crossing_counts(proj_ctx, levels, 35, azimuth=float(az))
        for az in AZIMUTHS_4DIR
    }
    fps = [per_dir[az]["projected_crossing_fp"] for az in AZIMUTHS_4DIR]
    tps = [per_dir[az]["projected_crossing_tp"] for az in AZIMUTHS_4DIR]
    fp_arr = np.asarray(fps, dtype=float)
    worst_pos = int(np.argmax(fps))
    out: dict[str, object] = {
        "azimuths_degrees": list(AZIMUTHS_4DIR),
        "elevation_degrees": 35,
        "std_ddof": 0,
        "mean_fp": float(np.mean(fp_arr)),
        "max_fp": int(np.max(fps)),
        "min_fp": int(np.min(fps)),
        "std_fp": float(np.std(fp_arr, ddof=0)),
        "worst_azimuth": AZIMUTHS_4DIR[worst_pos],
        "mean_tp": float(np.mean(np.asarray(tps, dtype=float))),
    }
    for az in AZIMUTHS_4DIR:
        out[f"az{az}_fp"] = per_dir[az]["projected_crossing_fp"]
        out[f"az{az}_tp"] = per_dir[az]["projected_crossing_tp"]
        out[f"az{az}_pairs"] = per_dir[az]["projected_crossing_pairs"]
    return out


def build_solver_command(
    spec: ConditionSpec,
    source: Path,
    case_dir: Path,
    seed: int | None,
    max_iterations: int,
    internal_budget: float,
    library: Path,
) -> list[str]:
    out_layout = case_dir / "layout.json"
    out_report = case_dir / "report.json"
    if spec.solver == "solve_layers_compact.py":
        iters = 0 if spec.deterministic else max_iterations
        cmd = [
            sys.executable,
            "-B",
            str(ROOT / spec.solver),
            str(source),
            str(out_layout),
            "--report",
            str(out_report),
            "--backend",
            "native",
            "--native-library",
            str(library),
            "--method",
            spec.method,
            "--objective",
            spec.objective,
            "--alpha",
            str(spec.alpha),
            "--gamma",
            str(spec.gamma),
            "--penetration-mode",
            spec.penetration_mode,
            "--proj-mode",
            spec.proj_mode,
            "--proj-weight",
            str(spec.proj_weight),
            "--seed",
            str(0 if seed is None else seed),
            "--reg",
            str(REG),
            "--max-iterations",
            str(iters),
            "--time-budget",
            f"{internal_budget:.3f}",
            "--warm-start-extra-layers",
            str(spec.warm_start_extra_layers),
            "--warm-start-budget-mode",
            spec.warm_start_budget_mode,
            "--moves",
            *spec.moves,
        ]
        if spec.optimize_free_edges is True:
            cmd.append("--optimize-free-edges")
        elif spec.optimize_free_edges is False:
            cmd.append("--no-optimize-free-edges")
        cmd.append("--z-align" if spec.z_align else "--no-z-align")
        return cmd
    if spec.solver == "solve_layers_tree.py":
        return [
            sys.executable,
            "-B",
            str(ROOT / spec.solver),
            str(source),
            str(out_layout),
            "--report",
            str(out_report),
            "--initial-output",
            str(case_dir / "initial.json"),
            "--checkpoint",
            str(case_dir / "checkpoint.json"),
            "--seed",
            str(0 if seed is None else seed),
            "--reg",
            str(REG),
            "--max-iterations",
            str(max_iterations),
            "--time-budget",
            f"{internal_budget:.3f}",
            "--quiet",
        ]
    raise ValueError(f"Unsupported solver: {spec.solver}")


def verify_compact_case(
    report: dict,
    geometry,
    levels: tuple[int, ...],
    metrics: dict,
    proj4: dict,
    spec: ConditionSpec,
    seed: int | None,
    max_iterations: int,
) -> dict:
    if report["backend"] != "native":
        raise ValueError(f"Expected native backend, got {report['backend']!r}")
    if report["input_sha256"] != geometry.hashes["input_sha256"]:
        raise ValueError("Report input_sha256 mismatch")
    if report["problem_signature"] != geometry.hashes["problem_signature"]:
        raise ValueError("Report problem_signature mismatch")
    if report["quadratic_metric"] != "l2_scaled_qp":
        raise ValueError("Report quadratic_metric mismatch")

    settings = report["settings"]
    expected_iters = 0 if spec.deterministic else max_iterations
    expected_seed = 0 if seed is None else seed
    expected_free = (spec.method == "anneal") if spec.optimize_free_edges is None else spec.optimize_free_edges
    for key, val in (
        ("method", spec.method),
        ("objective", spec.objective),
        ("alpha", spec.alpha),
        ("gamma", spec.gamma),
        ("reg", REG),
        ("seed", expected_seed),
        ("max_iterations", expected_iters),
        ("z_align", spec.z_align),
        ("proj_mode", spec.proj_mode),
        ("proj_weight", spec.proj_weight),
        ("penetration_mode", spec.penetration_mode),
        ("warm_start_extra_layers", spec.warm_start_extra_layers),
        ("warm_start_budget_mode", spec.warm_start_budget_mode),
        ("moves", list(spec.moves)),
        ("optimize_free_edges", expected_free),
    ):
        if settings.get(key) != val:
            raise ValueError(f"Setting mismatch for {key}: {settings.get(key)!r} != {val!r}")

    check_report_metrics(report["metrics"], metrics, spec.name, check_spans=True)
    for key in (
        "pillar_penetration_count",
        "strict_interior_penetration_count",
        "boundary_layer_coincidence_count",
    ):
        if report["metrics"][key] != metrics[key]:
            raise ValueError(f"{key} mismatch: report={report['metrics'][key]} vs independent={metrics[key]}")

    if spec.proj_weight > 0.0:
        if spec.proj_mode == "4dir":
            rep_4dir = report["metrics"].get("proj35_4dir_mean_fp")
            if rep_4dir is None or not math.isclose(rep_4dir, proj4["mean_fp"], rel_tol=1e-9, abs_tol=1e-9):
                raise ValueError(f"proj35_4dir_mean_fp mismatch: report={rep_4dir} vs independent={proj4['mean_fp']}")
        else:
            rep_az45 = report["metrics"].get("proj35_az45_fp")
            if rep_az45 != proj4["az45_fp"]:
                raise ValueError(f"proj35_az45_fp mismatch: report={rep_az45} vs independent={proj4['az45_fp']}")

    stages = report["stages"]
    if not stages or stages[-1]["layers"] != list(levels):
        raise ValueError("Final stage layers do not match layout.json")

    search_seconds = sum(float(s["elapsed_seconds"]) for s in stages)
    return {
        "iterations": report["iterations"],
        "termination_reason": report["termination_reason"],
        "solver_elapsed_seconds": report["elapsed_seconds"],
        "preprocessing_seconds": report["preprocessing_seconds"],
        "search_elapsed_seconds": search_seconds,
        "z_inverted": report.get("z_inverted", False),
        "initial_color_count": report.get("initial_color_count"),
        "clique_lower_bound": report.get("clique_lower_bound"),
        "proven_minimum_layers": report.get("proven_minimum_layers"),
        "start_temperature": stages[-1].get("start_temperature"),
        "optimized_value": report["optimized_value"],
    }


def verify_tree_case(
    report: dict,
    geometry,
    levels: tuple[int, ...],
    metrics: dict,
    spec: ConditionSpec,
    seed: int | None,
    max_iterations: int,
    case_dir: Path,
) -> dict:
    if report["provenance"]["input_sha256"] != geometry.hashes["input_sha256"]:
        raise ValueError("Tree report input_sha256 mismatch")
    if report["problem_signature"] != geometry.hashes["problem_signature"]:
        raise ValueError("Tree report problem_signature mismatch")
    settings = report["settings"]
    if settings["seed"] != (0 if seed is None else seed) or settings["reg"] != REG or settings["max_iterations"] != max_iterations:
        raise ValueError("Tree report settings mismatch")
    if report["best"]["layers"] != list(levels):
        raise ValueError("Tree report best layers do not match layout.json")
    check_report_metrics(report["best_metrics"], metrics, spec.name, check_spans=False)
    for aux_name, expected in (("initial.json", report["initial"]), ("checkpoint.json", report["best"])):
        aux_levels, aux_metrics = read_layout_metrics(read_json(case_dir / aux_name), geometry, aux_name, continuous=False)
        if list(aux_levels) != expected["layers"]:
            raise ValueError(f"{aux_name}: saved layers differ from tree report")
        check_report_metrics(expected["metrics"], aux_metrics, aux_name, check_spans=False)
    total_s = float(report["summary"]["total_seconds"])
    prep_s = report["provenance"].get("preprocessing_seconds")
    search_s = max(0.0, total_s - float(prep_s)) if prep_s is not None else total_s
    return {
        "iterations": report["summary"]["attempts"],
        "termination_reason": report["summary"]["stop_reason"],
        "solver_elapsed_seconds": total_s,
        "preprocessing_seconds": prep_s,
        "search_elapsed_seconds": search_s,
        "z_inverted": False,
        "initial_color_count": report["initial_metrics"]["used_layer_count"],
        "clique_lower_bound": None,
        "proven_minimum_layers": None,
        "start_temperature": None,
        "optimized_value": report["best_metrics"]["l2_scaled_qp"],
    }


def build_case_plan(
    selected_inputs: list[str],
    selected_conditions: list[str],
    seeds: list[int],
) -> list[dict]:
    cases = []
    for input_name in selected_inputs:
        for cond_name in selected_conditions:
            spec = ALL_CONDITIONS[cond_name]
            if spec.only_inputs is not None and input_name not in spec.only_inputs:
                continue
            if spec.deterministic:
                cases.append({"input": input_name, "condition": cond_name, "seed": None})
            else:
                cond_seeds = spec.seeds_override if spec.seeds_override is not None else tuple(seeds)
                for s in cond_seeds:
                    cases.append({"input": input_name, "condition": cond_name, "seed": int(s)})
    return cases


def _try_load_verified_case(case_dir: Path, expected_sha: str, expected_commit: str) -> dict | None:
    case_file = case_dir / "case.json"
    if not case_file.is_file():
        return None
    try:
        rec = read_json(case_file)
    except (OSError, ValueError):
        return None
    if (
        rec.get("status") == "verified"
        and rec.get("input_sha256") == expected_sha
        and rec.get("git_commit") == expected_commit
        and (case_dir / "layout.json").is_file()
        and (case_dir / "report.json").is_file()
    ):
        return rec
    return None


def run_single_case(
    case: dict,
    spec: ConditionSpec,
    source: Path,
    geometry,
    indep_overlaps: tuple[tuple[int, int], ...],
    proj_ctx: dict,
    output_root: Path,
    max_iterations: int,
    default_case_budget: float,
    library: Path,
    git_commit: str,
    projection_mode: str,
    deadline: float,
    *,
    smoke: bool = False,
    resume: bool = False,
) -> dict:
    input_name = case["input"]
    cond_name = case["condition"]
    seed = case["seed"]
    tag = "deterministic" if seed is None else f"seed-{seed}"
    case_dir = output_root / "cases" / input_name / cond_name / tag

    if resume:
        cached = _try_load_verified_case(case_dir, geometry.hashes["input_sha256"], git_commit)
        if cached is not None:
            print(
                f"[{input_name}/{cond_name}/{tag}] resumed-verified K={cached.get('K')} B={cached.get('B')} P(z)={cached.get('P_z')}",
                flush=True,
            )
            return cached
        if case_dir.exists():
            shutil.rmtree(case_dir)

    case_dir.mkdir(parents=True, exist_ok=False)

    if smoke and spec.solver == "solve_layers_tree.py":
        wall_budget = 6.0
        internal_budget = 3.0
    else:
        wall_budget = spec.case_budget_override if spec.case_budget_override is not None else default_case_budget
        if spec.internal_budget_override is not None:
            internal_budget = spec.internal_budget_override
        else:
            internal_budget = max(1.0, wall_budget - max(min(3.0, wall_budget * 0.25), wall_budget * 0.08))

    cmd = build_solver_command(spec, source, case_dir, seed, max_iterations, internal_budget, library)

    record = {
        "input": input_name,
        "dataset_group": DATASETS[input_name][0],
        "condition": cond_name,
        "solver": spec.solver,
        "method": spec.method,
        "objective": spec.objective,
        "alpha": spec.alpha,
        "gamma": spec.gamma,
        "z_align": spec.z_align,
        "proj_mode": spec.proj_mode,
        "proj_weight": spec.proj_weight,
        "moves": list(spec.moves),
        "warm_start_extra_layers": spec.warm_start_extra_layers,
        "warm_start_budget_mode": spec.warm_start_budget_mode,
        "seed": seed,
        "seed_tag": tag,
        "case_directory": root_relative(case_dir),
        "input_sha256": geometry.hashes["input_sha256"],
        "problem_signature": geometry.hashes["problem_signature"],
        "git_commit": git_commit,
        "wall_budget_seconds": wall_budget,
        "solver_internal_budget_seconds": internal_budget,
        "max_iterations": 0 if spec.deterministic else max_iterations,
        "command": cmd,
    }

    started = monotonic()
    remaining_total = max(0.5, deadline - started)
    subprocess_timeout = min(wall_budget, remaining_total)

    try:
        log_path = case_dir / "run.log"
        env = {**os.environ, **THREAD_LIMITS, "PYTHONIOENCODING": "utf-8"}
        with log_path.open("wb") as log:
            proc = subprocess.run(
                cmd,
                cwd=ROOT,
                env=env,
                stdout=log,
                stderr=subprocess.STDOUT,
                timeout=subprocess_timeout,
                check=False,
            )
        wall_seconds = monotonic() - started
        record["wall_seconds"] = wall_seconds
        record["exit_code"] = proc.returncode
        if proc.returncode != 0:
            raise RuntimeError(f"Solver exited with code {proc.returncode}")
        if file_hash(source) != geometry.hashes["input_sha256"]:
            raise RuntimeError("Input file hash changed during execution")

        layout = read_json(case_dir / "layout.json")
        if sorted(map(tuple, layout["overlaps"])) != list(indep_overlaps):
            raise ValueError("Saved layout overlaps differ from independent STRtree overlaps")
        levels, metrics = read_layout_metrics(layout, geometry, cond_name, continuous=False)
        if metrics["overlap_violation_count"] != 0 or metrics["order_violation_count"] != 0:
            raise ValueError("Independent layout check found overlap or order violations")
        if any(levels[a] == levels[b] for a, b in indep_overlaps):
            raise ValueError("Independent STRtree overlap constraint violated")

        indep = independent_penetration_and_spans(geometry.data, levels)
        metrics["pillar_penetration_count"] = indep["pillar_penetration_count"]
        metrics["strict_interior_penetration_count"] = indep["strict_interior_penetration_count"]
        metrics["boundary_layer_coincidence_count"] = indep["boundary_layer_coincidence_count"]
        metrics["worst_vertex_span"] = indep["worst_vertex_span"]

        proj4 = compute_35_4dir_crossings(proj_ctx, levels)
        report = read_json(case_dir / "report.json")
        if spec.solver == "solve_layers_compact.py":
            meta = verify_compact_case(report, geometry, levels, metrics, proj4, spec, seed, max_iterations)
        else:
            meta = verify_tree_case(report, geometry, levels, metrics, spec, seed, max_iterations, case_dir)

        if meta.get("z_inverted"):
            k_layers = metrics["used_layer_count"]
            inv_levels = tuple(k_layers - 1 - int(lv) for lv in levels)
            inv_eval = evaluate(geometry, inv_levels)
            inv_indep = independent_penetration_and_spans(geometry.data, inv_levels)
            if (
                inv_eval["used_layer_count"] != metrics["used_layer_count"]
                or inv_eval["pillar_length"] != metrics["pillar_length"]
                or inv_eval["overlap_violation_count"] != 0
                or inv_eval["order_violation_count"] != 0
                or not close(inv_eval["l2_scaled_qp"], metrics["l2_scaled_qp"])
                or inv_indep["pillar_penetration_count"] != metrics["pillar_penetration_count"]
                or inv_indep["strict_interior_penetration_count"] != metrics["strict_interior_penetration_count"]
                or inv_indep["boundary_layer_coincidence_count"] != metrics["boundary_layer_coincidence_count"]
            ):
                raise ValueError("Z-inversion invariance check failed")

        if projection_mode == "all":
            angles = ELEVATIONS
        elif projection_mode == "seed0_full":
            angles = ELEVATIONS if (seed is None or seed == 0) else (35,)
        else:
            angles = (35,) if (seed is None or seed == 0) else ()

        projections = compute_all_projections(geometry, proj_ctx, levels, angles) if angles else {}
        if "35" in projections:
            if projections["35"]["projected_crossing_fp"] != proj4["az45_fp"]:
                raise ValueError("35-deg az45 FP mismatch between compute_all_projections and 4dir")
            if projections["35"]["projected_crossing_tp"] != proj4["az45_tp"]:
                raise ValueError("35-deg az45 TP mismatch between compute_all_projections and 4dir")

        record.update(
            status="verified",
            **meta,
            K=metrics["used_layer_count"],
            B=metrics["pillar_length"],
            F_scaled=metrics["l2_scaled_qp"],
            P_z=metrics["pillar_penetration_count"],
            P_z_strict=metrics["strict_interior_penetration_count"],
            P_z_boundary=metrics["boundary_layer_coincidence_count"],
            used_layer_count=metrics["used_layer_count"],
            pillar_length=metrics["pillar_length"],
            l2_scaled_qp=metrics["l2_scaled_qp"],
            pillar_penetration_count=metrics["pillar_penetration_count"],
            strict_interior_penetration_count=metrics["strict_interior_penetration_count"],
            boundary_layer_coincidence_count=metrics["boundary_layer_coincidence_count"],
            top5_constrained_hub_mean_span=metrics["top5_constrained_hub_mean_span"],
            worst_vertex_span=metrics["worst_vertex_span"],
            overlap_violation_count=metrics["overlap_violation_count"],
            order_violation_count=metrics["order_violation_count"],
            metrics=metrics,
            projections=projections,
            proj35_4dir=proj4,
        )
    except subprocess.TimeoutExpired:
        record.update(
            status="timeout",
            wall_seconds=monotonic() - started,
            termination_reason="case_wall_budget",
        )
    except (OSError, KeyError, TypeError, ValueError, RuntimeError) as exc:
        record.update(
            status="failed",
            wall_seconds=monotonic() - started,
            termination_reason="case_error",
            error=str(exc),
        )

    save_json(case_dir / "case.json", record, overwrite=True)
    status_str = record["status"]
    k_val = record.get("K", "-")
    b_val = record.get("B", "-")
    p_val = record.get("P_z", "-")
    fp4 = record.get("proj35_4dir", {}).get("mean_fp")
    fp4_str = f"{fp4:.1f}" if fp4 is not None else "-"
    w_val = record.get("wall_seconds", 0.0)
    print(f"[{input_name}/{cond_name}/{tag}] {status_str} K={k_val} B={b_val} P(z)={p_val} fp4={fp4_str} {w_val:.2f}s", flush=True)
    return record


def _stat_block(vals: list[float | int]) -> dict[str, float]:
    return {
        "median": float(median(vals)),
        "min": float(min(vals)),
        "max": float(max(vals)),
    }


def aggregate_records(records: list[dict]) -> list[dict]:
    groups: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in records:
        groups[(row["input"], row["condition"])].append(row)

    metric_keys = (
        "used_layer_count",
        "pillar_length",
        "l2_scaled_qp",
        "pillar_penetration_count",
        "strict_interior_penetration_count",
        "boundary_layer_coincidence_count",
        "top5_constrained_hub_mean_span",
        "worst_vertex_span",
        "overlap_violation_count",
        "order_violation_count",
        "wall_seconds",
        "solver_elapsed_seconds",
        "preprocessing_seconds",
        "search_elapsed_seconds",
        "iterations",
    )
    proj_fields = (
        "overdraw_pixel_count",
        "overdraw_sample_count",
        "covered_pixel_count",
        "max_face_depth",
        "projected_pillar_length_px",
        "projected_crossing_pairs",
        "projected_crossing_tp",
        "projected_crossing_fp",
        "projected_crossing_fn",
        "projected_crossing_tn",
    )
    proj4_fields = (
        "mean_fp",
        "max_fp",
        "min_fp",
        "std_fp",
        "mean_tp",
        "az45_fp",
        "az135_fp",
        "az225_fp",
        "az315_fp",
        "az45_tp",
        "az135_tp",
        "az225_tp",
        "az315_tp",
    )

    rows = []
    for (input_name, cond_name), group in groups.items():
        verified = [r for r in group if r["status"] == "verified"]
        summary_metrics = {}
        for key in metric_keys:
            vals = [r[key] for r in verified if r.get(key) is not None]
            if vals:
                summary_metrics[key] = _stat_block(vals)

        proj_summary = {}
        for deg in ELEVATIONS:
            sdeg = str(deg)
            deg_rows = [r["projections"][sdeg] for r in verified if sdeg in r.get("projections", {})]
            if deg_rows:
                proj_summary[sdeg] = {}
                for pf in proj_fields:
                    vals = [p[pf] for p in deg_rows if p.get(pf) is not None]
                    if vals:
                        proj_summary[sdeg][pf] = _stat_block(vals)

        proj4_summary = {}
        p4_rows = [r["proj35_4dir"] for r in verified if r.get("proj35_4dir")]
        if p4_rows:
            for pf in proj4_fields:
                vals = [p[pf] for p in p4_rows if p.get(pf) is not None]
                if vals:
                    proj4_summary[pf] = _stat_block(vals)

        rows.append({
            "input": input_name,
            "dataset_group": DATASETS[input_name][0],
            "condition": cond_name,
            "total_cases": len(group),
            "verified_cases": len(verified),
            "metrics": summary_metrics,
            "projections": proj_summary,
            "proj35_4dir": proj4_summary,
        })
    return rows


def write_summary_csv(path: Path, records: list[dict]) -> None:
    fieldnames = [
        "input",
        "dataset_group",
        "condition",
        "seed",
        "status",
        "K",
        "B",
        "F_scaled",
        "P_z",
        "P_z_strict",
        "P_z_boundary",
        "top5_constrained_hub_mean_span",
        "worst_vertex_span",
        "overlap_violation_count",
        "order_violation_count",
        "preprocessing_seconds",
        "search_elapsed_seconds",
        "solver_elapsed_seconds",
        "wall_seconds",
        "iterations",
        "termination_reason",
        "z_inverted",
        "proj35_4dir_mean_fp",
        "proj35_4dir_max_fp",
        "proj35_4dir_min_fp",
        "proj35_4dir_std_fp",
        "proj35_4dir_worst_azimuth",
        "proj35_az45_fp",
        "proj35_az135_fp",
        "proj35_az225_fp",
        "proj35_az315_fp",
        "proj35_az45_tp",
        "proj35_az135_tp",
        "proj35_az225_tp",
        "proj35_az315_tp",
        "input_sha256",
        "git_commit",
    ]
    for deg in ELEVATIONS:
        fieldnames.extend([
            f"proj_{deg}_overdraw_pixel_count",
            f"proj_{deg}_overdraw_sample_count",
            f"proj_{deg}_covered_pixel_count",
            f"proj_{deg}_projected_crossing_pairs",
            f"proj_{deg}_projected_crossing_tp",
            f"proj_{deg}_projected_crossing_fp",
            f"proj_{deg}_projected_pillar_length_px",
        ])
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for r in records:
            p4 = r.get("proj35_4dir", {})
            flat = {
                "input": r["input"],
                "dataset_group": r["dataset_group"],
                "condition": r["condition"],
                "seed": "deterministic" if r["seed"] is None else r["seed"],
                "status": r["status"],
                "K": r.get("K", ""),
                "B": r.get("B", ""),
                "F_scaled": r.get("F_scaled", ""),
                "P_z": r.get("P_z", ""),
                "P_z_strict": r.get("P_z_strict", ""),
                "P_z_boundary": r.get("P_z_boundary", ""),
                "top5_constrained_hub_mean_span": r.get("top5_constrained_hub_mean_span", ""),
                "worst_vertex_span": r.get("worst_vertex_span", ""),
                "overlap_violation_count": r.get("overlap_violation_count", ""),
                "order_violation_count": r.get("order_violation_count", ""),
                "preprocessing_seconds": r.get("preprocessing_seconds", ""),
                "search_elapsed_seconds": r.get("search_elapsed_seconds", ""),
                "solver_elapsed_seconds": r.get("solver_elapsed_seconds", ""),
                "wall_seconds": r.get("wall_seconds", ""),
                "iterations": r.get("iterations", ""),
                "termination_reason": r.get("termination_reason", ""),
                "z_inverted": r.get("z_inverted", ""),
                "proj35_4dir_mean_fp": p4.get("mean_fp", ""),
                "proj35_4dir_max_fp": p4.get("max_fp", ""),
                "proj35_4dir_min_fp": p4.get("min_fp", ""),
                "proj35_4dir_std_fp": p4.get("std_fp", ""),
                "proj35_4dir_worst_azimuth": p4.get("worst_azimuth", ""),
                "proj35_az45_fp": p4.get("az45_fp", ""),
                "proj35_az135_fp": p4.get("az135_fp", ""),
                "proj35_az225_fp": p4.get("az225_fp", ""),
                "proj35_az315_fp": p4.get("az315_fp", ""),
                "proj35_az45_tp": p4.get("az45_tp", ""),
                "proj35_az135_tp": p4.get("az135_tp", ""),
                "proj35_az225_tp": p4.get("az225_tp", ""),
                "proj35_az315_tp": p4.get("az315_tp", ""),
                "input_sha256": r.get("input_sha256", ""),
                "git_commit": r.get("git_commit", ""),
            }
            projs = r.get("projections", {})
            for deg in ELEVATIONS:
                p = projs.get(str(deg), {})
                flat[f"proj_{deg}_overdraw_pixel_count"] = p.get("overdraw_pixel_count", "")
                flat[f"proj_{deg}_overdraw_sample_count"] = p.get("overdraw_sample_count", "")
                flat[f"proj_{deg}_covered_pixel_count"] = p.get("covered_pixel_count", "")
                flat[f"proj_{deg}_projected_crossing_pairs"] = p.get("projected_crossing_pairs", "")
                flat[f"proj_{deg}_projected_crossing_tp"] = p.get("projected_crossing_tp", "")
                flat[f"proj_{deg}_projected_crossing_fp"] = p.get("projected_crossing_fp", "")
                flat[f"proj_{deg}_projected_pillar_length_px"] = p.get("projected_pillar_length_px", "")
            writer.writerow(flat)


def collect_provenance(library: Path) -> dict:
    files = [
        Path(__file__).resolve(),
        Path(__file__).resolve().with_name("report_builder.py"),
        ROOT / "solve_layers_compact.py",
        ROOT / "solve_layers_tree.py",
        ROOT / "solve_layers.py",
        ROOT / "solve_layers_dsatur_l1.py",
        ROOT / "native" / "compact_search.cpp",
        ROOT / "native" / "compact_search.py",
        ROOT / "experiments" / "visnotes_metrics.py",
        ROOT / "experiments" / "tree_optimization_comparison_01" / "review_results.py",
        library.resolve(),
    ]
    hashes = {root_relative(p): file_hash(p) for p in files}
    return {
        "git_commit": compute_git_commit(),
        "source_sha256": hashes,
        "environment": {
            "python": sys.executable,
            "python_version": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "shapely": shapely.__version__,
            "geos": shapely.geos_version_string,
            "thread_limits": THREAD_LIMITS,
        },
        "command": [sys.executable, "-B", *sys.argv],
    }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=None, help="Output directory")
    parser.add_argument("--smoke", action="store_true", help="Run a quick end-to-end smoke check")
    parser.add_argument("--plan-only", action="store_true", help="Print case matrix and exit")
    parser.add_argument("--resume", action="store_true", help="Resume an existing output directory, skipping verified cases")
    parser.add_argument("--inputs", nargs="+", choices=tuple(DATASETS), default=None)
    parser.add_argument("--conditions", nargs="+", choices=tuple(ALL_CONDITIONS), default=None)
    parser.add_argument("--seeds", nargs="+", type=int, default=None)
    parser.add_argument("--max-iterations", type=int, default=20_000)
    parser.add_argument("--case-budget", type=float, default=90.0)
    parser.add_argument("--total-budget", type=float, default=3600.0)
    parser.add_argument("--native-library", type=Path, default=DEFAULT_LIBRARY)
    parser.add_argument(
        "--projection-mode",
        choices=("all", "seed0_full", "seed0_35"),
        default="all",
        help="Compute 35/75/90 projections on all cases, or 35/75/90 on det+seed0 and 35 on others",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    library = args.native_library.resolve(strict=True)

    if args.smoke:
        selected_inputs = args.inputs or ["organ_urologic", "dblp_tvcg", "dblp_tvcg_c2_repaired"]
        selected_conditions = args.conditions or list(ALL_CONDITIONS)
        seeds = args.seeds if args.seeds is not None else [0]
        max_iters = args.max_iterations if args.max_iterations != 20_000 else 200
        output_root = (args.output or (DEFAULT_OUTPUT.parent / f"{EXPERIMENT_ID}_smoke")).resolve()
        projection_mode = "all"
    else:
        selected_inputs = args.inputs or list(DATASETS)
        selected_conditions = args.conditions or list(ALL_CONDITIONS)
        seeds = args.seeds if args.seeds is not None else [0, 1, 2, 3, 4]
        max_iters = args.max_iterations
        output_root = (args.output or DEFAULT_OUTPUT).resolve()
        projection_mode = args.projection_mode

    cases = build_case_plan(selected_inputs, selected_conditions, seeds)
    if args.plan_only:
        print(json.dumps({"case_count": len(cases), "cases": cases}, indent=2, ensure_ascii=False))
        return 0

    output_root.mkdir(parents=True, exist_ok=args.resume)
    started = monotonic()
    deadline = started + args.total_budget
    provenance = collect_provenance(library)
    git_commit = provenance["git_commit"]

    geometries = {}
    indep_overlaps_map = {}
    proj_contexts = {}
    input_meta = {}
    for name in selected_inputs:
        group_name, path = DATASETS[name]
        geom = make_geometry(path, REG)
        indep_ov = independent_strtree_overlaps(geom.data)
        if indep_ov != geom.overlaps:
            raise ValueError(f"{name}: make_geometry overlaps differ from independent STRtree overlaps")
        geometries[name] = geom
        indep_overlaps_map[name] = indep_ov
        proj_contexts[name] = prepare_projection_context(geom)
        input_meta[name] = {
            "group": group_name,
            "path": root_relative(path),
            **geom.hashes,
            "vertex_count": len(geom.data["nodes"]),
            "hyperedge_count": geom.size,
            "overlap_count": len(indep_ov),
        }

    manifest = {
        "experiment_id": EXPERIMENT_ID,
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "smoke": args.smoke,
        "regularization": REG,
        "max_iterations": max_iters,
        "default_case_budget_seconds": args.case_budget,
        "total_budget_seconds": args.total_budget,
        "projection_mode": projection_mode,
        "projection_azimuth_degrees": AZIMUTH,
        "projection_azimuths_4dir_degrees": list(AZIMUTHS_4DIR),
        "projection_elevations_degrees": list(ELEVATIONS),
        "inputs": input_meta,
        "conditions": {name: asdict(ALL_CONDITIONS[name]) for name in selected_conditions},
        "cases": cases,
        "provenance": provenance,
    }
    save_json(output_root / "manifest.json", manifest, overwrite=args.resume)

    records = []
    interrupted = False
    try:
        for case in cases:
            if monotonic() >= deadline:
                break
            spec = ALL_CONDITIONS[case["condition"]]
            name = case["input"]
            records.append(
                run_single_case(
                    case,
                    spec,
                    DATASETS[name][1],
                    geometries[name],
                    indep_overlaps_map[name],
                    proj_contexts[name],
                    output_root,
                    max_iters,
                    args.case_budget,
                    library,
                    git_commit,
                    projection_mode,
                    deadline,
                    smoke=args.smoke,
                    resume=args.resume,
                )
            )
    except KeyboardInterrupt:
        interrupted = True

    if len(records) < len(cases):
        reason = "interrupted" if interrupted else "total_budget"
        for pending in cases[len(records):]:
            records.append({
                **pending,
                "dataset_group": DATASETS[pending["input"]][0],
                "status": "pending",
                "termination_reason": reason,
                "input_sha256": geometries[pending["input"]].hashes["input_sha256"],
                "git_commit": git_commit,
            })

    def _resolve_source_path(rel: str) -> Path:
        p = Path(rel)
        return p if p.is_absolute() else (ROOT / p)

    sources_unchanged = all(
        file_hash(_resolve_source_path(rel)) == digest
        for rel, digest in provenance["source_sha256"].items()
    ) and all(
        file_hash(DATASETS[name][1]) == input_meta[name]["input_sha256"]
        for name in selected_inputs
    )

    counts = dict(Counter(r["status"] for r in records))
    complete = (
        not interrupted
        and sources_unchanged
        and counts.get("verified", 0) == len(cases)
    )
    summary = {
        "experiment_id": EXPERIMENT_ID,
        "smoke": args.smoke,
        "complete": complete,
        "sources_unchanged": sources_unchanged,
        "interrupted": interrupted,
        "git_commit": git_commit,
        "elapsed_seconds": monotonic() - started,
        "case_counts": counts,
        "total_cases": len(cases),
        "inputs": input_meta,
        "aggregated": aggregate_records(records),
        "cases": records,
    }
    save_json(output_root / "summary.json", summary, overwrite=True)
    write_summary_csv(output_root / "summary.csv", records)
    (output_root / "report.md").write_text(build_report(summary, manifest), encoding="utf-8", newline="\n")
    print(
        f"Completed {counts.get('verified', 0)}/{len(cases)} verified in {summary['elapsed_seconds']:.2f}s "
        f"(complete={complete})",
        flush=True,
    )
    return 0 if complete else 1


if __name__ == "__main__":
    raise SystemExit(main())
