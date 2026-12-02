#!/usr/bin/env python3
"""Sequential single-threaded quantitative benchmark for VisNotes revision."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from hashlib import sha256
from itertools import groupby
import json
import math
import os
from pathlib import Path
import platform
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
from experiments.visnotes_metrics import (
    check_report_metrics,
    projection_metrics,
    read_layout_metrics,
)

EXPERIMENT_ID = "visnotes_revision_bench_01"
REG = 1e-5
AREA_TOLERANCE = 1e-9
PROJ_AREA_EPS = 1e-12
ELEVATIONS = (35, 75, 90)
AZIMUTH = 45.0
DEFAULT_LIBRARY = ROOT / "native" / "build" / "compact_search.dll"
DEFAULT_OUTPUT = ROOT / "results" / "experiments" / EXPERIMENT_ID
EXPECTED_VENV_PYTHON = Path("C:/Users/shink/evico/layered-hyper-graph-visualization/.venv/Scripts/python.exe")

DATASETS: dict[str, tuple[str, Path]] = {
    "dblp_tvcg": ("public", ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tvcg.json"),
    "dblp_tpami": ("public", ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami.json"),
    "marseille_fixed": ("public", ROOT / "experiments" / "visnotes_revision_01" / "data" / "marseille_fixed.json"),
    "cleaned_masuta": ("pathology", ROOT / "experiments" / "visnotes_revision_01" / "data" / "cleaned_masuta.json"),
    "organ_hematolymphoid": ("organ", ROOT / "experiments" / "visnotes_revision_01" / "data" / "organ_hematolymphoid.json"),
    "organ_urologic": ("organ", ROOT / "experiments" / "visnotes_revision_01" / "data" / "organ_urologic.json"),
    "organ_gynecologic": ("organ", ROOT / "experiments" / "visnotes_revision_01" / "data" / "organ_gynecologic.json"),
    "original": ("legacy", ROOT / "original.json"),
}


@dataclass(frozen=True)
class ConditionSpec:
    name: str
    solver: str
    method: str
    objective: str
    alpha: float = 0.25
    gamma: float = 0.0
    z_align: bool = False
    deterministic: bool = False
    only_inputs: tuple[str, ...] | None = None
    seeds_override: tuple[int, ...] | None = None
    case_budget_override: float | None = None
    internal_budget_override: float | None = None


CORE_CONDITIONS: tuple[ConditionSpec, ...] = (
    ConditionSpec("greedy-input", "solve_layers_compact.py", "greedy-input", "hybrid", deterministic=True),
    ConditionSpec("greedy-size", "solve_layers_compact.py", "greedy-size", "hybrid", deterministic=True),
    ConditionSpec("greedy-degree", "solve_layers_compact.py", "greedy-degree", "hybrid", deterministic=True),
    ConditionSpec("dsatur", "solve_layers_compact.py", "dsatur", "hybrid", deterministic=True),
    ConditionSpec("proposed_gamma0", "solve_layers_compact.py", "anneal", "hybrid", alpha=0.25, gamma=0.0, z_align=True),
    ConditionSpec("proposed_gamma025", "solve_layers_compact.py", "anneal", "hybrid", alpha=0.25, gamma=0.25, z_align=True),
    ConditionSpec("proposed_gamma10", "solve_layers_compact.py", "anneal", "hybrid", alpha=0.25, gamma=1.0, z_align=True),
)

EXTRA_CONDITIONS: tuple[ConditionSpec, ...] = (
    ConditionSpec(
        "proposed_alpha1_gamma025",
        "solve_layers_compact.py",
        "anneal",
        "hybrid",
        alpha=1.0,
        gamma=0.25,
        z_align=True,
        only_inputs=("dblp_tvcg",),
    ),
    ConditionSpec(
        "tree_sa",
        "solve_layers_tree.py",
        "anneal",
        "squared",
        alpha=1.0,
        gamma=0.0,
        z_align=False,
        only_inputs=("dblp_tvcg",),
        seeds_override=(0, 1, 2),
        case_budget_override=34.0,
        internal_budget_override=30.0,
    ),
)

ALL_CONDITIONS: dict[str, ConditionSpec] = {
    spec.name: spec for spec in (*CORE_CONDITIONS, *EXTRA_CONDITIONS)
}


def root_relative(path: Path) -> str:
    resolved = path.resolve()
    return resolved.relative_to(ROOT.resolve()).as_posix() if resolved.is_relative_to(ROOT.resolve()) else str(resolved)


def save_json(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(payload, handle, indent=2, ensure_ascii=False, allow_nan=False)
        handle.write("\n")


def compute_git_commit() -> str:
    return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()


def independent_penetration_and_spans(data: dict, levels: tuple[int, ...] | list[int]) -> dict:
    """Independently compute P(z) and vertex spans via Shapely STRtree."""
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
    penetration = 0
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
                if eid not in inc_set and lo <= int(levels[eid]) <= hi:
                    penetration += 1

    return {
        "pillar_penetration_count": penetration,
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


def projected_crossing_counts(proj_ctx: dict, levels: tuple[int, ...] | list[int], elevation: int) -> dict:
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
    yaw = math.radians(AZIMUTH)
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


def compute_all_projections(geometry, proj_ctx: dict, levels: tuple[int, ...] | list[int], elevations: tuple[int, ...]) -> dict:
    result = {}
    for deg in elevations:
        raster = projection_metrics(geometry, levels, azimuth=AZIMUTH, elevation=float(deg))
        crossings = projected_crossing_counts(proj_ctx, levels, deg)
        # At 90 deg top-down view, vertical pillars project to length 0.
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
            "--seed",
            str(0 if seed is None else seed),
            "--reg",
            str(REG),
            "--max-iterations",
            str(iters),
            "--time-budget",
            f"{internal_budget:.3f}",
        ]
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


def verify_compact_case(report: dict, geometry, levels: tuple[int, ...], metrics: dict, spec: ConditionSpec,
                        seed: int | None, max_iterations: int, internal_budget: float) -> dict:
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
    for key, val in (
        ("method", spec.method),
        ("objective", spec.objective),
        ("alpha", spec.alpha),
        ("gamma", spec.gamma),
        ("reg", REG),
        ("seed", expected_seed),
        ("max_iterations", expected_iters),
        ("z_align", spec.z_align),
    ):
        if settings.get(key) != val:
            raise ValueError(f"Setting mismatch for {key}: {settings.get(key)!r} != {val!r}")

    check_report_metrics(report["metrics"], metrics, spec.name, check_spans=True)
    if report["metrics"]["pillar_penetration_count"] != metrics["pillar_penetration_count"]:
        raise ValueError(
            f"P(z) mismatch: report={report['metrics']['pillar_penetration_count']} vs independent={metrics['pillar_penetration_count']}"
        )
    stages = report["stages"]
    if not stages or stages[-1]["layers"] != list(levels):
        raise ValueError("Final stage layers do not match layout.json")

    return {
        "iterations": report["iterations"],
        "termination_reason": report["termination_reason"],
        "solver_elapsed_seconds": report["elapsed_seconds"],
        "preprocessing_seconds": report["preprocessing_seconds"],
        "z_inverted": report.get("z_inverted", False),
        "initial_color_count": report.get("initial_color_count"),
        "clique_lower_bound": report.get("clique_lower_bound"),
        "proven_minimum_layers": report.get("proven_minimum_layers"),
        "start_temperature": stages[-1].get("start_temperature"),
        "optimized_value": report["optimized_value"],
    }


def verify_tree_case(report: dict, geometry, levels: tuple[int, ...], metrics: dict, spec: ConditionSpec,
                     seed: int | None, max_iterations: int, case_dir: Path) -> dict:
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
    return {
        "iterations": report["summary"]["attempts"],
        "termination_reason": report["summary"]["stop_reason"],
        "solver_elapsed_seconds": report["summary"]["total_seconds"],
        "preprocessing_seconds": report["provenance"].get("preprocessing_seconds"),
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


def run_single_case(
    case: dict,
    spec: ConditionSpec,
    source: Path,
    geometry,
    proj_ctx: dict,
    output_root: Path,
    max_iterations: int,
    default_case_budget: float,
    library: Path,
    git_commit: str,
    projection_mode: str,
    deadline: float,
) -> dict:
    input_name = case["input"]
    cond_name = case["condition"]
    seed = case["seed"]
    tag = "deterministic" if seed is None else f"seed-{seed}"
    case_dir = output_root / "cases" / input_name / cond_name / tag
    case_dir.mkdir(parents=True, exist_ok=False)

    wall_budget = spec.case_budget_override if spec.case_budget_override is not None else default_case_budget
    if spec.internal_budget_override is not None:
        internal_budget = spec.internal_budget_override
    else:
        internal_budget = max(1.0, wall_budget - max(min(2.0, wall_budget * 0.25), wall_budget * 0.08))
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
        levels, metrics = read_layout_metrics(layout, geometry, cond_name, continuous=False)
        indep = independent_penetration_and_spans(geometry.data, levels)
        metrics["pillar_penetration_count"] = indep["pillar_penetration_count"]
        metrics["worst_vertex_span"] = indep["worst_vertex_span"]

        report = read_json(case_dir / "report.json")
        if spec.solver == "solve_layers_compact.py":
            meta = verify_compact_case(report, geometry, levels, metrics, spec, seed, max_iterations, internal_budget)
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
                or not close(inv_eval["l2_scaled_qp"], metrics["l2_scaled_qp"])
                or inv_indep["pillar_penetration_count"] != metrics["pillar_penetration_count"]
            ):
                raise ValueError("Z-inversion invariance check failed")

        if projection_mode == "all":
            angles = ELEVATIONS
        elif projection_mode == "seed0_full":
            angles = ELEVATIONS if (seed is None or seed == 0) else (35,)
        else:
            angles = (35,) if (seed is None or seed == 0) else ()

        projections = compute_all_projections(geometry, proj_ctx, levels, angles) if angles else {}
        record.update(
            status="verified",
            **meta,
            K=metrics["used_layer_count"],
            B=metrics["pillar_length"],
            F_scaled=metrics["l2_scaled_qp"],
            P_z=metrics["pillar_penetration_count"],
            used_layer_count=metrics["used_layer_count"],
            pillar_length=metrics["pillar_length"],
            l2_scaled_qp=metrics["l2_scaled_qp"],
            pillar_penetration_count=metrics["pillar_penetration_count"],
            top5_constrained_hub_mean_span=metrics["top5_constrained_hub_mean_span"],
            worst_vertex_span=metrics["worst_vertex_span"],
            overlap_violation_count=metrics["overlap_violation_count"],
            metrics=metrics,
            projections=projections,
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

    save_json(case_dir / "case.json", record)
    status_str = record["status"]
    k_val = record.get("K", "-")
    b_val = record.get("B", "-")
    p_val = record.get("P_z", "-")
    w_val = record.get("wall_seconds", 0.0)
    print(f"[{input_name}/{cond_name}/{tag}] {status_str} K={k_val} B={b_val} P(z)={p_val} {w_val:.2f}s", flush=True)
    return record


def aggregate_records(records: list[dict]) -> list[dict]:
    groups: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in records:
        groups[(row["input"], row["condition"])].append(row)

    metric_keys = (
        "used_layer_count",
        "pillar_length",
        "l2_scaled_qp",
        "pillar_penetration_count",
        "top5_constrained_hub_mean_span",
        "worst_vertex_span",
        "overlap_violation_count",
        "wall_seconds",
        "solver_elapsed_seconds",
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
    )

    rows = []
    for (input_name, cond_name), group in groups.items():
        verified = [r for r in group if r["status"] == "verified"]
        summary_metrics = {}
        for key in metric_keys:
            vals = [r[key] for r in verified if r.get(key) is not None]
            if vals:
                summary_metrics[key] = {
                    "median": median(vals),
                    "min": min(vals),
                    "max": max(vals),
                }
        proj_summary = {}
        for deg in ELEVATIONS:
            sdeg = str(deg)
            deg_rows = [r["projections"][sdeg] for r in verified if sdeg in r.get("projections", {})]
            if deg_rows:
                proj_summary[sdeg] = {}
                for pf in proj_fields:
                    vals = [p[pf] for p in deg_rows if p.get(pf) is not None]
                    if vals:
                        proj_summary[sdeg][pf] = {
                            "median": median(vals),
                            "min": min(vals),
                            "max": max(vals),
                        }
        rows.append({
            "input": input_name,
            "dataset_group": DATASETS[input_name][0],
            "condition": cond_name,
            "total_cases": len(group),
            "verified_cases": len(verified),
            "metrics": summary_metrics,
            "projections": proj_summary,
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
        "top5_constrained_hub_mean_span",
        "worst_vertex_span",
        "overlap_violation_count",
        "wall_seconds",
        "solver_elapsed_seconds",
        "iterations",
        "termination_reason",
        "z_inverted",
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
                "top5_constrained_hub_mean_span": r.get("top5_constrained_hub_mean_span", ""),
                "worst_vertex_span": r.get("worst_vertex_span", ""),
                "overlap_violation_count": r.get("overlap_violation_count", ""),
                "wall_seconds": r.get("wall_seconds", ""),
                "solver_elapsed_seconds": r.get("solver_elapsed_seconds", ""),
                "iterations": r.get("iterations", ""),
                "termination_reason": r.get("termination_reason", ""),
                "z_inverted": r.get("z_inverted", ""),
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
    parser.add_argument("--output", type=Path, default=None, help="New output directory")
    parser.add_argument("--smoke", action="store_true", help="Run a quick small smoke check")
    parser.add_argument("--plan-only", action="store_true", help="Print case matrix and exit")
    parser.add_argument("--inputs", nargs="+", choices=tuple(DATASETS), default=None)
    parser.add_argument("--conditions", nargs="+", choices=tuple(ALL_CONDITIONS), default=None)
    parser.add_argument("--seeds", nargs="+", type=int, default=None)
    parser.add_argument("--max-iterations", type=int, default=20_000)
    parser.add_argument("--case-budget", type=float, default=45.0)
    parser.add_argument("--total-budget", type=float, default=900.0)
    parser.add_argument("--native-library", type=Path, default=DEFAULT_LIBRARY)
    parser.add_argument("--include-extras", action="store_true", help="Include alpha=1.0 and tree_sa comparisons")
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
        selected_inputs = args.inputs or ["organ_urologic", "dblp_tvcg"]
        selected_conditions = args.conditions or [
            "greedy-input",
            "dsatur",
            "proposed_gamma0",
            "proposed_gamma025",
            "proposed_gamma10",
            *(["proposed_alpha1_gamma025", "tree_sa"] if args.include_extras else []),
        ]
        seeds = args.seeds if args.seeds is not None else [0]
        max_iters = args.max_iterations if args.max_iterations != 20_000 else 1000
        output_root = (args.output or (DEFAULT_OUTPUT.parent / f"{EXPERIMENT_ID}_smoke")).resolve()
        projection_mode = "all"
    else:
        selected_inputs = args.inputs or list(DATASETS)
        if args.conditions is not None:
            selected_conditions = args.conditions
        else:
            selected_conditions = [c.name for c in CORE_CONDITIONS]
            if args.include_extras:
                selected_conditions.extend(c.name for c in EXTRA_CONDITIONS)
        seeds = args.seeds if args.seeds is not None else [0, 1, 2, 3, 4]
        max_iters = args.max_iterations
        output_root = (args.output or DEFAULT_OUTPUT).resolve()
        projection_mode = args.projection_mode

    cases = build_case_plan(selected_inputs, selected_conditions, seeds)
    if args.plan_only:
        print(json.dumps({"case_count": len(cases), "cases": cases}, indent=2, ensure_ascii=False))
        return 0

    output_root.mkdir(parents=True, exist_ok=False)
    started = monotonic()
    deadline = started + args.total_budget
    provenance = collect_provenance(library)
    git_commit = provenance["git_commit"]

    geometries = {}
    proj_contexts = {}
    input_meta = {}
    for name in selected_inputs:
        group_name, path = DATASETS[name]
        geom = make_geometry(path, REG)
        geometries[name] = geom
        proj_contexts[name] = prepare_projection_context(geom)
        input_meta[name] = {
            "group": group_name,
            "path": root_relative(path),
            **geom.hashes,
            "vertex_count": len(geom.data["nodes"]),
            "hyperedge_count": geom.size,
            "overlap_count": len(geom.overlaps),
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
        "projection_elevations_degrees": list(ELEVATIONS),
        "inputs": input_meta,
        "conditions": {name: asdict(ALL_CONDITIONS[name]) for name in selected_conditions},
        "cases": cases,
        "provenance": provenance,
    }
    save_json(output_root / "manifest.json", manifest)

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
                    proj_contexts[name],
                    output_root,
                    max_iters,
                    args.case_budget,
                    library,
                    git_commit,
                    projection_mode,
                    deadline,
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

    sources_unchanged = all(
        file_hash(ROOT / rel) == digest for rel, digest in provenance["source_sha256"].items()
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
    save_json(output_root / "summary.json", summary)
    write_summary_csv(output_root / "summary.csv", records)
    print(
        f"Completed {counts.get('verified', 0)}/{len(cases)} verified in {summary['elapsed_seconds']:.2f}s "
        f"(complete={complete})",
        flush=True,
    )
    return 0 if complete else 1


if __name__ == "__main__":
    raise SystemExit(main())
