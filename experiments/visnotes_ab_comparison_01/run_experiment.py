#!/usr/bin/env python3
"""Resumable A/B comparison benchmark runner for `visnotes_ab_comparison_01`.

Evaluates 8 datasets across Tiers R1-R4:
  - R1: `dblp_tpami`, `dblp_tor_2020`
  - R2: `dblp_tvcg`, `organ_urologic_from_csv`, `organ_gynecologic_from_csv`
  - R3: `marseille_fixed`, `dblp_tpami_2020`
  - R4: `masuta_from_csv`

Across 5 core methods (+ optional `B1_mode_a_mid`), with unified Z-SA budget
(`max_iterations=20000`, search-only safety limit `search_time_budget=60.0`,
`budget_mode="search"`), strict zero-iteration prohibition assertions, zero
reuse of stale `reference_re_eval` caches, and independent Shapely STRtree
verification (`same_layer_overlap_violations == 0`, `invalid_faces == 0`):
  - `A0_greedy`: Input XY -> `greedy-input` (lightweight baseline)
  - `A1_fixed_l0`: Input XY + `L0_c2_fixed` (strict C2 repair) -> C1 `proj35_4dir_w10`
  - `B1_l05_l1`: `L0.5` rigid packing + `L1` monotonic C2+ -> C1 `proj35_4dir_w10`
  - `B0_sfdp_4dir`: bipartite `sfdp` 2D re-layout + `safe_starrize` -> C1 `proj35_4dir_w10`
  - `B2_coopt_mode_b`: `CoOpt_v2_ModeB` (`disable_large_graph_clamp=True`, unified Z iters)
  - `B1_mode_a_mid` (optional): `L0.5` rigid packing -> `CoOpt_v2` `mode_a_mu_mid`

Outputs JSON, CSV, and Markdown summaries plus per-case provenance & SHA-256
hashes under `results/experiments/visnotes_ab_comparison_01/`.
Never overwrites original data, existing viewer JSONs, or past experiment results.
"""

from __future__ import annotations

import argparse
import copy
import csv
from dataclasses import asdict
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import time

THREAD_LIMITS = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "BLIS_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
}
os.environ.update(THREAD_LIMITS)

import numpy as np
import shapely
from shapely.geometry import Polygon
from shapely.strtree import STRtree

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.free_xy_coopt_01.coopt_v2 import (
    CooptV2Config,
    get_preset,
    resolve_native_library as resolve_compact_dll,
    run_coopt_v2,
)
from experiments.free_xy_coopt_01.metrics_and_bounds import (
    compute_area_tolerance,
    compute_coord_tolerance,
    compute_xy_span_raw,
    detect_pinched_or_degenerate_ring,
    evaluate_layout_unified,
    sha256_file,
    simple_ring_non_crossing,
)
from experiments.visnotes_ab_comparison_01.prepare_masuta_fresh import (
    DEFAULT_OUTPUT_DIR as FRESH_DATA_DIR,
    compute_fresh_2d_layout,
)
from experiments.visnotes_c2_repair_01.local_repair import RepairConfig, repair_local_shapes
from experiments.visnotes_xy_constraint_study_01.local_repair_monotonic import (
    MonotonicRepairConfig,
    repair_monotonic_xy,
)
from experiments.visnotes_xy_constraint_study_01.pack_components import pack_components
from native.coopt_25d import resolve_coopt_library
from solve_layers_compact import (
    Config as LayerConfig,
    solve as solve_layers_compact,
)
from solve_polygon_layout import assert_preserved

REVISION_DATA_DIR = ROOT / "experiments" / "visnotes_revision_01" / "data"
DEFAULT_OUT_ROOT = ROOT / "results" / "experiments" / "visnotes_ab_comparison_01"

DATASET_TIERS: dict[str, str] = {
    "dblp_tpami": "R1",
    "dblp_tor_2020": "R1",
    "dblp_tvcg": "R2",
    "organ_urologic_from_csv": "R2",
    "organ_gynecologic_from_csv": "R2",
    "marseille_fixed": "R3",
    "dblp_tpami_2020": "R3",
    "masuta_from_csv": "R4",
}
DEFAULT_DATASETS: tuple[str, ...] = tuple(DATASET_TIERS.keys())

DEFAULT_METHODS: tuple[str, ...] = (
    "A0_greedy",
    "A1_fixed_l0",
    "B1_l05_l1",
    "B0_sfdp_4dir",
    "B2_coopt_mode_b",
)
OPTIONAL_METHODS: tuple[str, ...] = ("B1_mode_a_mid",)
ALL_METHODS: tuple[str, ...] = DEFAULT_METHODS + OPTIONAL_METHODS

DEFAULT_Z_MAX_ITERATIONS = 20_000
DEFAULT_SEARCH_TIME_BUDGET = 60.0


# ---------------------------------------------------------------------------
# Environment / Provenance / Native DLL Resolution
# ---------------------------------------------------------------------------

def _git_common_repo_root() -> Path | None:
    try:
        out = subprocess.check_output(
            ["git", "rev-parse", "--git-common-dir"],
            cwd=str(ROOT),
            stderr=subprocess.DEVNULL,
            text=True,
            timeout=3,
        ).strip()
        if out:
            common_git = Path(out)
            if not common_git.is_absolute():
                common_git = (ROOT / common_git).resolve()
            return common_git.parent
    except Exception:
        pass
    return None


def resolve_native_dll(filename: str) -> Path | None:
    """Locate a native shared library in current worktree or common git repository."""
    local = ROOT / "native" / "build" / filename
    if local.is_file():
        return local
    common_root = _git_common_repo_root()
    if common_root is not None:
        cand = common_root / "native" / "build" / filename
        if cand.is_file():
            return cand
    return None


def ensure_all_native_dlls() -> dict[str, str | None]:
    """Resolve compact_search, coopt_25d_kernel, and xy_repair_kernel DLL paths."""
    compact = resolve_compact_dll() or resolve_native_dll("compact_search.dll")
    coopt = resolve_coopt_library() or resolve_native_dll("coopt_25d_kernel.dll")
    xy_rep = resolve_native_dll("xy_repair_kernel.dll")
    return {
        "compact_search": str(compact) if compact is not None else None,
        "coopt_25d_kernel": str(coopt) if coopt is not None else None,
        "xy_repair_kernel": str(xy_rep) if xy_rep is not None else None,
    }


def current_git_commit() -> str:
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "HEAD"],
            cwd=str(ROOT),
            stderr=subprocess.DEVNULL,
            text=True,
            timeout=3,
        ).strip()
    except Exception:
        return "unknown"


def current_git_dirty() -> bool:
    try:
        out = subprocess.check_output(
            ["git", "status", "--porcelain"],
            cwd=str(ROOT),
            stderr=subprocess.DEVNULL,
            text=True,
            timeout=3,
        ).strip()
        return bool(out)
    except Exception:
        return False


def strip_to_clean_input(data: dict) -> dict:
    return {
        "nodes": [dict(n) for n in data["nodes"]],
        "hyperedges": [
            {k: copy.deepcopy(v) for k, v in edge.items() if k != "layer"}
            for edge in data["hyperedges"]
        ],
    }


def resolve_dataset_path(
    dataset: str,
    *,
    fresh_data_dir: Path = FRESH_DATA_DIR,
    revision_data_dir: Path = REVISION_DATA_DIR,
    extra_data_dir: Path | None = None,
) -> Path:
    candidates: list[Path] = []
    if extra_data_dir is not None:
        candidates.append(extra_data_dir / f"{dataset}.json")
    if dataset.endswith("_from_csv"):
        candidates.append(fresh_data_dir / f"{dataset}.json")
    candidates.append(revision_data_dir / f"{dataset}.json")
    candidates.append(fresh_data_dir / f"{dataset}.json")

    for cand in candidates:
        if cand.is_file():
            return cand
    raise FileNotFoundError(
        f"Dataset {dataset!r} not found. Checked: {[str(p) for p in candidates]}"
    )


def write_json_atomic(path: Path, payload: dict) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, ensure_ascii=False, allow_nan=False, indent=2) + "\n"
    raw = text.encode("utf-8")
    tmp_path = path.with_suffix(path.suffix + ".tmp")
    tmp_path.write_bytes(raw)
    tmp_path.replace(path)
    return hashlib.sha256(raw).hexdigest()


# ---------------------------------------------------------------------------
# Independent Shapely STRtree Verification
# ---------------------------------------------------------------------------

def independent_strtree_verify(layout: dict, ref_clean: dict) -> dict:
    """Independent Shapely STRtree verification of zero same-layer overlaps & valid faces."""
    assert_preserved(ref_clean, strip_to_clean_input(layout))

    nodes = layout.get("nodes", [])
    edges = layout.get("hyperedges", [])
    nodes_by_id = {n["id"]: n for n in nodes}
    span = compute_xy_span_raw(layout)
    area_tol = compute_area_tolerance(layout, span=span)
    coord_tol = compute_coord_tolerance(layout, span=span)

    by_layer: dict[int, list[tuple[int, Polygon]]] = {}
    invalid_faces = 0
    pinched_faces = 0
    face_count = 0

    for ei, edge in enumerate(edges):
        if "layer" not in edge:
            raise ValueError(f"Hyperedge {edge.get('id', ei)} missing 'layer'")
        raw_nodes = edge.get("nodes", [])
        if len(set(raw_nodes)) < 3:
            continue
        face_count += 1
        pinched, _ = detect_pinched_or_degenerate_ring(nodes_by_id, edge, coord_eps=coord_tol)
        if pinched:
            pinched_faces += 1
        pts = np.asarray(
            [(float(nodes_by_id[nid]["x"]), float(nodes_by_id[nid]["y"])) for nid in raw_nodes],
            dtype=float,
        )
        poly = Polygon(pts)
        p_area = float(poly.area) if (poly.is_valid and not poly.is_empty) else 0.0
        if pinched or (not poly.is_valid) or poly.is_empty or p_area <= area_tol or not simple_ring_non_crossing(pts):
            invalid_faces += 1
        if poly.is_valid and not poly.is_empty and p_area > area_tol:
            by_layer.setdefault(int(edge["layer"]), []).append((ei, poly))

    violations: list[tuple[int, int, int, float]] = []
    for layer, items in by_layer.items():
        if len(items) < 2:
            continue
        polys = np.asarray([p for _, p in items], dtype=object)
        left, right = STRtree(polys).query(polys, predicate="intersects")
        keep = left < right
        left, right = left[keep], right[keep]
        if len(left):
            areas = shapely.area(shapely.intersection(polys[left], polys[right]))
            for idx in np.flatnonzero(areas > area_tol):
                a = int(left[idx])
                b = int(right[idx])
                violations.append((layer, items[a][0], items[b][0], float(areas[idx])))

    passed = (invalid_faces == 0) and (pinched_faces == 0) and (len(violations) == 0)
    return {
        "passed": bool(passed),
        "face_count": int(face_count),
        "invalid_faces": int(invalid_faces),
        "pinched_faces": int(pinched_faces),
        "same_layer_overlap_violations": int(len(violations)),
        "sample_violations": violations[:5],
        "area_tolerance": float(area_tol),
        "coord_tolerance": float(coord_tol),
    }


# ---------------------------------------------------------------------------
# Unified C1 Z-Solver & Method Implementations
# ---------------------------------------------------------------------------

def make_c1_layer_config(
    *,
    seed: int,
    max_iterations: int,
    search_time_budget: float,
) -> LayerConfig:
    """Unified C1 `proj35_4dir_w10` configuration with search-only wall-clock budget."""
    return LayerConfig(
        method="anneal",
        objective="hybrid",
        alpha=0.25,
        gamma=0.25,
        penetration_mode="inclusive",
        proj_mode="4dir",
        proj_weight=1.0,
        z_align=True,
        reg=1e-5,
        seed=int(seed),
        max_iterations=int(max_iterations),
        time_budget=float(search_time_budget),
        budget_mode="search",
    )


def _solve_c1_z(
    xy_payload: dict,
    *,
    seed: int,
    max_iterations: int,
    search_time_budget: float,
    compact_dll: Path | None,
) -> tuple[dict, dict, float]:
    z_cfg = make_c1_layer_config(
        seed=seed,
        max_iterations=max_iterations,
        search_time_budget=search_time_budget,
    )
    backend = "native" if compact_dll is not None else "python"
    tz0 = time.perf_counter()
    layout, z_report = solve_layers_compact(
        xy_payload,
        z_cfg,
        backend=backend,
        native_library=compact_dll,
    )
    z_elapsed = time.perf_counter() - tz0
    return layout, z_report, z_elapsed


def _run_a0_greedy(
    clean_input: dict,
    *,
    seed: int,
    compact_dll: Path | None,
) -> tuple[dict, dict, dict]:
    z_cfg = LayerConfig(
        method="greedy-input",
        objective="hybrid",
        alpha=0.25,
        gamma=0.25,
        penetration_mode="inclusive",
        proj_mode="4dir",
        proj_weight=1.0,
        z_align=False,
        reg=1e-5,
        seed=int(seed),
        max_iterations=0,
        time_budget=0.0,
        budget_mode="search",
    )
    backend = "native" if compact_dll is not None else "python"
    tz0 = time.perf_counter()
    layout, z_report = solve_layers_compact(
        clean_input,
        z_cfg,
        backend=backend,
        native_library=compact_dll,
    )
    z_elapsed = time.perf_counter() - tz0
    meta = {
        "xy_stage_s": 0.0,
        "z_stage_s": round(z_elapsed, 4),
        "z_iterations": int(z_report.get("sa_iterations", z_report.get("iterations", 0))),
        "z_termination_reason": z_report.get("termination_reason", "initialization_only"),
        "z_preprocessing_s": round(float(z_report.get("preprocessing_seconds", 0.0)), 4),
        "z_search_s": round(float(z_report.get("search_seconds", 0.0)), 4),
        "compact_backend": z_report.get("backend", backend),
        "requires_z_sa": False,
    }
    return layout, meta, z_report


def _run_a1_fixed_l0(
    clean_input: dict,
    *,
    seed: int,
    z_max_iterations: int,
    search_time_budget: float,
    compact_dll: Path | None,
) -> tuple[dict, dict, dict]:
    tx0 = time.perf_counter()
    rcfg = RepairConfig(
        max_sweeps=6,
        time_budget=15.0,
        shape_tolerance=0.0,
        max_displacement_frac=None,
    )
    repaired, repair_report = repair_local_shapes(clean_input, rcfg)
    xy_elapsed = time.perf_counter() - tx0

    layout, z_report, z_elapsed = _solve_c1_z(
        repaired,
        seed=seed,
        max_iterations=z_max_iterations,
        search_time_budget=search_time_budget,
        compact_dll=compact_dll,
    )
    meta = {
        "xy_stage_s": round(xy_elapsed, 4),
        "z_stage_s": round(z_elapsed, 4),
        "z_iterations": int(z_report.get("sa_iterations", z_report.get("iterations", 0))),
        "z_termination_reason": z_report.get("termination_reason"),
        "z_preprocessing_s": round(float(z_report.get("preprocessing_seconds", 0.0)), 4),
        "z_search_s": round(float(z_report.get("search_seconds", 0.0)), 4),
        "compact_backend": z_report.get("backend"),
        "l0_accepted_moves": repair_report.get("accepted_moves"),
        "requires_z_sa": True,
    }
    return layout, meta, {"l0_repair": repair_report, "z_report": z_report}


def _run_b1_l05_l1(
    clean_input: dict,
    *,
    seed: int,
    z_max_iterations: int,
    search_time_budget: float,
    compact_dll: Path | None,
) -> tuple[dict, dict, dict]:
    tx0 = time.perf_counter()
    packed, pack_info = pack_components(clean_input)
    mcfg = MonotonicRepairConfig(
        r_max=0.10,
        max_sweeps=40,
        time_budget=35.0,
    )
    repaired, mono_report = repair_monotonic_xy(packed, mcfg)
    xy_elapsed = time.perf_counter() - tx0

    layout, z_report, z_elapsed = _solve_c1_z(
        repaired,
        seed=seed,
        max_iterations=z_max_iterations,
        search_time_budget=search_time_budget,
        compact_dll=compact_dll,
    )
    meta = {
        "xy_stage_s": round(xy_elapsed, 4),
        "z_stage_s": round(z_elapsed, 4),
        "z_iterations": int(z_report.get("sa_iterations", z_report.get("iterations", 0))),
        "z_termination_reason": z_report.get("termination_reason"),
        "z_preprocessing_s": round(float(z_report.get("preprocessing_seconds", 0.0)), 4),
        "z_search_s": round(float(z_report.get("search_seconds", 0.0)), 4),
        "compact_backend": z_report.get("backend"),
        "l05_packed": bool(pack_info.get("packed", False)),
        "l1_accepted_moves": mono_report.get("op_accepted_counts", {}).get("total"),
        "requires_z_sa": True,
    }
    return layout, meta, {"l05_pack": pack_info, "l1_repair": mono_report, "z_report": z_report}


def _run_b0_sfdp_4dir(
    clean_input: dict,
    *,
    seed: int,
    z_max_iterations: int,
    search_time_budget: float,
    compact_dll: Path | None,
    sfdp_path: str | None = None,
) -> tuple[dict, dict, dict]:
    tx0 = time.perf_counter()
    nodes = clean_input["nodes"]
    edges = clean_input["hyperedges"]
    id_to_idx = {n["id"]: i for i, n in enumerate(nodes)}
    idx_to_id = [n["id"] for n in nodes]
    members_raw = [[id_to_idx[u] for u in e["nodes"]] for e in edges]
    ref_span = compute_xy_span_raw(clean_input)

    xy_world, members_ordered, layout_meta = compute_fresh_2d_layout(
        len(nodes),
        members_raw,
        seed=seed,
        layout_method="auto",
        sfdp_path=sfdp_path,
        target_span=ref_span if ref_span > 1e-6 else 100.0,
    )
    xy_payload = {
        "nodes": [
            {**dict(n), "x": float(xy_world[i, 0]), "y": float(xy_world[i, 1])}
            for i, n in enumerate(nodes)
        ],
        "hyperedges": [
            {**dict(e), "nodes": [idx_to_id[int(v)] for v in mem.tolist()]}
            for e, mem in zip(edges, members_ordered, strict=True)
        ],
    }
    xy_elapsed = time.perf_counter() - tx0

    layout, z_report, z_elapsed = _solve_c1_z(
        xy_payload,
        seed=seed,
        max_iterations=z_max_iterations,
        search_time_budget=search_time_budget,
        compact_dll=compact_dll,
    )
    meta = {
        "xy_stage_s": round(xy_elapsed, 4),
        "z_stage_s": round(z_elapsed, 4),
        "z_iterations": int(z_report.get("sa_iterations", z_report.get("iterations", 0))),
        "z_termination_reason": z_report.get("termination_reason"),
        "z_preprocessing_s": round(float(z_report.get("preprocessing_seconds", 0.0)), 4),
        "z_search_s": round(float(z_report.get("search_seconds", 0.0)), 4),
        "compact_backend": z_report.get("backend"),
        "xy_layout_method": layout_meta.get("method_used"),
        "requires_z_sa": True,
    }
    return layout, meta, {"sfdp_layout": layout_meta, "z_report": z_report}


def _run_coopt_method(
    clean_input: dict,
    *,
    method_id: str,
    preset_name: str,
    use_l05_pack: bool,
    seed: int,
    z_max_iterations: int,
    search_time_budget: float,
    compact_dll: Path | None,
    coopt_dll: Path | None,
    coopt_outer_cycles: int | None = None,
    coopt_inner_steps: int | None = None,
) -> tuple[dict, dict, dict]:
    t_pack0 = time.perf_counter()
    if use_l05_pack:
        coopt_input, pack_info = pack_components(clean_input)
    else:
        coopt_input, pack_info = clean_input, None
    pack_elapsed = time.perf_counter() - t_pack0

    base = get_preset(preset_name)
    backend = "native" if coopt_dll is not None else "auto"
    cfg = CooptV2Config(
        **{
            **asdict(base),
            "level_id": method_id,
            "seed": int(seed),
            "outer_cycles": coopt_outer_cycles if coopt_outer_cycles is not None else base.outer_cycles,
            "inner_steps": coopt_inner_steps if coopt_inner_steps is not None else base.inner_steps,
            "final_z_iters": int(z_max_iterations),
            "final_z_budget": float(search_time_budget),
            "backend": backend,
            "disable_large_graph_clamp": True,
            "z_budget_mode": "search",
        }
    )

    layout, coopt_report = run_coopt_v2(
        coopt_input,
        clean_input,
        cfg,
        backend=backend,
        native_library=compact_dll,
        coopt_library=coopt_dll,
        warm_start_candidates=None,  # Strictly prohibit stale cache reuse
        unified_eval="off",  # Unified evaluation is executed identically for all methods below
    )
    tm = coopt_report.get("timing", {})
    xy_elapsed = pack_elapsed + float(tm.get("init_seconds", 0.0)) + float(tm.get("xy_opt_seconds", 0.0))
    z_elapsed = float(tm.get("inter_z_seconds", 0.0)) + float(tm.get("final_z_seconds", 0.0))

    meta = {
        "xy_stage_s": round(xy_elapsed, 4),
        "z_stage_s": round(z_elapsed, 4),
        "z_iterations": int(coopt_report.get("final_z_iterations", 0)),
        "z_winner_iterations": int(coopt_report.get("final_z_winner_iterations", 0)),
        "z_termination_reason": coopt_report.get("final_z_termination_reason"),
        "final_z_source": coopt_report.get("final_z_source"),
        "large_graph_clamp_applied": bool(coopt_report.get("large_graph_clamp_applied", False)),
        "effective_outer_cycles": coopt_report.get("effective_outer_cycles"),
        "effective_final_z_iters": coopt_report.get("effective_final_z_iters"),
        "xy_backend_used": coopt_report.get("xy_backend_used"),
        "requires_z_sa": True,
    }
    if pack_info is not None:
        coopt_report["l05_pack"] = pack_info
    return layout, meta, coopt_report


# ---------------------------------------------------------------------------
# Single Case Execution & Resumability
# ---------------------------------------------------------------------------

def _is_resumable_valid_case(
    case_dir: Path,
    *,
    expected_input_sha: str,
    method_id: str,
    z_max_iterations: int,
    enforce_exact_iterations: bool,
) -> dict | None:
    summary_path = case_dir / "case_summary.json"
    layout_path = case_dir / "layout.json"
    if not summary_path.is_file() or not layout_path.is_file():
        return None
    try:
        summary = json.loads(summary_path.read_text(encoding="utf-8-sig"))
    except Exception:
        return None
    if summary.get("status") != "ok":
        return None
    if summary.get("input_sha256") != expected_input_sha:
        return None
    ver = summary.get("independent_verification", {})
    if not ver.get("passed"):
        return None
    if ver.get("same_layer_overlap_violations") != 0 or ver.get("invalid_faces") != 0:
        return None
    if method_id != "A0_greedy":
        z_it = int(summary.get("solver_meta", {}).get("z_iterations") or 0)
        if z_it <= 0:
            return None
        if enforce_exact_iterations and z_it != int(z_max_iterations):
            return None
    return summary


def run_single_case(
    dataset: str,
    method_id: str,
    *,
    seed: int = 0,
    out_root: Path = DEFAULT_OUT_ROOT,
    z_max_iterations: int = DEFAULT_Z_MAX_ITERATIONS,
    search_time_budget: float = DEFAULT_SEARCH_TIME_BUDGET,
    enforce_exact_iterations: bool = True,
    resume: bool = True,
    overwrite: bool = False,
    fresh_data_dir: Path = FRESH_DATA_DIR,
    revision_data_dir: Path = REVISION_DATA_DIR,
    extra_data_dir: Path | None = None,
    sfdp_path: str | None = None,
    coopt_outer_cycles: int | None = None,
    coopt_inner_steps: int | None = None,
) -> dict:
    if method_id not in ALL_METHODS:
        raise ValueError(f"Unsupported method_id: {method_id!r}")

    input_path = resolve_dataset_path(
        dataset,
        fresh_data_dir=fresh_data_dir,
        revision_data_dir=revision_data_dir,
        extra_data_dir=extra_data_dir,
    )
    input_sha = sha256_file(input_path)
    raw_payload = json.loads(input_path.read_text(encoding="utf-8-sig"))
    clean_input = strip_to_clean_input(raw_payload)

    case_dir = out_root / "cases" / dataset / method_id / f"seed-{seed}"
    if resume and not overwrite:
        cached = _is_resumable_valid_case(
            case_dir,
            expected_input_sha=input_sha,
            method_id=method_id,
            z_max_iterations=z_max_iterations,
            enforce_exact_iterations=enforce_exact_iterations,
        )
        if cached is not None:
            cached["resumed_from_verified_case"] = True
            return cached

    if case_dir.exists() and any(case_dir.iterdir()):
        if not overwrite and not resume:
            raise FileExistsError(f"Case directory non-empty: {case_dir}")
        shutil.rmtree(case_dir)
    case_dir.mkdir(parents=True, exist_ok=True)

    dlls = ensure_all_native_dlls()
    compact_dll = Path(dlls["compact_search"]) if dlls["compact_search"] else None
    coopt_dll = Path(dlls["coopt_25d_kernel"]) if dlls["coopt_25d_kernel"] else None

    t_case0 = time.perf_counter()
    if method_id == "A0_greedy":
        layout, solver_meta, raw_solver_report = _run_a0_greedy(
            clean_input, seed=seed, compact_dll=compact_dll,
        )
    elif method_id == "A1_fixed_l0":
        layout, solver_meta, raw_solver_report = _run_a1_fixed_l0(
            clean_input,
            seed=seed,
            z_max_iterations=z_max_iterations,
            search_time_budget=search_time_budget,
            compact_dll=compact_dll,
        )
    elif method_id == "B1_l05_l1":
        layout, solver_meta, raw_solver_report = _run_b1_l05_l1(
            clean_input,
            seed=seed,
            z_max_iterations=z_max_iterations,
            search_time_budget=search_time_budget,
            compact_dll=compact_dll,
        )
    elif method_id == "B0_sfdp_4dir":
        layout, solver_meta, raw_solver_report = _run_b0_sfdp_4dir(
            clean_input,
            seed=seed,
            z_max_iterations=z_max_iterations,
            search_time_budget=search_time_budget,
            compact_dll=compact_dll,
            sfdp_path=sfdp_path,
        )
    elif method_id == "B2_coopt_mode_b":
        layout, solver_meta, raw_solver_report = _run_coopt_method(
            clean_input,
            method_id=method_id,
            preset_name="mode_b_free_25d",
            use_l05_pack=False,
            seed=seed,
            z_max_iterations=z_max_iterations,
            search_time_budget=search_time_budget,
            compact_dll=compact_dll,
            coopt_dll=coopt_dll,
            coopt_outer_cycles=coopt_outer_cycles,
            coopt_inner_steps=coopt_inner_steps,
        )
    elif method_id == "B1_mode_a_mid":
        layout, solver_meta, raw_solver_report = _run_coopt_method(
            clean_input,
            method_id=method_id,
            preset_name="mode_a_mu_mid",
            use_l05_pack=True,
            seed=seed,
            z_max_iterations=z_max_iterations,
            search_time_budget=search_time_budget,
            compact_dll=compact_dll,
            coopt_dll=coopt_dll,
            coopt_outer_cycles=coopt_outer_cycles,
            coopt_inner_steps=coopt_inner_steps,
        )
    else:
        raise ValueError(f"Unsupported method_id: {method_id!r}")

    # Strict 0-iteration prohibition and unified iteration-count assertion for all Z-SA methods
    if solver_meta.get("requires_z_sa", False):
        z_iters = int(solver_meta.get("z_iterations") or 0)
        if z_iters <= 0:
            raise AssertionError(
                f"Zero Z-SA iterations detected (prohibited) for {dataset}/{method_id}/seed-{seed}: "
                f"z_iterations={z_iters}, reason={solver_meta.get('z_termination_reason')}"
            )
        if enforce_exact_iterations and z_iters != int(z_max_iterations):
            raise AssertionError(
                f"Z-SA iteration count mismatch for {dataset}/{method_id}/seed-{seed}: "
                f"expected {z_max_iterations}, got {z_iters} "
                f"(reason={solver_meta.get('z_termination_reason')})"
            )

    # Independent Shapely STRtree verification + unified 3-scale 4-Dir FP/TP, 2D shape & mental map
    t_eval0 = time.perf_counter()
    indep_ver = independent_strtree_verify(layout, clean_input)
    if not indep_ver["passed"]:
        raise RuntimeError(
            f"Independent STRtree verification FAILED for {dataset}/{method_id}/seed-{seed}: {indep_ver}"
        )
    eval_res = evaluate_layout_unified(
        layout,
        ref_payload=clean_input,
        dataset_name=dataset,
        method_id=method_id,
    )
    if not eval_res["verification"]["all_valid"]:
        raise RuntimeError(
            f"Unified verification FAILED for {dataset}/{method_id}/seed-{seed}: {eval_res['verification']}"
        )
    eval_elapsed = time.perf_counter() - t_eval0
    total_elapsed = time.perf_counter() - t_case0

    layout_path = case_dir / "layout.json"
    solver_report_path = case_dir / "solver_report.json"
    layout_sha = write_json_atomic(layout_path, layout)
    write_json_atomic(solver_report_path, raw_solver_report)

    m3 = eval_res["metrics_3d"]
    m2 = eval_res["metrics_2d_shape"]
    ov_tot = int(m3["overlaps_total"])
    ov_0 = int(m3["overlaps_0_shared"])
    m3["zero_shared_ratio"] = round(float(ov_0 / ov_tot), 4) if ov_tot > 0 else 0.0
    m2["xy_span_inflation_ratio"] = round(
        float(m2["xy_span"]) / max(float(m2["core_span_q5_95"]), 1e-12), 4
    )

    case_summary = {
        "experiment_id": "visnotes_ab_comparison_01",
        "dataset": dataset,
        "tier": DATASET_TIERS.get(dataset, "custom"),
        "method_id": method_id,
        "seed": int(seed),
        "status": "ok",
        "resumed_from_verified_case": False,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "provenance": {
            "git_commit": current_git_commit(),
            "git_dirty": current_git_dirty(),
            "python_executable": sys.executable,
            "python_version": platform.python_version(),
            "native_dlls": dlls,
            "thread_limits": THREAD_LIMITS,
            "reference_re_eval_used": False,
            "z_max_iterations_requested": int(z_max_iterations),
            "search_time_budget_s": float(search_time_budget),
        },
        "input_path": str(input_path),
        "input_sha256": input_sha,
        "output_layout_path": str(layout_path),
        "output_layout_sha256": layout_sha,
        "timing_s": {
            "xy_stage_s": float(solver_meta.get("xy_stage_s", 0.0)),
            "z_stage_s": float(solver_meta.get("z_stage_s", 0.0)),
            "eval_s": round(eval_elapsed, 4),
            "total_s": round(total_elapsed, 4),
        },
        "solver_meta": solver_meta,
        "independent_verification": indep_ver,
        "evaluation": eval_res,
    }
    write_json_atomic(case_dir / "case_summary.json", case_summary)
    return case_summary


# ---------------------------------------------------------------------------
# Aggregate Reporting (JSON / CSV / Markdown)
# ---------------------------------------------------------------------------

CSV_COLUMNS = [
    "tier",
    "dataset",
    "method_id",
    "seed",
    "status",
    "z_iterations",
    "z_termination_reason",
    "xy_stage_s",
    "z_stage_s",
    "total_s",
    "K",
    "B",
    "P_inclusive",
    "P_strict",
    "overlaps_total",
    "overlaps_0_shared",
    "zero_shared_ratio",
    "topo_omega_ge3",
    "bundle_lower_bound",
    "combined_topo_lower_bound",
    "proj4_core_q5_95_mean_fp",
    "proj4_core_q5_95_max_fp",
    "proj4_core_q5_95_mean_tp",
    "proj4_median_edge_mean_fp",
    "proj4_median_edge_max_fp",
    "proj4_median_edge_mean_tp",
    "proj4_span_mean_fp",
    "proj4_span_max_fp",
    "proj4_span_mean_tp",
    "regularity_mean",
    "regularity_median",
    "regularity_max",
    "acute_lt15_faces",
    "acute_lt15_corners",
    "min_angle_min_deg",
    "false_inclusion_contains",
    "false_inclusion_covers",
    "concave_faces",
    "xy_span",
    "core_span_q5_95",
    "xy_span_inflation_ratio",
    "knn5_preservation",
    "knn10_preservation",
    "mean_disp_norm",
    "max_disp_norm",
    "procrustes_residual",
    "same_layer_overlap_violations",
    "invalid_faces",
    "input_sha256",
    "output_layout_sha256",
    "error",
]


def write_aggregate_summaries(
    cases: list[dict],
    out_root: Path,
    *,
    planned_count: int | None = None,
) -> dict[str, Path]:
    out_root.mkdir(parents=True, exist_ok=True)
    generated_utc = datetime.now(timezone.utc).isoformat()
    payload = {
        "experiment_id": "visnotes_ab_comparison_01",
        "generated_utc": generated_utc,
        "git_commit": current_git_commit(),
        "git_dirty": current_git_dirty(),
        "planned_case_count": planned_count if planned_count is not None else len(cases),
        "completed_case_count": len(cases),
        "ok_case_count": sum(1 for c in cases if c.get("status") == "ok"),
        "cases": cases,
    }
    json_path = out_root / "ab_summary.json"
    write_json_atomic(json_path, payload)

    csv_path = out_root / "ab_summary.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=CSV_COLUMNS)
        writer.writeheader()
        for c in cases:
            if c.get("status") != "ok" or "evaluation" not in c:
                writer.writerow({
                    "tier": c.get("tier", ""),
                    "dataset": c.get("dataset", ""),
                    "method_id": c.get("method_id", ""),
                    "seed": c.get("seed", ""),
                    "status": c.get("status", "failed"),
                    "error": c.get("error", ""),
                })
                continue
            ev = c["evaluation"]
            m3 = ev["metrics_3d"]
            m2 = ev["metrics_2d_shape"]
            mm = ev["metrics_mental_map"]
            bs = ev["bounds_diagnosis"]["summary"]
            ver = c["independent_verification"]
            sm = c["solver_meta"]
            tm = c["timing_s"]
            writer.writerow({
                "tier": c.get("tier", ""),
                "dataset": c["dataset"],
                "method_id": c["method_id"],
                "seed": c["seed"],
                "status": c["status"],
                "z_iterations": sm.get("z_iterations"),
                "z_termination_reason": sm.get("z_termination_reason"),
                "xy_stage_s": tm.get("xy_stage_s"),
                "z_stage_s": tm.get("z_stage_s"),
                "total_s": tm.get("total_s"),
                "K": m3["K"],
                "B": m3["B"],
                "P_inclusive": m3["P_inclusive"],
                "P_strict": m3["P_strict"],
                "overlaps_total": m3["overlaps_total"],
                "overlaps_0_shared": m3["overlaps_0_shared"],
                "zero_shared_ratio": m3.get("zero_shared_ratio"),
                "topo_omega_ge3": bs["topo_omega_ge3"],
                "bundle_lower_bound": bs["bundle_lower_bound"],
                "combined_topo_lower_bound": bs["combined_topo_lower_bound"],
                "proj4_core_q5_95_mean_fp": m3["proj4_core_q5_95_mean_fp"],
                "proj4_core_q5_95_max_fp": m3["proj4_core_q5_95_max_fp"],
                "proj4_core_q5_95_mean_tp": m3["proj4_core_q5_95_mean_tp"],
                "proj4_median_edge_mean_fp": m3["proj4_median_edge_mean_fp"],
                "proj4_median_edge_max_fp": m3["proj4_median_edge_max_fp"],
                "proj4_median_edge_mean_tp": m3["proj4_median_edge_mean_tp"],
                "proj4_span_mean_fp": m3["proj4_span_mean_fp"],
                "proj4_span_max_fp": m3["proj4_span_max_fp"],
                "proj4_span_mean_tp": m3["proj4_span_mean_tp"],
                "regularity_mean": m2["regularity_mean"],
                "regularity_median": m2["regularity_median"],
                "regularity_max": m2["regularity_max"],
                "acute_lt15_faces": m2["acute_lt15_faces"],
                "acute_lt15_corners": m2["acute_lt15_corners"],
                "min_angle_min_deg": m2["min_angle_min_deg"],
                "false_inclusion_contains": m2["false_inclusion_contains"],
                "false_inclusion_covers": m2["false_inclusion_covers"],
                "concave_faces": m2["concave_faces"],
                "xy_span": m2["xy_span"],
                "core_span_q5_95": m2["core_span_q5_95"],
                "xy_span_inflation_ratio": m2.get("xy_span_inflation_ratio"),
                "knn5_preservation": mm.get("knn5_preservation"),
                "knn10_preservation": mm.get("knn10_preservation"),
                "mean_disp_norm": mm.get("mean_disp_norm"),
                "max_disp_norm": mm.get("max_disp_norm"),
                "procrustes_residual": mm.get("procrustes_residual"),
                "same_layer_overlap_violations": ver["same_layer_overlap_violations"],
                "invalid_faces": ver["invalid_faces"],
                "input_sha256": c.get("input_sha256", ""),
                "output_layout_sha256": c.get("output_layout_sha256", ""),
                "error": "",
            })

    md_lines = [
        "# VisNotes A/B Comparison Summary (`visnotes_ab_comparison_01`)",
        "",
        f"- Generated (UTC): `{generated_utc}`",
        f"- Git Commit: `{payload['git_commit']}` (dirty=`{payload['git_dirty']}`)",
        f"- Completed: `{payload['ok_case_count']}/{payload['planned_case_count']}` cases OK",
        "- Primary 4-Dir FP scale: `core_q5_95` (secondary: `median_edge`, reference: `span`).",
        "",
        "| Tier | Dataset | Method | Z-Iters | Time(s) | K | B | P(z) | 0-Sh | FP4 Core (Mean/Max/TP) | FP4 Med (Mean/Max) | FP4 Span | Reg | <15° | FI(con/cov) | kNN5 | kNN10 | Disp | Proc | Valid |",
        "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | :---: |",
    ]
    for c in cases:
        if c.get("status") != "ok" or "evaluation" not in c:
            md_lines.append(
                f"| {c.get('tier', '-')} | `{c.get('dataset')}` | `{c.get('method_id')}` | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | FAIL |"
            )
            continue
        ev = c["evaluation"]
        m3 = ev["metrics_3d"]
        m2 = ev["metrics_2d_shape"]
        mm = ev["metrics_mental_map"]
        ver = c["independent_verification"]
        sm = c["solver_meta"]
        tm = c["timing_s"]
        fp_core = f"{m3['proj4_core_q5_95_mean_fp']:.1f}/{m3['proj4_core_q5_95_max_fp']}/{m3['proj4_core_q5_95_mean_tp']:.1f}"
        fp_med = f"{m3['proj4_median_edge_mean_fp']:.1f}/{m3['proj4_median_edge_max_fp']}"
        ok = "PASS" if (ver["passed"] and ver["same_layer_overlap_violations"] == 0 and ver["invalid_faces"] == 0) else "FAIL"
        md_lines.append(
            f"| {c.get('tier', '-')} | `{c['dataset']}` | `{c['method_id']}` | {sm.get('z_iterations', 0)} | "
            f"{tm['total_s']:.2f} | {m3['K']} | {m3['B']} | {m3['P_inclusive']} | {m3['overlaps_0_shared']} | "
            f"{fp_core} | {fp_med} | {m3['proj4_span_mean_fp']:.1f} | {m2['regularity_mean']:.3f} | "
            f"{m2['acute_lt15_faces']} | {m2['false_inclusion_contains']}/{m2['false_inclusion_covers']} | "
            f"{mm.get('knn5_preservation', 0.0):.3f} | {mm.get('knn10_preservation', 0.0):.3f} | "
            f"{mm.get('mean_disp_norm', 0.0):.4f} | {mm.get('procrustes_residual', 0.0):.4f} | {ok} |"
        )
    md_lines.append("")
    md_path = out_root / "ab_summary.md"
    md_path.write_text("\n".join(md_lines), encoding="utf-8")
    return {"json": json_path, "csv": csv_path, "md": md_path}


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--datasets", nargs="+", default=list(DEFAULT_DATASETS))
    parser.add_argument("--methods", nargs="+", choices=ALL_METHODS, default=list(DEFAULT_METHODS))
    parser.add_argument("--include-mode-a-mid", action="store_true", help="Also run optional B1_mode_a_mid condition")
    parser.add_argument("--seeds", nargs="+", type=int, default=[0])
    parser.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    parser.add_argument("--fresh-data-dir", type=Path, default=FRESH_DATA_DIR)
    parser.add_argument("--revision-data-dir", type=Path, default=REVISION_DATA_DIR)
    parser.add_argument("--extra-data-dir", type=Path, default=None)
    parser.add_argument("--z-max-iterations", type=int, default=DEFAULT_Z_MAX_ITERATIONS)
    parser.add_argument("--search-time-budget", type=float, default=DEFAULT_SEARCH_TIME_BUDGET)
    parser.add_argument("--sfdp", type=str, default=None)
    parser.add_argument("--coopt-outer-cycles", type=int, default=None)
    parser.add_argument("--coopt-inner-steps", type=int, default=None)
    parser.add_argument("--no-resume", action="store_true", help="Disable skipping verified completed cases")
    parser.add_argument("--overwrite", action="store_true", help="Overwrite existing case directories")
    parser.add_argument("--allow-inexact-iterations", action="store_true",
                        help="Still prohibit 0 iterations, but do not fail if search hits safety time budget")
    args = parser.parse_args(argv)

    methods = list(args.methods)
    if args.include_mode_a_mid and "B1_mode_a_mid" not in methods:
        methods.append("B1_mode_a_mid")

    planned = [(ds, m, s) for ds in args.datasets for m in methods for s in args.seeds]
    cases: list[dict] = []
    any_failed = False

    for idx, (ds, method_id, seed) in enumerate(planned, 1):
        print(
            f"[ab_comparison {idx}/{len(planned)}] dataset={ds} method={method_id} seed={seed}",
            flush=True,
        )
        try:
            res = run_single_case(
                ds,
                method_id,
                seed=seed,
                out_root=args.out_root,
                z_max_iterations=args.z_max_iterations,
                search_time_budget=args.search_time_budget,
                enforce_exact_iterations=not args.allow_inexact_iterations,
                resume=not args.no_resume,
                overwrite=args.overwrite,
                fresh_data_dir=args.fresh_data_dir,
                revision_data_dir=args.revision_data_dir,
                extra_data_dir=args.extra_data_dir,
                sfdp_path=args.sfdp,
                coopt_outer_cycles=args.coopt_outer_cycles,
                coopt_inner_steps=args.coopt_inner_steps,
            )
            cases.append(res)
            m3 = res["evaluation"]["metrics_3d"]
            sm = res["solver_meta"]
            tag = "RESUMED" if res.get("resumed_from_verified_case") else "OK"
            print(
                f"  -> {tag} ({res['timing_s']['total_s']:.2f}s) "
                f"z_iters={sm.get('z_iterations')} K={m3['K']} B={m3['B']} P={m3['P_inclusive']} "
                f"0-sh={m3['overlaps_0_shared']} FP4(core/med/span)="
                f"{m3['proj4_core_q5_95_mean_fp']:.1f}/{m3['proj4_median_edge_mean_fp']:.1f}/{m3['proj4_span_mean_fp']:.1f}",
                flush=True,
            )
        except Exception as exc:
            any_failed = True
            fail_rec = {
                "dataset": ds,
                "tier": DATASET_TIERS.get(ds, "custom"),
                "method_id": method_id,
                "seed": int(seed),
                "status": "failed",
                "error": f"{type(exc).__name__}: {exc}",
            }
            cases.append(fail_rec)
            print(f"  -> FAILED: {fail_rec['error']}", flush=True)

        # Checkpoint aggregate summaries after every case for clean resumability.
        write_aggregate_summaries(cases, args.out_root, planned_count=len(planned))

    paths = write_aggregate_summaries(cases, args.out_root, planned_count=len(planned))
    print(f"Aggregate summaries written: {paths['md']}")
    return 1 if any_failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
