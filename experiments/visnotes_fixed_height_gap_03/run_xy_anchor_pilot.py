#!/usr/bin/env python3
"""Phase B Go/No-Go Pilot for RQ-XY (visnotes_fixed_height_gap_03).

Tests whether anchoring ``mode == "free"``'s area upper bound ``a_max`` to the
input face area ``a_ref`` (and optionally rebalancing Stage C1/C3 anti-bloat
weights) prevents ``r_pt`` overshoot relative to ``r_star`` while preserving
``K`` compression and visibility gains.

Variants (seed=0, matching visnotes_goldilocks_bench_01 / masuta_01 budgets):
  1. ``free_aref_cap``:
       a_max = min(3.80 * area_star, max(a_ref * kappa, a_min * 1.15))
       with kappa = 1.5 and default GoldilocksCoLayoutConfig weights.
  2. ``free_aref_rebal``:
       Same a_max cap (kappa = 1.5) + rebalanced anti-bloat weights:
         c1_w_void: 1.6 -> 0.6
         c1_w_sep:  2.5 -> 1.8
         c1_w_reg:  2.0 -> 3.5
         c3_w_sep:  18.0 -> 12.0
         c3_w_reg:  8.0 -> 12.0

Does NOT mutate experiments/visnotes_goldilocks_co_layout.py, baseline layouts,
or original data. Monkey-patches ``_compute_fairness_bounds`` strictly inside
each worker invocation via a context manager.
"""

from __future__ import annotations

import os

THREAD_LIMITS = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "BLIS_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
}
for _env_k, _env_v in THREAD_LIMITS.items():
    os.environ[_env_k] = _env_v

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import contextmanager
import csv
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from hashlib import sha256
import json
import math
from pathlib import Path
import platform
import subprocess
import sys
import time
from typing import Any, Iterator

import numpy as np
import scipy
import shapely

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import experiments.visnotes_goldilocks_co_layout as glc
from experiments.visnotes_readability_metrics import (
    DEFAULT_FIGURE_WIDTH_PT,
    compute_canvas_coverage_metrics,
    compute_shape_quality_metrics,
    compute_target_face_scales,
    evaluate_goldilocks_fairness,
)
from experiments.visnotes_visibility import (
    canonical_z_step,
    count_overlap_violations,
    extract_layers,
    extract_overlaps_independent,
)
from native.co_unfold_kernel import DEFAULT_LIBRARY as DEFAULT_KERNEL_LIBRARY

EXPERIMENT_ID = "visnotes_fixed_height_gap_03"
PILOT_NAME = "xy_pilot"
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / EXPERIMENT_ID / PILOT_NAME

BENCH_01_LAYOUTS = ROOT / "results" / "experiments" / "visnotes_goldilocks_bench_01" / "layouts"
MASUTA_01_LAYOUTS = ROOT / "results" / "experiments" / "visnotes_goldilocks_masuta_01" / "layouts"

BASELINE_METHODS: tuple[str, ...] = (
    "greedy_firstfit",
    "proposed_fixedxy",
    "proposed_free",
)
PILOT_VARIANTS: tuple[str, ...] = (
    "free_aref_cap",
    "free_aref_rebal",
)
ALL_METHODS: tuple[str, ...] = BASELINE_METHODS + PILOT_VARIANTS

DEFAULT_KAPPA = 1.5
DEFAULT_SEED = 0
DEFAULT_T_OUTER = 3
DEFAULT_Z_BUDGET_FINAL = 8000
DEFAULT_DEADLINE_SEC = 1140.0  # ~19 min soft deadline for optional vispubdata wave

REBAL_WEIGHT_OVERRIDES: dict[str, float] = {
    "c1_w_void": 0.6,
    "c1_w_sep": 1.8,
    "c1_w_reg": 3.5,
    "c3_w_sep": 12.0,
    "c3_w_reg": 12.0,
}

DEFAULT_WEIGHT_SNAPSHOT: dict[str, float] = {
    "c1_w_void": 1.6,
    "c1_w_sep": 2.5,
    "c1_w_reg": 2.0,
    "c3_w_sep": 18.0,
    "c3_w_reg": 8.0,
}


@dataclass(frozen=True)
class PilotDatasetSpec:
    key: str
    display_name: str
    input_path: Path
    expected_sha256: str
    baseline_layout_dir: Path
    est_sec_per_free_run: float
    is_optional_heavy: bool = False


DATASET_SPECS: tuple[PilotDatasetSpec, ...] = (
    PilotDatasetSpec(
        key="marseille_fixed",
        display_name="Marseilles '13",
        input_path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "marseille_fixed.json",
        expected_sha256="cd241230e59ae91f342b1a46da0944363003e46ee78ec8a39e4860d0ff1f7aa9",
        baseline_layout_dir=BENCH_01_LAYOUTS / "marseille_fixed",
        est_sec_per_free_run=20.0,
    ),
    PilotDatasetSpec(
        key="dblp_tvcg",
        display_name="DBLP-TVCG '15-'17",
        input_path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tvcg.json",
        expected_sha256="01ae9296276fb8bd103aaa15dde63d0a45b08d087acd9088ef2d4b1942226fcf",
        baseline_layout_dir=BENCH_01_LAYOUTS / "dblp_tvcg",
        est_sec_per_free_run=90.0,
    ),
    PilotDatasetSpec(
        key="masuta_cleaned",
        display_name="Masuta Pathology (Cleaned)",
        input_path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "cleaned_masuta_separated.json",
        expected_sha256="619cb195bf7ca3ccc0d9065937975a742594ce0e4aa69d6072fb2a31c5284b89",
        baseline_layout_dir=MASUTA_01_LAYOUTS / "masuta_cleaned",
        est_sec_per_free_run=102.0,
    ),
    PilotDatasetSpec(
        key="dblp_tpami_2020",
        display_name="DBLP-TPAMI '13-'20",
        input_path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami_2020.json",
        expected_sha256="9b4a28bcd600b0619ba8b0d9d8a6e536863638e4ff7010c43641fb839fd7a360",
        baseline_layout_dir=BENCH_01_LAYOUTS / "dblp_tpami_2020",
        est_sec_per_free_run=172.0,
    ),
    PilotDatasetSpec(
        key="vispubdata_2010_2021_lcc",
        display_name="Vispubdata '10-'21 LCC",
        input_path=ROOT / "experiments" / "visnotes_scale_1k_bench_01" / "data" / "vispubdata_2010_2021_lcc.json",
        expected_sha256="7376d37182469e1ded89c74a891394cf1ac6938da70e7f67a6d938256e46fdc0",
        baseline_layout_dir=BENCH_01_LAYOUTS / "vispubdata_2010_2021_lcc",
        est_sec_per_free_run=395.0,
        is_optional_heavy=True,
    ),
)

DATASET_BY_KEY: dict[str, PilotDatasetSpec] = {s.key: s for s in DATASET_SPECS}


def _file_sha256(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def _sanitize_json(obj: Any) -> Any:
    if isinstance(obj, float):
        if math.isinf(obj):
            return "inf" if obj > 0 else "-inf"
        if math.isnan(obj):
            return None
        return obj
    if isinstance(obj, dict):
        return {str(k): _sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_json(v) for v in obj]
    if isinstance(obj, np.floating):
        return _sanitize_json(float(obj))
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    return obj


def _write_json_atomic(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8") as fh:
        json.dump(_sanitize_json(payload), fh, ensure_ascii=False, indent=2)
    os.replace(tmp, path)


def _git_info() -> dict[str, Any]:
    def _run(cmd: list[str]) -> str:
        res = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, check=False)
        return res.stdout.strip() if res.returncode == 0 else ""

    branch = _run(["git", "branch", "--show-current"])
    commit = _run(["git", "rev-parse", "HEAD"])
    status_lines = [ln for ln in _run(["git", "status", "--porcelain"]).splitlines() if ln.strip()]
    return {
        "git_branch": branch,
        "git_commit": commit,
        "git_dirty": bool(status_lines),
        "git_dirty_files": status_lines,
    }


def _load_baseline_reference(spec: PilotDatasetSpec) -> dict[str, Any]:
    """Load k_ref, delta_vis, and baseline layout paths/hashes without modifying them."""
    paths: dict[str, Path] = {}
    hashes: dict[str, str] = {}
    k_refs: set[int] = set()
    d_refs: list[float] = []
    for mk in BASELINE_METHODS:
        p = spec.baseline_layout_dir / f"{mk}_seed0.json"
        if not p.exists():
            raise FileNotFoundError(f"Missing baseline layout: {p}")
        data = json.loads(p.read_text(encoding="utf-8"))
        zs = data.get("z_spacing", {})
        kr = int(zs["k_ref"])
        dv = float(zs["z_step_ratio"])
        exp_dv = float(canonical_z_step(kr))
        if abs(dv - exp_dv) > 1e-12:
            raise RuntimeError(f"{spec.key}/{mk}: z_step_ratio {dv} != canonical_z_step({kr}) {exp_dv}")
        k_refs.add(kr)
        d_refs.append(dv)
        paths[mk] = p
        hashes[mk] = _file_sha256(p)
    if len(k_refs) != 1:
        raise RuntimeError(f"{spec.key}: inconsistent baseline k_ref values {k_refs}")
    k_ref = next(iter(k_refs))
    delta_ref = float(canonical_z_step(k_ref))
    return {
        "k_ref": k_ref,
        "delta_ref": delta_ref,
        "h_ref": float(max(0, k_ref - 1)) * delta_ref,
        "baseline_paths": {k: str(v) for k, v in paths.items()},
        "baseline_sha256": hashes,
    }


def _compute_aref_cap_diagnostics(
    raw_data: dict[str, Any],
    *,
    kappa: float,
) -> dict[str, Any]:
    """Precompute input a_ref vs area_star stats and aggregate-floor feasibility."""
    ref_clean, ref_xy, ref_rings = glc._clean_unit_hypergraph(raw_data)
    ts = compute_target_face_scales(ref_clean)
    area_star = np.asarray(ts["area_star"], dtype=np.float64)
    r_star = np.asarray(ts["r_star"], dtype=np.float64)
    valid = np.array(
        [len(r) >= 3 and float(area_star[i]) > 0.0 for i, r in enumerate(ref_rings)],
        dtype=bool,
    )
    a_ref = np.array([abs(glc._signed_area(ref_xy, r)) for r in ref_rings], dtype=np.float64)
    a_min = 0.225 * area_star
    a_max_orig = 3.80 * area_star
    a_max_cap = np.minimum(a_max_orig, np.maximum(a_ref * float(kappa), a_min * 1.15))

    n_valid = int(np.count_nonzero(valid))
    if n_valid == 0:
        return {"n_valid_faces": 0, "agg_feasible": True}

    star_v = area_star[valid]
    ref_v = a_ref[valid]
    cap_v = a_max_cap[valid]
    orig_v = a_max_orig[valid]
    min_v = a_min[valid]

    med_lb = max(0.65 * float(np.median(star_v)), 0.85 * float(np.median(ref_v)))
    sum_lb = 0.55 * float(star_v.sum())
    cap_med = float(np.median(cap_v))
    cap_sum = float(cap_v.sum())

    raw_si = 0
    for f, r in enumerate(ref_rings):
        if len(r) < 3 or area_star[f] <= 0.0:
            continue
        poly = shapely.geometry.Polygon(ref_xy[np.asarray(r, dtype=np.int64)])
        if not poly.is_valid or poly.is_empty or not poly.exterior.is_simple:
            raw_si += 1

    return {
        "n_valid_faces": n_valid,
        "eta_fill": float(ts["eta_fill"]),
        "r_base": float(ts["r_base"]),
        "r_star_med_pt": float(DEFAULT_FIGURE_WIDTH_PT * np.median(r_star[valid])),
        "a_ref_med": float(np.median(ref_v)),
        "a_star_med": float(np.median(star_v)),
        "med_aref_over_astar": float(np.median(ref_v / star_v)),
        "p90_aref_over_astar": float(np.percentile(ref_v / star_v, 90)),
        "med_cap_over_astar": float(np.median(cap_v / star_v)),
        "cap_tighter_count": int(np.count_nonzero(cap_v < orig_v - 1e-12)),
        "clamped_tiny_count": int(np.count_nonzero(ref_v * float(kappa) < min_v * 1.15)),
        "aref_gt_38astar_count": int(np.count_nonzero(ref_v > orig_v)),
        "raw_self_intersecting_faces": int(raw_si),
        "free_med_lb": float(med_lb),
        "free_sum_lb": float(sum_lb),
        "cap_med": float(cap_med),
        "cap_sum": float(cap_sum),
        "cap_med_over_med_lb": float(cap_med / max(med_lb, 1e-18)),
        "cap_sum_over_sum_lb": float(cap_sum / max(sum_lb, 1e-18)),
        "agg_feasible": bool(cap_med >= med_lb and cap_sum >= sum_lb),
    }


@contextmanager
def _patched_free_a_max(kappa: float) -> Iterator[None]:
    """Monkey-patch glc._compute_fairness_bounds strictly for mode == 'free'."""
    orig_fn = glc._compute_fairness_bounds

    def _wrapped(
        ref_clean: dict[str, Any],
        target_scales: dict[str, Any],
        mode: str,
    ) -> tuple[np.ndarray, np.ndarray, float]:
        a_min, a_max_orig, d_min = orig_fn(ref_clean, target_scales, mode)
        if mode != "free":
            return a_min, a_max_orig, d_min
        area_star = np.asarray(target_scales["area_star"], dtype=np.float64)
        ref_xy, ref_rings = glc._extract_xy_and_rings(ref_clean)
        a_ref = np.array(
            [abs(glc._signed_area(ref_xy, r)) for r in ref_rings],
            dtype=np.float64,
        )
        # Preserve readability floor a_min*1.15 for tiny/degenerate faces while capping bloat.
        a_max_cap = np.minimum(a_max_orig, np.maximum(a_ref * float(kappa), a_min * 1.15))
        a_max_cap = np.where(np.isfinite(a_max_cap), a_max_cap, a_max_orig)
        valid = area_star > 0.0
        if np.any(valid):
            assert bool(np.all(a_max_cap[valid] >= a_min[valid] - 1e-15)), "a_max_cap < a_min"
            assert bool(np.all(a_max_cap[valid] <= a_max_orig[valid] + 1e-15)), "a_max_cap > 3.80*A*"
        return a_min, a_max_cap, d_min

    glc._compute_fairness_bounds = _wrapped
    try:
        yield
    finally:
        glc._compute_fairness_bounds = orig_fn


def _compute_xy_size_stats(
    raw_data: dict[str, Any],
    layout: dict[str, Any],
    *,
    kappa: float,
) -> dict[str, Any]:
    """Compute r_med_pt, r_pt/r_star ratios, medA vs input, and a_max_cap compliance."""
    ref_clean, ref_xy, ref_rings = glc._clean_unit_hypergraph(raw_data)
    ts = compute_target_face_scales(ref_clean)
    area_star = np.asarray(ts["area_star"], dtype=np.float64)
    r_star = np.asarray(ts["r_star"], dtype=np.float64)
    a_min = 0.225 * area_star
    a_ref = np.array([abs(glc._signed_area(ref_xy, r)) for r in ref_rings], dtype=np.float64)
    a_max_cap = np.minimum(3.80 * area_star, np.maximum(a_ref * float(kappa), a_min * 1.15))

    cur_xy, cur_rings = glc._extract_xy_and_rings(layout)
    a_cur = np.array([abs(glc._signed_area(cur_xy, r)) for r in cur_rings], dtype=np.float64)
    valid = np.array(
        [len(r) >= 3 and float(area_star[i]) > 0.0 for i, r in enumerate(cur_rings)],
        dtype=bool,
    )
    if not np.any(valid):
        return {}

    a_cur_v = a_cur[valid]
    a_ref_v = a_ref[valid]
    a_star_v = area_star[valid]
    r_cur_v = np.sqrt(np.maximum(0.0, a_cur_v) / math.pi)
    r_star_v = r_star[valid]

    med_r_pt = float(DEFAULT_FIGURE_WIDTH_PT * np.median(r_cur_v))
    med_rstar_pt = float(DEFAULT_FIGURE_WIDTH_PT * np.median(r_star_v))
    med_a_cur = float(np.median(a_cur_v))
    med_a_ref = float(np.median(a_ref_v))
    med_a_star = float(np.median(a_star_v))

    return {
        "r_med_pt_signed": med_r_pt,
        "r_star_med_pt": med_rstar_pt,
        "r_med_over_rstar_med": float(med_r_pt / max(med_rstar_pt, 1e-18)),
        "r_over_rstar_face_med": float(np.median(r_cur_v / r_star_v)),
        "r_over_rstar_face_p90": float(np.percentile(r_cur_v / r_star_v, 90)),
        "med_area_ratio_vs_input": float(med_a_cur / max(med_a_ref, 1e-18)),
        "face_area_ratio_vs_input_med": float(np.median(a_cur_v / np.maximum(a_ref_v, 1e-18))),
        "med_area_ratio_vs_star": float(med_a_cur / max(med_a_star, 1e-18)),
        "sum_area_ratio_vs_star": float(a_cur_v.sum() / max(float(a_star_v.sum()), 1e-18)),
        "cap_exceeded_count": int(np.count_nonzero(a_cur_v > a_max_cap[valid] * 1.0001)),
        "cap_exceeded_4pct_count": int(np.count_nonzero(a_cur_v > a_max_cap[valid] * 1.04)),
        "bloat_gt_4astar_count": int(np.count_nonzero(a_cur_v > 4.0 * a_star_v * 1.0001)),
    }


def _extract_kkt(rep: dict[str, Any]) -> float:
    for path in (
        ("phase4", "z_spacing", "kkt_max_residual"),
        ("phase4", "kkt_max_residual"),
        ("z_spacing", "kkt_max_residual"),
    ):
        cur: Any = rep
        for key in path:
            if isinstance(cur, dict) and key in cur:
                cur = cur[key]
            else:
                cur = None
                break
        if cur is not None:
            return float(cur)
    return 0.0


def _build_variant_cfg(
    variant: str,
    *,
    seed: int,
    t_outer: int,
    z_budget_final: int,
    library_path: str,
) -> glc.GoldilocksCoLayoutConfig:
    overrides: dict[str, Any] = {}
    if variant == "free_aref_cap":
        pass
    elif variant == "free_aref_rebal":
        overrides.update(REBAL_WEIGHT_OVERRIDES)
    else:
        raise ValueError(f"Unknown variant: {variant!r}")
    return glc.GoldilocksCoLayoutConfig(
        mode="free",
        tau=math.inf,
        t_outer=int(t_outer),
        z_budget_final=int(z_budget_final),
        seed=int(seed),
        library_path=library_path,
        **overrides,
    )


def _solve_one_task(task: dict[str, Any]) -> dict[str, Any]:
    """Worker entrypoint running a single (dataset, variant) with single-thread BLAS."""
    for env_k, env_v in THREAD_LIMITS.items():
        os.environ[env_k] = env_v

    dataset_key = str(task["dataset"])
    variant = str(task["variant"])
    kappa = float(task["kappa"])
    seed = int(task["seed"])
    t_outer = int(task["t_outer"])
    z_budget_final = int(task["z_budget_final"])
    out_dir = Path(task["out_dir"])
    k_ref = int(task["k_ref"])
    delta_ref = float(task["delta_ref"])
    input_path = Path(task["input_path"])
    expected_sha = str(task["expected_sha256"])

    actual_sha = _file_sha256(input_path)
    if actual_sha != expected_sha:
        raise RuntimeError(f"{dataset_key}: SHA-256 mismatch {actual_sha} != {expected_sha}")

    raw_data = json.loads(input_path.read_text(encoding="utf-8"))
    cfg = _build_variant_cfg(
        variant,
        seed=seed,
        t_outer=t_outer,
        z_budget_final=z_budget_final,
        library_path=str(DEFAULT_KERNEL_LIBRARY),
    )

    t0 = time.perf_counter()
    with _patched_free_a_max(kappa):
        layout, rep = glc.solve_goldilocks_co_layout(
            raw_data, cfg, k_ref=k_ref, delta_vis=delta_ref
        )
    wall_sec = time.perf_counter() - t0

    layers_arr = extract_layers(layout)
    indep_ov = extract_overlaps_independent(layout)
    ov_viol = int(count_overlap_violations(layout, layers_arr, overlaps=indep_ov))
    fair = evaluate_goldilocks_fairness(
        raw_data,
        layout,
        layers=layers_arr,
        mode="free",
        tau=None,
        k_ref=k_ref,
        delta_vis=delta_ref,
    )
    shape = compute_shape_quality_metrics(layout, normalize_canvas="auto")
    cov = compute_canvas_coverage_metrics(layout, normalize_canvas="auto")
    xy_stats = _compute_xy_size_stats(raw_data, layout, kappa=kappa)
    cap_diag = _compute_aref_cap_diagnostics(raw_data, kappa=kappa)

    heights_arr = np.asarray(layout.get("layer_heights", []), dtype=np.float64)
    order_viol = int(np.count_nonzero(np.diff(heights_arr) <= 0.0)) if len(heights_arr) >= 2 else 0
    k_used = int(len(np.unique(layers_arr))) if len(layers_arr) else 0
    k_span = int(layers_arr.max()) + 1 if len(layers_arr) else 0

    layout_path = out_dir / "layouts" / dataset_key / f"{variant}_seed{seed}.json"
    run_path = out_dir / "runs" / dataset_key / f"{variant}_seed{seed}.json"
    _write_json_atomic(layout_path, layout)

    p1 = rep.get("phase1", {}) if isinstance(rep.get("phase1"), dict) else {}
    p4 = rep.get("phase4", {}) if isinstance(rep.get("phase4"), dict) else {}
    weights_used = {k: float(getattr(cfg, k)) for k in DEFAULT_WEIGHT_SNAPSHOT}

    rec: dict[str, Any] = {
        "schema_version": 1,
        "experiment_id": EXPERIMENT_ID,
        "pilot": PILOT_NAME,
        "recorded_utc": datetime.now(timezone.utc).isoformat(),
        "dataset": dataset_key,
        "variant": variant,
        "seed": seed,
        "kappa": kappa,
        "weights_used": weights_used,
        "input_path": str(input_path),
        "input_sha256": actual_sha,
        "layout_path": str(layout_path),
        "layout_sha256": _file_sha256(layout_path),
        "k_ref": k_ref,
        "delta_ref": delta_ref,
        "t_outer": t_outer,
        "z_budget_final": z_budget_final,
        "elapsed_sec": float(rep.get("elapsed_seconds", wall_sec)),
        "wall_sec": float(wall_sec),
        "used_layers": k_used,
        "num_layers": k_span,
        "total_overlaps": int(len(indep_ov)),
        "overlap_violation_count": ov_viol,
        "height_order_violation_count": order_viol,
        "self_intersection_count": int(shape["self_intersection_count"]),
        "fairness_passed": bool(fair["passed"]),
        "fairness_violations": list(fair["violations"]),
        "kkt_max_residual": float(_extract_kkt(rep)),
        "r_med_pt": float(shape["median_radius_pt"]),
        "theta_p10_deg": float(shape["min_angle_p10_deg"]),
        "cov_canvas": float(cov["canvas_coverage_ratio"]),
        "empty_cell_ratio_16x16": float(cov["empty_cell_ratio_16x16"]),
        "xy_stats": xy_stats,
        "cap_diag": cap_diag,
        "phase1_source": p1.get("source"),
        "outer_history": rep.get("outer_history"),
        "phase4_summary": {
            "c3_accepted": p4.get("c3_accepted"),
            "c3_blend": p4.get("c3_blend"),
            "c3_repair": p4.get("c3_repair"),
        },
        "git_branch": task.get("git_branch", ""),
        "git_commit": task["git_commit"],
        "git_dirty": bool(task["git_dirty"]),
        "dll_sha256": task.get("dll_sha256", ""),
        "command": task["command"],
    }
    _write_json_atomic(run_path, rec)
    return {
        "dataset": dataset_key,
        "variant": variant,
        "used_layers": k_used,
        "r_med_pt": float(shape["median_radius_pt"]),
        "r_med_over_rstar_med": xy_stats.get("r_med_over_rstar_med"),
        "med_area_ratio_vs_input": xy_stats.get("med_area_ratio_vs_input"),
        "cap_exceeded_count": xy_stats.get("cap_exceeded_count"),
        "cov_canvas": float(cov["canvas_coverage_ratio"]),
        "fairness_passed": bool(fair["passed"]),
        "ov_viol": ov_viol,
        "si": int(shape["self_intersection_count"]),
        "elapsed_sec": float(rec["elapsed_sec"]),
        "phase1_source": rec["phase1_source"],
        "run_path": str(run_path),
    }


def _score_with_core_fast(
    datasets: list[PilotDatasetSpec],
    variants: list[str],
    *,
    out_dir: Path,
    kappa: float,
    seed: int,
    manifest: dict[str, Any],
) -> None:
    """Evaluate baseline + pilot layouts under normalized_fh_wf_deff @ H_ref via core_fast."""
    try:
        from experiments.visnotes_fixed_height_gap_03 import core_fast as cf
    except ImportError as exc:
        raise RuntimeError(
            "core_fast.py is not yet available. Wait for @core-fast [done] before running --stage score."
        ) from exc

    # Verify required symbols lazily so exact wiring matches core-fast's report.
    required = (
        "build_layout_context_fast",
        "compute_congestion_at_delta_eff_fast",
        "solve_normalized_wf_custom",
        "evaluate_gap_layout_metrics_fast",
    )
    missing = [name for name in required if not hasattr(cf, name)]
    if missing:
        raise RuntimeError(
            f"core_fast.py missing expected symbols {missing}; available="
            f"{sorted(n for n in dir(cf) if not n.startswith('_'))}"
        )

    from experiments.visnotes_fixed_height_gap_01.fixed_height_core import (
        DEFAULT_ALPHA_MAX,
        DEFAULT_ALPHA_MIN,
        audit_invariant_4_prime,
        compute_s_factor,
    )
    import gc

    rows: list[dict[str, Any]] = []
    for spec in datasets:
        raw_data = json.loads(spec.input_path.read_text(encoding="utf-8"))
        base = _load_baseline_reference(spec)
        k_ref = int(base["k_ref"])
        delta_ref = float(base["delta_ref"])
        h_ref = float(base["h_ref"])

        method_entries: list[tuple[str, Path, bool]] = []
        for mk in BASELINE_METHODS:
            method_entries.append((mk, Path(base["baseline_paths"][mk]), True))
        for vk in variants:
            lp = out_dir / "layouts" / spec.key / f"{vk}_seed{seed}.json"
            if lp.exists():
                method_entries.append((vk, lp, False))

        for mk, layout_path, is_baseline in method_entries:
            t0 = time.perf_counter()
            layout = json.loads(layout_path.read_text(encoding="utf-8"))
            z = extract_layers(layout)
            k_val = int(z.max()) + 1 if len(z) else 0
            k_used = int(len(np.unique(z))) if len(z) else 0
            sc = compute_s_factor(k_val, h_ref, delta_ref)
            s_val = float(sc["s_factor"])
            d_eff = float(sc["delta_eff"])
            exp_h_phys = float(sc["expected_total_height_phys"])

            ctx = cf.build_layout_context_fast(
                layout, z, delta_ref=delta_ref, layout_key=f"{spec.key}/{mk}"
            )
            cong = cf.compute_congestion_at_delta_eff_fast(
                layout, z, delta_eff=d_eff, num_layers=k_val
            )
            wf = cf.solve_normalized_wf_custom(
                cong["congestion"],
                cong["pillars"],
                s_factor=s_val,
                alpha_min=DEFAULT_ALPHA_MIN,
                alpha_max=DEFAULT_ALPHA_MAX,
                beta_pil=0.25,
                beta_reg=0.0,
            )
            heights = list(wf["layer_heights"])
            m = cf.evaluate_gap_layout_metrics_fast(
                layout,
                z,
                heights,
                delta_ref=delta_ref,
                h_ref=h_ref,
                ctx=ctx,
                full_width_band=True,
            )
            inv4 = audit_invariant_4_prime(
                height_mode="normalized_fh_wf_deff",
                layers=z,
                layer_heights=heights,
                delta_ref=delta_ref,
                expected_total_height_phys=exp_h_phys,
                s_factor=s_val,
                overlap_violation_count=int(m["overlap_violation_count"]),
                penetration_inclusive=int(m["penetration_inclusive"]),
                reference_penetration_inclusive=int(ctx["pen_info"]["inclusive"]),
                b_int=float(m["b_int"]),
                b_unit_h=float(m["b_unit_h"]),
                b_phys=float(m["b_phys"]),
                wf_result=wf,
                alpha_min=DEFAULT_ALPHA_MIN,
                alpha_max=DEFAULT_ALPHA_MAX,
            )
            fair_mode = "fixed" if mk in ("greedy_firstfit", "proposed_fixedxy") else "free"
            fair = evaluate_goldilocks_fairness(
                raw_data,
                layout,
                layers=z,
                mode=fair_mode,
                tau=0.0 if fair_mode == "fixed" else None,
                k_ref=k_ref,
                delta_vis=delta_ref,
            )
            shape = compute_shape_quality_metrics(layout, normalize_canvas="auto")
            cov = compute_canvas_coverage_metrics(layout, normalize_canvas="auto")
            xy_stats = _compute_xy_size_stats(raw_data, layout, kappa=kappa)

            solve_elapsed = None
            p1_source = None
            if not is_baseline:
                run_json = out_dir / "runs" / spec.key / f"{mk}_seed{seed}.json"
                if run_json.exists():
                    rj = json.loads(run_json.read_text(encoding="utf-8"))
                    solve_elapsed = rj.get("elapsed_sec")
                    p1_source = rj.get("phase1_source")

            row = {
                "dataset": spec.key,
                "method": mk,
                "is_baseline": is_baseline,
                "k_ref": k_ref,
                "delta_ref": delta_ref,
                "H_ref": h_ref,
                "K_used": k_used,
                "K_span": k_val,
                "s_factor": s_val,
                "delta_eff": d_eff,
                "gap_ratio_max_min": m.get("gap_ratio_max_min"),
                "r_med_pt": float(shape["median_radius_pt"]),
                "r_star_med_pt": xy_stats.get("r_star_med_pt"),
                "r_med_over_rstar_med": xy_stats.get("r_med_over_rstar_med"),
                "r_over_rstar_face_med": xy_stats.get("r_over_rstar_face_med"),
                "medA_vs_input": xy_stats.get("med_area_ratio_vs_input"),
                "medA_vs_star": xy_stats.get("med_area_ratio_vs_star"),
                "cap_exceeded_count": xy_stats.get("cap_exceeded_count"),
                "cap_exceeded_4pct_count": xy_stats.get("cap_exceeded_4pct_count"),
                "cov_canvas": float(cov["canvas_coverage_ratio"]),
                "theta_p10_deg": float(shape["min_angle_p10_deg"]),
                "self_intersections": int(shape["self_intersection_count"]),
                "overlap_violations": int(m.get("overlap_violation_count", 0)),
                "height_order_violations": int(m.get("height_order_violation_count", 0)),
                "fairness_passed": bool(fair["passed"]),
                "fairness_violations": "; ".join(fair["violations"]),
                "inv4_passed": bool(inv4["passed"]),
                "inv4_violations": "; ".join(inv4.get("violations", ())),
                "kkt_u_max": float(wf["kkt_u_max"]),
                "kkt_dh_max": float(wf["kkt_dh_max"]),
                "kkt_ok": bool(wf["kkt_ok"]),
                "x2d": int(m.get("x2d", 0)),
                "X_25D": float(m["x25d"]) if m.get("x25d") is not None else None,
                "x25d_w5": float(m["x25d_w5"]) if m.get("x25d_w5") is not None else None,
                "x25d_band_020h": float(m["x25d_band_020h"]) if m.get("x25d_band_020h") is not None else None,
                "mvar_35": float(m.get("mvar_35", 0.0)),
                "cvr80_35": float(m.get("cvr80_35", 0.0)),
                "sop50_35": int(m.get("sop50_35", 0)),
                "mvar_18": float(m.get("mvar_18", 0.0)) if m.get("mvar_18") is not None else None,
                "mvar_band_020h_min": m.get("mvar_band_020h_min"),
                "mvar_band_020h_weighted": m.get("mvar_band_020h_weighted"),
                "mvar_band_020h_densest": m.get("mvar_band_020h_densest"),
                "mvar_band_020h_mean": m.get("mvar_band_020h_mean"),
                "mvar_band_020h_windows": m.get("mvar_band_020h_windows"),
                "mvar_band_020h_truncated_skipped": m.get("mvar_band_020h_truncated_skipped"),
                "mvar_band_020h_is_full_width": m.get("mvar_band_020h_is_full_width"),
                "solve_elapsed_sec": solve_elapsed,
                "score_elapsed_sec": float(time.perf_counter() - t0),
                "phase1_source": p1_source,
                "layout_path": str(layout_path),
            }
            rows.append(row)
            print(
                f"[score] {spec.key:24s} {mk:18s} K={k_used:2d} "
                f"r={row['r_med_pt']:.3f}pt r/r*={row['r_med_over_rstar_med']:.3f} "
                f"medA={row['medA_vs_input']:.2f}x mvar35={row['mvar_35']:.4f} "
                f"mvar18={row['mvar_18']:.4f} band_min={row['mvar_band_020h_min']} "
                f"fair={row['fairness_passed']} inv4={row['inv4_passed']} "
                f"({row['score_elapsed_sec']:.1f}s)",
                flush=True,
            )
            del ctx, cong, wf, m, layout
            gc.collect()

    csv_path = out_dir / "xy_pilot_summary.csv"
    if rows:
        fieldnames = list(rows[0].keys())
        with csv_path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(rows)
    _write_json_atomic(out_dir / "xy_pilot_summary.json", {"rows": rows})
    manifest["score_summary_csv"] = str(csv_path)
    manifest["scored_row_count"] = len(rows)
    _write_json_atomic(out_dir / "manifest.json", manifest)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="RQ-XY a_ref-anchored free mode pilot")
    parser.add_argument("--stage", choices=("solve", "score", "all"), default="all")
    parser.add_argument(
        "--datasets",
        nargs="+",
        default=[s.key for s in DATASET_SPECS],
        choices=[s.key for s in DATASET_SPECS],
    )
    parser.add_argument(
        "--variants",
        nargs="+",
        default=list(PILOT_VARIANTS),
        choices=list(PILOT_VARIANTS),
    )
    parser.add_argument("--kappa", type=float, default=DEFAULT_KAPPA)
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--t-outer", type=int, default=DEFAULT_T_OUTER)
    parser.add_argument("--z-budget-final", type=int, default=DEFAULT_Z_BUDGET_FINAL)
    parser.add_argument("--max-workers", type=int, default=3)
    parser.add_argument("--deadline-sec", type=float, default=DEFAULT_DEADLINE_SEC)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args(argv)

    datasets = [DATASET_BY_KEY[k] for k in args.datasets]
    variants = list(args.variants)
    out_dir = Path(args.out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd_str = " ".join(sys.argv)
    git_meta = _git_info()

    manifest_path = out_dir / "manifest.json"
    if manifest_path.exists() and args.resume:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    else:
        manifest = {
            "experiment_id": EXPERIMENT_ID,
            "pilot": PILOT_NAME,
            "started_utc": datetime.now(timezone.utc).isoformat(),
            "command": cmd_str,
            **git_meta,
            "environment": {
                "python": sys.version,
                "platform": platform.platform(),
                "cpu_count": os.cpu_count(),
                "numpy": np.__version__,
                "scipy": scipy.__version__,
                "shapely": shapely.__version__,
                "thread_limits": THREAD_LIMITS,
                "kernel_library": str(DEFAULT_KERNEL_LIBRARY),
                "kernel_library_sha256": _file_sha256(Path(DEFAULT_KERNEL_LIBRARY)),
                "baseline_bench01_masuta01_kernel_sha256": (
                    "91f7222ee6583cdb905515ebbf0a16a19c52543179ec1d913d46a5e5505fbfb4"
                ),
            },
            "parameters": {
                "seed": int(args.seed),
                "t_outer": int(args.t_outer),
                "z_budget_final": int(args.z_budget_final),
                "kappa": float(args.kappa),
                "max_workers": int(args.max_workers),
                "deadline_sec": float(args.deadline_sec),
                "a_max_formula": (
                    "np.minimum(3.80 * area_star, np.maximum(a_ref * kappa, a_min * 1.15))"
                ),
                "patched_variants": {
                    "free_aref_cap": {
                        "kappa": float(args.kappa),
                        "weights": DEFAULT_WEIGHT_SNAPSHOT,
                    },
                    "free_aref_rebal": {
                        "kappa": float(args.kappa),
                        "weights": {**DEFAULT_WEIGHT_SNAPSHOT, **REBAL_WEIGHT_OVERRIDES},
                    },
                },
            },
            "datasets": {},
            "runtimes": {},
            "skipped_cases": [],
        }

    # Verify input & baseline SHA-256 up front
    refs_by_key: dict[str, dict[str, Any]] = {}
    for spec in datasets:
        sha = _file_sha256(spec.input_path)
        if sha != spec.expected_sha256:
            raise RuntimeError(f"{spec.key}: input SHA-256 mismatch {sha} != {spec.expected_sha256}")
        base = _load_baseline_reference(spec)
        raw_data = json.loads(spec.input_path.read_text(encoding="utf-8"))
        diag = _compute_aref_cap_diagnostics(raw_data, kappa=float(args.kappa))
        refs_by_key[spec.key] = base
        manifest["datasets"][spec.key] = {
            "display_name": spec.display_name,
            "input_path": str(spec.input_path),
            "input_sha256": sha,
            **base,
            "aref_cap_diagnostics": diag,
        }

    _write_json_atomic(manifest_path, manifest)

    if args.dry_run:
        for spec in datasets:
            diag = manifest["datasets"][spec.key]["aref_cap_diagnostics"]
            print(
                f"[dry-run] {spec.key:24s} k_ref={refs_by_key[spec.key]['k_ref']:2d} "
                f"H_ref={refs_by_key[spec.key]['h_ref']:.5f} "
                f"med_cap/med_lb={diag['cap_med_over_med_lb']:.3f} "
                f"agg_feasible={diag['agg_feasible']} "
                f"clamped_tiny={diag['clamped_tiny_count']}/{diag['n_valid_faces']}"
            )
        return 0

    if args.stage in ("solve", "all"):
        t_solve_start = time.perf_counter()
        core_specs = [s for s in datasets if not s.is_optional_heavy]
        heavy_specs = [s for s in datasets if s.is_optional_heavy]

        def _make_tasks(specs: list[PilotDatasetSpec]) -> list[dict[str, Any]]:
            tasks: list[dict[str, Any]] = []
            for spec in specs:
                base = refs_by_key[spec.key]
                for vk in variants:
                    rp = out_dir / "runs" / spec.key / f"{vk}_seed{args.seed}.json"
                    lp = out_dir / "layouts" / spec.key / f"{vk}_seed{args.seed}.json"
                    if args.resume and rp.exists() and lp.exists():
                        print(f"[resume] skipping solved {spec.key}/{vk}", flush=True)
                        continue
                    tasks.append(
                        {
                            "dataset": spec.key,
                            "variant": vk,
                            "kappa": float(args.kappa),
                            "seed": int(args.seed),
                            "t_outer": int(args.t_outer),
                            "z_budget_final": int(args.z_budget_final),
                            "out_dir": str(out_dir),
                            "k_ref": int(base["k_ref"]),
                            "delta_ref": float(base["delta_ref"]),
                            "input_path": str(spec.input_path),
                            "expected_sha256": spec.expected_sha256,
                            "git_branch": git_meta["git_branch"],
                            "git_commit": git_meta["git_commit"],
                            "git_dirty": git_meta["git_dirty"],
                            "dll_sha256": manifest["environment"]["kernel_library_sha256"],
                            "command": cmd_str,
                        }
                    )
            return tasks

        def _run_wave(wave_name: str, wave_tasks: list[dict[str, Any]]) -> None:
            if not wave_tasks:
                return
            n_workers = max(1, min(int(args.max_workers), len(wave_tasks)))
            print(f"[solve] wave={wave_name} tasks={len(wave_tasks)} workers={n_workers}", flush=True)
            if n_workers == 1:
                for t in wave_tasks:
                    res = _solve_one_task(t)
                    manifest["runtimes"][f"{res['dataset']}/{res['variant']}"] = res["elapsed_sec"]
                    print(
                        f"[solve] done {res['dataset']:24s} {res['variant']:16s} "
                        f"K={res['used_layers']:2d} r={res['r_med_pt']:.3f}pt "
                        f"r/r*={res['r_med_over_rstar_med']:.3f} medA={res['med_area_ratio_vs_input']:.2f}x "
                        f"cap_ex={res['cap_exceeded_count']} fair={res['fairness_passed']} "
                        f"ov={res['ov_viol']} si={res['si']} p1={res['phase1_source']} "
                        f"({res['elapsed_sec']:.1f}s)",
                        flush=True,
                    )
                    _write_json_atomic(manifest_path, manifest)
            else:
                with ProcessPoolExecutor(max_workers=n_workers) as pool:
                    fut_map = {pool.submit(_solve_one_task, t): t for t in wave_tasks}
                    for fut in as_completed(fut_map):
                        res = fut.result()
                        manifest["runtimes"][f"{res['dataset']}/{res['variant']}"] = res["elapsed_sec"]
                        print(
                            f"[solve] done {res['dataset']:24s} {res['variant']:16s} "
                            f"K={res['used_layers']:2d} r={res['r_med_pt']:.3f}pt "
                            f"r/r*={res['r_med_over_rstar_med']:.3f} medA={res['med_area_ratio_vs_input']:.2f}x "
                            f"cap_ex={res['cap_exceeded_count']} fair={res['fairness_passed']} "
                            f"ov={res['ov_viol']} si={res['si']} p1={res['phase1_source']} "
                            f"({res['elapsed_sec']:.1f}s)",
                            flush=True,
                        )
                        _write_json_atomic(manifest_path, manifest)

        _run_wave("core", _make_tasks(core_specs))

        heavy_tasks = _make_tasks(heavy_specs)
        if heavy_tasks:
            elapsed_so_far = time.perf_counter() - t_solve_start
            est_wave = max(DATASET_BY_KEY[t["dataset"]].est_sec_per_free_run for t in heavy_tasks) * 1.15
            if elapsed_so_far + est_wave <= float(args.deadline_sec):
                _run_wave("heavy", heavy_tasks)
            else:
                for t in heavy_tasks:
                    manifest["skipped_cases"].append(
                        {
                            "dataset": t["dataset"],
                            "variant": t["variant"],
                            "reason": (
                                f"soft deadline guard: elapsed={elapsed_so_far:.1f}s + "
                                f"est={est_wave:.1f}s > deadline={args.deadline_sec:.1f}s"
                            ),
                        }
                    )
                print(
                    f"[solve] skipping heavy wave ({len(heavy_tasks)} tasks): "
                    f"elapsed={elapsed_so_far:.1f}s + est={est_wave:.1f}s > deadline={args.deadline_sec:.1f}s",
                    flush=True,
                )
                _write_json_atomic(manifest_path, manifest)

        manifest["solve_wall_sec"] = float(time.perf_counter() - t_solve_start)
        _write_json_atomic(manifest_path, manifest)

    if args.stage in ("score", "all"):
        _score_with_core_fast(
            datasets,
            variants,
            out_dir=out_dir,
            kappa=float(args.kappa),
            seed=int(args.seed),
            manifest=manifest,
        )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
