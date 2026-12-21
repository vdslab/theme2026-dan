#!/usr/bin/env python3
"""Large-scale (|E| >= 1,000) Public Benchmark Runner (visnotes_scale_1k_bench_01).

Evaluates all 7 frozen |E| >= 1,000 public hypergraphs listed in
experiments/visnotes_scale_1k_bench_01/data/datasets_manifest.json under the exact
calibrated parameters locked in Phase 2/3A (visnotes_canopy_bench_01):
  - Stage 1: alpha=0.25, gamma=0.25, canopy_weight=4.0, canopy_mu=0.5, canopy_eta=1.0,
             canopy_kappa_min=0.05, guided_prob=0.50, max_iterations=20,000
  - Stage 2: w=(0.5, 0.3, 0.2), density_mode="area", beta_pil=0.50, beta_reg=0.50,
             delta_min=0.45, delta_max=2.25, mu=0.5, eta=1.0, total_height = K - 1

Single-threaded BLAS is strictly enforced before importing numerical libraries.
Requires git_dirty=false unless --allow-dirty is explicitly passed.
"""

from __future__ import annotations

import argparse
import copy
import csv
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import random
from statistics import median
import subprocess
import sys
import time
from typing import Any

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

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.clique_core_shell import (
    CliqueCoreShellConfig,
    clique_core_shell_layering,
    coerce_canopy_table,
)
from experiments.visnotes_visibility import (
    attach_z_spacing_to_layout,
    evaluate_visibility,
    extract_overlaps_independent,
    solve_adaptive_z_spacing,
)
from native.compact_search import DEFAULT_LIBRARY
from solve_layers_compact import (
    MOVES,
    Config,
    NativeSearchV4,
    Objective,
    compact,
    extract_overlaps_strtree,
    finish_stage,
    initial_coloring,
    solve,
)
from solve_layers_tree import prepare_problem

EXPERIMENT_ID = "visnotes_scale_1k_bench_01"
REG = 1e-5
DATA_MANIFEST_PATH = ROOT / "experiments" / EXPERIMENT_ID / "data" / "datasets_manifest.json"
DEFAULT_OUTPUT = ROOT / "results" / "experiments" / EXPERIMENT_ID

# Identical locked parameters from Phase 2 / Phase 3A (visnotes_canopy_bench_01)
STAGE1_DEFAULTS = {
    "alpha": 0.25,
    "gamma": 0.25,
    "canopy_weight": 4.0,
    "canopy_mu": 0.5,
    "canopy_eta": 1.0,
    "canopy_kappa_min": 0.05,
    "guided_prob": 0.50,
    "max_iterations": 20000,
}

STAGE2_DEFAULTS = {
    "w_occ": 0.5,
    "w_pierce": 0.3,
    "w_dens": 0.2,
    "beta_pil": 0.50,
    "beta_reg": 0.50,
    "delta_min": 0.45,
    "delta_max": 2.25,
    "mu": 0.5,
    "eta": 1.0,
    "density_mode": "area",
}

# Dataset execution order: lighter -> heavier so progress and resume checkpoints accumulate early
DATASET_ORDER: tuple[str, ...] = (
    "dblp_tvcg_2015_2017_dual",
    "dblp_tpami_2013_2020_dual",
    "dblp_tvcg_2013_2020_dual",
    "vispubdata_2010_2021_lcc",
    "cornell_contact_high_school_top1050",
    "dblp_tvcg_2013_2020",
    "cornell_email_enron_full",
)

# Per-dataset seed overrides: cornell_email_enron_full has |C|=30,673 x K=85 (~2.61M),
# adjusted to 3 seeds (0..2) per #65/#70 budget guideline; all other 6 datasets run full 5 seeds (0..4).
DATASET_SEED_OVERRIDES: dict[str, tuple[int, ...]] = {
    "cornell_email_enron_full": (0, 1, 2),
}

# Flagship primal |E|>=1,000 datasets for MVAR(budget) convergence curves (seed 0)
MVAR_CURVE_DATASETS: tuple[str, ...] = (
    "dblp_tvcg_2013_2020",
    "vispubdata_2010_2021_lcc",
    "cornell_contact_high_school_top1050",
)

JVIS_MILESTONES = (0, 250, 500, 1000, 2000, 4000, 6000, 8000, 10000, 15000, 20000)
MVAR_BUDGETS = (0, 1000, 2000, 5000, 10000, 20000)


@dataclass(frozen=True)
class CanopyCondition:
    name: str
    init_mode: str  # "dsatur" or "ccs"
    guided_prob: float
    save_layout: bool = False


CANOPY_CONDITIONS: tuple[CanopyCondition, ...] = (
    CanopyCondition("dsatur_uniform", "dsatur", 0.0, save_layout=False),
    CanopyCondition("dsatur_guided", "dsatur", STAGE1_DEFAULTS["guided_prob"], save_layout=False),
    CanopyCondition("ccs_uniform", "ccs", 0.0, save_layout=False),
    CanopyCondition("ccs_guided", "ccs", STAGE1_DEFAULTS["guided_prob"], save_layout=True),
)


def write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def collect_provenance(library_path: Path) -> dict[str, Any]:
    git_commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    git_branch = subprocess.check_output(["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=ROOT, text=True).strip()
    porcelain = subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True)
    dirty_lines = [line for line in porcelain.splitlines() if line.strip()]
    lib_bytes = library_path.read_bytes()
    manifest_bytes = DATA_MANIFEST_PATH.read_bytes()
    return {
        "experiment_id": EXPERIMENT_ID,
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "git_branch": git_branch,
        "git_commit": git_commit,
        "git_dirty": bool(dirty_lines),
        "git_dirty_files": dirty_lines,
        "data_manifest_path": str(DATA_MANIFEST_PATH.relative_to(ROOT).as_posix()),
        "data_manifest_sha256": sha256(manifest_bytes).hexdigest(),
        "native_library": str(library_path.relative_to(ROOT).as_posix()) if library_path.is_relative_to(ROOT) else str(library_path),
        "native_library_sha256": sha256(lib_bytes).hexdigest(),
        "environment": {
            "python_executable": sys.executable,
            "python_version": platform.python_version(),
            "platform": platform.platform(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "shapely": shapely.__version__,
            "geos": ".".join(str(x) for x in shapely.geos_version),
            "thread_limits": dict(THREAD_LIMITS),
        },
        "command": sys.argv,
    }


def load_frozen_dataset(ds_id: str, meta: dict[str, Any]) -> dict[str, Any]:
    path = (ROOT / meta["path"]).resolve()
    raw = path.read_bytes()
    actual_sha = sha256(raw).hexdigest()
    expected_sha = meta["frozen_json_sha256"]
    if actual_sha != expected_sha:
        raise RuntimeError(f"{ds_id}: SHA-256 mismatch ({actual_sha} != {expected_sha})")
    data = json.loads(raw.decode("utf-8-sig"))
    overlaps = extract_overlaps_strtree(data)
    indep_overlaps = extract_overlaps_independent(data)
    if tuple(overlaps) != tuple(indep_overlaps):
        raise RuntimeError(f"{ds_id}: solver STRtree overlaps differ from independent STRtree overlaps.")
    if len(indep_overlaps) != int(meta["overlap_count"]):
        raise RuntimeError(f"{ds_id}: overlap_count mismatch ({len(indep_overlaps)} != {meta['overlap_count']})")
    problem = prepare_problem(data, reg=REG, overlaps=overlaps)
    dsatur_init = initial_coloring(problem, "dsatur")
    dsatur_cap = int(dsatur_init.max()) + 1
    return {
        "name": ds_id,
        "display_name": meta["title"],
        "domain": meta["domain"],
        "xy_freeze_policy": meta["xy_freeze_policy"],
        "clique_lower_bound": int(meta["clique_lower_bound"]),
        "faces": int(meta["faces"]),
        "path": meta["path"],
        "input_sha256": actual_sha,
        "problem_signature": problem.signature,
        "vertex_count": len(data["nodes"]),
        "hyperedge_count": len(data["hyperedges"]),
        "overlap_count": len(indep_overlaps),
        "data": data,
        "overlaps": indep_overlaps,
        "problem": problem,
        "dsatur_init": dsatur_init,
        "dsatur_cap": dsatur_cap,
    }


def make_layout_dict(ds: dict[str, Any], layers: np.ndarray) -> dict[str, Any]:
    return {
        "nodes": ds["data"]["nodes"],
        "hyperedges": [
            {**edge, "layer": int(lv)}
            for edge, lv in zip(ds["data"]["hyperedges"], layers.tolist(), strict=True)
        ],
        "overlaps": [list(pair) for pair in ds["overlaps"]],
    }


def audit_visibility(
    ds: dict[str, Any],
    layers: np.ndarray,
    layer_heights: list[float] | None = None,
    *,
    expected_k: int | None = None,
    kkt_max_residual: float | None = None,
) -> dict[str, Any]:
    vis = evaluate_visibility(ds["data"], layers, layer_heights, overlaps=ds["overlaps"])
    if vis["overlap_violation_count"] != 0:
        raise RuntimeError(f"{ds['name']}: overlap_violation_count={vis['overlap_violation_count']} != 0")
    if vis["height_order_violation_count"] != 0:
        raise RuntimeError(f"{ds['name']}: height_order_violation_count={vis['height_order_violation_count']} != 0")
    k_used = int(vis["used_layer_count"])
    if expected_k is not None and k_used != expected_k:
        raise RuntimeError(f"{ds['name']}: used_layer_count={k_used} != expected {expected_k}")
    exp_h = float(max(0, int(vis["num_layers"]) - 1))
    if abs(float(vis["total_height"]) - exp_h) > 1e-8:
        raise RuntimeError(f"{ds['name']}: total_height={vis['total_height']} != {exp_h}")
    if kkt_max_residual is not None and kkt_max_residual > 1e-10:
        raise RuntimeError(f"{ds['name']}: kkt_max_residual={kkt_max_residual} > 1e-10")
    return {
        "verified": True,
        "K": k_used,
        "num_layers": int(vis["num_layers"]),
        "total_height": float(vis["total_height"]),
        "mvar": float(vis["mvar"]),
        "mvar_worst": float(vis["mvar_worst"]),
        "mvar_area_weighted": float(vis["mvar_area_weighted"]),
        "mvar_area_weighted_worst": float(vis["mvar_area_weighted_worst"]),
        "mvar_by_azimuth": vis["mvar_by_azimuth"],
        "sop50": int(vis["sop50"]),
        "sop50_ratio": float(vis["sop50_ratio"]),
        "sop50_worst": int(vis["sop50_worst"]),
        "sop50_worst_azimuth": int(vis["sop50_worst_azimuth"]),
        "b_phys": float(vis["b_phys"]),
        "b_uniform": float(vis["b_uniform"]),
        "penetration_count": int(vis["penetration_count"]),
        "strict_penetration_count": int(vis["strict_penetration_count"]),
        "boundary_penetration_count": int(vis["boundary_penetration_count"]),
        "overlap_violation_count": int(vis["overlap_violation_count"]),
        "height_order_violation_count": int(vis["height_order_violation_count"]),
        "valid_face_count": int(vis["valid_face_count"]),
        "spacing_mode": str(vis["spacing_mode"]),
    }


def sample_milestones(trajectory: list[dict[str, Any]], milestones: tuple[int, ...] = JVIS_MILESTONES) -> dict[str, dict[str, float]]:
    by_iter: dict[int, tuple[float, float]] = {}
    cur_best = float("inf")
    cur_sec = 0.0
    m_idx = 0
    for pt in trajectory:
        it = int(pt["iteration"])
        val = float(pt["optimized_value"])
        sec = float(pt["elapsed_seconds"])
        while m_idx < len(milestones) and milestones[m_idx] < it:
            by_iter[milestones[m_idx]] = (cur_best, cur_sec)
            m_idx += 1
        if val < cur_best:
            cur_best = val
        cur_sec = sec
        while m_idx < len(milestones) and milestones[m_idx] == it:
            by_iter[milestones[m_idx]] = (cur_best, cur_sec)
            m_idx += 1
    while m_idx < len(milestones):
        by_iter[milestones[m_idx]] = (cur_best, cur_sec)
        m_idx += 1
    return {
        str(m): {"j_vis": float(by_iter[m][0]), "elapsed_seconds": float(by_iter[m][1])}
        for m in milestones
    }


def agg_stats(records: list[dict[str, Any]], keys: tuple[str, ...]) -> dict[str, dict[str, float]]:
    out: dict[str, dict[str, float]] = {}
    for k in keys:
        vals = [float(r[k]) for r in records]
        q25, q50, q75 = np.percentile(vals, [25, 50, 75])
        out[k] = {
            "median": float(q50),
            "iqr": float(q75 - q25),
            "min": float(min(vals)),
            "max": float(max(vals)),
            "mean": float(np.mean(vals)),
            "std": float(np.std(vals)),
        }
    return out


def make_cached_objective(
    ds: dict[str, Any],
    cache: dict[tuple[str, float], tuple[Objective, float]],
    cfg: Config,
    library: Path,
) -> tuple[Objective, float]:
    key = (ds["name"], float(cfg.canopy_mu))
    if key not in cache:
        t0 = time.perf_counter()
        base_cfg = Config(
            method="anneal",
            objective="hybrid",
            alpha=cfg.alpha,
            gamma=cfg.gamma,
            canopy_weight=1.0,
            canopy_mu=cfg.canopy_mu,
            canopy_eta=0.0,
            canopy_kappa_min=cfg.canopy_kappa_min,
            guided_prob=0.5,
            max_iterations=100,
        )
        base_obj = Objective(
            ds["problem"],
            base_cfg,
            canopy_cap=ds["dsatur_cap"],
            native_library=library,
        )
        t_build = time.perf_counter() - t0
        cache[key] = (base_obj, t_build)

    base_obj, t_build = cache[key]
    obj = copy.copy(base_obj)
    obj.config = cfg
    obj.canopy_weight = float(cfg.canopy_weight)
    obj.canopy_eta = float(cfg.canopy_eta)
    obj.quadratic_factor = 2.0 * ds["problem"].scale * cfg.alpha
    return obj, t_build


def run_native_v4(
    ds: dict[str, Any],
    obj: Objective,
    cfg: Config,
    initial_layers: np.ndarray,
    cap: int,
    library: Path,
) -> dict[str, Any]:
    init = compact(np.asarray(initial_layers, dtype=np.int64))
    if int(init.max()) + 1 > cap:
        raise RuntimeError(f"{ds['name']}: initial layers {int(init.max())+1} > cap {cap}")
    native = NativeSearchV4(obj, MOVES, library)
    rng = random.Random(cfg.seed)
    started_at = time.perf_counter()
    init_metrics = obj.metrics(init)
    init_val = float(obj.reported_value(init_metrics))
    best, stats, value, timed_out = native.run(
        init, cap, cfg.max_iterations, 0, rng, started_at, None, is_warm_start=False,
    )
    layers, stage = finish_stage(
        obj, init, best, value, cap, cfg.max_iterations, None, stats, timed_out,
    )
    search_sec = time.perf_counter() - started_at
    py_val = float(obj.reported_value(obj.metrics(layers)))
    cpp_py_diff = abs(py_val - float(stage["optimized_value"]))
    if cpp_py_diff > 1e-6:
        raise RuntimeError(f"{ds['name']}: C++/Python J_vis parity diff {cpp_py_diff} > 1e-6")
    return {
        "layers": layers,
        "initial_j_vis": init_val,
        "final_j_vis": float(stage["optimized_value"]),
        "cpp_python_diff": float(cpp_py_diff),
        "metrics": stage["metrics"],
        "trajectory": stage["trajectory"],
        "moves": stage["moves"],
        "guided_moves": stage.get("guided_moves", {}),
        "search_seconds": float(search_sec),
        "iterations": int(stage["iterations"]),
        "termination_reason": str(stage["termination_reason"]),
    }


def load_verified_case(case_dir: Path) -> dict[str, Any] | None:
    mpath = case_dir / "metrics.json"
    if not mpath.is_file():
        return None
    try:
        rec = json.loads(mpath.read_text(encoding="utf-8"))
        if rec.get("verified") is True:
            return rec
    except Exception:
        return None
    return None


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Large-scale |E|>=1,000 Public Benchmark Runner (visnotes_scale_1k_bench_01).")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--seeds", nargs="+", type=int, default=[0, 1, 2, 3, 4])
    parser.add_argument("--max-iterations", type=int, default=STAGE1_DEFAULTS["max_iterations"])
    parser.add_argument("--inputs", nargs="+", default=None)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--allow-dirty", action="store_true")
    parser.add_argument("--native-library", type=Path, default=DEFAULT_LIBRARY)
    args = parser.parse_args(argv)

    library = args.native_library.resolve(strict=True)
    provenance = collect_provenance(library)
    if provenance["git_dirty"] and not args.allow_dirty:
        print(
            f"ERROR: git working tree is dirty ({len(provenance['git_dirty_files'])} files). "
            "Commit via @verifier before definitive run (or pass --allow-dirty for debug).",
            file=sys.stderr,
        )
        for line in provenance["git_dirty_files"][:20]:
            print(f"  {line}", file=sys.stderr)
        return 2

    data_manifest = json.loads(DATA_MANIFEST_PATH.read_text(encoding="utf-8"))
    manifest_datasets = data_manifest["datasets"]
    ordered_ids = [d for d in DATASET_ORDER if d in manifest_datasets]
    for d in manifest_datasets:
        if d not in ordered_ids:
            ordered_ids.append(d)
    selected_ids = [d for d in ordered_ids if args.inputs is None or d in args.inputs]

    output_root = args.output.resolve()
    cases_root = output_root / "cases"
    output_root.mkdir(parents=True, exist_ok=True)
    cases_root.mkdir(parents=True, exist_ok=True)

    default_seeds = tuple(int(s) for s in args.seeds)
    max_iters = int(args.max_iterations)

    started_wall = time.perf_counter()
    print(
        f"=== {EXPERIMENT_ID} | commit={provenance['git_commit'][:10]} dirty={provenance['git_dirty']} "
        f"| datasets={len(selected_ids)} | default_seeds={default_seeds} | iters={max_iters} ===",
        flush=True,
    )

    datasets = {ds_id: load_frozen_dataset(ds_id, manifest_datasets[ds_id]) for ds_id in selected_ids}
    seeds_by_dataset = {
        ds_id: (
            tuple(s for s in DATASET_SEED_OVERRIDES[ds_id] if s in default_seeds)
            if ds_id in DATASET_SEED_OVERRIDES
            else default_seeds
        )
        for ds_id in selected_ids
    }

    manifest = {
        "provenance": provenance,
        "stage1_params": {**STAGE1_DEFAULTS, "max_iterations": max_iters},
        "stage2_params": dict(STAGE2_DEFAULTS),
        "default_seeds": list(default_seeds),
        "seeds_by_dataset": {k: list(v) for k, v in seeds_by_dataset.items()},
        "seed_override_reasons": {
            "cornell_email_enron_full": "Adjusted to 3 seeds (0..2) due to extreme overlap-layer product |C|*K = 30,673 * 85 (~2.61M), per coordinator guideline #65.",
        },
        "jvis_milestones": list(JVIS_MILESTONES),
        "mvar_budgets": list(MVAR_BUDGETS),
        "mvar_curve_datasets": [d for d in MVAR_CURVE_DATASETS if d in datasets],
        "datasets": {
            ds_id: {
                "display_name": ds["display_name"],
                "domain": ds["domain"],
                "xy_freeze_policy": ds["xy_freeze_policy"],
                "path": ds["path"],
                "input_sha256": ds["input_sha256"],
                "problem_signature": ds["problem_signature"],
                "vertex_count": ds["vertex_count"],
                "hyperedge_count": ds["hyperedge_count"],
                "faces": ds["faces"],
                "overlap_count": ds["overlap_count"],
                "clique_lower_bound": ds["clique_lower_bound"],
                "dsatur_cap": ds["dsatur_cap"],
                "seeds": list(seeds_by_dataset[ds_id]),
            }
            for ds_id, ds in datasets.items()
        },
        "canopy_conditions": [asdict(c) for c in CANOPY_CONDITIONS],
    }
    write_json(output_root / "manifest.json", manifest)

    obj_cache: dict[tuple[str, float], tuple[Objective, float]] = {}
    summary_datasets: dict[str, Any] = {}
    main_csv_rows: list[dict[str, Any]] = []
    ablation_2x2_rows: list[dict[str, Any]] = []
    conv_jvis_rows: list[dict[str, Any]] = []
    conv_mvar_rows: list[dict[str, Any]] = []
    total_verified_runs = 0
    max_overlap_violations = 0
    max_height_order_violations = 0
    max_kkt_residual = 0.0
    max_cpp_python_diff = 0.0

    for name, ds in datasets.items():
        seeds = seeds_by_dataset[name]
        print(
            f"\n==================== [{name}] {ds['display_name']} "
            f"(|V|={ds['vertex_count']}, |E|={ds['hyperedge_count']}, faces={ds['faces']}, |C|={ds['overlap_count']}, "
            f"omega={ds['clique_lower_bound']}, K_ds={ds['dsatur_cap']}, seeds={seeds}) ====================",
            flush=True,
        )
        ds_summary: dict[str, Any] = {
            "meta": manifest["datasets"][name],
            "methods": {},
            "init_comparison": {},
            "ablation_2x2": {},
            "mvar_convergence_seed0": {},
        }

        # 1. Greedy-FirstFit (deterministic)
        g_dir = cases_root / name / "greedy_firstfit" / "det"
        g_rec = load_verified_case(g_dir) if args.resume else None
        if g_rec is None:
            cfg_g = Config(
                method="greedy-input", objective="hybrid",
                alpha=STAGE1_DEFAULTS["alpha"], gamma=STAGE1_DEFAULTS["gamma"],
                z_align=False, optimize_free_edges=False,
            )
            out_g, rep_g = solve(ds["data"], cfg_g, overlaps=ds["overlaps"], backend="native", native_library=library)
            layers_g = np.array(rep_g["stages"][-1]["layers"], dtype=np.int64)
            vis_g = audit_visibility(ds, layers_g, None)
            g_rec = {
                "dataset": name,
                "method": "greedy_firstfit",
                "seed": None,
                "input_sha256": ds["input_sha256"],
                "git_commit": provenance["git_commit"],
                "git_dirty": provenance["git_dirty"],
                "preprocessing_seconds": float(rep_g["preprocessing_seconds"]),
                "search_seconds": float(rep_g["search_seconds"]),
                "termination_reason": str(rep_g["termination_reason"]),
                **vis_g,
            }
            write_json(g_dir / "layout.json", out_g)
            write_json(g_dir / "metrics.json", g_rec)
        total_verified_runs += 1
        ds_summary["methods"]["greedy_firstfit"] = {
            "runs": [g_rec],
            "agg": agg_stats([g_rec], ("K", "mvar", "mvar_worst", "mvar_area_weighted", "sop50", "b_phys", "penetration_count", "search_seconds")),
        }
        print(
            f"  Greedy-FirstFit : K={g_rec['K']:2d} MVAR={g_rec['mvar']:.5f} MVARw={g_rec['mvar_worst']:.5f} "
            f"SOP50={g_rec['sop50']:4d} B={g_rec['b_phys']:8.1f} P={g_rec['penetration_count']:5d}",
            flush=True,
        )

        # 2. Legacy-4Dir (proj35_4dir_w10)
        leg_runs: list[dict[str, Any]] = []
        for seed in seeds:
            l_dir = cases_root / name / "legacy_4dir" / f"seed-{seed}"
            l_rec = load_verified_case(l_dir) if args.resume else None
            if l_rec is None:
                cfg_l = Config(
                    method="anneal", objective="hybrid",
                    alpha=STAGE1_DEFAULTS["alpha"], gamma=STAGE1_DEFAULTS["gamma"],
                    z_align=True, proj_mode="4dir", proj_weight=1.0,
                    max_iterations=max_iters, seed=seed,
                )
                out_l, rep_l = solve(ds["data"], cfg_l, overlaps=ds["overlaps"], backend="native", native_library=library)
                layers_l = np.array(rep_l["stages"][-1]["layers"], dtype=np.int64)
                vis_l = audit_visibility(ds, layers_l, None)
                l_rec = {
                    "dataset": name,
                    "method": "legacy_4dir",
                    "seed": seed,
                    "input_sha256": ds["input_sha256"],
                    "git_commit": provenance["git_commit"],
                    "git_dirty": provenance["git_dirty"],
                    "preprocessing_seconds": float(rep_l["preprocessing_seconds"]),
                    "search_seconds": float(rep_l["search_seconds"]),
                    "iterations": int(rep_l["iterations"]),
                    "termination_reason": str(rep_l["termination_reason"]),
                    "z_inverted": bool(rep_l["z_inverted"]),
                    **vis_l,
                }
                write_json(l_dir / "layout.json", out_l)
                write_json(l_dir / "metrics.json", l_rec)
            leg_runs.append(l_rec)
            total_verified_runs += 1
        leg_agg = agg_stats(leg_runs, ("K", "mvar", "mvar_worst", "mvar_area_weighted", "sop50", "b_phys", "penetration_count", "preprocessing_seconds", "search_seconds"))
        ds_summary["methods"]["legacy_4dir"] = {"runs": leg_runs, "agg": leg_agg}
        print(
            f"  Legacy-4Dir ({len(seeds)}s): K={leg_agg['K']['median']:2.0f} MVAR={leg_agg['mvar']['median']:.5f} MVARw={leg_agg['mvar_worst']['median']:.5f} "
            f"SOP50={leg_agg['sop50']['median']:6.1f} B={leg_agg['b_phys']['median']:8.1f} P={leg_agg['penetration_count']['median']:6.1f} "
            f"t={leg_agg['search_seconds']['median']:.2f}s",
            flush=True,
        )

        # 3. Canopy-Free initializers (DSATUR & Clique-Core & Shell)
        canon_cfg = Config(
            method="anneal", objective="hybrid",
            alpha=STAGE1_DEFAULTS["alpha"], gamma=STAGE1_DEFAULTS["gamma"],
            canopy_weight=STAGE1_DEFAULTS["canopy_weight"],
            canopy_mu=STAGE1_DEFAULTS["canopy_mu"],
            canopy_eta=STAGE1_DEFAULTS["canopy_eta"],
            canopy_kappa_min=STAGE1_DEFAULTS["canopy_kappa_min"],
            guided_prob=STAGE1_DEFAULTS["guided_prob"],
            max_iterations=max_iters, seed=0,
        )
        canon_obj, t_table = make_cached_objective(ds, obj_cache, canon_cfg, library)
        dsatur_l = ds["dsatur_init"]
        dsatur_m = canon_obj.metrics(dsatur_l)
        dsatur_j = float(canon_obj.reported_value(dsatur_m))
        dsatur_vis = audit_visibility(ds, dsatur_l, None)

        coerced = coerce_canopy_table(canon_obj, ds["problem"], mu=STAGE1_DEFAULTS["canopy_mu"], eta=STAGE1_DEFAULTS["canopy_eta"])
        ccs_cfg = CliqueCoreShellConfig(
            alpha=STAGE1_DEFAULTS["alpha"], gamma=STAGE1_DEFAULTS["gamma"],
            lam=STAGE1_DEFAULTS["canopy_weight"], mu=STAGE1_DEFAULTS["canopy_mu"], eta=STAGE1_DEFAULTS["canopy_eta"],
            layer_cap=ds["dsatur_cap"],
        )
        ccs_l, ccs_stats = clique_core_shell_layering(ds["problem"], ccs_cfg, canopy_table=coerced)
        use_cap = max(ds["dsatur_cap"], int(ccs_l.max()) + 1)
        if use_cap > canon_obj.canopy_cap:
            canon_obj._ensure_canopy_cap(use_cap)
        ccs_m = canon_obj.metrics(ccs_l)
        ccs_j = float(canon_obj.reported_value(ccs_m))
        ccs_vis = audit_visibility(ds, ccs_l, None)

        ds_summary["init_comparison"] = {
            "canopy_table_build_seconds": float(t_table),
            "canopy_pair_count": int(len(canon_obj.canopy_a)),
            "dsatur": {
                "j_vis": dsatur_j,
                "canopy_penalty": float(dsatur_m.get("canopy_penalty", 0.0)),
                **dsatur_vis,
            },
            "ccs": {
                "j_vis": ccs_j,
                "canopy_penalty": float(ccs_m.get("canopy_penalty", 0.0)),
                "ccs_seconds": float(ccs_stats["elapsed_seconds"]),
                "q_star": int(ccs_stats["q_star"]),
                "core_cost_before": float(ccs_stats["core_cost_before"]),
                "core_cost_after": float(ccs_stats["core_cost_after"]),
                "ccs_native_K": int(ccs_l.max()) + 1,
                **ccs_vis,
            },
            "j_vis_reduction_pct": float(100.0 * (dsatur_j - ccs_j) / max(1e-9, dsatur_j)),
            "search_cap": int(use_cap),
        }
        print(
            f"  Init DSATUR->CCS: J={dsatur_j:9.1f} -> {ccs_j:9.1f} ({ds_summary['init_comparison']['j_vis_reduction_pct']:+5.1f}%), "
            f"CCS_K={int(ccs_l.max())+1} (omega={ds['clique_lower_bound']}), table={t_table:.2f}s, ccs={ccs_stats['elapsed_seconds']:.2f}s",
            flush=True,
        )

        # 4. 2x2 Constructive x Search ablation + Stage-2 Adaptive Z on ccs_guided
        full_runs: list[dict[str, Any]] = []
        stage1_runs: list[dict[str, Any]] = []

        for cond in CANOPY_CONDITIONS:
            init_layers = dsatur_l if cond.init_mode == "dsatur" else ccs_l
            ccs_sec = 0.0 if cond.init_mode == "dsatur" else float(ccs_stats["elapsed_seconds"])
            cond_runs: list[dict[str, Any]] = []

            for seed in seeds:
                c_dir = cases_root / name / cond.name / f"seed-{seed}"
                c_rec = load_verified_case(c_dir) if args.resume else None
                layers_c: np.ndarray | None = None
                if c_rec is None:
                    cfg_c = Config(
                        method="anneal", objective="hybrid",
                        alpha=STAGE1_DEFAULTS["alpha"], gamma=STAGE1_DEFAULTS["gamma"],
                        canopy_weight=STAGE1_DEFAULTS["canopy_weight"],
                        canopy_mu=STAGE1_DEFAULTS["canopy_mu"],
                        canopy_eta=STAGE1_DEFAULTS["canopy_eta"],
                        canopy_kappa_min=STAGE1_DEFAULTS["canopy_kappa_min"],
                        guided_prob=cond.guided_prob,
                        max_iterations=max_iters, seed=seed,
                    )
                    obj_c, t_tbl_c = make_cached_objective(ds, obj_cache, cfg_c, library)
                    if use_cap > obj_c.canopy_cap:
                        obj_c._ensure_canopy_cap(use_cap)
                    res_c = run_native_v4(ds, obj_c, cfg_c, init_layers, use_cap, library)
                    layers_c = res_c["layers"]
                    vis_c = audit_visibility(ds, layers_c, None)
                    milestones_c = sample_milestones(res_c["trajectory"])
                    c_rec = {
                        "dataset": name,
                        "method": cond.name,
                        "seed": seed,
                        "input_sha256": ds["input_sha256"],
                        "git_commit": provenance["git_commit"],
                        "git_dirty": provenance["git_dirty"],
                        "initial_j_vis": res_c["initial_j_vis"],
                        "final_j_vis": res_c["final_j_vis"],
                        "cpp_python_diff": res_c["cpp_python_diff"],
                        "canopy_penalty": float(res_c["metrics"].get("canopy_penalty", 0.0)),
                        "table_build_seconds": float(t_tbl_c),
                        "init_seconds": ccs_sec,
                        "search_seconds": res_c["search_seconds"],
                        "iterations": res_c["iterations"],
                        "termination_reason": res_c["termination_reason"],
                        "milestones": milestones_c,
                        "moves": res_c["moves"],
                        "guided_moves": res_c["guided_moves"],
                        **vis_c,
                    }
                    if cond.save_layout:
                        write_json(c_dir / "layout.json", make_layout_dict(ds, layers_c))
                    write_json(c_dir / "metrics.json", c_rec)
                else:
                    if cond.save_layout and (c_dir / "layout.json").is_file():
                        ld = json.loads((c_dir / "layout.json").read_text(encoding="utf-8"))
                        layers_c = np.array([int(e["layer"]) for e in ld["hyperedges"]], dtype=np.int64)

                cond_runs.append(c_rec)
                total_verified_runs += 1
                max_overlap_violations = max(max_overlap_violations, int(c_rec["overlap_violation_count"]))
                max_height_order_violations = max(max_height_order_violations, int(c_rec["height_order_violation_count"]))
                max_cpp_python_diff = max(max_cpp_python_diff, float(c_rec["cpp_python_diff"]))

                if cond.name == "ccs_guided":
                    stage1_runs.append(c_rec)
                    f_dir = cases_root / name / "proposed_full" / f"seed-{seed}"
                    f_rec = load_verified_case(f_dir) if args.resume else None
                    if f_rec is None:
                        assert layers_c is not None
                        spacing = solve_adaptive_z_spacing(ds["data"], layers_c, **STAGE2_DEFAULTS)
                        kkt_res = float(spacing["kkt_residual"]["max_residual"])
                        vis_f = audit_visibility(
                            ds, layers_c, spacing["layer_heights"],
                            expected_k=int(c_rec["K"]), kkt_max_residual=kkt_res,
                        )
                        full_layout = attach_z_spacing_to_layout(make_layout_dict(ds, layers_c), spacing, mode="adaptive")
                        f_rec = {
                            "dataset": name,
                            "method": "proposed_full",
                            "seed": seed,
                            "input_sha256": ds["input_sha256"],
                            "git_commit": provenance["git_commit"],
                            "git_dirty": provenance["git_dirty"],
                            "initial_j_vis": c_rec["initial_j_vis"],
                            "final_j_vis": c_rec["final_j_vis"],
                            "table_build_seconds": c_rec["table_build_seconds"],
                            "init_seconds": c_rec["init_seconds"],
                            "search_seconds": c_rec["search_seconds"],
                            "z_solve_seconds": float(spacing["solve_seconds"]),
                            "z_total_seconds": float(spacing["total_seconds"]),
                            "kkt_max_residual": kkt_res,
                            "dh_min": float(min(spacing["delta_h"])) if spacing["delta_h"] else 1.0,
                            "dh_max": float(max(spacing["delta_h"])) if spacing["delta_h"] else 1.0,
                            "delta_h": [float(x) for x in spacing["delta_h"]],
                            "layer_heights": [float(x) for x in spacing["layer_heights"]],
                            "d_mvar_vs_stage1": float(vis_f["mvar"] - c_rec["mvar"]),
                            "d_mvar_worst_vs_stage1": float(vis_f["mvar_worst"] - c_rec["mvar_worst"]),
                            "d_sop50_vs_stage1": int(vis_f["sop50"] - c_rec["sop50"]),
                            "d_b_phys_vs_stage1": float(vis_f["b_phys"] - c_rec["b_phys"]),
                            **vis_f,
                        }
                        write_json(f_dir / "layout.json", full_layout)
                        write_json(f_dir / "metrics.json", f_rec)
                    full_runs.append(f_rec)
                    total_verified_runs += 1
                    max_kkt_residual = max(max_kkt_residual, float(f_rec["kkt_max_residual"]))

            c_agg = agg_stats(
                cond_runs,
                ("K", "initial_j_vis", "final_j_vis", "canopy_penalty", "mvar", "mvar_worst", "mvar_area_weighted", "sop50", "b_phys", "penetration_count", "search_seconds"),
            )
            m_agg = {}
            for m in JVIS_MILESTONES:
                ms = str(m)
                j_vals = [float(r["milestones"][ms]["j_vis"]) for r in cond_runs]
                s_vals = [float(r["milestones"][ms]["elapsed_seconds"]) for r in cond_runs]
                q25, q50, q75 = np.percentile(j_vals, [25, 50, 75])
                m_agg[ms] = {
                    "j_vis_median": float(q50),
                    "j_vis_iqr": float(q75 - q25),
                    "sec_median": float(median(s_vals)),
                }
                conv_jvis_rows.append({
                    "dataset": name,
                    "cell": cond.name,
                    "iteration": m,
                    "j_vis_median": round(float(q50), 4),
                    "j_vis_iqr": round(float(q75 - q25), 4),
                    "elapsed_seconds_median": round(float(median(s_vals)), 5),
                })

            ds_summary["ablation_2x2"][cond.name] = {
                "runs": cond_runs,
                "agg": c_agg,
                "milestones_median": m_agg,
            }
            ablation_2x2_rows.append({
                "dataset": name,
                "cell": cond.name,
                "seeds_n": len(seeds),
                "init_j_vis": round(c_agg["initial_j_vis"]["median"], 3),
                "final_j_vis_median": round(c_agg["final_j_vis"]["median"], 3),
                "final_j_vis_iqr": round(c_agg["final_j_vis"]["iqr"], 3),
                "mvar_median": round(c_agg["mvar"]["median"], 6),
                "mvar_iqr": round(c_agg["mvar"]["iqr"], 6),
                "sop50_median": round(c_agg["sop50"]["median"], 2),
                "b_phys_median": round(c_agg["b_phys"]["median"], 2),
                "penetration_median": round(c_agg["penetration_count"]["median"], 2),
                "search_seconds_median": round(c_agg["search_seconds"]["median"], 4),
            })
            print(
                f"  {cond.name:16s}: J0={c_agg['initial_j_vis']['median']:9.1f} -> J={c_agg['final_j_vis']['median']:9.1f} | "
                f"MVAR={c_agg['mvar']['median']:.5f} SOP50={c_agg['sop50']['median']:6.1f} "
                f"B={c_agg['b_phys']['median']:8.1f} P={c_agg['penetration_count']['median']:6.1f} t={c_agg['search_seconds']['median']:.2f}s",
                flush=True,
            )

        s1_agg = ds_summary["ablation_2x2"]["ccs_guided"]["agg"]
        ds_summary["methods"]["proposed_stage1"] = {"runs": stage1_runs, "agg": s1_agg}
        full_agg = agg_stats(
            full_runs,
            (
                "K", "mvar", "mvar_worst", "mvar_area_weighted", "sop50", "b_phys", "penetration_count",
                "search_seconds", "z_solve_seconds", "z_total_seconds",
                "d_mvar_vs_stage1", "d_mvar_worst_vs_stage1", "d_sop50_vs_stage1", "d_b_phys_vs_stage1",
            ),
        )
        ds_summary["methods"]["proposed_full"] = {"runs": full_runs, "agg": full_agg}
        print(
            f"  Proposed-Full   : K={full_agg['K']['median']:2.0f} MVAR={full_agg['mvar']['median']:.5f} "
            f"(dS1 {full_agg['d_mvar_vs_stage1']['median']:+.5f}, dLeg {full_agg['mvar']['median'] - leg_agg['mvar']['median']:+.5f}) "
            f"SOP50={full_agg['sop50']['median']:6.1f} (dLeg {full_agg['sop50']['median'] - leg_agg['sop50']['median']:+.1f}) "
            f"B={full_agg['b_phys']['median']:8.1f} (dS1 {full_agg['d_b_phys_vs_stage1']['median']:+.1f}) "
            f"z={full_agg['z_solve_seconds']['median']*1e3:.2f}ms KKT={max(r['kkt_max_residual'] for r in full_runs):.2e}",
            flush=True,
        )

        for mname in ("greedy_firstfit", "legacy_4dir", "proposed_stage1", "proposed_full"):
            m_agg_obj = ds_summary["methods"][mname]["agg"]
            main_csv_rows.append({
                "dataset": name,
                "display_name": ds["display_name"],
                "method": mname,
                "seeds_n": 1 if mname == "greedy_firstfit" else len(seeds),
                "K": int(round(m_agg_obj["K"]["median"])),
                "omega": ds["clique_lower_bound"],
                "mvar_median": round(m_agg_obj["mvar"]["median"], 6),
                "mvar_iqr": round(m_agg_obj["mvar"]["iqr"], 6),
                "mvar_worst_median": round(m_agg_obj["mvar_worst"]["median"], 6),
                "mvar_aw_median": round(m_agg_obj["mvar_area_weighted"]["median"], 6),
                "sop50_median": round(m_agg_obj["sop50"]["median"], 2),
                "sop50_iqr": round(m_agg_obj["sop50"]["iqr"], 2),
                "b_phys_median": round(m_agg_obj["b_phys"]["median"], 2),
                "b_phys_iqr": round(m_agg_obj["b_phys"]["iqr"], 2),
                "penetration_median": round(m_agg_obj["penetration_count"]["median"], 2),
                "search_seconds_median": round(m_agg_obj["search_seconds"]["median"], 4),
                "z_solve_ms_median": round(m_agg_obj["z_solve_seconds"]["median"] * 1000.0, 4) if "z_solve_seconds" in m_agg_obj else 0.0,
            })

        # 5. MVAR(budget) convergence curves on flagship primal datasets (seed 0)
        if name in MVAR_CURVE_DATASETS and 0 in seeds:
            print(f"  [MVAR convergence curve on {name}, seed=0, budgets={MVAR_BUDGETS}]", flush=True)
            for cell_name, init_mode, p_def in (
                ("dsatur_uniform", "dsatur", 0.0),
                ("dsatur_guided", "dsatur", STAGE1_DEFAULTS["guided_prob"]),
                ("ccs_uniform", "ccs", 0.0),
                ("ccs_guided", "ccs", STAGE1_DEFAULTS["guided_prob"]),
            ):
                init_l = dsatur_l if init_mode == "dsatur" else ccs_l
                pts = []
                for bud in MVAR_BUDGETS:
                    if bud == 0:
                        iv = dsatur_vis if init_mode == "dsatur" else ccs_vis
                        ij = dsatur_j if init_mode == "dsatur" else ccs_j
                        pt = {"budget": 0, "j_vis": ij, "mvar": iv["mvar"], "sop50": iv["sop50"], "b_phys": iv["b_phys"], "search_seconds": 0.0}
                    elif bud == max_iters:
                        r0 = next(r for r in ds_summary["ablation_2x2"][cell_name]["runs"] if r["seed"] == 0)
                        pt = {"budget": bud, "j_vis": r0["final_j_vis"], "mvar": r0["mvar"], "sop50": r0["sop50"], "b_phys": r0["b_phys"], "search_seconds": r0["search_seconds"]}
                    else:
                        cfg_b = Config(
                            method="anneal", objective="hybrid",
                            alpha=STAGE1_DEFAULTS["alpha"], gamma=STAGE1_DEFAULTS["gamma"],
                            canopy_weight=STAGE1_DEFAULTS["canopy_weight"],
                            canopy_mu=STAGE1_DEFAULTS["canopy_mu"], canopy_eta=STAGE1_DEFAULTS["canopy_eta"],
                            canopy_kappa_min=STAGE1_DEFAULTS["canopy_kappa_min"],
                            guided_prob=p_def, max_iterations=bud, seed=0,
                        )
                        obj_b, _ = make_cached_objective(ds, obj_cache, cfg_b, library)
                        if use_cap > obj_b.canopy_cap:
                            obj_b._ensure_canopy_cap(use_cap)
                        res_b = run_native_v4(ds, obj_b, cfg_b, init_l, use_cap, library)
                        vis_b = audit_visibility(ds, res_b["layers"], None)
                        pt = {
                            "budget": bud,
                            "j_vis": res_b["final_j_vis"],
                            "mvar": vis_b["mvar"],
                            "sop50": vis_b["sop50"],
                            "b_phys": vis_b["b_phys"],
                            "search_seconds": res_b["search_seconds"],
                        }
                    pts.append(pt)
                    conv_mvar_rows.append({
                        "dataset": name,
                        "cell": cell_name,
                        "budget": pt["budget"],
                        "j_vis": round(float(pt["j_vis"]), 4),
                        "mvar": round(float(pt["mvar"]), 6),
                        "sop50": int(pt["sop50"]),
                        "b_phys": round(float(pt["b_phys"]), 2),
                        "search_seconds": round(float(pt["search_seconds"]), 5),
                    })
                ds_summary["mvar_convergence_seed0"][cell_name] = pts

        summary_datasets[name] = ds_summary
        # Persist incremental summary after each dataset for crash-resilience
        write_json(output_root / "summary_partial.json", {
            "experiment_id": EXPERIMENT_ID,
            "completed_datasets": list(summary_datasets.keys()),
            "total_verified_runs_so_far": total_verified_runs,
        })

    total_wall = time.perf_counter() - started_wall
    summary_payload = {
        "experiment_id": EXPERIMENT_ID,
        "finished_utc": datetime.now(timezone.utc).isoformat(),
        "total_wall_seconds": float(total_wall),
        "provenance": provenance,
        "audit": {
            "total_verified_runs": int(total_verified_runs),
            "max_overlap_violations": int(max_overlap_violations),
            "max_height_order_violations": int(max_height_order_violations),
            "max_kkt_residual": float(max_kkt_residual),
            "max_cpp_python_diff": float(max_cpp_python_diff),
            "all_verified": True,
        },
        "stage1_params": manifest["stage1_params"],
        "stage2_params": manifest["stage2_params"],
        "seeds_by_dataset": manifest["seeds_by_dataset"],
        "datasets": summary_datasets,
    }
    write_json(output_root / "summary.json", summary_payload)
    partial = output_root / "summary_partial.json"
    if partial.is_file():
        partial.unlink()

    def write_csv(filename: str, rows: list[dict[str, Any]]) -> None:
        if not rows:
            return
        p = output_root / filename
        with p.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)

    write_csv("main_comparison.csv", main_csv_rows)
    write_csv("ablation_2x2.csv", ablation_2x2_rows)
    write_csv("convergence_jvis.csv", conv_jvis_rows)
    write_csv("convergence_mvar.csv", conv_mvar_rows)

    print(
        f"\n=== {EXPERIMENT_ID} COMPLETE: {total_verified_runs} verified runs, 0 overlap violations, "
        f"max KKT={max_kkt_residual:.2e}, max C++/Py diff={max_cpp_python_diff:.2e}, wall={total_wall:.1f}s ===",
        flush=True,
    )
    print(f"Summary saved to {output_root / 'summary.json'}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
