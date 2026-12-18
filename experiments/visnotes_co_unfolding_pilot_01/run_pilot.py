#!/usr/bin/env python3
"""Phase 2 Pilot Verification Runner for Layer-Pressure-Driven Global XY-Z Co-Unfolding
(visnotes_co_unfolding_pilot_01).

Implements research_plan_revision.md (Rev. 3, 2026-12-17, §4.2, §5.1, §5.2):
  - Single-threaded BLAS strictly enforced before importing numerical libraries.
  - Requires git_dirty=false unless --allow-dirty is explicitly passed.
  - Dataset-fixed WYSIWYG step canonical_z_step(K_ref) strictly unified across all methods
    and all tau values within each dataset.
  - Unified final Z budget: z_budget_final=8000 (z_budget_mid=3000, t_alt=2, seed=0).
  - Representative 4 Regime-A/B datasets:
      1. dblp_tvcg               (DBLP-TVCG '15-'17, K_ref=10)
      2. marseille_fixed         (Marseilles '13,    K_ref=34)
      3. dblp_tpami_2020         (DBLP-TPAMI '13-'20, K_ref=46)
      4. vispubdata_2010_2021_lcc (Vispubdata '10-'21 LCC, K_ref=38)
  - Evaluation suite:
      1. Baselines on all 4 datasets: Greedy-FirstFit, Legacy-4Dir, Qu2022-Style-Reg
         (XY-Z paradox contrast with transparent Triple Fairness breakdown).
      2. 6-point monotonic continuous Pareto sweep on all 4 datasets:
         taus = (0.0, 0.06, 0.15, 0.25, 0.40, math.inf) via run_staged_co_unfolding_sweep().
      3. Non-strawman controlled baseline Blind-XY-Unfold on all 4 datasets at matching
         taus = (0.06, 0.15, 0.25, 0.40, math.inf) via solve_blind_xy_unfold().
      4. Single-removal component ablation (6 variants vs controlled standalone Full) on:
         - marseille_fixed (Free, tau=inf)
         - dblp_tvcg       (Bounded, tau=0.25)
         - vispubdata_2010_2021_lcc (Free, tau=inf)
      5. Independent audits (STRtree 0 violations, Triple Fairness 0 violations on all
         fair methods, KKT < 1e-10, area ratios & K_pack, layout metadata) + §5.2 Gate summary.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from datetime import datetime, timezone
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import platform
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

from experiments.visnotes_co_unfolding import (
    CoUnfoldConfig,
    run_staged_co_unfolding_sweep,
    solve_blind_xy_unfold,
    solve_co_unfolding,
    solve_qu2022_style_reg,
)
from experiments.visnotes_co_unfolding_diag import evaluate_triple_fairness
from experiments.visnotes_visibility import (
    DEFAULT_SLICE_WINDOW,
    canonical_z_step,
    evaluate_visibility,
    evaluate_z_slice_window_visibility,
    extract_overlaps_independent,
)
from native.co_unfold_kernel import DEFAULT_LIBRARY as DEFAULT_KERNEL_LIBRARY
from native.compact_search import DEFAULT_LIBRARY
from solve_layers_compact import (
    Config,
    clique_witness,
    extract_overlaps_strtree,
    initial_coloring,
    solve,
)
from solve_layers_tree import prepare_problem

EXPERIMENT_ID = "visnotes_co_unfolding_pilot_01"
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / EXPERIMENT_ID
REG = 1e-5

PARETO_TAUS: tuple[float, ...] = (0.0, 0.06, 0.15, 0.25, 0.40, math.inf)
BLIND_TAUS: tuple[float, ...] = (0.06, 0.15, 0.25, 0.40, math.inf)


@dataclass(frozen=True)
class DatasetSpec:
    key: str
    display_name: str
    short_name: str
    tier: str
    path: Path


DATASET_SPECS: tuple[DatasetSpec, ...] = (
    DatasetSpec(
        key="dblp_tvcg",
        display_name="DBLP-TVCG '15-'17",
        short_name="TVCG '15-'17",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tvcg.json",
    ),
    DatasetSpec(
        key="marseille_fixed",
        display_name="Marseilles '13",
        short_name="Marseilles '13",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "marseille_fixed.json",
    ),
    DatasetSpec(
        key="dblp_tpami_2020",
        display_name="DBLP-TPAMI '13-'20",
        short_name="TPAMI '13-'20",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami_2020.json",
    ),
    DatasetSpec(
        key="vispubdata_2010_2021_lcc",
        display_name="Vispubdata '10-'21 LCC",
        short_name="Vispubdata LCC",
        tier="scale1k",
        path=ROOT / "experiments" / "visnotes_scale_1k_bench_01" / "data" / "vispubdata_2010_2021_lcc.json",
    ),
)

# Component ablation targets: (dataset_key, mode, tau)
ABLATION_TARGETS: tuple[tuple[str, str, float], ...] = (
    ("marseille_fixed", "free", math.inf),
    ("dblp_tvcg", "bounded", 0.25),
    ("vispubdata_2010_2021_lcc", "free", math.inf),
)

# (variant_key, label, overrides_dict)
ABLATION_VARIANTS: tuple[tuple[str, str, dict[str, bool]], ...] = (
    ("full", "Full (Co-Unfolding)", {}),
    ("wo_cluster_detangler", "w/o Cluster Detangler", {"enable_cluster_detangler": False}),
    ("wo_layer_pressure", "w/o Layer-Pressure", {"enable_layer_pressure": False}),
    ("wo_void_potential", "w/o Void Potential", {"enable_void_potential": False}),
    ("wo_elastic_to_rigid", "w/o Elastic-to-Rigid", {"enable_elastic_to_rigid": False}),
    ("wo_canopy_sep", "w/o Canopy Sep", {"enable_canopy_sep": False}),
    ("wo_local_polish", "w/o Local Polish", {"enable_local_polish": False}),
)


def tau_tag(tau: float) -> str:
    if math.isinf(tau):
        return "tauinf"
    return f"tau{int(round(float(tau) * 1000.0)):03d}"


def tau_label(tau: float) -> str:
    if math.isinf(tau):
        return "inf"
    return f"{float(tau):.2f}"


def sanitize_json(obj: Any) -> Any:
    """Recursively convert inf/nan floats to JSON-safe values before writing."""
    if isinstance(obj, float):
        if math.isinf(obj):
            return "inf" if obj > 0 else "-inf"
        if math.isnan(obj):
            return None
        return obj
    if isinstance(obj, dict):
        return {k: sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, np.floating):
        return sanitize_json(float(obj))
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.ndarray):
        return sanitize_json(obj.tolist())
    return obj


def write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json(payload)
    path.write_text(json.dumps(clean, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        fieldnames = list(rows[0].keys()) if rows else []
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def load_verified_case(case_dir: Path, *, require_layout: bool = True) -> dict[str, Any] | None:
    mpath = case_dir / "metrics.json"
    lpath = case_dir / "layout.json"
    if not mpath.is_file():
        return None
    if require_layout and not lpath.is_file():
        return None
    try:
        rec = json.loads(mpath.read_text(encoding="utf-8"))
        if rec.get("verified") is True:
            return rec
    except Exception:
        return None
    return None


def collect_provenance(search_lib: Path, kernel_lib: Path) -> dict[str, Any]:
    git_commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    git_branch = subprocess.check_output(["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=ROOT, text=True).strip()
    dirty_lines = [
        line
        for line in subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).splitlines()
        if line.strip()
    ]
    return {
        "experiment_id": EXPERIMENT_ID,
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "git_branch": git_branch,
        "git_commit": git_commit,
        "git_dirty": bool(dirty_lines),
        "git_dirty_files": dirty_lines,
        "compact_search_library": str(search_lib.relative_to(ROOT).as_posix()) if search_lib.is_relative_to(ROOT) else str(search_lib),
        "compact_search_sha256": sha256(search_lib.read_bytes()).hexdigest() if search_lib.is_file() else None,
        "co_unfold_kernel_library": str(kernel_lib.relative_to(ROOT).as_posix()) if kernel_lib.is_relative_to(ROOT) else str(kernel_lib),
        "co_unfold_kernel_sha256": sha256(kernel_lib.read_bytes()).hexdigest() if kernel_lib.is_file() else None,
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "shapely": shapely.__version__,
            "geos": ".".join(str(x) for x in shapely.geos_version),
            "thread_limits": dict(THREAD_LIMITS),
        },
        "command": sys.argv,
    }


def load_dataset(spec: DatasetSpec) -> dict[str, Any]:
    raw = spec.path.read_bytes()
    data = json.loads(raw.decode("utf-8-sig"))
    overlaps = extract_overlaps_strtree(data)
    indep_overlaps = extract_overlaps_independent(data)
    if tuple(overlaps) != tuple(indep_overlaps):
        raise RuntimeError(f"{spec.key}: STRtree overlaps differ from independent STRtree overlaps.")
    problem = prepare_problem(data, reg=REG, overlaps=overlaps)
    dsatur_layers = initial_coloring(problem, "dsatur")
    k_ref = int(dsatur_layers.max()) + 1 if problem.n > 0 else 1
    delta_vis = canonical_z_step(k_ref)
    edge_sets = [frozenset(e.get("nodes", ())) for e in data.get("hyperedges", ())]
    w0_count = sum(1 for a, b in indep_overlaps if edge_sets[a].isdisjoint(edge_sets[b]))
    faces = sum(1 for e in data.get("hyperedges", ()) if len(e.get("nodes", ())) >= 3)
    omega = len(clique_witness(problem.adjacency, max(1, k_ref))) if problem.n > 0 else 0
    tf_id = evaluate_triple_fairness(
        data, data, mode="bounded", tau=0.0, k_ref=k_ref, delta_vis=delta_vis, require_z_spacing=False,
    )
    return {
        "spec": spec,
        "key": spec.key,
        "display_name": spec.display_name,
        "short_name": spec.short_name,
        "tier": spec.tier,
        "path": str(spec.path.relative_to(ROOT).as_posix()),
        "input_sha256": sha256(raw).hexdigest(),
        "problem_signature": problem.signature,
        "vertex_count": len(data["nodes"]),
        "hyperedge_count": len(data["hyperedges"]),
        "face_count": faces,
        "overlap_count": len(indep_overlaps),
        "nonsharing_overlap_count": w0_count,
        "w0_ratio": (w0_count / len(indep_overlaps)) if indep_overlaps else 0.0,
        "init_omega": omega,
        "k_ref": k_ref,
        "delta_vis": delta_vis,
        "k_pack_before": int(tf_id["k_pack_before"]),
        "canvas_area": float(tf_id["canvas_area"]),
        "s_ref": float(tf_id["s_ref"]),
        "data": data,
        "overlaps": indep_overlaps,
        "problem": problem,
    }


def make_co_unfold_cfg(
    *,
    tau: float,
    t_alt: int,
    z_budget_mid: int,
    z_budget_final: int,
    seed: int,
    search_lib: Path,
    kernel_lib: Path,
    overrides: dict[str, Any] | None = None,
) -> CoUnfoldConfig:
    mode = "free" if math.isinf(tau) else "bounded"
    kwargs: dict[str, Any] = {
        "tau": float(tau),
        "mode": mode,
        "t_alt": int(t_alt),
        "z_budget_mid": int(z_budget_mid),
        "z_budget_final": int(z_budget_final),
        "include_initial_nodes": True,
        "seed": int(seed),
        "backend": "auto",
        "native_library": search_lib,
        "kernel_library": kernel_lib,
    }
    if overrides:
        kwargs.update(overrides)
    return CoUnfoldConfig(**kwargs)


def verify_case_independent(
    ds: dict[str, Any],
    layout: dict[str, Any],
    report: dict[str, Any],
    *,
    case_name: str,
    require_triple_fairness: bool,
    expect_adaptive: bool,
    expect_initial_nodes: bool,
) -> dict[str, Any]:
    """Independent post-hoc audit on layout and report; raises on hard-invariant violation."""
    vis = report["adaptive"]
    tf = report["triple_fairness"]

    if int(vis["overlap_violation_count"]) != 0:
        raise RuntimeError(f"{ds['key']}/{case_name}: overlap_violation_count={vis['overlap_violation_count']}")
    if int(vis["height_order_violation_count"]) != 0:
        raise RuntimeError(f"{ds['key']}/{case_name}: height_order_violation_count={vis['height_order_violation_count']}")
    exp_h = float(max(0, int(vis["num_layers"]) - 1))
    if abs(float(vis["total_height"]) - exp_h) > 1e-8:
        raise RuntimeError(f"{ds['key']}/{case_name}: total_height={vis['total_height']} != {exp_h}")

    zs = layout.get("z_spacing")
    if not isinstance(zs, dict):
        raise RuntimeError(f"{ds['key']}/{case_name}: missing layout['z_spacing']")
    if abs(float(zs.get("z_step_ratio", -1.0)) - float(ds["delta_vis"])) > 1e-12:
        raise RuntimeError(f"{ds['key']}/{case_name}: z_step_ratio mismatch {zs.get('z_step_ratio')} vs {ds['delta_vis']}")
    if int(zs.get("k_ref", -1)) != int(ds["k_ref"]):
        raise RuntimeError(f"{ds['key']}/{case_name}: k_ref mismatch {zs.get('k_ref')} vs {ds['k_ref']}")

    kkt_res = 0.0
    if expect_adaptive:
        if "layer_heights" not in layout or not isinstance(layout["layer_heights"], list):
            raise RuntimeError(f"{ds['key']}/{case_name}: missing layout['layer_heights']")
        kkt_res = float(report["adaptive_z_spacing"]["kkt_max_residual"])
        if kkt_res >= 1e-10:
            raise RuntimeError(f"{ds['key']}/{case_name}: kkt_max_residual={kkt_res} >= 1e-10")

    if expect_initial_nodes:
        init_nodes = layout.get("initial_nodes")
        if not isinstance(init_nodes, list) or len(init_nodes) != len(ds["data"]["nodes"]):
            raise RuntimeError(f"{ds['key']}/{case_name}: missing or mismatched layout['initial_nodes']")

    if require_triple_fairness and not bool(tf["triple_fairness_passed"]):
        raise RuntimeError(f"{ds['key']}/{case_name}: triple_fairness_passed=False: {tf['failure_reasons']}")

    indep_ov = extract_overlaps_independent(layout)
    layers_arr = np.array([int(e["layer"]) for e in layout["hyperedges"]], dtype=np.int64)
    indep_viol = sum(1 for a, b in indep_ov if layers_arr[a] == layers_arr[b])
    if indep_viol != 0:
        raise RuntimeError(f"{ds['key']}/{case_name}: independent STRtree overlap violations={indep_viol}")

    if not bool(report.get("verified", False)):
        raise RuntimeError(f"{ds['key']}/{case_name}: report['verified'] is False")

    return {
        "independent_overlap_violations": int(indep_viol),
        "independent_overlaps": len(indep_ov),
        "kkt_max_residual": float(kkt_res),
        "triple_fairness_passed": bool(tf["triple_fairness_passed"]),
        "triple_fairness_failure_reasons": list(tf.get("failure_reasons", [])),
        "audit_passed": True,
    }


def run_greedy_firstfit(ds: dict[str, Any], search_lib: Path) -> tuple[dict[str, Any], dict[str, Any]]:
    t0 = time.perf_counter()
    cfg = Config(
        method="greedy-input",
        objective="hybrid",
        alpha=0.25,
        gamma=0.25,
        z_align=False,
        optimize_free_edges=False,
        z_step_ratio=ds["delta_vis"],
        reg=REG,
    )
    out, rep = solve(ds["data"], cfg, overlaps=ds["overlaps"], backend="native", native_library=search_lib)
    out_meta = dict(out)
    out_meta["z_spacing"] = {
        "mode": "uniform",
        "z_step_ratio": float(ds["delta_vis"]),
        "k_ref": int(ds["k_ref"]),
    }
    indep_ov = extract_overlaps_independent(out_meta)
    vis = evaluate_visibility(out_meta, z_step_ratio=ds["delta_vis"], overlaps=indep_ov)
    zsw = evaluate_z_slice_window_visibility(out_meta, z_step_ratio=ds["delta_vis"], window_size=DEFAULT_SLICE_WINDOW)
    tf = evaluate_triple_fairness(
        ds["data"], out_meta, mode="bounded", tau=0.0, k_ref=ds["k_ref"], delta_vis=ds["delta_vis"], require_z_spacing=True,
    )
    report = {
        "method": "greedy_firstfit",
        "mode": "bounded",
        "verified": bool(vis["overlap_violation_count"] == 0 and vis["height_order_violation_count"] == 0 and tf["triple_fairness_passed"]),
        "z_verified": bool(vis["overlap_violation_count"] == 0 and vis["height_order_violation_count"] == 0),
        "k_ref": int(ds["k_ref"]),
        "delta_vis": float(ds["delta_vis"]),
        "tau": 0.0,
        "tau_is_inf": False,
        "omega": int(ds["init_omega"]),
        "total_overlaps": len(indep_ov),
        "nonsharing_overlaps": int(ds["nonsharing_overlap_count"]),
        "uniform": vis,
        "adaptive": vis,
        "z_slice_uniform": {k: v for k, v in zsw.items() if k != "windows"},
        "z_slice_adaptive": {k: v for k, v in zsw.items() if k != "windows"},
        "triple_fairness": tf,
        "total_elapsed_seconds": float(time.perf_counter() - t0),
        "solver_iterations": int(rep.get("iterations", 0)),
    }
    return out_meta, report


def run_legacy_4dir(
    ds: dict[str, Any],
    *,
    budget: int,
    seed: int,
    search_lib: Path,
) -> tuple[dict[str, Any], dict[str, Any]]:
    t0 = time.perf_counter()
    cfg = Config(
        method="anneal",
        objective="hybrid",
        alpha=0.25,
        gamma=0.25,
        proj_weight=1.0,
        proj_mode="4dir",
        canopy_weight=0.0,
        z_step_ratio=ds["delta_vis"],
        guided_prob=0.0,
        max_iterations=int(budget),
        seed=int(seed),
        layer_cap=int(ds["k_ref"]),
        reg=REG,
    )
    out, rep = solve(ds["data"], cfg, overlaps=ds["overlaps"], backend="native", native_library=search_lib)
    out_meta = dict(out)
    out_meta["z_spacing"] = {
        "mode": "uniform",
        "z_step_ratio": float(ds["delta_vis"]),
        "k_ref": int(ds["k_ref"]),
    }
    indep_ov = extract_overlaps_independent(out_meta)
    vis = evaluate_visibility(out_meta, z_step_ratio=ds["delta_vis"], overlaps=indep_ov)
    zsw = evaluate_z_slice_window_visibility(out_meta, z_step_ratio=ds["delta_vis"], window_size=DEFAULT_SLICE_WINDOW)
    tf = evaluate_triple_fairness(
        ds["data"], out_meta, mode="bounded", tau=0.0, k_ref=ds["k_ref"], delta_vis=ds["delta_vis"], require_z_spacing=True,
    )
    report = {
        "method": "legacy_4dir",
        "mode": "bounded",
        "verified": bool(vis["overlap_violation_count"] == 0 and vis["height_order_violation_count"] == 0 and tf["triple_fairness_passed"]),
        "z_verified": bool(vis["overlap_violation_count"] == 0 and vis["height_order_violation_count"] == 0),
        "k_ref": int(ds["k_ref"]),
        "delta_vis": float(ds["delta_vis"]),
        "tau": 0.0,
        "tau_is_inf": False,
        "omega": int(ds["init_omega"]),
        "total_overlaps": len(indep_ov),
        "nonsharing_overlaps": int(ds["nonsharing_overlap_count"]),
        "uniform": vis,
        "adaptive": vis,
        "z_slice_uniform": {k: v for k, v in zsw.items() if k != "windows"},
        "z_slice_adaptive": {k: v for k, v in zsw.items() if k != "windows"},
        "triple_fairness": tf,
        "total_elapsed_seconds": float(time.perf_counter() - t0),
        "solver_iterations": int(rep.get("iterations", 0)),
    }
    return out_meta, report


def build_metrics_record(
    ds: dict[str, Any],
    *,
    method: str,
    case_tag: str,
    seed: int | None,
    tau_val: float,
    report: dict[str, Any],
    audit: dict[str, Any],
    provenance: dict[str, Any],
    extra: dict[str, Any] | None = None,
) -> dict[str, Any]:
    vis_a = report["adaptive"]
    vis_u = report["uniform"]
    zsw_a = report["z_slice_adaptive"]
    tf = report["triple_fairness"]
    is_inf = math.isinf(tau_val)
    src_tau_inf = bool(report.get("active_source_tau_is_inf", is_inf))
    src_tau_raw = report.get("active_source_tau", None if is_inf else float(tau_val))
    src_tau_str = "inf" if src_tau_inf else f"{float(src_tau_raw):.2f}"

    rec: dict[str, Any] = {
        "dataset": ds["key"],
        "display_name": ds["display_name"],
        "tier": ds["tier"],
        "method": method,
        "case_tag": case_tag,
        "mode": str(report.get("mode", "free" if is_inf else "bounded")),
        "seed": seed,
        "tau": "inf" if is_inf else float(tau_val),
        "tau_label": tau_label(tau_val),
        "tau_is_inf": is_inf,
        "active_source_tau": src_tau_str,
        "stage_branch": str(report.get("stage_branch", "")),
        "k_ref": int(ds["k_ref"]),
        "delta_vis": float(ds["delta_vis"]),
        "input_sha256": ds["input_sha256"],
        "git_commit": provenance["git_commit"],
        "git_dirty": provenance["git_dirty"],
        "verified": bool(report["verified"] and audit["audit_passed"]),
        "z_verified": bool(report.get("z_verified", True)),
        "init_omega": int(ds["init_omega"]),
        "omega": int(report["omega"]),
        "used_layers": int(vis_a["used_layer_count"]),
        "num_layers": int(vis_a["num_layers"]),
        "total_height": float(vis_a["total_height"]),
        "total_overlaps": int(report["total_overlaps"]),
        "init_total_overlaps": int(ds["overlap_count"]),
        "nonsharing_overlaps": int(report["nonsharing_overlaps"]),
        "init_nonsharing_overlaps": int(ds["nonsharing_overlap_count"]),
        "overlap_violations": int(vis_a["overlap_violation_count"]),
        "height_order_violations": int(vis_a["height_order_violation_count"]),
        "mvar": float(vis_a["mvar"]),
        "mvar_uniform": float(vis_u["mvar"]),
        "mvar_worst": float(vis_a["mvar_worst"]),
        "mvar_aw": float(vis_a["mvar_area_weighted"]),
        "cvr80": float(vis_a["cvr80"]),
        "cvr80_worst": float(vis_a["cvr80_worst"]),
        "sop50": int(vis_a["sop50"]),
        "sop50_ratio": float(vis_a["sop50_ratio"]),
        "sop50_worst": int(vis_a["sop50_worst"]),
        "sop50_worst_ratio": float(vis_a["sop50_worst_ratio"]),
        "mvar_w5": float(zsw_a["mvar_w"]),
        "mvar_w5_worst": float(zsw_a.get("mvar_w_worst", zsw_a["mvar_w"])),
        "cvr80_w5": float(zsw_a["cvr80_w"]),
        "penetrations": int(vis_a["penetration_count"]),
        "b_phys": float(vis_a["b_phys"]),
        "b_phys_uniform": float(vis_u["b_phys"]),
        # Triple Fairness & geometry metrics (§4.2-3)
        "triple_fairness_passed": bool(tf["triple_fairness_passed"]),
        "invariant1_passed": bool(tf["invariant1_passed"]),
        "invariant2_passed": bool(tf["invariant2_passed"]),
        "invariant3_passed": bool(tf["invariant3_passed"]),
        "tf_failure_reasons": "; ".join(tf.get("failure_reasons", [])),
        "span_ratio": float(tf["span_ratio"]),
        "canvas_violation_count": int(tf["canvas_violation_count"]),
        "self_intersection_count": int(tf["self_intersection_count"]),
        "orientation_flip_count": int(tf["orientation_flip_count"]),
        "min_node_distance_violations": int(tf["min_node_distance_violations"]),
        "total_area_ratio": float(tf["total_area_ratio"]),
        "median_area_ratio": float(tf["median_area_ratio"]),
        "area_ratio_min": float(tf["area_ratio_min"]),
        "area_ratio_max": float(tf["area_ratio_max"]),
        "min_equiv_radius_ratio": float(tf["min_equiv_radius_ratio"]),
        "k_pack_before": int(tf["k_pack_before"]),
        "k_pack_after": int(tf["k_pack_after"]),
        "reg_before_mean": float(tf["regularity_ratio_before_mean"]),
        "reg_after_mean": float(tf["regularity_ratio_after_mean"]),
        "hull_before_mean": float(tf["hull_deficit_before_mean"]),
        "hull_after_mean": float(tf["hull_deficit_after_mean"]),
        # Mental map metrics
        "max_disp": float(tf["max_disp_norm"]),
        "rms_disp": float(tf["rms_disp_norm"]),
        "p95_disp": float(tf["p95_disp_norm"]),
        "moved_ratio": float(tf["moved_node_ratio"]),
        "knn_pres": float(tf["knn_preservation"]),
        # Solver / runtime metadata
        "kkt_max_residual": float(audit["kkt_max_residual"]),
        "elapsed_sec": float(report["total_elapsed_seconds"]),
        "stage_elapsed_sec": float(report.get("stage_elapsed_seconds", report["total_elapsed_seconds"])),
        "ablation_flags": report.get("ablation_flags"),
        "qu2022_status": report.get("qu2022_status"),
        "audit": audit,
    }
    if extra:
        rec.update(extra)
    return rec


def flatten_row(rec: dict[str, Any], extra_cols: dict[str, Any] | None = None) -> dict[str, Any]:
    row = {
        "dataset": rec["dataset"],
        "display_name": rec["display_name"],
        "tier": rec["tier"],
        "method": rec["method"],
        "case_tag": rec["case_tag"],
        "mode": rec["mode"],
        "seed": "" if rec["seed"] is None else int(rec["seed"]),
        "tau": rec["tau_label"],
        "active_source_tau": rec["active_source_tau"],
        "stage_branch": rec["stage_branch"],
        "k_ref": int(rec["k_ref"]),
        "delta_vis": float(rec["delta_vis"]),
        "verified": bool(rec["verified"]),
        "triple_fairness_passed": bool(rec["triple_fairness_passed"]),
        "tf_failure_reasons": rec["tf_failure_reasons"],
        "init_omega": int(rec["init_omega"]),
        "omega": int(rec["omega"]),
        "used_layers": int(rec["used_layers"]),
        "k_pack_before": int(rec["k_pack_before"]),
        "k_pack_after": int(rec["k_pack_after"]),
        "init_total_overlaps": int(rec["init_total_overlaps"]),
        "total_overlaps": int(rec["total_overlaps"]),
        "init_nonsharing_overlaps": int(rec["init_nonsharing_overlaps"]),
        "nonsharing_overlaps": int(rec["nonsharing_overlaps"]),
        "overlap_violations": int(rec["overlap_violations"]),
        "mvar": float(rec["mvar"]),
        "mvar_uniform": float(rec["mvar_uniform"]),
        "mvar_worst": float(rec["mvar_worst"]),
        "mvar_aw": float(rec["mvar_aw"]),
        "cvr80": float(rec["cvr80"]),
        "cvr80_worst": float(rec["cvr80_worst"]),
        "sop50": int(rec["sop50"]),
        "sop50_ratio": float(rec["sop50_ratio"]),
        "sop50_worst": int(rec["sop50_worst"]),
        "mvar_w5": float(rec["mvar_w5"]),
        "cvr80_w5": float(rec["cvr80_w5"]),
        "penetrations": int(rec["penetrations"]),
        "b_phys": float(rec["b_phys"]),
        "b_phys_uniform": float(rec["b_phys_uniform"]),
        "span_ratio": float(rec["span_ratio"]),
        "total_area_ratio": float(rec["total_area_ratio"]),
        "median_area_ratio": float(rec["median_area_ratio"]),
        "area_ratio_min": float(rec["area_ratio_min"]),
        "area_ratio_max": float(rec["area_ratio_max"]),
        "min_equiv_radius_ratio": float(rec["min_equiv_radius_ratio"]),
        "reg_before_mean": float(rec["reg_before_mean"]),
        "reg_after_mean": float(rec["reg_after_mean"]),
        "hull_before_mean": float(rec["hull_before_mean"]),
        "hull_after_mean": float(rec["hull_after_mean"]),
        "max_disp": float(rec["max_disp"]),
        "rms_disp": float(rec["rms_disp"]),
        "p95_disp": float(rec["p95_disp"]),
        "moved_ratio": float(rec["moved_ratio"]),
        "knn_pres": float(rec["knn_pres"]),
        "kkt_max_residual": float(rec["kkt_max_residual"]),
        "elapsed_sec": float(rec["elapsed_sec"]),
        "stage_elapsed_sec": float(rec["stage_elapsed_sec"]),
    }
    if extra_cols:
        row.update(extra_cols)
    return row


def check_monotonic_pareto(recs_by_tau: dict[str, dict[str, Any]]) -> dict[str, Any]:
    ordered_labels = [tau_label(t) for t in PARETO_TAUS if tau_label(t) in recs_by_tau]
    ordered = [recs_by_tau[lbl] for lbl in ordered_labels]
    violations: list[str] = []
    for i in range(1, len(ordered)):
        prev = ordered[i - 1]
        cur = ordered[i]
        if int(cur["used_layers"]) > int(prev["used_layers"]):
            violations.append(
                f"tau={cur['tau_label']}: K increased {prev['used_layers']} -> {cur['used_layers']}"
            )
    return {
        "passed": len(violations) == 0,
        "violations": violations,
        "taus": ordered_labels,
        "k_trajectory": [int(r["used_layers"]) for r in ordered],
        "omega_trajectory": [int(r["omega"]) for r in ordered],
        "mvar_trajectory": [round(float(r["mvar"]), 5) for r in ordered],
        "cvr80_trajectory": [round(float(r["cvr80"]), 5) for r in ordered],
        "max_disp_trajectory": [round(float(r["max_disp"]), 4) for r in ordered],
        "active_source_taus": [str(r["active_source_tau"]) for r in ordered],
    }


def evaluate_enhanced_gate(
    pareto_proposed: dict[str, dict[str, dict[str, Any]]],
    pareto_blind: dict[str, dict[str, dict[str, Any]]],
    monotonic_checks: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Evaluate research_plan_revision.md Rev. 3 §5.2 Enhanced Go/No-Go Gate."""
    checks: dict[str, Any] = {}

    # 1. Marseilles '13: Free K <= 18 (-47%+), MVAR & CVR80 +12pt vs FixedXY, Bounded(0.25) multi-layer compression
    if "marseille_fixed" in pareto_proposed:
        p = pareto_proposed["marseille_fixed"]
        b = pareto_blind["marseille_fixed"]
        fix = p["0.00"]
        bnd = p["0.25"]
        fre = p["inf"]
        bfre = b["inf"]
        bbnd = b["0.25"]
        dmvar_fre = float(fre["mvar"]) - float(fix["mvar"])
        dcvr_fre = float(fre["cvr80"]) - float(fix["cvr80"])
        k_red_pct = (int(fix["used_layers"]) - int(fre["used_layers"])) / max(1, int(fix["used_layers"]))
        checks["marseille_fixed"] = {
            "k_fixed": int(fix["used_layers"]),
            "k_bounded_025": int(bnd["used_layers"]),
            "k_free": int(fre["used_layers"]),
            "k_blind_025": int(bbnd["used_layers"]),
            "k_blind_free": int(bfre["used_layers"]),
            "k_reduction_free_pct": float(k_red_pct),
            "target_k_le_18_passed": bool(int(fre["used_layers"]) <= 18),
            "delta_mvar_free": float(dmvar_fre),
            "delta_cvr80_free": float(dcvr_fre),
            "target_vis_gain_12pt_mvar": bool(dmvar_fre >= 0.12),
            "target_vis_gain_12pt_cvr80": bool(dcvr_fre >= 0.12),
            "bounded_025_multilayer_passed": bool(int(fix["used_layers"]) - int(bnd["used_layers"]) >= 3),
            "beats_blind_free_k": bool(int(fre["used_layers"]) < int(bfre["used_layers"])),
            "beats_blind_free_mvar": bool(float(fre["mvar"]) > float(bfre["mvar"])),
            "blind_free_max_disp": float(bfre["max_disp"]),
            "proposed_free_max_disp": float(fre["max_disp"]),
        }

    # 2. DBLP-TVCG '15-'17: target K <= 7 (-30%+), MVAR/CVR80/P simultaneous gains
    if "dblp_tvcg" in pareto_proposed:
        p = pareto_proposed["dblp_tvcg"]
        b = pareto_blind["dblp_tvcg"]
        fix = p["0.00"]
        bnd = p["0.25"]
        fre = p["inf"]
        bfre = b["inf"]
        k_red_pct = (int(fix["used_layers"]) - int(fre["used_layers"])) / max(1, int(fix["used_layers"]))
        checks["dblp_tvcg"] = {
            "k_fixed": int(fix["used_layers"]),
            "k_bounded_025": int(bnd["used_layers"]),
            "k_free": int(fre["used_layers"]),
            "k_blind_free": int(bfre["used_layers"]),
            "k_reduction_free_pct": float(k_red_pct),
            "target_k_le_7_passed": bool(int(fre["used_layers"]) <= 7),
            "delta_mvar_free": float(fre["mvar"]) - float(fix["mvar"]),
            "delta_cvr80_free": float(fre["cvr80"]) - float(fix["cvr80"]),
            "delta_penetrations_free": int(fix["penetrations"]) - int(fre["penetrations"]),
            "beats_blind_free_k": bool(int(fre["used_layers"]) < int(bfre["used_layers"])),
            "blind_free_max_disp": float(bfre["max_disp"]),
            "proposed_free_max_disp": float(fre["max_disp"]),
        }

    # 3. Large-scale dense: Vispubdata (K_0=38) & DBLP-TPAMI '13-'20 (K_0=46)
    for ds_key in ("dblp_tpami_2020", "vispubdata_2010_2021_lcc"):
        if ds_key in pareto_proposed:
            p = pareto_proposed[ds_key]
            b = pareto_blind[ds_key]
            fix = p["0.00"]
            bnd = p["0.25"]
            fre = p["inf"]
            bfre = b["inf"]
            k_red_pct = (int(fix["used_layers"]) - int(fre["used_layers"])) / max(1, int(fix["used_layers"]))
            checks[ds_key] = {
                "k_fixed": int(fix["used_layers"]),
                "k_bounded_025": int(bnd["used_layers"]),
                "k_free": int(fre["used_layers"]),
                "k_blind_free": int(bfre["used_layers"]),
                "k_pack_before": int(fix["k_pack_before"]),
                "k_pack_after_free": int(fre["k_pack_after"]),
                "k_reduction_free_pct": float(k_red_pct),
                "target_15pct_compression_passed": bool(k_red_pct >= 0.15),
                "delta_mvar_free": float(fre["mvar"]) - float(fix["mvar"]),
                "delta_mvar_w5_free": float(fre["mvar_w5"]) - float(fix["mvar_w5"]),
                "delta_penetrations_free": int(fix["penetrations"]) - int(fre["penetrations"]),
                "delta_b_phys_free": float(fix["b_phys"]) - float(fre["b_phys"]),
                "beats_blind_free_k": bool(int(fre["used_layers"]) < int(bfre["used_layers"])),
                "blind_free_max_disp": float(bfre["max_disp"]),
                "proposed_free_max_disp": float(fre["max_disp"]),
                "stage_elapsed_free_sec": float(fre["stage_elapsed_sec"]),
                "runtime_under_5min": bool(float(fre["stage_elapsed_sec"]) <= 300.0),
            }

    all_mono = all(v["passed"] for v in monotonic_checks.values())
    all_blind_nontrivial = all(
        float(pareto_blind[k]["inf"]["max_disp"]) >= 0.005
        for k in pareto_blind
        if "inf" in pareto_blind[k]
    )
    all_beat_blind_k = all(
        int(pareto_proposed[k]["inf"]["used_layers"]) < int(pareto_blind[k]["inf"]["used_layers"])
        for k in pareto_proposed
        if k in pareto_blind and "inf" in pareto_proposed[k] and "inf" in pareto_blind[k]
    )

    return {
        "evaluated_utc": datetime.now(timezone.utc).isoformat(),
        "all_monotonic_pareto_passed": all_mono,
        "monotonic_checks": monotonic_checks,
        "all_blind_nontrivial_motion": all_blind_nontrivial,
        "all_datasets_beat_blind_free_on_k": all_beat_blind_k,
        "per_dataset_gate1": checks,
        "gate2_visual_check_status": "pending_visual_reporter",
        "gate3_regime_and_runtime_logged": True,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Phase 2 Pilot Runner (visnotes_co_unfolding_pilot_01).")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--z-budget-mid", type=int, default=3000)
    parser.add_argument("--z-budget-final", type=int, default=8000)
    parser.add_argument("--t-alt", type=int, default=2)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--datasets", nargs="*", default=None, help="Optional subset of dataset keys.")
    parser.add_argument("--skip-ablation", action="store_true", help="Skip component ablation (debug only).")
    parser.add_argument("--resume", action="store_true", help="Reuse verified metrics.json + layout.json when present.")
    parser.add_argument("--allow-dirty", action="store_true", help="Allow git_dirty=true (smoke/debug only).")
    parser.add_argument("--native-library", type=Path, default=DEFAULT_LIBRARY)
    parser.add_argument("--kernel-library", type=Path, default=DEFAULT_KERNEL_LIBRARY)
    args = parser.parse_args(argv)

    search_lib = args.native_library.resolve(strict=True)
    kernel_lib = args.kernel_library.resolve(strict=True)
    provenance = collect_provenance(search_lib, kernel_lib)
    if provenance["git_dirty"] and not args.allow_dirty:
        print(
            f"ERROR: git working tree is dirty ({len(provenance['git_dirty_files'])} files: {provenance['git_dirty_files'][:5]}). "
            "Commit first via @verifier before definitive pilot run (or pass --allow-dirty for debug).",
            file=sys.stderr,
        )
        return 2

    out_dir: Path = args.out_dir
    cases_dir = out_dir / "cases"
    out_dir.mkdir(parents=True, exist_ok=True)

    selected_keys = set(args.datasets) if args.datasets else {s.key for s in DATASET_SPECS}
    specs = [s for s in DATASET_SPECS if s.key in selected_keys]
    datasets = {s.key: load_dataset(s) for s in specs}

    started_wall = time.perf_counter()
    print(
        f"=== {EXPERIMENT_ID} | commit={provenance['git_commit'][:10]} dirty={provenance['git_dirty']} "
        f"| datasets={[s.key for s in specs]} | t_alt={args.t_alt} Z_mid={args.z_budget_mid} "
        f"Z_final={args.z_budget_final} seed={args.seed} ===",
        flush=True,
    )

    manifest: dict[str, Any] = {
        "experiment_id": EXPERIMENT_ID,
        "provenance": provenance,
        "budget_policy": {
            "seed": int(args.seed),
            "t_alt": int(args.t_alt),
            "z_budget_mid": int(args.z_budget_mid),
            "z_budget_final": int(args.z_budget_final),
            "pareto_taus": [tau_label(t) for t in PARETO_TAUS],
            "blind_taus": [tau_label(t) for t in BLIND_TAUS],
            "ablation_targets": [
                {"dataset": d, "mode": m, "tau": tau_label(t)}
                for d, m, t in ABLATION_TARGETS
                if d in selected_keys
            ],
            "ablation_variants": [v[0] for v in ABLATION_VARIANTS],
            "fairness_policy": (
                "All methods share dataset-fixed WYSIWYG canonical_z_step(K_ref), unified z_budget_final, "
                "and single-threaded BLAS. Blind-XY-Unfold uses the exact same sparse C++17 CoUnfoldKernel, "
                "same soft barriers, same frozen_mask, same Elastic-to-Rigid schedule, same t_alt, and same "
                "tau/canvas as Proposed. Qu2022-Style-Reg is recorded transparently as the XY-Z paradox contrast."
            ),
        },
        "datasets": {
            k: {
                "display_name": d["display_name"],
                "short_name": d["short_name"],
                "tier": d["tier"],
                "path": d["path"],
                "input_sha256": d["input_sha256"],
                "problem_signature": d["problem_signature"],
                "vertex_count": d["vertex_count"],
                "hyperedge_count": d["hyperedge_count"],
                "face_count": d["face_count"],
                "overlap_count": d["overlap_count"],
                "nonsharing_overlap_count": d["nonsharing_overlap_count"],
                "w0_ratio": d["w0_ratio"],
                "init_omega": d["init_omega"],
                "k_ref": d["k_ref"],
                "delta_vis": d["delta_vis"],
                "k_pack_before": d["k_pack_before"],
                "canvas_area": d["canvas_area"],
                "s_ref": d["s_ref"],
            }
            for k, d in datasets.items()
        },
    }
    write_json(out_dir / "manifest.json", manifest)

    all_records: list[dict[str, Any]] = []
    pareto_proposed: dict[str, dict[str, dict[str, Any]]] = {}
    pareto_blind: dict[str, dict[str, dict[str, Any]]] = {}
    monotonic_checks: dict[str, dict[str, Any]] = {}
    baselines_by_ds: dict[str, dict[str, dict[str, Any]]] = {}

    pareto_csv_rows: list[dict[str, Any]] = []
    pilot_summary_rows: list[dict[str, Any]] = []
    ablation_csv_rows: list[dict[str, Any]] = []
    ablation_summary: dict[str, Any] = {}

    # ======================================================================
    # PART 1 & 2: Baselines + 6-Point Continuous Pareto + Non-Strawman Blind-XY-Unfold
    # ======================================================================
    for spec in specs:
        ds_key = spec.key
        ds = datasets[ds_key]
        baselines_by_ds[ds_key] = {}
        pareto_proposed[ds_key] = {}
        pareto_blind[ds_key] = {}

        print(
            f"\n==================== [{ds_key}] {ds['display_name']} | "
            f"|V|={ds['vertex_count']}, |E|={ds['hyperedge_count']} (faces={ds['face_count']}), "
            f"|C|={ds['overlap_count']}, W0={ds['w0_ratio']*100:.1f}%, omega={ds['init_omega']}, "
            f"K_ref={ds['k_ref']}, K_pack={ds['k_pack_before']}, delta={ds['delta_vis']:.4f} ====================",
            flush=True,
        )

        # 1a. Greedy-FirstFit (det)
        g_dir = cases_dir / ds_key / "greedy_firstfit" / "det"
        g_rec = load_verified_case(g_dir) if args.resume else None
        if g_rec is None:
            g_lay, g_rep = run_greedy_firstfit(ds, search_lib)
            g_aud = verify_case_independent(
                ds, g_lay, g_rep,
                case_name="greedy_firstfit",
                require_triple_fairness=True,
                expect_adaptive=False,
                expect_initial_nodes=False,
            )
            g_rec = build_metrics_record(
                ds, method="greedy_firstfit", case_tag="greedy_firstfit", seed=None, tau_val=0.0,
                report=g_rep, audit=g_aud, provenance=provenance, extra={"group": "baseline"},
            )
            write_json(g_dir / "layout.json", g_lay)
            write_json(g_dir / "metrics.json", g_rec)
        baselines_by_ds[ds_key]["greedy_firstfit"] = g_rec
        all_records.append(g_rec)
        print(
            f"  Greedy-FirstFit      : K={g_rec['used_layers']:2d} MVAR={g_rec['mvar']:.4f} "
            f"CVR80={g_rec['cvr80']:.4f} SOP50={g_rec['sop50']:3d} MVARw5={g_rec['mvar_w5']:.4f} "
            f"P={g_rec['penetrations']:4d} B={g_rec['b_phys']:6.1f} ({g_rec['elapsed_sec']:.1f}s)",
            flush=True,
        )

        # 1b. Legacy-4Dir
        l_dir = cases_dir / ds_key / "legacy_4dir" / f"seed-{args.seed}"
        l_rec = load_verified_case(l_dir) if args.resume else None
        if l_rec is None:
            l_lay, l_rep = run_legacy_4dir(ds, budget=args.z_budget_final, seed=args.seed, search_lib=search_lib)
            l_aud = verify_case_independent(
                ds, l_lay, l_rep,
                case_name="legacy_4dir",
                require_triple_fairness=True,
                expect_adaptive=False,
                expect_initial_nodes=False,
            )
            l_rec = build_metrics_record(
                ds, method="legacy_4dir", case_tag="legacy_4dir", seed=args.seed, tau_val=0.0,
                report=l_rep, audit=l_aud, provenance=provenance, extra={"group": "baseline"},
            )
            write_json(l_dir / "layout.json", l_lay)
            write_json(l_dir / "metrics.json", l_rec)
        baselines_by_ds[ds_key]["legacy_4dir"] = l_rec
        all_records.append(l_rec)
        print(
            f"  Legacy-4Dir          : K={l_rec['used_layers']:2d} MVAR={l_rec['mvar']:.4f} "
            f"CVR80={l_rec['cvr80']:.4f} SOP50={l_rec['sop50']:3d} MVARw5={l_rec['mvar_w5']:.4f} "
            f"P={l_rec['penetrations']:4d} B={l_rec['b_phys']:6.1f} ({l_rec['elapsed_sec']:.1f}s)",
            flush=True,
        )

        # 1c. Qu2022-Style-Reg (XY-Z Paradox contrast — triple_fairness violations recorded transparently)
        q_dir = cases_dir / ds_key / "qu2022_style_reg" / f"seed-{args.seed}"
        q_rec = load_verified_case(q_dir) if args.resume else None
        if q_rec is None:
            q_cfg = make_co_unfold_cfg(
                tau=math.inf,
                t_alt=args.t_alt,
                z_budget_mid=args.z_budget_mid,
                z_budget_final=args.z_budget_final,
                seed=args.seed,
                search_lib=search_lib,
                kernel_lib=kernel_lib,
            )
            q_lay, q_rep = solve_qu2022_style_reg(ds["data"], q_cfg, k_ref=ds["k_ref"], delta_vis=ds["delta_vis"])
            q_aud = verify_case_independent(
                ds, q_lay, q_rep,
                case_name="qu2022_style_reg",
                require_triple_fairness=False,
                expect_adaptive=True,
                expect_initial_nodes=True,
            )
            q_rec = build_metrics_record(
                ds, method="qu2022_style_reg", case_tag="qu2022_style_reg", seed=args.seed, tau_val=math.inf,
                report=q_rep, audit=q_aud, provenance=provenance, extra={"group": "paradox_contrast"},
            )
            write_json(q_dir / "layout.json", q_lay)
            write_json(q_dir / "metrics.json", q_rec)
        baselines_by_ds[ds_key]["qu2022_style_reg"] = q_rec
        all_records.append(q_rec)
        print(
            f"  Qu2022-Style-Reg     : om={q_rec['omega']:2d} K={q_rec['used_layers']:2d} |C|={q_rec['total_overlaps']:5d} "
            f"MVAR={q_rec['mvar']:.4f} CVR80={q_rec['cvr80']:.4f} P={q_rec['penetrations']:4d} "
            f"span={q_rec['span_ratio']:.2f} totA={q_rec['total_area_ratio']:.2f} TF={q_rec['triple_fairness_passed']} "
            f"({q_rec['elapsed_sec']:.1f}s) [{q_rec['tf_failure_reasons']}]",
            flush=True,
        )

        # 2. 6-point staged continuous Pareto sweep (Proposed)
        need_sweep = False
        if args.resume:
            for t in PARETO_TAUS:
                cdir = cases_dir / ds_key / f"proposed_{tau_tag(t)}" / f"seed-{args.seed}"
                rec = load_verified_case(cdir)
                if rec is None:
                    need_sweep = True
                    break
                pareto_proposed[ds_key][tau_label(t)] = rec
        else:
            need_sweep = True

        if need_sweep:
            pareto_proposed[ds_key].clear()
            sw_cfg = make_co_unfold_cfg(
                tau=math.inf,
                t_alt=args.t_alt,
                z_budget_mid=args.z_budget_mid,
                z_budget_final=args.z_budget_final,
                seed=args.seed,
                search_lib=search_lib,
                kernel_lib=kernel_lib,
            )
            sw_results = run_staged_co_unfolding_sweep(
                ds["data"],
                taus=PARETO_TAUS,
                cfg=sw_cfg,
                k_ref=ds["k_ref"],
                delta_vis=ds["delta_vis"],
            )
            for t_val, lay, rep in sw_results:
                t_lbl = tau_label(t_val)
                c_tag = f"proposed_{tau_tag(t_val)}"
                m_name = "proposed_fixed_xy" if t_val == 0.0 else (
                    "proposed_co_unfold_free" if math.isinf(t_val) else "proposed_co_unfold_bounded"
                )
                aud = verify_case_independent(
                    ds, lay, rep,
                    case_name=c_tag,
                    require_triple_fairness=True,
                    expect_adaptive=True,
                    expect_initial_nodes=True,
                )
                rec = build_metrics_record(
                    ds, method=m_name, case_tag=c_tag, seed=args.seed, tau_val=t_val,
                    report=rep, audit=aud, provenance=provenance, extra={"group": "pareto_proposed"},
                )
                cdir = cases_dir / ds_key / c_tag / f"seed-{args.seed}"
                write_json(cdir / "layout.json", lay)
                write_json(cdir / "metrics.json", rec)
                pareto_proposed[ds_key][t_lbl] = rec

        mono = check_monotonic_pareto(pareto_proposed[ds_key])
        monotonic_checks[ds_key] = mono
        for t in PARETO_TAUS:
            r = pareto_proposed[ds_key][tau_label(t)]
            all_records.append(r)
            pareto_csv_rows.append(
                flatten_row(r, {"pareto_group": "proposed", "monotonic_passed": mono["passed"]})
            )
            print(
                f"  Proposed tau={r['tau_label']:>4s} (src={r['active_source_tau']:>4s}): "
                f"om={r['omega']:2d} K={r['used_layers']:2d} W0={r['nonsharing_overlaps']:5d} "
                f"MVAR={r['mvar']:.4f} CVR80={r['cvr80']:.4f} SOP50={r['sop50']:3d} "
                f"MVARw5={r['mvar_w5']:.4f} P={r['penetrations']:4d} B={r['b_phys']:6.1f} "
                f"maxD={r['max_disp']:.4f} rmsD={r['rms_disp']:.4f} medA={r['median_area_ratio']:.2f} "
                f"totA={r['total_area_ratio']:.2f} Kpk={r['k_pack_after']:2d} ({r['stage_elapsed_sec']:.1f}s)",
                flush=True,
            )
        print(
            f"  Monotonic check: passed={mono['passed']} K={mono['k_trajectory']} violations={mono['violations']}",
            flush=True,
        )

        # 3. Non-strawman controlled Blind-XY-Unfold at matching taus
        for t in BLIND_TAUS:
            t_lbl = tau_label(t)
            c_tag = f"blind_{tau_tag(t)}"
            b_dir = cases_dir / ds_key / c_tag / f"seed-{args.seed}"
            b_rec = load_verified_case(b_dir) if args.resume else None
            if b_rec is None:
                b_cfg = make_co_unfold_cfg(
                    tau=t,
                    t_alt=args.t_alt,
                    z_budget_mid=args.z_budget_mid,
                    z_budget_final=args.z_budget_final,
                    seed=args.seed,
                    search_lib=search_lib,
                    kernel_lib=kernel_lib,
                )
                b_lay, b_rep = solve_blind_xy_unfold(
                    ds["data"], b_cfg, k_ref=ds["k_ref"], delta_vis=ds["delta_vis"],
                )
                b_aud = verify_case_independent(
                    ds, b_lay, b_rep,
                    case_name=c_tag,
                    require_triple_fairness=True,
                    expect_adaptive=True,
                    expect_initial_nodes=True,
                )
                b_rec = build_metrics_record(
                    ds,
                    method=f"blind_xy_unfold_{'free' if math.isinf(t) else 'bounded'}",
                    case_tag=c_tag,
                    seed=args.seed,
                    tau_val=t,
                    report=b_rep,
                    audit=b_aud,
                    provenance=provenance,
                    extra={"group": "pareto_blind"},
                )
                write_json(b_dir / "layout.json", b_lay)
                write_json(b_dir / "metrics.json", b_rec)
            pareto_blind[ds_key][t_lbl] = b_rec
            all_records.append(b_rec)
            pareto_csv_rows.append(
                flatten_row(b_rec, {"pareto_group": "blind_xy_unfold", "monotonic_passed": ""})
            )
            print(
                f"  BlindUnf tau={b_rec['tau_label']:>4s}            : "
                f"om={b_rec['omega']:2d} K={b_rec['used_layers']:2d} W0={b_rec['nonsharing_overlaps']:5d} "
                f"MVAR={b_rec['mvar']:.4f} CVR80={b_rec['cvr80']:.4f} SOP50={b_rec['sop50']:3d} "
                f"MVARw5={b_rec['mvar_w5']:.4f} P={b_rec['penetrations']:4d} B={b_rec['b_phys']:6.1f} "
                f"maxD={b_rec['max_disp']:.4f} rmsD={b_rec['rms_disp']:.4f} medA={b_rec['median_area_ratio']:.2f} "
                f"totA={b_rec['total_area_ratio']:.2f} ({b_rec['elapsed_sec']:.1f}s)",
                flush=True,
            )

        # Append key methods for this dataset to pilot_summary.csv
        summary_entries = [
            ("Greedy-FirstFit", baselines_by_ds[ds_key]["greedy_firstfit"]),
            ("Legacy-4Dir", baselines_by_ds[ds_key]["legacy_4dir"]),
            ("Qu2022-Style-Reg", baselines_by_ds[ds_key]["qu2022_style_reg"]),
            ("Proposed-FixedXY (tau=0.00)", pareto_proposed[ds_key]["0.00"]),
            ("Blind-XY-Unfold (Bounded 0.25)", pareto_blind[ds_key]["0.25"]),
            ("Blind-XY-Unfold (Free inf)", pareto_blind[ds_key]["inf"]),
            ("Proposed-CoUnfold (Bounded 0.25)", pareto_proposed[ds_key]["0.25"]),
            ("Proposed-CoUnfold (Free inf)", pareto_proposed[ds_key]["inf"]),
        ]
        for lbl, r_obj in summary_entries:
            pilot_summary_rows.append(flatten_row(r_obj, {"summary_label": lbl}))

        # Checkpoint CSVs after each dataset
        write_csv(out_dir / "pareto_continuous.csv", pareto_csv_rows)
        write_csv(out_dir / "pilot_summary.csv", pilot_summary_rows)

    # ======================================================================
    # PART 3: Controlled Single-Removal Component Ablation (3 targets x 7 variants)
    # ======================================================================
    if not args.skip_ablation:
        print("\n================ COMPONENT ABLATION (6 Single-Removal Variants vs Standalone Full) ================", flush=True)
        for ds_key, ab_mode, ab_tau in ABLATION_TARGETS:
            if ds_key not in datasets:
                continue
            ds = datasets[ds_key]
            ab_key = f"{ds_key}_{ab_mode}_{tau_tag(ab_tau)}"
            ablation_summary[ab_key] = {"dataset": ds_key, "mode": ab_mode, "tau": tau_label(ab_tau), "variants": {}}
            print(
                f"\n--- [Ablation] {ds_key} ({ds['display_name']}) | mode={ab_mode}, tau={tau_label(ab_tau)} ---",
                flush=True,
            )

            # Include FixedXY and Blind reference rows in ablation CSV for clean chart plotting
            ref_fix = pareto_proposed[ds_key]["0.00"]
            ref_bld = pareto_blind[ds_key][tau_label(ab_tau)]
            ablation_csv_rows.append(
                flatten_row(ref_fix, {"ablation_target": ab_key, "ablation_variant": "ref_fixed_xy", "ablation_label": "FixedXY (tau=0)"})
            )
            ablation_csv_rows.append(
                flatten_row(ref_bld, {"ablation_target": ab_key, "ablation_variant": "ref_blind_xy_unfold", "ablation_label": f"Blind-XY-Unfold ({tau_label(ab_tau)})"})
            )

            for var_key, var_label, overrides in ABLATION_VARIANTS:
                c_tag = f"ablation_{ab_mode}_{tau_tag(ab_tau)}_{var_key}"
                c_dir = cases_dir / ds_key / c_tag / f"seed-{args.seed}"
                rec = load_verified_case(c_dir) if args.resume else None
                if rec is None:
                    ab_cfg = make_co_unfold_cfg(
                        tau=ab_tau,
                        t_alt=args.t_alt,
                        z_budget_mid=args.z_budget_mid,
                        z_budget_final=args.z_budget_final,
                        seed=args.seed,
                        search_lib=search_lib,
                        kernel_lib=kernel_lib,
                        overrides=overrides,
                    )
                    ab_lay, ab_rep = solve_co_unfolding(
                        ds["data"], ab_cfg, k_ref=ds["k_ref"], delta_vis=ds["delta_vis"],
                    )
                    ab_aud = verify_case_independent(
                        ds, ab_lay, ab_rep,
                        case_name=c_tag,
                        require_triple_fairness=True,
                        expect_adaptive=True,
                        expect_initial_nodes=True,
                    )
                    rec = build_metrics_record(
                        ds,
                        method=f"ablation_{var_key}",
                        case_tag=c_tag,
                        seed=args.seed,
                        tau_val=ab_tau,
                        report=ab_rep,
                        audit=ab_aud,
                        provenance=provenance,
                        extra={"group": "ablation", "ablation_target": ab_key, "ablation_variant": var_key},
                    )
                    write_json(c_dir / "layout.json", ab_lay)
                    write_json(c_dir / "metrics.json", rec)
                all_records.append(rec)
                ablation_summary[ab_key]["variants"][var_key] = rec
                ablation_csv_rows.append(
                    flatten_row(rec, {"ablation_target": ab_key, "ablation_variant": var_key, "ablation_label": var_label})
                )
                print(
                    f"  {var_label:24s}: om={rec['omega']:2d} K={rec['used_layers']:2d} "
                    f"W0={rec['nonsharing_overlaps']:5d} MVAR={rec['mvar']:.4f} CVR80={rec['cvr80']:.4f} "
                    f"SOP50={rec['sop50']:3d} MVARw5={rec['mvar_w5']:.4f} P={rec['penetrations']:4d} "
                    f"B={rec['b_phys']:6.1f} maxD={rec['max_disp']:.4f} ({rec['elapsed_sec']:.1f}s)",
                    flush=True,
                )
            write_csv(out_dir / "ablation_components.csv", ablation_csv_rows)

    # ======================================================================
    # PART 4: §5.2 Enhanced Go/No-Go Gate & Global Independent Audit Summary
    # ======================================================================
    gate_summary = evaluate_enhanced_gate(pareto_proposed, pareto_blind, monotonic_checks)
    write_json(out_dir / "gate_summary.json", gate_summary)

    fair_records = [r for r in all_records if r["method"] != "qu2022_style_reg"]
    paradox_records = [r for r in all_records if r["method"] == "qu2022_style_reg"]
    total_wall = time.perf_counter() - started_wall

    audit_summary = {
        "total_records": len(all_records),
        "fair_records_count": len(fair_records),
        "paradox_contrast_records_count": len(paradox_records),
        "all_verified": all(bool(r["verified"]) for r in all_records),
        "all_z_verified": all(bool(r["z_verified"]) for r in all_records),
        "all_fair_triple_fairness_passed": all(bool(r["triple_fairness_passed"]) for r in fair_records),
        "paradox_contrast_tf_failures": {
            r["dataset"]: r["tf_failure_reasons"] for r in paradox_records
        },
        "max_overlap_violations": max((int(r["overlap_violations"]) for r in all_records), default=0),
        "max_height_order_violations": max((int(r["height_order_violations"]) for r in all_records), default=0),
        "max_kkt_residual": max((float(r["kkt_max_residual"]) for r in all_records), default=0.0),
        "all_monotonic_pareto_passed": bool(gate_summary["all_monotonic_pareto_passed"]),
        "total_wall_seconds": float(total_wall),
    }

    summary_payload = {
        "experiment_id": EXPERIMENT_ID,
        "completed_utc": datetime.now(timezone.utc).isoformat(),
        "provenance": provenance,
        "budget_policy": manifest["budget_policy"],
        "audit_summary": audit_summary,
        "gate_summary": gate_summary,
        "baselines": baselines_by_ds,
        "pareto_proposed": pareto_proposed,
        "pareto_blind": pareto_blind,
        "ablation": ablation_summary,
    }
    write_json(out_dir / "summary.json", summary_payload)

    print(
        f"\n=== DONE {EXPERIMENT_ID} | records={audit_summary['total_records']} "
        f"(fair={audit_summary['fair_records_count']}, paradox={audit_summary['paradox_contrast_records_count']}) "
        f"| all_verified={audit_summary['all_verified']} | fair_TF={audit_summary['all_fair_triple_fairness_passed']} "
        f"| viol={audit_summary['max_overlap_violations']} | kkt={audit_summary['max_kkt_residual']:.2e} "
        f"| mono={audit_summary['all_monotonic_pareto_passed']} | wall={total_wall:.1f}s ===",
        flush=True,
    )
    return 0 if (audit_summary["all_verified"] and audit_summary["all_fair_triple_fairness_passed"]) else 1


if __name__ == "__main__":
    raise SystemExit(main())
