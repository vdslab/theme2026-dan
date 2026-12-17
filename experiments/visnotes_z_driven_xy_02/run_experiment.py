#!/usr/bin/env python3
"""Phase 2 (Go/No-Go Gate, 5-Point Staged-Tau Pareto, 3-Op Ablation) and
Phase 3A (Definitive 8-Dataset Multi-Seed Benchmark) Runner for visnotes_z_driven_xy_02.

Implements research_plan_revision.md (Rev. 2, 2026-12-17, §2-§5):
  - Fixed-Step WYSIWYG canonical_z_step(K_ref) strictly unified across all methods
    and all tau values within each dataset.
  - Phase 2 (seed=0 on 4 representative datasets: dblp_tvcg, marseille_fixed,
    dblp_tpami_2020, dblp_tvcg_2013_2020):
      1. 5-point monotonic staged-tau Pareto sweep tau in {0.00, 0.02, 0.04, 0.06, 0.10}
         via run_staged_tau_sweep().
      2. Controlled Blind-XY-Sep baseline at matching tau in {0.02, 0.04, 0.06, 0.10}.
      3. Automatic 12/23 Go/No-Go Gate evaluation & Pareto knee tau* selection.
      4. 3-operator single-removal ablation at tau*:
         w/o Clique-Breaker, w/o Piercing-Pushout, w/o Canopy-Slide vs Full & FixedXY.
  - Phase 3A (Definitive benchmark on 6 public datasets x 5 seeds [0..4] +
    2 Scale-1k representative datasets x 3 seeds [0..2]):
      Methods: greedy_firstfit (det), legacy_4dir, proposed_fixed_xy (tau=0),
               blind_xy_sep (tau*), proposed_z_bounded_xy (staged warm-start tau*).
      All methods share identical final Z budget per dataset and identical delta_vis(K_ref).

Single-threaded BLAS is strictly enforced before importing numerical libraries.
Requires git_dirty=false unless --allow-dirty is explicitly passed.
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
from statistics import mean, median, pstdev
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

from experiments.visnotes_visibility import (
    DEFAULT_SLICE_WINDOW,
    canonical_z_step,
    evaluate_mental_map,
    evaluate_visibility,
    evaluate_z_slice_window_visibility,
    extract_overlaps_independent,
)
from experiments.visnotes_z_driven_xy import (
    ZDrivenXYConfig,
    attach_initial_nodes_to_layout,
    run_staged_tau_sweep,
    solve_blind_xy_sep,
    solve_z_driven_bounded_xy,
)
from native.compact_search import DEFAULT_LIBRARY
from solve_layers_compact import (
    Config,
    clique_witness,
    extract_overlaps_strtree,
    initial_coloring,
    solve,
)
from solve_layers_tree import prepare_problem

EXPERIMENT_ID = "visnotes_z_driven_xy_02"
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / EXPERIMENT_ID
REG = 1e-5
PARETO_TAUS: tuple[float, ...] = (0.00, 0.02, 0.04, 0.06, 0.10)
BLIND_PARETO_TAUS: tuple[float, ...] = (0.02, 0.04, 0.06, 0.10)


@dataclass(frozen=True)
class DatasetSpec:
    key: str
    display_name: str
    short_name: str
    tier: str  # "public6" or "scale1k"
    path: Path
    seeds: tuple[int, ...]
    in_phase2: bool
    gate_w0_core: bool  # W_ij=0 dominant core datasets for §5.2 Gate 1


DATASET_SPECS: tuple[DatasetSpec, ...] = (
    DatasetSpec(
        key="dblp_tpami",
        display_name="DBLP-TPAMI '13-'15",
        short_name="TPAMI '13-'15",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami.json",
        seeds=(0, 1, 2, 3, 4),
        in_phase2=False,
        gate_w0_core=False,
    ),
    DatasetSpec(
        key="dblp_tor_2020",
        display_name="DBLP-TOR '13-'20",
        short_name="TOR '13-'20",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tor_2020.json",
        seeds=(0, 1, 2, 3, 4),
        in_phase2=False,
        gate_w0_core=False,
    ),
    DatasetSpec(
        key="dblp_tvcg",
        display_name="DBLP-TVCG '15-'17",
        short_name="TVCG '15-'17",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tvcg.json",
        seeds=(0, 1, 2, 3, 4),
        in_phase2=True,
        gate_w0_core=True,
    ),
    DatasetSpec(
        key="marseille_fixed",
        display_name="Marseilles '13",
        short_name="Marseilles '13",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "marseille_fixed.json",
        seeds=(0, 1, 2, 3, 4),
        in_phase2=True,
        gate_w0_core=True,
    ),
    DatasetSpec(
        key="dblp_thms_2023",
        display_name="DBLP-THMS+ '13-'23",
        short_name="THMS+ '13-'23",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_thms_2023.json",
        seeds=(0, 1, 2, 3, 4),
        in_phase2=False,
        gate_w0_core=False,
    ),
    DatasetSpec(
        key="dblp_tpami_2020",
        display_name="DBLP-TPAMI '13-'20",
        short_name="TPAMI '13-'20",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami_2020.json",
        seeds=(0, 1, 2, 3, 4),
        in_phase2=True,
        gate_w0_core=True,
    ),
    DatasetSpec(
        key="vispubdata_2010_2021_lcc",
        display_name="Vispubdata '10-'21 LCC",
        short_name="Vispubdata LCC",
        tier="scale1k",
        path=ROOT / "experiments" / "visnotes_scale_1k_bench_01" / "data" / "vispubdata_2010_2021_lcc.json",
        seeds=(0, 1, 2),
        in_phase2=False,
        gate_w0_core=False,
    ),
    DatasetSpec(
        key="dblp_tvcg_2013_2020",
        display_name="DBLP-TVCG '13-'20 Primal",
        short_name="TVCG '13-'20",
        tier="scale1k",
        path=ROOT / "experiments" / "visnotes_scale_1k_bench_01" / "data" / "dblp_tvcg_2013_2020.json",
        seeds=(0, 1, 2),
        in_phase2=True,
        gate_w0_core=False,
    ),
)

MAIN_METHODS: tuple[str, ...] = (
    "greedy_firstfit",
    "legacy_4dir",
    "proposed_fixed_xy",
    "blind_xy_sep",
    "proposed_z_bounded_xy",
)

ABLATION_VARIANTS: tuple[tuple[str, str, bool, bool, bool], ...] = (
    ("full", "Full (All 3 Ops)", True, True, True),
    ("wo_clique_breaker", "w/o Clique-Breaker", False, True, True),
    ("wo_piercing_pushout", "w/o Piercing-Pushout", True, False, True),
    ("wo_canopy_slide", "w/o Canopy-Slide", True, True, False),
)


def tau_tag(tau: float) -> str:
    return f"tau{int(round(float(tau) * 1000.0)):03d}"


def write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        fieldnames = list(rows[0].keys()) if rows else []
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def load_verified_metrics(case_dir: Path) -> dict[str, Any] | None:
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


def collect_provenance(library_path: Path) -> dict[str, Any]:
    git_commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    git_branch = subprocess.check_output(["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=ROOT, text=True).strip()
    dirty_lines = [
        line
        for line in subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).splitlines()
        if line.strip()
    ]
    lib_sha = sha256(library_path.read_bytes()).hexdigest() if library_path.is_file() else None
    return {
        "experiment_id": EXPERIMENT_ID,
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "git_branch": git_branch,
        "git_commit": git_commit,
        "git_dirty": bool(dirty_lines),
        "git_dirty_files": dirty_lines,
        "native_library": str(library_path.relative_to(ROOT).as_posix()) if library_path.is_relative_to(ROOT) else str(library_path),
        "native_library_sha256": lib_sha,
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
        "seeds": list(spec.seeds),
        "data": data,
        "overlaps": indep_overlaps,
        "problem": problem,
    }


def build_xy_config(
    ds: dict[str, Any],
    *,
    tau: float,
    seed: int,
    t_alt: int,
    z_budget_mid: int,
    z_budget_final: int,
    beta_reg: float,
    library: Path,
    enable_clique_breaker: bool = True,
    enable_piercing_pushout: bool = True,
    enable_canopy_slide: bool = True,
) -> ZDrivenXYConfig:
    """Build per-dataset ZDrivenXYConfig with strictly unified final Z budget and t_alt."""
    max_clq_pairs = (
        80
        if ds["key"] in ("marseille_fixed", "dblp_tpami_2020", "vispubdata_2010_2021_lcc", "dblp_tvcg_2013_2020")
        else 64
    )
    return ZDrivenXYConfig(
        tau=float(tau),
        t_alt=int(t_alt),
        z_budget_mid=int(z_budget_mid),
        z_budget_final=int(z_budget_final),
        adaptive_beta_pil=0.50,
        adaptive_beta_reg=float(beta_reg),
        adaptive_delta_min=0.45,
        adaptive_delta_max=2.25,
        max_clique_pairs_per_round=max_clq_pairs,
        max_piercing_per_round=48,
        max_canopy_per_round=48,
        enable_clique_breaker=bool(enable_clique_breaker),
        enable_piercing_pushout=bool(enable_piercing_pushout),
        enable_canopy_slide=bool(enable_canopy_slide),
        staged_tau=True,
        tau_stage_step=0.02,
        max_tau_stages=4,
        post_piercing_passes=2,
        post_piercing_max_attempts=96,
        include_initial_nodes=True,
        seed=int(seed),
        backend="auto",
        native_library=library,
    )


def verify_layout_and_report(
    ds: dict[str, Any],
    layout: dict[str, Any],
    report: dict[str, Any],
    *,
    method_name: str,
    tau_limit: float,
    expect_adaptive: bool,
    expect_initial_nodes: bool,
) -> dict[str, Any]:
    """Independent post-hoc audit on layout and report; raises on hard-invariant failure."""
    vis = report["adaptive"]
    mm = report["mental_map"]

    if int(vis["overlap_violation_count"]) != 0:
        raise RuntimeError(f"{ds['key']}/{method_name}: overlap_violation_count={vis['overlap_violation_count']}")
    if int(vis["height_order_violation_count"]) != 0:
        raise RuntimeError(f"{ds['key']}/{method_name}: height_order_violation_count={vis['height_order_violation_count']}")
    exp_h = float(max(0, int(vis["num_layers"]) - 1))
    if abs(float(vis["total_height"]) - exp_h) > 1e-8:
        raise RuntimeError(f"{ds['key']}/{method_name}: total_height={vis['total_height']} != {exp_h}")
    if not bool(mm["all_guards_passed"]):
        raise RuntimeError(f"{ds['key']}/{method_name}: mental_map all_guards_passed is False: {mm}")
    max_disp = float(mm["max_disp_norm"])
    if max_disp > float(tau_limit) + 1e-9:
        raise RuntimeError(f"{ds['key']}/{method_name}: max_disp_norm={max_disp} > tau={tau_limit}")

    zs = layout.get("z_spacing")
    if not isinstance(zs, dict):
        raise RuntimeError(f"{ds['key']}/{method_name}: missing layout['z_spacing']")
    if abs(float(zs.get("z_step_ratio", -1.0)) - float(ds["delta_vis"])) > 1e-12:
        raise RuntimeError(f"{ds['key']}/{method_name}: z_step_ratio mismatch {zs.get('z_step_ratio')} vs {ds['delta_vis']}")
    if int(zs.get("k_ref", -1)) != int(ds["k_ref"]):
        raise RuntimeError(f"{ds['key']}/{method_name}: k_ref mismatch {zs.get('k_ref')} vs {ds['k_ref']}")

    kkt_res = 0.0
    if expect_adaptive:
        if "layer_heights" not in layout or not isinstance(layout["layer_heights"], list):
            raise RuntimeError(f"{ds['key']}/{method_name}: missing layout['layer_heights'] for adaptive method")
        kkt_res = float(report["adaptive_z_spacing"]["kkt_max_residual"])
        if kkt_res >= 1e-10:
            raise RuntimeError(f"{ds['key']}/{method_name}: kkt_max_residual={kkt_res} >= 1e-10")

    if expect_initial_nodes:
        init_nodes = layout.get("initial_nodes")
        if not isinstance(init_nodes, list) or len(init_nodes) != len(ds["data"]["nodes"]):
            raise RuntimeError(f"{ds['key']}/{method_name}: missing or mismatched layout['initial_nodes']")

    # Independent re-check of overlap violations directly on layout coordinates
    indep_ov = extract_overlaps_independent(layout)
    layers_arr = np.array([int(e["layer"]) for e in layout["hyperedges"]], dtype=np.int64)
    indep_viol = sum(1 for a, b in indep_ov if layers_arr[a] == layers_arr[b])
    if indep_viol != 0:
        raise RuntimeError(f"{ds['key']}/{method_name}: independent STRtree violation count={indep_viol}")

    if not bool(report.get("verified", False)):
        raise RuntimeError(f"{ds['key']}/{method_name}: report['verified'] is False")

    return {
        "independent_overlap_violations": int(indep_viol),
        "independent_overlaps": len(indep_ov),
        "kkt_max_residual": float(kkt_res),
        "max_disp_excess": max(0.0, max_disp - float(tau_limit)),
        "audit_passed": True,
    }


def run_greedy_firstfit(ds: dict[str, Any], library: Path) -> tuple[dict[str, Any], dict[str, Any]]:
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
    out, rep = solve(ds["data"], cfg, overlaps=ds["overlaps"], backend="native", native_library=library)
    out_meta = dict(out)
    out_meta["z_spacing"] = {
        "mode": "uniform",
        "z_step_ratio": float(ds["delta_vis"]),
        "k_ref": int(ds["k_ref"]),
    }
    indep_ov = extract_overlaps_independent(out_meta)
    vis = evaluate_visibility(out_meta, z_step_ratio=ds["delta_vis"], overlaps=indep_ov)
    zsw = evaluate_z_slice_window_visibility(out_meta, z_step_ratio=ds["delta_vis"], window_size=DEFAULT_SLICE_WINDOW)
    mm = evaluate_mental_map(ds["data"], out_meta, k_nn=10, tau_limit=0.0)
    report = {
        "method": "greedy_firstfit",
        "verified": bool(vis["overlap_violation_count"] == 0 and vis["height_order_violation_count"] == 0 and mm["all_guards_passed"]),
        "k_ref": int(ds["k_ref"]),
        "delta_vis": float(ds["delta_vis"]),
        "tau": 0.0,
        "omega": int(ds["init_omega"]),
        "total_overlaps": len(indep_ov),
        "nonsharing_overlaps": int(ds["nonsharing_overlap_count"]),
        "uniform": vis,
        "adaptive": vis,
        "z_slice_uniform": {k: v for k, v in zsw.items() if k != "windows"},
        "z_slice_adaptive": {k: v for k, v in zsw.items() if k != "windows"},
        "mental_map": mm,
        "total_elapsed_seconds": float(time.perf_counter() - t0),
        "solver_iterations": int(rep.get("iterations", 0)),
    }
    return out_meta, report


def run_legacy_4dir(
    ds: dict[str, Any],
    *,
    budget: int,
    seed: int,
    library: Path,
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
    out, rep = solve(ds["data"], cfg, overlaps=ds["overlaps"], backend="native", native_library=library)
    out_meta = dict(out)
    out_meta["z_spacing"] = {
        "mode": "uniform",
        "z_step_ratio": float(ds["delta_vis"]),
        "k_ref": int(ds["k_ref"]),
    }
    indep_ov = extract_overlaps_independent(out_meta)
    vis = evaluate_visibility(out_meta, z_step_ratio=ds["delta_vis"], overlaps=indep_ov)
    zsw = evaluate_z_slice_window_visibility(out_meta, z_step_ratio=ds["delta_vis"], window_size=DEFAULT_SLICE_WINDOW)
    mm = evaluate_mental_map(ds["data"], out_meta, k_nn=10, tau_limit=0.0)
    report = {
        "method": "legacy_4dir",
        "verified": bool(vis["overlap_violation_count"] == 0 and vis["height_order_violation_count"] == 0 and mm["all_guards_passed"]),
        "k_ref": int(ds["k_ref"]),
        "delta_vis": float(ds["delta_vis"]),
        "tau": 0.0,
        "omega": int(ds["init_omega"]),
        "total_overlaps": len(indep_ov),
        "nonsharing_overlaps": int(ds["nonsharing_overlap_count"]),
        "uniform": vis,
        "adaptive": vis,
        "z_slice_uniform": {k: v for k, v in zsw.items() if k != "windows"},
        "z_slice_adaptive": {k: v for k, v in zsw.items() if k != "windows"},
        "mental_map": mm,
        "total_elapsed_seconds": float(time.perf_counter() - t0),
        "solver_iterations": int(rep.get("iterations", 0)),
    }
    return out_meta, report


def build_metrics_record(
    ds: dict[str, Any],
    *,
    method: str,
    seed: int | None,
    report: dict[str, Any],
    audit: dict[str, Any],
    provenance: dict[str, Any],
    extra: dict[str, Any] | None = None,
) -> dict[str, Any]:
    vis_a = report["adaptive"]
    vis_u = report["uniform"]
    zsw_a = report["z_slice_adaptive"]
    mm = report["mental_map"]
    rec: dict[str, Any] = {
        "dataset": ds["key"],
        "display_name": ds["display_name"],
        "tier": ds["tier"],
        "method": method,
        "seed": seed,
        "tau": float(report["tau"]),
        "k_ref": int(ds["k_ref"]),
        "delta_vis": float(ds["delta_vis"]),
        "input_sha256": ds["input_sha256"],
        "git_commit": provenance["git_commit"],
        "git_dirty": provenance["git_dirty"],
        "verified": bool(report["verified"] and audit["audit_passed"]),
        "omega": int(report["omega"]),
        "init_omega": int(ds["init_omega"]),
        "used_layers": int(vis_a["used_layer_count"]),
        "num_layers": int(vis_a["num_layers"]),
        "total_height": float(vis_a["total_height"]),
        "total_overlaps": int(report["total_overlaps"]),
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
        "max_disp": float(mm["max_disp_norm"]),
        "rms_disp": float(mm["rms_disp_norm"]),
        "moved_ratio": float(mm["moved_node_ratio"]),
        "knn_pres": float(mm["knn_preservation"]),
        "area_ratio_min": float(mm["area_ratio_min"]),
        "area_ratio_max": float(mm["area_ratio_max"]),
        "all_guards_passed": bool(mm["all_guards_passed"]),
        "kkt_max_residual": float(audit["kkt_max_residual"]),
        "elapsed_sec": float(report["total_elapsed_seconds"]),
        "stage_elapsed_sec": float(report.get("stage_elapsed_seconds", report["total_elapsed_seconds"])),
        "active_source_tau": float(report.get("active_source_tau", report["tau"])),
        "tau_schedule": list(report.get("tau_schedule", [])),
        "enabled_operators": report.get("enabled_operators"),
        "operator_stats": report.get("operator_stats"),
        "adaptive_z_spacing": report.get("adaptive_z_spacing"),
        "blind_backend": report.get("blind_backend"),
        "blind_steps_accepted": report.get("blind_steps_accepted"),
        "audit": audit,
    }
    if extra:
        rec.update(extra)
    return rec


def check_monotonic_pareto(
    pareto_recs: list[dict[str, Any]],
    *,
    eps_mvar: float = 0.005,
    max_bphys_ratio: float = 0.05,
) -> dict[str, Any]:
    """Verify monotonic non-degradation across ascending staged-tau snapshots."""
    ordered = sorted(pareto_recs, key=lambda r: float(r["tau"]))
    base = ordered[0]
    violations: list[str] = []
    for i in range(1, len(ordered)):
        prev = ordered[i - 1]
        cur = ordered[i]
        if int(cur["used_layers"]) > int(prev["used_layers"]):
            violations.append(
                f"tau={cur['tau']}: K increased {prev['used_layers']} -> {cur['used_layers']}"
            )
        # Check cumulative Paradox Guard on uniform (pre-Adaptive-Z) objective where the gate acts
        base_mvar_u = float(base["mvar_uniform"])
        cur_mvar_u = float(cur["mvar_uniform"])
        if cur_mvar_u < base_mvar_u - eps_mvar - 1e-5:
            violations.append(
                f"tau={cur['tau']}: uniform MVAR {cur_mvar_u:.5f} < base {base_mvar_u:.5f} - {eps_mvar}"
            )
        base_b_u = float(base["b_phys_uniform"])
        cur_b_u = float(cur["b_phys_uniform"])
        if cur_b_u > base_b_u * (1.0 + max_bphys_ratio) + 1e-5:
            violations.append(
                f"tau={cur['tau']}: uniform B_phys {cur_b_u:.2f} > base {base_b_u:.2f}*(1+{max_bphys_ratio})"
            )
        # Active source tau must be non-decreasing and <= cur tau
        if float(cur["active_source_tau"]) > float(cur["tau"]) + 1e-12:
            violations.append(f"tau={cur['tau']}: active_source_tau={cur['active_source_tau']} > tau")
        if float(cur["active_source_tau"]) + 1e-12 < float(prev["active_source_tau"]):
            violations.append(
                f"tau={cur['tau']}: active_source_tau regressed {prev['active_source_tau']} -> {cur['active_source_tau']}"
            )
    return {
        "passed": len(violations) == 0,
        "violations": violations,
        "k_trajectory": [int(r["used_layers"]) for r in ordered],
        "omega_trajectory": [int(r["omega"]) for r in ordered],
        "mvar_trajectory": [round(float(r["mvar"]), 5) for r in ordered],
        "sop50_trajectory": [int(r["sop50"]) for r in ordered],
        "active_source_taus": [float(r["active_source_tau"]) for r in ordered],
    }


def evaluate_phase2_gate_and_select_tau(
    phase2_pareto: dict[str, dict[float, dict[str, Any]]],
    phase2_blind: dict[str, dict[float, dict[str, Any]]],
    monotonic_checks: dict[str, dict[str, Any]],
    *,
    requested_tau_star: str,
) -> dict[str, Any]:
    """Evaluate §5.2 Go/No-Go Gate criteria and select Pareto knee tau*."""
    core_keys = [s.key for s in DATASET_SPECS if s.gate_w0_core and s.key in phase2_pareto]

    def _eval_candidate(tau_c: float) -> dict[str, Any]:
        per_ds: dict[str, Any] = {}
        k_reduced_count = 0
        omega_reduced_count = 0
        total_k_reduction = 0
        beats_blind_on_k_count = 0
        vis_improved_count = 0
        for ds_key in phase2_pareto:
            base = phase2_pareto[ds_key][0.0]
            prop = phase2_pareto[ds_key][tau_c]
            blind = phase2_blind[ds_key][tau_c]
            dk = int(base["used_layers"]) - int(prop["used_layers"])
            d_omega = int(base["omega"]) - int(prop["omega"])
            d_mvar = float(prop["mvar"]) - float(base["mvar"])
            d_cvr80 = float(prop["cvr80"]) - float(base["cvr80"])
            d_sop50 = int(base["sop50"]) - int(prop["sop50"])
            d_mvar_w5 = float(prop["mvar_w5"]) - float(base["mvar_w5"])
            blind_dk = int(base["used_layers"]) - int(blind["used_layers"])
            beats_blind_k = int(prop["used_layers"]) < int(blind["used_layers"])
            vis_any_gain = (d_mvar > 1e-4) or (d_cvr80 > 1e-4) or (d_sop50 > 0) or (d_mvar_w5 > 1e-4)
            per_ds[ds_key] = {
                "is_gate_w0_core": ds_key in core_keys,
                "k_fixed": int(base["used_layers"]),
                "k_prop": int(prop["used_layers"]),
                "k_blind": int(blind["used_layers"]),
                "delta_k": dk,
                "delta_omega": d_omega,
                "blind_delta_k": blind_dk,
                "beats_blind_k": beats_blind_k,
                "delta_mvar": d_mvar,
                "delta_cvr80": d_cvr80,
                "delta_sop50_reduction": d_sop50,
                "delta_mvar_w5": d_mvar_w5,
                "vis_improved": vis_any_gain,
                "max_disp": float(prop["max_disp"]),
                "knn_pres": float(prop["knn_pres"]),
                "penetrations_fixed": int(base["penetrations"]),
                "penetrations_prop": int(prop["penetrations"]),
            }
            if ds_key in core_keys:
                if dk > 0:
                    k_reduced_count += 1
                if d_omega > 0:
                    omega_reduced_count += 1
                total_k_reduction += dk
                if beats_blind_k:
                    beats_blind_on_k_count += 1
                if vis_any_gain:
                    vis_improved_count += 1
        gate1_pass = (
            k_reduced_count == len(core_keys)
            and beats_blind_on_k_count == len(core_keys)
            and vis_improved_count >= max(1, len(core_keys) - 1)
        )
        return {
            "tau": tau_c,
            "core_datasets": core_keys,
            "core_k_reduced_count": k_reduced_count,
            "core_omega_reduced_count": omega_reduced_count,
            "core_total_k_reduction": total_k_reduction,
            "core_beats_blind_k_count": beats_blind_on_k_count,
            "core_vis_improved_count": vis_improved_count,
            "gate1_quant_passed": gate1_pass,
            "per_dataset": per_ds,
        }

    eval_006 = _eval_candidate(0.06)
    eval_010 = _eval_candidate(0.10)
    all_monotonic = all(v["passed"] for v in monotonic_checks.values())

    if requested_tau_star != "auto":
        selected_tau = float(requested_tau_star)
        selection_reason = f"Explicit CLI override --tau-star {selected_tau:.2f}."
    else:
        # Prefer tau=0.06 (tighter mental-map bound) if it already achieves Gate 1 on all core W0 datasets;
        # upgrade to tau=0.10 only if tau=0.06 misses any core dataset or tau=0.10 unlocks additional core compression.
        if eval_006["gate1_quant_passed"]:
            selected_tau = 0.06
            selection_reason = (
                "tau=0.06 achieves strict layer-count compression & Blind-XY-Sep superiority on all "
                f"{len(core_keys)}/{len(core_keys)} W_ij=0-dominant core datasets (total Delta-K=-{eval_006['core_total_k_reduction']}) "
                "while preserving the tighter 6% mental-map displacement bound."
            )
        elif eval_010["gate1_quant_passed"] or (eval_010["core_total_k_reduction"] > eval_006["core_total_k_reduction"]):
            selected_tau = 0.10
            selection_reason = (
                f"tau=0.10 selected over tau=0.06 because core layer reduction improves "
                f"({eval_006['core_k_reduced_count']}/{len(core_keys)}, Delta-K=-{eval_006['core_total_k_reduction']} -> "
                f"{eval_010['core_k_reduced_count']}/{len(core_keys)}, Delta-K=-{eval_010['core_total_k_reduction']}) "
                "within the §5.2 <=0.10 bound."
            )
        else:
            selected_tau = 0.06
            selection_reason = (
                "tau=0.06 selected as Pareto knee (no additional core layer compression unlocked at tau=0.10)."
            )

    chosen_eval = eval_006 if abs(selected_tau - 0.06) < 1e-9 else (eval_010 if abs(selected_tau - 0.10) < 1e-9 else _eval_candidate(selected_tau))
    return {
        "evaluated_utc": datetime.now(timezone.utc).isoformat(),
        "selected_tau_star": float(selected_tau),
        "selection_reason": selection_reason,
        "all_monotonic_pareto_passed": all_monotonic,
        "monotonic_checks": monotonic_checks,
        "gate1_quant_passed": bool(chosen_eval["gate1_quant_passed"]),
        "gate2_visual_check_status": "pending_visual_reporter",
        "gate3_regime_framing_applied": True,
        "candidate_tau006": eval_006,
        "candidate_tau010": eval_010,
        "selected_evaluation": chosen_eval,
    }


def agg_metrics(recs: list[dict[str, Any]], fields: tuple[str, ...]) -> dict[str, dict[str, float]]:
    out: dict[str, dict[str, float]] = {}
    for f in fields:
        vals = [float(r[f]) for r in recs]
        out[f] = {
            "median": float(median(vals)),
            "mean": float(mean(vals)),
            "std": float(pstdev(vals)) if len(vals) > 1 else 0.0,
            "min": float(min(vals)),
            "max": float(max(vals)),
        }
    return out


def flatten_csv_row(rec: dict[str, Any], extra_cols: dict[str, Any] | None = None) -> dict[str, Any]:
    op = rec.get("operator_stats") or {}
    cb = op.get("clique_breaker") or {}
    pp = op.get("piercing_pushout") or {}
    cs = op.get("canopy_slide") or {}
    row = {
        "dataset": rec["dataset"],
        "display_name": rec["display_name"],
        "tier": rec["tier"],
        "method": rec["method"],
        "seed": "" if rec["seed"] is None else int(rec["seed"]),
        "tau": float(rec["tau"]),
        "active_source_tau": float(rec["active_source_tau"]),
        "k_ref": int(rec["k_ref"]),
        "delta_vis": float(rec["delta_vis"]),
        "verified": bool(rec["verified"]),
        "init_omega": int(rec["init_omega"]),
        "omega": int(rec["omega"]),
        "used_layers": int(rec["used_layers"]),
        "total_overlaps": int(rec["total_overlaps"]),
        "nonsharing_overlaps": int(rec["nonsharing_overlaps"]),
        "overlap_violations": int(rec["overlap_violations"]),
        "height_order_violations": int(rec["height_order_violations"]),
        "mvar": float(rec["mvar"]),
        "mvar_uniform": float(rec["mvar_uniform"]),
        "mvar_worst": float(rec["mvar_worst"]),
        "mvar_aw": float(rec["mvar_aw"]),
        "cvr80": float(rec["cvr80"]),
        "cvr80_worst": float(rec["cvr80_worst"]),
        "sop50": int(rec["sop50"]),
        "sop50_ratio": float(rec["sop50_ratio"]),
        "sop50_worst": int(rec["sop50_worst"]),
        "sop50_worst_ratio": float(rec["sop50_worst_ratio"]),
        "mvar_w5": float(rec["mvar_w5"]),
        "mvar_w5_worst": float(rec["mvar_w5_worst"]),
        "cvr80_w5": float(rec["cvr80_w5"]),
        "penetrations": int(rec["penetrations"]),
        "b_phys": float(rec["b_phys"]),
        "b_phys_uniform": float(rec["b_phys_uniform"]),
        "max_disp": float(rec["max_disp"]),
        "rms_disp": float(rec["rms_disp"]),
        "moved_ratio": float(rec["moved_ratio"]),
        "knn_pres": float(rec["knn_pres"]),
        "all_guards_passed": bool(rec["all_guards_passed"]),
        "kkt_max_residual": float(rec["kkt_max_residual"]),
        "elapsed_sec": float(rec["elapsed_sec"]),
        "stage_elapsed_sec": float(rec["stage_elapsed_sec"]),
        "cb_broken_pairs": int(cb.get("broken_pairs", 0)),
        "cb_cliques_hit": int(cb.get("cliques_hit", 0)),
        "pp_eliminated": int(pp.get("eliminated", 0)),
        "pp_post_eliminated": int(pp.get("post_eliminated", 0)),
        "cs_accepted": int(cs.get("accepted_moves", 0)),
    }
    if extra_cols:
        row.update(extra_cols)
    return row


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Phase 2 + Phase 3A Runner for visnotes_z_driven_xy_02.")
    parser.add_argument("--stage", choices=("phase2", "phase3a", "all"), default="all")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--t-alt", type=int, default=1, help="Alternating rounds per tau stage (default 1 -> 3-4 full-budget Z-XY rounds across staged schedule).")
    parser.add_argument("--z-budget-mid", type=int, default=3000)
    parser.add_argument("--z-budget-final", type=int, default=8000)
    parser.add_argument("--beta-reg", type=float, default=0.15)
    parser.add_argument("--tau-star", type=str, default="auto", help="'auto' or explicit float such as '0.06' or '0.10'.")
    parser.add_argument("--datasets", nargs="*", default=None, help="Optional subset of dataset keys.")
    parser.add_argument("--seeds-override", nargs="*", type=int, default=None, help="Override seed list (smoke/debug only).")
    parser.add_argument("--resume", action="store_true", help="Reuse verified metrics.json / layout.json when present.")
    parser.add_argument("--allow-dirty", action="store_true", help="Allow git_dirty=true (debug only).")
    parser.add_argument("--native-library", type=Path, default=DEFAULT_LIBRARY)
    args = parser.parse_args(argv)

    library = args.native_library.resolve(strict=True)
    provenance = collect_provenance(library)
    if provenance["git_dirty"] and not args.allow_dirty:
        print(
            f"ERROR: git working tree is dirty ({len(provenance['git_dirty_files'])} files: {provenance['git_dirty_files'][:5]}). "
            "Commit first via @verifier before definitive run (or pass --allow-dirty for debug).",
            file=sys.stderr,
        )
        return 2

    out_dir: Path = args.out_dir
    cases_dir = out_dir / "cases"
    out_dir.mkdir(parents=True, exist_ok=True)

    selected_keys = set(args.datasets) if args.datasets else {s.key for s in DATASET_SPECS}
    specs = [s for s in DATASET_SPECS if s.key in selected_keys]
    datasets = {s.key: load_dataset(s) for s in specs}
    if args.seeds_override is not None:
        for d in datasets.values():
            d["seeds"] = [int(x) for x in args.seeds_override]

    started_wall = time.perf_counter()
    print(
        f"=== {EXPERIMENT_ID} | stage={args.stage} | commit={provenance['git_commit'][:10]} "
        f"dirty={provenance['git_dirty']} | datasets={len(specs)} | t_alt={args.t_alt} "
        f"Z_final={args.z_budget_final} Z_mid={args.z_budget_mid} beta_reg={args.beta_reg} ===",
        flush=True,
    )

    manifest: dict[str, Any] = {
        "experiment_id": EXPERIMENT_ID,
        "provenance": provenance,
        "budget_policy": {
            "z_budget_final_unified": int(args.z_budget_final),
            "z_budget_mid": int(args.z_budget_mid),
            "t_alt_per_stage_unified": int(args.t_alt),
            "staged_tau_rationale": (
                "All 8 datasets and all 5 methods share the exact same final Z-layering budget "
                f"({args.z_budget_final} SA iterations) and the exact same t_alt={args.t_alt} per tau stage "
                "on the dataset-fixed WYSIWYG step delta_vis(K_ref). Because staged warm-start traverses "
                "3-4 ascending tau stages (0.02, 0.04, 0.06[, 0.10]), t_alt=1 executes 3-4 full-budget "
                "alternating Z-XY rounds total with monotonic Pareto guarantees and zero redundant stage-end "
                "re-polishing. Public 6 benchmarks run 5 seeds (0..4); Scale-1k representatives "
                "(|E|>=1,400, |C|>20,000) run 3 seeds (0..2) due to per-run geometric cost."
            ),
            "adaptive_z": {
                "beta_pil": 0.50,
                "beta_reg": float(args.beta_reg),
                "delta_min": 0.45,
                "delta_max": 2.25,
                "total_height": "K - 1",
            },
            "pareto_taus": list(PARETO_TAUS),
            "blind_pareto_taus": list(BLIND_PARETO_TAUS),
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
                "seeds": d["seeds"],
                "in_phase2": d["spec"].in_phase2,
                "gate_w0_core": d["spec"].gate_w0_core,
            }
            for k, d in datasets.items()
        },
    }
    write_json(out_dir / "manifest.json", manifest)

    # Global audit counters
    all_verified_records: list[dict[str, Any]] = []
    phase2_pareto: dict[str, dict[float, dict[str, Any]]] = {}
    phase2_blind: dict[str, dict[float, dict[str, Any]]] = {}
    phase2_monotonic: dict[str, dict[str, Any]] = {}
    tau_pareto_rows: list[dict[str, Any]] = []
    ablation_rows: list[dict[str, Any]] = []
    phase2_gate: dict[str, Any] | None = None

    # ======================================================================
    # PHASE 2: 5-Point Staged-Tau Pareto + Blind-XY-Sep Control + 12/23 Gate + 3-Op Ablation
    # ======================================================================
    phase2_keys = [s.key for s in specs if s.in_phase2]
    if args.stage in ("phase2", "all") and phase2_keys:
        print(f"\n================ PHASE 2: Representative 4 Datasets ({phase2_keys}) ================", flush=True)
        for ds_key in phase2_keys:
            ds = datasets[ds_key]
            print(
                f"\n--- [Phase 2 Pareto] {ds_key} ({ds['display_name']}): "
                f"|V|={ds['vertex_count']}, |E|={ds['hyperedge_count']}, |C|={ds['overlap_count']}, "
                f"W0={ds['w0_ratio']*100:.1f}%, omega={ds['init_omega']}, K_ref={ds['k_ref']}, delta={ds['delta_vis']:.4f} ---",
                flush=True,
            )
            phase2_pareto[ds_key] = {}
            phase2_blind[ds_key] = {}

            # 2.1 Staged-tau 5-point Pareto sweep (single warm-start pass!)
            need_sweep = False
            if args.resume:
                for t in PARETO_TAUS:
                    cdir = cases_dir / ds_key / f"pareto_proposed_{tau_tag(t)}" / "seed-0"
                    rec = load_verified_metrics(cdir)
                    if rec is None or not (cdir / "layout.json").is_file():
                        need_sweep = True
                        break
                    phase2_pareto[ds_key][t] = rec
            else:
                need_sweep = True

            if need_sweep:
                phase2_pareto[ds_key].clear()
                cfg_sweep = build_xy_config(
                    ds,
                    tau=PARETO_TAUS[-1],
                    seed=0,
                    t_alt=args.t_alt,
                    z_budget_mid=args.z_budget_mid,
                    z_budget_final=args.z_budget_final,
                    beta_reg=args.beta_reg,
                    library=library,
                )
                sweep_results = run_staged_tau_sweep(
                    ds["data"],
                    taus=PARETO_TAUS,
                    cfg=cfg_sweep,
                    k_ref=ds["k_ref"],
                    delta_vis=ds["delta_vis"],
                    auto_fill_intermediate=False,
                    include_initial_nodes=True,
                )
                for tau_val, layout, rep in sweep_results:
                    m_tag = "proposed_fixed_xy" if tau_val == 0.0 else "proposed_z_bounded_xy"
                    audit = verify_layout_and_report(
                        ds,
                        layout,
                        rep,
                        method_name=f"pareto_{tau_tag(tau_val)}",
                        tau_limit=tau_val,
                        expect_adaptive=True,
                        expect_initial_nodes=True,
                    )
                    rec = build_metrics_record(
                        ds,
                        method=m_tag,
                        seed=0,
                        report=rep,
                        audit=audit,
                        provenance=provenance,
                        extra={"phase": "phase2_pareto", "pareto_group": "proposed"},
                    )
                    cdir = cases_dir / ds_key / f"pareto_proposed_{tau_tag(tau_val)}" / "seed-0"
                    write_json(cdir / "layout.json", layout)
                    write_json(cdir / "metrics.json", rec)
                    phase2_pareto[ds_key][round(float(tau_val), 6)] = rec

            mono = check_monotonic_pareto(list(phase2_pareto[ds_key].values()))
            phase2_monotonic[ds_key] = mono
            for t in PARETO_TAUS:
                r = phase2_pareto[ds_key][t]
                all_verified_records.append(r)
                tau_pareto_rows.append(
                    flatten_csv_row(r, {"pareto_group": "proposed", "monotonic_passed": mono["passed"]})
                )
                print(
                    f"  Proposed tau={t:4.2f} (src={r['active_source_tau']:4.2f}): "
                    f"omega={r['omega']:2d} K={r['used_layers']:2d} W0={r['nonsharing_overlaps']:5d} "
                    f"MVAR={r['mvar']:.4f} CVR80={r['cvr80']:.4f} SOP50={r['sop50']:3d} "
                    f"MVARw5={r['mvar_w5']:.4f} P={r['penetrations']:4d} B={r['b_phys']:6.1f} "
                    f"maxD={r['max_disp']:.4f} kNN={r['knn_pres']:.3f} ({r['stage_elapsed_sec']:.1f}s)",
                    flush=True,
                )
            print(f"  Monotonic Pareto check: passed={mono['passed']} K={mono['k_trajectory']} violations={mono['violations']}", flush=True)

            # 2.2 Controlled Blind-XY-Sep across matching tau in {0.02, 0.04, 0.06, 0.10}
            for t in BLIND_PARETO_TAUS:
                cdir = cases_dir / ds_key / f"pareto_blind_{tau_tag(t)}" / "seed-0"
                rec = load_verified_metrics(cdir) if (args.resume and (cdir / "layout.json").is_file()) else None
                if rec is None:
                    cfg_b = build_xy_config(
                        ds,
                        tau=t,
                        seed=0,
                        t_alt=args.t_alt,
                        z_budget_mid=args.z_budget_mid,
                        z_budget_final=args.z_budget_final,
                        beta_reg=args.beta_reg,
                        library=library,
                    )
                    layout_b, rep_b = solve_blind_xy_sep(
                        ds["data"],
                        cfg_b,
                        k_ref=ds["k_ref"],
                        delta_vis=ds["delta_vis"],
                        include_initial_nodes=True,
                    )
                    audit_b = verify_layout_and_report(
                        ds,
                        layout_b,
                        rep_b,
                        method_name=f"blind_{tau_tag(t)}",
                        tau_limit=t,
                        expect_adaptive=True,
                        expect_initial_nodes=True,
                    )
                    rec = build_metrics_record(
                        ds,
                        method="blind_xy_sep",
                        seed=0,
                        report=rep_b,
                        audit=audit_b,
                        provenance=provenance,
                        extra={"phase": "phase2_pareto", "pareto_group": "blind_xy_sep"},
                    )
                    write_json(cdir / "layout.json", layout_b)
                    write_json(cdir / "metrics.json", rec)
                phase2_blind[ds_key][t] = rec
                all_verified_records.append(rec)
                tau_pareto_rows.append(
                    flatten_csv_row(rec, {"pareto_group": "blind_xy_sep", "monotonic_passed": ""})
                )
                print(
                    f"  BlindSep tau={t:4.2f}            : "
                    f"omega={rec['omega']:2d} K={rec['used_layers']:2d} W0={rec['nonsharing_overlaps']:5d} "
                    f"MVAR={rec['mvar']:.4f} CVR80={rec['cvr80']:.4f} SOP50={rec['sop50']:3d} "
                    f"MVARw5={rec['mvar_w5']:.4f} P={rec['penetrations']:4d} B={rec['b_phys']:6.1f} "
                    f"maxD={rec['max_disp']:.4f} kNN={rec['knn_pres']:.3f} ({rec['elapsed_sec']:.1f}s)",
                    flush=True,
                )

        write_csv(out_dir / "tau_pareto.csv", tau_pareto_rows)

        # 2.3 Go/No-Go Gate evaluation & tau* selection
        phase2_gate = evaluate_phase2_gate_and_select_tau(
            phase2_pareto,
            phase2_blind,
            phase2_monotonic,
            requested_tau_star=args.tau_star,
        )
        tau_star = float(phase2_gate["selected_tau_star"])
        write_json(out_dir / "phase2_gate.json", phase2_gate)
        print(
            f"\n>>> [Phase 2 Gate] selected tau*={tau_star:.2f} | gate1_quant_passed={phase2_gate['gate1_quant_passed']} "
            f"| all_monotonic={phase2_gate['all_monotonic_pareto_passed']}\n    Reason: {phase2_gate['selection_reason']}",
            flush=True,
        )

        # 2.4 3-Operator Single-Removal Ablation at selected tau* (seed=0 on Phase 2 representative 4 datasets)
        print(f"\n--- [Phase 2 3-Operator Ablation @ tau*={tau_star:.2f}] ---", flush=True)
        for ds_key in phase2_keys:
            ds = datasets[ds_key]
            # Reference rows: FixedXY (tau=0) and Full (All 3 Ops) directly from verified Phase 2 sweep
            ref_fixed = phase2_pareto[ds_key][0.0]
            ref_full = phase2_pareto[ds_key][tau_star]
            ablation_rows.append(
                flatten_csv_row(ref_fixed, {"ablation_variant": "fixed_xy", "ablation_label": "FixedXY (tau=0.00)"})
            )
            ablation_rows.append(
                flatten_csv_row(ref_full, {"ablation_variant": "full", "ablation_label": f"Full (All 3 Ops, tau={tau_star:.2f})"})
            )
            print(
                f"  [{ds_key}] Full (tau={tau_star:.2f}): K={ref_full['used_layers']:2d} MVAR={ref_full['mvar']:.4f} "
                f"CVR80={ref_full['cvr80']:.4f} SOP50={ref_full['sop50']:3d} P={ref_full['penetrations']:4d} "
                f"B={ref_full['b_phys']:6.1f} maxD={ref_full['max_disp']:.4f}",
                flush=True,
            )
            for var_key, var_label, en_cb, en_pp, en_cs in ABLATION_VARIANTS[1:]:
                cdir = cases_dir / ds_key / f"ablation_{var_key}_{tau_tag(tau_star)}" / "seed-0"
                rec = load_verified_metrics(cdir) if args.resume else None
                if rec is None:
                    cfg_ab = build_xy_config(
                        ds,
                        tau=tau_star,
                        seed=0,
                        t_alt=args.t_alt,
                        z_budget_mid=args.z_budget_mid,
                        z_budget_final=args.z_budget_final,
                        beta_reg=args.beta_reg,
                        library=library,
                        enable_clique_breaker=en_cb,
                        enable_piercing_pushout=en_pp,
                        enable_canopy_slide=en_cs,
                    )
                    layout_ab, rep_ab = solve_z_driven_bounded_xy(
                        ds["data"],
                        cfg_ab,
                        k_ref=ds["k_ref"],
                        delta_vis=ds["delta_vis"],
                        include_initial_nodes=True,
                    )
                    audit_ab = verify_layout_and_report(
                        ds,
                        layout_ab,
                        rep_ab,
                        method_name=f"ablation_{var_key}",
                        tau_limit=tau_star,
                        expect_adaptive=True,
                        expect_initial_nodes=True,
                    )
                    rec = build_metrics_record(
                        ds,
                        method=f"ablation_{var_key}",
                        seed=0,
                        report=rep_ab,
                        audit=audit_ab,
                        provenance=provenance,
                        extra={"phase": "phase2_ablation", "ablation_variant": var_key},
                    )
                    write_json(cdir / "metrics.json", rec)
                all_verified_records.append(rec)
                ablation_rows.append(
                    flatten_csv_row(rec, {"ablation_variant": var_key, "ablation_label": var_label})
                )
                print(
                    f"  [{ds_key}] {var_label:22s}: K={rec['used_layers']:2d} MVAR={rec['mvar']:.4f} "
                    f"CVR80={rec['cvr80']:.4f} SOP50={rec['sop50']:3d} P={rec['penetrations']:4d} "
                    f"B={rec['b_phys']:6.1f} maxD={rec['max_disp']:.4f} ({rec['elapsed_sec']:.1f}s)",
                    flush=True,
                )
        write_csv(out_dir / "ablation_xy_ops.csv", ablation_rows)
    else:
        # Load previously selected tau_star if running phase3a standalone
        gate_path = out_dir / "phase2_gate.json"
        if args.tau_star != "auto":
            tau_star = float(args.tau_star)
        elif gate_path.is_file():
            phase2_gate = json.loads(gate_path.read_text(encoding="utf-8"))
            tau_star = float(phase2_gate["selected_tau_star"])
        else:
            tau_star = 0.06

    manifest["selected_tau_star"] = float(tau_star)
    write_json(out_dir / "manifest.json", manifest)

    # ======================================================================
    # PHASE 3A: Definitive 8-Dataset Multi-Seed Benchmark (5 Methods)
    # ======================================================================
    main_rows: list[dict[str, Any]] = []
    dataset_summary_rows: list[dict[str, Any]] = []
    summary_datasets: dict[str, Any] = {}

    if args.stage in ("phase3a", "all"):
        print(f"\n================ PHASE 3A: Definitive 8-Dataset Multi-Seed Benchmark (tau*={tau_star:.2f}) ================", flush=True)
        agg_fields = (
            "omega",
            "used_layers",
            "nonsharing_overlaps",
            "mvar",
            "mvar_worst",
            "mvar_aw",
            "cvr80",
            "cvr80_worst",
            "sop50",
            "sop50_ratio",
            "sop50_worst",
            "mvar_w5",
            "cvr80_w5",
            "penetrations",
            "b_phys",
            "max_disp",
            "rms_disp",
            "moved_ratio",
            "knn_pres",
            "elapsed_sec",
        )

        for spec in specs:
            ds_key = spec.key
            ds = datasets[ds_key]
            print(
                f"\n==================== [Phase 3A] {ds_key} ({ds['display_name']}) | "
                f"|V|={ds['vertex_count']}, |E|={ds['hyperedge_count']}, |C|={ds['overlap_count']}, "
                f"W0={ds['w0_ratio']*100:.1f}%, K_ref={ds['k_ref']}, delta={ds['delta_vis']:.4f}, seeds={ds['seeds']} ====================",
                flush=True,
            )
            method_runs: dict[str, list[dict[str, Any]]] = {m: [] for m in MAIN_METHODS}

            # 1. Greedy-FirstFit (deterministic)
            g_dir = cases_dir / ds_key / "greedy_firstfit" / "det"
            g_rec = load_verified_metrics(g_dir) if (args.resume and (g_dir / "layout.json").is_file()) else None
            if g_rec is None:
                g_layout, g_rep = run_greedy_firstfit(ds, library)
                g_audit = verify_layout_and_report(
                    ds, g_layout, g_rep,
                    method_name="greedy_firstfit",
                    tau_limit=0.0,
                    expect_adaptive=False,
                    expect_initial_nodes=False,
                )
                g_rec = build_metrics_record(
                    ds, method="greedy_firstfit", seed=None, report=g_rep, audit=g_audit,
                    provenance=provenance, extra={"phase": "phase3a_main"},
                )
                write_json(g_dir / "layout.json", g_layout)
                write_json(g_dir / "metrics.json", g_rec)
            method_runs["greedy_firstfit"].append(g_rec)
            all_verified_records.append(g_rec)
            main_rows.append(flatten_csv_row(g_rec))
            print(
                f"  Greedy-FirstFit     [det]   : K={g_rec['used_layers']:2d} MVAR={g_rec['mvar']:.4f} "
                f"CVR80={g_rec['cvr80']:.4f} SOP50={g_rec['sop50']:3d} MVARw5={g_rec['mvar_w5']:.4f} "
                f"P={g_rec['penetrations']:4d} B={g_rec['b_phys']:6.1f} ({g_rec['elapsed_sec']:.1f}s)",
                flush=True,
            )

            # 2. Legacy-4Dir (multi-seed, identical Z budget & fixed delta_vis)
            ds_seeds = tuple(ds["seeds"])
            for seed in ds_seeds:
                l_dir = cases_dir / ds_key / "legacy_4dir" / f"seed-{seed}"
                need_layout = (seed == 0)
                l_rec = (
                    load_verified_metrics(l_dir)
                    if (args.resume and (not need_layout or (l_dir / "layout.json").is_file()))
                    else None
                )
                if l_rec is None:
                    l_layout, l_rep = run_legacy_4dir(
                        ds, budget=args.z_budget_final, seed=seed, library=library,
                    )
                    l_audit = verify_layout_and_report(
                        ds, l_layout, l_rep,
                        method_name=f"legacy_4dir_s{seed}",
                        tau_limit=0.0,
                        expect_adaptive=False,
                        expect_initial_nodes=False,
                    )
                    l_rec = build_metrics_record(
                        ds, method="legacy_4dir", seed=seed, report=l_rep, audit=l_audit,
                        provenance=provenance, extra={"phase": "phase3a_main"},
                    )
                    if need_layout:
                        write_json(l_dir / "layout.json", l_layout)
                    write_json(l_dir / "metrics.json", l_rec)
                method_runs["legacy_4dir"].append(l_rec)
                all_verified_records.append(l_rec)
                main_rows.append(flatten_csv_row(l_rec))
            l_agg = agg_metrics(method_runs["legacy_4dir"], agg_fields)
            print(
                f"  Legacy-4Dir         [med]   : K={l_agg['used_layers']['median']:4.1f} MVAR={l_agg['mvar']['median']:.4f} "
                f"CVR80={l_agg['cvr80']['median']:.4f} SOP50={l_agg['sop50']['median']:5.1f} "
                f"MVARw5={l_agg['mvar_w5']['median']:.4f} P={l_agg['penetrations']['median']:6.1f} "
                f"B={l_agg['b_phys']['median']:6.1f} ({l_agg['elapsed_sec']['median']:.1f}s)",
                flush=True,
            )

            # 3 & 5. Proposed-FixedXY (tau=0) and Proposed-ZBoundedXY (staged tau*) paired via single warm-start pass!
            for seed in ds_seeds:
                f_dir = cases_dir / ds_key / "proposed_fixed_xy" / f"seed-{seed}"
                z_dir = cases_dir / ds_key / "proposed_z_bounded_xy" / f"seed-{seed}"
                need_layout = (seed == 0)
                f_rec = (
                    load_verified_metrics(f_dir)
                    if (args.resume and (not need_layout or (f_dir / "layout.json").is_file()))
                    else None
                )
                z_rec = (
                    load_verified_metrics(z_dir)
                    if (args.resume and (not need_layout or (z_dir / "layout.json").is_file()))
                    else None
                )
                # Reuse exact verified seed-0 result from Phase 2 when available (bit-identical config & tau*)
                if seed == 0 and ds_key in phase2_pareto and (f_rec is None or z_rec is None):
                    p2_f_dir = cases_dir / ds_key / f"pareto_proposed_{tau_tag(0.0)}" / "seed-0"
                    p2_z_dir = cases_dir / ds_key / f"pareto_proposed_{tau_tag(tau_star)}" / "seed-0"
                    if f_rec is None and (p2_f_dir / "layout.json").is_file() and 0.0 in phase2_pareto[ds_key]:
                        f_rec = dict(phase2_pareto[ds_key][0.0])
                        f_rec["phase"] = "phase3a_main_reused_from_phase2"
                        write_json(f_dir / "layout.json", json.loads((p2_f_dir / "layout.json").read_text(encoding="utf-8")))
                        write_json(f_dir / "metrics.json", f_rec)
                    if z_rec is None and (p2_z_dir / "layout.json").is_file() and tau_star in phase2_pareto[ds_key]:
                        z_rec = dict(phase2_pareto[ds_key][tau_star])
                        z_rec["phase"] = "phase3a_main_reused_from_phase2"
                        write_json(z_dir / "layout.json", json.loads((p2_z_dir / "layout.json").read_text(encoding="utf-8")))
                        write_json(z_dir / "metrics.json", z_rec)

                if f_rec is None or z_rec is None:
                    cfg_pair = build_xy_config(
                        ds,
                        tau=tau_star,
                        seed=seed,
                        t_alt=args.t_alt,
                        z_budget_mid=args.z_budget_mid,
                        z_budget_final=args.z_budget_final,
                        beta_reg=args.beta_reg,
                        library=library,
                    )
                    pair_res = run_staged_tau_sweep(
                        ds["data"],
                        taus=(0.0, tau_star),
                        cfg=cfg_pair,
                        k_ref=ds["k_ref"],
                        delta_vis=ds["delta_vis"],
                        auto_fill_intermediate=True,
                        include_initial_nodes=True,
                    )
                    _, f_layout, f_rep = pair_res[0]
                    _, z_layout, z_rep = pair_res[-1]

                    f_audit = verify_layout_and_report(
                        ds, f_layout, f_rep,
                        method_name=f"proposed_fixed_xy_s{seed}",
                        tau_limit=0.0,
                        expect_adaptive=True,
                        expect_initial_nodes=True,
                    )
                    f_rec = build_metrics_record(
                        ds, method="proposed_fixed_xy", seed=seed, report=f_rep, audit=f_audit,
                        provenance=provenance, extra={"phase": "phase3a_main"},
                    )
                    z_audit = verify_layout_and_report(
                        ds, z_layout, z_rep,
                        method_name=f"proposed_z_bounded_xy_s{seed}",
                        tau_limit=tau_star,
                        expect_adaptive=True,
                        expect_initial_nodes=True,
                    )
                    z_rec = build_metrics_record(
                        ds, method="proposed_z_bounded_xy", seed=seed, report=z_rep, audit=z_audit,
                        provenance=provenance, extra={"phase": "phase3a_main"},
                    )
                    if need_layout:
                        write_json(f_dir / "layout.json", f_layout)
                        write_json(z_dir / "layout.json", z_layout)
                    write_json(f_dir / "metrics.json", f_rec)
                    write_json(z_dir / "metrics.json", z_rec)

                method_runs["proposed_fixed_xy"].append(f_rec)
                method_runs["proposed_z_bounded_xy"].append(z_rec)
                all_verified_records.extend([f_rec, z_rec])
                main_rows.append(flatten_csv_row(f_rec))
                main_rows.append(flatten_csv_row(z_rec))

            # 4. Blind-XY-Sep (controlled C++17 64-dir baseline at exact same tau*)
            for seed in ds_seeds:
                b_dir = cases_dir / ds_key / "blind_xy_sep" / f"seed-{seed}"
                need_layout = (seed == 0)
                b_rec = (
                    load_verified_metrics(b_dir)
                    if (args.resume and (not need_layout or (b_dir / "layout.json").is_file()))
                    else None
                )
                if seed == 0 and ds_key in phase2_blind and b_rec is None and tau_star in phase2_blind[ds_key]:
                    p2_b_dir = cases_dir / ds_key / f"pareto_blind_{tau_tag(tau_star)}" / "seed-0"
                    if (p2_b_dir / "layout.json").is_file():
                        b_rec = dict(phase2_blind[ds_key][tau_star])
                        b_rec["phase"] = "phase3a_main_reused_from_phase2"
                        write_json(b_dir / "layout.json", json.loads((p2_b_dir / "layout.json").read_text(encoding="utf-8")))
                        write_json(b_dir / "metrics.json", b_rec)

                if b_rec is None:
                    cfg_b = build_xy_config(
                        ds,
                        tau=tau_star,
                        seed=seed,
                        t_alt=args.t_alt,
                        z_budget_mid=args.z_budget_mid,
                        z_budget_final=args.z_budget_final,
                        beta_reg=args.beta_reg,
                        library=library,
                    )
                    b_layout, b_rep = solve_blind_xy_sep(
                        ds["data"],
                        cfg_b,
                        k_ref=ds["k_ref"],
                        delta_vis=ds["delta_vis"],
                        include_initial_nodes=True,
                    )
                    b_audit = verify_layout_and_report(
                        ds, b_layout, b_rep,
                        method_name=f"blind_xy_sep_s{seed}",
                        tau_limit=tau_star,
                        expect_adaptive=True,
                        expect_initial_nodes=True,
                    )
                    b_rec = build_metrics_record(
                        ds, method="blind_xy_sep", seed=seed, report=b_rep, audit=b_audit,
                        provenance=provenance, extra={"phase": "phase3a_main"},
                    )
                    if need_layout:
                        write_json(b_dir / "layout.json", b_layout)
                    write_json(b_dir / "metrics.json", b_rec)

                method_runs["blind_xy_sep"].append(b_rec)
                all_verified_records.append(b_rec)
                main_rows.append(flatten_csv_row(b_rec))

            # Print & aggregate dataset summary
            ds_methods_summary: dict[str, Any] = {}
            for m_name in MAIN_METHODS:
                agg = agg_metrics(method_runs[m_name], agg_fields)
                ds_methods_summary[m_name] = {
                    "n_runs": len(method_runs[m_name]),
                    "agg": agg,
                    "runs": method_runs[m_name],
                }
                dataset_summary_rows.append({
                    "dataset": ds_key,
                    "display_name": ds["display_name"],
                    "tier": ds["tier"],
                    "method": m_name,
                    "n_runs": len(method_runs[m_name]),
                    "tau": tau_star if m_name in ("blind_xy_sep", "proposed_z_bounded_xy") else 0.0,
                    "k_ref": ds["k_ref"],
                    "delta_vis": ds["delta_vis"],
                    "omega_med": agg["omega"]["median"],
                    "k_med": agg["used_layers"]["median"],
                    "k_mean": agg["used_layers"]["mean"],
                    "k_min": agg["used_layers"]["min"],
                    "k_max": agg["used_layers"]["max"],
                    "w0_med": agg["nonsharing_overlaps"]["median"],
                    "mvar_med": agg["mvar"]["median"],
                    "mvar_std": agg["mvar"]["std"],
                    "mvar_worst_med": agg["mvar_worst"]["median"],
                    "mvar_aw_med": agg["mvar_aw"]["median"],
                    "cvr80_med": agg["cvr80"]["median"],
                    "sop50_med": agg["sop50"]["median"],
                    "sop50_worst_med": agg["sop50_worst"]["median"],
                    "mvar_w5_med": agg["mvar_w5"]["median"],
                    "cvr80_w5_med": agg["cvr80_w5"]["median"],
                    "penetrations_med": agg["penetrations"]["median"],
                    "b_phys_med": agg["b_phys"]["median"],
                    "max_disp_med": agg["max_disp"]["median"],
                    "rms_disp_med": agg["rms_disp"]["median"],
                    "knn_pres_med": agg["knn_pres"]["median"],
                    "elapsed_med": agg["elapsed_sec"]["median"],
                })
                if m_name not in ("greedy_firstfit", "legacy_4dir"):
                    print(
                        f"  {m_name:20s}[med]   : omega={agg['omega']['median']:4.1f} K={agg['used_layers']['median']:4.1f} "
                        f"MVAR={agg['mvar']['median']:.4f} CVR80={agg['cvr80']['median']:.4f} "
                        f"SOP50={agg['sop50']['median']:5.1f} MVARw5={agg['mvar_w5']['median']:.4f} "
                        f"P={agg['penetrations']['median']:6.1f} B={agg['b_phys']['median']:6.1f} "
                        f"maxD={agg['max_disp']['median']:.4f} kNN={agg['knn_pres']['median']:.3f} "
                        f"({agg['elapsed_sec']['median']:.1f}s)",
                        flush=True,
                    )

            summary_datasets[ds_key] = {
                "meta": manifest["datasets"][ds_key],
                "methods": ds_methods_summary,
            }

            # Checkpoint CSVs after every dataset so progress is immediately inspectable
            write_csv(out_dir / "main_comparison.csv", main_rows)
            write_csv(out_dir / "dataset_summary.csv", dataset_summary_rows)

    # Final global audit summary
    total_wall = time.perf_counter() - started_wall
    audit_summary = {
        "total_verified_records": len(all_verified_records),
        "all_verified": all(bool(r["verified"]) for r in all_verified_records),
        "max_overlap_violations": max((int(r["overlap_violations"]) for r in all_verified_records), default=0),
        "max_height_order_violations": max((int(r["height_order_violations"]) for r in all_verified_records), default=0),
        "max_kkt_residual": max((float(r["kkt_max_residual"]) for r in all_verified_records), default=0.0),
        "max_disp_excess": max((float(r["audit"]["max_disp_excess"]) for r in all_verified_records), default=0.0),
        "all_guards_passed": all(bool(r["all_guards_passed"]) for r in all_verified_records),
        "total_wall_seconds": float(total_wall),
    }

    summary_payload = {
        "experiment_id": EXPERIMENT_ID,
        "completed_utc": datetime.now(timezone.utc).isoformat(),
        "provenance": provenance,
        "selected_tau_star": float(tau_star),
        "budget_policy": manifest["budget_policy"],
        "audit_summary": audit_summary,
        "phase2_gate": phase2_gate,
        "datasets": summary_datasets,
    }
    write_json(out_dir / "summary.json", summary_payload)
    print(
        f"\n=== DONE {EXPERIMENT_ID} | verified={audit_summary['total_verified_records']} "
        f"all_ok={audit_summary['all_verified']} | viol={audit_summary['max_overlap_violations']} "
        f"kkt={audit_summary['max_kkt_residual']:.2e} | wall={total_wall:.1f}s ===",
        flush=True,
    )
    return 0 if audit_summary["all_verified"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
