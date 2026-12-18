#!/usr/bin/env python3
"""Phase 1B Step 2 Pilot Verification Runner for Layer-Conditioned Goldilocks
2.5D Co-Layout (visnotes_goldilocks_pilot_01).

Implements research_plan_revision.md (Rev. 4, 2026-12-18, §4.2, §5.2):
  - Single-threaded BLAS strictly enforced before importing numerical libraries.
  - Requires git_dirty=false unless --allow-dirty is explicitly passed.
  - All 7 methods evaluated on the identical normalized unit canvas [0, 1]^2
    and dataset-fixed WYSIWYG step canonical_z_step(K_ref).
  - Unified final Z budget: z_budget_final=8000, seed=0.
  - Representative 4 datasets:
      1. marseille_fixed          (Marseilles '13)
      2. dblp_tvcg                (DBLP-TVCG '15-'17)
      3. dblp_tpami_2020          (DBLP-TPAMI '13-'20)
      4. vispubdata_2010_2021_lcc (Vispubdata '10-'21 LCC)
  - 7 Methods on all 4 datasets (28 runs):
      1. Greedy-FirstFit          (greedy_firstfit, uniform Z, det)
      2. Legacy-4Dir              (legacy_4dir, uniform Z, 8000 iters, seed=0)
      3. Proposed-FixedXY         (proposed_fixedxy, mode="fixed", adaptive Z)
      4. Qu2022-Style-Reg         (qu2022_style_reg, XY-Z paradox contrast)
      5. Blind-Goldilocks-2D      (blind_goldilocks_2d, non-strawman 2D-first)
      6. Proposed Anchored-2.5D   (proposed_anchored_025, tau=0.25)
      7. Proposed Free-2.5D       (proposed_free, tau=inf)
  - Single-removal component ablation on 2 datasets (marseille_fixed, dblp_tvcg)
    x 7 variants (Full + 6 single switches OFF = 14 entries).
  - Full independent audit (STRtree 0 violations, height order 0 violations,
    KKT < 1e-10, 2-tier Goldilocks fairness, 6 anti-clumping perceptual
    readability metrics, triple geometric lower bounds, viewer-ready layout.json)
    + §5.2 Go/No-Go gate summary (gate_summary.json) + report.md skeleton.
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

from experiments.visnotes_co_unfolding import CoUnfoldConfig, solve_qu2022_style_reg
from experiments.visnotes_goldilocks_co_layout import (
    GoldilocksCoLayoutConfig,
    solve_blind_goldilocks_2d,
    solve_goldilocks_co_layout,
)
from experiments.visnotes_readability_metrics import (
    DEFAULT_W_VIS,
    compute_triple_geometric_bounds,
    evaluate_goldilocks_fairness,
    evaluate_readability_metrics,
    normalize_to_unit_canvas,
)
from experiments.visnotes_visibility import (
    DEFAULT_SLICE_WINDOW,
    canonical_z_step,
    evaluate_visibility,
    evaluate_z_slice_window_visibility,
    extract_overlaps_independent,
)
from native.co_unfold_kernel import DEFAULT_LIBRARY as DEFAULT_KERNEL_LIBRARY
from native.compact_search import DEFAULT_LIBRARY as DEFAULT_SEARCH_LIBRARY
from solve_layers_compact import (
    Config,
    clique_witness,
    extract_overlaps_strtree,
    initial_coloring,
    solve,
)
from solve_layers_tree import prepare_problem

EXPERIMENT_ID = "visnotes_goldilocks_pilot_01"
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / EXPERIMENT_ID
REG = 1e-5


@dataclass(frozen=True)
class DatasetSpec:
    key: str
    display_name: str
    short_name: str
    tier: str
    path: Path


DATASET_SPECS: tuple[DatasetSpec, ...] = (
    DatasetSpec(
        key="marseille_fixed",
        display_name="Marseilles '13",
        short_name="Marseilles '13",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "marseille_fixed.json",
    ),
    DatasetSpec(
        key="dblp_tvcg",
        display_name="DBLP-TVCG '15-'17",
        short_name="TVCG '15-'17",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tvcg.json",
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

MAIN_METHOD_ORDER: tuple[tuple[str, str], ...] = (
    ("greedy_firstfit", "Greedy-FirstFit"),
    ("legacy_4dir", "Legacy-4Dir"),
    ("proposed_fixedxy", "Proposed-FixedXY"),
    ("qu2022_style_reg", "Qu2022-Style-Reg"),
    ("blind_goldilocks_2d", "Blind-Goldilocks-2D"),
    ("proposed_anchored_025", "Proposed Anchored-2.5D (0.25)"),
    ("proposed_free", "Proposed Free-2.5D"),
)

ABLATION_DATASETS: tuple[str, ...] = ("marseille_fixed", "dblp_tvcg")

# (variant_key, display_label, config_overrides)
ABLATION_VARIANTS: tuple[tuple[str, str, dict[str, bool]], ...] = (
    ("full", "Full (Free-2.5D)", {}),
    ("wo_preconditioner", "w/o Core-Whisker Preconditioner", {"enable_preconditioner": False}),
    ("wo_starrize", "w/o Dynamic Starrize", {"enable_starrize": False}),
    ("wo_hinge_unfolder", "w/o Z-Hinge Unfolder", {"enable_hinge_unfolder": False}),
    ("wo_layer_masking", "w/o Layer-Conditioned Masking", {"enable_layer_masking": False}),
    ("wo_z_fixed_polish", "w/o Z-Fixed Goldilocks Polish", {"enable_z_fixed_polish": False}),
    ("wo_crossing_z", "w/o Contour-Crossing Z Term", {"enable_crossing_z": False}),
)


def sanitize_json(obj: Any) -> Any:
    """Recursively convert inf/nan/numpy scalars to JSON-safe values."""
    if isinstance(obj, float):
        if math.isinf(obj):
            return "inf" if obj > 0 else "-inf"
        if math.isnan(obj):
            return None
        return obj
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, np.floating):
        return sanitize_json(float(obj))
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return sanitize_json(obj.tolist())
    return obj


def write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json(payload)
    path.write_text(
        json.dumps(clean, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )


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
    git_branch = subprocess.check_output(
        ["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=ROOT, text=True
    ).strip()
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
        "compact_search_library": (
            str(search_lib.relative_to(ROOT).as_posix()) if search_lib.is_relative_to(ROOT) else str(search_lib)
        ),
        "compact_search_sha256": sha256(search_lib.read_bytes()).hexdigest() if search_lib.is_file() else None,
        "co_unfold_kernel_library": (
            str(kernel_lib.relative_to(ROOT).as_posix()) if kernel_lib.is_relative_to(ROOT) else str(kernel_lib)
        ),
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


def _make_initial_nodes_list(unit_data: dict[str, Any]) -> list[dict[str, Any]]:
    return [
        {"id": n["id"], "x": float(n["x"]), "y": float(n["y"])}
        for n in unit_data.get("nodes", ())
    ]


def load_dataset(spec: DatasetSpec) -> dict[str, Any]:
    raw = spec.path.read_bytes()
    data = json.loads(raw.decode("utf-8-sig"))
    unit_data = normalize_to_unit_canvas(data, margin=0.0)

    overlaps_raw = extract_overlaps_strtree(data)
    indep_raw = extract_overlaps_independent(data)
    if tuple(overlaps_raw) != tuple(indep_raw):
        raise RuntimeError(f"{spec.key}: STRtree overlaps differ from independent STRtree overlaps.")
    indep_unit = extract_overlaps_independent(unit_data)
    if tuple(indep_unit) != tuple(indep_raw):
        raise RuntimeError(
            f"{spec.key}: unit-canvas normalization altered overlap pairs ({len(indep_raw)} vs {len(indep_unit)})."
        )

    problem = prepare_problem(unit_data, reg=REG, overlaps=indep_unit)
    dsatur_layers = initial_coloring(problem, "dsatur")
    k_ref = int(dsatur_layers.max()) + 1 if problem.n > 0 else 1
    delta_vis = canonical_z_step(k_ref)

    edge_sets = [frozenset(e.get("nodes", ())) for e in unit_data.get("hyperedges", ())]
    w0_count = sum(1 for a, b in indep_unit if edge_sets[a].isdisjoint(edge_sets[b]))
    faces = sum(1 for e in unit_data.get("hyperedges", ()) if len(e.get("nodes", ())) >= 3)
    omega = len(clique_witness(problem.adjacency, max(1, k_ref))) if problem.n > 0 else 0

    bounds = compute_triple_geometric_bounds(unit_data, overlaps=indep_unit)
    ref_read = evaluate_readability_metrics(
        unit_data,
        dsatur_layers,
        None,
        delta_vis=delta_vis,
        w_vis=DEFAULT_W_VIS,
        normalize_canvas="never",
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
        "vertex_count": len(unit_data["nodes"]),
        "hyperedge_count": len(unit_data["hyperedges"]),
        "face_count": faces,
        "overlap_count": len(indep_unit),
        "nonsharing_overlap_count": w0_count,
        "w0_ratio": (w0_count / len(indep_unit)) if indep_unit else 0.0,
        "init_omega": omega,
        "k_ref": k_ref,
        "delta_vis": delta_vis,
        "triple_bounds_init": bounds,
        "ref_readability": ref_read,
        "raw_data": data,
        "unit_data": unit_data,
        "overlaps": indep_unit,
        "problem": problem,
    }


def _compute_displacement_stats(
    unit_data: dict[str, Any],
    layout: dict[str, Any],
) -> dict[str, float]:
    ref_map = {n["id"]: (float(n["x"]), float(n["y"])) for n in unit_data.get("nodes", ())}
    disps: list[float] = []
    for n in layout.get("nodes", ()):
        nid = n["id"]
        if nid in ref_map:
            rx, ry = ref_map[nid]
            disps.append(math.hypot(float(n["x"]) - rx, float(n["y"]) - ry))
    if not disps:
        return {"max": 0.0, "rms": 0.0, "mean": 0.0, "median": 0.0, "p95": 0.0, "moved_ratio": 0.0}
    arr = np.asarray(disps, dtype=np.float64)
    return {
        "max": float(arr.max()),
        "rms": float(math.sqrt(float(np.mean(arr * arr)))),
        "mean": float(arr.mean()),
        "median": float(np.median(arr)),
        "p95": float(np.percentile(arr, 95)),
        "moved_ratio": float(np.mean(arr > 1e-6)),
    }


def audit_and_package_record(
    ds: dict[str, Any],
    layout: dict[str, Any],
    *,
    method: str,
    display_method: str,
    case_tag: str,
    mode: str,
    tau_val: float,
    seed: int | None,
    elapsed_sec: float,
    expect_adaptive: bool,
    require_fairness: bool,
    provenance: dict[str, Any],
    kkt_max_residual: float = 0.0,
    solver_meta: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Run full independent audit (STRtree, visibility, Z-slice, 6 readability metrics,
    2-tier Goldilocks fairness, triple geometric bounds) directly on saved layout."""
    # Ensure viewer-required metadata exist on layout
    if "initial_nodes" not in layout or not isinstance(layout["initial_nodes"], list):
        layout["initial_nodes"] = _make_initial_nodes_list(ds["unit_data"])

    layers_arr = np.array([int(e["layer"]) for e in layout["hyperedges"]], dtype=np.int64)
    k_used = int(layers_arr.max()) + 1 if len(layers_arr) else 0
    if "layer_heights" not in layout or not isinstance(layout["layer_heights"], list):
        layout["layer_heights"] = [float(i) for i in range(k_used)]
    heights_arr = np.asarray(layout["layer_heights"], dtype=np.float64)

    zs = layout.get("z_spacing")
    if not isinstance(zs, dict):
        raise RuntimeError(f"{ds['key']}/{case_tag}: missing layout['z_spacing']")
    if abs(float(zs.get("z_step_ratio", -1.0)) - float(ds["delta_vis"])) > 1e-12:
        raise RuntimeError(
            f"{ds['key']}/{case_tag}: z_step_ratio mismatch {zs.get('z_step_ratio')} vs {ds['delta_vis']}"
        )
    if int(zs.get("k_ref", -1)) != int(ds["k_ref"]):
        raise RuntimeError(f"{ds['key']}/{case_tag}: k_ref mismatch {zs.get('k_ref')} vs {ds['k_ref']}")

    if len(layout["initial_nodes"]) != ds["vertex_count"]:
        raise RuntimeError(
            f"{ds['key']}/{case_tag}: initial_nodes count mismatch ({len(layout['initial_nodes'])} vs {ds['vertex_count']})"
        )

    # Independent STRtree overlap extraction & violation check
    indep_ov = extract_overlaps_independent(layout)
    indep_viol = sum(1 for a, b in indep_ov if layers_arr[a] == layers_arr[b])
    if indep_viol != 0:
        raise RuntimeError(f"{ds['key']}/{case_tag}: independent STRtree overlap violations={indep_viol}")

    edge_sets = [frozenset(e.get("nodes", ())) for e in layout.get("hyperedges", ())]
    w0_ov = sum(1 for a, b in indep_ov if edge_sets[a].isdisjoint(edge_sets[b]))

    # Independent visibility (uniform and adaptive) + Z-slice window
    vis_u = evaluate_visibility(layout, layers_arr, None, z_step_ratio=ds["delta_vis"], overlaps=indep_ov)
    vis_a = evaluate_visibility(layout, layers_arr, heights_arr, z_step_ratio=ds["delta_vis"], overlaps=indep_ov)
    zsw_u = evaluate_z_slice_window_visibility(
        layout, layers_arr, None, z_step_ratio=ds["delta_vis"], window_size=DEFAULT_SLICE_WINDOW
    )
    zsw_a = evaluate_z_slice_window_visibility(
        layout, layers_arr, heights_arr, z_step_ratio=ds["delta_vis"], window_size=DEFAULT_SLICE_WINDOW
    )

    if int(vis_a["overlap_violation_count"]) != 0:
        raise RuntimeError(f"{ds['key']}/{case_tag}: vis_a overlap_violation_count={vis_a['overlap_violation_count']}")
    if int(vis_a["height_order_violation_count"]) != 0:
        raise RuntimeError(
            f"{ds['key']}/{case_tag}: height_order_violation_count={vis_a['height_order_violation_count']}"
        )
    exp_h = float(max(0, int(vis_a["num_layers"]) - 1))
    if abs(float(vis_a["total_height"]) - exp_h) > 1e-8:
        raise RuntimeError(f"{ds['key']}/{case_tag}: total_height={vis_a['total_height']} != {exp_h}")

    if expect_adaptive and float(kkt_max_residual) >= 1e-10:
        raise RuntimeError(f"{ds['key']}/{case_tag}: kkt_max_residual={kkt_max_residual} >= 1e-10")

    # 2-tier Goldilocks fairness directly against raw input data
    fair = evaluate_goldilocks_fairness(
        ds["raw_data"],
        layout,
        layers=layers_arr,
        mode=mode,
        tau=None if math.isinf(tau_val) else float(tau_val),
        k_ref=ds["k_ref"],
        delta_vis=ds["delta_vis"],
    )
    if require_fairness and not bool(fair["passed"]):
        raise RuntimeError(
            f"{ds['key']}/{case_tag}: Goldilocks fairness FAILED: {fair['violations']}"
        )

    # All 6 anti-clumping readability metrics (normalize_canvas="auto" handles out-of-box Qu2022 safely;
    # for unit-box layouts, "auto" is an exact no-op!)
    read = evaluate_readability_metrics(
        layout,
        layers_arr,
        heights_arr,
        delta_vis=ds["delta_vis"],
        ref_data=ds["unit_data"],
        w_vis=DEFAULT_W_VIS,
        normalize_canvas="auto",
    )

    # Triple geometric lower bounds on output layout
    bounds = compute_triple_geometric_bounds(layout, overlaps=indep_ov)
    disp = _compute_displacement_stats(ds["unit_data"], layout)

    ref_rd = ds["ref_readability"]
    ref_x2d = int(ref_rd["contour_crossings_2d"])
    ref_x25d = float(ref_rd["contour_crossings_25d"])
    ref_x25d_w5 = float(ref_rd["contour_crossings_25d_window"])

    inv1 = fair["invariants"]["invariant_1"]
    inv2 = fair["invariants"]["invariant_2"]
    inv3 = fair["invariants"]["invariant_3"]
    inv4 = fair["invariants"]["invariant_4"]

    z_verified = bool(
        indep_viol == 0
        and int(vis_a["overlap_violation_count"]) == 0
        and int(vis_a["height_order_violation_count"]) == 0
        and (not expect_adaptive or float(kkt_max_residual) < 1e-10)
    )
    verified = bool(z_verified and (bool(fair["passed"]) if require_fairness else True))

    return {
        "dataset": ds["key"],
        "display_name": ds["display_name"],
        "short_name": ds["short_name"],
        "tier": ds["tier"],
        "method": method,
        "display_method": display_method,
        "case_tag": case_tag,
        "mode": mode,
        "tau": "inf" if math.isinf(tau_val) else float(tau_val),
        "tau_label": "inf" if math.isinf(tau_val) else f"{float(tau_val):.2f}",
        "seed": seed,
        "k_ref": int(ds["k_ref"]),
        "delta_vis": float(ds["delta_vis"]),
        "input_sha256": ds["input_sha256"],
        "git_commit": provenance["git_commit"],
        "git_dirty": provenance["git_dirty"],
        "verified": verified,
        "z_verified": z_verified,
        "require_fairness": bool(require_fairness),
        # Layer counts & triple bounds
        "init_omega": int(ds["init_omega"]),
        "omega": int(bounds["omega_0"]),
        "omega_sh_conv": int(bounds["omega_sh_conv"]),
        "k_ang": int(bounds["k_ang"]),
        "k_ang_regular": int(bounds["k_ang_regular"]),
        "k_pack": int(bounds["k_pack"]),
        "k_pack_min": int(bounds["k_pack_min"]),
        "k_pack_target": int(bounds["k_pack_target"]),
        "simple_lower_bound": int(bounds["simple_lower_bound"]),
        "convex_lower_bound": int(bounds["convex_lower_bound"]),
        "regime": str(bounds["regime"]),
        "used_layers": int(vis_a["used_layer_count"]),
        "num_layers": int(vis_a["num_layers"]),
        "total_height": float(vis_a["total_height"]),
        "init_total_overlaps": int(ds["overlap_count"]),
        "total_overlaps": int(len(indep_ov)),
        "init_nonsharing_overlaps": int(ds["nonsharing_overlap_count"]),
        "nonsharing_overlaps": int(w0_ov),
        "overlap_violations": int(indep_viol),
        "height_order_violations": int(vis_a["height_order_violation_count"]),
        # 2.5D Visibility & structure
        "mvar": float(vis_a["mvar"]),
        "mvar_uniform": float(vis_u["mvar"]),
        "mvar_worst": float(vis_a["mvar_worst"]),
        "mvar_aw": float(vis_a["mvar_area_weighted"]),
        "cvr80": float(vis_a["cvr80"]),
        "cvr80_worst": float(vis_a["cvr80_worst"]),
        "sop50": int(vis_a["sop50"]),
        "sop50_ratio": float(vis_a["sop50_ratio"]),
        "mvar_w5": float(zsw_a["mvar_w"]),
        "mvar_w5_uniform": float(zsw_u["mvar_w"]),
        "cvr80_w5": float(zsw_a["cvr80_w"]),
        "penetrations": int(vis_a["penetration_count"]),
        "b_phys": float(vis_a["b_phys"]),
        "b_phys_uniform": float(vis_u["b_phys"]),
        # 6 Anti-Clumping Perceptual Readability Metrics (§4.2)
        "x2d": int(read["contour_crossings_2d"]),
        "x2d_ref": ref_x2d,
        "x2d_reduction_pct": float(read.get("contour_crossings_2d_reduction_pct", 0.0)),
        "x25d": float(read["contour_crossings_25d"]),
        "x25d_ref": ref_x25d,
        "x25d_reduction_pct": (100.0 * (ref_x25d - float(read["contour_crossings_25d"])) / ref_x25d) if ref_x25d > 0 else 0.0,
        "x25d_w5": float(read["contour_crossings_25d_window"]),
        "x25d_w5_ref": ref_x25d_w5,
        "x25d_w5_reduction_pct": (
            (100.0 * (ref_x25d_w5 - float(read["contour_crossings_25d_window"])) / ref_x25d_w5)
            if ref_x25d_w5 > 0
            else 0.0
        ),
        "cov_canvas": float(read["canvas_coverage_ratio"]),
        "empty_cell_ratio": float(read["empty_cell_ratio_16x16"]),
        "top15_conc": float(read["top15_area_face_concentration"]),
        "r_med_pt": float(read["median_radius_pt"]),
        "r_p10_pt": float(read["p10_radius_pt"]),
        "stroke_coalescence_ratio": float(read["stroke_coalescence_ratio"]),
        "coalesced_face_ratio": float(read["coalesced_face_ratio"]),
        "non_convex_ratio": float(read["non_convex_ratio"]),
        "theta_p10_deg": float(read["min_angle_p10_deg"]),
        "theta_med_deg": float(read["min_angle_median_deg"]),
        "mean_solidity": float(read["mean_solidity"]),
        "iso_mean": float(read["iso_mean"]),
        "iso_median": float(read["iso_median"]),
        "self_intersections": int(inv3["self_intersection_count"]),
        "invalid_faces": int(inv3["invalid_face_count"]),
        "non_ccw_faces": int(inv3["non_ccw_face_count"]),
        "d_clr_med": (
            float(read["same_layer_min_clearance_median"])
            if read["same_layer_min_clearance_median"] is not None
            else None
        ),
        "d_clr_p10": (
            float(read["same_layer_min_clearance_p10"])
            if read["same_layer_min_clearance_p10"] is not None
            else None
        ),
        "pillar_to_contour_ink_ratio": float(read["pillar_to_contour_ink_ratio"]),
        # 2-tier Goldilocks Fairness summary
        "fairness_passed": bool(fair["passed"]),
        "inv1_passed": bool(inv1["passed"]),
        "inv2_passed": bool(inv2["passed"]),
        "inv3_passed": bool(inv3["passed"]),
        "inv4_passed": bool(inv4["passed"]),
        "fairness_violations": "; ".join(fair["violations"]),
        "span": float(inv1["span"]),
        "median_area": float(inv2["median_area"]),
        "median_area_ref": float(inv2["median_area_ref"]),
        "median_area_target": float(inv2["median_area_target"]),
        "median_area_ratio_to_ref": (
            float(inv2["median_area"]) / float(inv2["median_area_ref"])
            if float(inv2["median_area_ref"]) > 0
            else 0.0
        ),
        "total_area": float(inv2["total_area"]),
        "total_area_ref": float(inv2["total_area_ref"]),
        "total_area_target": float(inv2["total_area_target"]),
        "indiv_min_violations": int(inv2["indiv_min_violations"]),
        "indiv_max_violations": int(inv2["indiv_max_violations"]),
        "min_vertex_distance": inv2["min_vertex_distance"],
        # Displacement on unit canvas
        "max_disp": float(disp["max"]),
        "rms_disp": float(disp["rms"]),
        "mean_disp": float(disp["mean"]),
        "p95_disp": float(disp["p95"]),
        "moved_ratio": float(disp["moved_ratio"]),
        # Solver metadata
        "kkt_max_residual": float(kkt_max_residual),
        "elapsed_sec": float(elapsed_sec),
        "solver_meta": solver_meta or {},
    }


def run_greedy_firstfit(ds: dict[str, Any], search_lib: Path) -> tuple[dict[str, Any], float, dict[str, Any]]:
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
    out, rep = solve(ds["unit_data"], cfg, overlaps=ds["overlaps"], backend="native", native_library=search_lib)
    out_meta = dict(out)
    k_used = int(max((int(e["layer"]) for e in out_meta["hyperedges"]), default=-1)) + 1
    out_meta["initial_nodes"] = _make_initial_nodes_list(ds["unit_data"])
    out_meta["layer_heights"] = [float(i) for i in range(k_used)]
    out_meta["z_spacing"] = {
        "mode": "uniform",
        "z_step_ratio": float(ds["delta_vis"]),
        "k_ref": int(ds["k_ref"]),
    }
    return out_meta, time.perf_counter() - t0, {"solver_iterations": int(rep.get("iterations", 0))}


def run_legacy_4dir(
    ds: dict[str, Any],
    *,
    budget: int,
    seed: int,
    search_lib: Path,
) -> tuple[dict[str, Any], float, dict[str, Any]]:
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
    out, rep = solve(ds["unit_data"], cfg, overlaps=ds["overlaps"], backend="native", native_library=search_lib)
    out_meta = dict(out)
    k_used = int(max((int(e["layer"]) for e in out_meta["hyperedges"]), default=-1)) + 1
    out_meta["initial_nodes"] = _make_initial_nodes_list(ds["unit_data"])
    out_meta["layer_heights"] = [float(i) for i in range(k_used)]
    out_meta["z_spacing"] = {
        "mode": "uniform",
        "z_step_ratio": float(ds["delta_vis"]),
        "k_ref": int(ds["k_ref"]),
    }
    return out_meta, time.perf_counter() - t0, {"solver_iterations": int(rep.get("iterations", 0))}


def run_qu2022_contrast(
    ds: dict[str, Any],
    *,
    budget: int,
    seed: int,
    search_lib: Path,
    kernel_lib: Path,
) -> tuple[dict[str, Any], float, float, dict[str, Any]]:
    t0 = time.perf_counter()
    cfg = CoUnfoldConfig(
        tau=math.inf,
        mode="free",
        t_alt=1,
        z_budget_mid=min(2000, budget),
        z_budget_final=int(budget),
        include_initial_nodes=True,
        seed=int(seed),
        backend="auto",
        native_library=search_lib,
        kernel_library=kernel_lib,
    )
    out, rep = solve_qu2022_style_reg(
        ds["unit_data"],
        cfg,
        k_ref=ds["k_ref"],
        delta_vis=ds["delta_vis"],
    )
    out_meta = dict(out)
    out_meta["initial_nodes"] = _make_initial_nodes_list(ds["unit_data"])
    kkt_res = float(rep.get("adaptive_z_spacing", {}).get("kkt_max_residual", 0.0))
    meta = {
        "qu2022_status": rep.get("qu2022_status"),
        "qu2022_elapsed_seconds": rep.get("qu2022_elapsed_seconds"),
    }
    return out_meta, time.perf_counter() - t0, kkt_res, meta


def _extract_kkt(rep: dict[str, Any]) -> float:
    sp = rep.get("spacing")
    if isinstance(sp, dict) and sp.get("kkt_max_residual") is not None:
        return float(sp["kkt_max_residual"])
    return 0.0


def flatten_csv_row(rec: dict[str, Any], extra: dict[str, Any] | None = None) -> dict[str, Any]:
    row = {
        "dataset": rec["dataset"],
        "display_name": rec["display_name"],
        "tier": rec["tier"],
        "method": rec["method"],
        "display_method": rec["display_method"],
        "case_tag": rec["case_tag"],
        "mode": rec["mode"],
        "tau": rec["tau_label"],
        "seed": "" if rec["seed"] is None else int(rec["seed"]),
        "k_ref": int(rec["k_ref"]),
        "delta_vis": float(rec["delta_vis"]),
        "verified": bool(rec["verified"]),
        "z_verified": bool(rec["z_verified"]),
        "fairness_passed": bool(rec["fairness_passed"]),
        "fairness_violations": rec["fairness_violations"],
        "regime": rec["regime"],
        "init_omega": int(rec["init_omega"]),
        "omega": int(rec["omega"]),
        "omega_sh_conv": int(rec["omega_sh_conv"]),
        "k_ang": int(rec["k_ang"]),
        "k_ang_regular": int(rec["k_ang_regular"]),
        "k_pack": int(rec["k_pack"]),
        "k_pack_min": int(rec["k_pack_min"]),
        "used_layers": int(rec["used_layers"]),
        "init_total_overlaps": int(rec["init_total_overlaps"]),
        "total_overlaps": int(rec["total_overlaps"]),
        "nonsharing_overlaps": int(rec["nonsharing_overlaps"]),
        "overlap_violations": int(rec["overlap_violations"]),
        "self_intersections": int(rec["self_intersections"]),
        "non_ccw_faces": int(rec["non_ccw_faces"]),
        "mvar": float(rec["mvar"]),
        "mvar_uniform": float(rec["mvar_uniform"]),
        "cvr80": float(rec["cvr80"]),
        "sop50": int(rec["sop50"]),
        "mvar_w5": float(rec["mvar_w5"]),
        "cvr80_w5": float(rec["cvr80_w5"]),
        "penetrations": int(rec["penetrations"]),
        "b_phys": float(rec["b_phys"]),
        "x2d": int(rec["x2d"]),
        "x2d_ref": int(rec["x2d_ref"]),
        "x2d_reduction_pct": float(rec["x2d_reduction_pct"]),
        "x25d": float(rec["x25d"]),
        "x25d_reduction_pct": float(rec["x25d_reduction_pct"]),
        "x25d_w5": float(rec["x25d_w5"]),
        "x25d_w5_reduction_pct": float(rec["x25d_w5_reduction_pct"]),
        "cov_canvas": float(rec["cov_canvas"]),
        "empty_cell_ratio": float(rec["empty_cell_ratio"]),
        "top15_conc": float(rec["top15_conc"]),
        "r_med_pt": float(rec["r_med_pt"]),
        "r_p10_pt": float(rec["r_p10_pt"]),
        "stroke_coalescence_ratio": float(rec["stroke_coalescence_ratio"]),
        "coalesced_face_ratio": float(rec["coalesced_face_ratio"]),
        "non_convex_ratio": float(rec["non_convex_ratio"]),
        "theta_p10_deg": float(rec["theta_p10_deg"]),
        "theta_med_deg": float(rec["theta_med_deg"]),
        "mean_solidity": float(rec["mean_solidity"]),
        "iso_mean": float(rec["iso_mean"]),
        "d_clr_med": "" if rec["d_clr_med"] is None else float(rec["d_clr_med"]),
        "pillar_to_contour_ink_ratio": float(rec["pillar_to_contour_ink_ratio"]),
        "span": float(rec["span"]),
        "median_area": float(rec["median_area"]),
        "median_area_ratio_to_ref": float(rec["median_area_ratio_to_ref"]),
        "total_area": float(rec["total_area"]),
        "max_disp": float(rec["max_disp"]),
        "rms_disp": float(rec["rms_disp"]),
        "kkt_max_residual": float(rec["kkt_max_residual"]),
        "elapsed_sec": float(rec["elapsed_sec"]),
    }
    if extra:
        row.update(extra)
    return row


def evaluate_rev4_gate(
    main_by_ds: dict[str, dict[str, dict[str, Any]]],
    datasets: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Evaluate research_plan_revision.md Rev. 4 §5.2 Go/No-Go Gates A, B, C, D."""
    gate_a: dict[str, Any] = {}
    gate_b: dict[str, Any] = {}
    gate_c: dict[str, Any] = {}

    if "marseille_fixed" in main_by_ds and "proposed_free" in main_by_ds["marseille_fixed"]:
        m_free = main_by_ds["marseille_fixed"]["proposed_free"]
        m_fix = main_by_ds["marseille_fixed"]["proposed_fixedxy"]
        gate_a["marseille_fixed"] = {
            "cov_before": float(m_fix["cov_canvas"]),
            "cov_after": float(m_free["cov_canvas"]),
            "cov_ge_055": bool(float(m_free["cov_canvas"]) >= 0.55),
            "empty_cell_before": float(m_fix["empty_cell_ratio"]),
            "empty_cell_after": float(m_free["empty_cell_ratio"]),
            "empty_cell_le_045": bool(float(m_free["empty_cell_ratio"]) <= 0.45),
            "r_med_pt": float(m_free["r_med_pt"]),
            "r_med_pt_ge_20": bool(float(m_free["r_med_pt"]) >= 2.0),
        }
        gate_b["marseille_fixed"] = {
            "k_fixed": int(m_fix["used_layers"]),
            "k_free": int(m_free["used_layers"]),
            "k_le_12": bool(int(m_free["used_layers"]) <= 12),
            "k_reduction_pct": 100.0 * (int(m_fix["used_layers"]) - int(m_free["used_layers"])) / max(1, int(m_fix["used_layers"])),
            "x2d_reduction_pct": float(m_free["x2d_reduction_pct"]),
            "x2d_reduction_ge_80pct": bool(float(m_free["x2d_reduction_pct"]) >= 80.0),
            "theta_p10_deg": float(m_free["theta_p10_deg"]),
            "theta_p10_ge_25": bool(float(m_free["theta_p10_deg"]) >= 25.0),
            "bounds": {
                "omega_sh_conv": int(m_free["omega_sh_conv"]),
                "k_ang": int(m_free["k_ang"]),
                "k_ang_regular": int(m_free["k_ang_regular"]),
                "k_pack": int(m_free["k_pack"]),
            },
        }

    if "dblp_tvcg" in main_by_ds and "proposed_free" in main_by_ds["dblp_tvcg"]:
        t_free = main_by_ds["dblp_tvcg"]["proposed_free"]
        t_fix = main_by_ds["dblp_tvcg"]["proposed_fixedxy"]
        gate_a["dblp_tvcg"] = {
            "cov_before": float(t_fix["cov_canvas"]),
            "cov_after": float(t_free["cov_canvas"]),
            "r_med_pt": float(t_free["r_med_pt"]),
            "r_med_pt_ge_20": bool(float(t_free["r_med_pt"]) >= 2.0),
        }
        gate_b["dblp_tvcg"] = {
            "k_fixed": int(t_fix["used_layers"]),
            "k_free": int(t_free["used_layers"]),
            "k_le_6": bool(int(t_free["used_layers"]) <= 6),
            "k_le_9_practical": bool(int(t_free["used_layers"]) <= 9),
            "x2d_reduction_pct": float(t_free["x2d_reduction_pct"]),
            "x2d_reduction_ge_50pct": bool(float(t_free["x2d_reduction_pct"]) >= 50.0),
            "x25d_reduction_pct": float(t_free["x25d_reduction_pct"]),
            "theta_p10_deg": float(t_free["theta_p10_deg"]),
            "theta_p10_ge_25": bool(float(t_free["theta_p10_deg"]) >= 25.0),
            "bounds": {
                "omega_sh_conv": int(t_free["omega_sh_conv"]),
                "k_ang": int(t_free["k_ang"]),
                "k_ang_regular": int(t_free["k_ang_regular"]),
                "k_pack": int(t_free["k_pack"]),
            },
        }

    for ds_key, k_target in (("dblp_tpami_2020", 30), ("vispubdata_2010_2021_lcc", 25)):
        if ds_key in main_by_ds and "proposed_free" in main_by_ds[ds_key]:
            d_free = main_by_ds[ds_key]["proposed_free"]
            d_fix = main_by_ds[ds_key]["proposed_fixedxy"]
            gate_a[ds_key] = {
                "cov_before": float(d_fix["cov_canvas"]),
                "cov_after": float(d_free["cov_canvas"]),
                "cov_ge_045": bool(float(d_free["cov_canvas"]) >= 0.45),
                "r_med_pt_before": float(d_fix["r_med_pt"]),
                "r_med_pt_after": float(d_free["r_med_pt"]),
                "r_med_pt_ge_20": bool(float(d_free["r_med_pt"]) >= 2.0),
            }
            gate_b[ds_key] = {
                "k_fixed": int(d_fix["used_layers"]),
                "k_free": int(d_free["used_layers"]),
                "k_target": int(k_target),
                "k_le_target": bool(int(d_free["used_layers"]) <= k_target),
                "k_reduction_pct": 100.0 * (int(d_fix["used_layers"]) - int(d_free["used_layers"])) / max(1, int(d_fix["used_layers"])),
                "x2d_reduction_pct": float(d_free["x2d_reduction_pct"]),
                "x2d_reduction_ge_40pct": bool(float(d_free["x2d_reduction_pct"]) >= 40.0),
                "x25d_reduction_pct": float(d_free["x25d_reduction_pct"]),
                "theta_p10_deg": float(d_free["theta_p10_deg"]),
                "bounds": {
                    "omega_sh_conv": int(d_free["omega_sh_conv"]),
                    "k_ang": int(d_free["k_ang"]),
                    "k_ang_regular": int(d_free["k_ang_regular"]),
                    "k_pack": int(d_free["k_pack"]),
                },
            }

    # Gate C: Causal superiority over non-strawman Blind-Goldilocks-2D across all datasets
    for ds_key, methods in main_by_ds.items():
        if "proposed_free" in methods and "blind_goldilocks_2d" in methods:
            pf = methods["proposed_free"]
            bl = methods["blind_goldilocks_2d"]
            gate_c[ds_key] = {
                "k_free": int(pf["used_layers"]),
                "k_blind": int(bl["used_layers"]),
                "beats_blind_k": bool(int(pf["used_layers"]) < int(bl["used_layers"])),
                "mvar_free": float(pf["mvar"]),
                "mvar_blind": float(bl["mvar"]),
                "beats_blind_mvar": bool(float(pf["mvar"]) > float(bl["mvar"])),
                "mvar_w5_free": float(pf["mvar_w5"]),
                "mvar_w5_blind": float(bl["mvar_w5"]),
                "beats_blind_mvar_w5": bool(float(pf["mvar_w5"]) > float(bl["mvar_w5"])),
                "x2d_free": int(pf["x2d"]),
                "x2d_blind": int(bl["x2d"]),
                "beats_blind_x2d": bool(int(pf["x2d"]) < int(bl["x2d"])),
                "x25d_free": float(pf["x25d"]),
                "x25d_blind": float(bl["x25d"]),
                "beats_blind_x25d": bool(float(pf["x25d"]) < float(bl["x25d"])),
                "theta_p10_free": float(pf["theta_p10_deg"]),
                "theta_p10_blind": float(bl["theta_p10_deg"]),
                "beats_blind_theta_p10": bool(float(pf["theta_p10_deg"]) > float(bl["theta_p10_deg"])),
            }

    return {
        "evaluated_utc": datetime.now(timezone.utc).isoformat(),
        "gate_a_spatial_expansion": gate_a,
        "gate_b_layer_and_crossings": gate_b,
        "gate_c_vs_blind_goldilocks_2d": gate_c,
        "gate_d_visual_audit_status": "pending_visual_reporter",
        "all_datasets_beat_blind_k": bool(gate_c) and all(v["beats_blind_k"] for v in gate_c.values()),
        "all_datasets_beat_blind_x25d": bool(gate_c) and all(v["beats_blind_x25d"] for v in gate_c.values()),
    }


def _fmt_float(val: float | None, digits: int = 4) -> str:
    if val is None:
        return "—"
    return f"{float(val):.{digits}f}"


def generate_report_md(
    *,
    out_dir: Path,
    provenance: dict[str, Any],
    datasets: dict[str, dict[str, Any]],
    main_by_ds: dict[str, dict[str, dict[str, Any]]],
    ablation_by_ds: dict[str, list[dict[str, Any]]],
    gate_summary: dict[str, Any],
    all_records: list[dict[str, Any]],
    total_elapsed: float,
    args: argparse.Namespace,
) -> str:
    n_total = len(all_records)
    n_verified = sum(1 for r in all_records if r["verified"])
    n_fair_req = sum(1 for r in all_records if r["require_fairness"])
    n_fair_pass = sum(1 for r in all_records if r["require_fairness"] and r["fairness_passed"])
    max_kkt = max((float(r["kkt_max_residual"]) for r in all_records), default=0.0)
    total_ov_viol = sum(int(r["overlap_violations"]) for r in all_records)
    total_ho_viol = sum(int(r["height_order_violations"]) for r in all_records)

    lines: list[str] = []
    lines.append(f"# 実験報告 {EXPERIMENT_ID}（改訂第 4 版 Phase 1B 層条件付き Goldilocks 2.5D 連成展開パイロット）")
    lines.append("")
    lines.append("## 0. 着手前確認パス・適用ルール・来歴")
    lines.append("")
    lines.append("- **作業ツリー**: `c:\\Users\\shink\\evico\\layered-hyper-graph-visualization`")
    lines.append("- **確認済み必読文書**:")
    lines.append("  - `c:\\Users\\shink\\evico\\layered-hyper-graph-visualization\\AGENTS.md`")
    lines.append("  - `c:\\Users\\shink\\evico\\layered-hyper-graph-visualization\\.agents\\skills\\run-experiment\\SKILL.md`")
    lines.append("  - `c:\\Users\\shink\\evico\\layered-hyper-graph-visualization\\.agents\\skills\\report-experiment-to-esa\\SKILL.md`")
    lines.append("  - `c:\\Users\\shink\\evico\\layered-hyper-graph-visualization\\research_plan_revision.md`（改訂第 4 版 `/boost`, 2026-12-18）")
    lines.append("- **適用ルール遵守**: 所有ファイル（`experiments/visnotes_goldilocks_pilot_01/run_pilot.py`, `results/experiments/visnotes_goldilocks_pilot_01/**`）のみ作成・編集し、原本データ・既存表示用 JSON・過去実験結果・既存ソルバー・`pacificvis2027-visnotes-dan`・git 操作・esa 投稿には一切触れていない。")
    lines.append(f"- **Git ブランチ / コミット / Clean 状態**: `{provenance['git_branch']}` @ `{provenance['git_commit'][:12]}` (`git_dirty={provenance['git_dirty']}`)")
    lines.append(f"- **単一スレッド BLAS**: `{json.dumps(THREAD_LIMITS, ensure_ascii=False)}`")
    lines.append(f"- **統一計算予算・条件**: 単位キャンバス $[0,1]^2$ 正規化・データセット固定ステップ $\\delta_{{\\mathrm{{vis}}}}(K_{{\\mathrm{{ref}}}})$・統一最終 Z 予算 `z_budget_final={args.z_budget_final}`・`t_outer={args.t_outer}`・`seed={args.seed}`・総実測時間 `{total_elapsed:.1f} s`")
    lines.append(f"- **独立監査サマリ**: **全 {n_verified}/{n_total} 件 `verified=True`**（厳密 2 階層フェアネス対象 **{n_fair_pass}/{n_fair_req} 件 PASS**、独立 `STRtree` 同層重なり違反 `{total_ov_viol}`、高さ順序違反 `{total_ho_viol}`、KKT 最大残差 `{max_kkt:.3e} < 1e-10`）。")
    lines.append("")
    lines.append("## 1. 実験目的・対象データセットと 3 重幾何下界（命題 1）")
    lines.append("")
    lines.append("改訂第 4 版研究計画（`research_plan_revision.md` §4.2, §5.2）に基づき、お団子 3 層ロックを解除する統合ソルバー `experiments/visnotes_goldilocks_co_layout.py`（Block-Cut Preconditioner＋単調放射ソフト圧縮ハイブリッド開始・動的 `starrize`＋2-opt・3 階層アンカー Hinge Unfolder・C++17 ABI v2 層条件付き Goldilocks 整形・Z 固定 Polish・輪郭交差対応 Z＋Water-Filling）の有効性を、代表 4 データ×7 手法および代表 2 データ×7 構成単一除去アブレーションで検証した。")
    lines.append("")
    lines.append("| データセット | 区分 | $|V|$ | $|E|$ | 面数 | 初期重なり $|C_0|$ | $W=0$ 比率 | $\\omega_0$ | $K_{\\mathrm{ref}}$ | $\\delta_{\\mathrm{vis}}$ | $\\omega_{\\mathrm{sh}}^{\\mathrm{conv}}$ | $K_{\\mathrm{ang}}$ | $K_{\\mathrm{ang}}^{\\mathrm{reg}}$ | $K_{\\mathrm{pack}}$ | レジーム | 入力 SHA-256 (先頭12) |")
    lines.append("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |")
    for spec in DATASET_SPECS:
        if spec.key not in datasets:
            continue
        ds = datasets[spec.key]
        tb = ds["triple_bounds_init"]
        lines.append(
            f"| {ds['display_name']} | {ds['tier']} | {ds['vertex_count']} | {ds['hyperedge_count']} | {ds['face_count']} "
            f"| {ds['overlap_count']} | {100.0 * ds['w0_ratio']:.1f}% | {ds['init_omega']} | {ds['k_ref']} "
            f"| {ds['delta_vis']:.5f} | {tb['omega_sh_conv']} | {tb['k_ang']} | {tb['k_ang_regular']} "
            f"| {tb['k_pack']} | {tb['regime']} | `{ds['input_sha256'][:12]}` |"
        )
    lines.append("")

    lines.append("## 2. 代表 4 データ × 7 手法 総合比較結果（従来可視性 ＋ 新設 6 脱お団子知覚指標）")
    lines.append("")
    for spec in DATASET_SPECS:
        if spec.key not in main_by_ds:
            continue
        ds = datasets[spec.key]
        lines.append(f"### 2.{list(datasets.keys()).index(spec.key) + 1} {ds['display_name']}（$K_{{\\mathrm{{ref}}}}={ds['k_ref']}$, $\\delta_{{\\mathrm{{vis}}}}={ds['delta_vis']:.5f}$）")
        lines.append("")
        lines.append("| 手法 | $K$ | $\\omega$ | MVAR | CVR80 | MVARw5 | SOP50 | $B_{\\mathrm{phys}}$ | $X_{\\mathrm{2D}}$ (削減率) | $X_{\\mathrm{2.5D}}$ | $\\mathrm{Cov}$ | $r_{\\mathrm{med}}^{\\mathrm{pt}}$ | $\\theta_{p10}$ | $d_{\\mathrm{clr}}$ | 自己交差 | 2層公平 | 時間(s) |")
        lines.append("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |")
        for mkey, _ in MAIN_METHOD_ORDER:
            r = main_by_ds[spec.key].get(mkey)
            if r is None:
                continue
            fair_str = "PASS" if r["fairness_passed"] else f"FAIL({r['self_intersections']}SI)"
            lines.append(
                f"| {r['display_method']} | {r['used_layers']} | {r['omega']} "
                f"| {r['mvar']:.4f} | {r['cvr80']:.4f} | {r['mvar_w5']:.4f} | {r['sop50']} | {r['b_phys']:.1f} "
                f"| {r['x2d']} ({r['x2d_reduction_pct']:+.1f}%) | {r['x25d']:.0f} "
                f"| {100.0 * r['cov_canvas']:.1f}% | {r['r_med_pt']:.2f} | {r['theta_p10_deg']:.1f}° "
                f"| {_fmt_float(r['d_clr_med'], 4)} | {r['self_intersections']} | {fair_str} | {r['elapsed_sec']:.1f} |"
            )
        lines.append("")
        # Transparent note on Qu2022 paradox violations
        qu = main_by_ds[spec.key].get("qu2022_style_reg")
        if qu is not None and not qu["fairness_passed"]:
            lines.append(f"- *Qu2022-Style-Reg 違反内訳（XY–Z パラドックス対照）*: `{qu['fairness_violations']}`")
            lines.append("")

    lines.append("## 3. 改訂第 4 版 §5.2 強化 Go/No-Go ゲート判定（自動定量評価）")
    lines.append("")
    lines.append("### 3.1 ゲート A（空間展開・ストローク癒着根治）＆ ゲート B（層数圧縮・輪郭交差・最小内角）")
    lines.append("")
    lines.append("| データセット | $\\mathrm{Cov}$ (前→後) | $r_{\\mathrm{med}}^{\\mathrm{pt}}$ (目標$\\ge 2.0$) | $K$ (固定→Free) | 理論下界 ($K_{\\mathrm{ang}} / K_{\\mathrm{ang}}^{\\mathrm{reg}} / \\omega_{\\mathrm{sh}}$) | $X_{\\mathrm{2D}}$ 削減率 | $\\theta_{p10}$ | 備考 |")
    lines.append("| --- | --- | ---: | --- | --- | ---: | ---: | --- |")
    for spec in DATASET_SPECS:
        k = spec.key
        ga = gate_summary["gate_a_spatial_expansion"].get(k)
        gb = gate_summary["gate_b_layer_and_crossings"].get(k)
        if not ga or not gb:
            continue
        bnds = gb["bounds"]
        notes: list[str] = []
        if k == "marseille_fixed":
            notes.append(f"K<=12:{'PASS' if gb['k_le_12'] else 'MISS'}")
            notes.append(f"X2D>=80%:{'PASS' if gb['x2d_reduction_ge_80pct'] else 'MISS'}")
            notes.append(f"Cov>=55%:{'PASS' if ga['cov_ge_055'] else 'MISS'}")
        elif k == "dblp_tvcg":
            notes.append(f"K<=6:{'PASS' if gb['k_le_6'] else 'MISS'}(K<=9:{'PASS' if gb['k_le_9_practical'] else 'MISS'})")
            notes.append(f"X2D>=50%:{'PASS' if gb['x2d_reduction_ge_50pct'] else 'MISS'}")
            notes.append(f"th>=25°:{'PASS' if gb['theta_p10_ge_25'] else 'MISS'}")
        else:
            notes.append(f"K<={gb['k_target']}:{'PASS' if gb['k_le_target'] else 'MISS'}")
            notes.append(f"Cov>=45%:{'PASS' if ga['cov_ge_045'] else 'MISS'}")
            notes.append(f"X2D>=40%:{'PASS' if gb['x2d_reduction_ge_40pct'] else 'MISS'}")
        lines.append(
            f"| {datasets[k]['display_name']} | {100.0 * ga['cov_before']:.1f}% → {100.0 * ga['cov_after']:.1f}% "
            f"| {ga.get('r_med_pt', ga.get('r_med_pt_after', 0.0)):.2f} pt "
            f"| {gb['k_fixed']} → {gb['k_free']} "
            f"| {bnds['k_ang']} / {bnds['k_ang_regular']} / {bnds['omega_sh_conv']} "
            f"| {gb['x2d_reduction_pct']:+.1f}% | {gb['theta_p10_deg']:.1f}° | {', '.join(notes)} |"
        )
    lines.append("")

    lines.append("### 3.2 ゲート C（非ストローマン `Blind-Goldilocks-2D` への因果的優位）")
    lines.append("")
    lines.append("| データセット | $K$ (Free vs Blind) | MVAR (Free vs Blind) | MVARw5 (Free vs Blind) | $X_{\\mathrm{2D}}$ (Free vs Blind) | $X_{\\mathrm{2.5D}}$ (Free vs Blind) | $\\theta_{p10}$ (Free vs Blind) |")
    lines.append("| --- | --- | --- | --- | --- | --- | --- |")
    for spec in DATASET_SPECS:
        gc = gate_summary["gate_c_vs_blind_goldilocks_2d"].get(spec.key)
        if not gc:
            continue
        lines.append(
            f"| {datasets[spec.key]['display_name']} "
            f"| **{gc['k_free']}** vs {gc['k_blind']} ({'WIN' if gc['beats_blind_k'] else 'LOSE'}) "
            f"| {gc['mvar_free']:.4f} vs {gc['mvar_blind']:.4f} ({'WIN' if gc['beats_blind_mvar'] else 'LOSE'}) "
            f"| {gc['mvar_w5_free']:.4f} vs {gc['mvar_w5_blind']:.4f} ({'WIN' if gc['beats_blind_mvar_w5'] else 'LOSE'}) "
            f"| {gc['x2d_free']} vs {gc['x2d_blind']} ({'WIN' if gc['beats_blind_x2d'] else 'LOSE'}) "
            f"| {gc['x25d_free']:.0f} vs {gc['x25d_blind']:.0f} ({'WIN' if gc['beats_blind_x25d'] else 'LOSE'}) "
            f"| {gc['theta_p10_free']:.1f}° vs {gc['theta_p10_blind']:.1f}° ({'WIN' if gc['beats_blind_theta_p10'] else 'LOSE'}) |"
        )
    lines.append("")

    lines.append("### 3.3 ゲート D（肉眼視覚確認 ＆ Stage B $\\kappa$ 拡張採否）")
    lines.append("")
    lines.append("- Step 3（`@visual-reporter`）による刷新レンダラ 4 枚組生成・`read_file` 直接目視確認後に §4 と併せて確定更新予定。")
    lines.append("")

    lines.append("## 4. 全体のビジュアル比較（Step 3 `@visual-reporter` 差し込みセクション）")
    lines.append("")
    lines.append("<!-- VISUAL_REPORTER_SLOT_START -->")
    lines.append("本セクションは Step 3 担当（`@visual-reporter`）が刷新レンダラ `experiments/visnotes_goldilocks_pilot_01/render_goldilocks_visuals.py` により生成する 4 枚組比較図（`figures/topdown_goldilocks_4datasets.png`, `figures/comparison_25d_clean_core2.png`, `figures/comparison_25d_largescale_clean_zslice.png`, `figures/ablation_and_anti_clutter_metrics.png`）と肉眼視覚監査所見（ゲート D 判定）を織り込む枠である。")
    lines.append("<!-- VISUAL_REPORTER_SLOT_END -->")
    lines.append("")

    lines.append("## 5. 単一除去コンポーネントアブレーション（代表 2 データ × 7 構成）")
    lines.append("")
    for ds_key in ABLATION_DATASETS:
        rows = ablation_by_ds.get(ds_key)
        if not rows:
            continue
        lines.append(f"### 5.{ABLATION_DATASETS.index(ds_key) + 1} {datasets[ds_key]['display_name']}（`Free-2.5D`, `seed={args.seed}`）")
        lines.append("")
        lines.append("| 構成 | $K$ | $\\omega$ | MVAR | CVR80 | MVARw5 | $X_{\\mathrm{2D}}$ | $X_{\\mathrm{2.5D}}$ | $\\mathrm{Cov}$ | $r_{\\mathrm{med}}^{\\mathrm{pt}}$ | $\\theta_{p10}$ | 自己交差 | 2層公平 | 時間(s) |")
        lines.append("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |")
        for r in rows:
            lines.append(
                f"| {r['display_method']} | {r['used_layers']} | {r['omega']} "
                f"| {r['mvar']:.4f} | {r['cvr80']:.4f} | {r['mvar_w5']:.4f} "
                f"| {r['x2d']} | {r['x25d']:.0f} | {100.0 * r['cov_canvas']:.1f}% "
                f"| {r['r_med_pt']:.2f} | {r['theta_p10_deg']:.1f}° | {r['self_intersections']} "
                f"| {'PASS' if r['fairness_passed'] else 'FAIL'} | {r['elapsed_sec']:.1f} |"
            )
        lines.append("")

    lines.append("## 6. 確認済み項目・未検証項目・再現手順")
    lines.append("")
    lines.append("### 6.1 確かめたこと")
    lines.append(f"- 事前クリーンコミット `{provenance['git_commit'][:12]}` (`git_dirty={provenance['git_dirty']}`) 上で、単一スレッド BLAS・統一単位キャンバス $[0,1]^2$・統一固定ステップ $\\delta_{{\\mathrm{{vis}}}}(K_{{\\mathrm{{ref}}}})$・統一最終 Z 予算 `8,000` の全 {n_total} ケースを完走。")
    lines.append(f"- 独立 `STRtree` 再検証により同層重なり違反 `{total_ov_viol}`・高さ順序違反 `{total_ho_viol}`・適応 Z の KKT 最大残差 `{max_kkt:.3e} < 1e-10`・厳密 2 階層フェアネス対象 `{n_fair_pass}/{n_fair_req}` 全 PASS を確認。")
    lines.append("- 全ケースの `layout.json`（`initial_nodes`, `layer_heights`, `z_spacing` 完備）・`metrics.json` および統合 CSV/JSON（`manifest.json`, `gate_summary.json`, `summary.json`, `pilot_summary.csv`, `ablation_components.csv`）を保存。")
    lines.append("")
    lines.append("### 6.2 未検証の項目")
    lines.append("- Step 3（`@visual-reporter`）による刷新レンダラ 4 枚組生成・`read_file` 直接目視確認（§5.2 ゲート D）。")
    lines.append("- `@verifier` による独立監査・4 枚目視確認・Node.js `viewer_visnotes.js` 実ロード検証・クリーンコミット。")
    lines.append("- 多シード Phase 3A 本計測（Public6 × 5 seed + Scale-1k × 3 seed）および親エージェントによる esa 画像付き報告投稿。")
    lines.append("")
    lines.append("### 6.3 実行コード・成果物・再実行コマンド")
    lines.append("- 実行コード: `experiments/visnotes_goldilocks_pilot_01/run_pilot.py`")
    lines.append(f"- 成果物ディレクトリ: `{out_dir.relative_to(ROOT).as_posix() if out_dir.is_relative_to(ROOT) else out_dir}`")
    lines.append("- リポジトリ直下からの再実行コマンド:")
    lines.append("")
    lines.append("```powershell")
    lines.append(
        f"./.venv/Scripts/python.exe -B experiments/visnotes_goldilocks_pilot_01/run_pilot.py "
        f"--z-budget-final {args.z_budget_final} --t-outer {args.t_outer} --seed {args.seed}"
    )
    lines.append("```")
    lines.append("")
    lines.append("- 全工程（Step 3 視覚化・最終監査・クリーンコミット）完了後の親エージェント向け esa 投稿コマンド:")
    lines.append("")
    lines.append("```powershell")
    lines.append(
        f'python tools/post_esa_report.py --upload-images '
        f'--title "実験報告 {EXPERIMENT_ID}（改訂第4版 Phase 1B Goldilocks 2.5D連成展開パイロット）" '
        f'--report "results/experiments/{EXPERIMENT_ID}/report.md"'
    )
    lines.append("```")
    lines.append("")
    lines.append("## 結論と今後の展望")
    lines.append("")
    lines.append(
        f"本パイロット実験 `{EXPERIMENT_ID}` では、改訂第 4 版研究計画の層条件付き自由 XY–Z 連成展開＆近接・離隔均衡整形（`visnotes_goldilocks_co_layout.py`）を、"
        f"代表 4 データ×7 手法および代表 2 データ×7 構成単一除去アブレーション（計 {n_total} ケース、全件独立監査 PASS、`git_dirty={provenance['git_dirty']}`）で体系検証した。"
        "次ステップでは `@visual-reporter` による刷新 4 枚組全体ビジュアル比較の直接目視確認（§5.2 ゲート D）と `@verifier` の最終独立監査・`viewer_visnotes.js` 実ロード検証を経て、"
        "Stage B（Bounded-$\\kappa$ 拡張）採否および Phase 3A 多シード決定版計測へ進む。"
    )
    lines.append("")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Phase 1B Step 2 Pilot Runner (visnotes_goldilocks_pilot_01)."
    )
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--z-budget-final", type=int, default=8000)
    parser.add_argument("--t-outer", type=int, default=3)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--datasets", nargs="*", default=None, help="Subset of dataset keys.")
    parser.add_argument("--skip-ablation", action="store_true")
    parser.add_argument("--force", action="store_true", help="Re-run even if verified cache exists.")
    parser.add_argument("--allow-dirty", action="store_true", help="Allow running with dirty git tree (smoke only).")
    args = parser.parse_args(argv)

    t_global = time.perf_counter()
    out_dir = args.out_dir.resolve()
    search_lib = DEFAULT_SEARCH_LIBRARY
    kernel_lib = DEFAULT_KERNEL_LIBRARY

    provenance = collect_provenance(search_lib, kernel_lib)
    if provenance["git_dirty"] and not args.allow_dirty:
        raise RuntimeError(
            "Working tree is dirty (git_dirty=True). Commit changes first or pass --allow-dirty for scratch smoke runs.\n"
            + "\n".join(provenance["git_dirty_files"][:20])
        )

    selected_specs = (
        [s for s in DATASET_SPECS if s.key in set(args.datasets)]
        if args.datasets
        else list(DATASET_SPECS)
    )
    if not selected_specs:
        raise ValueError(f"No matching datasets in {args.datasets}")

    datasets: dict[str, dict[str, Any]] = {}
    for spec in selected_specs:
        print(f"[load] {spec.key} ({spec.path.name}) ...", flush=True)
        datasets[spec.key] = load_dataset(spec)
        ds = datasets[spec.key]
        tb = ds["triple_bounds_init"]
        print(
            f"  |V|={ds['vertex_count']} |E|={ds['hyperedge_count']} |C0|={ds['overlap_count']} "
            f"omega0={ds['init_omega']} K_ref={ds['k_ref']} delta_vis={ds['delta_vis']:.5f} "
            f"bounds=(K_ang={tb['k_ang']}/{tb['k_ang_regular']}, om_sh={tb['omega_sh_conv']}, K_pack={tb['k_pack']}) "
            f"regime={tb['regime']}",
            flush=True,
        )

    manifest = {
        **provenance,
        "parameters": {
            "z_budget_final": int(args.z_budget_final),
            "t_outer": int(args.t_outer),
            "seed": int(args.seed),
            "datasets": [s.key for s in selected_specs],
            "methods": [m[0] for m in MAIN_METHOD_ORDER],
            "ablation_datasets": [k for k in ABLATION_DATASETS if k in datasets] if not args.skip_ablation else [],
            "ablation_variants": [v[0] for v in ABLATION_VARIANTS] if not args.skip_ablation else [],
        },
        "datasets": {
            k: {
                "display_name": ds["display_name"],
                "tier": ds["tier"],
                "path": ds["path"],
                "input_sha256": ds["input_sha256"],
                "vertex_count": ds["vertex_count"],
                "hyperedge_count": ds["hyperedge_count"],
                "face_count": ds["face_count"],
                "overlap_count": ds["overlap_count"],
                "nonsharing_overlap_count": ds["nonsharing_overlap_count"],
                "init_omega": ds["init_omega"],
                "k_ref": ds["k_ref"],
                "delta_vis": ds["delta_vis"],
                "triple_bounds_init": ds["triple_bounds_init"],
            }
            for k, ds in datasets.items()
        },
    }
    write_json(out_dir / "manifest.json", manifest)

    main_by_ds: dict[str, dict[str, dict[str, Any]]] = {}
    ablation_by_ds: dict[str, list[dict[str, Any]]] = {}
    all_records: list[dict[str, Any]] = []

    def save_and_log(case_dir: Path, layout: dict[str, Any], rec: dict[str, Any]) -> dict[str, Any]:
        write_json(case_dir / "layout.json", layout)
        write_json(case_dir / "metrics.json", rec)
        print(
            f"    -> K={rec['used_layers']} om={rec['omega']} MVAR={rec['mvar']:.4f} CVR80={rec['cvr80']:.4f} "
            f"MVARw5={rec['mvar_w5']:.4f} X2D={rec['x2d']}({rec['x2d_reduction_pct']:+.1f}%) "
            f"X25D={rec['x25d']:.0f} Cov={100*rec['cov_canvas']:.1f}% r_pt={rec['r_med_pt']:.2f} "
            f"th10={rec['theta_p10_deg']:.1f}deg SI={rec['self_intersections']} "
            f"fair={rec['fairness_passed']} dt={rec['elapsed_sec']:.1f}s",
            flush=True,
        )
        return rec

    # =========================================================================
    # 1. Main 7-method comparison across all selected datasets
    # =========================================================================
    for spec in selected_specs:
        ds = datasets[spec.key]
        main_by_ds[ds["key"]] = {}
        print(f"\n=== Dataset: {ds['display_name']} ({ds['key']}) ===", flush=True)

        # (1) Greedy-FirstFit
        case_dir = out_dir / "cases" / ds["key"] / "greedy_firstfit" / "det"
        cached = None if args.force else load_verified_case(case_dir)
        if cached is not None:
            print("  [cache] greedy_firstfit", flush=True)
            rec = cached
        else:
            print("  [run] greedy_firstfit ...", flush=True)
            layout, dt, meta = run_greedy_firstfit(ds, search_lib)
            rec = audit_and_package_record(
                ds, layout,
                method="greedy_firstfit", display_method="Greedy-FirstFit",
                case_tag="greedy_firstfit", mode="fixed", tau_val=0.0, seed=None,
                elapsed_sec=dt, expect_adaptive=False, require_fairness=False,
                provenance=provenance, solver_meta=meta,
            )
            rec = save_and_log(case_dir, layout, rec)
        main_by_ds[ds["key"]]["greedy_firstfit"] = rec
        all_records.append(rec)

        # (2) Legacy-4Dir
        case_dir = out_dir / "cases" / ds["key"] / "legacy_4dir" / f"seed-{args.seed}"
        cached = None if args.force else load_verified_case(case_dir)
        if cached is not None:
            print("  [cache] legacy_4dir", flush=True)
            rec = cached
        else:
            print("  [run] legacy_4dir ...", flush=True)
            layout, dt, meta = run_legacy_4dir(
                ds, budget=args.z_budget_final, seed=args.seed, search_lib=search_lib
            )
            rec = audit_and_package_record(
                ds, layout,
                method="legacy_4dir", display_method="Legacy-4Dir",
                case_tag="legacy_4dir", mode="fixed", tau_val=0.0, seed=args.seed,
                elapsed_sec=dt, expect_adaptive=False, require_fairness=False,
                provenance=provenance, solver_meta=meta,
            )
            rec = save_and_log(case_dir, layout, rec)
        main_by_ds[ds["key"]]["legacy_4dir"] = rec
        all_records.append(rec)

        # (3) Proposed-FixedXY
        case_dir = out_dir / "cases" / ds["key"] / "proposed_fixedxy" / f"seed-{args.seed}"
        cached = None if args.force else load_verified_case(case_dir)
        if cached is not None:
            print("  [cache] proposed_fixedxy", flush=True)
            rec = cached
        else:
            print("  [run] proposed_fixedxy ...", flush=True)
            cfg = GoldilocksCoLayoutConfig(
                mode="fixed",
                tau=0.0,
                seed=args.seed,
                z_budget_final=args.z_budget_final,
                library_path=str(kernel_lib),
            )
            layout, rep = solve_goldilocks_co_layout(
                ds["raw_data"], cfg, k_ref=ds["k_ref"], delta_vis=ds["delta_vis"]
            )
            rec = audit_and_package_record(
                ds, layout,
                method="proposed_fixedxy", display_method="Proposed-FixedXY",
                case_tag="proposed_fixedxy", mode="fixed", tau_val=0.0, seed=args.seed,
                elapsed_sec=float(rep["elapsed_seconds"]),
                expect_adaptive=True, require_fairness=False,
                provenance=provenance, kkt_max_residual=_extract_kkt(rep),
                solver_meta={"solver": rep.get("solver")},
            )
            rec = save_and_log(case_dir, layout, rec)
        main_by_ds[ds["key"]]["proposed_fixedxy"] = rec
        all_records.append(rec)

        # (4) Qu2022-Style-Reg (XY-Z paradox contrast)
        case_dir = out_dir / "cases" / ds["key"] / "qu2022_style_reg" / f"seed-{args.seed}"
        cached = None if args.force else load_verified_case(case_dir)
        if cached is not None:
            print("  [cache] qu2022_style_reg", flush=True)
            rec = cached
        else:
            print("  [run] qu2022_style_reg ...", flush=True)
            layout, dt, kkt_res, meta = run_qu2022_contrast(
                ds, budget=args.z_budget_final, seed=args.seed, search_lib=search_lib, kernel_lib=kernel_lib
            )
            rec = audit_and_package_record(
                ds, layout,
                method="qu2022_style_reg", display_method="Qu2022-Style-Reg",
                case_tag="qu2022_style_reg", mode="free", tau_val=math.inf, seed=args.seed,
                elapsed_sec=dt, expect_adaptive=True, require_fairness=False,
                provenance=provenance, kkt_max_residual=kkt_res, solver_meta=meta,
            )
            rec = save_and_log(case_dir, layout, rec)
        main_by_ds[ds["key"]]["qu2022_style_reg"] = rec
        all_records.append(rec)

        # (5) Blind-Goldilocks-2D (strongest non-strawman 2D-first control)
        case_dir = out_dir / "cases" / ds["key"] / "blind_goldilocks_2d" / f"seed-{args.seed}"
        cached = None if args.force else load_verified_case(case_dir)
        if cached is not None:
            print("  [cache] blind_goldilocks_2d", flush=True)
            rec = cached
        else:
            print("  [run] blind_goldilocks_2d ...", flush=True)
            cfg = GoldilocksCoLayoutConfig(
                mode="free",
                tau=math.inf,
                t_outer=args.t_outer,
                z_budget_final=args.z_budget_final,
                seed=args.seed,
                library_path=str(kernel_lib),
            )
            layout, rep = solve_blind_goldilocks_2d(
                ds["raw_data"], cfg, k_ref=ds["k_ref"], delta_vis=ds["delta_vis"]
            )
            rec = audit_and_package_record(
                ds, layout,
                method="blind_goldilocks_2d", display_method="Blind-Goldilocks-2D",
                case_tag="blind_goldilocks_2d", mode="free", tau_val=math.inf, seed=args.seed,
                elapsed_sec=float(rep["elapsed_seconds"]),
                expect_adaptive=True, require_fairness=True,
                provenance=provenance, kkt_max_residual=_extract_kkt(rep),
                solver_meta={"solver": rep.get("solver"), "stages": rep.get("stages")},
            )
            rec = save_and_log(case_dir, layout, rec)
        main_by_ds[ds["key"]]["blind_goldilocks_2d"] = rec
        all_records.append(rec)

        # (6) Proposed Anchored-2.5D (tau=0.25)
        case_dir = out_dir / "cases" / ds["key"] / "proposed_anchored_025" / f"seed-{args.seed}"
        cached = None if args.force else load_verified_case(case_dir)
        if cached is not None:
            print("  [cache] proposed_anchored_025", flush=True)
            rec = cached
        else:
            print("  [run] proposed_anchored_025 ...", flush=True)
            cfg = GoldilocksCoLayoutConfig(
                mode="anchored",
                tau=0.25,
                t_outer=args.t_outer,
                z_budget_final=args.z_budget_final,
                seed=args.seed,
                library_path=str(kernel_lib),
            )
            layout, rep = solve_goldilocks_co_layout(
                ds["raw_data"], cfg, k_ref=ds["k_ref"], delta_vis=ds["delta_vis"]
            )
            rec = audit_and_package_record(
                ds, layout,
                method="proposed_anchored_025", display_method="Proposed Anchored-2.5D (0.25)",
                case_tag="proposed_anchored_025", mode="anchored", tau_val=0.25, seed=args.seed,
                elapsed_sec=float(rep["elapsed_seconds"]),
                expect_adaptive=True, require_fairness=True,
                provenance=provenance, kkt_max_residual=_extract_kkt(rep),
                solver_meta={
                    "phase1_source": rep.get("phase1", {}).get("source"),
                    "outer_history": rep.get("outer_history"),
                    "phase4": rep.get("phase4"),
                },
            )
            rec = save_and_log(case_dir, layout, rec)
        main_by_ds[ds["key"]]["proposed_anchored_025"] = rec
        all_records.append(rec)

        # (7) Proposed Free-2.5D (tau=inf)
        case_dir = out_dir / "cases" / ds["key"] / "proposed_free" / f"seed-{args.seed}"
        cached = None if args.force else load_verified_case(case_dir)
        if cached is not None:
            print("  [cache] proposed_free", flush=True)
            rec = cached
        else:
            print("  [run] proposed_free ...", flush=True)
            cfg = GoldilocksCoLayoutConfig(
                mode="free",
                tau=math.inf,
                t_outer=args.t_outer,
                z_budget_final=args.z_budget_final,
                seed=args.seed,
                library_path=str(kernel_lib),
            )
            layout, rep = solve_goldilocks_co_layout(
                ds["raw_data"], cfg, k_ref=ds["k_ref"], delta_vis=ds["delta_vis"]
            )
            rec = audit_and_package_record(
                ds, layout,
                method="proposed_free", display_method="Proposed Free-2.5D",
                case_tag="proposed_free", mode="free", tau_val=math.inf, seed=args.seed,
                elapsed_sec=float(rep["elapsed_seconds"]),
                expect_adaptive=True, require_fairness=True,
                provenance=provenance, kkt_max_residual=_extract_kkt(rep),
                solver_meta={
                    "phase1_source": rep.get("phase1", {}).get("source"),
                    "outer_history": rep.get("outer_history"),
                    "phase4": rep.get("phase4"),
                },
            )
            rec = save_and_log(case_dir, layout, rec)
        main_by_ds[ds["key"]]["proposed_free"] = rec
        all_records.append(rec)

    # =========================================================================
    # 2. Single-removal component ablation on 2 datasets x 7 variants
    # =========================================================================
    if not args.skip_ablation:
        for ds_key in ABLATION_DATASETS:
            if ds_key not in datasets:
                continue
            ds = datasets[ds_key]
            ablation_by_ds[ds_key] = []
            print(f"\n=== Ablation Suite: {ds['display_name']} ({ds_key}) ===", flush=True)

            for vkey, vlabel, overrides in ABLATION_VARIANTS:
                case_tag = f"ablation_{vkey}"
                case_dir = out_dir / "cases" / ds_key / case_tag / f"seed-{args.seed}"
                cached = None if args.force else load_verified_case(case_dir)
                if cached is not None:
                    print(f"  [cache] {case_tag}", flush=True)
                    rec = cached
                elif vkey == "full" and ds_key in main_by_ds and "proposed_free" in main_by_ds[ds_key]:
                    # Exact deterministic identity with main proposed_free run — mirror layout & metrics
                    print(f"  [mirror] {case_tag} <- proposed_free", flush=True)
                    src_dir = out_dir / "cases" / ds_key / "proposed_free" / f"seed-{args.seed}"
                    src_layout = json.loads((src_dir / "layout.json").read_text(encoding="utf-8"))
                    src_rec = dict(main_by_ds[ds_key]["proposed_free"])
                    src_rec["method"] = case_tag
                    src_rec["display_method"] = vlabel
                    src_rec["case_tag"] = case_tag
                    src_rec["ablation_variant"] = vkey
                    src_rec["ablation_overrides"] = {}
                    rec = save_and_log(case_dir, src_layout, src_rec)
                else:
                    print(f"  [run] {case_tag} ({overrides}) ...", flush=True)
                    cfg = GoldilocksCoLayoutConfig(
                        mode="free",
                        tau=math.inf,
                        t_outer=args.t_outer,
                        z_budget_final=args.z_budget_final,
                        seed=args.seed,
                        library_path=str(kernel_lib),
                        **overrides,
                    )
                    layout, rep = solve_goldilocks_co_layout(
                        ds["raw_data"], cfg, k_ref=ds["k_ref"], delta_vis=ds["delta_vis"]
                    )
                    # Note: when enable_starrize=False on inputs with native CW/non-simple faces,
                    # fairness violations are still transparently audited and recorded.
                    req_fair = True if overrides.get("enable_starrize", True) else False
                    rec = audit_and_package_record(
                        ds, layout,
                        method=case_tag, display_method=vlabel,
                        case_tag=case_tag, mode="free", tau_val=math.inf, seed=args.seed,
                        elapsed_sec=float(rep["elapsed_seconds"]),
                        expect_adaptive=True, require_fairness=req_fair,
                        provenance=provenance, kkt_max_residual=_extract_kkt(rep),
                        solver_meta={
                            "phase1_source": rep.get("phase1", {}).get("source"),
                            "outer_history": rep.get("outer_history"),
                            "phase4": rep.get("phase4"),
                            "ablation_overrides": overrides,
                        },
                    )
                    rec["ablation_variant"] = vkey
                    rec["ablation_overrides"] = overrides
                    rec = save_and_log(case_dir, layout, rec)
                ablation_by_ds[ds_key].append(rec)
                all_records.append(rec)

    # =========================================================================
    # 3. Aggregate CSV / JSON / Gate Summary / report.md
    # =========================================================================
    total_elapsed = time.perf_counter() - t_global

    pilot_rows: list[dict[str, Any]] = []
    for spec in selected_specs:
        for mkey, _ in MAIN_METHOD_ORDER:
            rec = main_by_ds.get(spec.key, {}).get(mkey)
            if rec is not None:
                pilot_rows.append(flatten_csv_row(rec))
    write_csv(out_dir / "pilot_summary.csv", pilot_rows)

    ablation_rows: list[dict[str, Any]] = []
    for ds_key in ABLATION_DATASETS:
        for rec in ablation_by_ds.get(ds_key, ()):
            ablation_rows.append(
                flatten_csv_row(
                    rec,
                    extra={"ablation_variant": rec.get("ablation_variant", "")},
                )
            )
    if ablation_rows:
        write_csv(out_dir / "ablation_components.csv", ablation_rows)

    gate_summary = evaluate_rev4_gate(main_by_ds, datasets)
    write_json(out_dir / "gate_summary.json", gate_summary)

    summary_payload = {
        "experiment_id": EXPERIMENT_ID,
        "completed_utc": datetime.now(timezone.utc).isoformat(),
        "total_elapsed_seconds": float(total_elapsed),
        "git_branch": provenance["git_branch"],
        "git_commit": provenance["git_commit"],
        "git_dirty": provenance["git_dirty"],
        "total_records": len(all_records),
        "verified_records": sum(1 for r in all_records if r["verified"]),
        "all_verified": all(r["verified"] for r in all_records),
        "max_kkt_residual": max((float(r["kkt_max_residual"]) for r in all_records), default=0.0),
        "total_overlap_violations": sum(int(r["overlap_violations"]) for r in all_records),
        "gate_summary": gate_summary,
        "main_summary": {
            ds_key: {
                mkey: {
                    "used_layers": int(r["used_layers"]),
                    "omega": int(r["omega"]),
                    "mvar": float(r["mvar"]),
                    "cvr80": float(r["cvr80"]),
                    "mvar_w5": float(r["mvar_w5"]),
                    "x2d": int(r["x2d"]),
                    "x25d": float(r["x25d"]),
                    "cov_canvas": float(r["cov_canvas"]),
                    "r_med_pt": float(r["r_med_pt"]),
                    "theta_p10_deg": float(r["theta_p10_deg"]),
                    "self_intersections": int(r["self_intersections"]),
                    "fairness_passed": bool(r["fairness_passed"]),
                    "verified": bool(r["verified"]),
                    "elapsed_sec": float(r["elapsed_sec"]),
                }
                for mkey, r in mdict.items()
            }
            for ds_key, mdict in main_by_ds.items()
        },
        "ablation_summary": {
            ds_key: [
                {
                    "variant": r.get("ablation_variant"),
                    "display_method": r["display_method"],
                    "used_layers": int(r["used_layers"]),
                    "mvar": float(r["mvar"]),
                    "cvr80": float(r["cvr80"]),
                    "x2d": int(r["x2d"]),
                    "x25d": float(r["x25d"]),
                    "cov_canvas": float(r["cov_canvas"]),
                    "r_med_pt": float(r["r_med_pt"]),
                    "theta_p10_deg": float(r["theta_p10_deg"]),
                    "fairness_passed": bool(r["fairness_passed"]),
                    "verified": bool(r["verified"]),
                }
                for r in rows
            ]
            for ds_key, rows in ablation_by_ds.items()
        },
    }
    write_json(out_dir / "summary.json", summary_payload)

    report_md = generate_report_md(
        out_dir=out_dir,
        provenance=provenance,
        datasets=datasets,
        main_by_ds=main_by_ds,
        ablation_by_ds=ablation_by_ds,
        gate_summary=gate_summary,
        all_records=all_records,
        total_elapsed=total_elapsed,
        args=args,
    )
    (out_dir / "report.md").write_text(report_md, encoding="utf-8")

    print(
        f"\n[DONE] {EXPERIMENT_ID}: verified={summary_payload['verified_records']}/{summary_payload['total_records']} "
        f"all_verified={summary_payload['all_verified']} max_kkt={summary_payload['max_kkt_residual']:.3e} "
        f"total_elapsed={total_elapsed:.1f}s out={out_dir}",
        flush=True,
    )
    return 0 if summary_payload["all_verified"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
