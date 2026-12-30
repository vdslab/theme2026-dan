#!/usr/bin/env python3
"""Phase A/B runner for visnotes_fixed_height_gap_03.

Implements:
  0. --regen-missing-seeds : Deterministically regenerates seed 1..4 layouts for
     (dblp_tpami_2020, marseille_fixed, dblp_thms_2023) x 3 proposed methods into
     results/experiments/visnotes_fixed_height_gap_03/wf_rob/regen_bench_layouts/
     (because goldilocks_bench_01 saved layouts only for seed0) with exact parity
     checks against goldilocks_bench_01/runs/*.json (NEVER mixes rev6_final_01).
  1. --stage speed_parity  : Benchmarks core_fast vs fixed_height_core on
     dblp_tpami_2020/proposed_free/H_ref (seed0) and compares old truncated vs
     new full-width 0.2H band windows under uniform and WF_deff (verifying #9697).
  2. --stage rq_wf         : All 8 datasets x 4 methods (seed0) x H_ref across
     beta_pil in {0.0, 0.25} x beta_reg in {0.5, 1.0, 2.0} x u_min in {0.45, 0.55, 0.65}
     (18 configs) + controls (0.25,0.0,0.45) and (0.0,0.0,0.45) + thms_2023/anc025
     (2.0,0.0,0.45) at H_ref & H_greedy, verifying kkt_u <= 1e-12 on every row.
     Computes wf_grid_summary.csv (same-condition win/loss vs greedy_firstfit),
     selects wf_best (or Pareto winner), and produces rq_reg_breakdown.csv (with
     H_floor comparison for fixedxy/free).
  3. --stage rq_rob        : Evaluates seed 0..4 layouts for dblp_tpami_2020,
     marseille_fixed, dblp_thms_2023 (3 proposed + greedy seed0) under H_ref
     (uniform, old WF control, wf_best), checks tpami_2020/free K=38 vs fixedxy
     and greedy, and evaluates 4 fallback guard rules on all-8 seed0 & 3-ds seed0..4.
  4. --stage sweep         : Extended continuous s sweep [0.85..3.0] (NO clipping)
     on large 3 datasets (seed0, 4 methods) across uniform, normalized_wf_1x_ctrl,
     normalized_wf_1x_best, detecting knee s* and non-monotonicity drops across
     mvar_35, mvar_18, cvr80_35. Saves representative layouts in wf_rob/layouts/.

Strict evaluation policy:
  - B_phys and ink_ratio_35 (and B_int / B_unit_h / pillar_ink_length_35) are
    EXCLUDED from ALL primary evaluation CSVs; stored only in diag_opt_only.csv.
  - Original data, display JSONs, gap_01, and goldilocks_bench_01 are read-only.
  - Single-threaded BLAS enforced inside every process.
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
os.environ.update(THREAD_LIMITS)

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
from datetime import datetime, timezone
from hashlib import sha256
import json
import math
from pathlib import Path
import platform
import subprocess
import sys
import time
from typing import Any

import numpy as np
import scipy
import shapely

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_fixed_height_gap_01 import fixed_height_core as fhc
from experiments.visnotes_goldilocks_bench_01.run_benchmark import (
    DATASET_BY_KEY,
    _make_initial_nodes_list,
)
from experiments.visnotes_goldilocks_co_layout import (
    GoldilocksCoLayoutConfig,
    solve_goldilocks_co_layout,
)
from experiments.visnotes_readability_metrics import normalize_to_unit_canvas
from experiments.visnotes_visibility import (
    compute_physical_pillar_length,
    evaluate_visibility,
    extract_layers,
    extract_overlaps_independent,
)
from native.co_unfold_kernel import DEFAULT_LIBRARY as DEFAULT_KERNEL_LIBRARY

EXPERIMENT_ID = "visnotes_fixed_height_gap_03"
BENCH_DIR = fhc.BENCH_DIR
BENCH_COMMIT = fhc.BENCH_COMMIT
BENCH_DATASETS = fhc.BENCH_DATASETS
BENCH_METHODS = fhc.BENCH_METHODS
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / EXPERIMENT_ID / "wf_rob"

# RQ-WF grid: beta_pil in {0.0, 0.25} x beta_reg in {0.5, 1.0, 2.0} x u_min in {0.45, 0.55, 0.65}
WF_GRID_BETA_PIL: tuple[float, ...] = (0.0, 0.25)
WF_GRID_BETA_REG: tuple[float, ...] = (0.5, 1.0, 2.0)
WF_GRID_U_MIN: tuple[float, ...] = (0.45, 0.55, 0.65)
WF_ALPHA_MAX = 2.25
WF_CTRL_OLD: tuple[float, float, float] = (0.25, 0.0, 0.45)
WF_CTRL_PURE: tuple[float, float, float] = (0.0, 0.0, 0.45)
WF_THMS_REPRO: tuple[float, float, float] = (2.0, 0.0, 0.45)

# RQ-ROB
MULTISEED_DATASETS: tuple[str, ...] = ("dblp_tpami_2020", "marseille_fixed", "dblp_thms_2023")
MULTISEED_PROPOSED_METHODS: tuple[str, ...] = (
    "proposed_fixedxy",
    "proposed_anchored_025",
    "proposed_free",
)
MULTISEED_SEEDS: tuple[int, ...] = (0, 1, 2, 3, 4)

# Extended continuous s sweep
SWEEP_LARGE_DATASETS: tuple[str, ...] = (
    "dblp_tpami_2020",
    "dblp_tvcg_2013_2020",
    "vispubdata_2010_2021_lcc",
)
SWEEP_EXTENDED_GRID: tuple[float, ...] = (0.85, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5, 3.0)

# Representative layout exports for visuals-reporter
REP_LAYOUT_DATASETS: tuple[str, ...] = ("dblp_tpami_2020", "marseille_fixed", "dblp_tvcg")
REP_LAYOUT_METHODS: tuple[str, ...] = ("greedy_firstfit", "proposed_fixedxy", "proposed_free")

# Primary CSV column lists (strictly NO b_phys / ink_ratio_35 / b_int / b_unit_h!)
WF_FULL_COLUMNS: list[str] = [
    "dataset", "method", "seed", "ref_kind", "cfg_id",
    "beta_pil", "beta_reg", "u_min", "u_max_bound", "is_repro_row",
    "num_layers", "used_layers", "empty_layer_count", "k_ref", "delta_ref",
    "target_height_phys", "actual_total_height_phys", "s_factor", "delta_eff",
    "u_min_obs", "u_max_obs", "gap_min", "gap_max", "gap_ratio_max_min",
    "at_lo_count", "at_hi_count", "top3_u",
    "kkt_u_max_residual", "kkt_dh_max_residual", "kkt_ok",
    "mvar_35", "mvar_worst_35", "mvar_aw_35", "cvr80_35", "sop50_35", "sop50_ratio_35",
    "mvar_18", "mvar_aw_18", "cvr80_18", "sop50_18",
    "band_020h", "mvar_band_020h_mean", "mvar_band_020h_weighted",
    "mvar_band_020h_densest", "mvar_band_020h_min",
    "mvar_band_020h_windows", "mvar_band_020h_truncated_skipped", "mvar_band_020h_is_full_width",
    "mvar_band_020h_min_h_start", "mvar_band_020h_min_h_end",
    "x2d", "x25d", "x25d_w5", "x25d_band_020h",
    "sqrt_medA_over_dz_cot35",
    "penetration_inclusive", "overlap_violation_count", "height_order_violation_count",
    "invariant_4p_passed", "vis35_cache_hit", "eval_seconds",
]

WF_SUMMARY_COLUMNS: list[str] = [
    "scope", "cfg_id", "beta_pil", "beta_reg", "u_min", "n_cases",
    "at_lo_cases", "at_lo_sum", "at_hi_cases", "at_hi_sum",
    "gap_ratio_mean", "gap_ratio_max",
    "max_kkt_u", "max_kkt_dh", "all_kkt_ok",
    "mvar_35_mean", "mvar_35_delta_vs_ctrl",
    "mvar_18_mean", "mvar_18_delta_vs_ctrl",
    "cvr80_35_mean", "sop50_35_mean", "x25d_mean",
    "mvar_020h_min_mean", "mvar_020h_min_worst", "mvar_020h_min_delta_vs_ctrl",
    "mvar_020h_weighted_mean", "mvar_020h_densest_mean",
    "tpami_2020_top3_u", "vispubdata_top3_u",
    "win_fx_mvar35", "win_fx_mvar18", "win_fx_x25d", "win_fx_020h_min",
    "win_anc_mvar35", "win_anc_mvar18", "win_anc_x25d", "win_anc_020h_min",
    "win_free_mvar35", "win_free_mvar18", "win_free_x25d", "win_free_020h_min",
    "crit_at_lo_zero", "crit_gap_ratio_le_2_2", "crit_min020h_improved", "crit_dmvar35_ge_m0008",
    "meets_all_criteria", "is_selected_best",
]

RQ_REG_COLUMNS: list[str] = [
    "ref_kind", "spacing_tag", "cfg_id", "method_scope", "s_bin", "n_cases",
    "datasets", "s_mean", "s_min", "s_max",
    "mvar_35_mean", "mvar_18_mean", "cvr80_35_mean", "x25d_mean",
    "mvar_020h_min_mean", "mvar_020h_weighted_mean", "mvar_020h_densest_mean",
    "gap_ratio_max", "at_lo_sum", "sqrt_medA_over_dz_cot35_mean",
    "win_vs_greedy_same_cond_mvar35", "win_vs_greedy_same_cond_x25d",
]

MULTISEED_COLUMNS: list[str] = [
    "dataset", "method", "seed", "source_layout_kind", "dll_sha256", "parity_ok", "gb_runs_diff",
    "ref_kind", "spacing_tag",
    "cfg_id", "beta_pil", "beta_reg", "u_min",
    "num_layers", "used_layers", "empty_layer_count", "k_ref", "delta_ref",
    "target_height_phys", "actual_total_height_phys", "s_factor", "delta_eff",
    "u_min_obs", "u_max_obs", "gap_ratio_max_min", "at_lo_count", "at_hi_count",
    "kkt_u_max_residual", "kkt_dh_max_residual",
    "mvar_35", "mvar_aw_35", "cvr80_35", "sop50_35",
    "mvar_18", "cvr80_18", "sop50_18",
    "mvar_band_020h_mean", "mvar_band_020h_weighted", "mvar_band_020h_densest",
    "mvar_band_020h_min", "mvar_band_020h_windows", "mvar_band_020h_truncated_skipped",
    "x2d", "x25d", "x25d_w5", "x25d_band_020h",
    "sqrt_medA_over_dz_cot35",
    "penetration_inclusive", "overlap_violation_count", "height_order_violation_count",
    "invariant_4p_passed", "eval_seconds",
]

MULTISEED_SUMMARY_COLUMNS: list[str] = [
    "dataset", "method", "spacing_tag", "n_seeds", "seeds",
    "k_list", "k_median", "k_iqr", "s_median", "s_iqr",
    "mvar_35_median", "mvar_35_iqr", "mvar_35_min", "mvar_35_max",
    "mvar_18_median", "mvar_18_iqr",
    "cvr80_35_median", "cvr80_35_iqr",
    "sop50_35_median", "sop50_35_iqr",
    "x25d_median", "x25d_iqr",
    "mvar_020h_min_median", "mvar_020h_min_iqr",
    "mvar_020h_weighted_median", "mvar_020h_densest_median",
    "penetration_median", "penetration_iqr",
    "gap_ratio_max", "at_lo_sum",
    "vs_greedy_mvar35_median_delta", "vs_greedy_win_count",
    "free_vs_fixedxy_mvar35_median_delta", "free_beats_fixedxy_count",
]

FALLBACK_COLUMNS: list[str] = [
    "eval_set", "spacing_tag", "rule_id", "rule_desc", "dataset", "seed",
    "selected_method", "k_fx", "k_free", "k_greedy", "k_sel",
    "mvar_35_fx", "mvar_35_free", "mvar_35_greedy", "mvar_35_sel",
    "x25d_fx", "x25d_free", "x25d_greedy", "x25d_sel",
    "mvar_18_sel", "cvr80_35_sel", "mvar_020h_min_sel", "pen_sel",
    "beats_greedy_mvar35", "beats_greedy_x25d", "delta_vs_fx_mvar35",
]

SWEEP_COLUMNS: list[str] = [
    "dataset", "method", "seed", "spacing_kind", "cfg_id",
    "s_factor", "delta_ref", "delta_eff_mean", "total_height_phys", "num_layers",
    "mvar_35", "mvar_aw_35", "cvr80_35", "sop50_35", "sop50_ratio_35",
    "mvar_18", "cvr80_18", "sop50_18",
    "mvar_band_020h_mean", "mvar_band_020h_weighted",
    "mvar_band_020h_densest", "mvar_band_020h_min",
    "mvar_band_020h_windows", "mvar_band_020h_truncated_skipped",
    "x25d", "x25d_w5", "x25d_band_020h",
    "sqrt_medA_over_dz_cot35", "penetration_inclusive",
    "gap_ratio_max_min", "at_lo_count", "at_hi_count", "kkt_u_max_residual",
]

DIAG_OPT_COLUMNS: list[str] = [
    "source_stage", "dataset", "method", "seed", "ref_kind", "cfg_id", "s_factor",
    "b_int", "b_unit_h", "b_phys", "pillar_ink_length_35", "contour_ink_length_35",
    "ink_ratio_35", "projected_mean_pillar_len", "note",
]

DIAG_NOTE = "EXCLUDED_FROM_PAPER_EVALUATION_OPT_DIAGNOSTIC_ONLY"


def _sha256_file(path: Path) -> str:
    h = sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _rel_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT)).replace("\\", "/")
    except ValueError:
        return str(path.resolve()).replace("\\", "/")


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def _atomic_write_csv(path: Path, columns: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    os.replace(tmp, path)


def _load_csv(path: Path) -> list[dict[str, Any]]:
    if not path.is_file():
        return []
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def _git_info() -> dict[str, Any]:
    try:
        commit = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=str(ROOT), text=True, stderr=subprocess.DEVNULL
        ).strip()
        branch = subprocess.check_output(
            ["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=str(ROOT), text=True, stderr=subprocess.DEVNULL
        ).strip()
        status = subprocess.check_output(
            ["git", "status", "--short"], cwd=str(ROOT), text=True, stderr=subprocess.DEVNULL
        ).splitlines()
        dirty = [ln for ln in status if ln.strip()]
        return {
            "git_commit": commit,
            "git_branch": branch,
            "git_dirty": bool(dirty),
            "git_dirty_files": dirty,
        }
    except Exception as exc:
        return {"git_commit": "unknown", "git_branch": "unknown", "git_dirty": None, "git_dirty_files": [str(exc)]}


def _verify_bench_manifest(bench_dir: Path) -> dict[str, Any]:
    mp = bench_dir / "manifest.json"
    if not mp.is_file():
        raise FileNotFoundError(f"Missing bench manifest: {mp}")
    bm = json.loads(mp.read_text(encoding="utf-8-sig"))
    bc = str(bm.get("git_commit", ""))
    if not bc.startswith(BENCH_COMMIT[:8]):
        raise RuntimeError(f"Single-commit guard failed: expected {BENCH_COMMIT[:8]}, got {bc!r}")
    return {
        "manifest_path": _rel_path(mp),
        "manifest_sha256": _sha256_file(mp),
        "bench_git_commit": bc,
        "bench_git_dirty": bm.get("git_dirty"),
    }


def _wf_cfg_id(bp: float, br: float, u_min: float) -> str:
    return f"bp{bp:g}_br{br:g}_umin{u_min:.2f}"


def _build_wf_configs() -> list[tuple[float, float, float]]:
    cfgs: list[tuple[float, float, float]] = [WF_CTRL_OLD, WF_CTRL_PURE]
    for bp in WF_GRID_BETA_PIL:
        for br in WF_GRID_BETA_REG:
            for umin in WF_GRID_U_MIN:
                t = (float(bp), float(br), float(umin))
                if t not in cfgs:
                    cfgs.append(t)
    return cfgs


def _top3_u_str(u_vals: list[float]) -> str:
    if not u_vals:
        return ""
    return ",".join(f"{v:.3f}" for v in u_vals[-3:])


def _iqr(vals: list[float]) -> float:
    if len(vals) < 2:
        return 0.0
    q75, q25 = np.percentile(vals, [75.0, 25.0])
    return float(q75 - q25)


def _median(vals: list[float]) -> float:
    return float(np.median(vals)) if vals else float("nan")


def _load_layout_any_seed(dataset: str, method: str, seed: int, regen_dir: Path) -> tuple[dict[str, Any], Path, str]:
    if seed == 0:
        p = BENCH_DIR / "layouts" / dataset / f"{method}_seed0.json"
        kind = "bench_01_layouts"
    else:
        p = regen_dir / dataset / f"{method}_seed{seed}.json"
        kind = "gap_03_regen_verified"
    if not p.is_file():
        raise FileNotFoundError(f"Missing layout JSON: {p}")
    return json.loads(p.read_text(encoding="utf-8-sig")), p, kind


def _diag_opt_row(
    source_stage: str,
    dataset: str,
    method: str,
    seed: int,
    ref_kind: str,
    cfg_id: str,
    s_factor: float,
    metrics: dict[str, Any],
) -> dict[str, Any]:
    return {
        "source_stage": source_stage,
        "dataset": dataset,
        "method": method,
        "seed": int(seed),
        "ref_kind": ref_kind,
        "cfg_id": cfg_id,
        "s_factor": float(s_factor),
        "b_int": float(metrics["b_int"]),
        "b_unit_h": float(metrics["b_unit_h"]),
        "b_phys": float(metrics["b_phys"]),
        "pillar_ink_length_35": float(metrics["pillar_ink_length_35"]),
        "contour_ink_length_35": float(metrics["contour_ink_length_35"]),
        "ink_ratio_35": float(metrics["ink_ratio_35"]),
        "projected_mean_pillar_len": float(metrics["projected_mean_pillar_len"]),
        "note": DIAG_NOTE,
    }


def _save_exported_layout(
    src_data: dict[str, Any],
    *,
    out_path: Path,
    height_mode: str,
    ref_kind: str,
    cfg_id: str,
    delta_ref: float,
    k_ref: int,
    s_factor: float,
    delta_eff: float,
    layer_heights: list[float],
    inv_audit: dict[str, Any],
    wf_result: dict[str, Any] | None,
    source_layout_path: str,
) -> None:
    out = dict(src_data)
    out["layer_heights"] = [float(h) for h in layer_heights]
    out["height_mode"] = height_mode
    src_zsp = src_data.get("z_spacing")
    z_sp = dict(src_zsp) if isinstance(src_zsp, dict) else {}
    z_sp["mode"] = height_mode
    z_sp["height_mode"] = height_mode
    z_sp["ref_kind"] = ref_kind
    z_sp["cfg_id"] = cfg_id
    z_sp["z_step_ratio"] = float(delta_ref)
    z_sp["k_ref"] = int(k_ref)
    z_sp["s_factor"] = float(s_factor)
    z_sp["delta_eff"] = float(delta_eff)
    z_sp["actual_total_height_phys"] = float(inv_audit["actual_total_height"])
    z_sp["total_height"] = float(inv_audit["actual_total_height_unit"])
    z_sp["source_layout_path"] = source_layout_path
    if wf_result is not None:
        z_sp.update({
            "u": list(wf_result["u"]),
            "delta_h": list(wf_result["delta_h"]),
            "delta_min": float(wf_result["alpha_min"]),
            "delta_max": float(wf_result["alpha_max"]),
            "beta_pil": float(wf_result["beta_pil"]),
            "beta_reg": float(wf_result["beta_reg"]),
            "at_lo_count": int(wf_result["at_lo_count"]),
            "at_hi_count": int(wf_result["at_hi_count"]),
            "kkt_u_max": float(wf_result["kkt_u_max"]),
            "kkt_dh_max": float(wf_result["kkt_dh_max"]),
        })
    z_sp["invariant_4_prime"] = dict(inv_audit)
    out["z_spacing"] = z_sp
    _atomic_write_text(out_path, json.dumps(out, ensure_ascii=False))


def _eval_fast_020h_only(
    ctx: dict[str, Any],
    data: dict[str, Any],
    z: np.ndarray,
    layer_heights: list[float] | np.ndarray,
    *,
    delta_ref: float,
    h_ref: float,
    vis35_cache: Any,
    layout_key: str,
    include_secondary_elev: bool = True,
    include_band_020h: bool = True,
    include_crossings: bool = True,
    full_width_band: bool = True,
) -> tuple[dict[str, Any], bool, float]:
    """Fast exact evaluator skipping unused 5*delta_ref band work (saves ~25% per eval)."""
    from experiments.visnotes_fixed_height_gap_03 import core_fast as cf

    t0 = time.perf_counter()
    d_ref = float(delta_ref)
    k_count = int(ctx["k_count"])
    heights = np.asarray(layer_heights, dtype=np.float64)[:k_count]
    dh = np.diff(heights) if k_count >= 2 else np.empty(0, dtype=np.float64)
    gap_min = float(np.min(dh)) if len(dh) else 0.0
    gap_max = float(np.max(dh)) if len(dh) else 0.0
    gap_ratio = float(gap_max / gap_min) if len(dh) and gap_min > 0.0 else (1.0 if not len(dh) else math.inf)
    total_height_unit = float(heights[-1] - heights[0]) if k_count >= 2 else 0.0
    total_height_phys = float(total_height_unit * d_ref)
    height_order_violations = int(np.count_nonzero(dh <= 0.0)) if k_count >= 2 else 0
    delta_eff_mean = float(total_height_phys / (k_count - 1)) if k_count >= 2 else d_ref

    # Optimization-only diagnostics (written strictly to diag_opt_only.csv, never primary CSVs)
    b_int = float(ctx["b_int"])
    b_unit_h = float(compute_physical_pillar_length(data, z, heights if k_count else None))
    b_phys = float(b_unit_h * d_ref)
    cos35 = math.cos(math.radians(ctx["elevation_primary"]))
    pillar_ink_35 = float(b_phys * cos35)
    contour_ink_35 = float(ctx["contour_ink_by_elev"][ctx["elevation_primary"]])
    ink_ratio_35 = float(pillar_ink_35 / contour_ink_35) if contour_ink_35 > 0.0 else 0.0
    n_shared = int(ctx["n_shared_pillars"])
    proj_mean_pillar_len = float(pillar_ink_35 / n_shared) if n_shared > 0 else 0.0

    cot35 = 1.0 / math.tan(math.radians(ctx["elevation_primary"]))
    sqrt_med_a = math.sqrt(max(0.0, float(ctx["med_face_area"])))
    dz_cot35 = delta_eff_mean * cot35
    face_to_shift = float(sqrt_med_a / dz_cot35) if dz_cot35 > 0.0 else math.inf

    elev_prim = float(ctx["elevation_primary"])
    elev_sec = float(ctx["elevation_secondary"])
    band_020h = 0.20 * float(h_ref)
    h_bytes = cf._heights_bytes_key(heights)
    vis35_key = (layout_key, elev_prim, h_bytes)
    b20_key = (layout_key, elev_prim, h_bytes, band_020h, bool(full_width_band))

    b20_res: dict[str, Any] | None = None
    need_band = False
    if include_band_020h:
        if vis35_cache is not None:
            b20_res = vis35_cache.get_band(b20_key)
        need_band = b20_res is None

    cache_hit = False
    vis35 = None
    cache35 = None
    if vis35_cache is not None:
        vis35, cache35 = vis35_cache.get_vis(vis35_key, need_band_cache=need_band)
        if vis35 is not None and (not need_band or cache35 is not None):
            cache_hit = True
            vis35_cache.hits_vis35 += 1
        else:
            vis35_cache.misses_vis35 += 1
            vis35, cache35 = cf._evaluate_visibility_from_context_fast(
                ctx, heights, elevation=elev_prim, keep_hits_for_bands=need_band,
            )
            vis35_cache.put_vis(vis35_key, vis35, cache35)
    else:
        vis35, cache35 = cf._evaluate_visibility_from_context_fast(
            ctx, heights, elevation=elev_prim, keep_hits_for_bands=need_band,
        )

    out: dict[str, Any] = {
        "num_layers": k_count,
        "used_layers": int(ctx["used_layers"]),
        "empty_layer_count": int(ctx["empty_layer_count"]),
        "delta_ref": d_ref,
        "delta_eff_mean": delta_eff_mean,
        "total_height_unit": total_height_unit,
        "total_height_phys": total_height_phys,
        "gap_min": gap_min,
        "gap_max": gap_max,
        "gap_ratio_max_min": gap_ratio,
        "overlap_violation_count": int(ctx["overlap_violations"]),
        "height_order_violation_count": height_order_violations,
        "penetration_inclusive": int(ctx["pen_info"]["inclusive"]),
        "b_int": b_int,
        "b_unit_h": b_unit_h,
        "b_phys": b_phys,
        "pillar_ink_length_35": pillar_ink_35,
        "contour_ink_length_35": contour_ink_35,
        "ink_ratio_35": ink_ratio_35,
        "projected_mean_pillar_len": proj_mean_pillar_len,
        "sqrt_medA_over_dz_cot35": face_to_shift,
        "mvar_35": vis35["mvar"],
        "mvar_worst_35": vis35["mvar_worst"],
        "mvar_aw_35": vis35["mvar_area_weighted"],
        "cvr80_35": vis35["cvr80"],
        "sop50_35": vis35["sop50"],
        "sop50_ratio_35": vis35["sop50_ratio"],
        "x2d": int(ctx["x2d"]),
    }

    if include_secondary_elev:
        vis18_key = (layout_key, elev_sec, h_bytes)
        vis18 = None
        if vis35_cache is not None:
            vis18, _ = vis35_cache.get_vis(vis18_key, need_band_cache=False)
            if vis18 is not None:
                vis35_cache.hits_vis18 += 1
            else:
                vis35_cache.misses_vis18 += 1
                vis18, _ = cf._evaluate_visibility_from_context_fast(
                    ctx, heights, elevation=elev_sec, keep_hits_for_bands=False,
                )
                vis35_cache.put_vis(vis18_key, vis18, None)
        else:
            vis18, _ = cf._evaluate_visibility_from_context_fast(
                ctx, heights, elevation=elev_sec, keep_hits_for_bands=False,
            )
        out.update({
            "mvar_18": vis18["mvar"],
            "mvar_aw_18": vis18["mvar_area_weighted"],
            "cvr80_18": vis18["cvr80"],
            "sop50_18": vis18["sop50"],
        })
    else:
        out.update({"mvar_18": "", "mvar_aw_18": "", "cvr80_18": "", "sop50_18": ""})

    if include_band_020h:
        if b20_res is None:
            band_fn = cf.evaluate_band_mvar_full_width if full_width_band else cf.evaluate_band_mvar_truncated
            shared_pair_cache = None
            if cache35 is not None:
                _, shared_pair_cache, _ = cf._ensure_band_cache_helpers(cache35)
                b20_res = band_fn(
                    ctx, cache35, band_020h, full_mvar=vis35["mvar"], vis_pair_cache=shared_pair_cache,
                )
            else:
                b20_res = {
                    "band_delta_h": band_020h, "window_count": 0, "truncated_skipped": 0,
                    "is_full_width": True, "mvar_mean": 1.0, "mvar_weighted": 1.0,
                    "mvar_min": 1.0, "densest_mvar": 1.0, "min_h_start": 0.0, "min_h_end": 0.0,
                }
            if vis35_cache is not None:
                vis35_cache.put_band(b20_key, b20_res)
        out.update({
            "band_020h": band_020h,
            "mvar_band_020h_mean": b20_res["mvar_mean"],
            "mvar_band_020h_weighted": b20_res["mvar_weighted"],
            "mvar_band_020h_densest": b20_res["densest_mvar"],
            "mvar_band_020h_min": b20_res["mvar_min"],
            "mvar_band_020h_windows": b20_res["window_count"],
            "mvar_band_020h_truncated_skipped": b20_res["truncated_skipped"],
            "mvar_band_020h_is_full_width": b20_res["is_full_width"],
            "mvar_band_020h_min_h_start": b20_res.get("min_h_start", ""),
            "mvar_band_020h_min_h_end": b20_res.get("min_h_end", ""),
        })
    else:
        for k in (
            "band_020h", "mvar_band_020h_mean", "mvar_band_020h_weighted",
            "mvar_band_020h_densest", "mvar_band_020h_min",
            "mvar_band_020h_windows", "mvar_band_020h_truncated_skipped",
            "mvar_band_020h_is_full_width", "mvar_band_020h_min_h_start",
            "mvar_band_020h_min_h_end",
        ):
            out[k] = ""

    if include_crossings:
        xc_key = (layout_key, elev_prim, h_bytes, 5.0 * d_ref, band_020h, 5)
        xc = vis35_cache.get_crossings(xc_key) if vis35_cache is not None else None
        if xc is None:
            xc = fhc._evaluate_25d_crossings_with_bands(
                ctx, heights, elevation=elev_prim,
                band_delta_5dv=5.0 * d_ref, band_delta_020h=band_020h, w_vis=5,
            )
            if vis35_cache is not None:
                vis35_cache.put_crossings(xc_key, xc)
        out.update({
            "x25d": xc["x25d"],
            "x25d_w5": xc["x25d_w5"],
            "x25d_band_020h": xc["x25d_band_020h"],
        })
    else:
        out.update({"x25d": "", "x25d_w5": "", "x25d_band_020h": ""})

    return out, cache_hit, time.perf_counter() - t0


# ===========================================================================
# Stage 0: Deterministic regeneration of missing seed 1..4 layouts
# ===========================================================================

def _regen_one_worker(task: tuple[str, str, int, str, int]) -> dict[str, Any]:
    ds_key, method, seed, out_dir_str, z_budget = task
    os.environ.update(THREAD_LIMITS)
    t0 = time.perf_counter()
    out_dir = Path(out_dir_str)
    out_path = out_dir / ds_key / f"{method}_seed{seed}.json"
    spec = DATASET_BY_KEY[ds_key]
    actual_sha = _sha256_file(spec.path)
    if actual_sha != spec.expected_sha256:
        raise RuntimeError(f"Input SHA-256 mismatch for {ds_key}: {actual_sha} != {spec.expected_sha256}")
    ref_run_path = BENCH_DIR / "runs" / ds_key / f"{method}_seed{seed}.json"
    ref_run = json.loads(ref_run_path.read_text(encoding="utf-8-sig"))
    k_ref = int(ref_run["k_ref"])
    delta_vis = float(ref_run["delta_vis"])

    if out_path.is_file():
        layout = json.loads(out_path.read_text(encoding="utf-8-sig"))
        reused = True
    else:
        raw_data = json.loads(spec.path.read_text(encoding="utf-8-sig"))
        if method == "proposed_fixedxy":
            cfg = GoldilocksCoLayoutConfig(
                mode="fixed", tau=0.0, seed=seed,
                z_budget_final=z_budget, library_path=str(DEFAULT_KERNEL_LIBRARY),
            )
        elif method == "proposed_anchored_025":
            cfg = GoldilocksCoLayoutConfig(
                mode="anchored", tau=0.25, t_outer=3,
                z_budget_final=z_budget, seed=seed, library_path=str(DEFAULT_KERNEL_LIBRARY),
            )
        elif method == "proposed_free":
            cfg = GoldilocksCoLayoutConfig(
                mode="free", tau=math.inf, t_outer=3,
                z_budget_final=z_budget, seed=seed, library_path=str(DEFAULT_KERNEL_LIBRARY),
            )
        else:
            raise ValueError(f"Unsupported regen method: {method}")
        layout, _rep = solve_goldilocks_co_layout(raw_data, cfg, k_ref=k_ref, delta_vis=delta_vis)
        if "initial_nodes" not in layout or not isinstance(layout["initial_nodes"], list):
            unit_data = normalize_to_unit_canvas(raw_data)
            layout["initial_nodes"] = _make_initial_nodes_list(unit_data)
        _atomic_write_text(out_path, json.dumps(layout, ensure_ascii=False))
        reused = False

    z = extract_layers(layout)
    k_obs = int(z.max()) + 1 if len(z) else 0
    heights_arr = np.asarray(layout.get("layer_heights", [float(i) for i in range(k_obs)]), dtype=np.float64)
    indep_ov = extract_overlaps_independent(layout)
    ov_viol = sum(1 for a, b in indep_ov if z[a] == z[b])
    vis_a = evaluate_visibility(layout, z, heights_arr, z_step_ratio=delta_vis, overlaps=indep_ov)
    ctx_chk = fhc.build_layout_context(layout, z, delta_ref=delta_vis)
    x2d_obs = int(ctx_chk["x2d"])
    pen_obs = int(ctx_chk["pen_info"]["inclusive"])
    mvar_obs = float(vis_a["mvar"])

    k_exp = int(ref_run["used_layers"])
    x2d_exp = int(ref_run["x2d"])
    pen_exp = int(ref_run["penetrations"])
    mvar_exp = float(ref_run["mvar"])
    mvar_diff = abs(mvar_obs - mvar_exp)
    parity_ok = (
        ov_viol == 0
        and k_obs == k_exp
        and x2d_obs == x2d_exp
        and pen_obs == pen_exp
        and mvar_diff <= 1e-9
    )
    return {
        "dataset": ds_key,
        "method": method,
        "seed": seed,
        "layout_path": _rel_path(out_path),
        "layout_sha256": _sha256_file(out_path),
        "input_sha256": actual_sha,
        "k_ref": k_ref,
        "delta_vis": delta_vis,
        "overlap_violations": int(ov_viol),
        "k_expected": k_exp,
        "k_observed": k_obs,
        "x2d_expected": x2d_exp,
        "x2d_observed": x2d_obs,
        "pen_expected": pen_exp,
        "pen_observed": pen_obs,
        "mvar_expected": mvar_exp,
        "mvar_observed": mvar_obs,
        "mvar_abs_diff": mvar_diff,
        "k_match": (k_obs == k_exp),
        "parity_ok": parity_ok,
        "reused": reused,
        "elapsed_seconds": time.perf_counter() - t0,
    }


def regen_missing_seeds(
    out_dir: Path,
    *,
    max_workers: int = 3,
    datasets: list[str] | None = None,
    seeds: list[int] | None = None,
    methods: list[str] | None = None,
    priority_first: tuple[str, str, int] | None = ("dblp_tpami_2020", "proposed_free", 1),
) -> dict[str, Any]:
    regen_dir = out_dir / "regen_bench_layouts"
    ds_list = list(datasets) if datasets else list(MULTISEED_DATASETS)
    sd_list = list(seeds) if seeds else [1, 2, 3, 4]
    md_list = list(methods) if methods else list(MULTISEED_PROPOSED_METHODS)
    tasks: list[tuple[str, str, int, str, int]] = []
    if priority_first is not None:
        pds, pm, ps = priority_first
        if pds in ds_list and pm in md_list and ps in sd_list:
            tasks.append((pds, pm, ps, str(regen_dir), 8000))
    for ds in ds_list:
        for m in md_list:
            for s in sd_list:
                t = (ds, m, s, str(regen_dir), 8000)
                if t not in tasks:
                    tasks.append(t)
    print(f"[regen] starting {len(tasks)} layouts with max_workers={max_workers}", flush=True)
    t0 = time.perf_counter()
    existing_mp = regen_dir / "regen_manifest.json"
    prior_map: dict[tuple[str, str, int], dict[str, Any]] = {}
    if existing_mp.is_file():
        old_m = json.loads(existing_mp.read_text(encoding="utf-8"))
        for rec in old_m.get("records", []):
            prior_map[(rec["dataset"], rec["method"], int(rec["seed"]))] = rec
    with ProcessPoolExecutor(max_workers=max_workers) as pool:
        futs = {pool.submit(_regen_one_worker, t): t for t in tasks}
        for fut in as_completed(futs):
            rec = fut.result()
            prior_map[(rec["dataset"], rec["method"], int(rec["seed"]))] = rec
            print(
                f"[regen] done {rec['dataset']}/{rec['method']}/seed{rec['seed']} "
                f"K={rec['k_observed']}/{rec['k_expected']} x2d={rec['x2d_observed']}/{rec['x2d_expected']} "
                f"pen={rec['pen_observed']}/{rec['pen_expected']} mvar_diff={rec['mvar_abs_diff']:.2e} "
                f"parity={rec['parity_ok']} reused={rec['reused']} {rec['elapsed_seconds']:.1f}s",
                flush=True,
            )
    merged = sorted(prior_map.values(), key=lambda r: (r["dataset"], r["method"], int(r["seed"])))
    git = _git_info()
    try:
        diff_vs_bench = subprocess.check_output(
            [
                "git", "diff", BENCH_COMMIT, "--stat", "--",
                "experiments/visnotes_goldilocks_co_layout.py",
                "experiments/visnotes_goldilocks_bench_01/run_benchmark.py",
                "experiments/visnotes_goldilocks_bench_01/run_experiment.py",
                "experiments/visnotes_co_unfolding.py",
                "experiments/visnotes_readability_metrics.py",
                "experiments/visnotes_visibility.py",
                "native/",
                "solve_layers_compact.py",
            ],
            cwd=str(ROOT), text=True, stderr=subprocess.DEVNULL,
        ).strip()
    except Exception as exc:
        diff_vs_bench = f"error: {exc}"
    manifest = {
        "experiment_id": EXPERIMENT_ID,
        "task": "regen_bench_layouts",
        "bench_commit": BENCH_COMMIT,
        "bench_manifest": _verify_bench_manifest(BENCH_DIR),
        **git,
        "diff_vs_bench_commit": diff_vs_bench,
        "command": sys.argv,
        "total_elapsed_seconds": time.perf_counter() - t0,
        "total_records": len(merged),
        "all_k_match": all(r["k_match"] for r in merged),
        "all_parity_ok": all(r["parity_ok"] for r in merged),
        "records": merged,
    }
    _atomic_write_text(regen_dir / "regen_manifest.json", json.dumps(manifest, ensure_ascii=False, indent=2))
    return manifest


# ===========================================================================
# Stage 1: Speed & parity benchmark + tpami_2020 0.2H truncated vs full-width
# ===========================================================================

def run_speed_parity(out_dir: Path) -> dict[str, Any]:
    from experiments.visnotes_fixed_height_gap_03 import core_fast as cf
    from experiments.visnotes_readability_metrics import compute_window_crossing_table

    print("[speed_parity] start dblp_tpami_2020/proposed_free/H_ref", flush=True)
    ds = "dblp_tpami_2020"
    method = "proposed_free"
    p = BENCH_DIR / "layouts" / ds / f"{method}_seed0.json"
    data = json.loads(p.read_text(encoding="utf-8-sig"))
    z = extract_layers(data)
    k_val = int(z.max()) + 1
    k_ref = int(data["z_spacing"]["k_ref"])
    method_ks = {}
    for m in BENCH_METHODS:
        md = json.loads((BENCH_DIR / "layouts" / ds / f"{m}_seed0.json").read_text(encoding="utf-8-sig"))
        mz = extract_layers(md)
        method_ks[m] = int(mz.max()) + 1
    refs = cf.compute_height_references(k_ref, method_ks)
    delta_ref = float(refs["delta_ref"])
    h_ref = float(refs["H_ref"])
    sc = cf.compute_s_factor(k_val, h_ref, delta_ref)
    s_val = float(sc["s_factor"])
    d_eff = float(sc["delta_eff"])
    h_unif = (np.arange(k_val, dtype=np.float64) * s_val).tolist()

    # Old baseline timings & metrics
    t0 = time.perf_counter()
    ctx_old = fhc.build_layout_context(data, z, delta_ref=delta_ref)
    t_ctx_old = time.perf_counter() - t0

    t0 = time.perf_counter()
    xtbl_old = compute_window_crossing_table(
        data, k_val, d_eff, w_vis=5, azimuths=fhc.AZIMUTHS,
        elevation=fhc.ELEVATION_PRIMARY, normalize_canvas="never",
    )
    t_xtbl_old = time.perf_counter() - t0

    t0 = time.perf_counter()
    cong_old = fhc.compute_congestion_at_delta_eff(
        data, z, delta_eff=d_eff, num_layers=k_val, crossing_table=xtbl_old,
    )
    t_cong_old = time.perf_counter() - t0

    t0 = time.perf_counter()
    met_old_unif = fhc.evaluate_gap_layout_metrics(
        data, z, h_unif, delta_ref=delta_ref, h_ref=h_ref, ctx=ctx_old,
    )
    t_eval_old = time.perf_counter() - t0

    # Fast timings & metrics (truncated mode for 1:1 parity)
    t0 = time.perf_counter()
    ctx_fast = cf.build_layout_context_fast(data, z, delta_ref=delta_ref, layout_key=f"{ds}/{method}/s0")
    t_ctx_fast = time.perf_counter() - t0

    t0 = time.perf_counter()
    xtbl_fast = cf.compute_window_crossing_table_fast(
        data, k_val, d_eff, w_vis=5, azimuths=fhc.AZIMUTHS,
        elevation=fhc.ELEVATION_PRIMARY, normalize_canvas="never",
    )
    t_xtbl_fast = time.perf_counter() - t0

    t0 = time.perf_counter()
    cong_fast = cf.compute_congestion_at_delta_eff_fast(
        data, z, delta_eff=d_eff, num_layers=k_val, crossing_table=xtbl_fast,
    )
    t_cong_fast = time.perf_counter() - t0

    t0 = time.perf_counter()
    met_fast_trunc_unif = cf.evaluate_gap_layout_metrics_fast(
        data, z, h_unif, delta_ref=delta_ref, h_ref=h_ref, ctx=ctx_fast, full_width_band=False,
    )
    t_eval_fast = time.perf_counter() - t0

    # Parity diffs (uniform)
    shared_diffs: dict[str, float] = {}
    for k in sorted(set(met_old_unif) & set(met_fast_trunc_unif)):
        va, vb = met_old_unif[k], met_fast_trunc_unif[k]
        if isinstance(va, (int, float)) and isinstance(vb, (int, float)) and not isinstance(va, bool):
            shared_diffs[k] = abs(float(va) - float(vb))
    max_metric_diff = max(shared_diffs.values()) if shared_diffs else 0.0
    xtbl_diff = int(np.max(np.abs(np.asarray(xtbl_old["table"]) - np.asarray(xtbl_fast["table"]))))
    cong_diff = float(np.max(np.abs(np.asarray(cong_old["congestion"]) - np.asarray(cong_fast["congestion"]))))

    # Solve WF_deff (0.25, 0.0, 0.45) and compare truncated vs full-width 0.2H band!
    wf_ctrl = cf.solve_normalized_wf_custom(
        cong_fast["congestion"], cong_fast["pillars"],
        s_factor=s_val, alpha_min=0.45, alpha_max=WF_ALPHA_MAX,
        beta_pil=0.25, beta_reg=0.0,
    )
    h_wf = wf_ctrl["layer_heights"]

    met_trunc_wf = cf.evaluate_gap_layout_metrics_fast(
        data, z, h_wf, delta_ref=delta_ref, h_ref=h_ref, ctx=ctx_fast, full_width_band=False,
    )
    met_fw_unif = cf.evaluate_gap_layout_metrics_fast(
        data, z, h_unif, delta_ref=delta_ref, h_ref=h_ref, ctx=ctx_fast, full_width_band=True,
    )
    met_fw_wf = cf.evaluate_gap_layout_metrics_fast(
        data, z, h_wf, delta_ref=delta_ref, h_ref=h_ref, ctx=ctx_fast, full_width_band=True,
    )

    def _band_snap(m: dict[str, Any]) -> dict[str, Any]:
        return {
            "mvar_35": float(m["mvar_35"]),
            "mvar_18": float(m["mvar_18"]),
            "mean": float(m["mvar_band_020h_mean"]),
            "weighted": float(m["mvar_band_020h_weighted"]),
            "densest": float(m["mvar_band_020h_densest"]),
            "min": float(m["mvar_band_020h_min"]),
            "windows": int(m["mvar_band_020h_windows"]),
            "truncated_skipped": int(m.get("mvar_band_020h_truncated_skipped", 0)),
            "is_full_width": bool(m.get("mvar_band_020h_is_full_width", True)),
        }

    result = {
        "dataset": ds,
        "method": method,
        "seed": 0,
        "ref_kind": "H_ref",
        "k": k_val,
        "k_ref": k_ref,
        "s_factor": s_val,
        "delta_eff": d_eff,
        "layout_sha256": _sha256_file(p),
        "timings_seconds": {
            "ctx_old": t_ctx_old, "ctx_fast": t_ctx_fast,
            "ctx_speedup": t_ctx_old / max(t_ctx_fast, 1e-9),
            "xing_table_old": t_xtbl_old, "xing_table_fast": t_xtbl_fast,
            "xing_table_speedup": t_xtbl_old / max(t_xtbl_fast, 1e-9),
            "cong_with_precomputed_xtbl_old": t_cong_old, "cong_with_precomputed_xtbl_fast": t_cong_fast,
            "full_eval_old": t_eval_old, "full_eval_fast_truncated": t_eval_fast,
            "full_eval_speedup": t_eval_old / max(t_eval_fast, 1e-9),
            "total_pipeline_old": t_ctx_old + t_xtbl_old + t_cong_old + t_eval_old,
            "total_pipeline_fast": t_ctx_fast + t_xtbl_fast + t_cong_fast + t_eval_fast,
            "total_pipeline_speedup": (
                (t_ctx_old + t_xtbl_old + t_cong_old + t_eval_old)
                / max(t_ctx_fast + t_xtbl_fast + t_cong_fast + t_eval_fast, 1e-9)
            ),
        },
        "parity": {
            "max_metric_abs_diff": max_metric_diff,
            "nonzero_diff_metrics": {k: v for k, v in shared_diffs.items() if v > 0.0},
            "xing_table_max_abs_diff": xtbl_diff,
            "congestion_max_abs_diff": cong_diff,
            "bit_exact_eval": (max_metric_diff == 0.0 and xtbl_diff == 0 and cong_diff == 0.0),
        },
        "tpami_2020_band_020h_comparison": {
            "truncated_uniform": _band_snap(met_fast_trunc_unif),
            "truncated_wf_ctrl": _band_snap(met_trunc_wf),
            "full_width_uniform": _band_snap(met_fw_unif),
            "full_width_wf_ctrl": _band_snap(met_fw_wf),
            "wf_ctrl_kkt_u_max": float(wf_ctrl["kkt_u_max"]),
            "wf_ctrl_kkt_dh_max": float(wf_ctrl["kkt_dh_max"]),
            "wf_ctrl_top3_u": _top3_u_str(wf_ctrl["u"]),
            "claim_9697_truncated_unif_min_delta": float(met_trunc_wf["mvar_band_020h_min"] - met_fast_trunc_unif["mvar_band_020h_min"]),
            "claim_9697_full_width_min_delta": float(met_fw_wf["mvar_band_020h_min"] - met_fw_unif["mvar_band_020h_min"]),
        },
    }
    _atomic_write_text(out_dir / "speed_parity.json", json.dumps(result, ensure_ascii=False, indent=2))
    print(
        f"[speed_parity] done speedup(eval={result['timings_seconds']['full_eval_speedup']:.2f}x, "
        f"xtbl={result['timings_seconds']['xing_table_speedup']:.2f}x, "
        f"pipe={result['timings_seconds']['total_pipeline_speedup']:.2f}x) "
        f"max_diff={max_metric_diff:.2e} "
        f"020H_min(trunc: {met_fast_trunc_unif['mvar_band_020h_min']:.4f}->{met_trunc_wf['mvar_band_020h_min']:.4f}, "
        f"fw: {met_fw_unif['mvar_band_020h_min']:.4f}->{met_fw_wf['mvar_band_020h_min']:.4f})",
        flush=True,
    )
    return result


# ===========================================================================
# Stage 2: RQ-WF (8 datasets x 4 methods x 20 WF configs @ H_ref + THMS repro)
# ===========================================================================

def _rq_wf_dataset_worker(task: tuple[str, list[tuple[float, float, float]]]) -> dict[str, Any]:
    ds, wf_cfgs = task
    os.environ.update(THREAD_LIMITS)
    from experiments.visnotes_fixed_height_gap_03 import core_fast as cf

    t_ds = time.perf_counter()
    ds_dir = BENCH_DIR / "layouts" / ds
    loaded: dict[str, dict[str, Any]] = {}
    method_ks: dict[str, int] = {}
    input_shas: dict[str, str] = {}
    k_ref: int | None = None
    for m in BENCH_METHODS:
        p = ds_dir / f"{m}_seed0.json"
        data = json.loads(p.read_text(encoding="utf-8-sig"))
        z = extract_layers(data)
        loaded[m] = data
        method_ks[m] = int(z.max()) + 1 if len(z) else 0
        input_shas[m] = _sha256_file(p)
        zsp = data.get("z_spacing", {})
        if isinstance(zsp, dict) and zsp.get("k_ref") is not None:
            k_ref = int(zsp["k_ref"])
    assert k_ref is not None
    refs = cf.compute_height_references(k_ref, method_ks)
    delta_ref = float(refs["delta_ref"])
    h_ref = float(refs["H_ref"])
    h_floor = float(refs["H_floor"])

    wf_rows: list[dict[str, Any]] = []
    diag_rows: list[dict[str, Any]] = []
    floor_rows: list[dict[str, Any]] = []
    uniform_ref_rows: list[dict[str, Any]] = []

    for m in BENCH_METHODS:
        data = loaded[m]
        z = extract_layers(data)
        k_val = method_ks[m]
        lkey = f"{ds}/{m}/s0"
        ctx = cf.build_layout_context_fast(data, z, delta_ref=delta_ref, layout_key=lkey)
        ref_pz = int(ctx["pen_info"]["inclusive"])
        vis_cache = cf.Vis35Cache(max_band_entries=2, max_scalar_entries=128)

        # H_ref congestion
        sc_ref = cf.compute_s_factor(k_val, h_ref, delta_ref)
        s_ref = float(sc_ref["s_factor"])
        d_eff_ref = float(sc_ref["delta_eff"])
        cong_ref = cf.compute_congestion_at_delta_eff_fast(
            data, z, delta_eff=d_eff_ref, num_layers=k_val,
        )

        # Uniform @ H_ref baseline (needed for RQ-REG & fallback)
        h_unif_ref = (np.arange(k_val, dtype=np.float64) * s_ref).tolist()
        mu_ref, _, dt_u = _eval_fast_020h_only(
            ctx, data, z, h_unif_ref, delta_ref=delta_ref, h_ref=h_ref,
            vis35_cache=vis_cache, layout_key=lkey,
        )
        uniform_ref_rows.append({
            "dataset": ds, "method": m, "seed": 0, "ref_kind": "H_ref", "cfg_id": "uniform",
            "s_factor": s_ref, "num_layers": k_val, "gap_ratio_max_min": 1.0, "at_lo_count": 0,
            **{k: mu_ref[k] for k in (
                "mvar_35", "mvar_18", "cvr80_35", "sop50_35", "x25d",
                "mvar_band_020h_mean", "mvar_band_020h_weighted", "mvar_band_020h_densest",
                "mvar_band_020h_min", "mvar_band_020h_truncated_skipped",
                "sqrt_medA_over_dz_cot35", "penetration_inclusive",
            )},
        })

        for bp, br, umin in wf_cfgs:
            cfg_id = _wf_cfg_id(bp, br, umin)
            wf = cf.solve_normalized_wf_custom(
                cong_ref["congestion"], cong_ref["pillars"],
                s_factor=s_ref, alpha_min=umin, alpha_max=WF_ALPHA_MAX,
                beta_pil=bp, beta_reg=br, strict_kkt=False,
            )
            met, cache_hit, dt_m = _eval_fast_020h_only(
                ctx, data, z, wf["layer_heights"], delta_ref=delta_ref, h_ref=h_ref,
                vis35_cache=vis_cache, layout_key=lkey,
            )
            inv = fhc.audit_invariant_4_prime(
                height_mode="normalized_fh_wf_deff",
                layers=z,
                layer_heights=wf["layer_heights"],
                delta_ref=delta_ref,
                expected_total_height_phys=float(sc_ref["expected_total_height_phys"]),
                s_factor=s_ref,
                overlap_violation_count=met["overlap_violation_count"],
                penetration_inclusive=met["penetration_inclusive"],
                reference_penetration_inclusive=ref_pz,
                b_int=met["b_int"], b_unit_h=met["b_unit_h"], b_phys=met["b_phys"],
                wf_result=wf,
                alpha_min=umin, alpha_max=WF_ALPHA_MAX,
                kkt_tol=1e-12,
            )
            wf_rows.append({
                "dataset": ds, "method": m, "seed": 0, "ref_kind": "H_ref", "cfg_id": cfg_id,
                "beta_pil": bp, "beta_reg": br, "u_min": umin, "u_max_bound": WF_ALPHA_MAX,
                "is_repro_row": False,
                "num_layers": k_val, "used_layers": met["used_layers"],
                "empty_layer_count": met["empty_layer_count"],
                "k_ref": k_ref, "delta_ref": delta_ref,
                "target_height_phys": h_ref,
                "actual_total_height_phys": inv["actual_total_height"],
                "s_factor": s_ref, "delta_eff": d_eff_ref,
                "u_min_obs": wf["u_min"], "u_max_obs": wf["u_max"],
                "gap_min": wf["gap_min"], "gap_max": wf["gap_max"],
                "gap_ratio_max_min": wf["gap_ratio_max_min"],
                "at_lo_count": wf["at_lo_count"], "at_hi_count": wf["at_hi_count"],
                "top3_u": _top3_u_str(wf["u"]),
                "kkt_u_max_residual": wf["kkt_u_max"],
                "kkt_dh_max_residual": wf["kkt_dh_max"],
                "kkt_ok": bool(wf["kkt_ok"]),
                "invariant_4p_passed": bool(inv["passed"]),
                "vis35_cache_hit": bool(cache_hit),
                "eval_seconds": dt_m,
                **{k: met[k] for k in (
                    "mvar_35", "mvar_worst_35", "mvar_aw_35", "cvr80_35", "sop50_35", "sop50_ratio_35",
                    "mvar_18", "mvar_aw_18", "cvr80_18", "sop50_18",
                    "band_020h", "mvar_band_020h_mean", "mvar_band_020h_weighted",
                    "mvar_band_020h_densest", "mvar_band_020h_min",
                    "mvar_band_020h_windows", "mvar_band_020h_truncated_skipped",
                    "mvar_band_020h_is_full_width", "mvar_band_020h_min_h_start",
                    "mvar_band_020h_min_h_end",
                    "x2d", "x25d", "x25d_w5", "x25d_band_020h",
                    "sqrt_medA_over_dz_cot35",
                    "penetration_inclusive", "overlap_violation_count", "height_order_violation_count",
                )},
            })
            diag_rows.append(_diag_opt_row("rq_wf", ds, m, 0, "H_ref", cfg_id, s_ref, met))

        # Extra repro rows: dblp_thms_2023/proposed_anchored_025 (2.0, 0.0, 0.45) at H_ref & H_greedy
        if ds == "dblp_thms_2023" and m == "proposed_anchored_025":
            bp, br, umin = WF_THMS_REPRO
            for rk in ("H_ref", "H_greedy"):
                tgt = float(refs[rk])
                sc_r = cf.compute_s_factor(k_val, tgt, delta_ref)
                sr = float(sc_r["s_factor"])
                der = float(sc_r["delta_eff"])
                cong_r = cong_ref if math.isclose(der, d_eff_ref, rel_tol=1e-9, abs_tol=1e-12) else cf.compute_congestion_at_delta_eff_fast(
                    data, z, delta_eff=der, num_layers=k_val,
                )
                wf_r = cf.solve_normalized_wf_custom(
                    cong_r["congestion"], cong_r["pillars"],
                    s_factor=sr, alpha_min=umin, alpha_max=WF_ALPHA_MAX,
                    beta_pil=bp, beta_reg=br, strict_kkt=False,
                )
                met_r, ch_r, dt_r = _eval_fast_020h_only(
                    ctx, data, z, wf_r["layer_heights"], delta_ref=delta_ref, h_ref=h_ref,
                    vis35_cache=vis_cache, layout_key=lkey,
                )
                inv_r = fhc.audit_invariant_4_prime(
                    height_mode="normalized_fh_wf_deff",
                    layers=z, layer_heights=wf_r["layer_heights"],
                    delta_ref=delta_ref,
                    expected_total_height_phys=float(sc_r["expected_total_height_phys"]),
                    s_factor=sr,
                    overlap_violation_count=met_r["overlap_violation_count"],
                    penetration_inclusive=met_r["penetration_inclusive"],
                    reference_penetration_inclusive=ref_pz,
                    b_int=met_r["b_int"], b_unit_h=met_r["b_unit_h"], b_phys=met_r["b_phys"],
                    wf_result=wf_r, alpha_min=umin, alpha_max=WF_ALPHA_MAX, kkt_tol=1e-12,
                )
                wf_rows.append({
                    "dataset": ds, "method": m, "seed": 0, "ref_kind": rk,
                    "cfg_id": _wf_cfg_id(bp, br, umin),
                    "beta_pil": bp, "beta_reg": br, "u_min": umin, "u_max_bound": WF_ALPHA_MAX,
                    "is_repro_row": True,
                    "num_layers": k_val, "used_layers": met_r["used_layers"],
                    "empty_layer_count": met_r["empty_layer_count"],
                    "k_ref": k_ref, "delta_ref": delta_ref,
                    "target_height_phys": tgt,
                    "actual_total_height_phys": inv_r["actual_total_height"],
                    "s_factor": sr, "delta_eff": der,
                    "u_min_obs": wf_r["u_min"], "u_max_obs": wf_r["u_max"],
                    "gap_min": wf_r["gap_min"], "gap_max": wf_r["gap_max"],
                    "gap_ratio_max_min": wf_r["gap_ratio_max_min"],
                    "at_lo_count": wf_r["at_lo_count"], "at_hi_count": wf_r["at_hi_count"],
                    "top3_u": _top3_u_str(wf_r["u"]),
                    "kkt_u_max_residual": wf_r["kkt_u_max"],
                    "kkt_dh_max_residual": wf_r["kkt_dh_max"],
                    "kkt_ok": bool(wf_r["kkt_ok"]),
                    "invariant_4p_passed": bool(inv_r["passed"]),
                    "vis35_cache_hit": bool(ch_r),
                    "eval_seconds": dt_r,
                    **{k: met_r[k] for k in (
                        "mvar_35", "mvar_worst_35", "mvar_aw_35", "cvr80_35", "sop50_35", "sop50_ratio_35",
                        "mvar_18", "mvar_aw_18", "cvr80_18", "sop50_18",
                        "band_020h", "mvar_band_020h_mean", "mvar_band_020h_weighted",
                        "mvar_band_020h_densest", "mvar_band_020h_min",
                        "mvar_band_020h_windows", "mvar_band_020h_truncated_skipped",
                        "mvar_band_020h_is_full_width", "mvar_band_020h_min_h_start",
                        "mvar_band_020h_min_h_end",
                        "x2d", "x25d", "x25d_w5", "x25d_band_020h",
                        "sqrt_medA_over_dz_cot35",
                        "penetration_inclusive", "overlap_violation_count", "height_order_violation_count",
                    )},
                })

        # H_floor uniform + old WF control (and best WF will be added post-selection)
        if m in ("greedy_firstfit", "proposed_fixedxy", "proposed_free"):
            sc_fl = cf.compute_s_factor(k_val, h_floor, delta_ref)
            s_fl = float(sc_fl["s_factor"])
            d_eff_fl = float(sc_fl["delta_eff"])
            h_unif_fl = (np.arange(k_val, dtype=np.float64) * s_fl).tolist()
            mf_u, _, _ = _eval_fast_020h_only(
                ctx, data, z, h_unif_fl, delta_ref=delta_ref, h_ref=h_ref,
                vis35_cache=vis_cache, layout_key=lkey,
            )
            floor_rows.append({
                "dataset": ds, "method": m, "ref_kind": "H_floor", "cfg_id": "uniform",
                "s_factor": s_fl, "num_layers": k_val, "gap_ratio_max_min": 1.0, "at_lo_count": 0,
                **{k: mf_u[k] for k in (
                    "mvar_35", "mvar_18", "cvr80_35", "x25d",
                    "mvar_band_020h_mean", "mvar_band_020h_weighted",
                    "mvar_band_020h_densest", "mvar_band_020h_min",
                    "sqrt_medA_over_dz_cot35",
                )},
            })
            cong_fl = cong_ref if math.isclose(d_eff_fl, d_eff_ref, rel_tol=1e-9, abs_tol=1e-12) else cf.compute_congestion_at_delta_eff_fast(
                data, z, delta_eff=d_eff_fl, num_layers=k_val,
            )
            wf_fl = cf.solve_normalized_wf_custom(
                cong_fl["congestion"], cong_fl["pillars"],
                s_factor=s_fl, alpha_min=WF_CTRL_OLD[2], alpha_max=WF_ALPHA_MAX,
                beta_pil=WF_CTRL_OLD[0], beta_reg=WF_CTRL_OLD[1],
            )
            mf_w, _, _ = _eval_fast_020h_only(
                ctx, data, z, wf_fl["layer_heights"], delta_ref=delta_ref, h_ref=h_ref,
                vis35_cache=vis_cache, layout_key=lkey,
            )
            floor_rows.append({
                "dataset": ds, "method": m, "ref_kind": "H_floor", "cfg_id": _wf_cfg_id(*WF_CTRL_OLD),
                "s_factor": s_fl, "num_layers": k_val,
                "gap_ratio_max_min": wf_fl["gap_ratio_max_min"], "at_lo_count": wf_fl["at_lo_count"],
                **{k: mf_w[k] for k in (
                    "mvar_35", "mvar_18", "cvr80_35", "x25d",
                    "mvar_band_020h_mean", "mvar_band_020h_weighted",
                    "mvar_band_020h_densest", "mvar_band_020h_min",
                    "sqrt_medA_over_dz_cot35",
                )},
            })

    return {
        "dataset": ds,
        "k_ref": k_ref,
        "refs": refs,
        "method_ks": method_ks,
        "input_shas": input_shas,
        "wf_rows": wf_rows,
        "diag_rows": diag_rows,
        "uniform_ref_rows": uniform_ref_rows,
        "floor_rows": floor_rows,
        "elapsed_seconds": time.perf_counter() - t_ds,
    }


def _summarize_wf_grid(wf_rows: list[dict[str, Any]]) -> tuple[list[dict[str, Any]], tuple[float, float, float], str]:
    grid_rows = [r for r in wf_rows if str(r.get("is_repro_row", "")).lower() not in ("true", "1") and r["ref_kind"] == "H_ref"]
    by_cfg: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in grid_rows:
        by_cfg[r["cfg_id"]].append(r)

    ctrl_id = _wf_cfg_id(*WF_CTRL_OLD)
    ctrl_means: dict[str, dict[str, float]] = {}
    scopes = {
        "all_32": lambda r: True,
        "proposed_free_8": lambda r: r["method"] == "proposed_free",
        "proposed_fixedxy_8": lambda r: r["method"] == "proposed_fixedxy",
        "proposed_anchored_025_8": lambda r: r["method"] == "proposed_anchored_025",
    }

    for sc_name, pred in scopes.items():
        cr = [r for r in by_cfg[ctrl_id] if pred(r)]
        ctrl_means[sc_name] = {
            "mvar_35": float(np.mean([float(r["mvar_35"]) for r in cr])),
            "mvar_18": float(np.mean([float(r["mvar_18"]) for r in cr])),
            "mvar_020h_min": float(np.mean([float(r["mvar_band_020h_min"]) for r in cr])),
        }

    summary_rows: list[dict[str, Any]] = []
    for cfg_id, crows in sorted(by_cfg.items()):
        bp = float(crows[0]["beta_pil"])
        br = float(crows[0]["beta_reg"])
        umin = float(crows[0]["u_min"])
        idx = {(r["dataset"], r["method"]): r for r in crows}
        datasets = sorted({r["dataset"] for r in crows})

        def _wins(method: str, col: str, higher_better: bool = True) -> int:
            w = 0
            for d in datasets:
                a = float(idx[(d, method)][col])
                b = float(idx[(d, "greedy_firstfit")][col])
                if (a > b) if higher_better else (a < b):
                    w += 1
            return w

        tp_top3 = idx.get(("dblp_tpami_2020", "proposed_free"), {}).get("top3_u", "")
        vp_top3 = idx.get(("vispubdata_2010_2021_lcc", "proposed_free"), {}).get("top3_u", "")

        for sc_name, pred in scopes.items():
            sr = [r for r in crows if pred(r)]
            m35 = float(np.mean([float(r["mvar_35"]) for r in sr]))
            m18 = float(np.mean([float(r["mvar_18"]) for r in sr]))
            m020_min = float(np.mean([float(r["mvar_band_020h_min"]) for r in sr]))
            m020_min_worst = float(min(float(r["mvar_band_020h_min"]) for r in sr))
            dm35 = m35 - ctrl_means[sc_name]["mvar_35"]
            dm18 = m18 - ctrl_means[sc_name]["mvar_18"]
            dm020_min = m020_min - ctrl_means[sc_name]["mvar_020h_min"]
            at_lo_cases = sum(1 for r in sr if int(r["at_lo_count"]) > 0)
            at_lo_sum = sum(int(r["at_lo_count"]) for r in sr)
            at_hi_cases = sum(1 for r in sr if int(r["at_hi_count"]) > 0)
            at_hi_sum = sum(int(r["at_hi_count"]) for r in sr)
            gr_mean = float(np.mean([float(r["gap_ratio_max_min"]) for r in sr]))
            gr_max = float(max(float(r["gap_ratio_max_min"]) for r in sr))
            c_lo = (at_lo_sum == 0)
            c_gr = (gr_max <= 2.2)
            c_min = (m020_min > ctrl_means[sc_name]["mvar_020h_min"])
            c_dm = (dm35 >= -0.008)
            meets = (c_lo and c_gr and c_min and c_dm)
            summary_rows.append({
                "scope": sc_name, "cfg_id": cfg_id, "beta_pil": bp, "beta_reg": br, "u_min": umin,
                "n_cases": len(sr),
                "at_lo_cases": at_lo_cases, "at_lo_sum": at_lo_sum,
                "at_hi_cases": at_hi_cases, "at_hi_sum": at_hi_sum,
                "gap_ratio_mean": gr_mean, "gap_ratio_max": gr_max,
                "max_kkt_u": float(max(float(r["kkt_u_max_residual"]) for r in sr)),
                "max_kkt_dh": float(max(float(r["kkt_dh_max_residual"]) for r in sr)),
                "all_kkt_ok": all(float(r["kkt_u_max_residual"]) <= 1e-12 and float(r["kkt_dh_max_residual"]) <= 1e-12 for r in sr),
                "mvar_35_mean": m35, "mvar_35_delta_vs_ctrl": dm35,
                "mvar_18_mean": m18, "mvar_18_delta_vs_ctrl": dm18,
                "cvr80_35_mean": float(np.mean([float(r["cvr80_35"]) for r in sr])),
                "sop50_35_mean": float(np.mean([float(r["sop50_35"]) for r in sr])),
                "x25d_mean": float(np.mean([float(r["x25d"]) for r in sr])),
                "mvar_020h_min_mean": m020_min, "mvar_020h_min_worst": m020_min_worst,
                "mvar_020h_min_delta_vs_ctrl": dm020_min,
                "mvar_020h_weighted_mean": float(np.mean([float(r["mvar_band_020h_weighted"]) for r in sr])),
                "mvar_020h_densest_mean": float(np.mean([float(r["mvar_band_020h_densest"]) for r in sr])),
                "tpami_2020_top3_u": tp_top3, "vispubdata_top3_u": vp_top3,
                "win_fx_mvar35": _wins("proposed_fixedxy", "mvar_35", True),
                "win_fx_mvar18": _wins("proposed_fixedxy", "mvar_18", True),
                "win_fx_x25d": _wins("proposed_fixedxy", "x25d", False),
                "win_fx_020h_min": _wins("proposed_fixedxy", "mvar_band_020h_min", True),
                "win_anc_mvar35": _wins("proposed_anchored_025", "mvar_35", True),
                "win_anc_mvar18": _wins("proposed_anchored_025", "mvar_18", True),
                "win_anc_x25d": _wins("proposed_anchored_025", "x25d", False),
                "win_anc_020h_min": _wins("proposed_anchored_025", "mvar_band_020h_min", True),
                "win_free_mvar35": _wins("proposed_free", "mvar_35", True),
                "win_free_mvar18": _wins("proposed_free", "mvar_18", True),
                "win_free_x25d": _wins("proposed_free", "x25d", False),
                "win_free_020h_min": _wins("proposed_free", "mvar_band_020h_min", True),
                "crit_at_lo_zero": c_lo, "crit_gap_ratio_le_2_2": c_gr,
                "crit_min020h_improved": c_min, "crit_dmvar35_ge_m0008": c_dm,
                "meets_all_criteria": meets, "is_selected_best": False,
            })

    # Select best on all_32 meeting all criteria (excluding old controls if a new grid point meets all)
    all32 = [r for r in summary_rows if r["scope"] == "all_32"]
    cands = [r for r in all32 if r["meets_all_criteria"] and r["cfg_id"] != ctrl_id]
    if cands:
        best_row = max(cands, key=lambda r: (r["mvar_35_mean"], r["mvar_020h_min_mean"], -r["gap_ratio_max"]))
        sel_reason = "meets_all_criteria_all_32_highest_mvar35"
    else:
        # Pareto fallback: prioritize at_lo==0, gap_ratio<=2.2, then mvar_020h_min + mvar_35
        non_ctrl = [r for r in all32 if r["cfg_id"] not in (ctrl_id, _wf_cfg_id(*WF_CTRL_PURE))]
        best_row = max(
            non_ctrl,
            key=lambda r: (
                1 if r["crit_at_lo_zero"] else 0,
                1 if r["crit_gap_ratio_le_2_2"] else 0,
                1 if r["crit_min020h_improved"] else 0,
                1 if r["crit_dmvar35_ge_m0008"] else 0,
                r["mvar_35_mean"] + 0.5 * r["mvar_020h_min_mean"],
            ),
        )
        sel_reason = "pareto_fallback_no_config_met_all_criteria"

    best_cfg_id = best_row["cfg_id"]
    best_tuple = (float(best_row["beta_pil"]), float(best_row["beta_reg"]), float(best_row["u_min"]))
    for r in summary_rows:
        if r["cfg_id"] == best_cfg_id:
            r["is_selected_best"] = True
    return summary_rows, best_tuple, sel_reason


def _compute_h_floor_for_best_wf(best_wf: tuple[float, float, float]) -> list[dict[str, Any]]:
    from experiments.visnotes_fixed_height_gap_03 import core_fast as cf

    bp, br, umin = best_wf
    cid = _wf_cfg_id(bp, br, umin)
    rows: list[dict[str, Any]] = []
    for ds in BENCH_DATASETS:
        ds_dir = BENCH_DIR / "layouts" / ds
        loaded = {}
        method_ks = {}
        k_ref = None
        for m in BENCH_METHODS:
            d = json.loads((ds_dir / f"{m}_seed0.json").read_text(encoding="utf-8-sig"))
            z = extract_layers(d)
            loaded[m] = d
            method_ks[m] = int(z.max()) + 1 if len(z) else 0
            if isinstance(d.get("z_spacing"), dict) and d["z_spacing"].get("k_ref") is not None:
                k_ref = int(d["z_spacing"]["k_ref"])
        assert k_ref is not None
        refs = cf.compute_height_references(k_ref, method_ks)
        delta_ref = float(refs["delta_ref"])
        h_ref = float(refs["H_ref"])
        h_floor = float(refs["H_floor"])
        for m in ("greedy_firstfit", "proposed_fixedxy", "proposed_free"):
            d = loaded[m]
            z = extract_layers(d)
            k_val = method_ks[m]
            sc = cf.compute_s_factor(k_val, h_floor, delta_ref)
            sf = float(sc["s_factor"])
            def_ = float(sc["delta_eff"])
            ctx = cf.build_layout_context_fast(d, z, delta_ref=delta_ref, layout_key=f"{ds}/{m}/fl")
            cong = cf.compute_congestion_at_delta_eff_fast(d, z, delta_eff=def_, num_layers=k_val)
            wf = cf.solve_normalized_wf_custom(
                cong["congestion"], cong["pillars"], s_factor=sf,
                alpha_min=umin, alpha_max=WF_ALPHA_MAX, beta_pil=bp, beta_reg=br,
            )
            met, _, _ = _eval_fast_020h_only(
                ctx, d, z, wf["layer_heights"], delta_ref=delta_ref, h_ref=h_ref,
                vis35_cache=None, layout_key=f"{ds}/{m}/fl",
            )
            rows.append({
                "dataset": ds, "method": m, "ref_kind": "H_floor", "cfg_id": cid,
                "s_factor": sf, "num_layers": k_val,
                "gap_ratio_max_min": wf["gap_ratio_max_min"], "at_lo_count": wf["at_lo_count"],
                **{k: met[k] for k in (
                    "mvar_35", "mvar_18", "cvr80_35", "x25d",
                    "mvar_band_020h_mean", "mvar_band_020h_weighted",
                    "mvar_band_020h_densest", "mvar_band_020h_min",
                    "sqrt_medA_over_dz_cot35",
                )},
            })
    return rows


def _s_bin(s_val: float) -> str:
    if s_val < 1.0 - 1e-9:
        return "s<1"
    if s_val < 1.3 - 1e-9:
        return "1<=s<1.3"
    return "s>=1.3"


def _build_rq_reg_table(
    uniform_ref_rows: list[dict[str, Any]],
    wf_rows: list[dict[str, Any]],
    floor_rows: list[dict[str, Any]],
    best_wf: tuple[float, float, float],
) -> list[dict[str, Any]]:
    ctrl_id = _wf_cfg_id(*WF_CTRL_OLD)
    best_id = _wf_cfg_id(*best_wf)
    buckets: list[tuple[str, str, str, list[dict[str, Any]]]] = [
        ("H_ref", "uniform", "uniform", uniform_ref_rows),
        ("H_ref", "wf_ctrl", ctrl_id, [r for r in wf_rows if r["ref_kind"] == "H_ref" and not bool(str(r.get("is_repro_row", "")).lower() in ("true", "1")) and r["cfg_id"] == ctrl_id]),
        ("H_ref", "wf_best", best_id, [r for r in wf_rows if r["ref_kind"] == "H_ref" and not bool(str(r.get("is_repro_row", "")).lower() in ("true", "1")) and r["cfg_id"] == best_id]),
        ("H_floor", "uniform", "uniform", [r for r in floor_rows if r["cfg_id"] == "uniform"]),
        ("H_floor", "wf_ctrl", ctrl_id, [r for r in floor_rows if r["cfg_id"] == ctrl_id]),
        ("H_floor", "wf_best", best_id, [r for r in floor_rows if r["cfg_id"] == best_id]),
    ]
    out: list[dict[str, Any]] = []
    for rk, sp_tag, cid, rows in buckets:
        if not rows:
            continue
        greedy_map = {r["dataset"]: r for r in rows if r["method"] == "greedy_firstfit"}
        for m_scope in ("proposed_fixedxy", "proposed_free", "all_proposed"):
            sub_m = rows if m_scope != "all_proposed" else [r for r in rows if r["method"] != "greedy_firstfit"]
            if m_scope != "all_proposed":
                sub_m = [r for r in rows if r["method"] == m_scope]
            for sbin in ("s<1", "1<=s<1.3", "s>=1.3"):
                grp = [r for r in sub_m if _s_bin(float(r["s_factor"])) == sbin]
                if not grp:
                    continue
                sv = [float(r["s_factor"]) for r in grp]
                wm = sum(1 for r in grp if r["dataset"] in greedy_map and float(r["mvar_35"]) > float(greedy_map[r["dataset"]]["mvar_35"]))
                wx = sum(1 for r in grp if r["dataset"] in greedy_map and float(r["x25d"]) < float(greedy_map[r["dataset"]]["x25d"]))
                out.append({
                    "ref_kind": rk, "spacing_tag": sp_tag, "cfg_id": cid,
                    "method_scope": m_scope, "s_bin": sbin, "n_cases": len(grp),
                    "datasets": ",".join(sorted({r["dataset"] for r in grp})),
                    "s_mean": float(np.mean(sv)), "s_min": float(min(sv)), "s_max": float(max(sv)),
                    "mvar_35_mean": float(np.mean([float(r["mvar_35"]) for r in grp])),
                    "mvar_18_mean": float(np.mean([float(r["mvar_18"]) for r in grp])),
                    "cvr80_35_mean": float(np.mean([float(r["cvr80_35"]) for r in grp])),
                    "x25d_mean": float(np.mean([float(r["x25d"]) for r in grp])),
                    "mvar_020h_min_mean": float(np.mean([float(r["mvar_band_020h_min"]) for r in grp])),
                    "mvar_020h_weighted_mean": float(np.mean([float(r["mvar_band_020h_weighted"]) for r in grp])),
                    "mvar_020h_densest_mean": float(np.mean([float(r["mvar_band_020h_densest"]) for r in grp])),
                    "gap_ratio_max": float(max(float(r["gap_ratio_max_min"]) for r in grp)),
                    "at_lo_sum": sum(int(r["at_lo_count"]) for r in grp),
                    "sqrt_medA_over_dz_cot35_mean": float(np.mean([float(r["sqrt_medA_over_dz_cot35"]) for r in grp])),
                    "win_vs_greedy_same_cond_mvar35": f"{wm}/{len(grp)}",
                    "win_vs_greedy_same_cond_x25d": f"{wx}/{len(grp)}",
                })
    return out


def run_rq_wf(out_dir: Path, *, max_workers: int = 2, resume: bool = False) -> dict[str, Any]:
    wf_cfgs = _build_wf_configs()
    full_path = out_dir / "wf_grid_full.csv"
    unif_path = out_dir / "_cache_uniform_ref.csv"
    floor_path = out_dir / "_cache_floor_rows.csv"
    diag_path = out_dir / "diag_opt_only.csv"

    all_wf = _load_csv(full_path) if resume else []
    all_unif = _load_csv(unif_path) if resume else []
    all_floor = _load_csv(floor_path) if resume else []
    all_diag = [r for r in (_load_csv(diag_path) if resume else []) if r.get("source_stage") != "rq_wf"]
    done_ds = {r["dataset"] for r in all_wf if r.get("dataset")}

    # Pilot guard: run smallest + largest? Run 5 small first, then 3 large (parallel with max_workers)
    todo = [ds for ds in BENCH_DATASETS if not (resume and ds in done_ds)]
    ds_timings: dict[str, float] = {}
    if todo:
        print(f"[rq_wf] running {len(todo)} datasets x 4 methods x {len(wf_cfgs)} configs (max_workers={max_workers})", flush=True)
        with ProcessPoolExecutor(max_workers=max_workers) as pool:
            futs = {pool.submit(_rq_wf_dataset_worker, (ds, wf_cfgs)): ds for ds in todo}
            for fut in as_completed(futs):
                res = fut.result()
                ds = res["dataset"]
                ds_timings[ds] = res["elapsed_seconds"]
                all_wf = [r for r in all_wf if r.get("dataset") != ds] + res["wf_rows"]
                all_unif = [r for r in all_unif if r.get("dataset") != ds] + res["uniform_ref_rows"]
                all_floor = [r for r in all_floor if r.get("dataset") != ds] + res["floor_rows"]
                all_diag = [r for r in all_diag if not (r.get("source_stage") == "rq_wf" and r.get("dataset") == ds)] + res["diag_rows"]
                _atomic_write_csv(full_path, WF_FULL_COLUMNS, all_wf)
                _atomic_write_csv(unif_path, list(all_unif[0].keys()) if all_unif else ["dataset"], all_unif)
                _atomic_write_csv(floor_path, list(all_floor[0].keys()) if all_floor else ["dataset"], all_floor)
                _atomic_write_csv(diag_path, DIAG_OPT_COLUMNS, all_diag)
                max_kkt = max(float(r["kkt_u_max_residual"]) for r in res["wf_rows"])
                print(
                    f"[rq_wf] done {ds}: rows={len(res['wf_rows'])} max_kkt_u={max_kkt:.2e} "
                    f"elapsed={res['elapsed_seconds']:.1f}s",
                    flush=True,
                )

    summary_rows, best_wf, sel_reason = _summarize_wf_grid(all_wf)
    _atomic_write_csv(out_dir / "wf_grid_summary.csv", WF_SUMMARY_COLUMNS, summary_rows)

    best_id = _wf_cfg_id(*best_wf)
    if best_wf != WF_CTRL_OLD and not any(r.get("cfg_id") == best_id for r in all_floor):
        all_floor.extend(_compute_h_floor_for_best_wf(best_wf))
        _atomic_write_csv(floor_path, list(all_floor[0].keys()), all_floor)

    rq_reg_rows = _build_rq_reg_table(all_unif, all_wf, all_floor, best_wf)
    _atomic_write_csv(out_dir / "rq_reg_breakdown.csv", RQ_REG_COLUMNS, rq_reg_rows)

    max_kkt_u_all = max(float(r["kkt_u_max_residual"]) for r in all_wf)
    max_kkt_dh_all = max(float(r["kkt_dh_max_residual"]) for r in all_wf)
    repro_rows = [r for r in all_wf if str(r.get("is_repro_row", "")).lower() in ("true", "1")]
    sel_info = {
        "best_wf": {"beta_pil": best_wf[0], "beta_reg": best_wf[1], "u_min": best_wf[2], "cfg_id": best_id},
        "selection_reason": sel_reason,
        "total_wf_rows": len(all_wf),
        "max_kkt_u_all": max_kkt_u_all,
        "max_kkt_dh_all": max_kkt_dh_all,
        "all_kkt_le_1e12": (max_kkt_u_all <= 1e-12 and max_kkt_dh_all <= 1e-12),
        "thms_repro_rows": [
            {
                "ref_kind": r["ref_kind"],
                "cfg_id": r["cfg_id"],
                "kkt_u_max_residual": float(r["kkt_u_max_residual"]),
                "kkt_dh_max_residual": float(r["kkt_dh_max_residual"]),
            }
            for r in repro_rows
        ],
        "timings_seconds": ds_timings,
    }
    _atomic_write_text(out_dir / "wf_best_selection.json", json.dumps(sel_info, ensure_ascii=False, indent=2))
    print(
        f"[rq_wf] complete rows={len(all_wf)} max_kkt_u={max_kkt_u_all:.2e} "
        f"best_wf={best_id} ({sel_reason})",
        flush=True,
    )
    return sel_info


# ===========================================================================
# Stage 3: RQ-ROB (multiseed H_ref + fallback guard rules + representative layouts)
# ===========================================================================

def _rq_rob_dataset_worker(task: tuple[str, tuple[float, float, float], str, str]) -> dict[str, Any]:
    ds, best_wf, regen_dir_str, out_dir_str = task
    os.environ.update(THREAD_LIMITS)
    from experiments.visnotes_fixed_height_gap_03 import core_fast as cf

    regen_dir = Path(regen_dir_str)
    out_dir = Path(out_dir_str)
    t_ds = time.perf_counter()

    # Load seed0 for all 4 methods to get canonical k_ref, H_ref
    method_ks_s0: dict[str, int] = {}
    k_ref: int | None = None
    for m in BENCH_METHODS:
        d, _, _ = _load_layout_any_seed(ds, m, 0, regen_dir)
        z = extract_layers(d)
        method_ks_s0[m] = int(z.max()) + 1 if len(z) else 0
        if isinstance(d.get("z_spacing"), dict) and d["z_spacing"].get("k_ref") is not None:
            k_ref = int(d["z_spacing"]["k_ref"])
    assert k_ref is not None
    refs = cf.compute_height_references(k_ref, method_ks_s0)
    delta_ref = float(refs["delta_ref"])
    h_ref = float(refs["H_ref"])

    regen_manifest_path = regen_dir / "regen_manifest.json"
    regen_map: dict[tuple[str, str, int], dict[str, Any]] = {}
    if regen_manifest_path.is_file():
        rm = json.loads(regen_manifest_path.read_text(encoding="utf-8"))
        for r in rm.get("records", []):
            regen_map[(r["dataset"], r["method"], int(r["seed"]))] = r
    bench_manifest = json.loads((BENCH_DIR / "manifest.json").read_text(encoding="utf-8-sig"))
    bench_dll_sha = str(bench_manifest.get("co_unfold_kernel_sha256", "unknown"))
    head_dll_sha = _sha256_file(Path(DEFAULT_KERNEL_LIBRARY)) if Path(DEFAULT_KERNEL_LIBRARY).is_file() else "missing"

    spacing_specs = [
        ("uniform", "uniform", None),
        ("wf_ctrl", _wf_cfg_id(*WF_CTRL_OLD), WF_CTRL_OLD),
        ("wf_best", _wf_cfg_id(*best_wf), best_wf),
    ]
    rows: list[dict[str, Any]] = []
    diag_rows: list[dict[str, Any]] = []
    input_shas: dict[str, str] = {}

    jobs: list[tuple[str, int]] = [("greedy_firstfit", 0)]
    for m in MULTISEED_PROPOSED_METHODS:
        for s in MULTISEED_SEEDS:
            jobs.append((m, s))

    for m, seed in jobs:
        data, lpath, lkind = _load_layout_any_seed(ds, m, seed, regen_dir)
        input_shas[f"{m}_seed{seed}"] = _sha256_file(lpath)
        if seed == 0:
            row_dll_sha = bench_dll_sha
            row_parity_ok = True
            row_gb_diff = "seed0_from_bench_01"
        else:
            rrec = regen_map.get((ds, m, seed))
            row_dll_sha = head_dll_sha
            if rrec is not None:
                row_parity_ok = bool(rrec.get("parity_ok", False))
                row_gb_diff = (
                    f"dK={int(rrec['k_observed'])-int(rrec['k_expected'])};"
                    f"dx2d={int(rrec['x2d_observed'])-int(rrec['x2d_expected'])};"
                    f"dpen={int(rrec['pen_observed'])-int(rrec['pen_expected'])};"
                    f"dmvar={float(rrec['mvar_abs_diff']):.2e}"
                )
            else:
                row_parity_ok = ""
                row_gb_diff = "missing_regen_manifest_entry"
        z = extract_layers(data)
        k_val = int(z.max()) + 1 if len(z) else 0
        lkey = f"{ds}/{m}/s{seed}"
        ctx = cf.build_layout_context_fast(data, z, delta_ref=delta_ref, layout_key=lkey)
        ref_pz = int(ctx["pen_info"]["inclusive"])
        vis_cache = cf.Vis35Cache(max_band_entries=2, max_scalar_entries=16)

        sc = cf.compute_s_factor(k_val, h_ref, delta_ref)
        s_val = float(sc["s_factor"])
        d_eff = float(sc["delta_eff"])
        cong = cf.compute_congestion_at_delta_eff_fast(data, z, delta_eff=d_eff, num_layers=k_val)

        for sp_tag, cid, wf_tuple in spacing_specs:
            if wf_tuple is None:
                heights = (np.arange(k_val, dtype=np.float64) * s_val).tolist()
                wf = None
                bp = br = umin = ""
                hmode = "cross_layout_fixed_height_uniform"
            else:
                bp, br, umin = wf_tuple
                wf = cf.solve_normalized_wf_custom(
                    cong["congestion"], cong["pillars"], s_factor=s_val,
                    alpha_min=umin, alpha_max=WF_ALPHA_MAX, beta_pil=bp, beta_reg=br,
                )
                heights = wf["layer_heights"]
                hmode = f"normalized_fh_{sp_tag}"

            met, _, dt_m = _eval_fast_020h_only(
                ctx, data, z, heights, delta_ref=delta_ref, h_ref=h_ref,
                vis35_cache=vis_cache, layout_key=lkey,
            )
            inv = fhc.audit_invariant_4_prime(
                height_mode=hmode, layers=z, layer_heights=heights,
                delta_ref=delta_ref,
                expected_total_height_phys=float(sc["expected_total_height_phys"]),
                s_factor=s_val,
                overlap_violation_count=met["overlap_violation_count"],
                penetration_inclusive=met["penetration_inclusive"],
                reference_penetration_inclusive=ref_pz,
                b_int=met["b_int"], b_unit_h=met["b_unit_h"], b_phys=met["b_phys"],
                wf_result=wf,
                alpha_min=(0.45 if wf_tuple is None else wf_tuple[2]),
                alpha_max=WF_ALPHA_MAX,
                kkt_tol=1e-12,
            )
            rows.append({
                "dataset": ds, "method": m, "seed": seed, "source_layout_kind": lkind,
                "dll_sha256": row_dll_sha, "parity_ok": row_parity_ok, "gb_runs_diff": row_gb_diff,
                "ref_kind": "H_ref", "spacing_tag": sp_tag, "cfg_id": cid,
                "beta_pil": bp, "beta_reg": br, "u_min": umin,
                "num_layers": k_val, "used_layers": met["used_layers"],
                "empty_layer_count": met["empty_layer_count"],
                "k_ref": k_ref, "delta_ref": delta_ref,
                "target_height_phys": h_ref,
                "actual_total_height_phys": inv["actual_total_height"],
                "s_factor": s_val, "delta_eff": d_eff,
                "u_min_obs": (1.0 if wf is None else wf["u_min"]),
                "u_max_obs": (1.0 if wf is None else wf["u_max"]),
                "gap_ratio_max_min": (1.0 if wf is None else wf["gap_ratio_max_min"]),
                "at_lo_count": (0 if wf is None else wf["at_lo_count"]),
                "at_hi_count": (0 if wf is None else wf["at_hi_count"]),
                "kkt_u_max_residual": ("" if wf is None else wf["kkt_u_max"]),
                "kkt_dh_max_residual": ("" if wf is None else wf["kkt_dh_max"]),
                "invariant_4p_passed": bool(inv["passed"]),
                "eval_seconds": dt_m,
                **{k: met[k] for k in (
                    "mvar_35", "mvar_aw_35", "cvr80_35", "sop50_35",
                    "mvar_18", "cvr80_18", "sop50_18",
                    "mvar_band_020h_mean", "mvar_band_020h_weighted",
                    "mvar_band_020h_densest", "mvar_band_020h_min",
                    "mvar_band_020h_windows", "mvar_band_020h_truncated_skipped",
                    "x2d", "x25d", "x25d_w5", "x25d_band_020h",
                    "sqrt_medA_over_dz_cot35",
                    "penetration_inclusive", "overlap_violation_count", "height_order_violation_count",
                )},
            })
            diag_rows.append(_diag_opt_row("rq_rob", ds, m, seed, "H_ref", cid, s_val, met))

            # Save representative layouts for visuals-reporter
            if (
                ds in REP_LAYOUT_DATASETS
                and (
                    (seed == 0 and m in REP_LAYOUT_METHODS)
                    or (ds == "dblp_tpami_2020" and m == "proposed_free" and seed == 1)
                )
            ):
                lp_out = out_dir / "layouts" / ds / f"{m}_seed{seed}__{sp_tag}__H_ref.json"
                _save_exported_layout(
                    data, out_path=lp_out, height_mode=hmode, ref_kind="H_ref", cfg_id=cid,
                    delta_ref=delta_ref, k_ref=k_ref, s_factor=s_val, delta_eff=d_eff,
                    layer_heights=heights, inv_audit=inv, wf_result=wf,
                    source_layout_path=_rel_path(lpath),
                )

    return {
        "dataset": ds,
        "rows": rows,
        "diag_rows": diag_rows,
        "input_shas": input_shas,
        "elapsed_seconds": time.perf_counter() - t_ds,
    }


def _save_tvcg_representative_layouts(out_dir: Path, best_wf: tuple[float, float, float]) -> None:
    from experiments.visnotes_fixed_height_gap_03 import core_fast as cf

    ds = "dblp_tvcg"
    ds_dir = BENCH_DIR / "layouts" / ds
    method_ks = {}
    loaded = {}
    k_ref = None
    for m in BENCH_METHODS:
        p = ds_dir / f"{m}_seed0.json"
        d = json.loads(p.read_text(encoding="utf-8-sig"))
        z = extract_layers(d)
        loaded[m] = (d, p, z)
        method_ks[m] = int(z.max()) + 1 if len(z) else 0
        if isinstance(d.get("z_spacing"), dict) and d["z_spacing"].get("k_ref") is not None:
            k_ref = int(d["z_spacing"]["k_ref"])
    assert k_ref is not None
    refs = cf.compute_height_references(k_ref, method_ks)
    delta_ref = float(refs["delta_ref"])
    h_ref = float(refs["H_ref"])
    for m in REP_LAYOUT_METHODS:
        d, p, z = loaded[m]
        k_val = method_ks[m]
        sc = cf.compute_s_factor(k_val, h_ref, delta_ref)
        s_val = float(sc["s_factor"])
        d_eff = float(sc["delta_eff"])
        ctx = cf.build_layout_context_fast(d, z, delta_ref=delta_ref, layout_key=f"{ds}/{m}/s0")
        cong = cf.compute_congestion_at_delta_eff_fast(d, z, delta_eff=d_eff, num_layers=k_val)
        for sp_tag, wf_tuple in [("uniform", None), ("wf_ctrl", WF_CTRL_OLD), ("wf_best", best_wf)]:
            if wf_tuple is None:
                heights = (np.arange(k_val, dtype=np.float64) * s_val).tolist()
                wf = None
                cid = "uniform"
                hmode = "cross_layout_fixed_height_uniform"
            else:
                bp, br, umin = wf_tuple
                wf = cf.solve_normalized_wf_custom(
                    cong["congestion"], cong["pillars"], s_factor=s_val,
                    alpha_min=umin, alpha_max=WF_ALPHA_MAX, beta_pil=bp, beta_reg=br,
                )
                heights = wf["layer_heights"]
                cid = _wf_cfg_id(bp, br, umin)
                hmode = f"normalized_fh_{sp_tag}"
            met, _, _ = _eval_fast_020h_only(
                ctx, d, z, heights, delta_ref=delta_ref, h_ref=h_ref,
                vis35_cache=None, layout_key=f"{ds}/{m}/s0", include_secondary_elev=False,
                include_band_020h=False, include_crossings=False,
            )
            inv = fhc.audit_invariant_4_prime(
                height_mode=hmode, layers=z, layer_heights=heights,
                delta_ref=delta_ref,
                expected_total_height_phys=float(sc["expected_total_height_phys"]),
                s_factor=s_val,
                overlap_violation_count=met["overlap_violation_count"],
                penetration_inclusive=met["penetration_inclusive"],
                reference_penetration_inclusive=int(ctx["pen_info"]["inclusive"]),
                b_int=met["b_int"], b_unit_h=met["b_unit_h"], b_phys=met["b_phys"],
                wf_result=wf,
                alpha_min=(0.45 if wf_tuple is None else wf_tuple[2]),
                alpha_max=WF_ALPHA_MAX, kkt_tol=1e-12,
            )
            lp_out = out_dir / "layouts" / ds / f"{m}_seed0__{sp_tag}__H_ref.json"
            _save_exported_layout(
                d, out_path=lp_out, height_mode=hmode, ref_kind="H_ref", cfg_id=cid,
                delta_ref=delta_ref, k_ref=k_ref, s_factor=s_val, delta_eff=d_eff,
                layer_heights=heights, inv_audit=inv, wf_result=wf,
                source_layout_path=_rel_path(p),
            )


def _eval_fallback_rules(
    eval_set: str,
    spacing_tag: str,
    records_by_ds_m_s: dict[tuple[str, str, int], dict[str, Any]],
    datasets: list[str],
    seeds_for_ds: dict[str, list[int]],
) -> list[dict[str, Any]]:
    rules = [
        ("rule_a_mvar35_only", "free if mvar_35_free > mvar_35_fx else fx",
         lambda fx, fr: float(fr["mvar_35"]) > float(fx["mvar_35"])),
        ("rule_b_mvar35_and_x25d", "free if mvar_35_free > mvar_35_fx and x25d_free <= x25d_fx else fx",
         lambda fx, fr: float(fr["mvar_35"]) > float(fx["mvar_35"]) and float(fr["x25d"]) <= float(fx["x25d"])),
        ("rule_c_mvar35_and_k_le", "free if mvar_35_free > mvar_35_fx and K_free <= K_fx else fx",
         lambda fx, fr: float(fr["mvar_35"]) > float(fx["mvar_35"]) and int(fr["num_layers"]) <= int(fx["num_layers"])),
        ("rule_d_mvar35_tol005_k_lt", "free if mvar_35_free >= mvar_35_fx - 0.005 and K_free < K_fx else fx",
         lambda fx, fr: float(fr["mvar_35"]) >= float(fx["mvar_35"]) - 0.005 and int(fr["num_layers"]) < int(fx["num_layers"])),
    ]
    out: list[dict[str, Any]] = []
    for ds in datasets:
        gr = records_by_ds_m_s[(ds, "greedy_firstfit", 0)]
        for s in seeds_for_ds[ds]:
            fx = records_by_ds_m_s[(ds, "proposed_fixedxy", s)]
            fr = records_by_ds_m_s[(ds, "proposed_free", s)]
            for rid, rdesc, pred in rules:
                pick_free = bool(pred(fx, fr))
                sel = fr if pick_free else fx
                out.append({
                    "eval_set": eval_set, "spacing_tag": spacing_tag,
                    "rule_id": rid, "rule_desc": rdesc, "dataset": ds, "seed": s,
                    "selected_method": "proposed_free" if pick_free else "proposed_fixedxy",
                    "k_fx": int(fx["num_layers"]), "k_free": int(fr["num_layers"]),
                    "k_greedy": int(gr["num_layers"]), "k_sel": int(sel["num_layers"]),
                    "mvar_35_fx": float(fx["mvar_35"]), "mvar_35_free": float(fr["mvar_35"]),
                    "mvar_35_greedy": float(gr["mvar_35"]), "mvar_35_sel": float(sel["mvar_35"]),
                    "x25d_fx": float(fx["x25d"]), "x25d_free": float(fr["x25d"]),
                    "x25d_greedy": float(gr["x25d"]), "x25d_sel": float(sel["x25d"]),
                    "mvar_18_sel": float(sel["mvar_18"]), "cvr80_35_sel": float(sel["cvr80_35"]),
                    "mvar_020h_min_sel": float(sel["mvar_band_020h_min"]),
                    "pen_sel": int(sel["penetration_inclusive"]),
                    "beats_greedy_mvar35": float(sel["mvar_35"]) > float(gr["mvar_35"]),
                    "beats_greedy_x25d": float(sel["x25d"]) < float(gr["x25d"]),
                    "delta_vs_fx_mvar35": float(sel["mvar_35"]) - float(fx["mvar_35"]),
                })
    return out


def run_rq_rob(out_dir: Path, best_wf: tuple[float, float, float], *, max_workers: int = 2) -> dict[str, Any]:
    regen_dir = out_dir / "regen_bench_layouts"
    all_rows: list[dict[str, Any]] = []
    all_diag = [r for r in _load_csv(out_dir / "diag_opt_only.csv") if r.get("source_stage") != "rq_rob"]
    all_shas: dict[str, dict[str, str]] = {}
    timings: dict[str, float] = {}

    print(f"[rq_rob] running 3 multiseed datasets x 16 layouts x 3 spacings (max_workers={max_workers})", flush=True)
    with ProcessPoolExecutor(max_workers=max_workers) as pool:
        futs = {
            pool.submit(_rq_rob_dataset_worker, (ds, best_wf, str(regen_dir), str(out_dir))): ds
            for ds in MULTISEED_DATASETS
        }
        for fut in as_completed(futs):
            res = fut.result()
            ds = res["dataset"]
            all_rows.extend(res["rows"])
            all_diag.extend(res["diag_rows"])
            all_shas[ds] = res["input_shas"]
            timings[ds] = res["elapsed_seconds"]
            print(f"[rq_rob] done {ds}: rows={len(res['rows'])} elapsed={res['elapsed_seconds']:.1f}s", flush=True)

    _save_tvcg_representative_layouts(out_dir, best_wf)
    _atomic_write_csv(out_dir / "multiseed_h_ref.csv", MULTISEED_COLUMNS, all_rows)
    _atomic_write_csv(out_dir / "diag_opt_only.csv", DIAG_OPT_COLUMNS, all_diag)

    # Summary with median + IQR
    idx: dict[tuple[str, str, str, int], dict[str, Any]] = {}
    for r in all_rows:
        idx[(r["dataset"], r["spacing_tag"], r["method"], int(r["seed"]))] = r

    sum_rows: list[dict[str, Any]] = []
    for ds in MULTISEED_DATASETS:
        for sp_tag in ("uniform", "wf_ctrl", "wf_best"):
            gr = idx[(ds, sp_tag, "greedy_firstfit", 0)]
            for m in ("greedy_firstfit",) + MULTISEED_PROPOSED_METHODS:
                seeds = [0] if m == "greedy_firstfit" else list(MULTISEED_SEEDS)
                grp = [idx[(ds, sp_tag, m, s)] for s in seeds]
                ks = [int(r["num_layers"]) for r in grp]
                ss = [float(r["s_factor"]) for r in grp]
                m35s = [float(r["mvar_35"]) for r in grp]
                m18s = [float(r["mvar_18"]) for r in grp]
                cvrs = [float(r["cvr80_35"]) for r in grp]
                sops = [float(r["sop50_35"]) for r in grp]
                x25s = [float(r["x25d"]) for r in grp]
                bmins = [float(r["mvar_band_020h_min"]) for r in grp]
                bwgts = [float(r["mvar_band_020h_weighted"]) for r in grp]
                bdens = [float(r["mvar_band_020h_densest"]) for r in grp]
                pens = [float(r["penetration_inclusive"]) for r in grp]
                fx_deltas = (
                    [float(idx[(ds, sp_tag, "proposed_free", s)]["mvar_35"]) - float(idx[(ds, sp_tag, "proposed_fixedxy", s)]["mvar_35"]) for s in seeds]
                    if m == "proposed_free" else []
                )
                sum_rows.append({
                    "dataset": ds, "method": m, "spacing_tag": sp_tag,
                    "n_seeds": len(seeds), "seeds": ",".join(str(s) for s in seeds),
                    "k_list": ",".join(str(k) for k in ks),
                    "k_median": _median([float(k) for k in ks]), "k_iqr": _iqr([float(k) for k in ks]),
                    "s_median": _median(ss), "s_iqr": _iqr(ss),
                    "mvar_35_median": _median(m35s), "mvar_35_iqr": _iqr(m35s),
                    "mvar_35_min": min(m35s), "mvar_35_max": max(m35s),
                    "mvar_18_median": _median(m18s), "mvar_18_iqr": _iqr(m18s),
                    "cvr80_35_median": _median(cvrs), "cvr80_35_iqr": _iqr(cvrs),
                    "sop50_35_median": _median(sops), "sop50_35_iqr": _iqr(sops),
                    "x25d_median": _median(x25s), "x25d_iqr": _iqr(x25s),
                    "mvar_020h_min_median": _median(bmins), "mvar_020h_min_iqr": _iqr(bmins),
                    "mvar_020h_weighted_median": _median(bwgts), "mvar_020h_densest_median": _median(bdens),
                    "penetration_median": _median(pens), "penetration_iqr": _iqr(pens),
                    "gap_ratio_max": max(float(r["gap_ratio_max_min"]) for r in grp),
                    "at_lo_sum": sum(int(r["at_lo_count"]) for r in grp),
                    "vs_greedy_mvar35_median_delta": _median(m35s) - float(gr["mvar_35"]),
                    "vs_greedy_win_count": sum(1 for v in m35s if v > float(gr["mvar_35"])),
                    "free_vs_fixedxy_mvar35_median_delta": (_median(fx_deltas) if fx_deltas else ""),
                    "free_beats_fixedxy_count": (sum(1 for v in fx_deltas if v > 0.0) if fx_deltas else ""),
                })
    _atomic_write_csv(out_dir / "multiseed_h_ref_summary.csv", MULTISEED_SUMMARY_COLUMNS, sum_rows)

    # Specifically inspect dblp_tpami_2020 K=38 seeds under H_ref
    tpami_k38 = {}
    for sp_tag in ("uniform", "wf_ctrl", "wf_best"):
        gr = idx[("dblp_tpami_2020", sp_tag, "greedy_firstfit", 0)]
        k38_seeds = [
            s for s in MULTISEED_SEEDS
            if int(idx[("dblp_tpami_2020", sp_tag, "proposed_free", s)]["num_layers"]) == 38
        ]
        entries = []
        for s in k38_seeds:
            fr = idx[("dblp_tpami_2020", sp_tag, "proposed_free", s)]
            fx = idx[("dblp_tpami_2020", sp_tag, "proposed_fixedxy", s)]
            entries.append({
                "seed": s,
                "k_free": int(fr["num_layers"]), "s_free": float(fr["s_factor"]),
                "mvar_35_free": float(fr["mvar_35"]),
                "mvar_35_fx": float(fx["mvar_35"]),
                "mvar_35_greedy": float(gr["mvar_35"]),
                "free_beats_fx_mvar35": float(fr["mvar_35"]) > float(fx["mvar_35"]),
                "free_beats_greedy_mvar35": float(fr["mvar_35"]) > float(gr["mvar_35"]),
                "x25d_free": float(fr["x25d"]), "x25d_fx": float(fx["x25d"]), "x25d_greedy": float(gr["x25d"]),
                "mvar_020h_min_free": float(fr["mvar_band_020h_min"]),
            })
        tpami_k38[sp_tag] = entries

    # Fallback guard evaluation: (1) seed0 all-8 datasets, (2) seed0..4 3 multiseed datasets
    fb_rows: list[dict[str, Any]] = []
    # Load all-8 seed0 from wf_grid_full.csv + _cache_uniform_ref.csv
    wf_full = _load_csv(out_dir / "wf_grid_full.csv")
    unif_ref = _load_csv(out_dir / "_cache_uniform_ref.csv")
    ctrl_id = _wf_cfg_id(*WF_CTRL_OLD)
    best_id = _wf_cfg_id(*best_wf)
    all8_maps: dict[str, dict[tuple[str, str, int], dict[str, Any]]] = {
        "uniform": {(r["dataset"], r["method"], 0): r for r in unif_ref},
        "wf_ctrl": {(r["dataset"], r["method"], 0): r for r in wf_full if r["ref_kind"] == "H_ref" and str(r.get("is_repro_row", "")).lower() not in ("true", "1") and r["cfg_id"] == ctrl_id},
        "wf_best": {(r["dataset"], r["method"], 0): r for r in wf_full if r["ref_kind"] == "H_ref" and str(r.get("is_repro_row", "")).lower() not in ("true", "1") and r["cfg_id"] == best_id},
    }
    for sp_tag in ("uniform", "wf_ctrl", "wf_best"):
        fb_rows.extend(_eval_fallback_rules(
            "all8_seed0", sp_tag, all8_maps[sp_tag],
            list(BENCH_DATASETS), {d: [0] for d in BENCH_DATASETS},
        ))
        ms_map = {(r["dataset"], r["method"], int(r["seed"])): r for r in all_rows if r["spacing_tag"] == sp_tag}
        fb_rows.extend(_eval_fallback_rules(
            "multiseed_3ds_seed0to4", sp_tag, ms_map,
            list(MULTISEED_DATASETS), {d: list(MULTISEED_SEEDS) for d in MULTISEED_DATASETS},
        ))
    _atomic_write_csv(out_dir / "fallback_guard_eval.csv", FALLBACK_COLUMNS, fb_rows)

    # Compact fallback summary
    fb_summary = []
    for eset in ("all8_seed0", "multiseed_3ds_seed0to4"):
        for sp_tag in ("uniform", "wf_ctrl", "wf_best"):
            for rid in ("rule_a_mvar35_only", "rule_b_mvar35_and_x25d", "rule_c_mvar35_and_k_le", "rule_d_mvar35_tol005_k_lt"):
                grp = [r for r in fb_rows if r["eval_set"] == eset and r["spacing_tag"] == sp_tag and r["rule_id"] == rid]
                fb_summary.append({
                    "eval_set": eset, "spacing_tag": sp_tag, "rule_id": rid,
                    "n": len(grp),
                    "picked_free": sum(1 for r in grp if r["selected_method"] == "proposed_free"),
                    "win_greedy_mvar35": sum(1 for r in grp if r["beats_greedy_mvar35"]),
                    "win_greedy_x25d": sum(1 for r in grp if r["beats_greedy_x25d"]),
                    "mean_delta_vs_fx_mvar35": float(np.mean([float(r["delta_vs_fx_mvar35"]) for r in grp])),
                })

    rob_summary = {
        "best_wf": {"beta_pil": best_wf[0], "beta_reg": best_wf[1], "u_min": best_wf[2], "cfg_id": best_id},
        "tpami_2020_k38_check": tpami_k38,
        "fallback_summary": fb_summary,
        "input_shas": all_shas,
        "timings_seconds": timings,
    }
    _atomic_write_text(out_dir / "rq_rob_summary.json", json.dumps(rob_summary, ensure_ascii=False, indent=2))
    print(f"[rq_rob] complete rows={len(all_rows)} fallback_rows={len(fb_rows)}", flush=True)
    return rob_summary


# ===========================================================================
# Stage 4: Extended continuous s sweep up to s=3.0 on large 3 datasets
# ===========================================================================

def _sweep_dataset_worker(task: tuple[str, tuple[float, float, float]]) -> dict[str, Any]:
    ds, best_wf = task
    os.environ.update(THREAD_LIMITS)
    from experiments.visnotes_fixed_height_gap_03 import core_fast as cf

    t_ds = time.perf_counter()
    ds_dir = BENCH_DIR / "layouts" / ds
    loaded = {}
    method_ks = {}
    k_ref = None
    for m in BENCH_METHODS:
        d = json.loads((ds_dir / f"{m}_seed0.json").read_text(encoding="utf-8-sig"))
        z = extract_layers(d)
        loaded[m] = (d, z)
        method_ks[m] = int(z.max()) + 1 if len(z) else 0
        if isinstance(d.get("z_spacing"), dict) and d["z_spacing"].get("k_ref") is not None:
            k_ref = int(d["z_spacing"]["k_ref"])
    assert k_ref is not None
    refs = cf.compute_height_references(k_ref, method_ks)
    delta_ref = float(refs["delta_ref"])
    h_ref = float(refs["H_ref"])

    rows: list[dict[str, Any]] = []
    diag_rows: list[dict[str, Any]] = []
    ctrl_id = _wf_cfg_id(*WF_CTRL_OLD)
    best_id = _wf_cfg_id(*best_wf)

    for m in BENCH_METHODS:
        d, z = loaded[m]
        k_val = method_ks[m]
        lkey = f"{ds}/{m}/sw"
        ctx = cf.build_layout_context_fast(d, z, delta_ref=delta_ref, layout_key=lkey)
        vis_cache = cf.Vis35Cache(max_band_entries=2, max_scalar_entries=64)
        cong_1x = cf.compute_congestion_at_delta_eff_fast(d, z, delta_eff=delta_ref, num_layers=k_val)

        wf_ctrl_1x = cf.solve_normalized_wf_custom(
            cong_1x["congestion"], cong_1x["pillars"], s_factor=1.0,
            alpha_min=WF_CTRL_OLD[2], alpha_max=WF_ALPHA_MAX,
            beta_pil=WF_CTRL_OLD[0], beta_reg=WF_CTRL_OLD[1],
        )
        wf_best_1x = cf.solve_normalized_wf_custom(
            cong_1x["congestion"], cong_1x["pillars"], s_factor=1.0,
            alpha_min=best_wf[2], alpha_max=WF_ALPHA_MAX,
            beta_pil=best_wf[0], beta_reg=best_wf[1],
        )
        bases = [
            ("uniform", "uniform", np.arange(k_val, dtype=np.float64), None),
            ("normalized_wf_1x_ctrl", ctrl_id, np.asarray(wf_ctrl_1x["layer_heights_unit_u"], dtype=np.float64), wf_ctrl_1x),
            ("normalized_wf_1x_best", best_id, np.asarray(wf_best_1x["layer_heights_unit_u"], dtype=np.float64), wf_best_1x),
        ]

        for s_val in SWEEP_EXTENDED_GRID:
            for sp_kind, cid, h_base, wf_ref in bases:
                h_s = (h_base * float(s_val)).tolist()
                met, _, _ = _eval_fast_020h_only(
                    ctx, d, z, h_s, delta_ref=delta_ref, h_ref=h_ref,
                    vis35_cache=vis_cache, layout_key=lkey,
                    include_band_020h=False,
                )
                rows.append({
                    "dataset": ds, "method": m, "seed": 0,
                    "spacing_kind": sp_kind, "cfg_id": cid,
                    "s_factor": float(s_val), "delta_ref": delta_ref,
                    "delta_eff_mean": float(met["delta_eff_mean"]),
                    "total_height_phys": float(met["total_height_phys"]),
                    "num_layers": k_val,
                    "gap_ratio_max_min": (1.0 if wf_ref is None else float(wf_ref["gap_ratio_max_min"])),
                    "at_lo_count": (0 if wf_ref is None else int(wf_ref["at_lo_count"])),
                    "at_hi_count": (0 if wf_ref is None else int(wf_ref["at_hi_count"])),
                    "kkt_u_max_residual": ("" if wf_ref is None else float(wf_ref["kkt_u_max"])),
                    **{k: met[k] for k in (
                        "mvar_35", "mvar_aw_35", "cvr80_35", "sop50_35", "sop50_ratio_35",
                        "mvar_18", "cvr80_18", "sop50_18",
                        "mvar_band_020h_mean", "mvar_band_020h_weighted",
                        "mvar_band_020h_densest", "mvar_band_020h_min",
                        "mvar_band_020h_windows", "mvar_band_020h_truncated_skipped",
                        "x25d", "x25d_w5", "x25d_band_020h",
                        "sqrt_medA_over_dz_cot35", "penetration_inclusive",
                    )},
                })
                diag_rows.append(_diag_opt_row("sweep_extended", ds, m, 0, f"s={s_val:g}", cid, float(s_val), met))

    return {"dataset": ds, "rows": rows, "diag_rows": diag_rows, "elapsed_seconds": time.perf_counter() - t_ds}


def _analyze_sweep(rows: list[dict[str, Any]]) -> dict[str, Any]:
    grp: dict[tuple[str, str, str], list[dict[str, Any]]] = defaultdict(list)
    for r in rows:
        grp[(r["dataset"], r["method"], r["spacing_kind"])].append(r)

    drops = {"mvar_35": 0, "mvar_18": 0, "cvr80_35": 0}
    drop_details: list[dict[str, Any]] = []
    knees: dict[str, Any] = {}

    for key, vals in sorted(grp.items()):
        vals.sort(key=lambda r: float(r["s_factor"]))
        for i in range(len(vals) - 1):
            s0, s1 = float(vals[i]["s_factor"]), float(vals[i + 1]["s_factor"])
            for col in ("mvar_35", "mvar_18", "cvr80_35"):
                dv = float(vals[i + 1][col]) - float(vals[i][col])
                if dv < -1e-12:
                    drops[col] += 1
                    drop_details.append({
                        "dataset": key[0], "method": key[1], "spacing_kind": key[2],
                        "metric": col, "s_from": s0, "s_to": s1, "delta": dv,
                    })

        # Compute knee s* on s >= 1.0 (slope drops below 50% and 25% of [1.0, 1.25] slope; plus chord elbow)
        ge1 = [r for r in vals if float(r["s_factor"]) >= 1.0 - 1e-9]
        if len(ge1) >= 3:
            ss = np.array([float(r["s_factor"]) for r in ge1])
            ms = np.array([float(r["mvar_35"]) for r in ge1])
            slopes = np.diff(ms) / np.diff(ss)
            init_slope = float(slopes[0]) if slopes[0] > 0 else 0.0
            s_half = None
            s_quarter = None
            if init_slope > 0:
                for i, sl in enumerate(slopes):
                    if s_half is None and sl < 0.50 * init_slope:
                        s_half = float(ss[i])
                    if s_quarter is None and sl < 0.25 * init_slope:
                        s_quarter = float(ss[i])
            # Max perpendicular distance to line connecting (ss[0], ms[0]) and (ss[-1], ms[-1])
            p0 = np.array([ss[0], ms[0]])
            p1 = np.array([ss[-1], ms[-1]])
            v = p1 - p0
            vn = float(np.linalg.norm(v))
            dists = [
                abs(v[0] * (ms[i] - p0[1]) - v[1] * (ss[i] - p0[0])) / vn if vn > 0 else 0.0
                for i in range(len(ss))
            ]
            elbow_idx = int(np.argmax(dists))
            knees[f"{key[0]}|{key[1]}|{key[2]}"] = {
                "initial_slope_1_to_125": init_slope,
                "final_slope_25_to_30": float(slopes[-1]),
                "final_over_initial_ratio": (float(slopes[-1] / init_slope) if init_slope > 0 else None),
                "knee_s_slope_lt_50pct": s_half,
                "knee_s_slope_lt_25pct": s_quarter,
                "knee_s_chord_elbow": float(ss[elbow_idx]),
                "mvar35_at_1x": float(ms[0]),
                "mvar35_at_3x": float(ms[-1]),
            }

    return {
        "non_monotonicity_counts": drops,
        "non_monotonicity_details": drop_details,
        "knees": knees,
    }


def run_sweep(out_dir: Path, best_wf: tuple[float, float, float], *, max_workers: int = 2) -> dict[str, Any]:
    all_rows: list[dict[str, Any]] = []
    all_diag = [r for r in _load_csv(out_dir / "diag_opt_only.csv") if r.get("source_stage") != "sweep_extended"]
    timings: dict[str, float] = {}
    print(f"[sweep] running 3 large datasets x 4 methods x {len(SWEEP_EXTENDED_GRID)} s pts x 3 spacings (max_workers={max_workers})", flush=True)
    with ProcessPoolExecutor(max_workers=max_workers) as pool:
        futs = {pool.submit(_sweep_dataset_worker, (ds, best_wf)): ds for ds in SWEEP_LARGE_DATASETS}
        for fut in as_completed(futs):
            res = fut.result()
            all_rows.extend(res["rows"])
            all_diag.extend(res["diag_rows"])
            timings[res["dataset"]] = res["elapsed_seconds"]
            print(f"[sweep] done {res['dataset']}: rows={len(res['rows'])} elapsed={res['elapsed_seconds']:.1f}s", flush=True)

    _atomic_write_csv(out_dir / "sweep_extended.csv", SWEEP_COLUMNS, all_rows)
    _atomic_write_csv(out_dir / "diag_opt_only.csv", DIAG_OPT_COLUMNS, all_diag)
    analysis = _analyze_sweep(all_rows)
    analysis["timings_seconds"] = timings
    analysis["total_rows"] = len(all_rows)
    _atomic_write_text(out_dir / "sweep_summary.json", json.dumps(analysis, ensure_ascii=False, indent=2))
    print(f"[sweep] complete rows={len(all_rows)} drops={analysis['non_monotonicity_counts']}", flush=True)
    return analysis


def _write_manifest(out_dir: Path, started_utc: str, t0: float, stage_results: dict[str, Any], args: argparse.Namespace) -> None:
    git = _git_info()
    bench_prov = _verify_bench_manifest(BENCH_DIR)
    mp = out_dir / "manifest.json"
    merged_stages: dict[str, Any] = {}
    if mp.is_file():
        try:
            old = json.loads(mp.read_text(encoding="utf-8"))
            if isinstance(old.get("stages"), dict):
                merged_stages.update(old["stages"])
        except Exception:
            pass
    merged_stages.update(stage_results)
    # Include saved stage JSON summaries if available
    for key, fn in (("speed_parity", "speed_parity.json"), ("rq_wf", "wf_best_selection.json"), ("rq_rob", "rq_rob_summary.json"), ("sweep", "sweep_summary.json")):
        fp = out_dir / fn
        if key not in merged_stages and fp.is_file():
            merged_stages[key] = json.loads(fp.read_text(encoding="utf-8"))
    manifest = {
        "experiment_id": EXPERIMENT_ID,
        "component": "wf_rob",
        "started_utc": started_utc,
        "finished_utc": datetime.now(timezone.utc).isoformat(),
        "total_elapsed_seconds": time.perf_counter() - t0,
        "source_benchmark": bench_prov,
        "head_co_unfold_kernel_sha256": _sha256_file(Path(DEFAULT_KERNEL_LIBRARY)) if Path(DEFAULT_KERNEL_LIBRARY).is_file() else "missing",
        **git,
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "shapely": shapely.__version__,
            "geos": shapely.geos_version_string,
            "thread_limits": THREAD_LIMITS,
        },
        "command": sys.argv,
        "args": {k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()},
        "policy": {
            "primary_tables_exclude": ["b_int", "b_unit_h", "b_phys", "pillar_ink_length_35", "ink_ratio_35", "projected_mean_pillar_len"],
            "diag_opt_only_path": "diag_opt_only.csv",
            "rev6_final_01_mixed": False,
            "sweep_band_020h_skipped_for_budget": True,
            "sweep_grid_kept_complete": list(SWEEP_EXTENDED_GRID),
        },
        "stages": merged_stages,
    }
    _atomic_write_text(mp, json.dumps(manifest, ensure_ascii=False, indent=2))


def main(argv: list[str] | None = None) -> int:
    started_utc = datetime.now(timezone.utc).isoformat()
    t0 = time.perf_counter()
    parser = argparse.ArgumentParser(description="wf-rob-runner for visnotes_fixed_height_gap_03.")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--regen-missing-seeds", action="store_true")
    parser.add_argument("--regen-datasets", nargs="+", default=None)
    parser.add_argument("--regen-methods", nargs="+", default=None)
    parser.add_argument("--regen-seeds", nargs="+", type=int, default=None)
    parser.add_argument(
        "--stage",
        choices=("all", "speed_parity", "rq_wf", "rq_rob", "sweep"),
        default="all",
    )
    parser.add_argument("--max-workers", type=int, default=2)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args(argv)

    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    if args.regen_missing_seeds:
        res = regen_missing_seeds(
            out_dir,
            max_workers=args.max_workers,
            datasets=args.regen_datasets,
            seeds=args.regen_seeds,
            methods=args.regen_methods,
        )
        return 0 if res["all_parity_ok"] else 1

    stage_results: dict[str, Any] = {}
    best_wf_path = out_dir / "wf_best_selection.json"

    if args.stage in ("all", "speed_parity"):
        stage_results["speed_parity"] = run_speed_parity(out_dir)

    if args.stage in ("all", "rq_wf"):
        stage_results["rq_wf"] = run_rq_wf(out_dir, max_workers=args.max_workers, resume=args.resume)

    if args.stage in ("rq_rob", "sweep", "all"):
        if best_wf_path.is_file():
            sel = json.loads(best_wf_path.read_text(encoding="utf-8"))["best_wf"]
            best_wf = (float(sel["beta_pil"]), float(sel["beta_reg"]), float(sel["u_min"]))
        else:
            raise FileNotFoundError(f"Run --stage rq_wf first to create {best_wf_path}")

    if args.stage in ("all", "rq_rob"):
        stage_results["rq_rob"] = run_rq_rob(out_dir, best_wf, max_workers=args.max_workers)

    if args.stage in ("all", "sweep"):
        stage_results["sweep"] = run_sweep(out_dir, best_wf, max_workers=args.max_workers)

    _write_manifest(out_dir, started_utc, t0, stage_results, args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
