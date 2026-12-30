#!/usr/bin/env python3
"""Phase B runner for RQ-OPT and RQ-SA in visnotes_fixed_height_gap_03 (plan: esa #9699).

Executes three reproducible experimental suites with strict single-threaded BLAS per worker:
  1. control_1x : Paired `deff_sb` vs `control_1x` (budget=8000) + exact 3-decomposition
                  table ((b)->(c) Z stretch, (c)->(d) WF, closed-loop B1 vs control_1x)
                  across marseille_fixed (free, anchored_025) and dblp_tpami_2020
                  (free seed0 K=30, and free seed1 median K=38).
  2. opt        : RQ-OPT term-recalibration ablation (maintaining fixed-height s*B_int)
                  across 5 configs (current, gamma_s, vis_boost, gamma_s_vis_boost,
                  dual_elev) with exact 5-term Delta J_s decomposition (error <= 1e-9).
  3. sa         : RQ-SA adaptive T0 + operator rebalance ablation + trajectory
                  diagnostics (sampled every 250 iters) across dblp_tvcg_2013_2020
                  (H_greedy), marseille_fixed (H_ref), and dblp_tpami_2020 (H_ref).

Does NOT modify any file in visnotes_fixed_height_gap_01/, visnotes_visibility.py,
solve_layers_compact.py, core_fast.py, or original data/display JSONs.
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
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
from datetime import datetime, timezone
from hashlib import sha256
import json
import math
from pathlib import Path
import platform
import random
import subprocess
import sys
import time
from typing import Any, Sequence

import numpy as np
import scipy
import shapely
from shapely import STRtree
from shapely.affinity import affine_transform

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_fixed_height_gap_01.fixed_height_core import (
    BENCH_DIR,
    DEFAULT_ALPHA_MAX,
    DEFAULT_ALPHA_MIN,
    audit_invariant_4_prime,
    compute_s_factor,
)
from experiments.visnotes_fixed_height_gap_01.run_exp_b1 import (
    ScaledPillarObjective,
    _atomic_write_csv,
    _atomic_write_text,
    _check_full_k_candidate,
    _load_dataset_refs,
    _rel_path,
    _sha256_file,
    _verify_bench_manifest,
    run_b1_case,
)
from experiments.visnotes_readability_metrics import (
    DEFAULT_W_VIS,
    compute_window_crossing_table,
    inject_crossing_table_into_objective,
)
from experiments.visnotes_visibility import extract_layers
from native.compact_search import (
    DEFAULT_LIBRARY as DEFAULT_SEARCH_LIBRARY,
    DoublePointer,
    IntPointer,
)
from solve_layers_compact import (
    Config,
    DEFAULT_CANOPY_KAPPA_MIN,
    DEFAULT_MOVE_WEIGHTS,
    GUIDED_MOVES,
    IMPROVEMENT_TOLERANCE,
    MOVES,
    PROJ_AREA_EPS,
    PROJ_AZIMUTHS_2AXIS,
    _extract_normalized_faces,
    _in_pen_py,
    _load_compute_oblique_area_table,
    _pack_simple_polygons,
    _pick_active_guided_op_py,
    _propose_guided_py,
    _sample_prefix_py,
    _shapely_shift_inter_area,
    extract_overlaps_strtree,
    insertion_permutation,
    pick_weighted_move,
    propose,
)
from solve_layers_tree import prepare_problem

EXPERIMENT_ID = "visnotes_fixed_height_gap_03"
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / EXPERIMENT_ID / "opt_sa"
TPAMI_SEED3_RUN_META = (
    BENCH_DIR / "runs" / "dblp_tpami_2020" / "proposed_free_seed3.json"
)
TPAMI_SEED3_REGEN_DEFAULT = (
    ROOT
    / "results"
    / "experiments"
    / "visnotes_fixed_height_gap_03"
    / "wf_rob"
    / "regen_bench_layouts"
    / "dblp_tpami_2020"
    / "proposed_free_seed3.json"
)
TPAMI_RAW_DATA = ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami_2020.json"

DEFAULT_ALPHA = 0.25
DEFAULT_GAMMA = 0.25
DEFAULT_LAMBDA_C = 1.0
DEFAULT_LAMBDA_X = 0.05
DEFAULT_MU = 0.5
DEFAULT_ETA = 0.0
DEFAULT_P_DEF = 0.50
DEFAULT_REG = 1e-5
DEFAULT_BUDGET = 8000

# Move-weight rebalance: reduces dead swap/shift from 10% total (5%+5%) to 2.2% total
# (5% of unguided) while boosting guided ops (0.50 -> 0.56), move (20.0% -> 20.7%),
# and kempe (20.0% -> 21.1%).
REBAL_MOVE_WEIGHTS: tuple[float, ...] = (47.0, 48.0, 2.0, 3.0)  # (move, kempe, swap, shift)
REBAL_P_DEF = 0.56

# Canonical case specs: (case_id, dataset, method, ref_kind, layout_seed, sa_seed)
# Per #591/#613, dblp_tpami_2020/proposed_free_seed3 achieves exact median K=38 with
# bit-exact parity (mvar_diff=0.00e+00, x2d=34713, pen=721) vs gb/runs db66102b.
CONTROL_1X_CASES: tuple[tuple[str, str, str, str, int, int], ...] = (
    ("marseille_free_s0", "marseille_fixed", "proposed_free", "H_ref", 0, 0),
    ("marseille_anc025_s0", "marseille_fixed", "proposed_anchored_025", "H_ref", 0, 0),
    ("tpami2020_free_s0", "dblp_tpami_2020", "proposed_free", "H_ref", 0, 0),
    ("tpami2020_free_s3", "dblp_tpami_2020", "proposed_free", "H_ref", 3, 3),
)

OPT_CASES = CONTROL_1X_CASES

SA_CASES: tuple[tuple[str, str, str, str, int, int], ...] = (
    ("marseille_free_s0", "marseille_fixed", "proposed_free", "H_ref", 0, 0),
    ("tpami2020_free_s0", "dblp_tpami_2020", "proposed_free", "H_ref", 0, 0),
    ("tvcg2013_free_s0", "dblp_tvcg_2013_2020", "proposed_free", "H_greedy", 0, 0),
)

# Opt recalibration configs
OPT_CONFIGS: tuple[dict[str, Any], ...] = (
    {"name": "current", "gamma_scale_s": False, "lambda_c": 1.0, "eta": 0.0, "dual_elev": False},
    {"name": "gamma_s", "gamma_scale_s": True, "lambda_c": 1.0, "eta": 0.0, "dual_elev": False},
    {"name": "vis_boost", "gamma_scale_s": False, "lambda_c": 4.0, "eta": 1.0, "dual_elev": False},
    {"name": "gamma_s_vis_boost", "gamma_scale_s": True, "lambda_c": 4.0, "eta": 1.0, "dual_elev": False},
    {"name": "dual_elev", "gamma_scale_s": True, "lambda_c": 4.0, "eta": 1.0, "dual_elev": True},
)

# SA ablation configs
SA_CONFIGS: tuple[dict[str, Any], ...] = (
    {
        "name": "a_baseline",
        "temp_mode": "heuristic",
        "target_acc": 0.20,
        "move_weights": None,  # default (40, 40, 10, 10)
        "p_def": DEFAULT_P_DEF,
        "budget": 8000,
    },
    {
        "name": "b_rebal",
        "temp_mode": "heuristic",
        "target_acc": 0.20,
        "move_weights": REBAL_MOVE_WEIGHTS,
        "p_def": REBAL_P_DEF,
        "budget": 8000,
    },
    {
        "name": "c_adapt_t0_45_rebal",
        "temp_mode": "adaptive_rw",
        "target_acc": 0.45,
        "move_weights": REBAL_MOVE_WEIGHTS,
        "p_def": REBAL_P_DEF,
        "budget": 8000,
    },
    {
        "name": "d_adapt_t0_45_rebal_16k",
        "temp_mode": "adaptive_rw",
        "target_acc": 0.45,
        "move_weights": REBAL_MOVE_WEIGHTS,
        "p_def": REBAL_P_DEF,
        "budget": 16000,
    },
    {
        "name": "e_adapt_t0_warm_rebal",
        "temp_mode": "adaptive_rw",
        "target_acc": 0.05,
        "move_weights": REBAL_MOVE_WEIGHTS,
        "p_def": REBAL_P_DEF,
        "budget": 8000,
    },
)


# ---------------------------------------------------------------------------
# Core-fast adapter (wired cleanly to core_fast.py once finalized)
# ---------------------------------------------------------------------------

def _load_core_fast():
    """Import experiments.visnotes_fixed_height_gap_03.core_fast dynamically."""
    from experiments.visnotes_fixed_height_gap_03 import core_fast as cf

    return cf


def _compute_crossing_table_fast(
    data: dict[str, Any],
    cap: int,
    delta_vis: float,
    *,
    w_vis: int = DEFAULT_W_VIS,
    elevation: float = 35.0,
) -> dict[str, Any]:
    """Use core_fast cumsum-vectorized crossing table if exported; fallback otherwise."""
    cf = _load_core_fast()
    fn = getattr(cf, "compute_window_crossing_table_fast", None)
    if fn is not None:
        return fn(
            data, cap, delta_vis, w_vis=w_vis, elevation=elevation, normalize_canvas="never",
        )
    return compute_window_crossing_table(
        data, cap, delta_vis, w_vis=w_vis, elevation=elevation, normalize_canvas="never",
    )


def _evaluate_metrics_fast(
    data: dict[str, Any],
    layers: np.ndarray,
    layer_heights: Sequence[float] | np.ndarray,
    *,
    delta_ref: float,
    h_ref: float,
    ctx: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Evaluate comprehensive layout metrics using core_fast full-width 0.2H band metrics."""
    cf = _load_core_fast()
    fn = getattr(cf, "evaluate_gap_layout_metrics_fast", None)
    if fn is None:
        raise RuntimeError("core_fast.evaluate_gap_layout_metrics_fast is not available.")
    return fn(
        data,
        layers,
        layer_heights,
        delta_ref=delta_ref,
        h_ref=h_ref,
        ctx=ctx,
        full_width_band=True,
    )


def _metric_get(m: dict[str, Any], *keys: str, default: Any = None) -> Any:
    for k in keys:
        if k in m and m[k] is not None:
            return m[k]
    return default


def _extract_vis_fields(m: dict[str, Any], prefix: str = "") -> dict[str, Any]:
    """Extract primary paper visibility metrics (excluding B_phys/ink_ratio as primary)."""
    p = f"{prefix}_" if prefix else ""
    return {
        f"{p}mvar_35": m.get("mvar_35"),
        f"{p}mvar_worst_35": m.get("mvar_worst_35"),
        f"{p}mvar_aw_35": m.get("mvar_aw_35"),
        f"{p}mvar_18": m.get("mvar_18"),
        f"{p}cvr80_35": m.get("cvr80_35"),
        f"{p}sop50_35": m.get("sop50_35"),
        f"{p}sop50_ratio_35": m.get("sop50_ratio_35"),
        f"{p}mvar_band_020h_min": _metric_get(m, "mvar_band_020h_min"),
        f"{p}mvar_band_020h_weighted": _metric_get(m, "mvar_band_020h_weighted"),
        f"{p}mvar_band_020h_densest": _metric_get(m, "mvar_band_020h_densest"),
        f"{p}mvar_band_020h_mean": _metric_get(m, "mvar_band_020h_mean", "mvar_band_020h"),
        f"{p}mvar_band_020h_windows": _metric_get(m, "mvar_band_020h_windows"),
        f"{p}mvar_band_020h_truncated_skipped": _metric_get(m, "mvar_band_020h_truncated_skipped"),
        f"{p}mvar_band_5dv_weighted": _metric_get(m, "mvar_band_5dv_weighted"),
        f"{p}x25d": m.get("x25d"),
        f"{p}x25d_band_020h": m.get("x25d_band_020h"),
        f"{p}pz": m.get("penetration_inclusive"),
        f"{p}gap_ratio": m.get("gap_ratio_max_min"),
        f"{p}overlap_violations": m.get("overlap_violation_count"),
        f"{p}height_order_violations": m.get("height_order_violation_count"),
    }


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
    except Exception as exc:  # pragma: no cover
        return {"git_commit": "unknown", "git_branch": "unknown", "git_dirty": None, "git_dirty_files": [str(exc)]}


# ---------------------------------------------------------------------------
# Generalized Canopy Table at Arbitrary Elevation & Dual-Elevation Objective
# ---------------------------------------------------------------------------

def _project_faces_at_elevation(faces, azimuth: float, elevation: float):
    yaw, pitch = math.radians(azimuth), math.radians(elevation)
    a, b = -math.sin(yaw), math.cos(yaw)
    d, e = -math.cos(yaw) * math.sin(pitch), -math.sin(yaw) * math.sin(pitch)
    base_polys = [affine_transform(poly, [a, b, d, e, 0.0, 0.0]) for _, poly in faces]
    bounds = np.array([p.bounds for p in base_polys], dtype=np.float64)
    return base_polys, bounds


def build_canopy_tables_at_elevation(
    problem,
    cap: int,
    *,
    elevation: float,
    mu: float = 0.5,
    kappa_min: float = DEFAULT_CANOPY_KAPPA_MIN,
    z_step_ratio: float = 0.01,
    native_library: Path | None = None,
):
    """Exact replica of solve_layers_compact.build_canopy_tables at arbitrary elevation."""
    faces = _extract_normalized_faces(problem.data)
    pitch = math.radians(float(elevation))
    sin_pitch = math.sin(pitch)
    z_step_norm = math.cos(pitch) * float(z_step_ratio)
    norm_areas = np.zeros(problem.n, dtype=np.float64)
    for eid, poly in faces:
        norm_areas[eid] = float(poly.area)
    proj_areas = norm_areas * sin_pitch
    edge_inv_proj_area = np.where(
        proj_areas > 0.0,
        1.0 / np.where(proj_areas > 0.0, proj_areas, 1.0),
        0.0,
    ).astype(np.float64, copy=False)

    cap_int = max(1, int(cap))
    n_faces = len(faces)
    if n_faces < 2 or cap_int < 2:
        empty_i = np.empty(0, dtype=np.int64)
        empty_f = np.empty(0, dtype=np.float64)
        return (
            empty_i, empty_i, empty_f, empty_f,
            np.zeros((0, cap_int), dtype=np.float64),
            proj_areas, edge_inv_proj_area,
        )

    base0, bounds0 = _project_faces_at_elevation(faces, PROJ_AZIMUTHS_2AXIS[0], elevation)
    base1, bounds1 = _project_faces_at_elevation(faces, PROJ_AZIMUTHS_2AXIS[1], elevation)
    max_shift = (cap_int - 1) * z_step_norm
    cand_key_parts = []
    for base_polys, bounds in ((base0, bounds0), (base1, bounds1)):
        boxes = shapely.box(
            bounds[:, 0], bounds[:, 1] - max_shift,
            bounds[:, 2], bounds[:, 3] + max_shift,
        )
        ql, qr = STRtree(base_polys).query(boxes)
        mask = ql < qr
        if np.any(mask):
            cand_key_parts.append(ql[mask].astype(np.int64) * n_faces + qr[mask].astype(np.int64))
    if not cand_key_parts:
        empty_i = np.empty(0, dtype=np.int64)
        empty_f = np.empty(0, dtype=np.float64)
        return (
            empty_i, empty_i, empty_f, empty_f,
            np.zeros((0, cap_int), dtype=np.float64),
            proj_areas, edge_inv_proj_area,
        )

    keys = np.unique(np.concatenate(cand_key_parts))
    cand_l = (keys // n_faces).astype(np.int32)
    cand_r = (keys % n_faces).astype(np.int32)

    face_eids = np.array([eid for eid, _ in faces], dtype=np.int64)
    face_norm_areas = np.array([float(poly.area) for _, poly in faces], dtype=np.float64)
    ea_all = face_eids[cand_l]
    eb_all = face_eids[cand_r]
    nonshare = problem.weights[ea_all, eb_all] == 0.0
    area_a = face_norm_areas[cand_l]
    area_b = face_norm_areas[cand_r]
    kappa_ab = np.maximum(0.0, 1.0 - area_b / area_a)
    kappa_ba = np.maximum(0.0, 1.0 - area_a / area_b)
    if mu > 0.0:
        keep = nonshare | ((~nonshare) & (np.maximum(kappa_ab, kappa_ba) >= kappa_min))
    else:
        keep = nonshare

    cand_l = np.ascontiguousarray(cand_l[keep], dtype=np.int32)
    cand_r = np.ascontiguousarray(cand_r[keep], dtype=np.int32)
    if not len(cand_l):
        empty_i = np.empty(0, dtype=np.int64)
        empty_f = np.empty(0, dtype=np.float64)
        return (
            empty_i, empty_i, empty_f, empty_f,
            np.zeros((0, cap_int), dtype=np.float64),
            proj_areas, edge_inv_proj_area,
        )

    nonshare_k = nonshare[keep]
    c_ab = np.where(nonshare_k, 1.0, mu * kappa_ab[keep])
    c_ba = np.where(nonshare_k, 1.0, mu * kappa_ba[keep])
    shapes0 = np.asarray(base0, dtype=object)
    shapes1 = np.asarray(base1, dtype=object)

    area_fn = _load_compute_oblique_area_table(native_library)
    if area_fn is not None:
        off0, px0, py0 = _pack_simple_polygons(base0)
        off1, px1, py1 = _pack_simple_polygons(base1)
        b0_flat = np.ascontiguousarray(bounds0.ravel(), dtype=np.float64)
        b1_flat = np.ascontiguousarray(bounds1.ravel(), dtype=np.float64)
        bar_i = np.empty((len(cand_l), cap_int), dtype=np.float64)
        rc = area_fn(
            n_faces,
            off0.ctypes.data_as(IntPointer),
            px0.ctypes.data_as(DoublePointer),
            py0.ctypes.data_as(DoublePointer),
            b0_flat.ctypes.data_as(DoublePointer),
            off1.ctypes.data_as(IntPointer),
            px1.ctypes.data_as(DoublePointer),
            py1.ctypes.data_as(DoublePointer),
            b1_flat.ctypes.data_as(DoublePointer),
            len(cand_l),
            cand_l.ctypes.data_as(IntPointer),
            cand_r.ctypes.data_as(IntPointer),
            cap_int,
            z_step_norm,
            PROJ_AREA_EPS,
            bar_i.ctypes.data_as(DoublePointer),
        )
        if rc != 0:
            raise RuntimeError(f"Native compute_oblique_area_table failed with status {rc}.")
        unc = np.argwhere(bar_i < 0.0)
        if len(unc):
            for d_val in np.unique(unc[:, 1]):
                rows = unc[unc[:, 1] == d_val, 0]
                il, ir = cand_l[rows], cand_r[rows]
                if int(d_val) == 0:
                    a0 = _shapely_shift_inter_area(shapes0, il, ir, bounds0, 0.0)
                    a1 = _shapely_shift_inter_area(shapes1, il, ir, bounds1, 0.0)
                    bar_i[rows, 0] = 0.5 * (a0 + a1)
                else:
                    sh = int(d_val) * z_step_norm
                    a0p = _shapely_shift_inter_area(shapes0, il, ir, bounds0, sh)
                    a0n = _shapely_shift_inter_area(shapes0, il, ir, bounds0, -sh)
                    a1p = _shapely_shift_inter_area(shapes1, il, ir, bounds1, sh)
                    a1n = _shapely_shift_inter_area(shapes1, il, ir, bounds1, -sh)
                    bar_i[rows, int(d_val)] = 0.25 * (a0p + a0n + a1p + a1n)
    else:
        bar_i = np.zeros((len(cand_l), cap_int), dtype=np.float64)
        a0 = _shapely_shift_inter_area(shapes0, cand_l, cand_r, bounds0, 0.0)
        a1 = _shapely_shift_inter_area(shapes1, cand_l, cand_r, bounds1, 0.0)
        bar_i[:, 0] = 0.5 * (a0 + a1)
        for d_val in range(1, cap_int):
            sh = d_val * z_step_norm
            a0p = _shapely_shift_inter_area(shapes0, cand_l, cand_r, bounds0, sh)
            a0n = _shapely_shift_inter_area(shapes0, cand_l, cand_r, bounds0, -sh)
            a1p = _shapely_shift_inter_area(shapes1, cand_l, cand_r, bounds1, sh)
            a1n = _shapely_shift_inter_area(shapes1, cand_l, cand_r, bounds1, -sh)
            bar_i[:, d_val] = 0.25 * (a0p + a0n + a1p + a1n)

    nonzero_rows = bar_i[:, 1:].max(axis=1) > 0.0
    if not np.any(nonzero_rows):
        empty_i = np.empty(0, dtype=np.int64)
        empty_f = np.empty(0, dtype=np.float64)
        return (
            empty_i, empty_i, empty_f, empty_f,
            np.zeros((0, cap_int), dtype=np.float64),
            proj_areas, edge_inv_proj_area,
        )

    canopy_a = np.ascontiguousarray(face_eids[cand_l[nonzero_rows]], dtype=np.int64)
    canopy_b = np.ascontiguousarray(face_eids[cand_r[nonzero_rows]], dtype=np.int64)
    bar_i = np.ascontiguousarray(bar_i[nonzero_rows], dtype=np.float64)
    c_ab = c_ab[nonzero_rows]
    c_ba = c_ba[nonzero_rows]
    w_pos = np.ascontiguousarray(c_ab * edge_inv_proj_area[canopy_b], dtype=np.float64)
    w_neg = np.ascontiguousarray(c_ba * edge_inv_proj_area[canopy_a], dtype=np.float64)
    return canopy_a, canopy_b, w_pos, w_neg, bar_i, proj_areas, edge_inv_proj_area


def _build_adj_slices(n: int, pair_a: np.ndarray, pair_b: np.ndarray):
    if not len(pair_a):
        return [
            (np.empty(0, dtype=np.int32), np.empty(0, dtype=np.int32), np.empty(0, dtype=np.int32))
            for _ in range(n)
        ]
    deg = np.bincount(pair_a, minlength=n) + np.bincount(pair_b, minlength=n)
    offsets = np.zeros(n + 1, dtype=np.int32)
    np.cumsum(deg, out=offsets[1:])
    total = int(offsets[-1])
    neighbors = np.empty(total, dtype=np.int32)
    rows = np.empty(total, dtype=np.int32)
    is_left = np.empty(total, dtype=np.int32)
    cursor = offsets[:-1].copy()
    for r, (ea, eb) in enumerate(zip(pair_a.tolist(), pair_b.tolist(), strict=True)):
        pa = int(cursor[ea])
        neighbors[pa] = eb
        rows[pa] = r
        is_left[pa] = 1
        cursor[ea] = pa + 1
        pb = int(cursor[eb])
        neighbors[pb] = ea
        rows[pb] = r
        is_left[pb] = 0
        cursor[eb] = pb + 1
    return [
        (
            neighbors[offsets[i]:offsets[i + 1]],
            rows[offsets[i]:offsets[i + 1]],
            is_left[offsets[i]:offsets[i + 1]],
        )
        for i in range(n)
    ]


def merge_crossing_tables(tbl_a: dict[str, Any], tbl_b: dict[str, Any]) -> dict[str, Any]:
    """Exact int32 elementwise sum of two crossing tables over the union of pair keys.

    Injecting T_35 + T_18 with lambda_xing_eff = 0.5 * lambda_xing yields the exact
    0.5 * Xi_35 + 0.5 * Xi_18 penalty with zero integer-rounding error.
    """
    n_edges = int(tbl_a["n_edges"])
    cap = max(int(tbl_a["cap"]), int(tbl_b["cap"]))
    accum: dict[int, np.ndarray] = {}
    for tbl in (tbl_a, tbl_b):
        pa = tbl["pair_a"]
        pb = tbl["pair_b"]
        tab = tbl["table"]
        for r in range(len(pa)):
            key = int(pa[r]) * n_edges + int(pb[r])
            row = accum.get(key)
            if row is None:
                row = np.zeros(cap, dtype=np.int32)
                accum[key] = row
            row[: tab.shape[1]] += tab[r]
    if not accum:
        return {
            "pair_a": np.empty(0, dtype=np.int64),
            "pair_b": np.empty(0, dtype=np.int64),
            "table": np.zeros((0, cap), dtype=np.int32),
            "cap": cap,
            "w_vis": int(tbl_a["w_vis"]),
            "delta_vis": float(tbl_a["delta_vis"]),
            "n_edges": n_edges,
            "elapsed_seconds": float(tbl_a["elapsed_seconds"] + tbl_b["elapsed_seconds"]),
        }
    keys = sorted(accum.keys())
    return {
        "pair_a": np.array([k // n_edges for k in keys], dtype=np.int64),
        "pair_b": np.array([k % n_edges for k in keys], dtype=np.int64),
        "table": np.ascontiguousarray(np.vstack([accum[k] for k in keys]), dtype=np.int32),
        "cap": cap,
        "w_vis": int(tbl_a["w_vis"]),
        "delta_vis": float(tbl_a["delta_vis"]),
        "n_edges": n_edges,
        "elapsed_seconds": float(tbl_a["elapsed_seconds"] + tbl_b["elapsed_seconds"]),
    }


class RecalibratedObjective(ScaledPillarObjective):
    """ScaledPillarObjective extended with optional secondary elevation canopy & 5-term decomposition."""

    def __init__(
        self,
        problem,
        config: Config,
        *,
        pillar_scale: float = 1.0,
        proj_cap: int | None = None,
        canopy_cap: int | None = None,
        native_library: Path | None = None,
        secondary_elevation: float | None = None,
        secondary_canopy_weight: float = 0.0,
    ):
        self.secondary_elevation = secondary_elevation
        self.secondary_canopy_weight = float(secondary_canopy_weight)
        self.sec_a = np.empty(0, dtype=np.int64)
        self.sec_b = np.empty(0, dtype=np.int64)
        self.sec_w_pos = np.empty(0, dtype=np.float64)
        self.sec_w_neg = np.empty(0, dtype=np.float64)
        self.sec_table = np.zeros((0, 1), dtype=np.float64)
        self.sec_rows = np.empty(0, dtype=np.int64)
        self.sec_inv_proj_area = np.empty(0, dtype=np.float64)
        self._sec_adj_slices: list[tuple[np.ndarray, np.ndarray, np.ndarray]] = []
        super().__init__(
            problem,
            config,
            pillar_scale=pillar_scale,
            proj_cap=proj_cap,
            canopy_cap=canopy_cap,
            native_library=native_library,
        )
        if secondary_elevation is not None and self.secondary_canopy_weight > 0.0:
            cap_init = int(canopy_cap if canopy_cap is not None else max(1, problem.n))
            (
                self.sec_a,
                self.sec_b,
                self.sec_w_pos,
                self.sec_w_neg,
                self.sec_table,
                _proj_areas,
                self.sec_inv_proj_area,
            ) = build_canopy_tables_at_elevation(
                problem,
                cap_init,
                elevation=float(secondary_elevation),
                mu=self.canopy_mu,
                kappa_min=self.canopy_kappa_min,
                z_step_ratio=self.z_step_ratio,
                native_library=self._native_library,
            )
            self.sec_rows = np.arange(len(self.sec_a), dtype=np.int64)
            self._sec_adj_slices = _build_adj_slices(problem.n, self.sec_a, self.sec_b)

    def _sec_canopy_pair_costs_vec(self, u_arr, zu_arr, nb_arr, znb_arr, row_arr, is_left_arr):
        diff = zu_arr - znb_arr
        nonzero = diff != 0
        if not np.any(nonzero):
            return np.zeros(np.broadcast_shapes(zu_arr.shape, znb_arr.shape), dtype=np.float64)
        d = np.abs(diff)
        areas = self.sec_table[row_arr, d]
        u_above = diff > 0
        use_pos = u_above == (is_left_arr != 0)
        w = np.where(use_pos, self.sec_w_pos[row_arr], self.sec_w_neg[row_arr])
        lin = np.where(nonzero & (areas > 0.0), w * areas, 0.0)
        if self.canopy_eta > 0.0:
            low_edges = np.where(u_above, nb_arr, u_arr)
            rho = areas * self.sec_inv_proj_area[low_edges]
            return lin * (1.0 + self.canopy_eta * rho)
        return lin

    def secondary_canopy_raw_energy(self, layers: np.ndarray) -> float:
        if self.secondary_canopy_weight <= 0.0 or not len(self.sec_a):
            return 0.0
        za = layers[self.sec_a]
        zb = layers[self.sec_b]
        diff = za - zb
        nonzero = diff != 0
        if not np.any(nonzero):
            return 0.0
        rows = self.sec_rows[nonzero]
        d = np.abs(diff[nonzero])
        areas = self.sec_table[rows, d]
        a_above = diff[nonzero] > 0
        w = np.where(a_above, self.sec_w_pos[nonzero], self.sec_w_neg[nonzero])
        lin = w * areas
        if self.canopy_eta > 0.0:
            low_edges = np.where(a_above, self.sec_b[nonzero], self.sec_a[nonzero])
            rho = areas * self.sec_inv_proj_area[low_edges]
            return float(np.sum(lin * (1.0 + self.canopy_eta * rho)))
        return float(np.sum(lin))

    def value(self, layers: np.ndarray) -> float:
        val = float(super().value(layers))
        if self.secondary_canopy_weight > 0.0 and len(self.sec_a):
            val += self.secondary_canopy_weight * self.secondary_canopy_raw_energy(layers)
        return val

    def coordinate_deltas(self, layers, edge, targets):
        deltas = super().coordinate_deltas(layers, edge, targets)
        if self.secondary_canopy_weight > 0.0 and len(self.sec_a):
            nbrs, rows, is_l = self._sec_adj_slices[edge]
            if len(nbrs):
                old = int(layers[edge])
                nb_layers = layers[nbrs]
                u_old = np.full(len(nbrs), edge, dtype=np.int64)
                old_costs = self._sec_canopy_pair_costs_vec(
                    u_old, np.full(len(nbrs), old, dtype=np.int64),
                    nbrs, nb_layers, rows, is_l,
                )
                new_costs = self._sec_canopy_pair_costs_vec(
                    u_old[None, :], targets[:, None],
                    nbrs[None, :], nb_layers[None, :], rows[None, :], is_l[None, :],
                )
                deltas = deltas + self.secondary_canopy_weight * (
                    new_costs.sum(axis=1) - float(old_costs.sum())
                )
        return deltas

    def decompose(self, layers: np.ndarray) -> dict[str, Any]:
        """Exact 5-term decomposition of J_s(z) = s*B_int + alpha*F + gamma*P + lambda_c*Omega + lambda_x*Xi."""
        z = np.asarray(layers, dtype=np.int64)
        bounds = None
        if self.use_pillars or (self.config.gamma and len(self.pen_nonmember_edges)):
            bounds = self.shared_bounds(z)

        raw_b_int = float((bounds[1] - bounds[0]).sum()) if (self.use_pillars and bounds is not None) else 0.0
        t_pillar = self.pillar_scale * raw_b_int

        t_quad = 0.0
        raw_quad_energy = 0.0
        if self.quadratic_factor:
            differences = z[self.left] - z[self.right]
            energy = float(np.dot(self.pair_weights, differences * differences))
            if self.config.reg:
                total = int(z.sum())
                squared_gaps = self.problem.n * int(np.dot(z, z)) - total * total
                energy += self.config.reg * squared_gaps
            raw_quad_energy = energy
            t_quad = self.quadratic_factor * energy

        raw_pen = 0
        t_pen = 0.0
        if self.config.gamma and len(self.pen_nonmember_edges):
            raw_pen = int(self.active_penetration_count(z, bounds))
            t_pen = float(self.config.gamma) * float(raw_pen)

        raw_omega_35 = float(self.canopy_raw_energy(z)) if self.canopy_weight > 0.0 else 0.0
        t_canopy_35 = self.canopy_weight * raw_omega_35
        raw_omega_18 = (
            float(self.secondary_canopy_raw_energy(z))
            if (self.secondary_canopy_weight > 0.0 and len(self.sec_a))
            else 0.0
        )
        t_canopy_18 = self.secondary_canopy_weight * raw_omega_18
        t_canopy = t_canopy_35 + t_canopy_18

        raw_xing = int(self.proj_raw_sum(z)) if (self.proj_weight > 0.0 and len(self.proj_a)) else 0
        t_xing = float(self.proj_penalty(z)) if (self.proj_weight > 0.0 and len(self.proj_a)) else 0.0

        total_sum = t_pillar + t_quad + t_pen + t_canopy + t_xing
        exact_val = float(self.value(z))
        err = abs(total_sum - exact_val)
        return {
            "t_pillar": t_pillar,
            "t_quad": t_quad,
            "t_pen": t_pen,
            "t_canopy": t_canopy,
            "t_canopy_35": t_canopy_35,
            "t_canopy_18": t_canopy_18,
            "t_xing": t_xing,
            "raw_b_int": raw_b_int,
            "raw_quad_energy": raw_quad_energy,
            "raw_pen": raw_pen,
            "raw_omega_35": raw_omega_35,
            "raw_omega_18": raw_omega_18,
            "raw_xing": raw_xing,
            "total": total_sum,
            "exact_value": exact_val,
            "decomp_error": err,
        }


class _RecalEdgeDeltaEvaluator:
    """Exact O(deg) single-edge delta evaluator supporting optional secondary elevation canopy."""

    def __init__(self, objective: RecalibratedObjective):
        self.obj = objective
        n = objective.problem.n
        inc_groups: list[list[np.ndarray]] = [[] for _ in range(n)]
        for node_idx in objective.shared_vertices.tolist():
            grp = objective.incident[node_idx]
            for e in grp:
                inc_groups[e].append(np.array([m for m in grp if m != e], dtype=np.int64))
        self.inc_groups = inc_groups

        pen_inc: list[list[tuple[np.ndarray, np.ndarray]]] = [[] for _ in range(n)]
        pen_nm: list[list[np.ndarray]] = [[] for _ in range(n)]
        for inc_tuple, nm_tuple in zip(objective.pen_inc_lists, objective.pen_nm_lists, strict=True):
            nm_arr = np.array(nm_tuple, dtype=np.int64)
            inc_arr = np.array(inc_tuple, dtype=np.int64)
            for e in inc_tuple:
                pen_inc[e].append((np.array([m for m in inc_tuple if m != e], dtype=np.int64), nm_arr))
            for e in nm_tuple:
                pen_nm[e].append(inc_arr)
        self.pen_inc = pen_inc
        self.pen_nm = pen_nm

    def delta_single(self, layers: np.ndarray, edge: int, target: int) -> float:
        old = int(layers[edge])
        tgt = int(target)
        if old == tgt:
            return 0.0
        obj = self.obj
        dv = 0.0
        if obj.use_pillars:
            p_diff = 0
            for others in self.inc_groups[edge]:
                levels = layers[others]
                lo = int(levels.min())
                hi = int(levels.max())
                old_span = (hi if hi > old else old) - (lo if lo < old else old)
                new_span = (hi if hi > tgt else tgt) - (lo if lo < tgt else tgt)
                p_diff += new_span - old_span
            dv += obj.pillar_scale * float(p_diff)
        if obj.quadratic_factor:
            row_w = obj.problem.regularized[edge]
            dv += obj.quadratic_factor * (tgt - old) * (
                (tgt + old) * obj.problem.row_sums[edge] - 2.0 * float(np.dot(row_w, layers))
            )
        if obj.config.gamma:
            gamma = obj.config.gamma
            strict = obj.penetration_mode == "strict"
            for others, nm_arr in self.pen_inc[edge]:
                lv = layers[others]
                ol, oh = int(lv.min()), int(lv.max())
                nf = layers[nm_arr]
                old_lo, old_hi = (ol if ol < old else old), (oh if oh > old else old)
                new_lo, new_hi = (ol if ol < tgt else tgt), (oh if oh > tgt else tgt)
                if old_lo < old_hi:
                    old_cnt = int(
                        np.count_nonzero((nf > old_lo) & (nf < old_hi))
                        if strict
                        else np.count_nonzero((nf >= old_lo) & (nf <= old_hi))
                    )
                else:
                    old_cnt = 0
                if new_lo < new_hi:
                    new_cnt = int(
                        np.count_nonzero((nf > new_lo) & (nf < new_hi))
                        if strict
                        else np.count_nonzero((nf >= new_lo) & (nf <= new_hi))
                    )
                else:
                    new_cnt = 0
                dv += gamma * float(new_cnt - old_cnt)
            for inc_arr in self.pen_nm[edge]:
                ilv = layers[inc_arr]
                vl, vh = int(ilv.min()), int(ilv.max())
                if vl < vh:
                    if strict:
                        was_in = 1 if vl < old < vh else 0
                        now_in = 1 if vl < tgt < vh else 0
                    else:
                        was_in = 1 if vl <= old <= vh else 0
                        now_in = 1 if vl <= tgt <= vh else 0
                    dv += gamma * float(now_in - was_in)
        if obj.proj_weight > 0.0 and len(obj.proj_a):
            nbrs, rows, is_l = obj._proj_adj_slices[edge]
            if len(nbrs):
                nb_z = layers[nbrs]
                if obj.proj_mode == "4dir":
                    old_dz = np.abs(old - nb_z)
                    new_dz = np.abs(tgt - nb_z)
                else:
                    signs = np.where(is_l > 0, 1, -1)
                    old_dz = signs * (old - nb_z) + obj.proj_offset
                    new_dz = signs * (tgt - nb_z) + obj.proj_offset
                dv += obj.proj_scale * float(
                    int(obj.proj_table[rows, new_dz].sum()) - int(obj.proj_table[rows, old_dz].sum())
                )
        if obj.canopy_weight > 0.0 and len(obj.canopy_a):
            nbrs, rows, is_l = obj._canopy_adj_slices[edge]
            if len(nbrs):
                nb_z = layers[nbrs]
                u_arr = np.full(len(nbrs), edge, dtype=np.int64)
                old_c = obj._canopy_pair_costs_vec(
                    u_arr, np.full(len(nbrs), old, dtype=np.int64), nbrs, nb_z, rows, is_l,
                )
                new_c = obj._canopy_pair_costs_vec(
                    u_arr, np.full(len(nbrs), tgt, dtype=np.int64), nbrs, nb_z, rows, is_l,
                )
                dv += obj.canopy_weight * float(new_c.sum() - old_c.sum())
        if obj.secondary_canopy_weight > 0.0 and len(obj.sec_a):
            nbrs, rows, is_l = obj._sec_adj_slices[edge]
            if len(nbrs):
                nb_z = layers[nbrs]
                u_arr = np.full(len(nbrs), edge, dtype=np.int64)
                old_c = obj._sec_canopy_pair_costs_vec(
                    u_arr, np.full(len(nbrs), old, dtype=np.int64), nbrs, nb_z, rows, is_l,
                )
                new_c = obj._sec_canopy_pair_costs_vec(
                    u_arr, np.full(len(nbrs), tgt, dtype=np.int64), nbrs, nb_z, rows, is_l,
                )
                dv += obj.secondary_canopy_weight * float(new_c.sum() - old_c.sum())
        return dv


def _delta_eval_multi(
    objective: RecalibratedObjective,
    current: np.ndarray,
    candidate: np.ndarray,
    current_value: float,
    *,
    edge_eval: _RecalEdgeDeltaEvaluator,
    max_seq_edges: int = 10,
) -> float:
    diff_idx = np.flatnonzero(candidate != current)
    m = len(diff_idx)
    if m == 0:
        return current_value
    if m <= max_seq_edges:
        tmp = current.copy()
        val = current_value
        for idx in diff_idx.tolist():
            tgt = int(candidate[idx])
            val += edge_eval.delta_single(tmp, idx, tgt)
            tmp[idx] = tgt
        return val
    return float(objective.value(candidate))


def _refresh_hotspots_recal(objective: RecalibratedObjective, layers: np.ndarray, config: Config):
    """Refresh guided SA hotspots using combined primary (+ optional secondary) canopy energy."""
    top_m = config.guided_top_m
    mask = config.guided_ops_mask

    canopy_hotspots = []
    canopy_prefix = []
    if (mask & 1) and (
        (objective.canopy_weight > 0.0 and len(objective.canopy_a))
        or (objective.secondary_canopy_weight > 0.0 and len(objective.sec_a))
    ):
        pair_cost: dict[tuple[int, int], float] = {}
        for wt_scale, pa, pb, wp, wn, tab, inv_a in (
            (
                objective.canopy_weight,
                objective.canopy_a,
                objective.canopy_b,
                objective.canopy_w_pos,
                objective.canopy_w_neg,
                objective.canopy_table,
                objective.edge_inv_proj_area,
            ),
            (
                objective.secondary_canopy_weight,
                objective.sec_a,
                objective.sec_b,
                objective.sec_w_pos,
                objective.sec_w_neg,
                objective.sec_table,
                objective.sec_inv_proj_area,
            ),
        ):
            if wt_scale <= 0.0 or not len(pa):
                continue
            za = layers[pa]
            zb = layers[pb]
            diff = za - zb
            nonzero = np.flatnonzero(diff != 0)
            if not len(nonzero):
                continue
            d = np.abs(diff[nonzero])
            areas = tab[nonzero, d]
            a_above = diff[nonzero] > 0
            w = np.where(a_above, wp[nonzero], wn[nonzero])
            costs = wt_scale * w * areas
            if objective.canopy_eta > 0.0:
                low_e = np.where(a_above, pb[nonzero], pa[nonzero])
                costs = costs * (1.0 + objective.canopy_eta * (areas * inv_a[low_e]))
            pos_idx = np.flatnonzero(costs > 1e-12)
            for idx in pos_idx.tolist():
                r = int(nonzero[idx])
                ea, eb = int(pa[r]), int(pb[r])
                top_e, bot_e = (ea, eb) if int(za[r]) > int(zb[r]) else (eb, ea)
                key = (top_e, bot_e)
                pair_cost[key] = pair_cost.get(key, 0.0) + float(costs[idx])
        if pair_cost:
            items = sorted(pair_cost.items(), key=lambda kv: -kv[1])[:top_m]
            acc = 0.0
            for (top_e, bot_e), wt in items:
                canopy_hotspots.append((top_e, bot_e, wt))
                acc += wt
                canopy_prefix.append(acc)

    hub_hotspots = []
    hub_prefix = []
    if (mask & 2) and objective.use_pillars and len(objective.shared_vertices):
        low, high = objective.shared_bounds(layers)
        spans = high - low
        scores = objective.shared_degrees.astype(np.float64) * spans.astype(np.float64)
        pos_idx = np.flatnonzero(spans > 0)
        if len(pos_idx):
            order = pos_idx[np.argsort(-scores[pos_idx])[:top_m]]
            acc = 0.0
            for gpos in order.tolist():
                wt = float(scores[gpos])
                hub_hotspots.append((int(objective.shared_vertices[gpos]), wt))
                acc += wt
                hub_prefix.append(acc)

    active_piercings = []
    if (mask & 4) and config.gamma > 0.0 and len(objective.pen_inc_lists):
        strict = objective.penetration_mode == "strict"
        for p_idx, (inc_edges, nm_edges) in enumerate(
            zip(objective.pen_inc_lists, objective.pen_nm_lists, strict=True)
        ):
            inc_l = [int(layers[e]) for e in inc_edges]
            lo, hi = min(inc_l), max(inc_l)
            if lo < hi:
                for f in nm_edges:
                    if _in_pen_py(int(layers[f]), lo, hi, strict):
                        active_piercings.append((p_idx, int(f)))

    return {
        "canopy": canopy_hotspots,
        "canopy_prefix": canopy_prefix,
        "hub": hub_hotspots,
        "hub_prefix": hub_prefix,
        "piercing": active_piercings,
    }


def _solve_temp_for_mean_exp(pos_deltas: list[float], target_acc: float) -> float:
    if not pos_deltas:
        return 1e-3
    lo = 1e-9
    hi = max(pos_deltas) / max(1e-9, -math.log(target_acc)) * 2.0 + 1.0
    n = len(pos_deltas)
    for _ in range(56):
        mid = 0.5 * (lo + hi)
        acc = sum(math.exp(-d / mid) for d in pos_deltas) / n
        if acc < target_acc:
            lo = mid
        else:
            hi = mid
    return max(1e-3, 0.5 * (lo + hi))


def _calibrate_temperature(
    objective: RecalibratedObjective,
    layers: np.ndarray,
    counts: np.ndarray,
    current_value: float,
    cap: int,
    config: Config,
    rng: random.Random,
    hotspots: dict[str, Any] | None,
    *,
    edge_eval: _RecalEdgeDeltaEvaluator,
    temp_mode: str = "heuristic",
    target_acc: float = 0.20,
    calib_seed: int | None = None,
    walk_samples: int = 128,
) -> tuple[float, dict[str, Any]]:
    """Calibrate initial temperature via heuristic (from init) or short random walk."""
    moves = config.moves
    weights = config.resolved_move_weights
    total_weight = sum(weights)
    has_guided = config.guided_prob > 0.0 and config.guided_ops_mask != 0 and hotspots is not None

    if temp_mode == "heuristic":
        probe_rng = rng
        pos_deltas: list[float] = []
        max_attempts = max(64, 4 * config.temperature_samples)
        for _ in range(max_attempts):
            guided_op = -1
            if has_guided and probe_rng.random() < config.guided_prob:
                guided_op = _pick_active_guided_op_py(hotspots, config.guided_ops_mask, probe_rng)
            if guided_op >= 0:
                cand = _propose_guided_py(objective, layers, cap, guided_op, hotspots, probe_rng)
            else:
                move = pick_weighted_move(moves, weights, total_weight, probe_rng)
                cand = propose(objective, layers, cap, move, probe_rng, compact_result=False)
            if cand is None:
                continue
            ok_k, _ = _check_full_k_candidate(layers, cand, counts, cap)
            if not ok_k:
                continue
            delta = _delta_eval_multi(objective, layers, cand, current_value, edge_eval=edge_eval) - current_value
            if delta > IMPROVEMENT_TOLERANCE:
                pos_deltas.append(delta)
                if len(pos_deltas) >= config.temperature_samples:
                    break
        t0 = _solve_temp_for_mean_exp(pos_deltas, float(target_acc))
    elif temp_mode == "adaptive_rw":
        probe_rng = random.Random(int(calib_seed if calib_seed is not None else 10_000))
        w_cur = layers.copy()
        w_cnt = counts.copy()
        w_val = float(current_value)
        w_hs = _refresh_hotspots_recal(objective, w_cur, config) if has_guided else None
        pos_deltas = []
        n_down = 0
        # Perform a short random walk of legal full-K moves (accepting downhill + small uphill)
        # to sample typical transition magnitudes around the initial basin.
        max_attempts = max(128, 6 * walk_samples)
        for step in range(max_attempts):
            if has_guided and step > 0 and step % 32 == 0:
                w_hs = _refresh_hotspots_recal(objective, w_cur, config)
            guided_op = -1
            if has_guided and probe_rng.random() < config.guided_prob:
                guided_op = _pick_active_guided_op_py(w_hs, config.guided_ops_mask, probe_rng)
            if guided_op >= 0:
                cand = _propose_guided_py(objective, w_cur, cap, guided_op, w_hs, probe_rng)
            else:
                move = pick_weighted_move(moves, weights, total_weight, probe_rng)
                cand = propose(objective, w_cur, cap, move, probe_rng, compact_result=False)
            if cand is None:
                continue
            ok_k, new_cnt = _check_full_k_candidate(w_cur, cand, w_cnt, cap)
            if not ok_k:
                continue
            cand_val = _delta_eval_multi(objective, w_cur, cand, w_val, edge_eval=edge_eval)
            delta = cand_val - w_val
            if delta > IMPROVEMENT_TOLERANCE:
                pos_deltas.append(delta)
                # Accept bounded random-walk drift proportional to current median delta.
                if len(pos_deltas) >= 16:
                    t_est = _solve_temp_for_mean_exp(pos_deltas, float(target_acc))
                    if probe_rng.random() < math.exp(-delta / max(t_est, 1e-12)):
                        w_cur = cand
                        w_cnt = new_cnt
                        w_val = cand_val
                if len(pos_deltas) >= walk_samples:
                    break
            else:
                n_down += 1
                w_cur = cand
                w_cnt = new_cnt
                w_val = cand_val
        t0 = _solve_temp_for_mean_exp(pos_deltas, float(target_acc))
    else:
        raise ValueError(f"Unknown temp_mode: {temp_mode!r}")

    if pos_deltas:
        arr = np.asarray(pos_deltas, dtype=np.float64)
        p10, p25, p50, p75, p90 = [float(v) for v in np.percentile(arr, [10, 25, 50, 75, 90])]
        emp_acc = float(np.mean(np.exp(-arr / max(t0, 1e-18))))
        calib_stats = {
            "temp_mode": temp_mode,
            "target_acc": float(target_acc),
            "n_pos": int(len(pos_deltas)),
            "pos_delta_p10": p10,
            "pos_delta_p25": p25,
            "pos_delta_median": p50,
            "pos_delta_p75": p75,
            "pos_delta_p90": p90,
            "pos_delta_mean": float(arr.mean()),
            "pos_delta_max": float(arr.max()),
            "empirical_uphill_acc_at_t0": emp_acc,
            "t0_ref_acc05": _solve_temp_for_mean_exp(pos_deltas, 0.05),
            "t0_ref_acc20": _solve_temp_for_mean_exp(pos_deltas, 0.20),
            "t0_ref_acc45": _solve_temp_for_mean_exp(pos_deltas, 0.45),
        }
    else:
        calib_stats = {
            "temp_mode": temp_mode,
            "target_acc": float(target_acc),
            "n_pos": 0,
            "empirical_uphill_acc_at_t0": 0.0,
        }
    return float(t0), calib_stats


def solve_recal_fixed_k_sa(
    objective: RecalibratedObjective,
    initial_layers: Sequence[int] | np.ndarray,
    *,
    budget: int = 8000,
    seed: int = 0,
    verify_every: int = 500,
    sample_every: int = 250,
    temp_mode: str = "heuristic",
    target_acc: float = 0.20,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Strict fixed-K SA with trajectory curve sampling, op acceptance stats & 5-term decomposition."""
    started_at = time.perf_counter()
    layers = np.asarray(initial_layers, dtype=np.int64).copy()
    cap = int(layers.max()) + 1 if len(layers) else 0
    counts = np.bincount(layers, minlength=cap).astype(np.int64)
    if cap == 0 or int(np.min(counts)) < 1:
        raise ValueError(f"initial_layers must occupy all K={cap} layers.")
    edges = objective.problem.edges
    if len(edges) and np.any(layers[edges[:, 0]] == layers[edges[:, 1]]):
        raise ValueError("initial_layers violates overlap separation.")

    config = objective.config
    rng = random.Random(int(seed))
    current = layers.copy()
    current_value = float(objective.value(current))
    best = current.copy()
    best_value = current_value
    best_counts = counts.copy()
    init_value = current_value

    has_guided = config.guided_prob > 0.0 and config.guided_ops_mask != 0
    edge_eval = _RecalEdgeDeltaEvaluator(objective)
    hotspots = _refresh_hotspots_recal(objective, current, config) if (has_guided and budget > 0) else None
    start_temp, calib_stats = (
        _calibrate_temperature(
            objective,
            current,
            counts,
            current_value,
            cap,
            config,
            rng,
            hotspots,
            edge_eval=edge_eval,
            temp_mode=temp_mode,
            target_acc=target_acc,
            calib_seed=int(seed) + 10_000,
        )
        if budget > 0
        else (0.0, {"temp_mode": temp_mode, "target_acc": target_acc, "n_pos": 0})
    )

    moves = config.moves
    weights = config.resolved_move_weights
    total_weight = sum(weights)
    move_stats = {
        m: {"attempted": 0, "evaluated": 0, "accepted": 0, "empty_rejects": 0, "improvements": 0}
        for m in moves
    }
    guided_stats = {
        m: {"attempted": 0, "evaluated": 0, "accepted": 0, "empty_rejects": 0, "improvements": 0}
        for m in GUIDED_MOVES
    }
    empty_layer_rejects = 0
    accepts_since_refresh = 0
    iters_since_refresh = 0
    free_edges = [e for e in range(objective.problem.n) if not objective.problem.adjacency[e]]
    all_targets = np.arange(cap, dtype=np.int64)

    improvement_iters: list[int] = []
    improvement_events: list[dict[str, Any]] = [
        {"iteration": 0, "value": best_value, "elapsed_seconds": 0.0}
    ]
    curve: list[dict[str, Any]] = [
        {
            "iteration": 0,
            "current_value": current_value,
            "best_value": best_value,
            "temperature": start_temp,
            "window_attempted": 0,
            "window_evaluated": 0,
            "window_accepted": 0,
            "window_accept_rate": 0.0,
            "window_uphill_eval": 0,
            "window_uphill_acc": 0,
            "window_uphill_accept_rate": 0.0,
            "window_improvements": 0,
            "elapsed_seconds": 0.0,
        }
    ]
    w_att = w_ev = w_acc = w_up_ev = w_up_acc = w_imp = 0

    for idx in range(int(budget)):
        if has_guided and (
            accepts_since_refresh >= config.guided_refresh_accepts
            or iters_since_refresh >= config.guided_refresh_iters
        ):
            hotspots = _refresh_hotspots_recal(objective, current, config)
            accepts_since_refresh = 0
            iters_since_refresh = 0
        iters_since_refresh += 1

        guided_op = -1
        if has_guided and rng.random() < config.guided_prob:
            guided_op = _pick_active_guided_op_py(hotspots, config.guided_ops_mask, rng)

        w_att += 1
        if guided_op >= 0:
            stats = guided_stats[GUIDED_MOVES[guided_op]]
            stats["attempted"] += 1
            cand = _propose_guided_py(objective, current, cap, guided_op, hotspots, rng)
            if cand is None:
                pass
            else:
                ok_k, new_counts = _check_full_k_candidate(current, cand, counts, cap)
                if not ok_k:
                    stats["empty_rejects"] += 1
                    empty_layer_rejects += 1
                    cand = None
                else:
                    cand_val = _delta_eval_multi(objective, current, cand, current_value, edge_eval=edge_eval)
        else:
            move = pick_weighted_move(moves, weights, total_weight, rng)
            stats = move_stats[move]
            stats["attempted"] += 1
            if move == "shift" and cap >= 2:
                source, target = rng.sample(range(cap), 2)
                perm = insertion_permutation(cap, source, target)
                cand = perm[current]
                if np.array_equal(cand, current):
                    cand = None
                else:
                    new_counts = np.empty_like(counts)
                    new_counts[perm] = counts
                    if int(np.min(new_counts)) < 1:
                        stats["empty_rejects"] += 1
                        empty_layer_rejects += 1
                        cand = None
                    else:
                        cand_val = float(objective.value(cand))
            else:
                cand = propose(objective, current, cap, move, rng, compact_result=False)
                if cand is not None:
                    ok_k, new_counts = _check_full_k_candidate(current, cand, counts, cap)
                    if not ok_k:
                        stats["empty_rejects"] += 1
                        empty_layer_rejects += 1
                        cand = None
                    else:
                        cand_val = _delta_eval_multi(objective, current, cand, current_value, edge_eval=edge_eval)

        temp = start_temp * (0.001 ** (idx / max(1, int(budget) - 1)))
        if cand is not None:
            stats["evaluated"] += 1
            w_ev += 1
            delta = cand_val - current_value
            is_uphill = delta > 0.0
            if is_uphill:
                w_up_ev += 1
            if delta <= 0.0 or rng.random() < math.exp(-delta / max(temp, 1e-18)):
                stats["accepted"] += 1
                w_acc += 1
                if is_uphill:
                    w_up_acc += 1
                current = cand
                counts = new_counts
                current_value = cand_val
                accepts_since_refresh += 1
                if current_value < best_value - IMPROVEMENT_TOLERANCE:
                    best = current.copy()
                    best_value = current_value
                    best_counts = counts.copy()
                    stats["improvements"] += 1
                    w_imp += 1
                    improvement_iters.append(idx + 1)
                    improvement_events.append(
                        {
                            "iteration": idx + 1,
                            "value": best_value,
                            "elapsed_seconds": time.perf_counter() - started_at,
                        }
                    )

        if free_edges and (idx + 1) % 400 == 0:
            moved_any = False
            for fe in free_edges:
                old_z = int(current[fe])
                if counts[old_z] <= 1:
                    continue
                d_vec = objective.coordinate_deltas(current, fe, all_targets)
                best_t = int(np.argmin(d_vec))
                if best_t != old_z and float(d_vec[best_t]) < -IMPROVEMENT_TOLERANCE:
                    counts[old_z] -= 1
                    counts[best_t] += 1
                    current[fe] = best_t
                    current_value += float(d_vec[best_t])
                    moved_any = True
            if moved_any and current_value < best_value - IMPROVEMENT_TOLERANCE:
                best = current.copy()
                best_value = current_value
                best_counts = counts.copy()
                w_imp += 1
                improvement_iters.append(idx + 1)
                improvement_events.append(
                    {
                        "iteration": idx + 1,
                        "value": best_value,
                        "elapsed_seconds": time.perf_counter() - started_at,
                    }
                )

        if sample_every > 0 and ((idx + 1) % sample_every == 0 or (idx + 1) == int(budget)):
            curve.append(
                {
                    "iteration": idx + 1,
                    "current_value": float(current_value),
                    "best_value": float(best_value),
                    "temperature": float(temp),
                    "window_attempted": int(w_att),
                    "window_evaluated": int(w_ev),
                    "window_accepted": int(w_acc),
                    "window_accept_rate": float(w_acc / w_ev) if w_ev > 0 else 0.0,
                    "window_uphill_eval": int(w_up_ev),
                    "window_uphill_acc": int(w_up_acc),
                    "window_uphill_accept_rate": float(w_up_acc / w_up_ev) if w_up_ev > 0 else 0.0,
                    "window_improvements": int(w_imp),
                    "elapsed_seconds": time.perf_counter() - started_at,
                }
            )
            w_att = w_ev = w_acc = w_up_ev = w_up_acc = w_imp = 0

        if verify_every > 0 and (idx + 1) % verify_every == 0:
            exact_v = float(objective.value(current))
            if not math.isclose(exact_v, current_value, rel_tol=1e-8, abs_tol=1e-7):
                raise RuntimeError(
                    f"SA value drift at iter {idx + 1}: cached={current_value} vs exact={exact_v}"
                )
            if int(np.min(counts)) < 1 or not np.array_equal(counts, np.bincount(current, minlength=cap)):
                raise RuntimeError(f"Fixed-K count invariant violated at iter {idx + 1}.")

    exact_best_val = float(objective.value(best))
    final_counts = np.bincount(best, minlength=cap)
    used_layers = int(np.count_nonzero(final_counts > 0))
    if used_layers != cap or int(np.min(final_counts)) < 1:
        raise RuntimeError(f"Final layout violated fixed-K constraint: used={used_layers} vs K={cap}.")
    if len(edges) and np.any(best[edges[:, 0]] == best[edges[:, 1]]):
        raise RuntimeError("Final layout violates overlap separation.")

    imp_0_4k = sum(1 for it in improvement_iters if it <= 4000)
    imp_4k_6k = sum(1 for it in improvement_iters if 4000 < it <= 6000)
    imp_6k_8k = sum(1 for it in improvement_iters if 6000 < it <= 8000)
    imp_8k_16k = sum(1 for it in improvement_iters if 8000 < it <= 16000)
    first_imp = improvement_iters[0] if improvement_iters else 0
    last_imp = improvement_iters[-1] if improvement_iters else 0

    return best, {
        "fixed_k": cap,
        "used_layers": used_layers,
        "empty_layer_count": cap - used_layers,
        "budget": int(budget),
        "seed": int(seed),
        "pillar_scale": float(objective.pillar_scale),
        "init_value": init_value,
        "final_value": exact_best_val,
        "start_temperature": start_temp,
        "temp_calibration": calib_stats,
        "empty_layer_rejects": empty_layer_rejects,
        "imp_total": len(improvement_iters),
        "imp_0_4k": imp_0_4k,
        "imp_4k_6k": imp_4k_6k,
        "imp_6k_8k": imp_6k_8k,
        "imp_8k_16k": imp_8k_16k,
        "first_imp_iter": first_imp,
        "last_imp": last_imp,
        "moves": move_stats,
        "guided_moves": guided_stats if has_guided else {},
        "curve": curve,
        "trajectory": improvement_events,
        "sa_seconds": time.perf_counter() - started_at,
    }


# ---------------------------------------------------------------------------
# Input loading (including reproducing dblp_tpami_2020 proposed_free_seed1)
# ---------------------------------------------------------------------------

def ensure_tpami_median_layout(out_dir: Path, median_layout: Path | None = None) -> dict[str, Any]:
    """Load & verify shared regenerated dblp_tpami_2020 proposed_free_seed3 (exact median K=38).

    Per #587/#591/#613, wf-rob-runner regenerated seed3 with bit-exact parity vs gb/runs
    (K=38, x2d=34713, pen=721, mvar_diff=0.00e+00). opt-sa-runner reuses it read-only.
    """
    target_path = Path(median_layout) if median_layout is not None else TPAMI_SEED3_REGEN_DEFAULT
    meta = json.loads(TPAMI_SEED3_RUN_META.read_text(encoding="utf-8-sig"))
    expected_sha = str(meta["input_sha256"])
    actual_raw_sha = _sha256_file(TPAMI_RAW_DATA)
    if actual_raw_sha != expected_sha:
        raise RuntimeError(f"dblp_tpami_2020 raw SHA mismatch: {actual_raw_sha} vs {expected_sha}")
    if not target_path.is_file():
        raise FileNotFoundError(
            f"Shared regenerated median layout not found: {target_path}. "
            "Wait for wf-rob-runner (#587/#613) to regenerate it before running control_1x/opt."
        )
    d = json.loads(target_path.read_text(encoding="utf-8-sig"))
    z = extract_layers(d)
    used_k = int(z.max()) + 1
    ref_k = int(meta["used_layers"])
    if used_k != ref_k:
        print(
            f"[inputs] WARNING: {target_path.name} has K={used_k} vs ref K={ref_k} "
            "(DLL drift per #590/#591); recording actual K and DLL SHA-256.",
            flush=True,
        )
    dll_path = ROOT / "native" / "build" / "co_unfold_kernel.dll"
    return {
        "path": target_path,
        "sha256": _sha256_file(target_path),
        "dll_sha256": _sha256_file(dll_path) if dll_path.is_file() else None,
        "reused_from_wf_rob": True,
        "layout_seed": 3,
        "used_layers": used_k,
        "ref_used_layers": ref_k,
        "ref_mvar": float(meta["mvar"]),
        "ref_x2d": int(meta["x2d"]),
        "ref_pz": int(meta["penetrations"]),
        "parity_exact_k": used_k == ref_k,
    }


def _resolve_source_layout(
    dataset: str, method: str, layout_seed: int, out_dir: Path, seed1_layout: Path | None = None
) -> tuple[Path, dict[str, Any]]:
    if layout_seed == 0:
        p = BENCH_DIR / "layouts" / dataset / f"{method}_seed0.json"
        if not p.is_file():
            raise FileNotFoundError(f"Missing seed0 layout: {p}")
        return p, {"layout_seed": 0, "reused_from_wf_rob": False}
    if dataset == "dblp_tpami_2020" and method == "proposed_free" and layout_seed == 3:
        info = ensure_tpami_median_layout(out_dir, median_layout=seed1_layout)
        return info["path"], info
    raise FileNotFoundError(f"Unsupported layout_seed={layout_seed} for {dataset}/{method}.")


def _build_wf_eval(
    src_data: dict[str, Any],
    layers: np.ndarray,
    *,
    delta_ref: float,
    delta_eff: float,
    s_factor: float,
    h_ref: float,
    exp_h_phys: float,
    fixed_k: int,
    height_mode: str,
    crossing_table: dict[str, Any] | None = None,
    beta_pil: float = 0.25,
    beta_reg: float = 0.0,
) -> tuple[dict[str, Any], dict[str, Any], dict[str, Any], dict[str, Any]]:
    """Compute ctx, WF solution, full core_fast metrics, and Invariant 4' audit."""
    cf = _load_core_fast()
    ctx = cf.build_layout_context_fast(src_data, layers, delta_ref=delta_ref)
    cong = cf.compute_congestion_at_delta_eff_fast(
        src_data, layers, delta_eff=delta_eff, num_layers=fixed_k, crossing_table=crossing_table,
    )
    wf = cf.solve_normalized_wf_custom(
        cong["congestion"],
        cong["pillars"],
        s_factor=s_factor,
        alpha_min=DEFAULT_ALPHA_MIN,
        alpha_max=DEFAULT_ALPHA_MAX,
        beta_pil=beta_pil,
        beta_reg=beta_reg,
    )
    metrics = cf.evaluate_gap_layout_metrics_fast(
        src_data, layers, wf["layer_heights"], delta_ref=delta_ref, h_ref=h_ref, ctx=ctx, full_width_band=True,
    )
    audit = audit_invariant_4_prime(
        height_mode=height_mode,
        layers=layers,
        layer_heights=wf["layer_heights"],
        delta_ref=delta_ref,
        expected_total_height_phys=exp_h_phys,
        s_factor=s_factor,
        overlap_violation_count=metrics["overlap_violation_count"],
        penetration_inclusive=metrics["penetration_inclusive"],
        reference_penetration_inclusive=int(ctx["pen_info"]["inclusive"]),
        b_int=metrics["b_int"],
        b_unit_h=metrics["b_unit_h"],
        b_phys=metrics["b_phys"],
        wf_result=wf,
    )
    return ctx, wf, metrics, audit


def _save_reopt_layout(
    out_path: Path,
    src_data: dict[str, Any],
    problem,
    z_reopt: np.ndarray,
    wf: dict[str, Any],
    audit: dict[str, Any],
    *,
    height_mode: str,
    meta: dict[str, Any],
    sa_stats: dict[str, Any],
) -> None:
    payload = {
        "nodes": src_data["nodes"],
        "hyperedges": [
            {**edge, "layer": int(lv)}
            for edge, lv in zip(src_data["hyperedges"], z_reopt.tolist(), strict=True)
        ],
        "overlaps": list(problem.overlaps),
        "layer_heights": list(wf["layer_heights"]),
        "height_mode": height_mode,
        "z_spacing": {
            "mode": height_mode,
            "height_mode": height_mode,
            **meta,
            "u": list(wf["u"]),
            "delta_h": list(wf["delta_h"]),
            "kkt_residual": dict(wf["kkt_u"]),
            "kkt_residual_dh": dict(wf["kkt_dh"]),
            "invariant_4_prime": audit,
        },
        "sa_stats": {k: v for k, v in sa_stats.items() if k != "curve"},
    }
    _atomic_write_text(out_path, json.dumps(payload, ensure_ascii=False))


# ---------------------------------------------------------------------------
# Suite 1: Paired control_1x vs deff_sb + Exact 3-Decomposition Table
# ---------------------------------------------------------------------------

def _run_control_1x_single_case(
    case_spec: tuple[str, str, str, str, int, int],
    out_dir_str: str,
    budget: int,
    seed1_layout_str: str | None = None,
) -> dict[str, Any]:
    case_id, dataset, method, ref_kind, layout_seed, sa_seed = case_spec
    out_dir = Path(out_dir_str)
    ctrl_dir = out_dir / "control_1x"
    src_path, src_info = _resolve_source_layout(
        dataset, method, layout_seed, out_dir, Path(seed1_layout_str) if seed1_layout_str else None
    )
    src_sha = _sha256_file(src_path)
    src_data = json.loads(src_path.read_text(encoding="utf-8-sig"))
    z_init = extract_layers(src_data)
    fixed_k = int(z_init.max()) + 1
    k_ref, refs = _load_dataset_refs(BENCH_DIR, dataset)
    delta_ref = float(refs["delta_ref"])
    h_ref = float(refs["H_ref"])
    target_h = float(refs[ref_kind])
    sc = compute_s_factor(fixed_k, target_h, delta_ref)
    s_factor = float(sc["s_factor"])
    delta_eff = float(sc["delta_eff"])
    exp_h_phys = float(sc["expected_total_height_phys"])

    # Common baseline objective J_s at (delta_eff, pillar_scale=s) for apples-to-apples comparison
    pre_overlaps = extract_overlaps_strtree(src_data)
    problem = prepare_problem(src_data, reg=DEFAULT_REG, overlaps=pre_overlaps)
    lib_path = DEFAULT_SEARCH_LIBRARY if DEFAULT_SEARCH_LIBRARY.is_file() else None
    cfg_eval = Config(
        method="anneal",
        objective="hybrid",
        alpha=DEFAULT_ALPHA,
        gamma=DEFAULT_GAMMA,
        seed=sa_seed,
        reg=DEFAULT_REG,
        max_iterations=int(budget),
        layer_cap=fixed_k,
        optimize_free_edges=None,
        penetration_mode="inclusive",
        proj_weight=0.0,
        proj_mode="4dir",
        canopy_weight=DEFAULT_LAMBDA_C,
        canopy_mu=DEFAULT_MU,
        canopy_eta=DEFAULT_ETA,
        z_step_ratio=delta_eff,
        guided_prob=DEFAULT_P_DEF,
        z_align=False,
    )
    obj_eval = RecalibratedObjective(
        problem, cfg_eval, pillar_scale=s_factor, proj_cap=fixed_k, canopy_cap=fixed_k, native_library=lib_path,
    )
    xt_deff = _compute_crossing_table_fast(src_data, fixed_k, delta_eff, w_vis=DEFAULT_W_VIS)
    inject_crossing_table_into_objective(obj_eval, xt_deff, DEFAULT_LAMBDA_X)
    obj_js_init = float(obj_eval.value(z_init))

    # Stage (b): native uniform step (s=1.0), Stage (c): fixed-height uniform (s=s_factor), Stage (d): post-hoc WF
    cf = _load_core_fast()
    ctx_init = cf.build_layout_context_fast(src_data, z_init, delta_ref=delta_ref)
    h_b = np.arange(fixed_k, dtype=np.float64)
    h_c = h_b * s_factor
    m_b = _evaluate_metrics_fast(src_data, z_init, h_b, delta_ref=delta_ref, h_ref=h_ref, ctx=ctx_init)
    m_c = _evaluate_metrics_fast(src_data, z_init, h_c, delta_ref=delta_ref, h_ref=h_ref, ctx=ctx_init)
    _, wf_d, m_d, audit_d = _build_wf_eval(
        src_data, z_init,
        delta_ref=delta_ref, delta_eff=delta_eff, s_factor=s_factor,
        h_ref=h_ref, exp_h_phys=exp_h_phys, fixed_k=fixed_k,
        height_mode="normalized_fh_wf_deff", crossing_table=xt_deff,
    )

    variant_rows: list[dict[str, Any]] = []
    audits: list[dict[str, Any]] = [
        {"case_id": case_id, "stage": "d_posthoc_wf", **audit_d}
    ]
    variant_metrics: dict[str, dict[str, Any]] = {}
    variant_js: dict[str, float] = {}
    variant_b_int: dict[str, float] = {}

    for variant in ("deff_sb", "control_1x"):
        t0 = time.perf_counter()
        if layout_seed == 0:
            # Reuse run_b1_case verbatim without editing run_exp_b1.py
            b1_res = run_b1_case(
                dataset=dataset,
                method=method,
                ref_kind=ref_kind,
                variant=variant,
                bench_dir=BENCH_DIR,
                out_dir=ctrl_dir,
                budget=budget,
                seed=sa_seed,
            )
            saved_json = ROOT / b1_res["row"]["layout_json_path"]
            saved_payload = json.loads(saved_json.read_text(encoding="utf-8-sig"))
            z_reopt = extract_layers(saved_payload)
            b1_sa_sec = float(saved_payload["exp_b1_sa_stats"]["elapsed_seconds"])
            b1_t0 = float(saved_payload["exp_b1_sa_stats"]["start_temperature"])
            b1_empty_rej = int(saved_payload["exp_b1_sa_stats"]["empty_layer_rejects"])
            elapsed_total = float(b1_res["row"]["elapsed_seconds"])
            rel_layout_path = b1_res["row"]["layout_json_path"]
            obj_opt_init = float(b1_res["row"]["obj_js_posthoc"])
            obj_opt_reopt = float(b1_res["row"]["obj_js_reopt"])
        else:
            # Clean wrapper for seed1 (non-seed0 input path)
            opt_delta = delta_eff if variant == "deff_sb" else delta_ref
            opt_s = s_factor if variant == "deff_sb" else 1.0
            cfg_v = Config(
                method="anneal",
                objective="hybrid",
                alpha=DEFAULT_ALPHA,
                gamma=DEFAULT_GAMMA,
                seed=sa_seed,
                reg=DEFAULT_REG,
                max_iterations=int(budget),
                layer_cap=fixed_k,
                optimize_free_edges=None,
                penetration_mode="inclusive",
                proj_weight=0.0,
                proj_mode="4dir",
                canopy_weight=DEFAULT_LAMBDA_C,
                canopy_mu=DEFAULT_MU,
                canopy_eta=DEFAULT_ETA,
                z_step_ratio=opt_delta,
                guided_prob=DEFAULT_P_DEF,
                z_align=False,
            )
            obj_v = RecalibratedObjective(
                problem, cfg_v, pillar_scale=opt_s, proj_cap=fixed_k, canopy_cap=fixed_k, native_library=lib_path,
            )
            xt_v = xt_deff if variant == "deff_sb" else _compute_crossing_table_fast(
                src_data, fixed_k, opt_delta, w_vis=DEFAULT_W_VIS,
            )
            inject_crossing_table_into_objective(obj_v, xt_v, DEFAULT_LAMBDA_X)
            z_reopt, sa_stats = solve_recal_fixed_k_sa(
                obj_v, z_init, budget=budget, seed=sa_seed, temp_mode="heuristic", target_acc=0.20, sample_every=250,
            )
            b1_sa_sec = float(sa_stats["sa_seconds"])
            b1_t0 = float(sa_stats["start_temperature"])
            b1_empty_rej = int(sa_stats["empty_layer_rejects"])
            obj_opt_init = float(sa_stats["init_value"])
            obj_opt_reopt = float(sa_stats["final_value"])

            _, wf_tmp, _, audit_tmp = _build_wf_eval(
                src_data, z_reopt,
                delta_ref=delta_ref, delta_eff=delta_eff, s_factor=s_factor,
                h_ref=h_ref, exp_h_phys=exp_h_phys, fixed_k=fixed_k,
                height_mode=f"b1_{variant}_normalized_fh_wf_deff", crossing_table=xt_deff,
            )
            out_json = ctrl_dir / "layouts_b1" / dataset / f"{method}__{ref_kind}__{variant}_seed{layout_seed}.json"
            _save_reopt_layout(
                out_json, src_data, problem, z_reopt, wf_tmp, audit_tmp,
                height_mode=f"b1_{variant}_normalized_fh_wf_deff",
                meta={
                    "ref_kind": ref_kind, "variant": variant, "layout_seed": layout_seed,
                    "sa_seed": sa_seed, "z_step_ratio": delta_ref, "k_ref": k_ref,
                    "fixed_k": fixed_k, "s_factor": s_factor, "delta_eff": delta_eff,
                    "opt_delta_vis": opt_delta, "opt_pillar_scale": opt_s,
                },
                sa_stats=sa_stats,
            )
            elapsed_total = time.perf_counter() - t0
            rel_layout_path = _rel_path(out_json)

        # Evaluate reopt strictly via core_fast (full-width 0.2H band) and common J_s(delta_eff, s)
        obj_js_reopt = float(obj_eval.value(z_reopt))
        _, wf_r, m_r, audit_r = _build_wf_eval(
            src_data, z_reopt,
            delta_ref=delta_ref, delta_eff=delta_eff, s_factor=s_factor,
            h_ref=h_ref, exp_h_phys=exp_h_phys, fixed_k=fixed_k,
            height_mode=f"b1_{variant}_normalized_fh_wf_deff", crossing_table=xt_deff,
        )
        audits.append({"case_id": case_id, "stage": variant, **audit_r})
        variant_metrics[variant] = m_r
        variant_js[variant] = obj_js_reopt
        variant_b_int[variant] = float(m_r["b_int"])

        row = {
            "case_id": case_id,
            "dataset": dataset,
            "method": method,
            "ref_kind": ref_kind,
            "layout_seed": layout_seed,
            "sa_seed": sa_seed,
            "variant": variant,
            "k_ref": k_ref,
            "fixed_k": fixed_k,
            "used_layers": int(len(np.unique(z_reopt))),
            "s_factor": s_factor,
            "delta_ref": delta_ref,
            "delta_eff": delta_eff,
            "budget": budget,
            "t0": b1_t0,
            "obj_opt_init": obj_opt_init,
            "obj_opt_reopt": obj_opt_reopt,
            "obj_js_common_init": obj_js_init,
            "obj_js_common_reopt": obj_js_reopt,
            "delta_obj_js_common": obj_js_reopt - obj_js_init,
            "b_int_init": float(m_d["b_int"]),
            "b_int_reopt": float(m_r["b_int"]),
            "delta_b_int": float(m_r["b_int"] - m_d["b_int"]),
            "s_delta_b_int": s_factor * float(m_r["b_int"] - m_d["b_int"]),
            **_extract_vis_fields(m_d, "posthoc_wf"),
            **_extract_vis_fields(m_r, "reopt_wf"),
            "delta_mvar_35_wf": float(m_r["mvar_35"] - m_d["mvar_35"]),
            "delta_mvar_18_wf": float(m_r["mvar_18"] - m_d["mvar_18"]),
            "delta_cvr80_35_wf": float(m_r["cvr80_35"] - m_d["cvr80_35"]),
            "delta_sop50_35_wf": int(m_r["sop50_35"] - m_d["sop50_35"]),
            "delta_x25d_wf": float(m_r["x25d"] - m_d["x25d"]),
            "delta_pz": int(m_r["penetration_inclusive"] - m_d["penetration_inclusive"]),
            "delta_mvar_020h_min": (
                float(_metric_get(m_r, "mvar_band_020h_min") - _metric_get(m_d, "mvar_band_020h_min"))
                if _metric_get(m_r, "mvar_band_020h_min") is not None and _metric_get(m_d, "mvar_band_020h_min") is not None
                else None
            ),
            "delta_mvar_020h_weighted": (
                float(_metric_get(m_r, "mvar_band_020h_weighted") - _metric_get(m_d, "mvar_band_020h_weighted"))
                if _metric_get(m_r, "mvar_band_020h_weighted") is not None and _metric_get(m_d, "mvar_band_020h_weighted") is not None
                else None
            ),
            "kkt_u_max": float(wf_r["kkt_u"]["max_residual"]),
            "kkt_dh_max": float(wf_r["kkt_dh"]["max_residual"]),
            "empty_layer_rejects": b1_empty_rej,
            "invariant_4p_passed": bool(audit_r["passed"]),
            "sa_seconds": b1_sa_sec,
            "elapsed_seconds": elapsed_total,
            "layout_json_path": rel_layout_path,
        }
        variant_rows.append(row)

    # Exact 3-decomposition table: (b)->(c), (c)->(d), (d)->deff_sb, (d)->control_1x, deff_sb - control_1x
    def _pick(m: dict[str, Any]) -> dict[str, float]:
        return {
            "mvar_35": float(m["mvar_35"]),
            "mvar_18": float(m["mvar_18"]),
            "cvr80_35": float(m["cvr80_35"]),
            "sop50_35": float(m["sop50_35"]),
            "mvar_020h_min": float(_metric_get(m, "mvar_band_020h_min", default=float("nan"))),
            "mvar_020h_weighted": float(_metric_get(m, "mvar_band_020h_weighted", default=float("nan"))),
            "mvar_020h_densest": float(_metric_get(m, "mvar_band_020h_densest", default=float("nan"))),
            "mvar_020h_mean": float(_metric_get(m, "mvar_band_020h_mean", "mvar_band_020h", default=float("nan"))),
            "x25d": float(m["x25d"]),
            "pz": float(m["penetration_inclusive"]),
        }

    pb, pc, pd_ = _pick(m_b), _pick(m_c), _pick(m_d)
    p_deff, p_1x = _pick(variant_metrics["deff_sb"]), _pick(variant_metrics["control_1x"])
    stages = [
        ("b_native_unif", pb),
        ("c_fh_unif", pc),
        ("d_fh_wf_deff", pd_),
        ("e_b1_deff_sb", p_deff),
        ("e_b1_control_1x", p_1x),
        ("delta_b_to_c_z_stretch", {k: pc[k] - pb[k] for k in pb}),
        ("delta_c_to_d_wf", {k: pd_[k] - pc[k] for k in pb}),
        ("delta_d_to_b1_deff_sb", {k: p_deff[k] - pd_[k] for k in pb}),
        ("delta_d_to_b1_control_1x", {k: p_1x[k] - pd_[k] for k in pb}),
        ("delta_deff_sb_minus_control_1x", {k: p_deff[k] - p_1x[k] for k in pb}),
    ]
    decomp_rows = [
        {
            "case_id": case_id,
            "dataset": dataset,
            "method": method,
            "ref_kind": ref_kind,
            "layout_seed": layout_seed,
            "fixed_k": fixed_k,
            "s_factor": s_factor,
            "stage": st_name,
            **vals,
            "obj_js_common": (
                obj_js_init if st_name == "d_fh_wf_deff"
                else variant_js["deff_sb"] if st_name == "e_b1_deff_sb"
                else variant_js["control_1x"] if st_name == "e_b1_control_1x"
                else (variant_js["deff_sb"] - variant_js["control_1x"]) if st_name == "delta_deff_sb_minus_control_1x"
                else None
            ),
            "b_int_opt_log_only": (
                float(m_d["b_int"]) if st_name in ("b_native_unif", "c_fh_unif", "d_fh_wf_deff")
                else variant_b_int["deff_sb"] if st_name == "e_b1_deff_sb"
                else variant_b_int["control_1x"] if st_name == "e_b1_control_1x"
                else (variant_b_int["deff_sb"] - variant_b_int["control_1x"]) if st_name == "delta_deff_sb_minus_control_1x"
                else None
            ),
        }
        for st_name, vals in stages
    ]

    return {
        "case_id": case_id,
        "source_path": _rel_path(src_path),
        "source_sha256": src_sha,
        "source_info": src_info,
        "variant_rows": variant_rows,
        "decomp_rows": decomp_rows,
        "audits": audits,
    }


# ---------------------------------------------------------------------------
# Suite 2: RQ-OPT Term-Recalibration Ablation (exact 5-term Delta J_s)
# ---------------------------------------------------------------------------

def _run_opt_single_case(
    case_spec: tuple[str, str, str, str, int, int],
    out_dir_str: str,
    budget: int,
    seed1_layout_str: str | None = None,
    opt_configs_subset: tuple[dict[str, Any], ...] = OPT_CONFIGS,
) -> dict[str, Any]:
    case_id, dataset, method, ref_kind, layout_seed, sa_seed = case_spec
    out_dir = Path(out_dir_str)
    src_path, _ = _resolve_source_layout(
        dataset, method, layout_seed, out_dir, Path(seed1_layout_str) if seed1_layout_str else None
    )
    src_sha = _sha256_file(src_path)
    src_data = json.loads(src_path.read_text(encoding="utf-8-sig"))
    z_init = extract_layers(src_data)
    fixed_k = int(z_init.max()) + 1
    k_ref, refs = _load_dataset_refs(BENCH_DIR, dataset)
    delta_ref = float(refs["delta_ref"])
    h_ref = float(refs["H_ref"])
    target_h = float(refs[ref_kind])
    sc = compute_s_factor(fixed_k, target_h, delta_ref)
    s_factor = float(sc["s_factor"])
    delta_eff = float(sc["delta_eff"])
    exp_h_phys = float(sc["expected_total_height_phys"])

    pre_overlaps = extract_overlaps_strtree(src_data)
    problem = prepare_problem(src_data, reg=DEFAULT_REG, overlaps=pre_overlaps)
    lib_path = DEFAULT_SEARCH_LIBRARY if DEFAULT_SEARCH_LIBRARY.is_file() else None

    # Precompute fast crossing tables once per elevation
    xt_35 = _compute_crossing_table_fast(src_data, fixed_k, delta_eff, w_vis=DEFAULT_W_VIS, elevation=35.0)
    xt_18: dict[str, Any] | None = None
    xt_dual: dict[str, Any] | None = None
    dual_elev_error: str | None = None
    try:
        xt_18 = _compute_crossing_table_fast(src_data, fixed_k, delta_eff, w_vis=DEFAULT_W_VIS, elevation=18.0)
        xt_dual = merge_crossing_tables(xt_35, xt_18)
    except Exception as exc:
        dual_elev_error = f"{type(exc).__name__}: {exc}"

    _, wf_post, m_post, audit_post = _build_wf_eval(
        src_data, z_init,
        delta_ref=delta_ref, delta_eff=delta_eff, s_factor=s_factor,
        h_ref=h_ref, exp_h_phys=exp_h_phys, fixed_k=fixed_k,
        height_mode="normalized_fh_wf_deff", crossing_table=xt_35,
    )

    rows: list[dict[str, Any]] = []
    audits: list[dict[str, Any]] = [{"case_id": case_id, "config": "posthoc_wf", **audit_post}]
    layouts_dir = out_dir / "layouts" / "opt" / case_id
    layouts_dir.mkdir(parents=True, exist_ok=True)

    for cfg_spec in opt_configs_subset:
        name = cfg_spec["name"]
        is_dual = bool(cfg_spec["dual_elev"])
        gamma_eff = float(DEFAULT_GAMMA * s_factor) if cfg_spec["gamma_scale_s"] else float(DEFAULT_GAMMA)
        lambda_c = float(cfg_spec["lambda_c"])
        eta = float(cfg_spec["eta"])

        if is_dual and (xt_dual is None or dual_elev_error is not None):
            rows.append({
                "case_id": case_id,
                "dataset": dataset,
                "method": method,
                "ref_kind": ref_kind,
                "layout_seed": layout_seed,
                "sa_seed": sa_seed,
                "config_name": name,
                "status": "skipped",
                "error": dual_elev_error or "dual_elev crossing table unavailable",
            })
            continue

        t0 = time.perf_counter()
        try:
            canopy_w_prim = 0.5 * lambda_c if is_dual else lambda_c
            canopy_w_sec = 0.5 * lambda_c if is_dual else 0.0
            cfg_obj = Config(
                method="anneal",
                objective="hybrid",
                alpha=DEFAULT_ALPHA,
                gamma=gamma_eff,
                seed=sa_seed,
                reg=DEFAULT_REG,
                max_iterations=int(budget),
                layer_cap=fixed_k,
                optimize_free_edges=None,
                penetration_mode="inclusive",
                proj_weight=0.0,
                proj_mode="4dir",
                canopy_weight=canopy_w_prim,
                canopy_mu=DEFAULT_MU,
                canopy_eta=eta,
                z_step_ratio=delta_eff,
                guided_prob=DEFAULT_P_DEF,
                z_align=False,
            )
            obj = RecalibratedObjective(
                problem,
                cfg_obj,
                pillar_scale=s_factor,
                proj_cap=fixed_k,
                canopy_cap=fixed_k,
                native_library=lib_path,
                secondary_elevation=18.0 if is_dual else None,
                secondary_canopy_weight=canopy_w_sec,
            )
            if is_dual:
                # 0.5 * lambda_x on (T_35 + T_18) == 0.5 * Xi_35 + 0.5 * Xi_18 exactly
                inject_crossing_table_into_objective(obj, xt_dual, 0.5 * DEFAULT_LAMBDA_X)
            else:
                inject_crossing_table_into_objective(obj, xt_35, DEFAULT_LAMBDA_X)

            d_init = obj.decompose(z_init)
            if d_init["decomp_error"] > 1e-9:
                raise RuntimeError(f"Initial 5-term decomposition error {d_init['decomp_error']:.3e} > 1e-9")

            z_reopt, sa_stats = solve_recal_fixed_k_sa(
                obj, z_init, budget=budget, seed=sa_seed, temp_mode="heuristic", target_acc=0.20, sample_every=250,
            )
            d_reopt = obj.decompose(z_reopt)
            if d_reopt["decomp_error"] > 1e-9:
                raise RuntimeError(f"Final 5-term decomposition error {d_reopt['decomp_error']:.3e} > 1e-9")

            d_pillar = d_reopt["t_pillar"] - d_init["t_pillar"]
            d_quad = d_reopt["t_quad"] - d_init["t_quad"]
            d_pen = d_reopt["t_pen"] - d_init["t_pen"]
            d_canopy = d_reopt["t_canopy"] - d_init["t_canopy"]
            d_xing = d_reopt["t_xing"] - d_init["t_xing"]
            d_total_sum = d_pillar + d_quad + d_pen + d_canopy + d_xing
            d_total_exact = float(d_reopt["exact_value"] - d_init["exact_value"])
            delta_decomp_err = abs(d_total_sum - d_total_exact)
            if delta_decomp_err > 1e-9:
                raise RuntimeError(f"Delta 5-term decomposition error {delta_decomp_err:.3e} > 1e-9")

            _, wf_r, m_r, audit_r = _build_wf_eval(
                src_data, z_reopt,
                delta_ref=delta_ref, delta_eff=delta_eff, s_factor=s_factor,
                h_ref=h_ref, exp_h_phys=exp_h_phys, fixed_k=fixed_k,
                height_mode=f"opt_{name}_wf_deff", crossing_table=xt_35,
            )
            audits.append({"case_id": case_id, "config": name, **audit_r})

            out_json = layouts_dir / f"{name}_seed{sa_seed}.json"
            _save_reopt_layout(
                out_json, src_data, problem, z_reopt, wf_r, audit_r,
                height_mode=f"opt_{name}_wf_deff",
                meta={
                    "config_name": name, "dataset": dataset, "method": method, "ref_kind": ref_kind,
                    "layout_seed": layout_seed, "sa_seed": sa_seed, "k_ref": k_ref, "fixed_k": fixed_k,
                    "s_factor": s_factor, "delta_ref": delta_ref, "delta_eff": delta_eff,
                    "alpha": DEFAULT_ALPHA, "gamma_eff": gamma_eff, "lambda_c": lambda_c,
                    "lambda_x": DEFAULT_LAMBDA_X, "eta": eta, "dual_elev": is_dual,
                    "decomp_init": d_init, "decomp_reopt": d_reopt, "delta_decomp_err": delta_decomp_err,
                },
                sa_stats=sa_stats,
            )
            elapsed = time.perf_counter() - t0
            rows.append({
                "case_id": case_id,
                "dataset": dataset,
                "method": method,
                "ref_kind": ref_kind,
                "layout_seed": layout_seed,
                "sa_seed": sa_seed,
                "config_name": name,
                "status": "ok",
                "error": "",
                "fixed_k": fixed_k,
                "used_layers": int(len(np.unique(z_reopt))),
                "s_factor": s_factor,
                "delta_eff": delta_eff,
                "budget": budget,
                "alpha": DEFAULT_ALPHA,
                "gamma_eff": gamma_eff,
                "lambda_c": lambda_c,
                "lambda_x": DEFAULT_LAMBDA_X,
                "eta": eta,
                "dual_elev": is_dual,
                "t0": float(sa_stats["start_temperature"]),
                "js_init": float(d_init["exact_value"]),
                "js_reopt": float(d_reopt["exact_value"]),
                "delta_js": d_total_exact,
                "term_init_sBint": float(d_init["t_pillar"]),
                "term_init_alphaF": float(d_init["t_quad"]),
                "term_init_gammaP": float(d_init["t_pen"]),
                "term_init_lamCOmega": float(d_init["t_canopy"]),
                "term_init_lamXXi": float(d_init["t_xing"]),
                "delta_sBint": float(d_pillar),
                "delta_alphaF": float(d_quad),
                "delta_gammaP": float(d_pen),
                "delta_lamCOmega": float(d_canopy),
                "delta_lamXXi": float(d_xing),
                "decomp_error_init": float(d_init["decomp_error"]),
                "decomp_error_reopt": float(d_reopt["decomp_error"]),
                "decomp_error_delta": float(delta_decomp_err),
                "b_int_init": float(m_post["b_int"]),
                "b_int_reopt": float(m_r["b_int"]),
                "delta_b_int": float(m_r["b_int"] - m_post["b_int"]),
                "s_b_int_reduction": float(s_factor * (m_post["b_int"] - m_r["b_int"])),
                "pz_init": int(m_post["penetration_inclusive"]),
                "pz_reopt": int(m_r["penetration_inclusive"]),
                "delta_pz": int(m_r["penetration_inclusive"] - m_post["penetration_inclusive"]),
                "pz_regressed": bool(m_r["penetration_inclusive"] > m_post["penetration_inclusive"]),
                **_extract_vis_fields(m_post, "posthoc"),
                **_extract_vis_fields(m_r, "reopt"),
                "delta_mvar_35": float(m_r["mvar_35"] - m_post["mvar_35"]),
                "delta_mvar_18": float(m_r["mvar_18"] - m_post["mvar_18"]),
                "delta_cvr80_35": float(m_r["cvr80_35"] - m_post["cvr80_35"]),
                "delta_sop50_35": int(m_r["sop50_35"] - m_post["sop50_35"]),
                "delta_x25d": float(m_r["x25d"] - m_post["x25d"]),
                "delta_mvar_020h_min": (
                    float(_metric_get(m_r, "mvar_band_020h_min") - _metric_get(m_post, "mvar_band_020h_min"))
                    if _metric_get(m_r, "mvar_band_020h_min") is not None and _metric_get(m_post, "mvar_band_020h_min") is not None
                    else None
                ),
                "delta_mvar_020h_weighted": (
                    float(_metric_get(m_r, "mvar_band_020h_weighted") - _metric_get(m_post, "mvar_band_020h_weighted"))
                    if _metric_get(m_r, "mvar_band_020h_weighted") is not None and _metric_get(m_post, "mvar_band_020h_weighted") is not None
                    else None
                ),
                "kkt_u_max": float(wf_r["kkt_u"]["max_residual"]),
                "kkt_dh_max": float(wf_r["kkt_dh"]["max_residual"]),
                "invariant_4p_passed": bool(audit_r["passed"]),
                "sa_seconds": float(sa_stats["sa_seconds"]),
                "elapsed_seconds": elapsed,
                "layout_json_path": _rel_path(out_json),
            })
        except Exception as exc:
            if is_dual:
                rows.append({
                    "case_id": case_id,
                    "dataset": dataset,
                    "method": method,
                    "ref_kind": ref_kind,
                    "layout_seed": layout_seed,
                    "sa_seed": sa_seed,
                    "config_name": name,
                    "status": "skipped",
                    "error": f"{type(exc).__name__}: {exc}",
                })
            else:
                raise

    return {
        "case_id": case_id,
        "source_path": _rel_path(src_path),
        "source_sha256": src_sha,
        "rows": rows,
        "audits": audits,
    }


# ---------------------------------------------------------------------------
# Suite 3: RQ-SA Adaptive T0 + Operator Rebalance + Trajectory Diagnostics
# ---------------------------------------------------------------------------

def _flatten_op_stats(stats: dict[str, Any], prefix: str) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for op, d in stats.items():
        att = int(d["attempted"])
        ev = int(d["evaluated"])
        acc = int(d["accepted"])
        rej = int(d["empty_rejects"])
        imp = int(d["improvements"])
        out[f"{prefix}_{op}_att"] = att
        out[f"{prefix}_{op}_eval"] = ev
        out[f"{prefix}_{op}_acc"] = acc
        out[f"{prefix}_{op}_rej"] = rej
        out[f"{prefix}_{op}_imp"] = imp
        out[f"{prefix}_{op}_acc_rate"] = float(acc / ev) if ev > 0 else 0.0
    return out


def _run_sa_single_case(
    case_spec: tuple[str, str, str, str, int, int],
    out_dir_str: str,
    configs_subset: tuple[dict[str, Any], ...],
) -> dict[str, Any]:
    case_id, dataset, method, ref_kind, layout_seed, sa_seed = case_spec
    out_dir = Path(out_dir_str)
    src_path, _ = _resolve_source_layout(dataset, method, layout_seed, out_dir)
    src_sha = _sha256_file(src_path)
    src_data = json.loads(src_path.read_text(encoding="utf-8-sig"))
    z_init = extract_layers(src_data)
    fixed_k = int(z_init.max()) + 1
    k_ref, refs = _load_dataset_refs(BENCH_DIR, dataset)
    delta_ref = float(refs["delta_ref"])
    h_ref = float(refs["H_ref"])
    target_h = float(refs[ref_kind])
    sc = compute_s_factor(fixed_k, target_h, delta_ref)
    s_factor = float(sc["s_factor"])
    delta_eff = float(sc["delta_eff"])
    exp_h_phys = float(sc["expected_total_height_phys"])

    pre_t0 = time.perf_counter()
    pre_overlaps = extract_overlaps_strtree(src_data)
    problem = prepare_problem(src_data, reg=DEFAULT_REG, overlaps=pre_overlaps)
    lib_path = DEFAULT_SEARCH_LIBRARY if DEFAULT_SEARCH_LIBRARY.is_file() else None
    xt_deff = _compute_crossing_table_fast(src_data, fixed_k, delta_eff, w_vis=DEFAULT_W_VIS)
    preproc_sec = time.perf_counter() - pre_t0

    _, wf_post, m_post, _ = _build_wf_eval(
        src_data, z_init,
        delta_ref=delta_ref, delta_eff=delta_eff, s_factor=s_factor,
        h_ref=h_ref, exp_h_phys=exp_h_phys, fixed_k=fixed_k,
        height_mode="normalized_fh_wf_deff", crossing_table=xt_deff,
    )

    rows: list[dict[str, Any]] = []
    trajectories: dict[str, Any] = {}
    audits: list[dict[str, Any]] = []
    layouts_dir = out_dir / "layouts" / "sa" / case_id
    layouts_dir.mkdir(parents=True, exist_ok=True)

    for cfg_spec in configs_subset:
        name = cfg_spec["name"]
        budget = int(cfg_spec["budget"])
        temp_mode = str(cfg_spec["temp_mode"])
        target_acc = float(cfg_spec["target_acc"])
        move_weights = cfg_spec["move_weights"]
        p_def = float(cfg_spec["p_def"])

        t0 = time.perf_counter()
        cfg_obj = Config(
            method="anneal",
            objective="hybrid",
            alpha=DEFAULT_ALPHA,
            gamma=DEFAULT_GAMMA,
            seed=sa_seed,
            reg=DEFAULT_REG,
            max_iterations=budget,
            layer_cap=fixed_k,
            optimize_free_edges=None,
            penetration_mode="inclusive",
            proj_weight=0.0,
            proj_mode="4dir",
            canopy_weight=DEFAULT_LAMBDA_C,
            canopy_mu=DEFAULT_MU,
            canopy_eta=DEFAULT_ETA,
            z_step_ratio=delta_eff,
            guided_prob=p_def,
            move_weights=move_weights,
            z_align=False,
        )
        obj = RecalibratedObjective(
            problem, cfg_obj, pillar_scale=s_factor, proj_cap=fixed_k, canopy_cap=fixed_k, native_library=lib_path,
        )
        inject_crossing_table_into_objective(obj, xt_deff, DEFAULT_LAMBDA_X)

        z_reopt, sa_stats = solve_recal_fixed_k_sa(
            obj,
            z_init,
            budget=budget,
            seed=sa_seed,
            temp_mode=temp_mode,
            target_acc=target_acc,
            sample_every=250,
        )
        eval_t0 = time.perf_counter()
        _, wf_r, m_r, audit_r = _build_wf_eval(
            src_data, z_reopt,
            delta_ref=delta_ref, delta_eff=delta_eff, s_factor=s_factor,
            h_ref=h_ref, exp_h_phys=exp_h_phys, fixed_k=fixed_k,
            height_mode=f"sa_{name}_wf_deff", crossing_table=xt_deff,
        )
        eval_sec = time.perf_counter() - eval_t0
        elapsed = time.perf_counter() - t0
        audits.append({"case_id": case_id, "config": name, **audit_r})

        out_json = layouts_dir / f"{name}_seed{sa_seed}.json"
        _save_reopt_layout(
            out_json, src_data, problem, z_reopt, wf_r, audit_r,
            height_mode=f"sa_{name}_wf_deff",
            meta={
                "config_name": name, "dataset": dataset, "method": method, "ref_kind": ref_kind,
                "k_ref": k_ref, "fixed_k": fixed_k, "s_factor": s_factor, "delta_eff": delta_eff,
                "temp_mode": temp_mode, "target_acc": target_acc, "p_def": p_def,
                "move_weights": list(cfg_obj.resolved_move_weights), "budget": budget,
            },
            sa_stats=sa_stats,
        )
        calib = sa_stats["temp_calibration"]
        row = {
            "case_id": case_id,
            "dataset": dataset,
            "method": method,
            "ref_kind": ref_kind,
            "layout_seed": layout_seed,
            "sa_seed": sa_seed,
            "config_name": name,
            "temp_mode": temp_mode,
            "target_acc": target_acc,
            "p_def": p_def,
            "move_weights": "/".join(str(x) for x in cfg_obj.resolved_move_weights),
            "budget": budget,
            "fixed_k": fixed_k,
            "used_layers": sa_stats["used_layers"],
            "s_factor": s_factor,
            "delta_eff": delta_eff,
            "t0": float(sa_stats["start_temperature"]),
            "calib_n_pos": calib.get("n_pos"),
            "calib_pos_delta_median": calib.get("pos_delta_median"),
            "calib_pos_delta_p90": calib.get("pos_delta_p90"),
            "calib_emp_uphill_acc": calib.get("empirical_uphill_acc_at_t0"),
            "init_value": float(sa_stats["init_value"]),
            "final_value": float(sa_stats["final_value"]),
            "delta_obj_js": float(sa_stats["final_value"] - sa_stats["init_value"]),
            "imp_total": int(sa_stats["imp_total"]),
            "imp_0_4k": int(sa_stats["imp_0_4k"]),
            "imp_4k_6k": int(sa_stats["imp_4k_6k"]),
            "imp_6k_8k": int(sa_stats["imp_6k_8k"]),
            "imp_8k_16k": int(sa_stats["imp_8k_16k"]),
            "first_imp_iter": int(sa_stats["first_imp_iter"]),
            "last_imp": int(sa_stats["last_imp"]),
            "empty_layer_rejects": int(sa_stats["empty_layer_rejects"]),
            **_flatten_op_stats(sa_stats["moves"], "mv"),
            **_flatten_op_stats(sa_stats["guided_moves"], "gd"),
            "delta_b_int": float(m_r["b_int"] - m_post["b_int"]),
            "delta_pz": int(m_r["penetration_inclusive"] - m_post["penetration_inclusive"]),
            **_extract_vis_fields(m_r, "reopt"),
            "delta_mvar_35": float(m_r["mvar_35"] - m_post["mvar_35"]),
            "delta_mvar_18": float(m_r["mvar_18"] - m_post["mvar_18"]),
            "delta_cvr80_35": float(m_r["cvr80_35"] - m_post["cvr80_35"]),
            "delta_sop50_35": int(m_r["sop50_35"] - m_post["sop50_35"]),
            "delta_x25d": float(m_r["x25d"] - m_post["x25d"]),
            "kkt_u_max": float(wf_r["kkt_u"]["max_residual"]),
            "invariant_4p_passed": bool(audit_r["passed"]),
            "xing_table_seconds": float(xt_deff["elapsed_seconds"]),
            "preproc_seconds": preproc_sec,
            "sa_seconds": float(sa_stats["sa_seconds"]),
            "eval_seconds": eval_sec,
            "elapsed_seconds": elapsed,
            "layout_json_path": _rel_path(out_json),
        }
        rows.append(row)
        trajectories[f"{case_id}__{name}"] = {
            "case_id": case_id,
            "dataset": dataset,
            "method": method,
            "ref_kind": ref_kind,
            "config_name": name,
            "budget": budget,
            "t0": float(sa_stats["start_temperature"]),
            "temp_calibration": calib,
            "init_value": float(sa_stats["init_value"]),
            "final_value": float(sa_stats["final_value"]),
            "imp_0_4k": int(sa_stats["imp_0_4k"]),
            "imp_6k_8k": int(sa_stats["imp_6k_8k"]),
            "imp_8k_16k": int(sa_stats["imp_8k_16k"]),
            "last_imp": int(sa_stats["last_imp"]),
            "curve": sa_stats["curve"],
            "moves": sa_stats["moves"],
            "guided_moves": sa_stats["guided_moves"],
        }

    return {
        "case_id": case_id,
        "source_path": _rel_path(src_path),
        "source_sha256": src_sha,
        "xing_table_seconds": float(xt_deff["elapsed_seconds"]),
        "rows": rows,
        "trajectories": trajectories,
        "audits": audits,
    }


def _union_columns(rows: list[dict[str, Any]]) -> tuple[str, ...]:
    seen: list[str] = []
    seen_set: set[str] = set()
    for r in rows:
        for k in r.keys():
            if k not in seen_set:
                seen_set.add(k)
                seen.append(k)
    return tuple(seen)


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run Phase B RQ-OPT and RQ-SA suites for visnotes_fixed_height_gap_03."
    )
    parser.add_argument(
        "--suites",
        nargs="+",
        choices=("control_1x", "opt", "sa"),
        default=["control_1x", "opt", "sa"],
    )
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--budget", type=int, default=DEFAULT_BUDGET)
    parser.add_argument("--max-workers", type=int, default=3)
    parser.add_argument(
        "--skip-tvcg-extra",
        action="store_true",
        help="Skip e_adapt_t0_warm_rebal on dblp_tvcg_2013_2020 to keep wall time tight.",
    )
    parser.add_argument(
        "--seed1-layout",
        type=Path,
        default=TPAMI_SEED3_REGEN_DEFAULT,
        help="Path to shared regenerated median dblp_tpami_2020/proposed_free_seed3.json (#613).",
    )
    parser.add_argument(
        "--skip-seed1",
        action="store_true",
        help="Skip non-seed0 median case (e.g. for running seed0 first).",
    )
    parser.add_argument(
        "--only-median",
        action="store_true",
        help="Run only the non-seed0 median case (dblp_tpami_2020 proposed_free seed3 K=38).",
    )
    parser.add_argument(
        "--opt-configs",
        nargs="+",
        default=None,
        help="Optional subset of OPT_CONFIGS names (e.g. dual_elev).",
    )
    parser.add_argument(
        "--tag",
        type=str,
        default="",
        help="Optional filename suffix (unused when empty; keeps partial runs cleanly separated).",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    started_utc = datetime.now(timezone.utc).isoformat()
    t0 = time.perf_counter()
    args = _parse_args(argv)
    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    bench_prov = _verify_bench_manifest(BENCH_DIR)

    seed1_layout_path = args.seed1_layout.resolve() if args.seed1_layout else None
    inputs_meta: dict[str, str] = {}
    seed1_info: dict[str, Any] | None = None
    if (not args.skip_seed1) and any(s in args.suites for s in ("control_1x", "opt")):
        seed1_info = ensure_tpami_median_layout(out_dir, median_layout=seed1_layout_path)

    def _keep_case(c: tuple[str, str, str, str, int, int]) -> bool:
        if args.only_median:
            return c[4] != 0
        if args.skip_seed1:
            return c[4] == 0
        return True

    ctrl_cases = tuple(c for c in CONTROL_1X_CASES if _keep_case(c))
    opt_cases = tuple(c for c in OPT_CASES if _keep_case(c))
    sfx = f"_{args.tag}" if args.tag else ""

    manifest_sections: dict[str, Any] = {}
    all_audits: list[dict[str, Any]] = []
    max_workers = max(1, int(args.max_workers))

    # Helper running tasks in-process when max_workers == 1 (minimal RAM on 8GB hosts).
    def _run_tasks(tasks: list[tuple[str, Any, tuple[Any, ...]]]):
        if max_workers <= 1:
            for _label, fn, fargs in tasks:
                yield fn(*fargs)
        else:
            with ProcessPoolExecutor(max_workers=max_workers) as pool:
                futs = [pool.submit(fn, *fargs) for _label, fn, fargs in tasks]
                for fut in as_completed(futs):
                    yield fut.result()

    # --- Suite 1: control_1x + 3-decomposition ---
    if "control_1x" in args.suites:
        st0 = time.perf_counter()
        print(f"[suite:control_1x] launching {len(ctrl_cases)} cases (workers={max_workers})", flush=True)
        ctrl_rows: list[dict[str, Any]] = []
        decomp_rows: list[dict[str, Any]] = []
        tasks = [
            (
                spec[0],
                _run_control_1x_single_case,
                (spec, str(out_dir), int(args.budget), str(seed1_layout_path) if seed1_layout_path else None),
            )
            for spec in ctrl_cases
        ]
        order_map = {s[0]: i for i, s in enumerate(CONTROL_1X_CASES)}
        for res in _run_tasks(tasks):
            inputs_meta[res["source_path"]] = res["source_sha256"]
            ctrl_rows.extend(res["variant_rows"])
            decomp_rows.extend(res["decomp_rows"])
            all_audits.extend(res["audits"])
            ctrl_rows.sort(key=lambda r: (order_map[r["case_id"]], 0 if r["variant"] == "deff_sb" else 1))
            decomp_rows.sort(key=lambda r: order_map[r["case_id"]])
            _atomic_write_csv(out_dir / f"control_1x_comparison{sfx}.csv", _union_columns(ctrl_rows), ctrl_rows)
            _atomic_write_csv(out_dir / f"control_1x_3decomp{sfx}.csv", _union_columns(decomp_rows), decomp_rows)
            print(
                f"[suite:control_1x] done {res['case_id']} "
                + " | ".join(
                    f"{r['variant']}: dMVAR35={r['delta_mvar_35_wf']:+.4f} dObj={r['delta_obj_js_common']:+.2f} "
                    f"pass={r['invariant_4p_passed']} t={r['elapsed_seconds']:.1f}s"
                    for r in res["variant_rows"]
                ),
                flush=True,
            )
        manifest_sections["control_1x"] = {
            "elapsed_seconds": time.perf_counter() - st0,
            "n_rows": len(ctrl_rows),
            "n_decomp_rows": len(decomp_rows),
        }

    selected_opt_configs = (
        tuple(c for c in OPT_CONFIGS if c["name"] in set(args.opt_configs))
        if args.opt_configs
        else OPT_CONFIGS
    )
    if args.opt_configs and not selected_opt_configs:
        raise ValueError(f"No matching OPT_CONFIGS for {args.opt_configs}")

    # --- Suite 2: RQ-OPT term-recalibration ablation ---
    if "opt" in args.suites:
        st0 = time.perf_counter()
        print(f"[suite:opt] launching {len(opt_cases)} cases x {len(selected_opt_configs)} configs (workers={max_workers})", flush=True)
        opt_rows: list[dict[str, Any]] = []
        tasks = [
            (
                spec[0],
                _run_opt_single_case,
                (spec, str(out_dir), int(args.budget), str(seed1_layout_path) if seed1_layout_path else None, selected_opt_configs),
            )
            for spec in opt_cases
        ]
        order_map = {s[0]: i for i, s in enumerate(OPT_CASES)}
        cfg_map = {c["name"]: i for i, c in enumerate(OPT_CONFIGS)}
        for res in _run_tasks(tasks):
            inputs_meta[res["source_path"]] = res["source_sha256"]
            opt_rows.extend(res["rows"])
            all_audits.extend(res["audits"])
            opt_rows.sort(key=lambda r: (order_map[r["case_id"]], cfg_map[r["config_name"]]))
            _atomic_write_csv(out_dir / f"opt_recalibration{sfx}.csv", _union_columns(opt_rows), opt_rows)
            ok_str = " | ".join(
                f"{r['config_name']}:{r['status']}"
                + (
                    f"(dM35={r['delta_mvar_35']:+.4f},dP={r['delta_pz']:+d},err={r['decomp_error_delta']:.1e})"
                    if r["status"] == "ok"
                    else f"({r.get('error','')})"
                )
                for r in res["rows"]
            )
            print(f"[suite:opt] done {res['case_id']}: {ok_str}", flush=True)
        manifest_sections["opt"] = {
            "elapsed_seconds": time.perf_counter() - st0,
            "n_rows": len(opt_rows),
            "n_ok": sum(1 for r in opt_rows if r.get("status") == "ok"),
            "n_skipped": sum(1 for r in opt_rows if r.get("status") == "skipped"),
        }

    # --- Suite 3: RQ-SA adaptive T0 + operator rebalance + trajectories ---
    if "sa" in args.suites:
        st0 = time.perf_counter()
        print(f"[suite:sa] launching {len(SA_CASES)} cases (workers={max_workers})", flush=True)
        sa_rows: list[dict[str, Any]] = []
        sa_traj: dict[str, Any] = {}
        tasks = []
        for spec in SA_CASES:
            if args.skip_tvcg_extra and spec[1] == "dblp_tvcg_2013_2020":
                cfgs = tuple(c for c in SA_CONFIGS if c["name"] != "e_adapt_t0_warm_rebal")
            else:
                cfgs = SA_CONFIGS
            tasks.append((spec[0], _run_sa_single_case, (spec, str(out_dir), cfgs)))
        order_map = {s[0]: i for i, s in enumerate(SA_CASES)}
        cfg_map = {c["name"]: i for i, c in enumerate(SA_CONFIGS)}
        for res in _run_tasks(tasks):
            inputs_meta[res["source_path"]] = res["source_sha256"]
            sa_rows.extend(res["rows"])
            sa_traj.update(res["trajectories"])
            all_audits.extend(res["audits"])
            sa_rows.sort(key=lambda r: (order_map[r["case_id"]], cfg_map[r["config_name"]]))
            _atomic_write_csv(out_dir / f"sa_ablation{sfx}.csv", _union_columns(sa_rows), sa_rows)
            _atomic_write_text(
                out_dir / f"sa_trajectories{sfx}.json",
                json.dumps(
                    {
                        "experiment_id": EXPERIMENT_ID,
                        "sample_every": 250,
                        "trajectories": sa_traj,
                    },
                    ensure_ascii=False,
                    indent=2,
                ),
            )
            summary_str = " | ".join(
                f"{r['config_name']}(T0={r['t0']:.2f},i0_4k={r['imp_0_4k']},last={r['last_imp']},dObj={r['delta_obj_js']:+.1f},sa={r['sa_seconds']:.1f}s)"
                for r in res["rows"]
            )
            print(f"[suite:sa] done {res['case_id']} xt={res['xing_table_seconds']:.2f}s: {summary_str}", flush=True)
        manifest_sections["sa"] = {
            "elapsed_seconds": time.perf_counter() - st0,
            "n_rows": len(sa_rows),
            "n_trajectories": len(sa_traj),
        }

    n_pass = sum(1 for a in all_audits if a.get("passed"))
    n_fail = len(all_audits) - n_pass
    manifest = {
        "experiment_id": EXPERIMENT_ID,
        "phase": "phase_b_opt_sa",
        "started_utc": started_utc,
        "finished_utc": datetime.now(timezone.utc).isoformat(),
        "total_elapsed_seconds": time.perf_counter() - t0,
        "suites_run": list(args.suites),
        "sections": manifest_sections,
        "source_benchmark": bench_prov,
        "seed1_input_info": (
            {k: (_rel_path(v) if isinstance(v, Path) else v) for k, v in seed1_info.items()}
            if seed1_info is not None
            else None
        ),
        "inputs_sha256": inputs_meta,
        **_git_info(),
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "cpu_count": os.cpu_count(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "shapely": shapely.__version__,
            "geos": shapely.geos_version_string,
            "thread_limits": THREAD_LIMITS,
            "max_workers": max_workers,
        },
        "command": sys.argv,
        "parameters": {
            "budget": int(args.budget),
            "alpha": DEFAULT_ALPHA,
            "gamma_base": DEFAULT_GAMMA,
            "lambda_c_base": DEFAULT_LAMBDA_C,
            "lambda_x": DEFAULT_LAMBDA_X,
            "mu": DEFAULT_MU,
            "eta_base": DEFAULT_ETA,
            "p_def_base": DEFAULT_P_DEF,
            "default_move_weights": dict(DEFAULT_MOVE_WEIGHTS),
            "rebal_move_weights": list(REBAL_MOVE_WEIGHTS),
            "rebal_p_def": REBAL_P_DEF,
            "opt_configs": list(OPT_CONFIGS),
            "sa_configs": [
                {**c, "move_weights": list(c["move_weights"]) if c["move_weights"] is not None else None}
                for c in SA_CONFIGS
            ],
            "skip_tvcg_extra": bool(args.skip_tvcg_extra),
        },
        "audit_summary": {
            "total_checked": len(all_audits),
            "total_passed": n_pass,
            "total_failed": n_fail,
        },
    }
    _atomic_write_text(out_dir / "manifest.json", json.dumps(manifest, ensure_ascii=False, indent=2))
    _atomic_write_text(
        out_dir / "audit.json",
        json.dumps(
            {
                "experiment_id": EXPERIMENT_ID,
                "total_checked": len(all_audits),
                "total_passed": n_pass,
                "total_failed": n_fail,
                "records": all_audits,
            },
            ensure_ascii=False,
            indent=2,
        ),
    )
    print(
        f"[opt_sa] COMPLETE suites={args.suites} checked={len(all_audits)} "
        f"passed={n_pass} failed={n_fail} elapsed={manifest['total_elapsed_seconds']:.2f}s",
        flush=True,
    )
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
