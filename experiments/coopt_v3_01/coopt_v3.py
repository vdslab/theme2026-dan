#!/usr/bin/env python3
"""Stage 2 Phase 2: Scale-Fair & Topology-Aware 2.5D Co-Optimization (`Co-Opt v3`).

Integrates the three Stage 2 pillars into a single alternating optimization pipeline:
  1. Adaptive initialization (`diagnose_regime_and_gate` + `multilevel_init_v2`):
     preserves input XY on sparse/quasi-planar R1 inputs (`skip_keep_input`),
     eliminates `target_span=core_span` absolute squeezing, and uses Core-Aware
     Packing + sublinear target radii for R2-R4.
  2. Outer alternating 2.5D loop with wall-clock budget & convergence control:
       - Global escape phase: `layer_aware_stress_majorization` (Gansner GD 2004
         lifted to bipartite vertices + face-centers) to escape giant-face
         enclosure and topological local minima.
       - Local Scale-Fair C++17 L-BFGS phase: ABI v2 `native/coopt_25d.py` with
         symmetric log-area preservation (`w_area_log > 0`), one-sided minimum
         visible-area barrier (`w_area_barrier > 0`, `area_barrier_frac = 0.25`),
         `scale_fair_mode = 1`, and sublinear area targets
         (`compute_sublinear_area_targets(..., beta=0.30)`) coupled to the
         `scale_fair_metrics` visibility floor
         `max(1e-5, 0.25 * ref_p10_area_norm)`.
       - Z-layer assignment phase: C1 4-Dir C++ `compact_search` Z-SA
         (final stage `20,000` iterations, identical to `A1`/`B1`/`B0_fair`).
  3. Mandatory independent Shapely `STRtree` verification guaranteeing
     `same_layer_overlap_violations == 0`, `invalid_faces == 0`,
     `degenerate_faces == 0`, `pinched_faces == 0`, and 100% membership match.

All four ablations (`v3_no_stress`, `v3_no_area_energy`, `v3_no_multilevel_v2`,
`v3_no_r1_gate`) are first-class presets sharing the exact same evaluation and
verification path.
"""

from __future__ import annotations

import copy
from dataclasses import asdict, dataclass
import math
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np
from scipy.spatial import cKDTree

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import experiments.free_xy_coopt_01.coopt_v2 as _cv2
from experiments.free_xy_coopt_01.coopt_v2 import (
    _TopologyWeightCache,
    _all_faces_valid_fast,
    _build_data_from_xy,
    _compute_node_z_spans,
    _extract_overlaps_aligned,
    _fast_shape_stats_from_xy,
    _repair_any_invalid_faces,
    _run_z_warm_start_candidate,
    _solve_z_with_warm_start,
    compute_false_inclusions,
    resolve_native_library as resolve_compact_dll,
    verify_same_layer_zero_overlaps,
)
from experiments.free_xy_coopt_01.metrics_and_bounds import (
    _validate_payload_references,
    compute_area_tolerance,
    compute_coord_tolerance,
    evaluate_layout_unified,
    simple_ring_non_crossing,
)
from experiments.free_xy_coopt_01.multilevel_init import multilevel_initialize_xy
from experiments.coopt_v3_01.multilevel_init_v2 import (
    MultilevelV2Config,
    diagnose_regime_and_gate,
    multilevel_init_v2,
)
from experiments.coopt_v3_01.scale_fair_metrics import (
    DEFAULT_ABS_VISIBLE_AREA_FLOOR,
    DEFAULT_REF_P10_FLOOR_FACTOR,
    DEFAULT_SEARCH_TIME_BUDGET,
    DEFAULT_Z_MAX_ITERATIONS,
    _normalize_to_unit_diag,
    compute_scale_fair_metrics,
)
from experiments.coopt_v3_01.stress_majorization_25d import (
    StressMajorization25DConfig,
    fast_signed_area,
    is_valid_simple_face,
    layer_aware_stress_majorization,
)
from experiments.visnotes_ab_comparison_01.run_experiment import (
    independent_strtree_verify,
    make_c1_layer_config,
    strip_to_clean_input,
)
from native.coopt_25d import (
    COOPT_SCALE_FAIR,
    COOPT_SCALE_LEGACY,
    compute_sublinear_area_targets,
    dsatur_coloring_native,
    load_coopt_library,
    optimize_xy_coopt_25d,
)
from solve_layers_compact import Config as LayerConfig
from solve_polygon_layout import assert_preserved


@dataclass(frozen=True)
class CooptV3Config:
    """Configuration for `Co-Opt v3` (Scale-Fair & Topology-Aware 2.5D Co-Optimization)."""

    preset_id: str = "CoOpt_v3_ScaleFair"
    # Ablation switches
    enable_r1_gate: bool = True
    enable_multilevel_v2: bool = True
    enable_stress_majorization: bool = True
    enable_area_energy: bool = True
    # Scale-fair area & fill parameters
    beta_area: float = 0.30
    w_area_log: float = 3.2
    w_area_barrier: float = 28.0
    area_barrier_frac: float = 0.25
    scale_fair_mode: int = COOPT_SCALE_FAIR
    fill_target_lo: float = 0.0
    fill_target_hi: float = 2.05
    vis_floor_abs: float = DEFAULT_ABS_VISIBLE_AREA_FLOOR
    vis_floor_ref_p10_factor: float = DEFAULT_REF_P10_FLOOR_FACTOR
    vis_floor_override: float | None = None
    vis_floor_safety_mult: float = 1.22
    # L-BFGS / 2.5D energy parameters (passed to native coopt_25d_kernel)
    mu: float = 0.0
    free_init: bool = True
    outer_cycles: int = 3
    inner_steps: int = 75
    refresh_interval: int = 6
    w_pr: float = 1.5
    w_pa: float = 0.75
    w_conv: float = 2.5
    w_sep: float = 22.0
    w_fi: float = 16.0
    fi_pillar_boost: float = 2.5
    w_coh: float = 0.35
    w_proj: float = 4.5
    w_scale: float = 8.5
    w_edge2: float = 0.30
    sep_margin_frac: float = 0.09
    pen_margin_frac: float = 0.06
    proj_margin_frac: float = 0.03
    lse_tau_frac: float = 0.16
    step_scale: float = 0.32
    max_step_frac: float = 0.040
    max_disp_frac: float | None = None
    allow_starrize: bool = True
    strict_starrize_improve: bool = True
    optimizer_mode: str = "lbfgs"
    backend: str = "native"
    # Outer loop budgets & convergence
    solve_time_budget_large: float = 9.0
    inter_z_iters: int = 2500
    inter_z_budget: float = 0.45
    final_z_iters: int = DEFAULT_Z_MAX_ITERATIONS
    final_z_budget: float = DEFAULT_SEARCH_TIME_BUDGET
    early_stop_patience: int = 2
    seed: int = 0


V3_PRESETS: dict[str, CooptV3Config] = {
    "CoOpt_v3_ScaleFair": CooptV3Config(preset_id="CoOpt_v3_ScaleFair"),
    "v3_no_stress": CooptV3Config(
        preset_id="v3_no_stress",
        enable_stress_majorization=False,
    ),
    "v3_no_area_energy": CooptV3Config(
        preset_id="v3_no_area_energy",
        enable_area_energy=False,
        w_area_log=0.0,
        w_area_barrier=0.0,
        scale_fair_mode=COOPT_SCALE_LEGACY,
    ),
    "v3_no_multilevel_v2": CooptV3Config(
        preset_id="v3_no_multilevel_v2",
        enable_multilevel_v2=False,
    ),
    "v3_no_r1_gate": CooptV3Config(
        preset_id="v3_no_r1_gate",
        enable_r1_gate=False,
    ),
}


def get_v3_preset(name: str, **overrides: Any) -> CooptV3Config:
    if name not in V3_PRESETS:
        raise KeyError(f"Unknown Co-Opt v3 preset: {name!r}. Valid: {sorted(V3_PRESETS)}")
    base = V3_PRESETS[name]
    if not overrides:
        return base
    return CooptV3Config(**{**asdict(base), **overrides})


# ---------------------------------------------------------------------------
# Fast Geometry, Scale-Fair Area Target, and Non-Crossing Rescue Helpers
# ---------------------------------------------------------------------------

def _fast_face_areas_norm(xy: np.ndarray, members: list[np.ndarray], face_indices: list[int]) -> tuple[np.ndarray, float, float, float]:
    """Compute `(areas_norm_diag2, diag, fill, outlier_expansion_ratio)` quickly."""
    if len(xy) == 0 or not face_indices:
        return np.zeros(0, dtype=np.float64), 0.0, 0.0, 1.0
    lo = xy.min(axis=0)
    hi = xy.max(axis=0)
    w = float(hi[0] - lo[0])
    h = float(hi[1] - lo[1])
    diag = math.hypot(w, h)
    diag2 = max(diag * diag, 1e-18)
    bbox_area = max(w * h, 1e-18)
    span = max(w, h, 1e-12)
    q5x, q95x = (float(v) for v in np.percentile(xy[:, 0], [5.0, 95.0]))
    q5y, q95y = (float(v) for v in np.percentile(xy[:, 1], [5.0, 95.0]))
    core_span = max(q95x - q5x, q95y - q5y)
    out_exp = span / core_span if core_span > 1e-12 * max(span, 1.0) else 1.0

    px = xy[:, 0]
    py = xy[:, 1]
    areas = np.empty(len(face_indices), dtype=np.float64)
    for i, fi in enumerate(face_indices):
        idx = members[fi]
        fx = px[idx]
        fy = py[idx]
        areas[i] = 0.5 * abs(float(np.dot(fx[:-1], fy[1:]) - np.dot(fy[:-1], fx[1:]) + fx[-1] * fy[0] - fy[-1] * fx[0]))
    fill = float(areas.sum()) / bbox_area
    return areas / diag2, diag, fill, out_exp


def _compute_face_areas_raw(xy: np.ndarray, members: list[np.ndarray], face_indices: list[int]) -> np.ndarray:
    if not face_indices:
        return np.zeros(0, dtype=np.float64)
    px = xy[:, 0]
    py = xy[:, 1]
    out = np.empty(len(face_indices), dtype=np.float64)
    for i, fi in enumerate(face_indices):
        idx = members[fi]
        fx = px[idx]
        fy = py[idx]
        out[i] = 0.5 * abs(float(np.dot(fx[:-1], fy[1:]) - np.dot(fy[:-1], fx[1:]) + fx[-1] * fy[0] - fy[-1] * fx[0]))
    return out


def _compute_med_edge_and_rms(xy: np.ndarray, members: list[np.ndarray], face_indices: list[int]) -> tuple[float, float]:
    edge_lens: list[float] = []
    px = xy[:, 0]
    py = xy[:, 1]
    for fi in face_indices:
        idx = members[fi]
        fx = px[idx]
        fy = py[idx]
        el = np.hypot(fx[:-1] - fx[1:], fy[:-1] - fy[1:])
        nz = el[el > 1e-9]
        if len(nz):
            edge_lens.extend(nz.tolist())
        last = math.hypot(float(fx[-1] - fx[0]), float(fy[-1] - fy[0]))
        if last > 1e-9:
            edge_lens.append(last)
    med_edge = float(np.median(edge_lens)) if edge_lens else 0.05
    centered = xy - np.mean(xy, axis=0)
    rms = float(math.sqrt(max(float(np.mean(np.sum(centered * centered, axis=1))), 1e-12)))
    return med_edge, rms


def _build_scale_fair_area_targets(
    xy_norm: np.ndarray,
    members: list[np.ndarray],
    face_indices: list[int],
    *,
    regime: str,
    vis_floor: float,
    ref_med_area_norm: float,
    cfg: CooptV3Config,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute sublinear `area_target_per_face` and `min_face_areas` coupled to `vis_floor`."""
    m = len(face_indices)
    if m == 0:
        empty = np.zeros(0, dtype=np.float64)
        return empty, empty

    lo = xy_norm.min(axis=0)
    hi = xy_norm.max(axis=0)
    w = max(float(hi[0] - lo[0]), 1e-6)
    h = max(float(hi[1] - lo[1]), 1e-6)
    diag = math.hypot(w, h)
    diag2 = max(diag * diag, 1e-12)
    bbox_area = max(w * h, 1e-12)

    cur_areas = _compute_face_areas_raw(xy_norm, members, face_indices)
    ks = np.asarray([max(3, len(members[fi])) for fi in face_indices], dtype=np.float64)
    beta_use = 0.22 if regime == "R4" else float(cfg.beta_area)
    scale_factors = np.power(ks / 3.0, 2.0 * beta_use)

    # Minimum target area so `area_barrier_frac * target >= safety * vis_floor * diag^2`
    vis_floor_raw = float(vis_floor) * diag2
    barrier_frac = max(float(cfg.area_barrier_frac), 0.05)
    min_target_for_vis = (float(cfg.vis_floor_safety_mult) * vis_floor_raw) / barrier_frac

    cur_base = float(np.median(cur_areas / scale_factors))
    ref_base = float(ref_med_area_norm) * diag2 / max(float(np.median(scale_factors)), 1.0)

    if regime == "R1":
        targets = np.maximum(cur_areas, min_target_for_vis)
    elif regime == "R4":
        # Compact fill budget (~1.05) so giant faces slim down cleanly while staying well inside [0.8, 2.2]
        desired_fill = 1.05
        fill_cap_base = (desired_fill * bbox_area) / max(float(np.sum(scale_factors)), 1.0)
        base_area = max(min_target_for_vis, min(cur_base * 0.90, fill_cap_base))
        targets = compute_sublinear_area_targets(
            members, face_indices, base_area=max(base_area, 1e-12), beta=beta_use, ref_degree=3.0,
        )
        targets = np.maximum(targets, min_target_for_vis)
    elif regime == "R3":
        # Keep polygons clearly visible (`Viol == 0`) without excessive inflation
        desired_fill = 1.15
        fill_cap_base = (desired_fill * bbox_area) / max(float(np.sum(scale_factors)), 1.0)
        base_area = max(min_target_for_vis, min(max(cur_base, 0.55 * ref_base), fill_cap_base))
        targets = compute_sublinear_area_targets(
            members, face_indices, base_area=max(base_area, 1e-12), beta=cfg.beta_area, ref_degree=3.0,
        )
        targets = np.maximum(targets, min_target_for_vis)
    else:
        desired_fill = 1.20
        fill_cap_base = (desired_fill * bbox_area) / max(float(np.sum(scale_factors)), 1.0)
        base_area = max(min_target_for_vis, min(max(cur_base, 0.65 * ref_base), fill_cap_base))
        targets = compute_sublinear_area_targets(
            members, face_indices, base_area=max(base_area, 1e-12), beta=cfg.beta_area, ref_degree=3.0,
        )
        targets = np.maximum(targets, min_target_for_vis)

    min_face_areas = np.maximum(0.85 * vis_floor_raw, 1e-10) * np.ones(m, dtype=np.float64)
    return (
        np.ascontiguousarray(targets, dtype=np.float64),
        np.ascontiguousarray(min_face_areas, dtype=np.float64),
    )


def _soft_clamp_outliers(
    xy: np.ndarray,
    members: list[np.ndarray],
    face_indices: list[int],
    *,
    max_out_exp: float = 2.85,
) -> np.ndarray:
    """Pull extreme outlier vertices gently inward without creating self-crossings."""
    if len(xy) < 10 or not face_indices:
        return xy
    lo = xy.min(axis=0)
    hi = xy.max(axis=0)
    span = max(float(hi[0] - lo[0]), float(hi[1] - lo[1]), 1e-12)
    q5 = np.percentile(xy, 5.0, axis=0)
    q95 = np.percentile(xy, 95.0, axis=0)
    core_span = max(float(q95[0] - q5[0]), float(q95[1] - q5[1]), 1e-12)
    if span / core_span <= max_out_exp:
        return xy

    center = 0.5 * (q5 + q95)
    half_lim = 0.48 * max_out_exp * core_span
    rel = xy - center
    cand = xy.copy()
    for axis in (0, 1):
        excess = np.abs(rel[:, axis]) - half_lim
        over = excess > 0.0
        if np.any(over):
            sign = np.sign(rel[over, axis])
            cand[over, axis] = center[axis] + sign * (half_lim + 0.15 * core_span * np.tanh(excess[over] / (0.5 * core_span)))

    min_a = max(1e-18, min(1e-10, 1e-11 * span * span))
    for alpha in (1.0, 0.65, 0.35):
        trial = xy + alpha * (cand - xy)
        if all(is_valid_simple_face(trial[members[fi]], min_a) for fi in face_indices):
            return trial
    return xy


def _fast_rescue_visibility_violations(
    xy_norm: np.ndarray,
    members: list[np.ndarray],
    face_indices: list[int],
    *,
    vis_floor: float,
    d_min_norm: float,
    max_rounds: int = 12,
    time_limit_s: float = 0.8,
) -> tuple[np.ndarray, list[np.ndarray], int]:
    """Fast pure-NumPy non-crossing local expansion to eliminate `min_visible_area_violations`."""
    if not face_indices or vis_floor <= 0.0:
        return xy_norm, members, 0

    t0 = time.perf_counter()
    areas_n, _, _, _ = _fast_face_areas_norm(xy_norm, members, face_indices)
    viol0 = int(np.count_nonzero(areas_n < vis_floor))
    if viol0 == 0:
        return xy_norm, members, 0

    pos_u, center, diag = _normalize_to_unit_diag(xy_norm)
    out = pos_u.copy()
    mem = [m.copy() for m in members]

    v2f: list[list[int]] = [[] for _ in range(len(out))]
    for fi in face_indices:
        for v in mem[fi].tolist():
            v2f[v].append(fi)

    min_area_valid = 1e-11
    target_floor = 1.08 * float(vis_floor)

    for _rnd in range(max_rounds):
        if time.perf_counter() - t0 >= time_limit_s:
            break
        out, _, _ = _normalize_to_unit_diag(out)
        sub_faces: list[tuple[float, int]] = []
        for fi in face_indices:
            a = abs(fast_signed_area(out[mem[fi]]))
            if a < target_floor:
                sub_faces.append((a, fi))
        if not sub_faces:
            break
        sub_faces.sort(key=lambda t: t[0])
        moved_any = False

        for cur_a, fi in sub_faces:
            if time.perf_counter() - t0 >= time_limit_s:
                break
            idx = mem[fi]
            pts = out[idx]
            k = len(idx)
            c_pt = np.mean(pts, axis=0)
            rel = pts - c_pt

            # Target regular polygon radius giving area ~= 1.22 * vis_floor
            target_a = 1.22 * float(vis_floor)
            reg_r = math.sqrt((2.0 * target_a) / max(k * math.sin(2.0 * math.pi / k), 1e-9))
            cur_r = float(np.sqrt(np.mean(np.sum(rel * rel, axis=1))))
            scale_factor = min(3.2, max(1.18, reg_r / max(cur_r, 1e-6)))

            ang = np.linspace(0.0, 2.0 * math.pi, k, endpoint=False)
            tpl = np.column_stack((np.cos(ang), np.sin(ang)))
            a_rot = float(np.sum(tpl[:, 0] * rel[:, 0] + tpl[:, 1] * rel[:, 1]))
            b_rot = float(np.sum(tpl[:, 0] * rel[:, 1] - tpl[:, 1] * rel[:, 0]))
            theta = math.atan2(b_rot, a_rot) if (a_rot * a_rot + b_rot * b_rot) > 1e-18 else 0.0
            ct, st = math.cos(theta), math.sin(theta)
            rot = np.array([[ct, -st], [st, ct]], dtype=np.float64)
            reg_target = c_pt + max(reg_r, cur_r * scale_factor) * (tpl @ rot.T)
            rad_target = c_pt + rel * scale_factor
            # Blend more regular template when polygon is very thin/slivered
            sliver_w = 0.60 if cur_a < 0.45 * vis_floor else 0.35
            target = (1.0 - sliver_w) * rad_target + sliver_w * reg_target

            affected = sorted({af for v in idx.tolist() for af in v2f[v]})
            old_pts = out[idx].copy()
            accepted = False
            for blend in (0.90, 0.60, 0.35, 0.18, 0.08):
                out[idx] = (1.0 - blend) * old_pts + blend * target
                ok = True
                for af in affected:
                    if not is_valid_simple_face(out[mem[af]], min_area_valid):
                        ok = False
                        break
                if ok and abs(fast_signed_area(out[idx])) > cur_a * 1.01:
                    accepted = True
                    moved_any = True
                    break
            if not accepted:
                out[idx] = old_pts
                # Single-vertex area-ascent fallback: move one vertex at a time (lowest face-degree first)
                sa_cur = fast_signed_area(old_pts)
                sa_sign = 1.0 if sa_cur >= 0.0 else -1.0
                v_order = sorted(range(k), key=lambda pos_j: len(v2f[int(idx[pos_j])]))
                for pos_j in v_order:
                    v_id = int(idx[pos_j])
                    vp = out[int(idx[(pos_j - 1) % k])]
                    vn = out[int(idx[(pos_j + 1) % k])]
                    # Signed-area gradient for vertex pos_j
                    gx = 0.5 * sa_sign * (vn[1] - vp[1])
                    gy = 0.5 * sa_sign * (vp[0] - vn[0])
                    gn = math.hypot(gx, gy)
                    if gn > 1e-12:
                        step_dir = np.array([gx / gn, gy / gn], dtype=np.float64)
                    else:
                        rel_v = out[v_id] - c_pt
                        rn = float(np.linalg.norm(rel_v))
                        step_dir = (rel_v / rn) if rn > 1e-12 else np.array([1.0, 0.0], dtype=np.float64)
                    # Estimate step magnitude needed to reach target_a
                    need_step = min(0.08, max(0.004, (target_a - cur_a) / max(gn, 1e-4)))
                    old_v = out[v_id].copy()
                    v_aff = v2f[v_id]
                    for mult in (1.2, 0.7, 0.4, 0.2, 0.08):
                        out[v_id] = old_v + (mult * need_step) * step_dir
                        if all(is_valid_simple_face(out[mem[af]], min_area_valid) for af in v_aff):
                            new_a = abs(fast_signed_area(out[idx]))
                            if new_a > cur_a * 1.005:
                                cur_a = new_a
                                moved_any = True
                                break
                    else:
                        out[v_id] = old_v
                    if cur_a >= target_floor:
                        break

        if not moved_any:
            break

    out_xy = center + diag * out
    areas_after, _, _, _ = _fast_face_areas_norm(out_xy, mem, face_indices)
    viol_after = int(np.count_nonzero(areas_after < vis_floor))
    if viol_after < viol0:
        return out_xy, mem, viol_after
    return xy_norm, members, viol0


def _compute_v3_cycle_score(
    *,
    z_metrics: dict[str, Any],
    ov0: int,
    fi_covers: int,
    mean_reg: float,
    mean_hd: float,
    vis_viol: int,
    fill: float,
    out_exp: float,
    regime: str,
    enable_area_energy: bool,
) -> tuple[int, float]:
    """Lexicographic scale-fair 2.5D acceptance score `(violation_tier, scalar_cost)`."""
    k_val = float(z_metrics["used_layer_count"])
    b_val = float(z_metrics["pillar_length"])
    p_val = float(z_metrics.get("pillar_penetration_count", 0))
    fp4 = float(z_metrics.get("proj35_4dir_mean_fp", z_metrics.get("proj35_penalty", 0.0)))

    tier = 0
    area_pen = 0.0
    if enable_area_energy:
        if vis_viol > 0:
            tier += 1000 + vis_viol
        if regime == "R4":
            if fill > 2.20:
                tier += 100
                area_pen += 250.0 * (fill - 2.20)
            elif fill < 0.80:
                tier += 100
                area_pen += 250.0 * (0.80 - fill)
            if out_exp > 3.00:
                tier += 50
                area_pen += 120.0 * (out_exp - 3.00)
        else:
            if fill > 2.45:
                tier += 100
                area_pen += 200.0 * (fill - 2.45)

    if regime == "R4":
        scalar = (
            26.0 * k_val
            + 0.012 * b_val
            + 0.22 * p_val
            + 0.04 * fp4
            + 0.16 * float(ov0)
            + 0.05 * float(fi_covers)
            + 8.0 * max(0.0, mean_reg - 1.0)
            + 10.0 * max(0.0, mean_hd)
            + area_pen
        )
    elif regime == "R1":
        scalar = (
            25.0 * k_val
            + 0.80 * b_val
            + 2.0 * p_val
            + 2.0 * fp4
            + 30.0 * float(ov0)
            + 0.30 * float(fi_covers)
            + 10.0 * max(0.0, mean_reg - 1.0)
            + area_pen
        )
    else:
        scalar = (
            12.0 * k_val
            + 0.03 * b_val
            + 0.55 * p_val
            + 0.14 * fp4
            + 0.05 * float(ov0)
            + 0.06 * float(fi_covers)
            + 16.0 * max(0.0, mean_reg - 1.0)
            + 20.0 * max(0.0, mean_hd)
            + area_pen
        )
    return tier, float(scalar)


def _solve_r1_local_scale_fair(
    clean_input: dict[str, Any],
    *,
    vis_floor: float,
    cfg: CooptV3Config,
) -> tuple[np.ndarray, list[np.ndarray], dict[str, Any]]:
    """Preserve R1 input XY with zero inflation while fixing only sub-floor visibility violations."""
    nodes = clean_input["nodes"]
    edges = clean_input["hyperedges"]
    ids = [n["id"] for n in nodes]
    id_to_idx = {nid: i for i, nid in enumerate(ids)}
    xy_in = np.asarray([(float(n["x"]), float(n["y"])) for n in nodes], dtype=np.float64)
    members = [np.asarray([id_to_idx[u] for u in e["nodes"]], dtype=int) for e in edges]
    face_indices = [ei for ei, m in enumerate(members) if len(set(m.tolist())) >= 3]

    lo, hi = xy_in.min(axis=0), xy_in.max(axis=0)
    span = max(float(hi[0] - lo[0]), float(hi[1] - lo[1]), 1e-6)
    center = 0.5 * (lo + hi)
    xy_norm = (xy_in - center) / span

    areas_n0, _, fill0, _ = _fast_face_areas_norm(xy_norm, members, face_indices)
    viol0 = int(np.count_nonzero(areas_n0 < vis_floor))
    if not cfg.enable_area_energy or viol0 == 0 or not face_indices:
        return xy_in, members, {
            "r1_action": "keep_input_exact",
            "viol_before": viol0,
            "viol_after": viol0,
            "fill_before": round(fill0, 6),
            "fill_after": round(fill0, 6),
        }

    # Rescue ONLY sub-floor faces locally without touching healthy polygons
    d_min = max(1e-3, min(0.008, 0.25 / math.sqrt(max(len(xy_norm), 10))))
    cand_norm, cand_mem, viol_after = _fast_rescue_visibility_violations(
        xy_norm, members, face_indices, vis_floor=vis_floor, d_min_norm=d_min, max_rounds=16, time_limit_s=0.5,
    )
    cand_world = center + span * cand_norm
    cand_data = _build_data_from_xy(clean_input, cand_world, cand_mem)
    ov_in = _extract_overlaps_aligned(clean_input)
    ov_cand = _extract_overlaps_aligned(cand_data)
    esets = [set(e["nodes"]) for e in edges]
    ov0_in = sum(1 for a, b in ov_in if not (esets[a] & esets[b]))
    ov0_cand = sum(1 for a, b in ov_cand if not (esets[a] & esets[b]))

    if ov0_cand <= ov0_in and len(ov_cand) <= len(ov_in) + 1 and viol_after <= viol0:
        _, _, fill_after, _ = _fast_face_areas_norm(cand_world, cand_mem, face_indices)
        return cand_world, cand_mem, {
            "r1_action": "keep_input_plus_subfloor_rescue",
            "viol_before": viol0,
            "viol_after": viol_after,
            "ov0_before": ov0_in,
            "ov0_after": ov0_cand,
            "fill_before": round(fill0, 6),
            "fill_after": round(fill_after, 6),
        }

    return xy_in, members, {
        "r1_action": "keep_input_exact_fallback",
        "viol_before": viol0,
        "viol_after": viol0,
        "fill_before": round(fill0, 6),
        "fill_after": round(fill0, 6),
    }


# ---------------------------------------------------------------------------
# Main Co-Opt v3 Pipeline
# ---------------------------------------------------------------------------

def run_coopt_v3(
    input_data: dict[str, Any],
    *,
    ref_layout: dict[str, Any] | None = None,
    cfg: CooptV3Config | None = None,
    native_library: Path | None = None,
    coopt_library: Path | None = None,
    dataset_name: str = "custom",
    compute_eval: bool = True,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Execute Co-Opt v3 (Scale-Fair & Topology-Aware 2.5D Co-Optimization).

    Returns `(final_layout, report)` where `report["timing"]` strictly separates
    `solve_seconds` (diagnosis + initialization + alternating XY/Stress/Z loop +
    final 20,000-iter C1 4-Dir Z-SA) from `eval_seconds` (independent STRtree
    verification + scale-fair & unified 3D/2D metrics).
    """
    cfg = cfg or CooptV3Config()
    t_solve_start = time.perf_counter()

    _validate_payload_references(input_data)
    clean_input = strip_to_clean_input(input_data)
    ref_for_metrics = ref_layout if ref_layout is not None else clean_input

    compact_dll = native_library if native_library is not None else resolve_compact_dll()
    if cfg.backend == "native":
        if load_coopt_library(coopt_library, auto_build=True) is None:
            raise RuntimeError("Native coopt_25d_kernel ABI v2 library unavailable.")

    nodes = clean_input["nodes"]
    edges = clean_input["hyperedges"]
    n_nodes = len(nodes)
    n_edges = len(edges)

    if n_nodes == 0:
        empty_layout = {
            "nodes": [],
            "hyperedges": [{**copy.deepcopy(e), "layer": 0} for e in edges],
            "overlaps": (),
        }
        solve_s = time.perf_counter() - t_solve_start
        t_ev0 = time.perf_counter()
        indep = independent_strtree_verify(empty_layout, clean_input)
        sf = compute_scale_fair_metrics(empty_layout, ref_layout_dict=ref_for_metrics)
        eval_s = time.perf_counter() - t_ev0
        return empty_layout, {
            "prototype": "coopt_v3",
            "preset_id": cfg.preset_id,
            "settings": asdict(cfg),
            "regime": "R1",
            "gate_action": "empty_input",
            "timing": {
                "solve_seconds": round(solve_s, 6),
                "eval_seconds": round(eval_s, 6),
                "total_seconds": round(solve_s + eval_s, 6),
                "init_seconds": 0.0,
                "stress_seconds": 0.0,
                "lbfgs_seconds": 0.0,
                "inter_z_seconds": 0.0,
                "final_z_seconds": 0.0,
            },
            "scale_fair_metrics": sf,
            "independent_verification": indep,
            "verification": verify_same_layer_zero_overlaps(empty_layout),
            "outer_history": [],
        }

    # --- Reference scale-fair floor calculation ---
    ref_sf = compute_scale_fair_metrics(
        ref_for_metrics,
        ref_layout_dict=None,
        abs_visible_area_floor=cfg.vis_floor_abs,
        ref_p10_floor_factor=cfg.vis_floor_ref_p10_factor,
    )
    if cfg.vis_floor_override is not None:
        vis_floor = float(cfg.vis_floor_override)
    else:
        base_floor = max(float(cfg.vis_floor_abs), float(cfg.vis_floor_ref_p10_factor) * float(ref_sf["p10_area_norm"]))
        vis_floor = base_floor if ref_layout is not None else (1.20 * base_floor)
    ref_med_area_norm = float(ref_sf["med_area_norm"])

    # --- Phase 1: Regime diagnosis & adaptive initialization ---
    t_init0 = time.perf_counter()
    ids = [n["id"] for n in nodes]
    id_to_idx = {nid: i for i, nid in enumerate(ids)}
    raw_members = [np.asarray([id_to_idx[u] for u in e["nodes"]], dtype=int) for e in edges]
    face_indices = [ei for ei, m in enumerate(raw_members) if len(set(m.tolist())) >= 3]
    edge2_indices = [ei for ei, m in enumerate(raw_members) if len(m) == 2]
    m_faces = len(face_indices)

    init_diag: dict[str, Any] = {}
    if cfg.enable_multilevel_v2:
        ml_overrides: dict[str, Any] = {}
        if not cfg.enable_r1_gate:
            ml_overrides.update({
                "r1_max_ov0": -1,
                "r1_zero_ov0_max_k_ratio": -1.0,
                "allow_input_fallback": False,
            })
        elif m_faces > 500:
            # Keep multilevel init lean on large graphs to stay well within 10s wall-clock budget
            ml_overrides.update({
                "n_candidates": 1,
                "fill_polish_iters": 8,
            })
        else:
            # Check quickly for R4 giant-face signature without duplicate full STRtree diagnosis
            max_fk = max((len(raw_members[fi]) for fi in face_indices), default=0)
            giant_cnt = sum(1 for fi in face_indices if len(raw_members[fi]) >= 20)
            if max_fk >= 30 or giant_cnt >= 5:
                ml_overrides.update({
                    "n_candidates": 2,
                    "beta_radius": 0.28,
                    "target_fill_lo": 0.80,
                    "target_fill_hi": 1.65,
                    "target_fill_init": 1.12,
                    "max_outlier_expansion": 2.45,
                    "enclosure_push_weight": 3.40,
                    "repulsion_weight": 1.90,
                })
        ml_cfg = MultilevelV2Config(**ml_overrides)
        ml_res = multilevel_init_v2(clean_input, seed=cfg.seed, config=ml_cfg)
        ml_diag = ml_res["diagnostics"]
        gate = ml_diag.get("gate_detail") or diagnose_regime_and_gate(clean_input)
        regime = str(ml_diag.get("regime", gate["regime"]))
        is_r1_gated = bool(cfg.enable_r1_gate and ml_diag.get("gate_action") == "skip_keep_input")
        init_diag["gate"] = gate
        init_diag["multilevel_v2"] = ml_diag

        if is_r1_gated:
            xy_init, members, r1_info = _solve_r1_local_scale_fair(
                clean_input, vis_floor=vis_floor, cfg=cfg,
            )
            gate_action = "skip_keep_input"
            init_diag["r1_local"] = r1_info
        else:
            xy_init = ml_res["xy"].copy()
            members = [m.copy() for m in ml_res["members"]]
            gate_action = str(ml_diag.get("gate_action", "run_multilevel"))
    else:
        gate = diagnose_regime_and_gate(clean_input)
        regime = str(gate["regime"])
        is_r1_gated = bool(cfg.enable_r1_gate and gate["skip_from_scratch"])
        init_diag["gate"] = gate
        if is_r1_gated:
            xy_init, members, r1_info = _solve_r1_local_scale_fair(
                clean_input, vis_floor=vis_floor, cfg=cfg,
            )
            gate_action = "skip_keep_input"
            init_diag["r1_local"] = r1_info
        else:
            xy_raw = np.asarray([(float(n["x"]), float(n["y"])) for n in nodes], dtype=np.float64)
            p5, p95 = np.percentile(xy_raw, [5, 95], axis=0)
            core_span = max(float(p95[0] - p5[0]), float(p95[1] - p5[1]), 1.0)
            ml_old = multilevel_initialize_xy(
                clean_input["nodes"],
                clean_input["hyperedges"],
                seed=cfg.seed,
                target_span=core_span,
                n_candidates=1,
                return_candidates=False,
            )
            xy_init = ml_old["xy"].copy()
            members = [m.copy() for m in ml_old["members"]]
            gate_action = "legacy_multilevel_v1"
            init_diag["multilevel_v1"] = ml_old.get("diagnostics", {})

    init_seconds = time.perf_counter() - t_init0

    # Normalize coordinates for alternating optimization
    lo_i, hi_i = xy_init.min(axis=0), xy_init.max(axis=0)
    scale_span = max(float(hi_i[0] - lo_i[0]), float(hi_i[1] - lo_i[1]), 1e-6)
    scale_center = 0.5 * (lo_i + hi_i)
    xy_norm = (xy_init - scale_center) / scale_span
    xy0_norm = xy_norm.copy()

    if n_nodes > 1:
        d0_nn = cKDTree(xy_norm).query(xy_norm, k=2)[0][:, 1]
        d0_min = float(np.min(d0_nn))
    else:
        d0_min = 0.01
    d_min_norm = max(1.0e-3, min(0.008, 0.35 * d0_min)) if is_r1_gated else 2.2e-3

    if not _all_faces_valid_fast(xy_norm, members, face_indices, min_area=1e-12, coord_tol=1e-12):
        xy_norm, members = _repair_any_invalid_faces(xy_norm, members, face_indices, d_min=d_min_norm)

    # Large/medium/R4 budget allocation so `dblp_tpami_2020` stays strictly `solve_s <= 10s`
    is_large_graph = m_faces > 500
    is_medium_graph = (not is_large_graph) and (m_faces > 200 or n_edges > 300)

    if is_r1_gated:
        n_outer = 0
        eff_inner_steps = 0
        inter_z_iters = 0
        inter_z_budget = 0.0
        xy_cycle_budget = 0.0
        xy_loop_deadline = t_solve_start
    elif is_large_graph:
        n_outer = min(cfg.outer_cycles, 2)
        eff_inner_steps = min(cfg.inner_steps, 48)
        inter_z_iters = 0  # Use fast C++ DSatur during outer loop on large graphs; full 20k C1 Z-SA at final stage
        inter_z_budget = 0.0
        xy_cycle_budget = 1.45
        # Reserve ~3.8s for final 20,000-iter C1 4-Dir Z-SA so total solve_s stays <= 8.5s
        xy_loop_deadline = t_solve_start + max(2.8, cfg.solve_time_budget_large - 3.9)
    elif regime == "R4":
        n_outer = max(cfg.outer_cycles, 6)
        eff_inner_steps = max(cfg.inner_steps, 95)
        inter_z_iters = min(cfg.inter_z_iters, 1600)
        inter_z_budget = min(cfg.inter_z_budget, 0.40)
        xy_cycle_budget = 2.20
        xy_loop_deadline = t_solve_start + 42.0
    elif is_medium_graph:
        n_outer = min(cfg.outer_cycles, 3)
        eff_inner_steps = min(cfg.inner_steps, 65)
        inter_z_iters = min(cfg.inter_z_iters, 2000)
        inter_z_budget = min(cfg.inter_z_budget, 0.45)
        xy_cycle_budget = 1.40
        xy_loop_deadline = t_solve_start + 25.0
    else:
        n_outer = cfg.outer_cycles
        eff_inner_steps = cfg.inner_steps
        inter_z_iters = cfg.inter_z_iters
        inter_z_budget = cfg.inter_z_budget
        xy_cycle_budget = 1.50
        xy_loop_deadline = t_solve_start + 20.0

    # Regime-specific scale-fair weights
    if not cfg.enable_area_energy:
        eff_w_area_log = 0.0
        eff_w_area_barrier = 0.0
        eff_scale_fair_mode = COOPT_SCALE_LEGACY
        eff_fill_lo = 0.0
        eff_fill_hi = 0.0
    elif regime == "R4":
        eff_w_area_log = max(cfg.w_area_log, 3.8)
        eff_w_area_barrier = max(cfg.w_area_barrier, 28.0)
        eff_scale_fair_mode = COOPT_SCALE_FAIR
        eff_fill_lo = 0.85
        eff_fill_hi = 1.60
    elif regime == "R3":
        eff_w_area_log = max(cfg.w_area_log, 4.2)
        eff_w_area_barrier = max(cfg.w_area_barrier, 65.0)
        eff_scale_fair_mode = COOPT_SCALE_FAIR
        eff_fill_lo = 0.0
        eff_fill_hi = 2.10
    else:
        eff_w_area_log = cfg.w_area_log
        eff_w_area_barrier = cfg.w_area_barrier
        eff_scale_fair_mode = cfg.scale_fair_mode
        eff_fill_lo = cfg.fill_target_lo
        eff_fill_hi = cfg.fill_target_hi

    if regime == "R4":
        # Allow giant faces to indent slightly around non-member small faces (`w_conv` lowered, `w_sep`/`w_fi` boosted)
        lbfgs_cfg = CooptV3Config(
            **{
                **asdict(cfg),
                "inner_steps": max(eff_inner_steps, 95),
                "w_sep": 44.0,
                "w_fi": 36.0,
                "fi_pillar_boost": 3.0,
                "w_conv": 0.80,
                "w_pr": 0.90,
                "w_pa": 0.45,
                "w_coh": 0.18,
                "w_proj": 3.2,
                "w_scale": 10.5,
                "sep_margin_frac": 0.12,
                "pen_margin_frac": 0.09,
                "step_scale": 0.38,
                "max_step_frac": 0.052,
            }
        )
    else:
        lbfgs_cfg = CooptV3Config(
            **{
                **asdict(cfg),
                "inner_steps": eff_inner_steps,
            }
        )

    # Precompute topology cache once for all Z solves in this run
    prev_topo_cache = _cv2._ACTIVE_TOPO_CACHE
    prev_last_pif = _cv2._ACTIVE_LAST_PIF
    prev_inter_z = _cv2._ACTIVE_INTERMEDIATE_Z
    topo_cache = _TopologyWeightCache(clean_input, reg=1e-5)
    _cv2._ACTIVE_TOPO_CACHE = topo_cache
    _cv2._ACTIVE_LAST_PIF = None

    stress_seconds = 0.0
    lbfgs_seconds = 0.0
    inter_z_seconds = 0.0
    final_z_seconds = 0.0
    outer_history: list[dict[str, Any]] = []

    try:
        edge_sets_inv = topo_cache.edge_node_sets

        def _eval_candidate(
            cand_xy_norm: np.ndarray,
            cand_mem: list[np.ndarray],
            prev_layers_ref: np.ndarray | None,
            *,
            run_inter_z: bool = True,
        ) -> dict[str, Any]:
            cand_xy = scale_center + scale_span * cand_xy_norm
            cand_data = _build_data_from_xy(clean_input, cand_xy, cand_mem)
            ov = _extract_overlaps_aligned(cand_data)
            ov0 = sum(1 for a, b in ov if not (edge_sets_inv[a] & edge_sets_inv[b]))

            tz0 = time.perf_counter()
            if run_inter_z and inter_z_iters > 0:
                z_cfg = LayerConfig(
                    method="anneal",
                    objective="hybrid",
                    alpha=0.25,
                    gamma=0.25,
                    z_align=True,
                    proj_mode="4dir",
                    proj_weight=0.0 if (is_large_graph or is_medium_graph) else 0.25,
                    penetration_mode="inclusive",
                    seed=cfg.seed,
                    max_iterations=inter_z_iters,
                    time_budget=inter_z_budget,
                    budget_mode="total",
                )
                _cv2._ACTIVE_LAST_PIF = None
                _cv2._ACTIVE_INTERMEDIATE_Z = True
                try:
                    z_out, cand_layers, z_rep, z_src = _solve_z_with_warm_start(
                        cand_data, ov, prev_layers_ref, z_cfg, compact_dll,
                    )
                finally:
                    _cv2._ACTIVE_INTERMEDIATE_Z = False
                sm = z_rep["metrics"]
            else:
                cand_layers = dsatur_coloring_native(n_edges, ov, auto_build=False).astype(np.int64)
                z_src = "dsatur_fast"
                sm = {
                    "used_layer_count": int(cand_layers.max()) + 1 if len(cand_layers) else 0,
                    "pillar_length": 0.0,
                    "pillar_penetration_count": 0,
                    "proj35_4dir_mean_fp": 0.0,
                }
            z_dt = time.perf_counter() - tz0

            if _cv2._ACTIVE_LAST_PIF is not None:
                fi_cov = int(_cv2._ACTIVE_LAST_PIF["covers_count"])
            else:
                fi_cov = int(compute_false_inclusions(cand_data)["covers"])
            mean_reg, mean_hd, _ = _fast_shape_stats_from_xy(
                cand_xy_norm, cand_mem, face_indices, compute_hull_deficit=(not is_large_graph),
            )
            areas_n, _, fill_v, out_exp_v = _fast_face_areas_norm(cand_xy_norm, cand_mem, face_indices)
            vis_viol = int(np.count_nonzero(areas_n < vis_floor)) if len(areas_n) else 0

            ctol = compute_coord_tolerance(cand_data)
            atol = compute_area_tolerance(cand_data)
            geom_ok = _all_faces_valid_fast(cand_xy, cand_mem, face_indices, min_area=atol, coord_tol=ctol)
            same_ok = all(int(cand_layers[a]) != int(cand_layers[b]) for a, b in ov)
            score = _compute_v3_cycle_score(
                z_metrics=sm,
                ov0=ov0,
                fi_covers=fi_cov,
                mean_reg=mean_reg,
                mean_hd=mean_hd,
                vis_viol=vis_viol,
                fill=fill_v,
                out_exp=out_exp_v,
                regime=regime,
                enable_area_energy=cfg.enable_area_energy,
            )
            return {
                "layers": cand_layers,
                "overlaps": ov,
                "z_source": z_src,
                "z_elapsed": z_dt,
                "z_metrics": sm,
                "ov_total": len(ov),
                "ov_0shared": ov0,
                "fi_covers": fi_cov,
                "mean_reg": mean_reg,
                "mean_hull_deficit": mean_hd,
                "vis_viol": vis_viol,
                "fill": fill_v,
                "out_exp": out_exp_v,
                "score": score,
                "valid_ok": bool(geom_ok and same_ok),
            }

        best_xy_norm = xy_norm.copy()
        best_members = [m.copy() for m in members]
        best_layers: np.ndarray | None = None

        if n_outer > 0:
            c0 = _eval_candidate(best_xy_norm, best_members, prev_layers_ref=None, run_inter_z=(not is_large_graph))
            inter_z_seconds += c0["z_elapsed"]
            best_layers = c0["layers"].copy()
            best_score = c0["score"]
            outer_history.append({
                "cycle": 0,
                "stage": "cycle0_init",
                "accepted": True,
                "K": int(c0["z_metrics"]["used_layer_count"]),
                "B": float(c0["z_metrics"]["pillar_length"]),
                "P": int(c0["z_metrics"].get("pillar_penetration_count", 0)),
                "FP4": float(c0["z_metrics"].get("proj35_4dir_mean_fp", 0.0)),
                "ov_total": c0["ov_total"],
                "ov_0shared": c0["ov_0shared"],
                "fi_covers": c0["fi_covers"],
                "vis_viol": c0["vis_viol"],
                "fill": round(c0["fill"], 4),
                "out_exp": round(c0["out_exp"], 3),
                "score_tier": c0["score"][0],
                "score_val": round(c0["score"][1], 3),
            })

            no_improve_streak = 0
            step_mult = 1.0

            for cycle in range(1, n_outer + 1):
                if time.perf_counter() >= xy_loop_deadline:
                    outer_history.append({"cycle": cycle, "stage": "budget_stop", "accepted": False})
                    break

                cur_xy = best_xy_norm.copy()
                cur_mem = [m.copy() for m in best_members]

                # --- Step 2a: Global Escape via Layer-Aware 2.5D Stress Majorization ---
                stress_diag: dict[str, Any] = {"skipped": True}
                if cfg.enable_stress_majorization and best_layers is not None:
                    # On large graphs, run stress only on cycle 2 if budget allows (cycle 1 runs fast C++ scale-fair L-BFGS first)
                    run_stress_now = (not is_large_graph) or (cycle == 2 and (time.perf_counter() + 1.4 < xy_loop_deadline))
                    if run_stress_now and (time.perf_counter() + 0.5 < xy_loop_deadline):
                        ts0 = time.perf_counter()
                        if regime == "R4":
                            sm_cfg = StressMajorization25DConfig(
                                max_iters=14,
                                beta_radius=0.22,
                                w_sep_same_layer=8.5,
                                w_sep_near_layer=5.2,
                                w_sep_far_layer=2.0,
                                alpha_same_layer=1.24,
                                enclosure_boost=4.6,
                                enclosure_alpha=1.50,
                                damping_vertex=0.30,
                                damping_center=0.14,
                                target_fill_lo=0.80,
                                target_fill_hi=1.65,
                                prefer_best_ov0_step=True,
                                seed=cfg.seed + 13 * cycle,
                            )
                        elif is_large_graph:
                            sm_cfg = StressMajorization25DConfig(
                                max_iters=5,
                                beta_radius=cfg.beta_area,
                                pair_refresh_interval=5,
                                prefer_best_ov0_step=True,
                                seed=cfg.seed + 13 * cycle,
                            )
                        else:
                            sm_cfg = StressMajorization25DConfig(
                                max_iters=12,
                                beta_radius=cfg.beta_area,
                                prefer_best_ov0_step=True,
                                seed=cfg.seed + 13 * cycle,
                            )
                        sm_res = layer_aware_stress_majorization(
                            cur_xy, cur_mem, best_layers, config=sm_cfg,
                        )
                        stress_seconds += time.perf_counter() - ts0
                        stress_diag = {"skipped": False, "accepted": sm_res["accepted"], **sm_res["diagnostics"]}
                        if sm_res["accepted"] and sm_res["diagnostics"]["invalid_faces_after"] == 0:
                            cur_xy = sm_res["coords"].copy()
                            cur_mem = [f.copy() for f in sm_res["faces"]]

                # --- Step 2b: Local Scale-Fair C++17 L-BFGS ---
                rem_budget = max(0.25, min(xy_cycle_budget, xy_loop_deadline - time.perf_counter()))
                med_edge_ref, rms_ref = _compute_med_edge_and_rms(cur_xy, cur_mem, face_indices)
                area_targets, min_face_areas = _build_scale_fair_area_targets(
                    cur_xy, cur_mem, face_indices,
                    regime=regime, vis_floor=vis_floor, ref_med_area_norm=ref_med_area_norm, cfg=cfg,
                )
                if not cfg.enable_area_energy:
                    cur_areas_raw = _compute_face_areas_raw(cur_xy, cur_mem, face_indices)
                    min_face_areas = np.maximum(0.15 * cur_areas_raw, (1.5 * d_min_norm) ** 2) if face_indices else np.zeros(0, dtype=np.float64)
                    area_targets_arg = None
                else:
                    area_targets_arg = area_targets

                e2_tgt = np.array(
                    [max(float(np.linalg.norm(cur_xy[cur_mem[ei][1]] - cur_xy[cur_mem[ei][0]])), med_edge_ref) for ei in edge2_indices],
                    dtype=np.float64,
                ) if edge2_indices else np.zeros(0, dtype=np.float64)

                node_z_span = _compute_node_z_spans(n_nodes, cur_mem, best_layers)
                tl0 = time.perf_counter()
                cand_xy_norm, cand_mem, xy_info = optimize_xy_coopt_25d(
                    xy_norm=cur_xy,
                    xy0_norm=xy0_norm,
                    members=cur_mem,
                    face_indices=face_indices,
                    edge2_indices=edge2_indices,
                    min_face_areas=min_face_areas,
                    edge2_target_len=e2_tgt,
                    layers=best_layers,
                    node_z_span=node_z_span,
                    cfg=lbfgs_cfg,
                    med_edge_ref=med_edge_ref,
                    rms_ref=rms_ref,
                    d_min_norm=d_min_norm,
                    cycle_idx=cycle - 1,
                    step_multiplier=step_mult,
                    optimizer_mode=cfg.optimizer_mode,
                    enable_2opt=True,
                    final_repair=True,
                    time_budget=rem_budget,
                    area_target_per_face=area_targets_arg,
                    w_area_log=eff_w_area_log,
                    w_area_barrier=eff_w_area_barrier,
                    area_barrier_frac=cfg.area_barrier_frac,
                    fill_target_lo=eff_fill_lo,
                    fill_target_hi=eff_fill_hi,
                    scale_fair_mode=eff_scale_fair_mode,
                    backend=cfg.backend,
                    library_path=coopt_library,
                    auto_build=True,
                )
                lbfgs_seconds += time.perf_counter() - tl0

                # --- Step 2c: Post-LBFGS Fast Scale-Fair Guardrails (when area energy enabled) ---
                if cfg.enable_area_energy:
                    if regime == "R4":
                        cand_xy_norm = _soft_clamp_outliers(cand_xy_norm, cand_mem, face_indices, max_out_exp=2.85)
                    cand_xy_norm, cand_mem, _ = _fast_rescue_visibility_violations(
                        cand_xy_norm, cand_mem, face_indices,
                        vis_floor=vis_floor, d_min_norm=d_min_norm, max_rounds=8, time_limit_s=0.35,
                    )

                # --- Step 2d: Intermediate Z-SA & Strict Monotonic Acceptance ---
                ev = _eval_candidate(cand_xy_norm, cand_mem, prev_layers_ref=best_layers, run_inter_z=(not is_large_graph))
                inter_z_seconds += ev["z_elapsed"]

                better_score = ev["score"] < (best_score[0], best_score[1] - 1e-6)
                accepted = ev["valid_ok"] and better_score
                if accepted:
                    best_score = ev["score"]
                    best_xy_norm = cand_xy_norm.copy()
                    best_members = [m.copy() for m in cand_mem]
                    best_layers = ev["layers"].copy()
                    step_mult = min(1.0, step_mult * 1.05)
                    no_improve_streak = 0
                else:
                    step_mult *= 0.60
                    no_improve_streak += 1

                outer_history.append({
                    "cycle": cycle,
                    "stage": "after_stress_lbfgs_z",
                    "accepted": bool(accepted),
                    "stress_ov0_before": stress_diag.get("ov0_before"),
                    "stress_ov0_after": stress_diag.get("ov0_after"),
                    "lbfgs_steps": xy_info.get("steps_completed"),
                    "lbfgs_e_before": xy_info.get("energy_before"),
                    "lbfgs_e_after": xy_info.get("energy_after"),
                    "K": int(ev["z_metrics"]["used_layer_count"]),
                    "B": float(ev["z_metrics"]["pillar_length"]),
                    "P": int(ev["z_metrics"].get("pillar_penetration_count", 0)),
                    "FP4": float(ev["z_metrics"].get("proj35_4dir_mean_fp", 0.0)),
                    "ov_total": ev["ov_total"],
                    "ov_0shared": ev["ov_0shared"],
                    "fi_covers": ev["fi_covers"],
                    "vis_viol": ev["vis_viol"],
                    "fill": round(ev["fill"], 4),
                    "out_exp": round(ev["out_exp"], 3),
                    "score_tier": ev["score"][0],
                    "score_val": round(ev["score"][1], 3),
                })

                if no_improve_streak >= (3 if regime == "R4" else cfg.early_stop_patience):
                    break

        # Final scale-fair visibility barrier polish & non-crossing rescue before final Z-SA
        if cfg.enable_area_energy and not is_r1_gated and face_indices:
            areas_chk, _, _, _ = _fast_face_areas_norm(best_xy_norm, best_members, face_indices)
            viol_rem = int(np.count_nonzero(areas_chk < vis_floor))
            if viol_rem > 0 and best_layers is not None:
                # Targeted C++17 Scale-Fair Barrier Polish to lift remaining sub-floor faces smoothly
                med_e_p, rms_p = _compute_med_edge_and_rms(best_xy_norm, best_members, face_indices)
                at_p, mfa_p = _build_scale_fair_area_targets(
                    best_xy_norm, best_members, face_indices,
                    regime=regime, vis_floor=vis_floor * 1.10, ref_med_area_norm=ref_med_area_norm, cfg=cfg,
                )
                e2_p = np.array(
                    [max(float(np.linalg.norm(best_xy_norm[best_members[ei][1]] - best_xy_norm[best_members[ei][0]])), med_e_p) for ei in edge2_indices],
                    dtype=np.float64,
                ) if edge2_indices else np.zeros(0, dtype=np.float64)
                nz_p = _compute_node_z_spans(n_nodes, best_members, best_layers)
                polish_cfg = CooptV3Config(
                    **{
                        **asdict(lbfgs_cfg),
                        "inner_steps": 30,
                        "w_sep": 8.0,
                        "w_fi": 6.0,
                        "w_coh": 0.10,
                        "w_proj": 1.5,
                        "w_scale": 6.0,
                    }
                )
                tp0 = time.perf_counter()
                pol_xy, pol_mem, _ = optimize_xy_coopt_25d(
                    xy_norm=best_xy_norm,
                    xy0_norm=xy0_norm,
                    members=best_members,
                    face_indices=face_indices,
                    edge2_indices=edge2_indices,
                    min_face_areas=mfa_p,
                    edge2_target_len=e2_p,
                    layers=best_layers,
                    node_z_span=nz_p,
                    cfg=polish_cfg,
                    med_edge_ref=med_e_p,
                    rms_ref=rms_p,
                    d_min_norm=d_min_norm,
                    optimizer_mode=cfg.optimizer_mode,
                    enable_2opt=True,
                    final_repair=True,
                    time_budget=0.90,
                    area_target_per_face=at_p,
                    w_area_log=2.0,
                    w_area_barrier=180.0,
                    area_barrier_frac=max(cfg.area_barrier_frac, 0.28),
                    fill_target_lo=eff_fill_lo,
                    fill_target_hi=eff_fill_hi,
                    scale_fair_mode=COOPT_SCALE_FAIR,
                    backend=cfg.backend,
                    library_path=coopt_library,
                    auto_build=True,
                )
                lbfgs_seconds += time.perf_counter() - tp0
                areas_pol, _, _, _ = _fast_face_areas_norm(pol_xy, pol_mem, face_indices)
                if int(np.count_nonzero(areas_pol < vis_floor)) <= viol_rem:
                    best_xy_norm, best_members = pol_xy, pol_mem

            best_xy_norm, best_members, _ = _fast_rescue_visibility_violations(
                best_xy_norm, best_members, face_indices,
                vis_floor=vis_floor, d_min_norm=d_min_norm, max_rounds=18, time_limit_s=0.75,
            )
            if regime == "R4":
                best_xy_norm = _soft_clamp_outliers(best_xy_norm, best_members, face_indices, max_out_exp=2.90)

        if not _all_faces_valid_fast(best_xy_norm, best_members, face_indices, min_area=1e-12, coord_tol=1e-12):
            best_xy_norm, best_members = _repair_any_invalid_faces(
                best_xy_norm, best_members, face_indices, d_min=d_min_norm,
            )

        final_xy = scale_center + scale_span * best_xy_norm
        final_xy_payload = _build_data_from_xy(clean_input, final_xy, best_members)
        assert_preserved(clean_input, final_xy_payload)

        # --- Phase 3: Final C1 4-Dir C++ `compact_search` Z-SA (20,000 iters) ---
        final_ov = _extract_overlaps_aligned(final_xy_payload)
        final_z_cfg = make_c1_layer_config(
            seed=cfg.seed,
            max_iterations=cfg.final_z_iters,
            search_time_budget=cfg.final_z_budget,
        )
        _cv2._ACTIVE_INTERMEDIATE_Z = False
        tz_f0 = time.perf_counter()
        if is_large_graph and best_layers is not None:
            warm_final = _run_z_warm_start_candidate(final_xy_payload, final_ov, best_layers, final_z_cfg, compact_dll)
            if warm_final is not None:
                final_layout, final_z_report = warm_final
                final_z_source = "warm_start_20k"
            else:
                final_layout, _, final_z_report, final_z_source = _solve_z_with_warm_start(
                    final_xy_payload, final_ov, best_layers, final_z_cfg, compact_dll,
                )
        else:
            final_layout, _, final_z_report, final_z_source = _solve_z_with_warm_start(
                final_xy_payload, final_ov, best_layers, final_z_cfg, compact_dll,
            )
        final_z_seconds = time.perf_counter() - tz_f0
        solve_seconds = time.perf_counter() - t_solve_start
    finally:
        _cv2._ACTIVE_TOPO_CACHE = prev_topo_cache
        _cv2._ACTIVE_LAST_PIF = prev_last_pif
        _cv2._ACTIVE_INTERMEDIATE_Z = prev_inter_z

    # --- Phase 4: Mandatory Independent Verification & Unified Evaluation (separated `eval_s`) ---
    t_eval_start = time.perf_counter()
    indep_ver = independent_strtree_verify(final_layout, clean_input)
    strict_ver = verify_same_layer_zero_overlaps(final_layout)
    if (
        not indep_ver["passed"]
        or strict_ver["same_layer_overlap_violations"] != 0
        or strict_ver["invalid_faces"] != 0
        or strict_ver["degenerate_faces"] != 0
        or strict_ver["pinched_faces"] != 0
    ):
        raise RuntimeError(
            f"Co-Opt v3 mandatory verification FAILED on {dataset_name}/{cfg.preset_id}: "
            f"indep={indep_ver}, strict={strict_ver}"
        )

    scale_m = compute_scale_fair_metrics(
        final_layout,
        ref_layout_dict=ref_for_metrics,
        abs_visible_area_floor=cfg.vis_floor_abs,
        ref_p10_floor_factor=cfg.vis_floor_ref_p10_factor,
    )
    uni_eval: dict[str, Any] | None = None
    if compute_eval:
        uni_eval = evaluate_layout_unified(
            final_layout,
            ref_payload=clean_input,
            dataset_name=dataset_name,
            method_id=cfg.preset_id,
        )
        if not uni_eval["verification"]["all_valid"]:
            raise RuntimeError(f"Unified verification FAILED: {uni_eval['verification']}")
    eval_seconds = time.perf_counter() - t_eval_start

    report: dict[str, Any] = {
        "prototype": "coopt_v3",
        "preset_id": cfg.preset_id,
        "dataset": dataset_name,
        "settings": asdict(cfg),
        "regime": regime,
        "gate_action": gate_action,
        "vis_floor_used": vis_floor,
        "init_diagnostics": init_diag,
        "final_z_source": final_z_source,
        "final_z_iterations": int(final_z_report.get("total_z_iterations", final_z_report.get("iterations", 0))),
        "final_z_winner_iterations": int(final_z_report.get("iterations", 0)),
        "final_z_termination_reason": final_z_report.get("termination_reason"),
        "compact_backend": final_z_report.get("backend"),
        "timing": {
            "solve_seconds": round(solve_seconds, 6),
            "eval_seconds": round(eval_seconds, 6),
            "total_seconds": round(solve_seconds + eval_seconds, 6),
            "init_seconds": round(init_seconds, 6),
            "stress_seconds": round(stress_seconds, 6),
            "lbfgs_seconds": round(lbfgs_seconds, 6),
            "inter_z_seconds": round(inter_z_seconds, 6),
            "final_z_seconds": round(final_z_seconds, 6),
        },
        "outer_history": outer_history,
        "scale_fair_metrics": scale_m,
        "independent_verification": indep_ver,
        "verification": strict_ver,
    }
    if uni_eval is not None:
        report["metrics_3d"] = uni_eval["metrics_3d"]
        report["metrics_2d_shape"] = uni_eval["metrics_2d_shape"]
        report["metrics_mental_map"] = uni_eval["metrics_mental_map"]
        report["bounds_diagnosis"] = uni_eval.get("bounds_diagnosis")

    return final_layout, report
