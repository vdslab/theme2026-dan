#!/usr/bin/env python3
"""Layer-Pressure-Driven Global XY-Z Co-Unfolding Engine (Rev. 3, Phase 1B).

Implements research_plan_revision.md (Rev. 3, 2026-12-17, §2.2, §3.2, §3.3, §4.2):
  1. Proposed Global XY-Z Co-Unfolding (`solve_co_unfolding`, `run_staged_co_unfolding_sweep`):
       - Step 0: Fixed-XY baseline (CCS + Guided SA on fixed delta_vis(K_ref));
         tau = 0 strictly subsumes Fixed-XY.
       - Step 1: Z layer-pressure & K_pack diagnostics (near-max cliques Q_top,
         face pressure pi_i, dynamic sparse active pairs N_act with w_pres,
         oblique canopy pairs E_can, 16x16 density grid rho_smooth).
       - Step 2a: Cluster Detangler v2 (2-level shared-vertex unfolding & Free
         chord compaction) producing unfolded seed & per-face targets {t_i}.
       - Step 2b: Sparse C++17 Elastic-to-Rigid Layer-Pressure Unfolding on
         `native.co_unfold_kernel.CoUnfoldKernel` (Phase E low-rigid/low-guard
         elastic unfolding -> Phase R high-rigid/high-guard shape recovery with
         pressure hysteresis -> exact canvas/tau projection & zero-violation
         selective repair).
       - Step 3a-c: Local precision polish (CB/PP/CS), Z re-optimization + Post-Z
         Piercing-Pushout, and deterministic Co-Unfolding acceptance gate (§3.3).
       - Step 4: Fixed-total-height Water-Filling Adaptive Z-Spacing (KKT < 1e-10)
         + independent STRtree, Triple Fairness, Union visibility, Z-slice window
         audits + viewer `initial_nodes` / `z_spacing` / `layer_heights` metadata.
  2. Non-Strawman Controlled Baseline (`solve_blind_xy_unfold`):
       - Shares the EXACT same `CoUnfoldKernel`, same parameterized soft barriers,
         same `frozen_mask`, same Elastic-to-Rigid schedule, same tau/canvas, and
         same Z/Adaptive-Z backend, removing ONLY Z-diagnostic guidance
         (uniform W_ij=0 weight 1.0, no Cluster Detangler, w_void=0, w_can=0,
         no local Z polish).
  3. XY-Z Paradox Contrast (`solve_qu2022_style_reg`):
       - Applies existing 2D regular-polygon layout (`solve_polygon_layout`) followed
         by identical Z optimization & fixed-step WYSIWYG evaluation.
"""

from __future__ import annotations

import copy
from dataclasses import asdict, dataclass, replace
import math
from pathlib import Path
import time
from typing import Any, Sequence

import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from shapely import STRtree
from shapely.geometry import box as shapely_box

from experiments.cluster_detangler import (
    ClusterDetanglerConfig,
    _FastFairnessChecker,
    _evaluate_overlap_objective,
    _repair_candidate_xy,
    run_cluster_detangler,
)
from experiments.visnotes_co_unfolding_diag import (
    CanvasBox,
    DEFAULT_BOUNDED_AREA_BOUNDS,
    DEFAULT_BOUNDED_MEDIAN_AREA_MIN,
    DEFAULT_BOUNDED_TOTAL_AREA_MIN,
    DEFAULT_DISTORTED_REG_THRESHOLD,
    DEFAULT_FREE_AREA_MAX,
    DEFAULT_FREE_MEAN_REG_MAX_MULT,
    DEFAULT_FREE_MEDIAN_AREA_MIN,
    DEFAULT_FREE_RADIUS_ABS_RATIO,
    DEFAULT_FREE_RADIUS_CAP_MULT,
    DEFAULT_FREE_RADIUS_REL_FLOOR,
    DEFAULT_MAX_SPAN_RATIO,
    DEFAULT_MIN_DIST_ABS_RATIO,
    DEFAULT_MIN_DIST_REL_FLOOR,
    DEFAULT_PAD_RATIO,
    REG_EPS,
    _extract_canopy_pairs_fast,
    compute_layer_pressure_diagnostics,
    compute_padded_canvas,
    evaluate_triple_fairness,
)
from experiments.visnotes_visibility import (
    DEFAULT_SLICE_WINDOW,
    attach_z_spacing_to_layout,
    canonical_z_step,
    evaluate_visibility,
    evaluate_z_slice_window_visibility,
    extract_overlaps_independent,
    solve_adaptive_z_spacing,
)
from experiments.visnotes_z_driven_xy import (
    BoundedXYWorkspace,
    ZDrivenXYConfig,
    attach_initial_nodes_to_layout,
    extract_bounded_near_max_cliques,
    optimize_z_for_coords,
    run_canopy_slide,
    run_clique_breaker,
    run_piercing_pushout,
)
from native.co_unfold_kernel import CoUnfoldKernel
from solve_layers_compact import clique_witness, extract_overlaps_strtree, initial_coloring
from solve_layers_tree import prepare_problem


@dataclass(frozen=True)
class CoUnfoldConfig:
    """Configuration for Layer-Pressure-Driven Global XY-Z Co-Unfolding."""

    tau: float = math.inf  # 0.0=FixedXY, finite>0=Bounded, math.inf=Free
    mode: str | None = None  # auto-inferred from tau if None
    t_alt: int = 2
    pad_ratio: float = DEFAULT_PAD_RATIO
    # Z-layering & Adaptive Z defaults (strictly matched with prior benchmarks).
    z_budget_mid: int = 4000
    z_budget_final: int = 8000
    z_init_mode: str = "ccs"
    z_guided_prob: float = 0.50
    alpha: float = 0.25
    gamma: float = 0.25
    canopy_weight: float = 4.0
    canopy_mu: float = 0.5
    canopy_eta: float = 1.0
    canopy_kappa_min: float = 0.05
    reg: float = REG_EPS
    penetration_mode: str = "inclusive"
    adaptive_beta_pil: float = 0.50
    adaptive_beta_reg: float = 0.15
    adaptive_delta_min: float = 0.45
    adaptive_delta_max: float = 2.25
    # Component ablation flags (§4.2-2).
    enable_cluster_detangler: bool = True
    enable_layer_pressure: bool = True
    enable_void_potential: bool = True
    enable_elastic_to_rigid: bool = True
    enable_canopy_sep: bool = True
    enable_local_polish: bool = True
    # Elastic-to-Rigid C++17 kernel schedule (§3.2) — calibrated so sep_2d, void,
    # canopy_proj, and shape_arap_reg stay on comparable energetic scales without
    # Phase-R ARAP over-stiffness pulling unfolded clusters back into overlaps.
    phase_e_rigid: tuple[float, ...] = (2.0, 0.8)
    phase_e_guard: float = 6.0
    phase_e_iters: int = 55
    phase_r_rigid: tuple[float, ...] = (2.5, 4.5)
    phase_r_guard: float = 30.0
    phase_r_iters: int = 45
    single_stage_rigid: float = 4.5
    single_stage_guard: float = 30.0
    w_sep: float = 3.6
    w_void: float = 2.2
    w_tgt: float = 1.0
    w_grid: float = 0.85
    w_can: float = 280.0
    w_box: float = 200.0
    w_anc_bounded: float = 0.05
    # Diagnostics & Cluster Detangler settings.
    max_cliques: int = 128
    clique_slack: int = 2
    grid_size: int = 16
    bbox_expand_ratio: float = 0.06
    max_active_pairs: int = 40000
    max_canopy_pairs: int = 256
    detangler_time_budget: float = 12.0
    distorted_reg_threshold: float = DEFAULT_DISTORTED_REG_THRESHOLD
    # Triple Fairness thresholds (§2.1).
    max_span_ratio: float = DEFAULT_MAX_SPAN_RATIO
    bounded_area_bounds: tuple[float, float] = DEFAULT_BOUNDED_AREA_BOUNDS
    bounded_total_area_min: float = DEFAULT_BOUNDED_TOTAL_AREA_MIN
    bounded_median_area_min: float = DEFAULT_BOUNDED_MEDIAN_AREA_MIN
    free_radius_rel_floor: float = DEFAULT_FREE_RADIUS_REL_FLOOR
    free_radius_cap_mult: float = DEFAULT_FREE_RADIUS_CAP_MULT
    free_radius_abs_ratio: float = DEFAULT_FREE_RADIUS_ABS_RATIO
    free_median_area_min: float = DEFAULT_FREE_MEDIAN_AREA_MIN
    free_area_max: float = DEFAULT_FREE_AREA_MAX
    free_mean_reg_max_mult: float = DEFAULT_FREE_MEAN_REG_MAX_MULT
    min_dist_rel_floor: float = DEFAULT_MIN_DIST_REL_FLOOR
    min_dist_abs_ratio: float = DEFAULT_MIN_DIST_ABS_RATIO
    # Output metadata, randomness, and backends.
    include_initial_nodes: bool = True
    seed: int = 0
    backend: str = "auto"
    native_library: Path | None = None
    kernel_library: Path | None = None
    # Qu2022-Style-Reg wrapper budgets.
    qu2022_iterations: int = 120
    qu2022_max_cycles: int = 2

    def __post_init__(self) -> None:
        if math.isnan(self.tau) or self.tau < 0.0:
            raise ValueError(f"tau must be nonnegative or math.inf, got {self.tau!r}")
        if self.mode is not None and self.mode not in ("bounded", "free"):
            raise ValueError(f"mode must be 'bounded', 'free', or None, got {self.mode!r}")
        if self.t_alt < 0:
            raise ValueError(f"t_alt must be nonnegative, got {self.t_alt!r}")
        if self.z_budget_mid < 0 or self.z_budget_final < 0:
            raise ValueError("Z iteration budgets must be nonnegative.")

    @property
    def resolved_mode(self) -> str:
        if self.mode is not None:
            return self.mode
        return "free" if math.isinf(self.tau) else "bounded"


def _to_z_driven_cfg(cfg: CoUnfoldConfig, *, tau_local: float = 0.04) -> ZDrivenXYConfig:
    return ZDrivenXYConfig(
        tau=float(tau_local),
        t_alt=1,
        z_budget_mid=int(cfg.z_budget_mid),
        z_budget_final=int(cfg.z_budget_final),
        z_init_mode=cfg.z_init_mode,
        z_guided_prob=cfg.z_guided_prob,
        alpha=cfg.alpha,
        gamma=cfg.gamma,
        canopy_weight=cfg.canopy_weight,
        canopy_mu=cfg.canopy_mu,
        canopy_eta=cfg.canopy_eta,
        canopy_kappa_min=cfg.canopy_kappa_min,
        reg=cfg.reg,
        penetration_mode=cfg.penetration_mode,
        adaptive_beta_pil=cfg.adaptive_beta_pil,
        adaptive_beta_reg=cfg.adaptive_beta_reg,
        adaptive_delta_min=cfg.adaptive_delta_min,
        adaptive_delta_max=cfg.adaptive_delta_max,
        max_cliques=cfg.max_cliques,
        clique_slack=cfg.clique_slack,
        seed=cfg.seed,
        backend=cfg.backend,
        native_library=cfg.native_library,
        include_initial_nodes=cfg.include_initial_nodes,
    )


def _to_detangler_cfg(cfg: CoUnfoldConfig, *, headroom: bool = False) -> ClusterDetanglerConfig:
    mode = cfg.resolved_mode
    tau_val = float("inf") if mode == "free" else float(cfg.tau)
    b_tot_min = min(0.95, float(cfg.bounded_total_area_min) + 0.02) if headroom else float(cfg.bounded_total_area_min)
    b_med_min = min(0.95, float(cfg.bounded_median_area_min) + 0.02) if headroom else float(cfg.bounded_median_area_min)
    f_med_min = min(0.92, float(cfg.free_median_area_min) + 0.03) if headroom else float(cfg.free_median_area_min)
    f_reg_max = max(1.02, float(cfg.free_mean_reg_max_mult) * 0.965) if headroom else float(cfg.free_mean_reg_max_mult)
    return ClusterDetanglerConfig(
        mode=mode,
        tau=tau_val,
        pad_ratio=cfg.pad_ratio,
        grid_size=cfg.grid_size,
        max_cliques=cfg.max_cliques,
        clique_slack=cfg.clique_slack,
        time_budget_seconds=cfg.detangler_time_budget,
        distorted_reg_threshold=cfg.distorted_reg_threshold,
        seed=cfg.seed,
        max_span_ratio=cfg.max_span_ratio,
        bounded_area_bounds=cfg.bounded_area_bounds,
        bounded_total_area_min=b_tot_min,
        bounded_median_area_min=b_med_min,
        free_radius_rel_floor=cfg.free_radius_rel_floor,
        free_radius_cap_mult=cfg.free_radius_cap_mult,
        free_radius_abs_ratio=cfg.free_radius_abs_ratio,
        free_median_area_min=f_med_min,
        free_area_max=cfg.free_area_max,
        free_mean_reg_max_mult=f_reg_max,
        min_dist_rel_floor=cfg.min_dist_rel_floor,
        min_dist_abs_ratio=cfg.min_dist_abs_ratio,
    )


def _data_with_xy(ref_data: dict[str, Any], xy: np.ndarray, layers: Sequence[int] | np.ndarray | None = None) -> dict[str, Any]:
    out = copy.deepcopy(ref_data)
    for i, node in enumerate(out.get("nodes", ())):
        node["x"] = float(xy[i, 0])
        node["y"] = float(xy[i, 1])
    if layers is not None:
        for e_idx, edge in enumerate(out.get("hyperedges", ())):
            edge["layer"] = int(layers[e_idx])
    return out


def _extract_xy(data: dict[str, Any]) -> np.ndarray:
    nodes = data.get("nodes", ())
    if not nodes:
        return np.zeros((0, 2), dtype=np.float64)
    return np.asarray([(float(n["x"]), float(n["y"])) for n in nodes], dtype=np.float64)


def _extract_proximity_pairs(
    xy: np.ndarray,
    s_ref: float,
    *,
    radius_ratio: float = 0.025,
    max_pairs: int = 4000,
) -> tuple[np.ndarray, np.ndarray]:
    """Extract nearby vertex pairs for soft minimum-vertex-distance barrier."""
    if len(xy) < 2:
        return np.zeros(0, dtype=np.int32), np.zeros(0, dtype=np.int32)
    rad = float(radius_ratio) * s_ref
    pairs = list(cKDTree(xy).query_pairs(r=rad))
    if not pairs:
        return np.zeros(0, dtype=np.int32), np.zeros(0, dtype=np.int32)
    if len(pairs) > max_pairs:
        pairs.sort(key=lambda ab: float(np.sum((xy[ab[0]] - xy[ab[1]]) ** 2)))
        pairs = pairs[:max_pairs]
    pa = np.array([a for a, _ in pairs], dtype=np.int32)
    pb = np.array([b for _, b in pairs], dtype=np.int32)
    return pa, pb


def _build_kernel_face_params(
    checker: _FastFairnessChecker,
    cfg: CoUnfoldConfig,
) -> dict[str, np.ndarray]:
    """Build per-face quality-adaptive ARAP blend & soft fairness bounds."""
    n_edges = checker.n_edges
    reg_blend = np.zeros(n_edges, dtype=np.float64)
    face_target_area = np.zeros(n_edges, dtype=np.float64)
    face_area_min = np.zeros(n_edges, dtype=np.float64)
    face_area_max = np.zeros(n_edges, dtype=np.float64)

    mode = cfg.resolved_mode
    med_area = max(checker.med_ref_area, checker.min_valid_area)
    thr = float(cfg.distorted_reg_threshold)

    for pos, e_idx in enumerate(checker.valid_face_ids):
        r_area = float(checker.ref_areas[pos])
        r_reg = float(checker.ref_regs[pos])

        if mode == "bounded":
            # Pure ARAP preservation in Bounded mode avoids artificial shape-energy spikes,
            # and aligning per-face soft area_min above the global total/median floors (0.85 -> ~0.90)
            # prevents uniform-shrinking escape so L-BFGS-B unfolds by genuine XY translation.
            reg_blend[e_idx] = 0.0
            bounded_soft_min_ratio = max(
                float(cfg.bounded_area_bounds[0]) * 1.07,
                float(cfg.bounded_total_area_min) * 1.06,
                float(cfg.bounded_median_area_min) * 1.06,
            )
            face_area_min[e_idx] = max(checker.min_valid_area, bounded_soft_min_ratio * r_area)
            face_area_max[e_idx] = float(cfg.bounded_area_bounds[1]) * 0.96 * r_area
            face_target_area[e_idx] = r_area
        else:
            # Pure ARAP in Free mode avoids artificial regular-polygon shape residuals that
            # over-stiffen Phase-R recovery; chord compaction is handled by Cluster Detangler
            # and the soft area bounds below.
            reg_blend[e_idx] = 0.0
            r_floor = float(checker.free_r_floors[pos])
            a_floor = math.pi * (r_floor * r_floor)
            # Keep standard faces near median area while letting bloated chord faces compact cleanly.
            a_min_soft = max(a_floor * 1.12, 0.80 * min(r_area, med_area))
            face_area_min[e_idx] = min(r_area, max(checker.min_valid_area, a_min_soft))
            face_area_max[e_idx] = float(cfg.free_area_max) * 0.95 * r_area
            face_target_area[e_idx] = r_area

    return {
        "reg_blend": reg_blend,
        "face_target_area": face_target_area,
        "face_area_min": face_area_min,
        "face_area_max": face_area_max,
    }


def _build_lbfgs_bounds(
    checker: _FastFairnessChecker,
    frozen_mask: np.ndarray,
) -> list[tuple[float, float]]:
    """Construct box bounds intersecting D_pad with L_inf tau ball (and pinning frozen nodes)."""
    eps = 1e-6 * checker.s_ref
    bx0 = checker.canvas.xmin + eps
    bx1 = checker.canvas.xmax - eps
    by0 = checker.canvas.ymin + eps
    by1 = checker.canvas.ymax - eps
    bounds: list[tuple[float, float]] = []
    for i in range(checker.n_nodes):
        rx, ry = float(checker.ref_xy[i, 0]), float(checker.ref_xy[i, 1])
        if frozen_mask[i]:
            bounds.append((rx, rx))
            bounds.append((ry, ry))
            continue
        if checker.is_bounded and math.isfinite(checker.tau_abs):
            t_lim = float(checker.tau_abs)
            lx = max(bx0, rx - t_lim)
            ux = min(bx1, rx + t_lim)
            ly = max(by0, ry - t_lim)
            uy = min(by1, ry + t_lim)
            if lx > ux:
                lx = ux = min(bx1, max(bx0, rx))
            if ly > uy:
                ly = uy = min(by1, max(by0, ry))
            bounds.append((lx, ux))
            bounds.append((ly, uy))
        else:
            bounds.append((bx0, bx1))
            bounds.append((by0, by1))
    return bounds


def _build_blind_uniform_pairs(
    cur_data: dict[str, Any],
    checker: _FastFairnessChecker,
    *,
    bbox_expand_ratio: float = 0.06,
    pair_margin_ratio: float = 0.008,
    max_active_pairs: int = 40000,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Extract uniform-weight W_ij=0 active pairs without ANY Z-layer diagnostics."""
    diag = compute_layer_pressure_diagnostics(
        cur_data,
        layers=None,
        canvas=checker.canvas,
        pad_ratio=checker.cfg.pad_ratio,
        max_cliques=1,
        clique_slack=0,
        gamma_clq=0.0,
        gamma_pi=0.0,
        eta_sh=0.0,
        pair_margin_ratio=pair_margin_ratio,
        bbox_expand_ratio=bbox_expand_ratio,
        max_active_pairs=max_active_pairs,
        compute_exact_visibility=False,
    )
    pa = diag["pair_a"]
    pb = diag["pair_b"]
    pw = np.ones(len(pa), dtype=np.float64)
    pm = diag["pair_margin"]
    return pa, pb, pw, pm


def _compute_lbfgs_grad_scale(g0: np.ndarray, n_nodes: int, s_ref: float) -> float:
    """Compute outlier-robust L-BFGS-B objective scale so a single gradient spike cannot freeze large graphs."""
    gmax = float(np.abs(g0).max()) if len(g0) else 0.0
    eff_s = max(float(s_ref), 1e-6)
    if n_nodes >= 800 and len(g0) >= 2:
        gnorm = np.linalg.norm(g0.reshape(-1, 2), axis=1)
        nz = gnorm[gnorm > 1e-12]
        if len(nz) >= 10:
            g_p95 = float(np.percentile(nz, 95.0))
            g_rms = float(math.sqrt(float(np.mean(nz * nz))))
            g_ref = min(gmax, max(g_p95 * 1.5, g_rms * 2.0))
        else:
            g_ref = gmax
        return 1.0 / max(1.0, g_ref * 0.65 / eff_s)
    return 1.0 / max(1.0, gmax * 1.5 / eff_s)


def _run_elastic_to_rigid_unfolding(
    ref_data: dict[str, Any],
    start_xy: np.ndarray,
    checker: _FastFairnessChecker,
    cfg: CoUnfoldConfig,
    *,
    layers: np.ndarray | None,
    delta_vis: float,
    face_targets: np.ndarray | None = None,
    has_target: np.ndarray | None = None,
    detangler_accepted: bool = False,
    initial_diag: dict[str, Any] | None = None,
    blind: bool = False,
    seed_offset: int = 0,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Run Elastic-to-Rigid unfolding on sparse C++17 CoUnfoldKernel with guaranteed Triple Fairness."""
    t0 = time.perf_counter()
    if checker.n_nodes == 0 or len(checker.valid_face_ids) < 2:
        return start_xy.copy(), {"ran": False, "reason": "too_few_faces", "elapsed_seconds": 0.0}
    if checker.is_bounded and checker.tau_abs <= 0.0:
        return checker.ref_xy.copy(), {"ran": False, "reason": "tau_zero", "elapsed_seconds": 0.0}

    frozen_mask = np.zeros(checker.n_nodes, dtype=np.uint8)
    for v in checker.frozen_nodes:
        frozen_mask[int(v)] = 1

    fparams = _build_kernel_face_params(checker, cfg)
    bounds = _build_lbfgs_bounds(checker, frozen_mask)
    box_bounds = (
        checker.canvas.xmin,
        checker.canvas.xmax,
        checker.canvas.ymin,
        checker.canvas.ymax,
    )
    is_large = len(checker.valid_face_ids) >= 700
    eff_e_iters = min(int(cfg.phase_e_iters), 50) if is_large else int(cfg.phase_e_iters)
    eff_r_iters = min(int(cfg.phase_r_iters), 18) if is_large else int(cfg.phase_r_iters)
    eff_max_pairs = min(int(cfg.max_active_pairs), 15000) if is_large else int(cfg.max_active_pairs)
    w_anc = 0.0 if cfg.resolved_mode == "free" else float(cfg.w_anc_bounded)

    nz_dmin = checker.ref_dmin[checker.ref_dmin > 1e-12 * checker.s_ref]
    med_dmin = float(np.median(nz_dmin)) if len(nz_dmin) else (1e-3 * checker.s_ref)
    min_vertex_dist = max(2e-4 * checker.s_ref, 0.45 * med_dmin)
    min_edge_len = max(5e-4 * checker.s_ref, 0.25 * med_dmin)

    # Build schedule: Elastic-to-Rigid (4 sub-stages) vs single-stage fixed-rigidity ablation.
    eff_e_guard = max(float(cfg.phase_e_guard), 7.0) if is_large else float(cfg.phase_e_guard)
    eff_r_guard = max(float(cfg.phase_r_guard), 36.0) if is_large else float(cfg.phase_r_guard)
    if cfg.enable_elastic_to_rigid:
        schedule: list[tuple[str, float, float, float, float, int]] = []
        for idx_e, w_rig in enumerate(cfg.phase_e_rigid):
            schedule.append((f"phase_e_{idx_e}", float(cfg.w_sep), float(w_rig), eff_e_guard, 15.0, eff_e_iters))
        r_sep_scales = (0.95, 0.85)
        r_guard_scales = (1.0, 1.8)
        for idx_r, w_rig in enumerate(cfg.phase_r_rigid):
            s_mult = r_sep_scales[min(idx_r, len(r_sep_scales) - 1)]
            g_mult = r_guard_scales[min(idx_r, len(r_guard_scales) - 1)]
            schedule.append((
                f"phase_r_{idx_r}",
                float(cfg.w_sep) * s_mult,
                float(w_rig),
                eff_r_guard * g_mult,
                40.0,
                eff_r_iters,
            ))
    else:
        schedule = [(
            "single_fixed_rigid",
            float(cfg.w_sep),
            float(cfg.single_stage_rigid),
            float(cfg.single_stage_guard),
            30.0,
            eff_e_iters + eff_r_iters,
        )]

    work_xy = checker.project_xy(start_xy)
    stage_logs: list[dict[str, Any]] = []
    face_z = np.asarray(layers, dtype=np.float64) if layers is not None else np.zeros(checker.n_edges, dtype=np.float64)

    with CoUnfoldKernel.from_hypergraph(
        ref_data,
        frozen_mask=frozen_mask,
        s_ref=checker.s_ref,
        library_path=cfg.kernel_library,
        auto_build=False,
    ) as kernel:
        cached_diag_st: dict[str, Any] | None = None
        last_stage_disp: float = 0.0
        for st_idx, (st_name, st_w_sep, st_w_rig, st_w_guard, st_w_flip, st_iters) in enumerate(schedule):
            st_t0 = time.perf_counter()
            cur_data_st = _data_with_xy(ref_data, work_xy)

            if blind:
                pa, pb, pw, pm = _build_blind_uniform_pairs(
                    cur_data_st,
                    checker,
                    bbox_expand_ratio=cfg.bbox_expand_ratio,
                    max_active_pairs=eff_max_pairs,
                )
                fp = None
                ft = None
                ht = None
                rg = None
                gb = None
                eff_w_void = 0.0
                eff_w_can = 0.0
                cu = cv = cw = None
            else:
                if st_idx == 0 and initial_diag is not None:
                    diag_st = initial_diag
                elif is_large and cached_diag_st is not None and st_idx in (1, 3) and last_stage_disp < 0.035:
                    diag_st = cached_diag_st
                else:
                    diag_st = compute_layer_pressure_diagnostics(
                        cur_data_st,
                        layers=layers,
                        delta_vis=delta_vis,
                        canvas=checker.canvas,
                        pad_ratio=cfg.pad_ratio,
                        max_cliques=cfg.max_cliques,
                        clique_slack=cfg.clique_slack,
                        grid_size=cfg.grid_size,
                        bbox_expand_ratio=cfg.bbox_expand_ratio,
                        max_active_pairs=eff_max_pairs,
                        max_canopy_pairs=cfg.max_canopy_pairs,
                        compute_exact_visibility=False,
                        seed=cfg.seed + seed_offset + st_idx * 31,
                    )
                cached_diag_st = diag_st
                pa = diag_st["pair_a"]
                pb = diag_st["pair_b"]
                pm = diag_st["pair_margin"]
                if cfg.enable_layer_pressure:
                    pw = diag_st["pair_weight"]
                else:
                    # Ablation: uniform weight 1.0 on W_ij=0 pairs only (drop pressure weighting).
                    w0_mask = np.array(
                        [checker.edge_node_sets[int(a)].isdisjoint(checker.edge_node_sets[int(b)]) for a, b in zip(pa, pb)],
                        dtype=bool,
                    )
                    pa = pa[w0_mask]
                    pb = pb[w0_mask]
                    pm = pm[w0_mask]
                    pw = np.ones(len(pa), dtype=np.float64)

                if cfg.enable_void_potential:
                    fp = diag_st["face_pressure"]
                    ft = face_targets
                    ht = has_target
                    rg = diag_st["rho_smooth"]
                    gb = box_bounds
                    eff_w_void = float(cfg.w_void) * (1.0 if st_name.startswith("phase_e") else 0.20)
                else:
                    fp = ft = ht = rg = gb = None
                    eff_w_void = 0.0

                if cfg.enable_canopy_sep and layers is not None and len(diag_st["can_u"]) > 0:
                    cu = diag_st["can_u"]
                    cv = diag_st["can_v"]
                    cw = diag_st["can_weight"]
                    # Decouple Phase E (pure 2D clique unfolding; suppress stale-layer canopy interference)
                    # from Phase R (4-azimuth oblique canopy consolidation on the unfolded geometry).
                    eff_w_can = float(cfg.w_can) * (0.10 if st_name.startswith("phase_e") else 1.25)
                else:
                    cu = cv = cw = None
                    eff_w_can = 0.0

            pxa, pxb = _extract_proximity_pairs(work_xy, checker.s_ref)
            eff_w_tgt = (
                (float(cfg.w_tgt) * (0.25 if detangler_accepted else 1.0))
                if (ft is not None and ht is not None)
                else 0.0
            )
            eval_kwargs: dict[str, Any] = {
                "pair_a": pa,
                "pair_b": pb,
                "pair_weight": pw,
                "pair_margin": pm,
                "w_sep": st_w_sep,
                "w_void": eff_w_void,
                "w_tgt": eff_w_tgt,
                "w_grid": float(cfg.w_grid) if rg is not None else 0.0,
                "face_pressure": fp,
                "face_target_xy": ft,
                "has_target": ht,
                "rho_grid": rg,
                "grid_bounds": gb,
                "w_can": eff_w_can,
                "delta_vis": float(delta_vis),
                "elevation_deg": 35.0,
                "face_z": face_z if eff_w_can > 0.0 else None,
                "can_u": cu,
                "can_v": cv,
                "can_weight": cw,
                "w_rigid": st_w_rig,
                "reg_blend": fparams["reg_blend"],
                "face_target_area": fparams["face_target_area"],
                "w_guard": st_w_guard,
                "w_flip_mult": st_w_flip,
                "min_edge_len": min_edge_len,
                "face_area_min": fparams["face_area_min"],
                "face_area_max": fparams["face_area_max"],
                "prox_a": pxa,
                "prox_b": pxb,
                "min_vertex_dist": min_vertex_dist,
                "w_box": float(cfg.w_box),
                "box_bounds": box_bounds,
                "w_anc": w_anc,
            }

            x0 = work_xy.ravel().copy()
            e0, g0, terms0 = kernel.evaluate(x0, return_grad=True, **eval_kwargs)
            assert g0 is not None
            scale = _compute_lbfgs_grad_scale(g0, checker.n_nodes, checker.s_ref)

            def _scaled_obj(x_flat: np.ndarray, kw: dict[str, Any] = eval_kwargs, sc: float = scale) -> tuple[float, np.ndarray]:
                ev, gr, _ = kernel.evaluate(x_flat, return_grad=True, **kw)
                assert gr is not None
                return float(ev) * sc, gr * sc

            res = minimize(
                _scaled_obj,
                x0,
                jac=True,
                method="L-BFGS-B",
                bounds=bounds,
                options={"maxiter": int(st_iters), "maxls": 25, "ftol": 1e-11, "gtol": 1e-9},
            )
            cand_st = checker.project_xy(res.x.reshape(-1, 2))
            last_stage_disp = float(np.linalg.norm(cand_st - work_xy, axis=1).max() / checker.s_ref) if checker.n_nodes else 0.0
            e1, _, terms1 = kernel.evaluate(cand_st.ravel(), return_grad=False, **eval_kwargs)
            work_xy = cand_st
            stage_logs.append({
                "stage": st_name,
                "pair_count": int(len(pa)),
                "canopy_count": 0 if cu is None else int(len(cu)),
                "nit": int(getattr(res, "nit", 0)),
                "energy_before": float(e0),
                "energy_after": float(e1),
                "terms_after": terms1,
                "elapsed_seconds": float(time.perf_counter() - st_t0),
            })

    # Exact Triple-Fairness projection & zero-violation selective repair / line search.
    safe_start = checker.project_xy(start_xy)
    final_xy = safe_start.copy()
    chosen_alpha = 0.0
    repair_passed = False

    # Evaluate progress using weighted overlap objective to prefer largest safe unfolding step.
    start_chk = checker.check(safe_start)
    unit_pi = np.ones(checker.n_edges, dtype=np.float64) * 0.5
    start_obj = _evaluate_overlap_objective(checker, start_chk["polys"], unit_pi)

    best_safe_xy: np.ndarray | None = None
    best_safe_score: tuple[int, float] | None = None
    repair_anchors: list[np.ndarray] = [safe_start]
    if float(np.linalg.norm(safe_start - checker.ref_xy, axis=1).max() / checker.s_ref) > 1e-6:
        # Fallback anchor nudged 4% toward P^(0) prevents stalling when safe_start sits on a fairness cliff.
        repair_anchors.append(checker.project_xy(0.96 * safe_start + 0.04 * checker.ref_xy))

    for anchor_xy in repair_anchors:
        for alpha in (1.0, 0.85, 0.70, 0.55, 0.40, 0.25, 0.15, 0.08, 0.04, 0.02):
            trial = safe_start + alpha * (work_xy - safe_start)
            rep_xy, chk = _repair_candidate_xy(checker, anchor_xy, trial, max_repair_passes=12)
            if not chk["passed"]:
                continue
            disp_step = float(np.linalg.norm(rep_xy - safe_start, axis=1).max() / checker.s_ref)
            if disp_step <= 1e-8:
                continue
            obj = _evaluate_overlap_objective(checker, chk["polys"], unit_pi)
            score = (int(obj["omega"]), float(obj["weighted_overlap"]))
            if best_safe_score is None or score < best_safe_score:
                best_safe_score = score
                best_safe_xy = rep_xy
                chosen_alpha = float(alpha)
                repair_passed = True
            # Accept immediately on full/near-full step if overlap did not regress.
            if alpha >= 0.70 and (
                obj["omega"] < start_obj["omega"]
                or obj["weighted_overlap"] < start_obj["weighted_overlap"]
                or (not blind and obj["omega"] == start_obj["omega"] and obj["weighted_overlap"] <= start_obj["weighted_overlap"] * 1.03)
            ):
                break
        if best_safe_xy is not None:
            break

    if best_safe_xy is not None:
        final_xy = best_safe_xy

    max_disp_step = float(np.linalg.norm(final_xy - safe_start, axis=1).max() / checker.s_ref) if checker.n_nodes else 0.0
    max_disp_ref = float(np.linalg.norm(final_xy - checker.ref_xy, axis=1).max() / checker.s_ref) if checker.n_nodes else 0.0
    return final_xy, {
        "ran": True,
        "blind": bool(blind),
        "elastic_to_rigid": bool(cfg.enable_elastic_to_rigid),
        "repair_passed": bool(repair_passed),
        "chosen_alpha": float(chosen_alpha),
        "max_disp_from_start": float(max_disp_step),
        "max_disp_from_ref": float(max_disp_ref),
        "stages": stage_logs,
        "elapsed_seconds": float(time.perf_counter() - t0),
    }


def _apply_safe_local_polish(
    ref_data: dict[str, Any],
    cur_xy: np.ndarray,
    cur_z: dict[str, Any],
    checker: _FastFairnessChecker,
    cfg: CoUnfoldConfig,
    delta_vis: float,
    round_idx: int,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Step 3a: Apply local 3-operator precision polish while strictly preserving Triple Fairness."""
    if (
        not cfg.enable_local_polish
        or checker.n_nodes == 0
        or len(checker.valid_face_ids) < 2
        or len(checker.valid_face_ids) >= 700
    ):
        return cur_xy, {"ran": False, "accepted_moves": 0}
    tau_local = 0.06 if cfg.resolved_mode == "free" else min(0.04, float(cfg.tau))
    if tau_local <= 0.0:
        return cur_xy, {"ran": False, "accepted_moves": 0}

    cur_data = _data_with_xy(ref_data, cur_xy)
    z_cfg = _to_z_driven_cfg(cfg, tau_local=tau_local)
    ws = BoundedXYWorkspace(cur_data, z_cfg)
    layers = cur_z["layers"]
    _, near_clq = extract_bounded_near_max_cliques(
        cur_z["problem"],
        layers=layers,
        max_cliques=cfg.max_cliques,
        slack=cfg.clique_slack,
        seed=cfg.seed + round_idx * 131,
    )
    cb_st = run_clique_breaker(ws, near_clq, layers, delta_vis)
    cb_xy = ws.cur_xy.copy()
    pp_st = run_piercing_pushout(ws, layers, delta_vis, max_attempts=48, max_passes=1)
    cs_st = run_canopy_slide(ws, layers, delta_vis)
    total_moves = int(cb_st["accepted_moves"] + pp_st["accepted_moves"] + cs_st["accepted_moves"])
    if total_moves == 0:
        return cur_xy, {
            "ran": True,
            "accepted_moves": 0,
            "clique_breaker": cb_st,
            "piercing_pushout": pp_st,
            "canopy_slide": cs_st,
        }

    # Verify polished coordinates against Triple Fairness relative to ORIGINAL P^(0)
    # without regressing clique number omega.
    base_chk = checker.check(cur_xy)
    unit_pi = np.ones(checker.n_edges, dtype=np.float64) * 0.5
    base_obj = _evaluate_overlap_objective(checker, base_chk["polys"], unit_pi) if base_chk["passed"] else None

    # Tier 1: Full polish batch; Tier 2: Clique-Breaker-only snapshot if full batch hit fairness walls.
    candidate_batches: list[tuple[str, np.ndarray]] = [("all", ws.cur_xy)]
    if int(cb_st["accepted_moves"]) > 0 and float(np.linalg.norm(cb_xy - cur_xy, axis=1).max() / checker.s_ref) > 1e-8:
        candidate_batches.append(("clique_breaker_only", cb_xy))

    for batch_tag, target_xy in candidate_batches:
        for alpha in (1.0, 0.75, 0.5, 0.25):
            trial = cur_xy + alpha * (target_xy - cur_xy)
            polished_xy, chk = _repair_candidate_xy(checker, cur_xy, trial, max_repair_passes=14)
            if not chk["passed"]:
                continue
            if float(np.linalg.norm(polished_xy - cur_xy, axis=1).max() / checker.s_ref) <= 1e-8:
                continue
            if base_obj is not None:
                pol_obj = _evaluate_overlap_objective(checker, chk["polys"], unit_pi)
                if pol_obj["omega"] > base_obj["omega"]:
                    continue
            return polished_xy, {
                "ran": True,
                "accepted_moves": total_moves,
                "alpha": float(alpha),
                "batch": batch_tag,
                "clique_breaker": cb_st,
                "piercing_pushout": pp_st,
                "canopy_slide": cs_st,
            }

    # Tier 3: Incremental per-vertex greedy acceptance so a single boundary-touching vertex
    # cannot discard dozens of valid clique-breaking / piercing-pushout moves (especially in Free mode).
    if base_chk["passed"]:
        for batch_tag, target_xy in reversed(candidate_batches):
            delta_v = np.linalg.norm(target_xy - cur_xy, axis=1)
            moved_v = [int(i) for i in np.flatnonzero(delta_v > 1e-9 * checker.s_ref).tolist() if int(i) not in checker.frozen_nodes]
            if not moved_v:
                continue
            moved_v.sort(key=lambda i: (-float(delta_v[i]), i))
            acc_xy = cur_xy.copy()
            acc_chk = base_chk
            kept_nodes = 0
            for v in moved_v:
                prop_xy = acc_xy.copy()
                prop_xy[v] = target_xy[v]
                prop_xy = checker.project_xy(prop_xy)
                chk_v = checker.check(prop_xy, base_chk=acc_chk, moved_nodes={v})
                if chk_v["passed"]:
                    acc_xy = prop_xy
                    acc_chk = chk_v
                    kept_nodes += 1
            if kept_nodes > 0 and float(np.linalg.norm(acc_xy - cur_xy, axis=1).max() / checker.s_ref) > 1e-8:
                if base_obj is not None:
                    pol_obj = _evaluate_overlap_objective(checker, acc_chk["polys"], unit_pi)
                    if pol_obj["omega"] > base_obj["omega"]:
                        continue
                return acc_xy, {
                    "ran": True,
                    "accepted_moves": kept_nodes,
                    "alpha": 1.0,
                    "batch": f"{batch_tag}_per_vertex",
                    "clique_breaker": cb_st,
                    "piercing_pushout": pp_st,
                    "canopy_slide": cs_st,
                }

    return cur_xy, {
        "ran": True,
        "accepted_moves": 0,
        "reverted_by_fairness": True,
        "clique_breaker": cb_st,
        "piercing_pushout": pp_st,
        "canopy_slide": cs_st,
    }


def _apply_safe_post_z_canopy_polish(
    ref_data: dict[str, Any],
    cur_xy: np.ndarray,
    cand_z: dict[str, Any],
    checker: _FastFairnessChecker,
    cfg: CoUnfoldConfig,
    delta_vis: float,
) -> tuple[np.ndarray, dict[str, Any], dict[str, Any]]:
    """Post-Z 4-azimuth oblique canopy separation on fixed layers with strict zero same-layer collision."""
    t0 = time.perf_counter()
    if (
        not cfg.enable_canopy_sep
        or checker.n_nodes == 0
        or len(checker.valid_face_ids) < 2
        or (checker.is_bounded and checker.tau_abs <= 0.0)
    ):
        return cur_xy, cand_z, {"ran": False, "applied": False}

    layers = np.asarray(cand_z["layers"], dtype=np.int64)
    work_xy = cur_xy.copy()
    work_z = cand_z
    is_large = len(checker.valid_face_ids) >= 700
    max_passes = 1 if is_large else 2
    max_iters = 18 if is_large else 35

    frozen_mask = np.zeros(checker.n_nodes, dtype=np.uint8)
    for v in checker.frozen_nodes:
        frozen_mask[int(v)] = 1
    fparams = _build_kernel_face_params(checker, cfg)
    bounds = _build_lbfgs_bounds(checker, frozen_mask)
    box_bounds = (checker.canvas.xmin, checker.canvas.xmax, checker.canvas.ymin, checker.canvas.ymax)
    nz_dmin = checker.ref_dmin[checker.ref_dmin > 1e-12 * checker.s_ref]
    med_dmin = float(np.median(nz_dmin)) if len(nz_dmin) else (1e-3 * checker.s_ref)
    min_vertex_dist = max(2e-4 * checker.s_ref, 0.45 * med_dmin)
    min_edge_len = max(5e-4 * checker.s_ref, 0.25 * med_dmin)

    orig_mvar = float(cand_z["vis"]["mvar"])
    total_can_pairs = 0
    passes_applied = 0

    with CoUnfoldKernel.from_hypergraph(
        ref_data,
        frozen_mask=frozen_mask,
        s_ref=checker.s_ref,
        library_path=cfg.kernel_library,
        auto_build=False,
    ) as kernel:
        for _pass_idx in range(max_passes):
            cur_chk = checker.check(work_xy)
            if not cur_chk["passed"]:
                break

            can_u, can_v, can_w = _extract_canopy_pairs_fast(
                cur_chk["polys"],
                checker.valid_face_ids,
                checker.edge_node_sets,
                layers,
                work_xy,
                delta_vis,
                canopy_mu=cfg.canopy_mu,
                max_pairs=cfg.max_canopy_pairs,
            )
            if len(can_u) == 0:
                break
            total_can_pairs = max(total_can_pairs, int(len(can_u)))

            # Build near-contact same-layer barrier pairs so fixed layers stay strictly overlap-free.
            expand = 0.045 * checker.s_ref
            valid_ids = checker.valid_face_ids
            boxes = []
            for eid in valid_ids:
                b = cur_chk["polys"][eid].bounds
                boxes.append(shapely_box(b[0] - expand, b[1] - expand, b[2] + expand, b[3] + expand))
            l_idx, r_idx = STRtree(boxes).query(boxes, predicate="intersects")
            same_a: list[int] = []
            same_b: list[int] = []
            for li, ri in zip(l_idx.tolist(), r_idx.tolist(), strict=True):
                if li >= ri:
                    continue
                ea = valid_ids[li]
                eb = valid_ids[ri]
                if layers[ea] == layers[eb]:
                    same_a.append(ea)
                    same_b.append(eb)
                    if len(same_a) >= 18000:
                        break

            pa = np.asarray(same_a, dtype=np.int32)
            pb = np.asarray(same_b, dtype=np.int32)
            pw = np.ones(len(pa), dtype=np.float64)
            pm = np.full(len(pa), 0.008 * checker.s_ref, dtype=np.float64)
            pxa, pxb = _extract_proximity_pairs(work_xy, checker.s_ref)

            eval_kwargs: dict[str, Any] = {
                "pair_a": pa,
                "pair_b": pb,
                "pair_weight": pw,
                "pair_margin": pm,
                "w_sep": 16.0 if len(pa) > 0 else 0.0,
                "w_void": 0.0,
                "w_tgt": 0.0,
                "w_grid": 0.0,
                "face_pressure": None,
                "face_target_xy": None,
                "has_target": None,
                "rho_grid": None,
                "grid_bounds": None,
                "w_can": float(cfg.w_can) * 2.2,
                "delta_vis": float(delta_vis),
                "elevation_deg": 35.0,
                "face_z": layers.astype(np.float64),
                "can_u": can_u,
                "can_v": can_v,
                "can_weight": can_w,
                "w_rigid": 2.5,
                "reg_blend": fparams["reg_blend"],
                "face_target_area": fparams["face_target_area"],
                "w_guard": 32.0,
                "w_flip_mult": 40.0,
                "min_edge_len": min_edge_len,
                "face_area_min": fparams["face_area_min"],
                "face_area_max": fparams["face_area_max"],
                "prox_a": pxa,
                "prox_b": pxb,
                "min_vertex_dist": min_vertex_dist,
                "w_box": float(cfg.w_box),
                "box_bounds": box_bounds,
                "w_anc": 0.0 if cfg.resolved_mode == "free" else max(0.04, float(cfg.w_anc_bounded)),
            }

            x0 = work_xy.ravel().copy()
            _, g0, _ = kernel.evaluate(x0, return_grad=True, **eval_kwargs)
            assert g0 is not None
            scale = _compute_lbfgs_grad_scale(g0, checker.n_nodes, checker.s_ref)

            def _obj(x_flat: np.ndarray, kw: dict[str, Any] = eval_kwargs, sc: float = scale) -> tuple[float, np.ndarray]:
                ev, gr, _ = kernel.evaluate(x_flat, return_grad=True, **kw)
                assert gr is not None
                return float(ev) * sc, gr * sc

            res = minimize(
                _obj,
                x0,
                jac=True,
                method="L-BFGS-B",
                bounds=bounds,
                options={"maxiter": max_iters, "maxls": 20, "ftol": 1e-10, "gtol": 1e-8},
            )
            prop_xy = checker.project_xy(res.x.reshape(-1, 2))

            base_vis = work_z["vis"]
            pass_best_xy: np.ndarray | None = None
            pass_best_z: dict[str, Any] | None = None
            best_mvar = float(base_vis["mvar"])
            p_tol = max(1, int(0.05 * max(1, int(base_vis["penetration_count"]))))

            for alpha in (1.0, 0.70, 0.45, 0.25):
                trial = work_xy + alpha * (prop_xy - work_xy)
                rep_xy, chk = _repair_candidate_xy(checker, work_xy, trial, max_repair_passes=8)
                if not chk["passed"]:
                    continue
                if float(np.linalg.norm(rep_xy - work_xy, axis=1).max() / checker.s_ref) <= 1e-8:
                    continue
                post_data = _data_with_xy(ref_data, rep_xy, layers)
                post_ov = extract_overlaps_strtree(post_data)
                if any(layers[a] == layers[b] for a, b in post_ov):
                    continue
                post_vis = evaluate_visibility(
                    post_data,
                    layers=layers,
                    layer_heights=None,
                    z_step_ratio=delta_vis,
                    overlaps=post_ov,
                    penetration_mode=cfg.penetration_mode,
                )
                if (
                    post_vis["overlap_violation_count"] == 0
                    and float(post_vis["mvar"]) > best_mvar + 1e-4
                    and int(post_vis["penetration_count"]) <= int(base_vis["penetration_count"]) + p_tol
                    and float(post_vis["b_phys"]) <= float(base_vis["b_phys"]) * 1.03 + 1e-9
                ):
                    post_prob = prepare_problem(post_data, reg=cfg.reg, overlaps=post_ov)
                    updated_z = dict(work_z)
                    updated_z["layout"] = post_data
                    updated_z["overlaps"] = post_ov
                    updated_z["problem"] = post_prob
                    updated_z["omega"] = (
                        len(clique_witness(post_prob.adjacency, max(1, work_z["k_dsatur"])))
                        if post_prob.n > 0
                        else 0
                    )
                    updated_z["vis"] = post_vis
                    pass_best_xy = rep_xy
                    pass_best_z = updated_z
                    best_mvar = float(post_vis["mvar"])
                    if alpha >= 0.70:
                        break

            if pass_best_xy is not None and pass_best_z is not None:
                work_xy = pass_best_xy
                work_z = pass_best_z
                passes_applied += 1
            else:
                break

    if passes_applied > 0:
        return work_xy, work_z, {
            "ran": True,
            "applied": True,
            "passes_applied": passes_applied,
            "canopy_pairs": total_can_pairs,
            "mvar_before": orig_mvar,
            "mvar_after": float(work_z["vis"]["mvar"]),
            "elapsed_seconds": float(time.perf_counter() - t0),
        }
    return cur_xy, cand_z, {
        "ran": True,
        "applied": False,
        "passes_applied": 0,
        "canopy_pairs": total_can_pairs,
        "elapsed_seconds": float(time.perf_counter() - t0),
    }


def _apply_safe_post_z_piercing(
    ref_data: dict[str, Any],
    cur_xy: np.ndarray,
    cand_z: dict[str, Any],
    checker: _FastFairnessChecker,
    cfg: CoUnfoldConfig,
    delta_vis: float,
) -> tuple[np.ndarray, dict[str, Any], dict[str, Any]]:
    """Safe Post-Z Piercing-Pushout with same-layer zero-overlap and Triple Fairness verification."""
    if not cfg.enable_local_polish or int(cand_z["vis"]["penetration_count"]) <= 0:
        return cur_xy, cand_z, {"attempted": 0, "eliminated": 0, "applied": False}
    tau_local = 0.03 if cfg.resolved_mode == "free" else min(0.03, float(cfg.tau))
    if tau_local <= 0.0:
        return cur_xy, cand_z, {"attempted": 0, "eliminated": 0, "applied": False}

    is_large = len(checker.valid_face_ids) >= 700
    cur_data = _data_with_xy(ref_data, cur_xy, cand_z["layers"])
    z_cfg = _to_z_driven_cfg(cfg, tau_local=tau_local)
    ws = BoundedXYWorkspace(cur_data, z_cfg)
    p_st = run_piercing_pushout(
        ws,
        cand_z["layers"],
        delta_vis,
        max_attempts=24 if is_large else 96,
        max_passes=1 if is_large else 2,
        forbid_same_layer_overlap=True,
    )
    if p_st["accepted_moves"] <= 0:
        return cur_xy, cand_z, {"attempted": int(p_st["attempted"]), "eliminated": 0, "applied": False}

    post_xy = checker.project_xy(ws.cur_xy)
    chk = checker.check(post_xy)
    if not chk["passed"]:
        return cur_xy, cand_z, {"attempted": int(p_st["attempted"]), "eliminated": 0, "applied": False}

    post_data = _data_with_xy(ref_data, post_xy, cand_z["layers"])
    post_ov = extract_overlaps_strtree(post_data)
    post_vis = evaluate_visibility(
        post_data,
        layers=cand_z["layers"],
        layer_heights=None,
        z_step_ratio=delta_vis,
        overlaps=post_ov,
        penetration_mode=cfg.penetration_mode,
    )
    if (
        post_vis["overlap_violation_count"] == 0
        and post_vis["penetration_count"] < cand_z["vis"]["penetration_count"]
        and post_vis["mvar"] >= cand_z["vis"]["mvar"] - 5e-4
        and post_vis["b_phys"] <= cand_z["vis"]["b_phys"] * 1.005 + 1e-9
    ):
        reduced = int(cand_z["vis"]["penetration_count"]) - int(post_vis["penetration_count"])
        post_prob = prepare_problem(post_data, reg=cfg.reg, overlaps=post_ov)
        updated_z = dict(cand_z)
        updated_z["layout"] = post_data
        updated_z["overlaps"] = post_ov
        updated_z["problem"] = post_prob
        updated_z["omega"] = (
            len(clique_witness(post_prob.adjacency, max(1, cand_z["k_dsatur"])))
            if post_prob.n > 0
            else 0
        )
        updated_z["vis"] = post_vis
        return post_xy, updated_z, {
            "attempted": int(p_st["attempted"]),
            "eliminated": reduced,
            "applied": True,
        }
    return cur_xy, cand_z, {"attempted": int(p_st["attempted"]), "eliminated": 0, "applied": False}


def passes_co_unfolding_gate(
    best_vis: dict[str, Any],
    cand_vis: dict[str, Any],
    *,
    mode: str,
    triple_fairness_passed: bool,
) -> tuple[bool, str]:
    """Deterministic Co-Unfolding acceptance gate (research_plan_revision.md Rev. 3 §3.3 Step 3c)."""
    if not triple_fairness_passed:
        return False, "triple_fairness_failed"
    if int(cand_vis["overlap_violation_count"]) != 0:
        return False, "overlap_violation"

    k_best = int(best_vis["used_layer_count"])
    k_cand = int(cand_vis["used_layer_count"])
    mvar_best = float(best_vis["mvar"])
    mvar_cand = float(cand_vis["mvar"])
    sop_best = int(best_vis["sop50"])
    sop_cand = int(cand_vis["sop50"])
    b_best = float(best_vis["b_phys"])
    b_cand = float(cand_vis["b_phys"])
    p_best = int(best_vis["penetration_count"])
    p_cand = int(cand_vis["penetration_count"])

    if k_cand < k_best:
        dk = k_best - k_cand
        if mode == "bounded":
            mvar_ok = mvar_cand >= mvar_best - min(0.015, 0.005 * dk) - 1e-12
            b_ok = b_cand <= b_best * (1.0 + min(0.15, 0.04 * dk)) + 1e-9
            if mvar_ok and b_ok:
                return True, "bounded_layer_reduction_accepted"
            return False, "bounded_layer_reduction_blocked_by_guard"
        # Free mode (§3.3 Step 3c)
        mvar_ok = mvar_cand >= mvar_best - 0.010 - 1e-12
        strong_ok = (k_cand <= k_best - 2) or (mvar_cand >= mvar_best - 1e-9)
        b_ok = b_cand <= b_best * 1.15 + 1e-9
        if mvar_ok and strong_ok and b_ok:
            return True, "free_layer_reduction_accepted"
        return False, "free_layer_reduction_blocked_by_guard"

    if k_cand == k_best:
        if (
            mvar_cand > mvar_best + 1e-4
            and sop_cand <= sop_best
            and p_cand <= p_best
            and b_cand <= b_best * 1.03 + 1e-9
        ):
            return True, "same_k_mvar_improved"
        if (
            mvar_cand >= mvar_best + 0.005
            and sop_cand <= sop_best + max(2, int(0.15 * max(1, sop_best)))
            and p_cand <= p_best
            and b_cand <= b_best * 1.03 + 1e-9
        ):
            return True, "same_k_strong_mvar_improved"
        if (
            p_cand < p_best
            and mvar_cand >= mvar_best - 1e-5
            and sop_cand <= sop_best
            and b_cand <= b_best + 1e-9
        ):
            return True, "same_k_piercing_improved"
        return False, "same_k_not_improved"

    return False, "layer_count_increased"


def _finalize_co_unfolding_result(
    ref_data: dict[str, Any],
    best_z: dict[str, Any],
    *,
    k_ref: int,
    delta_vis: float,
    cfg: CoUnfoldConfig,
    method_tag: str,
    started_at: float,
    round_history: list[dict[str, Any]],
    extra_meta: dict[str, Any] | None = None,
    require_triple_fairness: bool = True,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run Stage-2 Water-Filling Adaptive Z-Spacing and full independent audits (Step 4)."""
    best_layout = best_z["layout"]
    layers = best_z["layers"]
    indep_overlaps = extract_overlaps_independent(best_layout)

    spacing = solve_adaptive_z_spacing(
        best_layout,
        layers=layers,
        delta_min=cfg.adaptive_delta_min,
        delta_max=cfg.adaptive_delta_max,
        beta_pil=cfg.adaptive_beta_pil,
        beta_reg=cfg.adaptive_beta_reg,
        mu=cfg.canopy_mu,
        eta=cfg.canopy_eta,
        penetration_mode=cfg.penetration_mode,
        z_step_ratio=delta_vis,
    )
    final_layout = attach_z_spacing_to_layout(
        best_layout,
        spacing,
        mode="adaptive",
        z_step_ratio=delta_vis,
        k_ref=k_ref,
    )
    if cfg.include_initial_nodes:
        final_layout = attach_initial_nodes_to_layout(final_layout, ref_data, inplace=True)

    vis_uniform = evaluate_visibility(
        best_layout,
        layers=layers,
        layer_heights=None,
        z_step_ratio=delta_vis,
        overlaps=indep_overlaps,
        penetration_mode=cfg.penetration_mode,
    )
    vis_adaptive = evaluate_visibility(
        final_layout,
        layers=layers,
        layer_heights=spacing["layer_heights"],
        z_step_ratio=delta_vis,
        overlaps=indep_overlaps,
        penetration_mode=cfg.penetration_mode,
    )
    zslice_uniform = evaluate_z_slice_window_visibility(
        best_layout,
        layers=layers,
        layer_heights=None,
        window_size=DEFAULT_SLICE_WINDOW,
        z_step_ratio=delta_vis,
    )
    zslice_adaptive = evaluate_z_slice_window_visibility(
        final_layout,
        layers=layers,
        layer_heights=spacing["layer_heights"],
        window_size=DEFAULT_SLICE_WINDOW,
        z_step_ratio=delta_vis,
    )
    mode = cfg.resolved_mode
    tf = evaluate_triple_fairness(
        ref_data,
        final_layout,
        mode=mode,
        tau=None if mode == "free" else float(cfg.tau),
        k_ref=k_ref,
        delta_vis=delta_vis,
        pad_ratio=cfg.pad_ratio,
        require_z_spacing=True,
        bounded_area_bounds=cfg.bounded_area_bounds,
        bounded_total_area_min=cfg.bounded_total_area_min,
        bounded_median_area_min=cfg.bounded_median_area_min,
        free_radius_rel_floor=cfg.free_radius_rel_floor,
        free_radius_cap_mult=cfg.free_radius_cap_mult,
        free_radius_abs_ratio=cfg.free_radius_abs_ratio,
        free_median_area_min=cfg.free_median_area_min,
        free_area_max=cfg.free_area_max,
        free_mean_reg_max_mult=cfg.free_mean_reg_max_mult,
        max_span_ratio=cfg.max_span_ratio,
        min_dist_rel_floor=cfg.min_dist_rel_floor,
        min_dist_abs_ratio=cfg.min_dist_abs_ratio,
    )

    edge_sets = [frozenset(e.get("nodes", ())) for e in final_layout.get("hyperedges", ())]
    w0_final = sum(1 for a, b in indep_overlaps if edge_sets[a].isdisjoint(edge_sets[b]))

    z_verified = bool(
        vis_adaptive["overlap_violation_count"] == 0
        and vis_adaptive["height_order_violation_count"] == 0
        and spacing["kkt_residual"]["max_residual"] < 1e-10
    )
    verified = bool(z_verified and (tf["triple_fairness_passed"] or not require_triple_fairness))

    report: dict[str, Any] = {
        "method": method_tag,
        "mode": mode,
        "verified": verified,
        "z_verified": z_verified,
        "k_ref": int(k_ref),
        "delta_vis": float(delta_vis),
        "tau": None if math.isinf(cfg.tau) else float(cfg.tau),
        "tau_is_inf": bool(math.isinf(cfg.tau)),
        "omega": int(best_z["omega"]),
        "total_overlaps": len(indep_overlaps),
        "nonsharing_overlaps": int(w0_final),
        "uniform": vis_uniform,
        "adaptive": vis_adaptive,
        "z_slice_uniform": {k: v for k, v in zslice_uniform.items() if k != "windows"},
        "z_slice_adaptive": {k: v for k, v in zslice_adaptive.items() if k != "windows"},
        "triple_fairness": tf,
        "adaptive_z_spacing": {
            "delta_h_min": float(min(spacing["delta_h"])) if spacing["delta_h"] else 1.0,
            "delta_h_max": float(max(spacing["delta_h"])) if spacing["delta_h"] else 1.0,
            "kkt_max_residual": float(spacing["kkt_residual"]["max_residual"]),
            "beta_pil": float(cfg.adaptive_beta_pil),
            "beta_reg": float(cfg.adaptive_beta_reg),
        },
        "rounds": round_history,
        "total_elapsed_seconds": float(time.perf_counter() - started_at),
        "config": {
            k: (str(v) if isinstance(v, Path) else ("inf" if isinstance(v, float) and math.isinf(v) else v))
            for k, v in asdict(cfg).items()
        },
    }
    if extra_meta:
        report.update(extra_meta)
    return final_layout, report


def _run_co_unfolding_stage(
    ref_data: dict[str, Any],
    start_xy: np.ndarray,
    start_z: dict[str, Any],
    cfg: CoUnfoldConfig,
    *,
    k_ref: int,
    delta_vis: float,
    stage_index: int = 1,
) -> tuple[np.ndarray, dict[str, Any], bool, list[dict[str, Any]]]:
    """Run one alternating Co-Unfolding stage (Loop r=1..t_alt) starting from (start_xy, start_z)."""
    mode = cfg.resolved_mode
    det_cfg = _to_detangler_cfg(cfg)
    checker = _FastFairnessChecker(ref_data, det_cfg)
    z_cfg = _to_z_driven_cfg(cfg)

    stage_best_xy = start_xy.copy()
    stage_best_z = start_z
    stage_best_budget = int(cfg.z_budget_final)
    stage_accepted = False
    work_xy = start_xy.copy()
    work_z = start_z
    logs: list[dict[str, Any]] = []

    if (mode == "bounded" and float(cfg.tau) <= 0.0) or cfg.t_alt <= 0 or len(checker.valid_face_ids) < 2:
        return stage_best_xy, stage_best_z, False, logs

    is_large_stage = len(checker.valid_face_ids) >= 700
    prev_det_accepted: bool | None = None
    for r in range(1, int(cfg.t_alt) + 1):
        r_t0 = time.perf_counter()
        cur_data = _data_with_xy(ref_data, work_xy)

        # Step 1: Z layer-pressure diagnostics.
        eff_diag_pairs = min(int(cfg.max_active_pairs), 15000) if is_large_stage else int(cfg.max_active_pairs)
        diag_r = compute_layer_pressure_diagnostics(
            cur_data,
            layers=work_z["layers"],
            delta_vis=delta_vis,
            canvas=checker.canvas,
            pad_ratio=cfg.pad_ratio,
            max_cliques=cfg.max_cliques,
            clique_slack=cfg.clique_slack,
            grid_size=cfg.grid_size,
            bbox_expand_ratio=cfg.bbox_expand_ratio,
            max_active_pairs=eff_diag_pairs,
            max_canopy_pairs=cfg.max_canopy_pairs,
            compute_exact_visibility=False,
            seed=cfg.seed + stage_index * 1009 + r * 97,
        )

        # Step 2a: Cluster Detangler v2 (anchored strictly to ORIGINAL P^(0) via ref_data,
        # using exact Triple Fairness thresholds so r>=2 never pulls valid intermediate layouts back).
        face_targets: np.ndarray | None = None
        has_target: np.ndarray | None = None
        det_summary: dict[str, Any] = {"enabled": bool(cfg.enable_cluster_detangler), "accepted": False}
        det_xy = work_xy.copy()

        run_det_this_round = (
            cfg.enable_cluster_detangler
            and (r == 1 or work_z["used_layer_count"] > max(2, diag_r["omega"] // 2))
            and not (is_large_stage and r >= 2 and prev_det_accepted is False)
        )
        if run_det_this_round:
            det_data, det_rep = run_cluster_detangler(
                cur_data,
                ref_data=ref_data,
                layers=work_z["layers"],
                diagnostics=diag_r,
                cfg=replace(det_cfg, seed=cfg.seed + stage_index * 37 + r * 13),
                k_ref=k_ref,
                delta_vis=delta_vis,
            )
            face_targets = det_rep["face_targets"]
            has_target = det_rep["has_target"]
            det_cand_xy = _extract_xy(det_data)
            if det_rep["accepted"]:
                rep_det_xy, chk_det = _repair_candidate_xy(checker, work_xy, det_cand_xy, max_repair_passes=6)
                if chk_det["passed"]:
                    det_xy = rep_det_xy
                    det_summary["accepted"] = True
            det_summary.update({
                "omega_before": int(det_rep["omega_before"]),
                "omega_after": int(det_rep["omega_after"]),
                "community_count": int(det_rep["community_count"]),
                "elapsed_seconds": float(det_rep["elapsed_seconds"]),
            })
            prev_det_accepted = bool(det_summary["accepted"])

        # Step 2b: Sparse C++17 Elastic-to-Rigid Layer-Pressure Unfolding.
        unfold_xy, kernel_log = _run_elastic_to_rigid_unfolding(
            ref_data,
            det_xy,
            checker,
            cfg,
            layers=work_z["layers"],
            delta_vis=delta_vis,
            face_targets=face_targets,
            has_target=has_target,
            detangler_accepted=bool(det_summary.get("accepted")),
            initial_diag=None if det_summary.get("accepted") else diag_r,
            blind=False,
            seed_offset=stage_index * 1009 + r * 97,
        )

        # Strictly guard against kernel regressing Detangler's clique-number gains (omega_u > omega_d).
        # If omega regressed, interpolate along (det_xy -> unfold_xy) to preserve canopy/overlap gains without losing omega.
        cand_xy = unfold_xy
        if det_summary.get("accepted"):
            chk_d = checker.check(det_xy)
            chk_u = checker.check(unfold_xy)
            if chk_d["passed"] and chk_u["passed"]:
                obj_d = _evaluate_overlap_objective(checker, chk_d["polys"], diag_r["face_pressure"])
                obj_u = _evaluate_overlap_objective(checker, chk_u["polys"], diag_r["face_pressure"])
                regressed_omega = int(obj_u["omega"]) > int(obj_d["omega"])
                regressed_wov = (
                    int(obj_u["omega"]) == int(obj_d["omega"])
                    and float(obj_u["weighted_overlap"]) > float(obj_d["weighted_overlap"]) * 1.05
                )
                if regressed_omega or regressed_wov:
                    chosen_interp = det_xy
                    for beta_i in (0.75, 0.50, 0.25):
                        trial_i = det_xy + beta_i * (unfold_xy - det_xy)
                        rep_i, chk_i = _repair_candidate_xy(checker, det_xy, trial_i, max_repair_passes=6)
                        if not chk_i["passed"]:
                            continue
                        obj_i = _evaluate_overlap_objective(checker, chk_i["polys"], diag_r["face_pressure"])
                        if int(obj_i["omega"]) <= int(obj_d["omega"]) and float(obj_i["weighted_overlap"]) <= float(obj_d["weighted_overlap"]) * 1.03:
                            chosen_interp = rep_i
                            break
                    cand_xy = chosen_interp

        # Step 3a: Optional local precision 3-operator polish.
        cand_xy, local_log = _apply_safe_local_polish(
            ref_data, cand_xy, work_z, checker, cfg, delta_vis, round_idx=stage_index * 10 + r,
        )

        # Verify actual XY movement occurred.
        delta_from_work = float(np.linalg.norm(cand_xy - work_xy, axis=1).max() / checker.s_ref) if checker.n_nodes else 0.0
        if delta_from_work <= 1e-8:
            logs.append({
                "stage_index": stage_index,
                "round": r,
                "stage": "co_unfolding",
                "accepted": False,
                "gate_reason": "no_xy_move_found",
                "detangler": det_summary,
                "kernel": kernel_log,
                "local_polish": local_log,
                "elapsed_seconds": float(time.perf_counter() - r_t0),
            })
            break

        # Step 2c / 3b: Independent Triple Fairness audit + Z re-optimization + Post-Z Piercing-Pushout.
        cand_data = _data_with_xy(ref_data, cand_xy)
        tf_cand = evaluate_triple_fairness(
            ref_data,
            cand_data,
            mode=mode,
            tau=None if mode == "free" else float(cfg.tau),
            k_ref=k_ref,
            delta_vis=delta_vis,
            pad_ratio=cfg.pad_ratio,
            require_z_spacing=False,
            bounded_area_bounds=cfg.bounded_area_bounds,
            bounded_total_area_min=cfg.bounded_total_area_min,
            bounded_median_area_min=cfg.bounded_median_area_min,
            free_radius_rel_floor=cfg.free_radius_rel_floor,
            free_radius_cap_mult=cfg.free_radius_cap_mult,
            free_radius_abs_ratio=cfg.free_radius_abs_ratio,
            free_median_area_min=cfg.free_median_area_min,
            free_area_max=cfg.free_area_max,
            free_mean_reg_max_mult=cfg.free_mean_reg_max_mult,
            max_span_ratio=cfg.max_span_ratio,
            min_dist_rel_floor=cfg.min_dist_rel_floor,
            min_dist_abs_ratio=cfg.min_dist_abs_ratio,
        )
        r_budget = int(cfg.z_budget_final) if r == int(cfg.t_alt) else int(cfg.z_budget_mid)
        cand_z = optimize_z_for_coords(
            cand_data,
            delta_vis=delta_vis,
            cfg=z_cfg,
            budget=r_budget,
            seed=cfg.seed,
        )
        cand_xy, cand_z, post_can_log = _apply_safe_post_z_canopy_polish(
            ref_data, cand_xy, cand_z, checker, cfg, delta_vis,
        )
        cand_xy, cand_z, post_pp_log = _apply_safe_post_z_piercing(
            ref_data, cand_xy, cand_z, checker, cfg, delta_vis,
        )
        if post_can_log.get("applied") or post_pp_log.get("applied"):
            tf_cand = evaluate_triple_fairness(
                ref_data,
                cand_z["layout"],
                mode=mode,
                tau=None if mode == "free" else float(cfg.tau),
                k_ref=k_ref,
                delta_vis=delta_vis,
                pad_ratio=cfg.pad_ratio,
                require_z_spacing=False,
                bounded_area_bounds=cfg.bounded_area_bounds,
                bounded_total_area_min=cfg.bounded_total_area_min,
                bounded_median_area_min=cfg.bounded_median_area_min,
                free_radius_rel_floor=cfg.free_radius_rel_floor,
                free_radius_cap_mult=cfg.free_radius_cap_mult,
                free_radius_abs_ratio=cfg.free_radius_abs_ratio,
                free_median_area_min=cfg.free_median_area_min,
                free_area_max=cfg.free_area_max,
                free_mean_reg_max_mult=cfg.free_mean_reg_max_mult,
                max_span_ratio=cfg.max_span_ratio,
                min_dist_rel_floor=cfg.min_dist_rel_floor,
                min_dist_abs_ratio=cfg.min_dist_abs_ratio,
            )

        # Step 3c: Deterministic Co-Unfolding acceptance gate (§3.3).
        accepted, gate_reason = passes_co_unfolding_gate(
            stage_best_z["vis"],
            cand_z["vis"],
            mode=mode,
            triple_fairness_passed=bool(tf_cand["triple_fairness_passed"]),
        )
        logs.append({
            "stage_index": stage_index,
            "round": r,
            "stage": "co_unfolding",
            "mode": mode,
            "tau": None if math.isinf(cfg.tau) else float(cfg.tau),
            "accepted": bool(accepted),
            "gate_reason": gate_reason,
            "omega": int(cand_z["omega"]),
            "used_layers": int(cand_z["used_layer_count"]),
            "overlaps": len(cand_z["overlaps"]),
            "mvar": float(cand_z["vis"]["mvar"]),
            "cvr80": float(cand_z["vis"]["cvr80"]),
            "sop50": int(cand_z["vis"]["sop50"]),
            "penetrations": int(cand_z["vis"]["penetration_count"]),
            "b_phys": float(cand_z["vis"]["b_phys"]),
            "max_disp_norm": float(tf_cand["max_disp_norm"]),
            "triple_fairness_passed": bool(tf_cand["triple_fairness_passed"]),
            "detangler": det_summary,
            "kernel": kernel_log,
            "local_polish": local_log,
            "post_canopy": post_can_log,
            "post_piercing": post_pp_log,
            "elapsed_seconds": float(time.perf_counter() - r_t0),
        })

        if accepted:
            stage_best_xy = cand_xy.copy()
            stage_best_z = cand_z
            stage_best_budget = r_budget
            stage_accepted = True
            work_xy = cand_xy.copy()
            work_z = cand_z
        elif r < int(cfg.t_alt) and (
            cand_z["used_layer_count"] < work_z["used_layer_count"]
            or cand_z["omega"] < work_z["omega"]
            or len(cand_z["overlaps"]) < len(work_z["overlaps"])
        ):
            # Allow intermediate bridge round when layers, cliques, or overlaps strictly decreased.
            work_xy = cand_xy.copy()
            work_z = cand_z
        else:
            break

    # If best accepted round used mid budget, polish once with z_budget_final and keep only if strictly non-regressive.
    if stage_accepted and stage_best_budget < int(cfg.z_budget_final) and cfg.z_budget_final > cfg.z_budget_mid:
        pol_data = _data_with_xy(ref_data, stage_best_xy)
        polished_z = optimize_z_for_coords(
            pol_data,
            delta_vis=delta_vis,
            cfg=z_cfg,
            budget=int(cfg.z_budget_final),
            seed=cfg.seed,
        )
        pol_xy, polished_z, _ = _apply_safe_post_z_canopy_polish(
            ref_data, stage_best_xy, polished_z, checker, cfg, delta_vis,
        )
        pol_xy, polished_z, _ = _apply_safe_post_z_piercing(
            ref_data, pol_xy, polished_z, checker, cfg, delta_vis,
        )
        tf_pol = evaluate_triple_fairness(
            ref_data,
            polished_z["layout"],
            mode=mode,
            tau=None if mode == "free" else float(cfg.tau),
            k_ref=k_ref,
            delta_vis=delta_vis,
            pad_ratio=cfg.pad_ratio,
            require_z_spacing=False,
            bounded_area_bounds=cfg.bounded_area_bounds,
            bounded_total_area_min=cfg.bounded_total_area_min,
            bounded_median_area_min=cfg.bounded_median_area_min,
            free_radius_rel_floor=cfg.free_radius_rel_floor,
            free_radius_cap_mult=cfg.free_radius_cap_mult,
            free_radius_abs_ratio=cfg.free_radius_abs_ratio,
            free_median_area_min=cfg.free_median_area_min,
            free_area_max=cfg.free_area_max,
            free_mean_reg_max_mult=cfg.free_mean_reg_max_mult,
            max_span_ratio=cfg.max_span_ratio,
            min_dist_rel_floor=cfg.min_dist_rel_floor,
            min_dist_abs_ratio=cfg.min_dist_abs_ratio,
        )
        ok_pol, _ = passes_co_unfolding_gate(
            start_z["vis"],
            polished_z["vis"],
            mode=mode,
            triple_fairness_passed=bool(tf_pol["triple_fairness_passed"]),
        )
        if ok_pol:
            cur_v = stage_best_z["vis"]
            new_v = polished_z["vis"]
            cur_rank = (
                int(cur_v["used_layer_count"]),
                -round(float(cur_v["mvar"]), 4),
                int(cur_v["sop50"]),
                int(cur_v["penetration_count"]),
                round(float(cur_v["b_phys"]), 2),
            )
            new_rank = (
                int(new_v["used_layer_count"]),
                -round(float(new_v["mvar"]), 4),
                int(new_v["sop50"]),
                int(new_v["penetration_count"]),
                round(float(new_v["b_phys"]), 2),
            )
            if new_rank <= cur_rank:
                stage_best_xy = pol_xy
                stage_best_z = polished_z

    return stage_best_xy, stage_best_z, stage_accepted, logs


def solve_co_unfolding(
    input_data: dict[str, Any],
    cfg: CoUnfoldConfig | None = None,
    *,
    k_ref: int | None = None,
    delta_vis: float | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run Layer-Pressure-Driven Global XY-Z Co-Unfolding at a single target tau (0, bounded, or inf)."""
    started_at = time.perf_counter()
    config = cfg or CoUnfoldConfig()

    init_ov = extract_overlaps_strtree(input_data)
    init_prob = prepare_problem(input_data, reg=config.reg, overlaps=init_ov)
    eff_k_ref = int(k_ref) if k_ref is not None else (int(initial_coloring(init_prob, "dsatur").max()) + 1 if init_prob.n > 0 else 1)
    eff_delta = float(delta_vis) if delta_vis is not None else canonical_z_step(eff_k_ref)

    init_edge_sets = [frozenset(e.get("nodes", ())) for e in input_data.get("hyperedges", ())]
    init_w0 = sum(1 for a, b in init_ov if init_edge_sets[a].isdisjoint(init_edge_sets[b]))
    init_omega = len(clique_witness(init_prob.adjacency, max(1, eff_k_ref))) if init_prob.n > 0 else 0

    z_cfg = _to_z_driven_cfg(config)
    # Step 0: Fixed-XY baseline (tau=0 strictly subsumed).
    baseline_z = optimize_z_for_coords(
        input_data,
        delta_vis=eff_delta,
        cfg=z_cfg,
        budget=int(config.z_budget_final),
        seed=config.seed,
    )
    round_history: list[dict[str, Any]] = [
        {
            "stage_index": 0,
            "round": 0,
            "stage": "initial_fixed_xy",
            "accepted": True,
            "gate_reason": "baseline",
            "omega": int(baseline_z["omega"]),
            "used_layers": int(baseline_z["used_layer_count"]),
            "overlaps": len(baseline_z["overlaps"]),
            "mvar": float(baseline_z["vis"]["mvar"]),
            "cvr80": float(baseline_z["vis"]["cvr80"]),
            "sop50": int(baseline_z["vis"]["sop50"]),
            "penetrations": int(baseline_z["vis"]["penetration_count"]),
            "b_phys": float(baseline_z["vis"]["b_phys"]),
            "elapsed_seconds": float(baseline_z["elapsed_seconds"]),
        }
    ]

    best_z = baseline_z
    ref_xy = _extract_xy(input_data)
    if (config.resolved_mode == "free" or float(config.tau) > 0.0) and config.t_alt > 0:
        _, cand_best_z, accepted, st_logs = _run_co_unfolding_stage(
            input_data,
            ref_xy,
            baseline_z,
            config,
            k_ref=eff_k_ref,
            delta_vis=eff_delta,
            stage_index=1,
        )
        round_history.extend(st_logs)
        if accepted:
            best_z = cand_best_z

    return _finalize_co_unfolding_result(
        input_data,
        best_z,
        k_ref=eff_k_ref,
        delta_vis=eff_delta,
        cfg=config,
        method_tag=f"proposed_co_unfold_{config.resolved_mode}",
        started_at=started_at,
        round_history=round_history,
        extra_meta={
            "initial_omega": int(init_omega),
            "initial_overlaps": len(init_ov),
            "initial_nonsharing_overlaps": int(init_w0),
            "ablation_flags": {
                "cluster_detangler": bool(config.enable_cluster_detangler),
                "layer_pressure": bool(config.enable_layer_pressure),
                "void_potential": bool(config.enable_void_potential),
                "elastic_to_rigid": bool(config.enable_elastic_to_rigid),
                "canopy_sep": bool(config.enable_canopy_sep),
                "local_polish": bool(config.enable_local_polish),
            },
        },
    )


def run_staged_co_unfolding_sweep(
    input_data: dict[str, Any],
    taus: Sequence[float] = (0.0, 0.06, 0.15, 0.25, 0.40, math.inf),
    cfg: CoUnfoldConfig | None = None,
    *,
    k_ref: int | None = None,
    delta_vis: float | None = None,
) -> list[tuple[float, dict[str, Any], dict[str, Any]]]:
    """Run a monotonic staged-tau Pareto sweep across tau in [0, inf] (§3.3).

    Each finite tau warm-starts from the previous stage's verified accepted solution
    while preserving P^(0)-anchored Triple Fairness and monotonic non-increasing K.
    At tau = inf (Free), compares (A) warm-start from previous stage vs (B) direct
    Free Co-Unfolding from P^(0) under identical Z budget and keeps the best passing solution.
    """
    if not taus:
        raise ValueError("taus must be non-empty.")
    clean_taus: list[float] = []
    prev = -1.0
    for raw in taus:
        val = float(raw)
        if math.isnan(val) or val < 0.0:
            raise ValueError(f"taus must be nonnegative or inf, got {raw!r}")
        if not math.isinf(val) and not math.isinf(prev) and val + 1e-12 < prev:
            raise ValueError(f"taus must be non-decreasing, got {list(taus)!r}")
        if math.isinf(prev) and not math.isinf(val):
            raise ValueError(f"taus must place math.inf last, got {list(taus)!r}")
        prev = val
        if not clean_taus or (math.isinf(val) and not math.isinf(clean_taus[-1])) or (not math.isinf(val) and val > clean_taus[-1] + 1e-12):
            clean_taus.append(val)

    started_at = time.perf_counter()
    base_cfg = cfg or CoUnfoldConfig()
    init_ov = extract_overlaps_strtree(input_data)
    init_prob = prepare_problem(input_data, reg=base_cfg.reg, overlaps=init_ov)
    eff_k_ref = int(k_ref) if k_ref is not None else (int(initial_coloring(init_prob, "dsatur").max()) + 1 if init_prob.n > 0 else 1)
    eff_delta = float(delta_vis) if delta_vis is not None else canonical_z_step(eff_k_ref)

    init_edge_sets = [frozenset(e.get("nodes", ())) for e in input_data.get("hyperedges", ())]
    init_w0 = sum(1 for a, b in init_ov if init_edge_sets[a].isdisjoint(init_edge_sets[b]))
    init_omega = len(clique_witness(init_prob.adjacency, max(1, eff_k_ref))) if init_prob.n > 0 else 0

    z_cfg = _to_z_driven_cfg(base_cfg)
    baseline_z = optimize_z_for_coords(
        input_data,
        delta_vis=eff_delta,
        cfg=z_cfg,
        budget=int(base_cfg.z_budget_final),
        seed=base_cfg.seed,
    )
    ref_xy = _extract_xy(input_data)
    verified_xy = ref_xy.copy()
    verified_z = baseline_z
    active_source_tau = 0.0

    round_history: list[dict[str, Any]] = [
        {
            "stage_index": 0,
            "round": 0,
            "stage": "initial_fixed_xy",
            "accepted": True,
            "gate_reason": "baseline",
            "omega": int(baseline_z["omega"]),
            "used_layers": int(baseline_z["used_layer_count"]),
            "overlaps": len(baseline_z["overlaps"]),
            "mvar": float(baseline_z["vis"]["mvar"]),
            "cvr80": float(baseline_z["vis"]["cvr80"]),
            "sop50": int(baseline_z["vis"]["sop50"]),
            "penetrations": int(baseline_z["vis"]["penetration_count"]),
            "b_phys": float(baseline_z["vis"]["b_phys"]),
            "elapsed_seconds": float(baseline_z["elapsed_seconds"]),
        }
    ]
    results: list[tuple[float, dict[str, Any], dict[str, Any]]] = []

    for stage_idx, stage_tau in enumerate(clean_taus, start=1):
        st_t0 = time.perf_counter()
        st_mode = "free" if math.isinf(stage_tau) else "bounded"
        st_cfg = replace(base_cfg, tau=float(stage_tau), mode=st_mode)

        if stage_tau == 0.0:
            lay, rep = _finalize_co_unfolding_result(
                input_data,
                baseline_z,
                k_ref=eff_k_ref,
                delta_vis=eff_delta,
                cfg=st_cfg,
                method_tag="proposed_co_unfold_fixed",
                started_at=started_at,
                round_history=copy.deepcopy(round_history),
                extra_meta={
                    "initial_omega": int(init_omega),
                    "initial_overlaps": len(init_ov),
                    "initial_nonsharing_overlaps": int(init_w0),
                    "active_source_tau": 0.0,
                    "stage_elapsed_seconds": float(baseline_z["elapsed_seconds"]),
                },
            )
            results.append((0.0, lay, rep))
            continue

        # When transitioning from Bounded -> Free (tau=inf), verify that the warm-start
        # seed satisfies Free-mode Triple Fairness (e.g. Free's absolute radius floor may
        # differ from Bounded's [0.55, 1.55] area rule); repair selectively if needed.
        warm_xy_in = verified_xy
        warm_z_in = verified_z
        carried_repaired = False
        if math.isinf(stage_tau) and active_source_tau > 0.0:
            free_checker = _FastFairnessChecker(input_data, _to_detangler_cfg(st_cfg))
            if not free_checker.check(verified_xy)["passed"]:
                rep_prev_xy, rep_prev_chk = _repair_candidate_xy(
                    free_checker, ref_xy, verified_xy, max_repair_passes=10,
                )
                if rep_prev_chk["passed"]:
                    warm_xy_in = rep_prev_xy
                    warm_z_in = optimize_z_for_coords(
                        _data_with_xy(input_data, warm_xy_in),
                        delta_vis=eff_delta,
                        cfg=z_cfg,
                        budget=int(st_cfg.z_budget_final),
                        seed=st_cfg.seed,
                    )
                    carried_repaired = True
                else:
                    warm_xy_in = ref_xy.copy()
                    warm_z_in = baseline_z
                    carried_repaired = True

        # Candidate A: Warm-start from previous stage's verified (Free-compliant) solution.
        cand_a_xy, cand_a_z, acc_a, logs_a = _run_co_unfolding_stage(
            input_data,
            warm_xy_in,
            warm_z_in,
            st_cfg,
            k_ref=eff_k_ref,
            delta_vis=eff_delta,
            stage_index=stage_idx,
        )
        round_history.extend(logs_a)

        chosen_xy = warm_xy_in
        chosen_z = warm_z_in
        stage_updated = carried_repaired
        chosen_branch = "carry_prev_repaired" if carried_repaired else "carry_prev"

        if acc_a:
            chosen_xy = cand_a_xy
            chosen_z = cand_a_z
            stage_updated = True
            chosen_branch = "warm_start"

        # For tau = inf (Free), also evaluate Candidate B: direct Free Co-Unfolding from P^(0)
        # under identical Z budget to avoid local-minimum traps from smaller bounded stages (§3.3).
        if math.isinf(stage_tau) and active_source_tau > 0.0:
            cand_b_xy, cand_b_z, acc_b, logs_b = _run_co_unfolding_stage(
                input_data,
                ref_xy,
                baseline_z,
                st_cfg,
                k_ref=eff_k_ref,
                delta_vis=eff_delta,
                stage_index=stage_idx + 100,
            )
            for lg in logs_b:
                lg["branch"] = "direct_from_p0"
            round_history.extend(logs_b)
            if acc_b:
                # Candidate B must pass the deterministic gate against the current best (monotonic K!).
                tf_b = evaluate_triple_fairness(
                    input_data,
                    cand_b_z["layout"],
                    mode="free",
                    tau=None,
                    k_ref=eff_k_ref,
                    delta_vis=eff_delta,
                    pad_ratio=st_cfg.pad_ratio,
                    require_z_spacing=False,
                    free_radius_rel_floor=st_cfg.free_radius_rel_floor,
                    free_radius_cap_mult=st_cfg.free_radius_cap_mult,
                    free_radius_abs_ratio=st_cfg.free_radius_abs_ratio,
                    free_median_area_min=st_cfg.free_median_area_min,
                    free_area_max=st_cfg.free_area_max,
                    free_mean_reg_max_mult=st_cfg.free_mean_reg_max_mult,
                    max_span_ratio=st_cfg.max_span_ratio,
                    min_dist_rel_floor=st_cfg.min_dist_rel_floor,
                    min_dist_abs_ratio=st_cfg.min_dist_abs_ratio,
                )
                ok_vs_cur, _ = passes_co_unfolding_gate(
                    chosen_z["vis"],
                    cand_b_z["vis"],
                    mode="free",
                    triple_fairness_passed=bool(tf_b["triple_fairness_passed"]),
                )
                if ok_vs_cur:
                    chosen_xy = cand_b_xy
                    chosen_z = cand_b_z
                    stage_updated = True
                    chosen_branch = "direct_from_p0"

        if stage_updated:
            verified_xy = chosen_xy.copy()
            verified_z = chosen_z
            if chosen_branch != "carry_prev_repaired":
                active_source_tau = float(stage_tau)

        lay, rep = _finalize_co_unfolding_result(
            input_data,
            verified_z,
            k_ref=eff_k_ref,
            delta_vis=eff_delta,
            cfg=st_cfg,
            method_tag=f"proposed_co_unfold_{st_mode}",
            started_at=started_at,
            round_history=copy.deepcopy(round_history),
            extra_meta={
                "initial_omega": int(init_omega),
                "initial_overlaps": len(init_ov),
                "initial_nonsharing_overlaps": int(init_w0),
                "active_source_tau": None if math.isinf(active_source_tau) else float(active_source_tau),
                "active_source_tau_is_inf": bool(math.isinf(active_source_tau)),
                "stage_branch": chosen_branch,
                "stage_elapsed_seconds": float(time.perf_counter() - st_t0),
            },
        )
        results.append((float(stage_tau), lay, rep))

    return results


def solve_blind_xy_unfold(
    input_data: dict[str, Any],
    cfg: CoUnfoldConfig | None = None,
    *,
    k_ref: int | None = None,
    delta_vis: float | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Non-strawman controlled 2D separation baseline (`Blind-XY-Unfold`, §4.2-1).

    Uses the EXACT same sparse C++17 `CoUnfoldKernel`, same parameterized soft barriers,
    same `frozen_mask`, same Elastic-to-Rigid schedule, same tau/canvas, and same
    Z/Adaptive-Z backend, removing ONLY Z-diagnostic drivers:
      - uniform W_ij=0 pair weights = 1.0 (no clique/pressure weighting)
      - no Cluster Detangler
      - w_void = 0.0 (no void-target or density-grid potential)
      - w_can = 0.0 (no oblique canopy separation)
      - no local Z 3-operator polish
    """
    started_at = time.perf_counter()
    config = cfg or CoUnfoldConfig(tau=0.25)
    mode = config.resolved_mode

    init_ov = extract_overlaps_strtree(input_data)
    init_prob = prepare_problem(input_data, reg=config.reg, overlaps=init_ov)
    eff_k_ref = int(k_ref) if k_ref is not None else (int(initial_coloring(init_prob, "dsatur").max()) + 1 if init_prob.n > 0 else 1)
    eff_delta = float(delta_vis) if delta_vis is not None else canonical_z_step(eff_k_ref)

    init_edge_sets = [frozenset(e.get("nodes", ())) for e in input_data.get("hyperedges", ())]
    init_w0 = sum(1 for a, b in init_ov if init_edge_sets[a].isdisjoint(init_edge_sets[b]))
    init_omega = len(clique_witness(init_prob.adjacency, max(1, eff_k_ref))) if init_prob.n > 0 else 0

    det_cfg = _to_detangler_cfg(config)
    checker = _FastFairnessChecker(input_data, det_cfg)
    ref_xy = checker.ref_xy.copy()

    if (mode == "free" or float(config.tau) > 0.0) and init_w0 > 0 and len(checker.valid_face_ids) >= 2:
        # Run the exact same number of alternating unfolding rounds (t_alt) as Proposed for strict fairness.
        blind_rounds = max(1, int(config.t_alt))
        cur_blind_xy = ref_xy.copy()
        round_klogs: list[dict[str, Any]] = []
        for b_r in range(1, blind_rounds + 1):
            next_xy, klog = _run_elastic_to_rigid_unfolding(
                input_data,
                cur_blind_xy,
                checker,
                config,
                layers=None,
                delta_vis=eff_delta,
                face_targets=None,
                has_target=None,
                blind=True,
                seed_offset=777 + b_r * 97,
            )
            round_klogs.append(klog)
            if float(klog.get("max_disp_from_start", 0.0)) <= 1e-7:
                break
            cur_blind_xy = next_xy
        unfold_xy = cur_blind_xy
        kernel_log = {
            "ran": True,
            "blind": True,
            "rounds_run": len(round_klogs),
            "max_disp_from_ref": float(np.linalg.norm(unfold_xy - ref_xy, axis=1).max() / checker.s_ref) if checker.n_nodes else 0.0,
            "round_logs": round_klogs,
        }
    else:
        unfold_xy = ref_xy.copy()
        kernel_log = {"ran": False, "blind": True, "reason": "zero_budget_or_no_w0"}

    unfolded_data = _data_with_xy(input_data, unfold_xy)
    z_cfg = _to_z_driven_cfg(config)
    z_res = optimize_z_for_coords(
        unfolded_data,
        delta_vis=eff_delta,
        cfg=z_cfg,
        budget=int(config.z_budget_final),
        seed=config.seed,
    )
    round_history = [
        {
            "round": 1,
            "stage": "blind_xy_unfold",
            "mode": mode,
            "tau": None if math.isinf(config.tau) else float(config.tau),
            "omega": int(z_res["omega"]),
            "used_layers": int(z_res["used_layer_count"]),
            "overlaps": len(z_res["overlaps"]),
            "mvar": float(z_res["vis"]["mvar"]),
            "cvr80": float(z_res["vis"]["cvr80"]),
            "sop50": int(z_res["vis"]["sop50"]),
            "penetrations": int(z_res["vis"]["penetration_count"]),
            "b_phys": float(z_res["vis"]["b_phys"]),
            "kernel": kernel_log,
        }
    ]
    return _finalize_co_unfolding_result(
        input_data,
        z_res,
        k_ref=eff_k_ref,
        delta_vis=eff_delta,
        cfg=config,
        method_tag=f"blind_xy_unfold_{mode}",
        started_at=started_at,
        round_history=round_history,
        extra_meta={
            "initial_omega": int(init_omega),
            "initial_overlaps": len(init_ov),
            "initial_nonsharing_overlaps": int(init_w0),
            "blind_kernel": kernel_log,
        },
    )


def solve_qu2022_style_reg(
    input_data: dict[str, Any],
    cfg: CoUnfoldConfig | None = None,
    *,
    k_ref: int | None = None,
    delta_vis: float | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """XY-Z Paradox contrast baseline (`Qu2022-Style-Reg`, §4.2-1).

    Applies existing 2D regular-polygon layout (`polygon_layout.polygon_optimize`)
    without 2.5D Z-pressure awareness, then runs identical Z optimization and
    fixed-step WYSIWYG evaluation to demonstrate the XY-Z paradox.
    """
    started_at = time.perf_counter()
    config = replace(cfg or CoUnfoldConfig(), tau=math.inf, mode="free")

    init_ov = extract_overlaps_strtree(input_data)
    init_prob = prepare_problem(input_data, reg=config.reg, overlaps=init_ov)
    eff_k_ref = int(k_ref) if k_ref is not None else (int(initial_coloring(init_prob, "dsatur").max()) + 1 if init_prob.n > 0 else 1)
    eff_delta = float(delta_vis) if delta_vis is not None else canonical_z_step(eff_k_ref)

    init_edge_sets = [frozenset(e.get("nodes", ())) for e in input_data.get("hyperedges", ())]
    init_w0 = sum(1 for a, b in init_ov if init_edge_sets[a].isdisjoint(init_edge_sets[b]))
    init_omega = len(clique_witness(init_prob.adjacency, max(1, eff_k_ref))) if init_prob.n > 0 else 0

    reg_t0 = time.perf_counter()
    qu_status = "ok"
    qu_error: str | None = None
    reg_xy = _extract_xy(input_data)
    try:
        from polygon_layout.polygon_optimize import optimize_reproduction
        from solve_polygon_layout import PolygonProblem

        poly_prob = PolygonProblem(input_data)
        xy_opt, _ = optimize_reproduction(
            poly_prob,
            iterations=int(config.qu2022_iterations),
            max_cycles=int(config.qu2022_max_cycles),
            seed=int(config.seed),
            mode="scalable",
            initialization="input",
        )
        if np.all(np.isfinite(xy_opt)):
            reg_xy = np.asarray(xy_opt, dtype=np.float64)
        else:
            qu_status = "nonfinite_fallback"
    except Exception as exc:  # pragma: no cover - defensive fallback
        qu_status = "exception_fallback"
        qu_error = str(exc)

    reg_elapsed = time.perf_counter() - reg_t0
    reg_data = _data_with_xy(input_data, reg_xy)
    z_cfg = _to_z_driven_cfg(config)
    z_res = optimize_z_for_coords(
        reg_data,
        delta_vis=eff_delta,
        cfg=z_cfg,
        budget=int(config.z_budget_final),
        seed=config.seed,
    )
    round_history = [
        {
            "round": 1,
            "stage": "qu2022_style_reg",
            "status": qu_status,
            "error": qu_error,
            "reg_elapsed_seconds": float(reg_elapsed),
            "omega": int(z_res["omega"]),
            "used_layers": int(z_res["used_layer_count"]),
            "overlaps": len(z_res["overlaps"]),
            "mvar": float(z_res["vis"]["mvar"]),
            "cvr80": float(z_res["vis"]["cvr80"]),
            "sop50": int(z_res["vis"]["sop50"]),
            "penetrations": int(z_res["vis"]["penetration_count"]),
            "b_phys": float(z_res["vis"]["b_phys"]),
        }
    ]
    # Unconstrained 2D regularization may violate Triple Fairness (that is the XY-Z paradox);
    # record triple_fairness transparently while verifying Z overlap-free & KKT optimality.
    return _finalize_co_unfolding_result(
        input_data,
        z_res,
        k_ref=eff_k_ref,
        delta_vis=eff_delta,
        cfg=config,
        method_tag="qu2022_style_reg",
        started_at=started_at,
        round_history=round_history,
        require_triple_fairness=False,
        extra_meta={
            "initial_omega": int(init_omega),
            "initial_overlaps": len(init_ov),
            "initial_nonsharing_overlaps": int(init_w0),
            "qu2022_status": qu_status,
            "qu2022_elapsed_seconds": float(reg_elapsed),
        },
    )
