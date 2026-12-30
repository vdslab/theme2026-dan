#!/usr/bin/env python3
"""Core math, metrics, congestion wrappers, and Invariant 4' auditor for visnotes_fixed_height_gap_01.

Design guarantees (esa #9691 compliant):
1. Normalized water-filling solves u_k = delta_h_k / s in [alpha_min, alpha_max] with
   sum_k u_k = K - 1, then restores delta_h_k = s * u_k so beta_pil and beta_reg suffer
   zero s^2 / s^3 weight distortion. Includes K <= 1 zero-division guards.
2. External delta_eff(K) = s * delta_vis(K_ref) wrappers invoke existing
   compute_gap_congestion and compute_window_crossing_table without modifying them.
3. Strict separation between integer pillar length B_int = sum(M_v - m_v),
   unit-height pillar length B_unit_h = sum(h_{M_v} - h_{m_v}), physical pillar length
   B_phys = delta_ref * B_unit_h, and projected pillar ink length B_phys * cos(elevation).
4. Exact physical-height-band metrics (MVAR_dH, X_{2.5D, dH}) at dH = 5 * delta_ref
   and dH = 0.20 * H_ref, reusing STRtree intersection queries per azimuth.
5. Invariant 4' auditor checks height_mode, total height, s_factor, u bounds,
   gap_max/gap_min, KKT residual <= 1e-12 on both normalized u and physical delta_h,
   zero overlap/order violations, P(z) vertical invariance, and B_int/B_phys separation.
"""

from __future__ import annotations

import math
from pathlib import Path
import time
from typing import Any, Sequence

import numpy as np
from shapely import STRtree
from shapely.affinity import affine_transform
from shapely.geometry.base import BaseGeometry
from shapely.ops import unary_union

from experiments.visnotes_readability_metrics import (
    DEFAULT_CONGESTION_WEIGHTS_V4,
    DEFAULT_W_VIS,
    _build_segment_arrays_from_rings,
    _extract_face_rings_xy,
    _project_ring_points,
    _query_segment_crossings_strtree,
    compute_gap_crossing_density,
    compute_window_crossing_table,
)
from experiments.visnotes_visibility import (
    CLEAN_SLIVER_REL_EPS,
    DEFAULT_BETA_PIL,
    DEFAULT_BETA_REG,
    DEFAULT_CLEAN_THRESHOLD,
    DEFAULT_DELTA_MAX,
    DEFAULT_DELTA_MIN,
    DEFAULT_EPS_C,
    DEFAULT_ETA,
    DEFAULT_MU,
    DEFAULT_SEVERE_THRESHOLD,
    PROJ_AREA_EPS,
    PROJ_AZIMUTHS,
    PROJ_ELEVATION,
    _clean_polygonal,
    _count_significant_polygon_components,
    _vertex_incident_edges,
    canonical_z_step,
    compute_gap_congestion,
    compute_gap_pillars,
    compute_penetration_info,
    compute_physical_pillar_length,
    count_overlap_violations,
    extract_layers,
    extract_normalized_faces,
    extract_overlaps_independent,
    projection_matrix,
    solve_water_filling,
    water_filling_objective,
)


ROOT = Path(__file__).resolve().parents[2]
BENCH_DIR = ROOT / "results" / "experiments" / "visnotes_goldilocks_bench_01"
BENCH_COMMIT = "db66102ba9ec5226f4d5d1fa022d3a3286bffee8"

BENCH_DATASETS: tuple[str, ...] = (
    "dblp_tpami",
    "dblp_tor_2020",
    "dblp_tvcg",
    "marseille_fixed",
    "dblp_thms_2023",
    "dblp_tpami_2020",
    "vispubdata_2010_2021_lcc",
    "dblp_tvcg_2013_2020",
)

BENCH_METHODS: tuple[str, ...] = (
    "greedy_firstfit",
    "proposed_fixedxy",
    "proposed_anchored_025",
    "proposed_free",
)

HEIGHT_REGIMES: tuple[str, ...] = (
    "fixed_step_uniform",
    "within_stack_adaptive",
    "viewer_fallback_step",
    "cross_layout_fixed_height_uniform",
    "normalized_fh_wf_1x",
    "normalized_fh_wf_deff",
)

DEFAULT_ALPHA_MIN = DEFAULT_DELTA_MIN  # 0.45
DEFAULT_ALPHA_MAX = DEFAULT_DELTA_MAX  # 2.25
DEFAULT_BETA_PIL_GRID: tuple[float, ...] = (0.0, 0.25, 0.5, 1.0, 2.0)
DEFAULT_BETA_REG_GRID: tuple[float, ...] = (0.0, 0.5, 1.0, 2.0)

ELEVATION_PRIMARY = 35.0
ELEVATION_SECONDARY = 18.0
AZIMUTHS: tuple[float, ...] = tuple(float(a) for a in PROJ_AZIMUTHS)


# ---------------------------------------------------------------------------
# 1. Height references & safe scale factor (K <= 1 guarded)
# ---------------------------------------------------------------------------

def compute_height_references(
    k_ref: int,
    method_ks: dict[str, int],
) -> dict[str, float]:
    """Compute canonical reference step and H_ref, H_greedy, H_floor for one dataset.

    Definitions:
      - delta_ref = canonical_z_step(k_ref)
      - H_ref     = max(0, k_ref - 1) * delta_ref
      - H_greedy  = max(0, k_greedy - 1) * delta_ref  (uses k_ref if greedy absent)
      - H_floor   = max(0, max(method_ks) - 1) * delta_ref
                    (smallest common stack height ensuring s >= 1.0 for every method)
    """
    delta_ref = float(canonical_z_step(int(k_ref)))
    h_ref = float(max(0, int(k_ref) - 1)) * delta_ref
    k_greedy = int(method_ks.get("greedy_firstfit", k_ref))
    h_greedy = float(max(0, k_greedy - 1)) * delta_ref
    k_max = max([int(k_ref)] + [int(v) for v in method_ks.values()]) if method_ks else int(k_ref)
    h_floor = float(max(0, k_max - 1)) * delta_ref
    return {
        "k_ref": int(k_ref),
        "k_greedy": int(k_greedy),
        "k_max": int(k_max),
        "delta_ref": delta_ref,
        "H_ref": h_ref,
        "H_greedy": h_greedy,
        "H_floor": h_floor,
    }


def compute_s_factor(
    num_layers: int,
    target_height: float,
    delta_ref: float,
) -> dict[str, Any]:
    """Compute gap scale factor s = delta_eff / delta_ref with K <= 1 zero-division guard."""
    k = int(num_layers)
    d_ref = float(delta_ref)
    h_tgt = float(target_height)
    if not math.isfinite(d_ref) or d_ref <= 0.0:
        raise ValueError(f"delta_ref must be finite and positive, got {delta_ref!r}.")
    if not math.isfinite(h_tgt) or h_tgt < 0.0:
        raise ValueError(f"target_height must be finite and non-negative, got {target_height!r}.")
    if k <= 1:
        return {
            "num_layers": k,
            "s_factor": 1.0,
            "delta_eff": d_ref,
            "expected_total_height_unit": 0.0,
            "expected_total_height_phys": 0.0,
            "trivial_k_le_1": True,
        }
    if h_tgt == 0.0:
        raise ValueError(f"target_height must be strictly positive for K={k} >= 2.")
    m = float(k - 1)
    delta_eff = h_tgt / m
    s_factor = delta_eff / d_ref
    return {
        "num_layers": k,
        "s_factor": float(s_factor),
        "delta_eff": float(delta_eff),
        "expected_total_height_unit": float(s_factor * m),
        "expected_total_height_phys": float(h_tgt),
        "trivial_k_le_1": False,
    }


# ---------------------------------------------------------------------------
# 2. Normalized Water-Filling (zero s^2 / s^3 distortion)
# ---------------------------------------------------------------------------

def compute_physical_kkt_residual(
    delta_h: Sequence[float] | np.ndarray,
    nu_u: float,
    congestion: Sequence[float] | np.ndarray,
    normalized_pillars: Sequence[float] | np.ndarray,
    *,
    s_factor: float,
    alpha_min: float = DEFAULT_ALPHA_MIN,
    alpha_max: float = DEFAULT_ALPHA_MAX,
    beta_pil: float = DEFAULT_BETA_PIL,
    beta_reg: float = DEFAULT_BETA_REG,
) -> dict[str, float]:
    """Compute exact KKT residuals in physical-gap coordinates delta_h_k = s * u_k.

    Evaluates the scale-invariant objective:
        Phi_s(dh) = sum_k [s*C_k/dh_k + (beta_pil/s)*T_tilde_k*dh_k
                           + 0.5*(beta_reg/s^2)*(dh_k - s)^2]
    subject to sum_k dh_k = s * m and dh_k in [s*alpha_min, s*alpha_max],
    with multiplier nu_dh = nu_u / s.
    """
    dh = np.asarray(delta_h, dtype=np.float64)
    c = np.asarray(congestion, dtype=np.float64)
    t = np.asarray(normalized_pillars, dtype=np.float64)
    s = float(s_factor)
    m = len(dh)
    if m == 0:
        return {
            "equality_residual": 0.0,
            "box_residual": 0.0,
            "stationarity_residual": 0.0,
            "projected_gradient_norm": 0.0,
            "max_residual": 0.0,
        }
    if not math.isfinite(s) or s <= 0.0:
        raise ValueError(f"s_factor must be finite and strictly positive, got {s_factor!r}.")

    lo = s * float(alpha_min)
    hi = s * float(alpha_max)
    total_h = s * float(m)
    eq_res = abs(float(math.fsum(dh.tolist())) - total_h)
    box_res = float(max(0.0, float(np.max(lo - dh)), float(np.max(dh - hi))))
    if m == 1 or math.isclose(lo, hi, rel_tol=0.0, abs_tol=1e-15):
        return {
            "equality_residual": float(eq_res),
            "box_residual": float(box_res),
            "stationarity_residual": 0.0,
            "projected_gradient_norm": 0.0,
            "max_residual": float(max(eq_res, box_res)),
        }

    nu_dh = float(nu_u) / s
    grad = (
        -s * c / (dh * dh)
        + (float(beta_pil) / s) * t
        + (float(beta_reg) / (s * s)) * (dh - s)
        + nu_dh
    )
    proj_grad = dh - np.clip(dh - grad, lo, hi)
    proj_grad_norm = float(np.max(np.abs(proj_grad)))

    bound_tol = 1e-11 * max(1.0, s)
    stat_res = 0.0
    for x_val, g_val in zip(dh.tolist(), grad.tolist(), strict=True):
        if x_val <= lo + bound_tol:
            stat_res = max(stat_res, max(0.0, -g_val))
        elif x_val >= hi - bound_tol:
            stat_res = max(stat_res, max(0.0, g_val))
        else:
            stat_res = max(stat_res, abs(g_val))

    return {
        "equality_residual": float(eq_res),
        "box_residual": float(box_res),
        "stationarity_residual": float(stat_res),
        "projected_gradient_norm": float(proj_grad_norm),
        "max_residual": float(max(eq_res, box_res, stat_res, proj_grad_norm)),
    }


def solve_normalized_water_filling(
    congestion: Sequence[float] | np.ndarray,
    pillars: Sequence[float] | np.ndarray,
    *,
    s_factor: float = 1.0,
    alpha_min: float = DEFAULT_ALPHA_MIN,
    alpha_max: float = DEFAULT_ALPHA_MAX,
    beta_pil: float = DEFAULT_BETA_PIL,
    beta_reg: float = DEFAULT_BETA_REG,
    bisect_steps: int = 80,
    newton_iters: int = 30,
    tol: float = 1e-12,
) -> dict[str, Any]:
    """Solve normalized water-filling in dimensionless u_k and restore delta_h_k = s * u_k.

    Guarantees exact invariance of u* under arbitrary positive scaling s (eliminating
    the s^2 / s^3 weight distortion and box-infeasibility crash of unnormalized calls).
    Safely handles K <= 1 (len(congestion) == 0).
    """
    started_at = time.perf_counter()
    s = float(s_factor)
    if not math.isfinite(s) or s <= 0.0:
        raise ValueError(f"s_factor must be finite and strictly positive, got {s_factor!r}.")
    c = np.asarray(congestion, dtype=np.float64)
    p = np.asarray(pillars, dtype=np.float64)
    if c.ndim != 1 or p.ndim != 1 or len(c) != len(p):
        raise ValueError("congestion and pillars must be 1D sequences of equal length.")

    m = len(c)
    if m == 0:
        zero_kkt = {
            "equality_residual": 0.0,
            "box_residual": 0.0,
            "stationarity_residual": 0.0,
            "projected_gradient_norm": 0.0,
            "max_residual": 0.0,
        }
        return {
            "num_layers": 1,
            "trivial_k_le_1": True,
            "s_factor": s,
            "alpha_min": float(alpha_min),
            "alpha_max": float(alpha_max),
            "beta_pil": float(beta_pil),
            "beta_reg": float(beta_reg),
            "u": [],
            "delta_h": [],
            "layer_heights": [0.0],
            "layer_heights_unit_u": [0.0],
            "congestion": [],
            "pillars": [],
            "normalized_pillars": [],
            "total_height_u": 0.0,
            "total_height": 0.0,
            "nu_u": 0.0,
            "nu_dh": 0.0,
            "objective_u": 0.0,
            "objective_dh": 0.0,
            "kkt_u": dict(zero_kkt),
            "kkt_dh": dict(zero_kkt),
            "u_min": 0.0,
            "u_max": 0.0,
            "gap_min": 0.0,
            "gap_max": 0.0,
            "gap_ratio_max_min": 1.0,
            "at_lo_count": 0,
            "at_hi_count": 0,
            "solve_seconds": time.perf_counter() - started_at,
        }

    wf = solve_water_filling(
        c,
        p,
        delta_min=float(alpha_min),
        delta_max=float(alpha_max),
        beta_pil=float(beta_pil),
        beta_reg=float(beta_reg),
        total_height=float(m),
        bisect_steps=bisect_steps,
        newton_iters=newton_iters,
        tol=tol,
    )
    u = np.asarray(wf["delta_h"], dtype=np.float64)
    dh = s * u
    heights_u = np.asarray(wf["layer_heights"], dtype=np.float64)
    heights_dh = np.empty(m + 1, dtype=np.float64)
    heights_dh[0] = 0.0
    np.cumsum(dh, out=heights_dh[1:])

    t_norm = np.asarray(wf["normalized_pillars"], dtype=np.float64)
    obj_u = float(wf["objective"])
    obj_dh = float(
        np.sum(
            (s * c) / dh
            + (float(beta_pil) / s) * t_norm * dh
            + 0.5 * (float(beta_reg) / (s * s)) * (dh - s) ** 2
        )
    )
    kkt_u = dict(wf["kkt_residual"])
    kkt_dh = compute_physical_kkt_residual(
        dh,
        float(wf["nu"]),
        c,
        t_norm,
        s_factor=s,
        alpha_min=alpha_min,
        alpha_max=alpha_max,
        beta_pil=beta_pil,
        beta_reg=beta_reg,
    )

    u_min = float(np.min(u))
    u_max = float(np.max(u))
    gap_min = float(np.min(dh))
    gap_max = float(np.max(dh))
    at_lo = int(np.count_nonzero(u <= float(alpha_min) + 1e-9))
    at_hi = int(np.count_nonzero(u >= float(alpha_max) - 1e-9))
    return {
        "num_layers": m + 1,
        "trivial_k_le_1": False,
        "s_factor": s,
        "alpha_min": float(alpha_min),
        "alpha_max": float(alpha_max),
        "beta_pil": float(beta_pil),
        "beta_reg": float(beta_reg),
        "u": u.tolist(),
        "delta_h": dh.tolist(),
        "layer_heights": heights_dh.tolist(),
        "layer_heights_unit_u": heights_u.tolist(),
        "congestion": c.tolist(),
        "pillars": [int(round(v)) for v in p.tolist()],
        "normalized_pillars": t_norm.tolist(),
        "total_height_u": float(m),
        "total_height": float(s * m),
        "nu_u": float(wf["nu"]),
        "nu_dh": float(wf["nu"]) / s,
        "objective_u": obj_u,
        "objective_dh": obj_dh,
        "kkt_u": kkt_u,
        "kkt_dh": kkt_dh,
        "u_min": u_min,
        "u_max": u_max,
        "gap_min": gap_min,
        "gap_max": gap_max,
        "gap_ratio_max_min": float(gap_max / gap_min) if gap_min > 0.0 else math.inf,
        "at_lo_count": at_lo,
        "at_hi_count": at_hi,
        "solve_seconds": time.perf_counter() - started_at,
    }


# ---------------------------------------------------------------------------
# 3. Congestion & Crossing-Density wrapper at external delta_eff(K)
# ---------------------------------------------------------------------------

def compute_congestion_at_delta_eff(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    *,
    delta_eff: float,
    num_layers: int | None = None,
    crossing_table: dict[str, Any] | None = None,
    w_vis: int = DEFAULT_W_VIS,
    eps_c: float = DEFAULT_EPS_C,
    w_occ: float = DEFAULT_CONGESTION_WEIGHTS_V4[0],
    w_pierce: float = DEFAULT_CONGESTION_WEIGHTS_V4[1],
    w_dens: float = DEFAULT_CONGESTION_WEIGHTS_V4[2],
    w_xing: float = DEFAULT_CONGESTION_WEIGHTS_V4[3],
    mu: float = DEFAULT_MU,
    eta: float = DEFAULT_ETA,
    density_mode: str = "area",
    penetration_mode: str = "inclusive",
    use_crossing_density: bool = True,
    azimuths: Sequence[float] = AZIMUTHS,
    elevation: float = ELEVATION_PRIMARY,
) -> dict[str, Any]:
    """Wrap compute_gap_congestion and compute_window_crossing_table at external delta_eff."""
    d_eff = float(delta_eff)
    if not math.isfinite(d_eff) or d_eff <= 0.0:
        raise ValueError(f"delta_eff must be finite and strictly positive, got {delta_eff!r}.")

    started_at = time.perf_counter()
    z = extract_layers(data, layers)
    k_count = (int(z.max()) + 1 if len(z) else 0) if num_layers is None else int(num_layers)
    n_gaps = max(0, k_count - 1)
    if n_gaps == 0:
        empty_f: list[float] = []
        return {
            "num_layers": k_count,
            "delta_eff": d_eff,
            "pillars": [],
            "congestion": empty_f,
            "occlusion_raw": empty_f,
            "occlusion_density": empty_f,
            "occlusion_nonzero_gaps": 0,
            "omega_asym_total": 0.0,
            "piercing_raw": empty_f,
            "piercing_density": empty_f,
            "layer_density_raw": empty_f,
            "layer_density": empty_f,
            "crossing_raw": empty_f,
            "crossing_density": empty_f,
            "crossing_nonzero_gaps": 0,
            "window_crossing_total": 0.0,
            "max_norm_occ": 0.0,
            "max_norm_xing": 0.0,
            "crossing_table_seconds": 0.0,
            "elapsed_seconds": time.perf_counter() - started_at,
        }

    # Base 3-term congestion evaluated at external z_step_ratio = delta_eff.
    gap_stats = compute_gap_congestion(
        data,
        z,
        num_layers=k_count,
        eps_c=eps_c,
        w_occ=w_occ,
        w_pierce=w_pierce,
        w_dens=w_dens,
        mu=mu,
        eta=eta,
        density_mode=density_mode,
        penetration_mode=penetration_mode,
        azimuths=azimuths,
        elevation=elevation,
        z_step_ratio=d_eff,
    )

    xing_table_sec = 0.0
    if use_crossing_density and w_xing > 0.0:
        need_build = (
            crossing_table is None
            or int(crossing_table.get("cap", 0)) < k_count
            or not math.isclose(
                float(crossing_table.get("delta_vis", -1.0)),
                d_eff,
                rel_tol=1e-9,
                abs_tol=1e-12,
            )
            or int(crossing_table.get("w_vis", -1)) != int(w_vis)
        )
        if need_build:
            tbl = compute_window_crossing_table(
                data,
                max(1, k_count),
                d_eff,
                w_vis=w_vis,
                azimuths=azimuths,
                elevation=elevation,
                normalize_canvas="never",
            )
            xing_table_sec = float(tbl["elapsed_seconds"])
        else:
            tbl = crossing_table
        raw_x, norm_x, xing_total = compute_gap_crossing_density(tbl, z, num_layers=k_count)
    else:
        raw_x = np.zeros(n_gaps, dtype=np.float64)
        norm_x = np.zeros(n_gaps, dtype=np.float64)
        xing_total = 0.0

    congestion = (
        float(eps_c)
        + float(w_occ) * gap_stats["occlusion_density"]
        + float(w_pierce) * gap_stats["piercing_density"]
        + float(w_dens) * gap_stats["layer_density"]
        + (float(w_xing) * norm_x if use_crossing_density else 0.0)
    )
    occ_norm = gap_stats["occlusion_density"]
    return {
        "num_layers": k_count,
        "delta_eff": d_eff,
        "pillars": [int(v) for v in gap_stats["pillars"].tolist()],
        "congestion": congestion.tolist(),
        "occlusion_raw": gap_stats["occlusion_raw"].tolist(),
        "occlusion_density": occ_norm.tolist(),
        "occlusion_nonzero_gaps": int(np.count_nonzero(gap_stats["occlusion_raw"] > 0.0)),
        "omega_asym_total": float(gap_stats["omega_asym_total"]),
        "piercing_raw": gap_stats["piercing_raw"].tolist(),
        "piercing_density": gap_stats["piercing_density"].tolist(),
        "layer_density_raw": gap_stats["layer_density_raw"].tolist(),
        "layer_density": gap_stats["layer_density"].tolist(),
        "crossing_raw": raw_x.tolist(),
        "crossing_density": norm_x.tolist(),
        "crossing_nonzero_gaps": int(np.count_nonzero(raw_x > 0.0)),
        "window_crossing_total": float(xing_total),
        "max_norm_occ": float(np.max(occ_norm)) if len(occ_norm) else 0.0,
        "max_norm_xing": float(np.max(norm_x)) if len(norm_x) else 0.0,
        "crossing_table_seconds": xing_table_sec,
        "elapsed_seconds": time.perf_counter() - started_at,
    }


# ---------------------------------------------------------------------------
# 4. Cached geometry context & exact fast metric evaluators
# ---------------------------------------------------------------------------

def build_layout_context(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    *,
    delta_ref: float,
    azimuths: Sequence[float] = AZIMUTHS,
    elevation_primary: float = ELEVATION_PRIMARY,
    elevation_secondary: float = ELEVATION_SECONDARY,
    penetration_mode: str = "inclusive",
) -> dict[str, Any]:
    """Precompute Z-step-invariant geometry, topology, and baseline quantities once."""
    z = extract_layers(data, layers)
    n_edges = len(z)
    k_count = int(z.max()) + 1 if n_edges else 0
    used_layers = int(len(np.unique(z))) if n_edges else 0
    empty_layer_count = int(k_count - used_layers)

    overlaps = extract_overlaps_independent(data)
    overlap_violations = count_overlap_violations(data, z, overlaps=overlaps)
    pen_info = compute_penetration_info(
        data, z, num_layers=k_count, penetration_mode=penetration_mode,
    )
    gap_pillars = compute_gap_pillars(data, z, num_layers=k_count)
    b_int = float(compute_physical_pillar_length(data, z, None))
    n_shared_pillars = sum(1 for _, inc in _vertex_incident_edges(data) if len(inc) >= 2)

    faces = extract_normalized_faces(data)
    face_eids = [eid for eid, _, _ in faces]
    face_polys = [poly for _, poly, _ in faces]
    face_norm_areas = np.array([area for _, _, area in faces], dtype=np.float64)
    face_layers = np.array([int(z[eid]) for eid in face_eids], dtype=np.int64)
    base_single_comp = np.array(
        [
            _count_significant_polygon_components(
                poly, max(PROJ_AREA_EPS, CLEAN_SLIVER_REL_EPS * float(poly.area)),
            ) == 1
            for poly in face_polys
        ],
        dtype=bool,
    )
    med_face_area = float(np.median(face_norm_areas)) if len(face_norm_areas) else 0.0

    # Precompute rings and 2D contour crossings + elevation-dependent contour ink length.
    ring_faces = _extract_face_rings_xy(data)
    ring_eids = [eid for eid, _, _, _ in ring_faces]
    ring_rids = [rids for _, rids, _, _ in ring_faces]
    ring_pts = [pts for _, _, pts, _ in ring_faces]
    ring_layers = np.array([int(z[eid]) for eid in ring_eids], dtype=np.int64)

    if len(ring_faces) >= 2:
        segs_2d = _build_segment_arrays_from_rings(ring_pts, ring_eids, ring_rids)
        si_2d, _ = _query_segment_crossings_strtree(segs_2d, face_layers=None, check_shared_node_ids=True)
        x2d = int(len(si_2d))
    else:
        x2d = 0

    contour_ink_by_elev: dict[float, float] = {}
    base_proj_rings: dict[float, list[tuple[list[np.ndarray], float]]] = {}
    for elev in (float(elevation_primary), float(elevation_secondary)):
        az_inks: list[float] = []
        per_az: list[tuple[list[np.ndarray], float]] = []
        for az in azimuths:
            a, b, d_coef, e_coef, z_step = projection_matrix(az, elev, float(delta_ref))
            p_rings = [_project_ring_points(pts, 0.0, a, b, d_coef, e_coef, z_step) for pts in ring_pts]
            az_len = 0.0
            for pr in p_rings:
                az_len += float(np.sum(np.linalg.norm(np.roll(pr, -1, axis=0) - pr, axis=1)))
            az_inks.append(az_len)
            per_az.append((p_rings, z_step))
        contour_ink_by_elev[elev] = float(np.mean(az_inks)) if az_inks else 0.0
        base_proj_rings[elev] = per_az

    # Base projected polygons at height=0 per (elevation, azimuth) for fast translation by h * z_step.
    base_proj_polys: dict[float, list[tuple[list[BaseGeometry], float]]] = {}
    for elev in (float(elevation_primary), float(elevation_secondary)):
        per_az_polys: list[tuple[list[BaseGeometry], float]] = []
        for az in azimuths:
            a, b, d_coef, e_coef, z_step = projection_matrix(az, elev, float(delta_ref))
            polys_0 = [affine_transform(poly, [a, b, d_coef, e_coef, 0.0, 0.0]) for poly in face_polys]
            per_az_polys.append((polys_0, z_step))
        base_proj_polys[elev] = per_az_polys

    return {
        "data": data,
        "z": z,
        "n_edges": n_edges,
        "k_count": k_count,
        "used_layers": used_layers,
        "empty_layer_count": empty_layer_count,
        "delta_ref": float(delta_ref),
        "azimuths": tuple(float(a) for a in azimuths),
        "elevation_primary": float(elevation_primary),
        "elevation_secondary": float(elevation_secondary),
        "overlaps": overlaps,
        "overlap_violations": int(overlap_violations),
        "pen_info": {
            "inclusive": int(pen_info["inclusive"]),
            "strict": int(pen_info["strict"]),
            "boundary": int(pen_info["boundary"]),
            "active": int(pen_info["active"]),
        },
        "gap_pillars": gap_pillars,
        "n_shared_pillars": int(n_shared_pillars),
        "b_int": b_int,
        "face_eids": face_eids,
        "face_polys": face_polys,
        "face_norm_areas": face_norm_areas,
        "face_layers": face_layers,
        "base_single_comp": base_single_comp,
        "med_face_area": med_face_area,
        "ring_eids": ring_eids,
        "ring_rids": ring_rids,
        "ring_layers": ring_layers,
        "x2d": x2d,
        "contour_ink_by_elev": contour_ink_by_elev,
        "base_proj_rings": base_proj_rings,
        "base_proj_polys": base_proj_polys,
    }


def _evaluate_visibility_from_context(
    ctx: dict[str, Any],
    heights: np.ndarray,
    *,
    elevation: float,
    severe_threshold: float = DEFAULT_SEVERE_THRESHOLD,
    clean_threshold: float = DEFAULT_CLEAN_THRESHOLD,
    keep_hits_for_bands: bool = False,
) -> tuple[dict[str, Any], dict[str, Any] | None]:
    """Exact union visibility matching visnotes_visibility.evaluate_visibility identically."""
    elev = float(elevation)
    azimuths = ctx["azimuths"]
    n_az = len(azimuths)
    face_norm_areas = ctx["face_norm_areas"]
    n_faces = len(face_norm_areas)
    if n_faces == 0:
        res = {
            "mvar": 1.0,
            "mvar_worst": 1.0,
            "mvar_area_weighted": 1.0,
            "mvar_area_weighted_worst": 1.0,
            "sop50": 0,
            "sop50_ratio": 0.0,
            "sop50_worst_azimuth": 0,
            "cvr80": 1.0,
            "cvr80_worst": 1.0,
        }
        return res, None

    face_layers = ctx["face_layers"]
    face_heights = heights[face_layers]
    jacobian = math.sin(math.radians(elev))
    face_proj_areas = face_norm_areas * jacobian
    total_proj_area = float(face_proj_areas.sum())
    base_single_comp = ctx["base_single_comp"]
    per_az_base = ctx["base_proj_polys"][elev]

    vis_matrix = np.ones((n_az, n_faces), dtype=np.float64)
    clean_matrix = np.ones((n_az, n_faces), dtype=np.float64)
    mvar_by_az: dict[float, float] = {}
    mvar_aw_by_az: dict[float, float] = {}
    sop50_by_az: dict[float, int] = {}
    cvr80_by_az: dict[float, float] = {}

    proj_polys_by_az: list[list[BaseGeometry]] = []
    hits_by_az: list[tuple[np.ndarray, np.ndarray]] = []

    for az_idx, az in enumerate(azimuths):
        clean_matrix[az_idx] = base_single_comp.astype(np.float64)
        polys_0, z_step = per_az_base[az_idx]
        shifts = face_heights * z_step
        proj_polys = [
            affine_transform(poly, [1.0, 0.0, 0.0, 1.0, 0.0, float(sh)])
            for poly, sh in zip(polys_0, shifts.tolist(), strict=True)
        ]

        up_hits = np.empty(0, dtype=np.int64)
        lo_hits = np.empty(0, dtype=np.int64)
        if n_faces >= 2:
            left, right = STRtree(proj_polys).query(proj_polys, predicate="intersects")
            if len(left):
                mask = face_layers[left] > face_layers[right]
                up_hits = left[mask].astype(np.int64, copy=False)
                lo_hits = right[mask].astype(np.int64, copy=False)
                occluders: dict[int, list[BaseGeometry]] = {}
                for u_pos, v_pos in zip(up_hits.tolist(), lo_hits.tolist(), strict=True):
                    occluders.setdefault(v_pos, []).append(proj_polys[u_pos])
                for v_pos, upper_list in occluders.items():
                    denom = float(face_proj_areas[v_pos])
                    if denom <= 0.0:
                        continue
                    upper_union = upper_list[0] if len(upper_list) == 1 else unary_union(upper_list)
                    if not upper_union.is_valid:
                        upper_union = upper_union.buffer(0)
                    if upper_union is None or upper_union.is_empty:
                        continue
                    inter = proj_polys[v_pos].intersection(upper_union)
                    occluded_area = float(inter.area) if inter is not None and not inter.is_empty else 0.0
                    cov = min(1.0, max(0.0, occluded_area / denom))
                    vis_ratio = 1.0 - cov
                    vis_matrix[az_idx, v_pos] = vis_ratio
                    if vis_ratio + 1e-12 < clean_threshold:
                        clean_matrix[az_idx, v_pos] = 0.0
                    elif occluded_area > PROJ_AREA_EPS:
                        rem = _clean_polygonal(proj_polys[v_pos].difference(upper_union))
                        n_comp = _count_significant_polygon_components(
                            rem, max(PROJ_AREA_EPS, CLEAN_SLIVER_REL_EPS * denom),
                        )
                        clean_matrix[az_idx, v_pos] = 1.0 if n_comp == 1 else 0.0

        if keep_hits_for_bands:
            proj_polys_by_az.append(proj_polys)
            hits_by_az.append((up_hits, lo_hits))

        az_vis = vis_matrix[az_idx]
        az_clean = clean_matrix[az_idx]
        az_key = float(az)
        mvar_by_az[az_key] = float(az_vis.mean())
        mvar_aw_by_az[az_key] = (
            float(np.dot(face_proj_areas, az_vis) / total_proj_area)
            if total_proj_area > 0.0
            else 1.0
        )
        sop50_by_az[az_key] = int(np.count_nonzero(az_vis < severe_threshold))
        cvr80_by_az[az_key] = float(az_clean.mean())

    mean_vis_per_face = vis_matrix.mean(axis=0)
    sop50_mean = int(np.count_nonzero(mean_vis_per_face < severe_threshold))
    res = {
        "mvar": float(vis_matrix.mean()),
        "mvar_worst": float(min(mvar_by_az.values())),
        "mvar_area_weighted": float(np.mean(list(mvar_aw_by_az.values()))),
        "mvar_area_weighted_worst": float(min(mvar_aw_by_az.values())),
        "sop50": sop50_mean,
        "sop50_ratio": float(sop50_mean / n_faces),
        "sop50_worst_azimuth": int(max(sop50_by_az.values())),
        "cvr80": float(clean_matrix.mean()),
        "cvr80_worst": float(min(cvr80_by_az.values())),
    }
    cache = (
        {
            "proj_polys_by_az": proj_polys_by_az,
            "hits_by_az": hits_by_az,
            "face_proj_areas": face_proj_areas,
            "face_heights": face_heights,
        }
        if keep_hits_for_bands
        else None
    )
    return res, cache


def _evaluate_band_mvar_from_cache(
    ctx: dict[str, Any],
    band_cache: dict[str, Any],
    band_delta_h: float,
    *,
    full_mvar: float,
) -> dict[str, Any]:
    """Compute exact physical-height-band MVAR_dH reusing full-stack STRtree hits."""
    d_h = float(band_delta_h)
    delta_ref = float(ctx["delta_ref"])
    face_heights = band_cache["face_heights"]
    phys_face_h = face_heights * delta_ref
    n_faces = len(phys_face_h)
    if n_faces == 0:
        return {
            "band_delta_h": d_h,
            "window_count": 0,
            "mvar_mean": 1.0,
            "mvar_weighted": 1.0,
            "mvar_min": 1.0,
            "densest_mvar": 1.0,
            "densest_face_count": 0,
            "densest_h_start": 0.0,
            "densest_h_end": 0.0,
        }

    h_min = float(np.min(phys_face_h))
    h_max = float(np.max(phys_face_h))
    if d_h <= 0.0 or h_max - h_min <= d_h + 1e-12:
        return {
            "band_delta_h": d_h,
            "window_count": 1,
            "mvar_mean": float(full_mvar),
            "mvar_weighted": float(full_mvar),
            "mvar_min": float(full_mvar),
            "densest_mvar": float(full_mvar),
            "densest_face_count": int(n_faces),
            "densest_h_start": h_min,
            "densest_h_end": h_max,
        }

    unique_h = np.unique(phys_face_h)
    # Build deduplicated contiguous face-index bands [lo_pos, hi_pos] in height-sorted order.
    order = np.argsort(phys_face_h, kind="mergesort")
    sorted_h = phys_face_h[order]
    seen_ranges: set[tuple[int, int]] = set()
    windows: list[tuple[int, int, float, float]] = []
    for h0 in unique_h.tolist():
        lo_pos = int(np.searchsorted(sorted_h, h0 - 1e-12, side="left"))
        hi_pos = int(np.searchsorted(sorted_h, h0 + d_h + 1e-12, side="right"))
        if hi_pos <= lo_pos:
            continue
        key = (lo_pos, hi_pos)
        if key in seen_ranges:
            continue
        seen_ranges.add(key)
        windows.append((lo_pos, hi_pos, float(sorted_h[lo_pos]), float(sorted_h[hi_pos - 1])))

    # If the height band is too narrow relative to gap spacing, each slice contains 1 layer -> MVAR = 1.0.
    proj_polys_by_az = band_cache["proj_polys_by_az"]
    hits_by_az = band_cache["hits_by_az"]
    face_proj_areas = band_cache["face_proj_areas"]
    n_az = len(proj_polys_by_az)

    win_mvars: list[float] = []
    win_counts: list[int] = []
    win_spans: list[tuple[float, float]] = []
    # Exact memoization across sliding windows: identical (azimuth, lower_face, occluder_tuple)
    # yields the exact same visibility value (zero approximation).
    vis_pair_cache: dict[tuple[int, int, tuple[int, ...]], float] = {}

    # Pre-group full-stack hits by (az_idx, v_pos) for fast window filtering.
    occ_by_az_v: list[dict[int, tuple[int, ...]]] = []
    for az_idx in range(n_az):
        up_hits, lo_hits = hits_by_az[az_idx]
        grouped: dict[int, list[int]] = {}
        for u_pos, v_pos in zip(up_hits.tolist(), lo_hits.tolist(), strict=True):
            grouped.setdefault(v_pos, []).append(u_pos)
        occ_by_az_v.append({v: tuple(sorted(us)) for v, us in grouped.items()})

    for lo_pos, hi_pos, hs, he in windows:
        m_sub = hi_pos - lo_pos
        win_counts.append(m_sub)
        win_spans.append((hs, he))
        if m_sub <= 1:
            win_mvars.append(1.0)
            continue

        members = order[lo_pos:hi_pos].tolist()
        member_set = set(members)
        sub_sum = 0.0
        for az_idx in range(n_az):
            grouped = occ_by_az_v[az_idx]
            proj_polys = proj_polys_by_az[az_idx]
            vis_sum_az = 0.0
            for v_pos in members:
                all_u = grouped.get(v_pos)
                if not all_u:
                    vis_sum_az += 1.0
                    continue
                active_u = tuple(u for u in all_u if u in member_set)
                if not active_u:
                    vis_sum_az += 1.0
                    continue
                ckey = (az_idx, v_pos, active_u)
                cached_vis = vis_pair_cache.get(ckey)
                if cached_vis is not None:
                    vis_sum_az += cached_vis
                    continue
                denom = float(face_proj_areas[v_pos])
                if denom <= 0.0:
                    vis_val = 1.0
                else:
                    upper_union = (
                        proj_polys[active_u[0]]
                        if len(active_u) == 1
                        else unary_union([proj_polys[u] for u in active_u])
                    )
                    if not upper_union.is_valid:
                        upper_union = upper_union.buffer(0)
                    if upper_union is None or upper_union.is_empty:
                        vis_val = 1.0
                    else:
                        inter = proj_polys[v_pos].intersection(upper_union)
                        occluded = float(inter.area) if inter is not None and not inter.is_empty else 0.0
                        cov = min(1.0, max(0.0, occluded / denom))
                        vis_val = 1.0 - cov
                vis_pair_cache[ckey] = vis_val
                vis_sum_az += vis_val
            sub_sum += vis_sum_az
        win_mvars.append(float(sub_sum / (n_az * m_sub)))

    total_w = sum(win_counts)
    mvar_mean = float(np.mean(win_mvars))
    mvar_weighted = float(sum(mv * c for mv, c in zip(win_mvars, win_counts, strict=True)) / max(1, total_w))
    mvar_min = float(min(win_mvars))
    best_idx = max(range(len(win_mvars)), key=lambda i: (win_counts[i], -win_mvars[i]))
    return {
        "band_delta_h": d_h,
        "window_count": len(windows),
        "mvar_mean": mvar_mean,
        "mvar_weighted": mvar_weighted,
        "mvar_min": mvar_min,
        "densest_mvar": float(win_mvars[best_idx]),
        "densest_face_count": int(win_counts[best_idx]),
        "densest_h_start": float(win_spans[best_idx][0]),
        "densest_h_end": float(win_spans[best_idx][1]),
    }


def _evaluate_25d_crossings_with_bands(
    ctx: dict[str, Any],
    heights: np.ndarray,
    *,
    elevation: float,
    band_delta_5dv: float,
    band_delta_020h: float,
    w_vis: int = DEFAULT_W_VIS,
) -> dict[str, float]:
    """Compute X_2.5D, X_{2.5D, w=5} (index window), and physical-height-band X_{2.5D, dH}."""
    ring_eids = ctx["ring_eids"]
    if len(ring_eids) < 2:
        return {
            "x25d": 0.0,
            "x25d_w5": 0.0,
            "x25d_band_5dv": 0.0,
            "x25d_band_020h": 0.0,
        }

    elev = float(elevation)
    delta_ref = float(ctx["delta_ref"])
    ring_rids = ctx["ring_rids"]
    ring_layers = ctx["ring_layers"]
    ring_heights = heights[ring_layers]
    ring_phys_h = ring_heights * delta_ref
    per_az_rings = ctx["base_proj_rings"][elev]
    n_az = float(len(per_az_rings))

    sum_all = 0
    sum_w5 = 0
    sum_b5dv = 0
    sum_b020h = 0

    for p_rings_0, z_step in per_az_rings:
        shifted_rings = []
        for pos, r0 in enumerate(p_rings_0):
            rr = r0.copy()
            rr[:, 1] += float(ring_heights[pos]) * z_step
            shifted_rings.append(rr)
        segs = _build_segment_arrays_from_rings(shifted_rings, ring_eids, ring_rids)
        si, sj = _query_segment_crossings_strtree(
            segs, face_layers=ring_layers, check_shared_node_ids=True,
        )
        sum_all += int(len(si))
        if len(si):
            fp_i = segs["face_pos"][si]
            fp_j = segs["face_pos"][sj]
            dl = np.abs(ring_layers[fp_i] - ring_layers[fp_j])
            sum_w5 += int(np.count_nonzero((dl >= 1) & (dl <= int(w_vis))))
            dh_phys = np.abs(ring_phys_h[fp_i] - ring_phys_h[fp_j])
            sum_b5dv += int(np.count_nonzero(dh_phys <= float(band_delta_5dv) + 1e-12))
            sum_b020h += int(np.count_nonzero(dh_phys <= float(band_delta_020h) + 1e-12))

    return {
        "x25d": float(sum_all / n_az),
        "x25d_w5": float(sum_w5 / n_az),
        "x25d_band_5dv": float(sum_b5dv / n_az),
        "x25d_band_020h": float(sum_b020h / n_az),
    }


def compute_physical_height_band_metrics(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None,
    layer_heights: Sequence[float] | np.ndarray | None,
    *,
    delta_ref: float,
    band_delta_h: float,
    azimuths: Sequence[float] = AZIMUTHS,
    elevation: float = ELEVATION_PRIMARY,
) -> dict[str, Any]:
    """Standalone exact physical-height-band (MVAR_dH, X_{2.5D, dH}) evaluator."""
    ctx = build_layout_context(
        data, layers, delta_ref=delta_ref, azimuths=azimuths, elevation_primary=elevation,
    )
    k_count = ctx["k_count"]
    heights = (
        np.arange(k_count, dtype=np.float64)
        if layer_heights is None
        else np.asarray(layer_heights, dtype=np.float64)
    )
    vis, cache = _evaluate_visibility_from_context(
        ctx, heights, elevation=elevation, keep_hits_for_bands=True,
    )
    band = (
        _evaluate_band_mvar_from_cache(ctx, cache, band_delta_h, full_mvar=vis["mvar"])
        if cache is not None
        else {
            "band_delta_h": float(band_delta_h),
            "window_count": 0,
            "mvar_mean": 1.0,
            "mvar_weighted": 1.0,
            "mvar_min": 1.0,
            "densest_mvar": 1.0,
            "densest_face_count": 0,
            "densest_h_start": 0.0,
            "densest_h_end": 0.0,
        }
    )
    xing = _evaluate_25d_crossings_with_bands(
        ctx, heights, elevation=elevation, band_delta_5dv=band_delta_h, band_delta_020h=band_delta_h,
    )
    band["x25d_band"] = xing["x25d_band_5dv"]
    band["x25d_full"] = xing["x25d"]
    band["full_mvar"] = vis["mvar"]
    return band


def evaluate_gap_layout_metrics(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None,
    layer_heights: Sequence[float] | np.ndarray | None,
    *,
    delta_ref: float,
    h_ref: float,
    ctx: dict[str, Any] | None = None,
    include_secondary_elev: bool = True,
    include_band_metrics: bool = True,
    include_crossings: bool = True,
    w_vis: int = DEFAULT_W_VIS,
) -> dict[str, Any]:
    """Evaluate comprehensive fixed-height metrics with strict B_int vs B_phys separation."""
    d_ref = float(delta_ref)
    if ctx is None:
        ctx = build_layout_context(data, layers, delta_ref=d_ref)
    z = ctx["z"]
    k_count = ctx["k_count"]
    if layer_heights is None:
        heights = np.arange(k_count, dtype=np.float64)
    else:
        heights = np.asarray(layer_heights, dtype=np.float64)
        if heights.ndim != 1 or len(heights) < k_count or not np.all(np.isfinite(heights)):
            raise ValueError(f"Invalid layer_heights for K={k_count}.")
        heights = heights[:k_count]

    total_height_unit = float(heights[-1] - heights[0]) if k_count >= 2 else 0.0
    total_height_phys = float(total_height_unit * d_ref)
    height_order_violations = int(np.count_nonzero(np.diff(heights) <= 0.0)) if k_count >= 2 else 0
    dh = np.diff(heights) if k_count >= 2 else np.empty(0, dtype=np.float64)
    gap_min = float(np.min(dh)) if len(dh) else 0.0
    gap_max = float(np.max(dh)) if len(dh) else 0.0
    gap_ratio = float(gap_max / gap_min) if len(dh) and gap_min > 0.0 else (1.0 if not len(dh) else math.inf)
    delta_eff_mean = float(total_height_phys / (k_count - 1)) if k_count >= 2 else d_ref
    s_eff_mean = float(delta_eff_mean / d_ref) if k_count >= 2 else 1.0

    # Strict separation of pillar lengths:
    #   B_int    : sum(M_v - m_v) in integer layers (scale-invariant)
    #   B_unit_h : sum(h_{M_v} - h_{m_v}) in delta_ref-normalized height units (= s * B_int for uniform)
    #   B_phys   : delta_ref * B_unit_h in unit-canvas physical Z (= delta_eff * B_int for uniform)
    #   pillar_ink_length : B_phys * cos(35 deg) on screen projection
    b_int = float(ctx["b_int"])
    b_unit_h = float(compute_physical_pillar_length(data, z, heights if k_count else None))
    b_phys = float(b_unit_h * d_ref)
    cos35 = math.cos(math.radians(ctx["elevation_primary"]))
    pillar_ink_35 = float(b_phys * cos35)
    contour_ink_35 = float(ctx["contour_ink_by_elev"][ctx["elevation_primary"]])
    ink_ratio_35 = float(pillar_ink_35 / contour_ink_35) if contour_ink_35 > 0.0 else 0.0
    n_shared = int(ctx["n_shared_pillars"])
    proj_mean_pillar_len = float(pillar_ink_35 / n_shared) if n_shared > 0 else 0.0

    # Dimensionless face-size-to-vertical-shift ratio sqrt(medA) / (dz * cot(35 deg))
    cot35 = 1.0 / math.tan(math.radians(ctx["elevation_primary"]))
    med_area = float(ctx["med_face_area"])
    sqrt_med_a = math.sqrt(max(0.0, med_area))
    dz_cot35 = delta_eff_mean * cot35
    face_to_shift = float(sqrt_med_a / dz_cot35) if dz_cot35 > 0.0 else math.inf

    band_5dv = 5.0 * d_ref
    band_020h = 0.20 * float(h_ref)

    vis35, cache35 = _evaluate_visibility_from_context(
        ctx, heights, elevation=ctx["elevation_primary"], keep_hits_for_bands=include_band_metrics,
    )
    out: dict[str, Any] = {
        "num_layers": int(k_count),
        "used_layers": int(ctx["used_layers"]),
        "empty_layer_count": int(ctx["empty_layer_count"]),
        "delta_ref": d_ref,
        "delta_eff_mean": delta_eff_mean,
        "s_factor_mean": s_eff_mean,
        "total_height_unit": total_height_unit,
        "total_height_phys": total_height_phys,
        "gap_min": gap_min,
        "gap_max": gap_max,
        "gap_ratio_max_min": gap_ratio,
        "overlap_violation_count": int(ctx["overlap_violations"]),
        "height_order_violation_count": int(height_order_violations),
        "penetration_inclusive": int(ctx["pen_info"]["inclusive"]),
        "penetration_strict": int(ctx["pen_info"]["strict"]),
        "penetration_boundary": int(ctx["pen_info"]["boundary"]),
        "b_int": b_int,
        "b_unit_h": b_unit_h,
        "b_phys": b_phys,
        "pillar_ink_length_35": pillar_ink_35,
        "contour_ink_length_35": contour_ink_35,
        "ink_ratio_35": ink_ratio_35,
        "projected_mean_pillar_len": proj_mean_pillar_len,
        "median_face_area": med_area,
        "sqrt_medA_over_dz_cot35": face_to_shift,
        "mvar_35": vis35["mvar"],
        "mvar_worst_35": vis35["mvar_worst"],
        "mvar_aw_35": vis35["mvar_area_weighted"],
        "mvar_aw_worst_35": vis35["mvar_area_weighted_worst"],
        "cvr80_35": vis35["cvr80"],
        "cvr80_worst_35": vis35["cvr80_worst"],
        "sop50_35": vis35["sop50"],
        "sop50_ratio_35": vis35["sop50_ratio"],
        "sop50_worst_az_35": vis35["sop50_worst_azimuth"],
        "x2d": int(ctx["x2d"]),
    }

    if include_secondary_elev:
        vis18, _ = _evaluate_visibility_from_context(
            ctx, heights, elevation=ctx["elevation_secondary"], keep_hits_for_bands=False,
        )
        out.update({
            "mvar_18": vis18["mvar"],
            "mvar_worst_18": vis18["mvar_worst"],
            "mvar_aw_18": vis18["mvar_area_weighted"],
            "cvr80_18": vis18["cvr80"],
            "sop50_18": vis18["sop50"],
            "sop50_ratio_18": vis18["sop50_ratio"],
        })
    else:
        out.update({
            "mvar_18": None,
            "mvar_worst_18": None,
            "mvar_aw_18": None,
            "cvr80_18": None,
            "sop50_18": None,
            "sop50_ratio_18": None,
        })

    if include_band_metrics and cache35 is not None:
        b5 = _evaluate_band_mvar_from_cache(ctx, cache35, band_5dv, full_mvar=vis35["mvar"])
        b20 = _evaluate_band_mvar_from_cache(ctx, cache35, band_020h, full_mvar=vis35["mvar"])
        out.update({
            "band_5dv": band_5dv,
            "mvar_band_5dv": b5["mvar_mean"],
            "mvar_band_5dv_weighted": b5["mvar_weighted"],
            "mvar_band_5dv_densest": b5["densest_mvar"],
            "mvar_band_5dv_windows": b5["window_count"],
            "band_020h": band_020h,
            "mvar_band_020h": b20["mvar_mean"],
            "mvar_band_020h_weighted": b20["mvar_weighted"],
            "mvar_band_020h_densest": b20["densest_mvar"],
            "mvar_band_020h_windows": b20["window_count"],
        })
    else:
        out.update({
            "band_5dv": band_5dv,
            "mvar_band_5dv": None,
            "mvar_band_5dv_weighted": None,
            "mvar_band_5dv_densest": None,
            "mvar_band_5dv_windows": None,
            "band_020h": band_020h,
            "mvar_band_020h": None,
            "mvar_band_020h_weighted": None,
            "mvar_band_020h_densest": None,
            "mvar_band_020h_windows": None,
        })

    if include_crossings:
        xc = _evaluate_25d_crossings_with_bands(
            ctx,
            heights,
            elevation=ctx["elevation_primary"],
            band_delta_5dv=band_5dv,
            band_delta_020h=band_020h,
            w_vis=w_vis,
        )
        out.update(xc)
    else:
        out.update({
            "x25d": None,
            "x25d_w5": None,
            "x25d_band_5dv": None,
            "x25d_band_020h": None,
        })

    return out


# ---------------------------------------------------------------------------
# 5. Invariant 4' auditor
# ---------------------------------------------------------------------------

def audit_invariant_4_prime(
    *,
    height_mode: str,
    layers: Sequence[int] | np.ndarray,
    layer_heights: Sequence[float] | np.ndarray,
    delta_ref: float,
    expected_total_height_phys: float,
    s_factor: float,
    overlap_violation_count: int,
    penetration_inclusive: int,
    reference_penetration_inclusive: int,
    b_int: float,
    b_unit_h: float,
    b_phys: float,
    wf_result: dict[str, Any] | None = None,
    alpha_min: float = DEFAULT_ALPHA_MIN,
    alpha_max: float = DEFAULT_ALPHA_MAX,
    kkt_tol: float = 1e-12,
    height_tol: float = 1e-11,
) -> dict[str, Any]:
    """Audit Invariant 4' for any fixed-step, adaptive, or fixed-height layout."""
    z = np.asarray(layers, dtype=np.int64)
    h = np.asarray(layer_heights, dtype=np.float64)
    k_count = int(z.max()) + 1 if len(z) else 0
    used_layers = int(len(np.unique(z))) if len(z) else 0
    empty_layers = int(k_count - used_layers)
    d_ref = float(delta_ref)
    s = float(s_factor)
    violations: list[str] = []

    if len(h) < k_count or not np.all(np.isfinite(h)):
        violations.append(f"layer_heights invalid for K={k_count}")
        actual_total_unit = float("nan")
        actual_total_phys = float("nan")
        height_order_violations = -1
        gap_min = gap_max = u_min = u_max = gap_ratio = float("nan")
    else:
        h_k = h[:k_count]
        actual_total_unit = float(h_k[-1] - h_k[0]) if k_count >= 2 else 0.0
        actual_total_phys = float(actual_total_unit * d_ref)
        height_order_violations = int(np.count_nonzero(np.diff(h_k) <= 0.0)) if k_count >= 2 else 0
        dh = np.diff(h_k) if k_count >= 2 else np.empty(0, dtype=np.float64)
        gap_min = float(np.min(dh)) if len(dh) else 0.0
        gap_max = float(np.max(dh)) if len(dh) else 0.0
        gap_ratio = float(gap_max / gap_min) if len(dh) and gap_min > 0.0 else (1.0 if not len(dh) else math.inf)
        u_arr = (dh / s) if (len(dh) and s > 0.0) else dh
        u_min = float(np.min(u_arr)) if len(u_arr) else 0.0
        u_max = float(np.max(u_arr)) if len(u_arr) else 0.0

    height_err = abs(actual_total_phys - float(expected_total_height_phys))
    h_tol_eff = max(float(height_tol), 1e-11 * max(1.0, abs(float(expected_total_height_phys))))
    height_ok = math.isfinite(height_err) and height_err <= h_tol_eff
    if not height_ok:
        violations.append(
            f"total_height mismatch: actual={actual_total_phys:.15g} vs expected={expected_total_height_phys:.15g} (err={height_err:.3e})"
        )

    if empty_layers != 0:
        violations.append(f"empty_layer_count={empty_layers} != 0")
    if int(overlap_violation_count) != 0:
        violations.append(f"overlap_violation_count={overlap_violation_count} != 0")
    if height_order_violations != 0:
        violations.append(f"height_order_violation_count={height_order_violations} != 0")

    pz_ok = int(penetration_inclusive) == int(reference_penetration_inclusive)
    if not pz_ok:
        violations.append(
            f"P(z) invariance violated: {penetration_inclusive} != ref {reference_penetration_inclusive}"
        )

    b_phys_expected = float(b_unit_h) * d_ref
    b_sep_err = abs(float(b_phys) - b_phys_expected)
    b_sep_ok = b_sep_err <= max(1e-12, 1e-11 * max(1.0, abs(b_phys_expected)))
    if k_count >= 2 and b_int > 0.0 and gap_min > 0.0:
        if float(b_unit_h) < float(b_int) * gap_min - 1e-9 or float(b_unit_h) > float(b_int) * gap_max + 1e-9:
            b_sep_ok = False
            violations.append("B_unit_h outside [B_int * gap_min, B_int * gap_max]")
    if not b_sep_ok:
        violations.append(f"B_phys separation mismatch: err={b_sep_err:.3e}")

    u_box_ok = True
    kkt_u_max: float | None = None
    kkt_dh_max: float | None = None
    kkt_ok: bool | None = None
    if wf_result is not None:
        if k_count >= 2:
            if u_min < float(alpha_min) - 1e-9 or u_max > float(alpha_max) + 1e-9:
                u_box_ok = False
                violations.append(
                    f"u out of bounds [{alpha_min}, {alpha_max}]: [{u_min:.6g}, {u_max:.6g}]"
                )
        kkt_u_max = float(wf_result["kkt_u"]["max_residual"])
        kkt_dh_max = float(wf_result["kkt_dh"]["max_residual"])
        # Allow minor float64 scaling on physical eq residual only up to kkt_tol * max(1, s) if strict fails?
        # Requirement specifies kkt_residual <= 1e-12 on both normalized u and physical coords.
        kkt_ok = (kkt_u_max <= float(kkt_tol)) and (kkt_dh_max <= float(kkt_tol))
        if not kkt_ok:
            violations.append(
                f"KKT residual exceeds {kkt_tol:.1e}: u={kkt_u_max:.3e}, dh={kkt_dh_max:.3e}"
            )

    passed = len(violations) == 0
    return {
        "passed": passed,
        "height_mode": height_mode,
        "num_layers": k_count,
        "used_layers": used_layers,
        "empty_layer_count": empty_layers,
        "delta_ref": d_ref,
        "s_factor": s,
        "expected_total_height": float(expected_total_height_phys),
        "actual_total_height": actual_total_phys,
        "actual_total_height_unit": actual_total_unit,
        "height_error": height_err,
        "height_ok": height_ok,
        "u_min": u_min,
        "u_max": u_max,
        "u_box_ok": u_box_ok,
        "gap_min": gap_min,
        "gap_max": gap_max,
        "gap_ratio_max_min": gap_ratio,
        "kkt_u_max_residual": kkt_u_max,
        "kkt_dh_max_residual": kkt_dh_max,
        "kkt_ok": kkt_ok,
        "overlap_violation_count": int(overlap_violation_count),
        "height_order_violation_count": int(height_order_violations),
        "penetration_inclusive": int(penetration_inclusive),
        "reference_penetration_inclusive": int(reference_penetration_inclusive),
        "pz_vertical_invariance_ok": pz_ok,
        "b_int": float(b_int),
        "b_unit_h": float(b_unit_h),
        "b_phys": float(b_phys),
        "b_phys_separation_ok": b_sep_ok,
        "violations": violations,
    }


__all__ = [
    "ROOT",
    "BENCH_DIR",
    "BENCH_COMMIT",
    "BENCH_DATASETS",
    "BENCH_METHODS",
    "HEIGHT_REGIMES",
    "DEFAULT_ALPHA_MIN",
    "DEFAULT_ALPHA_MAX",
    "DEFAULT_BETA_PIL_GRID",
    "DEFAULT_BETA_REG_GRID",
    "ELEVATION_PRIMARY",
    "ELEVATION_SECONDARY",
    "AZIMUTHS",
    "compute_height_references",
    "compute_s_factor",
    "compute_physical_kkt_residual",
    "solve_normalized_water_filling",
    "compute_congestion_at_delta_eff",
    "build_layout_context",
    "compute_physical_height_band_metrics",
    "evaluate_gap_layout_metrics",
    "audit_invariant_4_prime",
]
