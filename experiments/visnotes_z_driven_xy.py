#!/usr/bin/env python3
"""Z-Driven Bounded XY Relaxation engine and controlled Blind-XY-Sep baseline.

Implements Phase 1B of research_plan_revision.md (Rev. 2, 2026-12-17):
  1. Bounded displacement ball ||p_v - p_v^(0)||_2 <= tau * S_ref (tau = 0 strictly
     subsumes fixed-XY) with local simplicity, orientation, minimum distance,
     area-ratio [0.65, 1.45], regularity (+15% ind / +5% mean), and hull-deficit
     (+0.05) guards, safely freezing vertices of initially non-simple/degenerate faces.
  2. Polynomial-time bounded near-maximum clique extraction (M_clq <= 128) and
     Z-diagnosed bottleneck extraction (E_clq, P_active, E_can).
  3. Three dedicated XY operators coupled 1-to-1 with local E_XY line search:
       - Clique-Breaker (Hitting-Set greedy + 3-tier soft move: intruding-vertex
         retraction -> inverse-degree soft shift -> 1-ring shape absorption)
       - Piercing-Pushout (active non-member pillar piercing boundary pushout)
       - Canopy-Slide (residual oblique canopy lower-face lateral escape)
  4. Alternating Z-XY co-optimization with guarded lexicographic monotonic
     XY-Z Paradox Guard on the dataset-fixed WYSIWYG step delta_vis(K_ref).
  5. Controlled Blind-XY-Sep baseline using polygon_layout.polygon_arrange
     (C++17 64-direction support-interval separation) under identical tau,
     identical shape guards, and identical Z/Adaptive-Z backend without Z diagnostics.
"""

from __future__ import annotations

import copy
from dataclasses import asdict, dataclass, replace
from itertools import groupby
import math
from pathlib import Path
import random
import time
from typing import Any, Sequence

import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree
import shapely
from shapely import STRtree
from shapely.affinity import affine_transform
from shapely.geometry import Point, Polygon
from shapely.ops import nearest_points

from experiments.clique_core_shell import (
    CliqueCoreShellConfig,
    clique_core_shell_layering,
    coerce_canopy_table,
)
from experiments.visnotes_visibility import (
    AREA_TOLERANCE,
    DEFAULT_CLEAN_THRESHOLD,
    DEFAULT_SLICE_WINDOW,
    PROJ_AREA_EPS,
    PROJ_AZIMUTHS,
    PROJ_ELEVATION,
    attach_z_spacing_to_layout,
    canonical_z_step,
    evaluate_mental_map,
    evaluate_visibility,
    evaluate_z_slice_window_visibility,
    extract_overlaps_independent,
    projection_matrix,
    solve_adaptive_z_spacing,
)
from native.compact_search import DEFAULT_LIBRARY
from solve_layers_compact import (
    Config,
    Objective,
    clique_witness,
    extract_overlaps_strtree,
    initial_coloring,
    solve,
)
from solve_layers_tree import prepare_problem


@dataclass(frozen=True)
class ZDrivenXYConfig:
    """Configuration for Z-Driven Bounded XY Relaxation and alternating Z-XY loop."""

    tau: float = 0.05
    t_alt: int = 2
    z_budget_mid: int = 6000
    z_budget_final: int = 20000
    z_init_mode: str = "ccs"  # "ccs" or "dsatur"
    z_guided_prob: float = 0.50
    alpha: float = 0.25
    gamma: float = 0.25
    canopy_weight: float = 4.0
    canopy_mu: float = 0.5
    canopy_eta: float = 1.0
    canopy_kappa_min: float = 0.05
    reg: float = 1e-5
    penetration_mode: str = "inclusive"
    # Stage-2 Adaptive Z-Spacing defaults (updated per Phase 1A sensitivity).
    adaptive_beta_pil: float = 0.50
    adaptive_beta_reg: float = 0.15
    adaptive_delta_min: float = 0.45
    adaptive_delta_max: float = 2.25
    # Bottleneck extraction and XY operator limits.
    max_cliques: int = 128
    clique_slack: int = 2
    max_clique_pairs_per_round: int = 64
    max_piercing_per_round: int = 48
    max_canopy_per_round: int = 48
    enable_clique_breaker: bool = True
    enable_piercing_pushout: bool = True
    enable_canopy_slide: bool = True
    # E_XY energy weights (§2.3(2)).
    w_clq: float = 1.0
    w_can: float = 1.0
    w_prc: float = 1.5
    w_bar: float = 4.0
    w_anc: float = 0.10
    w_shp: float = 0.35
    # Hard local shape & topology guards (§2.1).
    area_ratio_min: float = 0.65
    area_ratio_max: float = 1.45
    max_ind_reg_increase: float = 0.15
    max_mean_reg_increase: float = 0.05
    max_hull_deficit_increase: float = 0.05
    min_dist_rel_floor: float = 0.35
    min_dist_abs_ratio: float = 1e-4
    # Guarded lexicographic monotonic acceptance gate (§3.3).
    eps_mvar: float = 0.005
    max_bphys_increase_ratio: float = 0.05
    # Staged-tau warm-start schedule (§Phase 2 monotonic Pareto guarantee).
    staged_tau: bool = True
    tau_stage_step: float = 0.02
    max_tau_stages: int = 4
    # Post-Z active piercing suppression after accepted rounds / layer compression.
    post_piercing_passes: int = 2
    post_piercing_max_attempts: int = 96
    # Viewer displacement-ghost metadata ("initial_nodes": [[x0, y0], ...]).
    include_initial_nodes: bool = True
    # Randomness & backend.
    seed: int = 0
    backend: str = "auto"
    native_library: Path | None = None
    # Blind-XY-Sep L-BFGS-B iterations.
    blind_iterations: int = 80
    blind_rounds: int = 2

    def __post_init__(self) -> None:
        if not math.isfinite(self.tau) or self.tau < 0.0:
            raise ValueError(f"tau must be finite and nonnegative, got {self.tau!r}")
        if self.t_alt < 0:
            raise ValueError(f"t_alt must be nonnegative, got {self.t_alt!r}")
        if self.z_init_mode not in ("ccs", "dsatur"):
            raise ValueError(f"Unknown z_init_mode: {self.z_init_mode!r}")
        if self.z_budget_mid < 0 or self.z_budget_final < 0:
            raise ValueError("Z iteration budgets must be nonnegative.")
        if not (0.0 < self.area_ratio_min <= 1.0 <= self.area_ratio_max):
            raise ValueError("Invalid area_ratio bounds.")
        if self.max_cliques < 1:
            raise ValueError("max_cliques must be >= 1.")
        if not math.isfinite(self.tau_stage_step) or self.tau_stage_step <= 0.0:
            raise ValueError(f"tau_stage_step must be finite and positive, got {self.tau_stage_step!r}")
        if self.max_tau_stages < 1:
            raise ValueError(f"max_tau_stages must be >= 1, got {self.max_tau_stages!r}")
        if self.post_piercing_passes < 0 or self.post_piercing_max_attempts < 0:
            raise ValueError("post_piercing_passes and post_piercing_max_attempts must be nonnegative.")


def build_tau_schedule(
    target_tau: float,
    *,
    step: float = 0.02,
    max_stages: int = 4,
) -> tuple[float, ...]:
    """Build an automatic ascending staged-tau schedule ending at target_tau.

    Examples (step=0.02, max_stages=4):
      0.00 -> ()
      0.02 -> (0.02,)
      0.04 -> (0.02, 0.04)
      0.05 -> (0.02, 0.04, 0.05)
      0.06 -> (0.02, 0.04, 0.06)
      0.08 -> (0.02, 0.04, 0.06, 0.08)
      0.10 -> (0.02, 0.04, 0.06, 0.10)
    """
    tau_f = float(target_tau)
    if not math.isfinite(tau_f) or tau_f < 0.0:
        raise ValueError(f"target_tau must be finite and nonnegative, got {target_tau!r}")
    if tau_f <= 0.0:
        return ()
    if max_stages <= 1 or step <= 0.0 or tau_f <= step + 1e-12:
        return (tau_f,)
    stages: list[float] = []
    for k in range(1, int(max_stages)):
        cand = round(float(k) * float(step), 10)
        if cand < tau_f - 1e-12:
            stages.append(cand)
        else:
            break
    stages.append(tau_f)
    return tuple(stages)


def _normalize_tau_schedule(
    target_tau: float,
    tau_schedule: Sequence[float] | None,
    cfg: ZDrivenXYConfig,
) -> tuple[float, ...]:
    """Validate and normalize an explicit or automatic staged-tau schedule."""
    tau_f = float(target_tau)
    if tau_schedule is None:
        if tau_f <= 0.0:
            return ()
        if cfg.staged_tau:
            return build_tau_schedule(
                tau_f,
                step=float(cfg.tau_stage_step),
                max_stages=int(cfg.max_tau_stages),
            )
        return (tau_f,)

    cleaned: list[float] = []
    prev = -1.0
    for raw in tau_schedule:
        val = float(raw)
        if not math.isfinite(val) or val < 0.0:
            raise ValueError(f"tau_schedule values must be finite and nonnegative, got {raw!r}")
        if val > tau_f + 1e-12:
            raise ValueError(f"tau_schedule value {val} exceeds target tau {tau_f}.")
        if val + 1e-12 < prev:
            raise ValueError(f"tau_schedule must be non-decreasing, got {list(tau_schedule)!r}")
        prev = val
        if val <= 0.0:
            continue
        clamped = min(val, tau_f)
        if not cleaned or clamped > cleaned[-1] + 1e-12:
            cleaned.append(clamped)
    return tuple(cleaned)


def attach_initial_nodes_to_layout(
    layout: dict[str, Any],
    ref_data: dict[str, Any],
    *,
    inplace: bool = False,
) -> dict[str, Any]:
    """Attach lightweight initial XY coordinates (`initial_nodes`: [[x0, y0], ...]) for viewer ghosts.

    Preserves full backward compatibility with all existing layout consumers by adding
    only a top-level array aligned 1-to-1 with `layout["nodes"]`.
    """
    out = layout if inplace else copy.deepcopy(layout)
    ref_nodes = ref_data.get("nodes", ())
    ref_by_id = {
        n["id"]: [float(n["x"]), float(n["y"])]
        for n in ref_nodes
        if isinstance(n, dict) and "id" in n and "x" in n and "y" in n
    }
    initial_coords: list[list[float]] = []
    for node in out.get("nodes", ()):
        nid = node["id"]
        if nid in ref_by_id:
            initial_coords.append(list(ref_by_id[nid]))
        else:
            initial_coords.append([float(node["x"]), float(node["y"])])
    out["initial_nodes"] = initial_coords
    return out


def _signed_area_2d(pts: np.ndarray) -> float:
    if len(pts) < 3:
        return 0.0
    x = pts[:, 0]
    y = pts[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y))


def _poly_descriptors(pts: np.ndarray) -> tuple[bool, Polygon | None, float, float, float, float]:
    """Return (valid_simple, poly, signed_area, area, regularity_ratio, hull_deficit)."""
    if len(pts) < 3:
        return False, None, 0.0, 0.0, float("inf"), 1.0
    s_area = _signed_area_2d(pts)
    poly = Polygon(pts)
    if not poly.is_valid or poly.is_empty or poly.geom_type != "Polygon":
        return False, None, s_area, 0.0, float("inf"), 1.0
    area = float(poly.area)
    if area <= 0.0:
        return False, None, s_area, 0.0, float("inf"), 1.0
    perim = float(poly.length)
    n_v = len(pts)
    denom = 4.0 * n_v * math.tan(math.pi / n_v) * area
    reg_ratio = (perim * perim / denom) if denom > 0.0 else float("inf")
    hull_area = float(poly.convex_hull.area)
    hull_def = max(0.0, 1.0 - area / hull_area) if hull_area > 0.0 else 1.0
    return True, poly, s_area, area, float(reg_ratio), float(hull_def)


class BoundedXYWorkspace:
    """Fast local geometry, hard guard checker, and incremental E_XY evaluator."""

    def __init__(self, data: dict[str, Any], cfg: ZDrivenXYConfig) -> None:
        self.base_data = data
        self.cfg = cfg
        nodes = data.get("nodes", ())
        edges = data.get("hyperedges", ())
        self.n_nodes = len(nodes)
        self.n_edges = len(edges)
        self.node_ids = [n["id"] for n in nodes]
        self.node_idx = {nid: i for i, nid in enumerate(self.node_ids)}
        self.ref_xy = (
            np.asarray([(float(n["x"]), float(n["y"])) for n in nodes], dtype=np.float64)
            if self.n_nodes
            else np.zeros((0, 2), dtype=np.float64)
        )
        self.cur_xy = self.ref_xy.copy()
        self.s_ref = float(max(np.ptp(self.ref_xy, axis=0))) if self.n_nodes >= 2 else 1.0
        if self.s_ref <= 0.0:
            self.s_ref = 1.0
        self.min_valid_area = 1e-12 * (self.s_ref * self.s_ref)
        # Apply tiny safety margin on projection radius so audited max_disp <= tau holds strictly.
        self.tau_abs = float(cfg.tau) * self.s_ref * (1.0 - 1e-11)

        # Normalized affine reference matching extract_normalized_faces / solve_layers_compact.
        if self.n_nodes:
            self.norm_center = (self.ref_xy.max(axis=0) + self.ref_xy.min(axis=0)) / 2.0
        else:
            self.norm_center = np.zeros(2, dtype=np.float64)

        # Node incidence & degrees.
        self.edge_node_idx: list[tuple[int, ...]] = []
        self.edge_node_sets: list[frozenset[int]] = []
        inc_edges: list[list[int]] = [[] for _ in range(self.n_nodes)]
        for e_idx, edge in enumerate(edges):
            raw_ids = [self.node_idx[nid] for nid in edge.get("nodes", ()) if nid in self.node_idx]
            uniq = tuple(sorted(set(raw_ids)))
            self.edge_node_idx.append(uniq)
            self.edge_node_sets.append(frozenset(uniq))
            for v in uniq:
                inc_edges[v].append(e_idx)
        self.node_incident_edges: tuple[tuple[int, ...], ...] = tuple(tuple(lst) for lst in inc_edges)
        self.node_degrees = np.array([max(1, len(lst)) for lst in inc_edges], dtype=np.float64)

        # Reference minimum node distance per vertex and precomputed squared floors.
        if self.n_nodes >= 2:
            self.ref_dmin = cKDTree(self.ref_xy).query(self.ref_xy, k=2)[0][:, 1]
        else:
            self.ref_dmin = np.zeros(self.n_nodes, dtype=np.float64)
        abs_floor = float(cfg.min_dist_abs_ratio) * self.s_ref
        self.all_min_dist_floors = np.where(
            self.ref_dmin < abs_floor,
            float(cfg.min_dist_rel_floor) * self.ref_dmin,
            np.maximum(abs_floor, float(cfg.min_dist_rel_floor) * self.ref_dmin),
        )
        self.all_min_dist_floors_sq = self.all_min_dist_floors * self.all_min_dist_floors
        self.moved_ever = np.zeros(self.n_nodes, dtype=bool)
        # Incremental exact overlap-area cache on current cur_polys (keyed by sorted (a, b)).
        self._ov_cache: dict[tuple[int, int], float] = {}
        self._ov_cache_by_face: dict[int, set[tuple[int, int]]] = {}

        # Face descriptors and initial validity classification.
        self.face_rings: list[np.ndarray | None] = [None] * self.n_edges
        self.face_valid_init = np.zeros(self.n_edges, dtype=bool)
        self.frozen_nodes: set[int] = set()
        self.ref_signed_area = np.zeros(self.n_edges, dtype=np.float64)
        self.ref_area = np.zeros(self.n_edges, dtype=np.float64)
        self.ref_reg = np.ones(self.n_edges, dtype=np.float64)
        self.ref_hull = np.zeros(self.n_edges, dtype=np.float64)
        self.cur_polys: list[Polygon | None] = [None] * self.n_edges
        self.cur_area = np.zeros(self.n_edges, dtype=np.float64)
        self.cur_reg = np.ones(self.n_edges, dtype=np.float64)
        self.cur_hull = np.zeros(self.n_edges, dtype=np.float64)
        self.cur_bboxes = np.full((self.n_edges, 4), np.nan, dtype=np.float64)
        self.valid_face_ids: list[int] = []

        inc_faces: list[list[int]] = [[] for _ in range(self.n_nodes)]
        for e_idx, edge in enumerate(edges):
            raw_ids = [self.node_idx[nid] for nid in edge.get("nodes", ()) if nid in self.node_idx]
            if len(set(raw_ids)) < 3:
                continue
            ring_list = [nid for nid, _ in groupby(raw_ids)]
            if ring_list and ring_list[-1] == ring_list[0]:
                ring_list.pop()
            if len(ring_list) < 3 or len(set(ring_list)) < 3:
                continue
            ring_arr = np.asarray(ring_list, dtype=np.int64)
            self.face_rings[e_idx] = ring_arr
            ok, poly, s_area, area, reg_r, hull_d = _poly_descriptors(self.ref_xy[ring_arr])
            if ok and poly is not None and area > self.min_valid_area:
                self.face_valid_init[e_idx] = True
                self.valid_face_ids.append(e_idx)
                self.ref_signed_area[e_idx] = s_area
                self.ref_area[e_idx] = area
                self.ref_reg[e_idx] = reg_r
                self.ref_hull[e_idx] = hull_d
                self.cur_polys[e_idx] = poly
                self.cur_area[e_idx] = area
                self.cur_reg[e_idx] = reg_r
                self.cur_hull[e_idx] = hull_d
                self.cur_bboxes[e_idx] = poly.bounds
                for v in set(ring_list):
                    inc_faces[v].append(e_idx)
            else:
                # Freeze vertices of initially non-simple/degenerate faces (§2.1-2).
                for v in set(ring_list):
                    self.frozen_nodes.add(int(v))

        self.node_incident_faces: tuple[tuple[int, ...], ...] = tuple(tuple(sorted(lst)) for lst in inc_faces)
        self.valid_face_arr = np.asarray(self.valid_face_ids, dtype=np.int64)
        self.n_valid_faces = len(self.valid_face_ids)
        self.sum_ref_reg = float(self.ref_reg[self.valid_face_arr].sum()) if self.n_valid_faces else 0.0
        self.sum_cur_reg = self.sum_ref_reg

        # Initial overlap set C(P^(0)) for identifying newly introduced overlaps N_new(P).
        self.initial_overlaps: frozenset[tuple[int, int]] = frozenset(
            (min(a, b), max(a, b)) for a, b in extract_overlaps_strtree(data)
        )

    def set_tau(self, stage_tau: float) -> None:
        """Update active displacement radius while strictly keeping P^(0) reference guards unchanged."""
        tau_f = float(stage_tau)
        if not math.isfinite(tau_f) or tau_f < 0.0:
            raise ValueError(f"stage_tau must be finite and nonnegative, got {stage_tau!r}")
        self.tau_abs = tau_f * self.s_ref * (1.0 - 1e-11)

    def copy_state(self) -> np.ndarray:
        return self.cur_xy.copy()

    def restore_state(self, saved_xy: np.ndarray) -> None:
        self.cur_xy = saved_xy.copy()
        if self.n_nodes:
            disp_norm = np.linalg.norm(self.cur_xy - self.ref_xy, axis=1) / self.s_ref
            self.moved_ever = disp_norm > 1e-9
        else:
            self.moved_ever = np.zeros(0, dtype=bool)
        self._ov_cache.clear()
        self._ov_cache_by_face.clear()
        self.sum_cur_reg = 0.0
        for e_idx in self.valid_face_ids:
            ring = self.face_rings[e_idx]
            assert ring is not None
            ok, poly, _, area, reg_r, hull_d = _poly_descriptors(self.cur_xy[ring])
            if not ok or poly is None:
                raise RuntimeError(f"Failed restoring valid polygon for face {e_idx}.")
            self.cur_polys[e_idx] = poly
            self.cur_area[e_idx] = area
            self.cur_reg[e_idx] = reg_r
            self.cur_hull[e_idx] = hull_d
            self.cur_bboxes[e_idx] = poly.bounds
            self.sum_cur_reg += reg_r

    def export_data(self, layers: Sequence[int] | np.ndarray | None = None) -> dict[str, Any]:
        """Build a new layout JSON dict preserving all IDs, incidence, and boundary order."""
        out = copy.deepcopy(self.base_data)
        for i, node in enumerate(out["nodes"]):
            node["x"] = float(self.cur_xy[i, 0])
            node["y"] = float(self.cur_xy[i, 1])
        if layers is not None:
            for e_idx, edge in enumerate(out["hyperedges"]):
                edge["layer"] = int(layers[e_idx])
        return out

    def project_point(self, v: int, pt: np.ndarray) -> np.ndarray:
        if v in self.frozen_nodes or self.tau_abs <= 0.0:
            return self.ref_xy[v].copy()
        delta = pt - self.ref_xy[v]
        dist = float(np.hypot(delta[0], delta[1]))
        if dist > self.tau_abs and dist > 0.0:
            return self.ref_xy[v] + delta * (self.tau_abs / dist)
        return pt.copy()

    def _shape_residual(self, area: float, ref_area: float, reg: float, ref_reg: float) -> float:
        r_inc = max(0.0, (reg / max(ref_reg, 1e-12)) - 1.0)
        a_log = math.log(max(area, 1e-18) / max(ref_area, 1e-18))
        return r_inc * r_inc + 0.5 * a_log * a_log

    def _aabb_neighbors(self, bbox: tuple[float, float, float, float], exclude: set[int]) -> list[int]:
        if self.n_valid_faces == 0:
            return []
        bx = self.cur_bboxes[self.valid_face_arr]
        mask = (
            (bx[:, 0] <= bbox[2])
            & (bx[:, 2] >= bbox[0])
            & (bx[:, 1] <= bbox[3])
            & (bx[:, 3] >= bbox[1])
        )
        hits = self.valid_face_arr[mask]
        return [int(e) for e in hits.tolist() if int(e) not in exclude]

    def _pairwise_canopy_cost(
        self,
        u: int,
        v: int,
        poly_u: Polygon,
        poly_v: Polygon,
        zu: int,
        zv: int,
        delta_vis: float,
    ) -> float:
        """Exact 4-azimuth asymmetric canopy cost c(u->v) * bar_rho(u->v) for z_u > z_v."""
        if zu <= zv:
            return 0.0
        a_u = float(poly_u.area)
        a_v = float(poly_v.area)
        if a_u <= 0.0 or a_v <= 0.0:
            return 0.0
        shared = len(self.edge_node_sets[u] & self.edge_node_sets[v])
        if shared == 0:
            coeff = 1.0
        else:
            kappa = max(0.0, 1.0 - a_v / a_u)
            coeff = float(self.cfg.canopy_mu) * kappa
        if coeff <= 0.0:
            return 0.0
        # Normalize both polygons using current span/center consistent with projection.
        span = self.s_ref
        cx, cy = float(self.norm_center[0]), float(self.norm_center[1])
        inv_s = 1.0 / span
        pu_n = affine_transform(poly_u, [inv_s, 0.0, 0.0, inv_s, -cx * inv_s, -cy * inv_s])
        pv_n = affine_transform(poly_v, [inv_s, 0.0, 0.0, inv_s, -cx * inv_s, -cy * inv_s])
        denom = float(pv_n.area) * math.sin(math.radians(PROJ_ELEVATION))
        if denom <= 0.0:
            return 0.0
        inter_sum = 0.0
        for az in PROJ_AZIMUTHS:
            a, b, d, e, z_step = projection_matrix(az, PROJ_ELEVATION, delta_vis)
            pu_p = affine_transform(pu_n, [a, b, d, e, 0.0, float(zu) * z_step])
            pv_p = affine_transform(pv_n, [a, b, d, e, 0.0, float(zv) * z_step])
            if pu_p.intersects(pv_p):
                inter_sum += float(pu_p.intersection(pv_p).area)
        rho = min(1.0, max(0.0, (inter_sum / float(len(PROJ_AZIMUTHS))) / denom))
        return coeff * rho

    def _validate_and_score_move(
        self,
        proposed: dict[int, np.ndarray],
        *,
        target_clq_pairs: Sequence[tuple[int, int]] = (),
        target_clq_by_face: dict[int, list[tuple[int, int]]] | None = None,
        target_canopy_pairs: Sequence[tuple[int, int]] = (),
        target_piercings: Sequence[tuple[int, int]] = (),
        layers: np.ndarray | None = None,
        delta_vis: float = 0.03,
        forbid_same_layer_overlap: bool = False,
    ) -> tuple[bool, str, float, dict[int, np.ndarray], dict[int, tuple[Polygon, float, float, float, tuple[float, float, float, float]]], list[int]]:
        """Validate hard constraints and compute exact local delta E_XY (§2.3(2)).

        Uses vectorized Shapely 2.x operations for fast local overlap evaluation.
        Returns (accepted, reason, delta_e, clipped_pts, new_face_info, violated_faces).
        """
        if not proposed:
            return False, "empty", 0.0, {}, {}, []

        clipped: dict[int, np.ndarray] = {}
        moved_ids: list[int] = []
        for v, raw_pt in proposed.items():
            pt = self.project_point(v, np.asarray(raw_pt, dtype=np.float64))
            if not np.all(np.isfinite(pt)):
                return False, "nonfinite", 0.0, {}, {}, []
            if float(np.hypot(pt[0] - self.cur_xy[v, 0], pt[1] - self.cur_xy[v, 1])) > 1e-12 * self.s_ref:
                clipped[v] = pt
                moved_ids.append(v)

        if not moved_ids:
            return False, "zero_move", 0.0, {}, {}, []

        cand_xy = self.cur_xy.copy()
        for v, pt in clipped.items():
            cand_xy[v] = pt

        # Bidirectional minimum node distance check (moved vertices AND previously moved vertices).
        if self.n_nodes >= 2:
            mv_arr = np.asarray(moved_ids, dtype=np.int64)
            mv_pts = cand_xy[mv_arr]  # (M, 2)
            diff_mat = mv_pts[:, None, :] - cand_xy[None, :, :]  # (M, N, 2)
            d2_mat = diff_mat[:, :, 0] ** 2 + diff_mat[:, :, 1] ** 2
            d2_mat[np.arange(len(mv_arr)), mv_arr] = np.inf
            # 1) Moved vertices must respect their own distance floor against all nodes.
            cur_d2_min = d2_mat.min(axis=1)
            if np.any(cur_d2_min < self.all_min_dist_floors_sq[mv_arr] - 1e-18):
                return False, "min_distance", 0.0, clipped, {}, []
            # 2) Previously moved vertices must not have their distance floor violated by moved_ids.
            if np.any(self.moved_ever):
                prev_idx = np.flatnonzero(self.moved_ever)
                prev_d2_min = d2_mat[:, prev_idx].min(axis=0)
                if np.any(prev_d2_min < self.all_min_dist_floors_sq[prev_idx] - 1e-18):
                    return False, "min_distance", 0.0, clipped, {}, []

        # Affected valid faces I(S).
        affected_set: set[int] = set()
        for v in moved_ids:
            affected_set.update(self.node_incident_faces[v])
        affected = sorted(affected_set)

        new_face_info: dict[int, tuple[Polygon, float, float, float, tuple[float, float, float, float]]] = {}
        violated_faces: list[int] = []
        delta_reg_sum = 0.0
        for e_idx in affected:
            ring = self.face_rings[e_idx]
            assert ring is not None
            ok, poly, s_area, area, reg_r, hull_d = _poly_descriptors(cand_xy[ring])
            if not ok or poly is None or area <= self.min_valid_area:
                violated_faces.append(e_idx)
                continue
            r_sa = self.ref_signed_area[e_idx]
            if (r_sa > 0.0 and s_area <= 0.0) or (r_sa < 0.0 and s_area >= 0.0):
                violated_faces.append(e_idx)
                continue
            a_ratio = area / self.ref_area[e_idx]
            if a_ratio < self.cfg.area_ratio_min or a_ratio > self.cfg.area_ratio_max:
                violated_faces.append(e_idx)
                continue
            if reg_r > self.ref_reg[e_idx] * (1.0 + self.cfg.max_ind_reg_increase):
                violated_faces.append(e_idx)
                continue
            if hull_d > self.ref_hull[e_idx] + self.cfg.max_hull_deficit_increase:
                violated_faces.append(e_idx)
                continue
            new_face_info[e_idx] = (poly, area, reg_r, hull_d, poly.bounds)
            delta_reg_sum += reg_r - self.cur_reg[e_idx]

        if violated_faces:
            return False, "shape_guard", 0.0, clipped, new_face_info, violated_faces

        if self.n_valid_faces > 0:
            if (self.sum_cur_reg + delta_reg_sum) > self.sum_ref_reg * (1.0 + self.cfg.max_mean_reg_increase) + 1e-12:
                return False, "mean_reg_guard", 0.0, clipped, new_face_info, affected

        def get_new_poly(e_idx: int) -> Polygon:
            if e_idx in new_face_info:
                return new_face_info[e_idx][0]
            p = self.cur_polys[e_idx]
            assert p is not None
            return p

        # Optional strict same-layer zero-overlap guard (used by post-Z piercing suppression).
        if forbid_same_layer_overlap and layers is not None and affected:
            valid_arr = self.valid_face_arr
            bx = self.cur_bboxes[valid_arr]
            for e_idx in affected:
                e_layer = int(layers[e_idx])
                poly_e = new_face_info[e_idx][0]
                nb_box = new_face_info[e_idx][4]
                mask_new = (
                    (bx[:, 0] <= nb_box[2])
                    & (bx[:, 2] >= nb_box[0])
                    & (bx[:, 1] <= nb_box[3])
                    & (bx[:, 3] >= nb_box[1])
                )
                for nb in valid_arr[mask_new].tolist():
                    if nb == e_idx or int(layers[nb]) != e_layer:
                        continue
                    poly_nb = get_new_poly(nb)
                    if poly_e.intersects(poly_nb) and float(poly_e.intersection(poly_nb).area) > AREA_TOLERANCE:
                        return False, "same_layer_overlap", 0.0, clipped, new_face_info, [e_idx, nb]
            # Also check affected-affected pairs on the same layer whose new boxes overlap.
            if len(affected) >= 2:
                for i_pos in range(len(affected)):
                    ea = affected[i_pos]
                    la = int(layers[ea])
                    ba = new_face_info[ea][4]
                    pa = new_face_info[ea][0]
                    for j_pos in range(i_pos + 1, len(affected)):
                        eb = affected[j_pos]
                        if int(layers[eb]) != la:
                            continue
                        bb = new_face_info[eb][4]
                        if ba[0] <= bb[2] and ba[2] >= bb[0] and ba[1] <= bb[3] and ba[3] >= bb[1]:
                            pb = new_face_info[eb][0]
                            if pa.intersects(pb) and float(pa.intersection(pb).area) > AREA_TOLERANCE:
                                return False, "same_layer_overlap", 0.0, clipped, new_face_info, [ea, eb]

        # --- Local exact delta E_XY computation (§2.3(2), vectorized) ---
        delta_e = 0.0
        inv_s2 = 1.0 / (self.s_ref * self.s_ref)

        # Collect all relevant target clique pairs touching any affected face.
        target_clq_set: set[tuple[int, int]] = set()
        if target_clq_by_face is not None:
            for e_idx in affected:
                for pair in target_clq_by_face.get(e_idx, ()):
                    target_clq_set.add(pair)
        for a, b in target_clq_pairs:
            if a in affected_set or b in affected_set:
                target_clq_set.add((min(a, b), max(a, b)))

        # Collect candidate pairs for Term 4: strictly N_new(P) = C(P) \ C(P^(0)) per §2.3(2).
        # Skipping already-overlapping pairs in initial_overlaps matches the exact formula and avoids
        # redundant Shapely intersections on thousands of pre-existing dense overlaps.
        bar_pairs: list[tuple[int, int]] = []
        if self.cfg.w_bar > 0.0 and affected:
            checked_bar: set[tuple[int, int]] = set()
            init_ov = self.initial_overlaps
            valid_arr = self.valid_face_arr
            bx = self.cur_bboxes[valid_arr]
            for e_idx in affected:
                ob = self.cur_bboxes[e_idx]
                nb_box = new_face_info[e_idx][4]
                mask_old = (bx[:, 0] <= ob[2]) & (bx[:, 2] >= ob[0]) & (bx[:, 1] <= ob[3]) & (bx[:, 3] >= ob[1])
                mask_new = (bx[:, 0] <= nb_box[2]) & (bx[:, 2] >= nb_box[0]) & (bx[:, 1] <= nb_box[3]) & (bx[:, 3] >= nb_box[1])
                nbrs = valid_arr[mask_old | mask_new].tolist()
                for nb in nbrs:
                    if nb == e_idx or nb in affected_set:
                        continue
                    key = (e_idx, nb) if e_idx < nb else (nb, e_idx)
                    if key not in init_ov and key not in target_clq_set and key not in checked_bar:
                        checked_bar.add(key)
                        bar_pairs.append(key)
            # Affected-affected pairs: include ONLY non-initial pairs whose old OR new AABBs intersect.
            if len(affected) >= 2:
                aff_arr = np.asarray(affected, dtype=np.int64)
                aff_old = self.cur_bboxes[aff_arr]
                aff_new = np.asarray([new_face_info[e][4] for e in affected], dtype=np.float64)
                old_ov_box = (
                    (aff_old[:, None, 0] <= aff_old[None, :, 2])
                    & (aff_old[:, None, 2] >= aff_old[None, :, 0])
                    & (aff_old[:, None, 1] <= aff_old[None, :, 3])
                    & (aff_old[:, None, 3] >= aff_old[None, :, 1])
                )
                new_ov_box = (
                    (aff_new[:, None, 0] <= aff_new[None, :, 2])
                    & (aff_new[:, None, 2] >= aff_new[None, :, 0])
                    & (aff_new[:, None, 1] <= aff_new[None, :, 3])
                    & (aff_new[:, None, 3] >= aff_new[None, :, 1])
                )
                hit_i, hit_j = np.nonzero(np.triu(old_ov_box | new_ov_box, k=1))
                for i_pos, j_pos in zip(hit_i.tolist(), hit_j.tolist(), strict=True):
                    key = (affected[i_pos], affected[j_pos])
                    if key not in init_ov and key not in target_clq_set and key not in checked_bar:
                        checked_bar.add(key)
                        bar_pairs.append(key)

        clq_list = list(target_clq_set)
        all_pairs = clq_list + bar_pairs
        if all_pairs:
            n_clq = len(clq_list)
            n_all = len(all_pairs)
            a_idx = np.fromiter((a for a, _ in all_pairs), dtype=np.int64, count=n_all)
            b_idx = np.fromiter((b for _, b in all_pairs), dtype=np.int64, count=n_all)
            denoms = np.maximum(np.minimum(self.ref_area[a_idx], self.ref_area[b_idx]), self.min_valid_area)

            # Old overlap areas via incremental cache (avoids recomputing across line-search trials & proposals).
            old_ov = np.zeros(n_all, dtype=np.float64)
            miss_positions: list[int] = []
            ov_cache = self._ov_cache
            for pos, key in enumerate(all_pairs):
                cached = ov_cache.get(key)
                if cached is not None:
                    old_ov[pos] = cached
                else:
                    miss_positions.append(pos)
            if miss_positions:
                mp = np.asarray(miss_positions, dtype=np.int64)
                ma = a_idx[mp]
                mb = b_idx[mp]
                ba_old = self.cur_bboxes[ma]
                bb_old = self.cur_bboxes[mb]
                box_hit = (
                    (ba_old[:, 0] <= bb_old[:, 2])
                    & (ba_old[:, 2] >= bb_old[:, 0])
                    & (ba_old[:, 1] <= bb_old[:, 3])
                    & (ba_old[:, 3] >= bb_old[:, 1])
                )
                miss_vals = np.zeros(len(miss_positions), dtype=np.float64)
                if np.any(box_hit):
                    sub_pos = np.flatnonzero(box_hit)
                    oa = np.asarray([self.cur_polys[int(ma[k])] for k in sub_pos], dtype=object)
                    ob = np.asarray([self.cur_polys[int(mb[k])] for k in sub_pos], dtype=object)
                    ihit = shapely.intersects(oa, ob)
                    if np.any(ihit):
                        miss_vals[sub_pos[ihit]] = shapely.area(shapely.intersection(oa[ihit], ob[ihit]))
                by_face = self._ov_cache_by_face
                for idx_k, pos in enumerate(miss_positions):
                    val = float(miss_vals[idx_k])
                    old_ov[pos] = val
                    key = all_pairs[pos]
                    ov_cache[key] = val
                    by_face.setdefault(key[0], set()).add(key)
                    by_face.setdefault(key[1], set()).add(key)

            # New overlap areas with strict post-move AABB pre-filtering.
            new_ov = np.zeros(n_all, dtype=np.float64)
            ba_new = np.asarray(
                [new_face_info[a][4] if a in new_face_info else self.cur_bboxes[a] for a in a_idx.tolist()],
                dtype=np.float64,
            )
            bb_new = np.asarray(
                [new_face_info[b][4] if b in new_face_info else self.cur_bboxes[b] for b in b_idx.tolist()],
                dtype=np.float64,
            )
            new_box_hit = (
                (ba_new[:, 0] <= bb_new[:, 2])
                & (ba_new[:, 2] >= bb_new[:, 0])
                & (ba_new[:, 1] <= bb_new[:, 3])
                & (ba_new[:, 3] >= bb_new[:, 1])
            )
            if np.any(new_box_hit):
                sub_pos = np.flatnonzero(new_box_hit)
                na = np.asarray([get_new_poly(int(a_idx[k])) for k in sub_pos], dtype=object)
                nb = np.asarray([get_new_poly(int(b_idx[k])) for k in sub_pos], dtype=object)
                nhit = shapely.intersects(na, nb)
                if np.any(nhit):
                    new_ov[sub_pos[nhit]] = shapely.area(shapely.intersection(na[nhit], nb[nhit]))

            norm_delta = (new_ov - old_ov) / denoms

            # Term 1: Target clique pairs E_clq (with extra bonus for complete cut of an overlap!).
            if n_clq > 0 and self.cfg.w_clq > 0.0:
                clq_delta = norm_delta[:n_clq]
                cut_bonus = np.where((old_ov[:n_clq] > AREA_TOLERANCE) & (new_ov[:n_clq] <= AREA_TOLERANCE), -0.15, 0.0)
                delta_e += self.cfg.w_clq * float(np.sum(clq_delta + cut_bonus))

            # Term 4: Continuous new-overlap barrier N_new(P) = C(P) \ C(P^(0)) per §2.3(2).
            if bar_pairs and self.cfg.w_bar > 0.0:
                bar_delta = norm_delta[n_clq:]
                bar_old = old_ov[n_clq:]
                bar_new = new_ov[n_clq:]
                d_bar_new = float(np.sum(bar_delta))
                newly_created = int(np.count_nonzero((bar_old <= AREA_TOLERANCE) & (bar_new > AREA_TOLERANCE)))
                delta_e += self.cfg.w_bar * (d_bar_new + 0.05 * newly_created)

        # Term 2: Target residual canopy pairs E_can.
        if target_canopy_pairs and layers is not None and self.cfg.w_can > 0.0:
            d_can = 0.0
            for u, v in target_canopy_pairs:
                if u not in affected_set and v not in affected_set:
                    continue
                old_pu, old_pv = self.cur_polys[u], self.cur_polys[v]
                if old_pu is None or old_pv is None:
                    continue
                old_c = self._pairwise_canopy_cost(u, v, old_pu, old_pv, int(layers[u]), int(layers[v]), delta_vis)
                new_c = self._pairwise_canopy_cost(
                    u, v, get_new_poly(u), get_new_poly(v), int(layers[u]), int(layers[v]), delta_vis,
                )
                d_can += new_c - old_c
            delta_e += self.cfg.w_can * d_can

        # Term 3: Active piercings P_active (with discrete elimination bonus mirroring Term 1 cut_bonus).
        if target_piercings and self.cfg.w_prc > 0.0:
            moved_set = set(moved_ids)
            d_prc = 0.0
            for v, f in target_piercings:
                if v not in moved_set and f not in affected_set:
                    continue
                old_pf = self.cur_polys[f]
                if old_pf is None:
                    continue
                old_pt = Point(float(self.cur_xy[v, 0]), float(self.cur_xy[v, 1]))
                old_in = bool(old_pt.within(old_pf))
                old_d = float(old_pt.distance(old_pf.exterior)) if old_in else 0.0
                new_pf = get_new_poly(f)
                new_pt = Point(float(cand_xy[v, 0]), float(cand_xy[v, 1]))
                new_in = bool(new_pt.within(new_pf))
                new_d = float(new_pt.distance(new_pf.exterior)) if new_in else 0.0
                d_prc += (new_d * new_d - old_d * old_d) * inv_s2
                if old_in and not new_in:
                    d_prc -= 0.02
                elif (not old_in) and new_in:
                    d_prc += 0.02
            delta_e += self.cfg.w_prc * d_prc

        # Term 5: Anchor displacement energy.
        if self.cfg.w_anc > 0.0:
            d_anc = 0.0
            for v, new_pt in clipped.items():
                old_d = self.cur_xy[v] - self.ref_xy[v]
                new_d = new_pt - self.ref_xy[v]
                d_anc += (float(np.dot(new_d, new_d)) - float(np.dot(old_d, old_d))) * inv_s2
            delta_e += self.cfg.w_anc * d_anc

        # Term 6: Shape regularization residual.
        if self.cfg.w_shp > 0.0:
            d_shp = 0.0
            for e_idx in affected:
                _, new_area, new_reg, _, _ = new_face_info[e_idx]
                old_s = self._shape_residual(self.cur_area[e_idx], self.ref_area[e_idx], self.cur_reg[e_idx], self.ref_reg[e_idx])
                new_s = self._shape_residual(new_area, self.ref_area[e_idx], new_reg, self.ref_reg[e_idx])
                d_shp += new_s - old_s
            delta_e += self.cfg.w_shp * d_shp

        if delta_e < -1e-9:
            return True, "accepted", float(delta_e), clipped, new_face_info, []
        return False, "energy_not_decreased", float(delta_e), clipped, new_face_info, []

    def commit_move(
        self,
        clipped: dict[int, np.ndarray],
        new_face_info: dict[int, tuple[Polygon, float, float, float, tuple[float, float, float, float]]],
    ) -> None:
        inv_s = 1.0 / self.s_ref
        for v, pt in clipped.items():
            self.cur_xy[v] = pt
            self.moved_ever[v] = bool(
                math.hypot(float(pt[0] - self.ref_xy[v, 0]), float(pt[1] - self.ref_xy[v, 1])) * inv_s > 1e-9
            )
        ov_cache = self._ov_cache
        by_face = self._ov_cache_by_face
        for e_idx, (poly, area, reg_r, hull_d, bbox) in new_face_info.items():
            self.sum_cur_reg += reg_r - self.cur_reg[e_idx]
            self.cur_polys[e_idx] = poly
            self.cur_area[e_idx] = area
            self.cur_reg[e_idx] = reg_r
            self.cur_hull[e_idx] = hull_d
            self.cur_bboxes[e_idx] = bbox
            stale = by_face.pop(e_idx, None)
            if stale:
                for key in stale:
                    ov_cache.pop(key, None)
                    other = key[1] if key[0] == e_idx else key[0]
                    other_set = by_face.get(other)
                    if other_set is not None:
                        other_set.discard(key)

    def try_line_search_move(
        self,
        displacements: dict[int, np.ndarray],
        *,
        step_fractions: Sequence[float] = (1.0, 0.5, 0.25),
        target_clq_pairs: Sequence[tuple[int, int]] = (),
        target_clq_by_face: dict[int, list[tuple[int, int]]] | None = None,
        target_canopy_pairs: Sequence[tuple[int, int]] = (),
        target_piercings: Sequence[tuple[int, int]] = (),
        layers: np.ndarray | None = None,
        delta_vis: float = 0.03,
        enable_one_ring_absorption: bool = True,
        forbid_same_layer_overlap: bool = False,
    ) -> tuple[bool, float, str]:
        """Try line-search steps; if blocked by shape guards, attempt 1-ring shape absorption."""
        last_violated: list[int] = []
        last_frac = 1.0
        for frac in step_fractions:
            proposed = {
                v: self.cur_xy[v] + float(frac) * vec
                for v, vec in displacements.items()
                if v not in self.frozen_nodes
            }
            ok, reason, d_e, clipped, info, viol = self._validate_and_score_move(
                proposed,
                target_clq_pairs=target_clq_pairs,
                target_clq_by_face=target_clq_by_face,
                target_canopy_pairs=target_canopy_pairs,
                target_piercings=target_piercings,
                layers=layers,
                delta_vis=delta_vis,
                forbid_same_layer_overlap=forbid_same_layer_overlap,
            )
            if ok:
                self.commit_move(clipped, info)
                return True, d_e, f"direct_{frac:g}"
            if reason == "shape_guard" and viol:
                last_violated = viol
                last_frac = float(frac)

        # Tier 3: 1-ring shape absorption micro-relaxation for shape-guard-blocked faces (capped for speed).
        if enable_one_ring_absorption and last_violated and len(last_violated) <= 12:
            base_moved = {v for v in displacements if v not in self.frozen_nodes}
            relax_scale = 0.60
            absorbed: dict[int, np.ndarray] = {
                v: self.cur_xy[v] + last_frac * vec
                for v, vec in displacements.items()
                if v not in self.frozen_nodes
            }
            ring_accum: dict[int, list[np.ndarray]] = {}
            for f_idx in last_violated:
                ring = self.face_rings[f_idx]
                if ring is None:
                    continue
                ring_nodes = [int(u) for u in set(ring.tolist())]
                moved_in_face = [u for u in ring_nodes if u in base_moved]
                if not moved_in_face:
                    continue
                mean_shift = np.mean([last_frac * displacements[u] for u in moved_in_face], axis=0)
                for w in ring_nodes:
                    if w not in base_moved and w not in self.frozen_nodes:
                        ring_accum.setdefault(w, []).append(mean_shift * relax_scale)
            if ring_accum:
                for w, vecs in ring_accum.items():
                    absorbed[w] = self.cur_xy[w] + np.mean(vecs, axis=0)
                ok, _, d_e, clipped, info, _ = self._validate_and_score_move(
                    absorbed,
                    target_clq_pairs=target_clq_pairs,
                    target_clq_by_face=target_clq_by_face,
                    target_canopy_pairs=target_canopy_pairs,
                    target_piercings=target_piercings,
                    layers=layers,
                    delta_vis=delta_vis,
                    forbid_same_layer_overlap=forbid_same_layer_overlap,
                )
                if ok:
                    self.commit_move(clipped, info)
                    return True, d_e, f"one_ring_{relax_scale:g}"
        return False, 0.0, "rejected"


def extract_bounded_near_max_cliques(
    problem: Any,
    *,
    layers: np.ndarray | None = None,
    max_cliques: int = 128,
    slack: int = 2,
    seed: int = 0,
) -> tuple[int, list[tuple[int, ...]]]:
    """Extract up to max_cliques maximal near-maximum cliques in polynomial time.

    Avoids exponential Bron-Kerbosch blowup on dense graphs (|C| > 20k) while
    covering overlapping maximum cliques for Hitting-Set prioritization.
    """
    n = int(problem.n)
    if n == 0 or not problem.overlaps:
        return (1 if n > 0 else 0), []

    adj_sets = [set(nbrs) for nbrs in problem.adjacency]
    degrees = [len(s) for s in adj_sets]

    base_q = tuple(sorted(clique_witness(problem.adjacency, max(1, n))))
    omega = max(1, len(base_q))
    min_size = max(2, omega - int(slack))

    seen: set[tuple[int, ...]] = set()
    cliques: list[tuple[int, ...]] = []
    if len(base_q) >= min_size:
        seen.add(base_q)
        cliques.append(base_q)

    # Order seed vertices by overlap degree (and prioritize crowded layers if given).
    layer_counts: dict[int, int] = {}
    if layers is not None and len(layers) == n:
        for lv in layers.tolist():
            layer_counts[int(lv)] = layer_counts.get(int(lv), 0) + 1
    seed_nodes = [v for v in range(n) if degrees[v] >= max(1, min_size - 1)]
    seed_nodes.sort(
        key=lambda v: (
            degrees[v],
            layer_counts.get(int(layers[v]), 0) if layers is not None else 0,
            -v,
        ),
        reverse=True,
    )

    rng = random.Random(int(seed) + 1337)
    max_attempts = max(max_cliques * 3, 64)

    def grow_maximal_clique(start_v: int, randomized: bool) -> tuple[int, ...]:
        q = [start_v]
        cand = set(adj_sets[start_v])
        while cand:
            if not randomized:
                best_u = max(cand, key=lambda u: (len(adj_sets[u] & cand), degrees[u], -u))
            else:
                scored = [(len(adj_sets[u] & cand), degrees[u], u) for u in cand]
                scored.sort(reverse=True)
                top_k = min(3, len(scored))
                best_u = scored[rng.randrange(top_k)][2]
            q.append(best_u)
            cand &= adj_sets[best_u]
        return tuple(sorted(q))

    attempts = 0
    # Deterministic pass from highest-degree seeds.
    for v in seed_nodes:
        if len(cliques) >= max_cliques or attempts >= max_attempts:
            break
        attempts += 1
        q = grow_maximal_clique(v, randomized=False)
        if len(q) > omega:
            omega = len(q)
            min_size = max(2, omega - int(slack))
        if len(q) >= min_size and q not in seen:
            seen.add(q)
            cliques.append(q)

    # Randomized top-k tie-break pass to expose alternative overlapping cliques.
    if seed_nodes and len(cliques) < max_cliques:
        top_pool = seed_nodes[: min(len(seed_nodes), max(32, max_cliques))]
        while len(cliques) < max_cliques and attempts < max_attempts:
            attempts += 1
            v = top_pool[rng.randrange(len(top_pool))]
            q = grow_maximal_clique(v, randomized=True)
            if len(q) > omega:
                omega = len(q)
                min_size = max(2, omega - int(slack))
            if len(q) >= min_size and q not in seen:
                seen.add(q)
                cliques.append(q)

    cliques = [q for q in cliques if len(q) >= min_size]
    cliques.sort(key=lambda q: (-len(q), q))
    return omega, cliques[:max_cliques]


def _estimate_separation_vector(poly_i: Polygon, poly_j: Polygon, s_ref: float) -> tuple[np.ndarray, float, Polygon]:
    """Return unit separation vector u_ij (pushing i away from j), min separation distance, and intersection geom."""
    inter = poly_i.intersection(poly_j)
    if inter is None or inter.is_empty:
        return np.array([1.0, 0.0], dtype=np.float64), 0.0, inter
    ix0, iy0, ix1, iy1 = inter.bounds
    dx = max(0.0, float(ix1 - ix0))
    dy = max(0.0, float(iy1 - iy0))
    ci = np.array([float(poly_i.centroid.x), float(poly_i.centroid.y)], dtype=np.float64)
    cj = np.array([float(poly_j.centroid.x), float(poly_j.centroid.y)], dtype=np.float64)
    c_diff = ci - cj
    c_norm = float(np.hypot(c_diff[0], c_diff[1]))
    c_dir = (c_diff / c_norm) if c_norm > 1e-12 * s_ref else np.array([1.0, 0.0], dtype=np.float64)

    ov_area = max(0.0, float(inter.area))
    d_area = math.sqrt(ov_area)
    if dx > 1e-12 * s_ref and dy > 1e-12 * s_ref:
        if dx <= dy:
            sign = 1.0 if c_dir[0] >= 0.0 else -1.0
            axis_dir = np.array([sign, 0.0], dtype=np.float64)
            d_sep = min(dx, d_area * 1.25)
        else:
            sign = 1.0 if c_dir[1] >= 0.0 else -1.0
            axis_dir = np.array([0.0, sign], dtype=np.float64)
            d_sep = min(dy, d_area * 1.25)
        # Blend axis minimal-penetration vector with centroid separation for stability.
        u = 0.65 * axis_dir + 0.35 * c_dir
        un = float(np.hypot(u[0], u[1]))
        u = (u / un) if un > 1e-12 else axis_dir
        return u, max(d_sep, 1e-6 * s_ref), inter
    return c_dir, max(d_area, 1e-6 * s_ref), inter


def _build_shared_cluster_shift(
    ws: BoundedXYWorkspace,
    face_id: int,
    opponent_nodes: frozenset[int],
    shift_vec: np.ndarray,
    *,
    max_cluster_nodes: int = 80,
) -> dict[int, np.ndarray]:
    """Build a smooth 2-hop shared-vertex cluster co-shift to avoid tearing incident faces.

    Vertices of face_id receive weight 1.0; 1-hop shared-face neighbors (excluding
    opponent_nodes) receive weight 0.72; 2-hop neighbors receive weight 0.36.
    """
    ring = ws.face_rings[face_id]
    if ring is None:
        return {}
    core = {int(v) for v in ring.tolist() if int(v) not in ws.frozen_nodes}
    if not core:
        return {}

    disp: dict[int, np.ndarray] = {v: shift_vec.copy() for v in core}
    hop1: set[int] = set()
    for v in core:
        for f in ws.node_incident_faces[v]:
            for w in ws.edge_node_idx[f]:
                if w not in core and w not in opponent_nodes and w not in ws.frozen_nodes:
                    hop1.add(w)
    if len(core) + len(hop1) <= max_cluster_nodes:
        for w in hop1:
            disp[w] = shift_vec * 0.72
        hop2: set[int] = set()
        for w in hop1:
            for f in ws.node_incident_faces[w]:
                for u in ws.edge_node_idx[f]:
                    if u not in core and u not in hop1 and u not in opponent_nodes and u not in ws.frozen_nodes:
                        hop2.add(u)
        if len(disp) + len(hop2) <= max_cluster_nodes * 2:
            for u in hop2:
                disp[u] = shift_vec * 0.36
    else:
        # Large hub: keep nearest spatial 1-hop neighbors so cluster remains local and fast.
        center = ws.cur_xy[list(core)].mean(axis=0)
        hop1_sorted = sorted(hop1, key=lambda w: float(np.linalg.norm(ws.cur_xy[w] - center)))
        for w in hop1_sorted[: max(0, max_cluster_nodes - len(core))]:
            disp[w] = shift_vec * 0.72
    return disp


def run_clique_breaker(
    ws: BoundedXYWorkspace,
    cliques: Sequence[tuple[int, ...]],
    layers: np.ndarray,
    delta_vis: float,
) -> dict[str, Any]:
    """Hitting-Set prioritized W_ij=0 Clique-Breaker with shared-cluster co-shift & 3-tier fallback."""
    if not cliques or ws.tau_abs <= 0.0:
        return {"attempted": 0, "accepted_moves": 0, "broken_pairs": 0, "cliques_hit": 0}

    # Build pair -> clique indices mapping for non-sharing (W_ij == 0) valid face pairs.
    pair_to_cliques: dict[tuple[int, int], set[int]] = {}
    target_clq_by_face: dict[int, list[tuple[int, int]]] = {}
    for c_idx, q in enumerate(cliques):
        q_list = [e for e in q if ws.face_valid_init[e]]
        m = len(q_list)
        for a_pos in range(m):
            ea = q_list[a_pos]
            sa = ws.edge_node_sets[ea]
            for b_pos in range(a_pos + 1, m):
                eb = q_list[b_pos]
                if sa.isdisjoint(ws.edge_node_sets[eb]):
                    key = (min(ea, eb), max(ea, eb))
                    if key not in pair_to_cliques:
                        target_clq_by_face.setdefault(key[0], []).append(key)
                        target_clq_by_face.setdefault(key[1], []).append(key)
                    pair_to_cliques.setdefault(key, set()).add(c_idx)

    if not pair_to_cliques:
        return {"attempted": 0, "accepted_moves": 0, "broken_pairs": 0, "cliques_hit": 0}

    alive_cliques: set[int] = set(range(len(cliques)))
    max_q_len = max(len(q) for q in cliques)
    clique_weights = [3.0 if len(q) == max_q_len else 1.0 for q in cliques]
    tried_pairs: set[tuple[int, int]] = set()
    attempted = 0
    accepted_moves = 0
    broken_pairs = 0
    cliques_hit_set: set[int] = set()
    cluster_cap = 48 if ws.n_valid_faces >= 500 else 80

    # Precompute initial separation difficulty for candidate pairs.
    pair_sep_cache: dict[tuple[int, int], float] = {}
    for pair in pair_to_cliques:
        pa, pb = ws.cur_polys[pair[0]], ws.cur_polys[pair[1]]
        if pa is None or pb is None or not pa.intersects(pb):
            pair_sep_cache[pair] = float("inf")
            continue
        _, d_sep, _ = _estimate_separation_vector(pa, pb, ws.s_ref)
        pair_sep_cache[pair] = d_sep

    max_pairs = int(ws.cfg.max_clique_pairs_per_round)
    while alive_cliques and attempted < max_pairs:
        best_pair: tuple[int, int] | None = None
        best_score = -1.0
        for pair, c_set in pair_to_cliques.items():
            if pair in tried_pairs:
                continue
            hit_alive = c_set & alive_cliques
            if not hit_alive:
                continue
            hit_weight = sum(clique_weights[ci] for ci in hit_alive)
            d_sep = pair_sep_cache.get(pair, float("inf"))
            if not math.isfinite(d_sep):
                continue
            score = hit_weight / max(1e-4, d_sep / ws.s_ref)
            if score > best_score:
                best_score = score
                best_pair = pair
        if best_pair is None:
            break

        tried_pairs.add(best_pair)
        attempted += 1
        ea, eb = best_pair
        # Allow up to 3 incremental pushes per targeted pair when progress continues.
        for _sub in range(3):
            pa, pb = ws.cur_polys[ea], ws.cur_polys[eb]
            if pa is None or pb is None or not pa.intersects(pb):
                break
            ov_before = float(pa.intersection(pb).area)
            if ov_before <= AREA_TOLERANCE:
                break
            u_ab, d_sep, inter_geom = _estimate_separation_vector(pa, pb, ws.s_ref)
            min_step = min(0.30 * ws.tau_abs, 0.008 * ws.s_ref)
            step_mag = min(max(d_sep * 0.75, min_step), ws.tau_abs)
            ring_a = ws.face_rings[ea]
            ring_b = ws.face_rings[eb]
            if ring_a is None or ring_b is None:
                break
            nodes_a = [int(v) for v in set(ring_a.tolist()) if int(v) not in ws.frozen_nodes]
            nodes_b = [int(v) for v in set(ring_b.tolist()) if int(v) not in ws.frozen_nodes]
            if not nodes_a and not nodes_b:
                break

            proposals: list[dict[int, np.ndarray]] = []

            # Tier 1: Intruding-vertex retraction (lowest footprint; fast for corner overlaps).
            intr_disp: dict[int, np.ndarray] = {}
            ic = np.array([float(inter_geom.centroid.x), float(inter_geom.centroid.y)], dtype=np.float64)
            near_thresh = max(0.25 * d_sep, 0.01 * ws.s_ref)
            for v in nodes_a:
                pt = Point(float(ws.cur_xy[v, 0]), float(ws.cur_xy[v, 1]))
                if pb.contains(pt) or inter_geom.distance(pt) <= near_thresh:
                    intr_disp[v] = u_ab * (step_mag / math.sqrt(ws.node_degrees[v]))
            for v in nodes_b:
                pt = Point(float(ws.cur_xy[v, 0]), float(ws.cur_xy[v, 1]))
                if pa.contains(pt) or inter_geom.distance(pt) <= near_thresh:
                    intr_disp[v] = -u_ab * (step_mag / math.sqrt(ws.node_degrees[v]))
            if not intr_disp:
                if nodes_a:
                    for v in sorted(nodes_a, key=lambda v: float(np.linalg.norm(ws.cur_xy[v] - ic)))[:2]:
                        intr_disp[v] = u_ab * (step_mag / math.sqrt(ws.node_degrees[v]))
                if nodes_b:
                    for v in sorted(nodes_b, key=lambda v: float(np.linalg.norm(ws.cur_xy[v] - ic)))[:2]:
                        intr_disp[v] = -u_ab * (step_mag / math.sqrt(ws.node_degrees[v]))
            if intr_disp:
                proposals.append(intr_disp)

            # Tier 2: Shared-cluster smooth co-shift (preserves shared adjacent face shapes & min distances!).
            cl_a = _build_shared_cluster_shift(
                ws, ea, ws.edge_node_sets[eb], u_ab * step_mag, max_cluster_nodes=cluster_cap,
            )
            cl_b = _build_shared_cluster_shift(
                ws, eb, ws.edge_node_sets[ea], -u_ab * step_mag, max_cluster_nodes=cluster_cap,
            )
            if cl_a and cl_b:
                if len(cl_a) <= len(cl_b):
                    proposals.append(cl_a)
                    proposals.append(cl_b)
                else:
                    proposals.append(cl_b)
                    proposals.append(cl_a)
                # Combined opposite co-shift on disjoint vertices.
                merged = dict(cl_a)
                for v, vec in cl_b.items():
                    if v in merged:
                        merged[v] = 0.5 * (merged[v] + vec)
                    else:
                        merged[v] = vec
                proposals.append(merged)
            elif cl_a:
                proposals.append(cl_a)
            elif cl_b:
                proposals.append(cl_b)

            # Tier 3: Inverse-degree soft shift on direct face vertices.
            soft_both: dict[int, np.ndarray] = {}
            for v in nodes_a:
                soft_both[v] = u_ab * (step_mag / math.sqrt(ws.node_degrees[v]))
            for v in nodes_b:
                soft_both[v] = -u_ab * (step_mag / math.sqrt(ws.node_degrees[v]))
            if soft_both:
                proposals.append(soft_both)

            moved_this_sub = False
            for prop in proposals:
                ok, _, _ = ws.try_line_search_move(
                    prop,
                    step_fractions=(1.0, 0.5, 0.25),
                    target_clq_pairs=(best_pair,),
                    target_clq_by_face=target_clq_by_face,
                    layers=layers,
                    delta_vis=delta_vis,
                    enable_one_ring_absorption=True,
                )
                if ok:
                    accepted_moves += 1
                    moved_this_sub = True
                    break
            if not moved_this_sub:
                break

        # Check whether pair is completely separated.
        pa_after, pb_after = ws.cur_polys[ea], ws.cur_polys[eb]
        ov_after = (
            float(pa_after.intersection(pb_after).area)
            if (pa_after is not None and pb_after is not None and pa_after.intersects(pb_after))
            else 0.0
        )
        if ov_after <= AREA_TOLERANCE:
            broken_pairs += 1
            hit = pair_to_cliques[best_pair] & alive_cliques
            cliques_hit_set.update(hit)
            alive_cliques.difference_update(hit)

    return {
        "attempted": attempted,
        "accepted_moves": accepted_moves,
        "broken_pairs": broken_pairs,
        "cliques_hit": len(cliques_hit_set),
        "total_cliques": len(cliques),
    }


def extract_active_piercings(
    ws: BoundedXYWorkspace,
    layers: np.ndarray,
) -> list[tuple[int, int, float]]:
    """Extract active non-member piercing pairs (v, f, d_in) sorted by increasing d_in."""
    if ws.n_valid_faces == 0 or ws.n_nodes == 0:
        return []
    polys = [ws.cur_polys[e] for e in ws.valid_face_ids]
    tree = STRtree(polys)
    strict = ws.cfg.penetration_mode == "strict"
    budget_cutoff = 2.0 * ws.tau_abs + 1e-9

    found: list[tuple[int, int, float]] = []
    for v in range(ws.n_nodes):
        inc = ws.node_incident_edges[v]
        if len(inc) < 2:
            continue
        lv_vals = [int(layers[e]) for e in inc]
        low, high = min(lv_vals), max(lv_vals)
        if low >= high:
            continue
        inc_set = set(inc)
        pt = Point(float(ws.cur_xy[v, 0]), float(ws.cur_xy[v, 1]))
        hits = tree.query(pt, predicate="within")
        for pos in hits:
            f_idx = ws.valid_face_ids[int(pos)]
            if f_idx in inc_set:
                continue
            fz = int(layers[f_idx])
            active = (low < fz < high) if strict else (low <= fz <= high)
            if not active:
                continue
            poly_f = ws.cur_polys[f_idx]
            assert poly_f is not None
            d_in = float(pt.distance(poly_f.exterior))
            if d_in <= budget_cutoff:
                found.append((v, f_idx, d_in))

    found.sort(key=lambda item: (item[2], item[0], item[1]))
    return found


def run_piercing_pushout(
    ws: BoundedXYWorkspace,
    layers: np.ndarray,
    delta_vis: float,
    *,
    max_attempts: int | None = None,
    max_passes: int = 1,
    forbid_same_layer_overlap: bool = False,
) -> dict[str, Any]:
    """Push active pierced vertices outside non-member face boundaries (vertex / edge / dual push-retract)."""
    if ws.tau_abs <= 0.0:
        return {"attempted": 0, "accepted_moves": 0, "eliminated": 0, "passes_run": 0}
    eff_max_attempts = int(ws.cfg.max_piercing_per_round if max_attempts is None else max_attempts)
    eff_max_passes = max(1, int(max_passes))
    if eff_max_attempts <= 0:
        return {"attempted": 0, "accepted_moves": 0, "eliminated": 0, "passes_run": 0}

    attempted = 0
    accepted = 0
    eliminated = 0
    passes_run = 0
    margin = max(0.002 * ws.s_ref, 1e-5 * ws.s_ref)
    failed_pairs: set[tuple[int, int]] = set()

    for _pass_idx in range(eff_max_passes):
        candidates = extract_active_piercings(ws, layers)
        if not candidates:
            break
        passes_run += 1
        pass_attempted = 0
        pass_accepted = 0
        pass_eliminated = 0

        for v, f_idx, _ in candidates:
            if pass_attempted >= eff_max_attempts:
                break
            pair_key = (v, f_idx)
            if pair_key in failed_pairs:
                continue
            poly_f = ws.cur_polys[f_idx]
            if poly_f is None:
                continue
            pt = Point(float(ws.cur_xy[v, 0]), float(ws.cur_xy[v, 1]))
            if not pt.within(poly_f):
                continue
            pass_attempted += 1
            attempted += 1
            _, q_pt = nearest_points(pt, poly_f.exterior)
            vec = np.array(
                [float(q_pt.x) - float(ws.cur_xy[v, 0]), float(q_pt.y) - float(ws.cur_xy[v, 1])],
                dtype=np.float64,
            )
            dist = float(np.hypot(vec[0], vec[1]))
            if dist <= 1e-12 * ws.s_ref:
                c_vec = ws.cur_xy[v] - np.array([float(poly_f.centroid.x), float(poly_f.centroid.y)], dtype=np.float64)
                cn = float(np.hypot(c_vec[0], c_vec[1]))
                u = (c_vec / cn) if cn > 1e-12 * ws.s_ref else np.array([1.0, 0.0], dtype=np.float64)
            else:
                u = vec / dist
            push_dist = dist + margin

            # Strategy 1: Push vertex v outward past boundary.
            moved_any = False
            cleared = False
            if v not in ws.frozen_nodes:
                ok, _, _ = ws.try_line_search_move(
                    {v: u * push_dist},
                    step_fractions=(1.0, 0.75, 0.5),
                    target_piercings=((v, f_idx),),
                    layers=layers,
                    delta_vis=delta_vis,
                    enable_one_ring_absorption=True,
                    forbid_same_layer_overlap=forbid_same_layer_overlap,
                )
                if ok:
                    accepted += 1
                    pass_accepted += 1
                    moved_any = True
                    poly_f_mid = ws.cur_polys[f_idx]
                    if poly_f_mid is not None:
                        pt_mid = Point(float(ws.cur_xy[v, 0]), float(ws.cur_xy[v, 1]))
                        if not pt_mid.within(poly_f_mid):
                            cleared = True
                        else:
                            # Refresh remaining distance & direction after partial vertex push.
                            _, q_pt = nearest_points(pt_mid, poly_f_mid.exterior)
                            vec = np.array(
                                [float(q_pt.x) - float(ws.cur_xy[v, 0]), float(q_pt.y) - float(ws.cur_xy[v, 1])],
                                dtype=np.float64,
                            )
                            dist = float(np.hypot(vec[0], vec[1]))
                            if dist > 1e-12 * ws.s_ref:
                                u = vec / dist
                            push_dist = dist + margin

            # Locate nearest boundary segment of face f for Strategy 2 & Strategy 3.
            best_seg: tuple[int, int] | None = None
            if not cleared:
                ring = ws.face_rings[f_idx]
                if ring is not None and len(ring) >= 3:
                    q_arr = np.array([float(q_pt.x), float(q_pt.y)], dtype=np.float64)
                    ring_list = ring.tolist()
                    best_seg_d = float("inf")
                    m = len(ring_list)
                    for idx_r in range(m):
                        u1 = int(ring_list[idx_r])
                        u2 = int(ring_list[(idx_r + 1) % m])
                        p1, p2 = ws.cur_xy[u1], ws.cur_xy[u2]
                        seg = p2 - p1
                        s2 = float(np.dot(seg, seg))
                        t_proj = 0.0 if s2 <= 1e-18 else min(1.0, max(0.0, float(np.dot(q_arr - p1, seg) / s2)))
                        proj = p1 + t_proj * seg
                        sd = float(np.linalg.norm(q_arr - proj))
                        if sd < best_seg_d:
                            best_seg_d = sd
                            best_seg = (u1, u2)

            # Strategy 2: Retract the nearest boundary edge endpoints of face f inward.
            if not cleared and best_seg is not None:
                prop = {
                    w: -u * (push_dist / math.sqrt(ws.node_degrees[w]))
                    for w in set(best_seg)
                    if w != v and w not in ws.frozen_nodes
                }
                if prop:
                    ok, _, _ = ws.try_line_search_move(
                        prop,
                        step_fractions=(1.0, 0.5, 0.25),
                        target_piercings=((v, f_idx),),
                        layers=layers,
                        delta_vis=delta_vis,
                        enable_one_ring_absorption=True,
                        forbid_same_layer_overlap=forbid_same_layer_overlap,
                    )
                    if ok:
                        accepted += 1
                        pass_accepted += 1
                        moved_any = True
                        poly_f_mid = ws.cur_polys[f_idx]
                        if poly_f_mid is not None:
                            pt_mid = Point(float(ws.cur_xy[v, 0]), float(ws.cur_xy[v, 1]))
                            if not pt_mid.within(poly_f_mid):
                                cleared = True

            # Strategy 3: Dual push-retract (move v outward and nearest boundary edge inward simultaneously).
            if not cleared and best_seg is not None and v not in ws.frozen_nodes:
                dual_prop: dict[int, np.ndarray] = {v: u * (0.60 * push_dist)}
                for w in set(best_seg):
                    if w != v and w not in ws.frozen_nodes:
                        dual_prop[w] = -u * (0.55 * push_dist / math.sqrt(ws.node_degrees[w]))
                if len(dual_prop) >= 2:
                    ok, _, _ = ws.try_line_search_move(
                        dual_prop,
                        step_fractions=(1.0, 0.75, 0.5),
                        target_piercings=((v, f_idx),),
                        layers=layers,
                        delta_vis=delta_vis,
                        enable_one_ring_absorption=True,
                        forbid_same_layer_overlap=forbid_same_layer_overlap,
                    )
                    if ok:
                        accepted += 1
                        pass_accepted += 1
                        moved_any = True
                        poly_f_mid = ws.cur_polys[f_idx]
                        if poly_f_mid is not None:
                            pt_mid = Point(float(ws.cur_xy[v, 0]), float(ws.cur_xy[v, 1]))
                            if not pt_mid.within(poly_f_mid):
                                cleared = True

            if cleared:
                eliminated += 1
                pass_eliminated += 1
            elif not moved_any:
                failed_pairs.add(pair_key)

        if pass_accepted == 0:
            break

    return {
        "attempted": attempted,
        "accepted_moves": accepted,
        "eliminated": eliminated,
        "passes_run": passes_run,
    }


def extract_residual_canopy_pairs(
    ws: BoundedXYWorkspace,
    layers: np.ndarray,
    delta_vis: float,
    *,
    max_pairs: int = 48,
) -> list[tuple[int, int, float]]:
    """Extract top residual oblique canopy pairs (u_upper, v_lower, cost) with |V_u cap V_v| <= 1."""
    if ws.n_valid_faces < 2:
        return []
    span = ws.s_ref
    cx, cy = float(ws.norm_center[0]), float(ws.norm_center[1])
    inv_s = 1.0 / span
    norm_polys = [
        affine_transform(ws.cur_polys[e], [inv_s, 0.0, 0.0, inv_s, -cx * inv_s, -cy * inv_s])
        for e in ws.valid_face_ids
    ]
    face_layers = np.array([int(layers[e]) for e in ws.valid_face_ids], dtype=np.int64)
    face_areas = np.array([float(p.area) for p in norm_polys], dtype=np.float64)
    jacobian = math.sin(math.radians(PROJ_ELEVATION))

    pair_inter: dict[tuple[int, int], float] = {}
    for az in PROJ_AZIMUTHS:
        a, b, d, e, z_step = projection_matrix(az, PROJ_ELEVATION, delta_vis)
        proj_polys = [
            affine_transform(p, [a, b, d, e, 0.0, float(face_layers[pos]) * z_step])
            for pos, p in enumerate(norm_polys)
        ]
        left, right = STRtree(proj_polys).query(proj_polys, predicate="intersects")
        if not len(left):
            continue
        mask = face_layers[left] > face_layers[right]
        up_idx = left[mask]
        lo_idx = right[mask]
        if not len(up_idx):
            continue
        shapes = np.asarray(proj_polys, dtype=object)
        areas = shapely.area(shapely.intersection(shapes[up_idx], shapes[lo_idx]))
        for u_pos, v_pos, val in zip(up_idx.tolist(), lo_idx.tolist(), areas.tolist(), strict=True):
            if val > PROJ_AREA_EPS:
                key = (u_pos, v_pos)
                pair_inter[key] = pair_inter.get(key, 0.0) + val

    scored: list[tuple[int, int, float]] = []
    n_az = float(len(PROJ_AZIMUTHS))
    for (u_pos, v_pos), area_sum in pair_inter.items():
        u_eid = ws.valid_face_ids[u_pos]
        v_eid = ws.valid_face_ids[v_pos]
        shared = len(ws.edge_node_sets[u_eid] & ws.edge_node_sets[v_eid])
        if shared > 1:
            continue
        denom = face_areas[v_pos] * jacobian
        if denom <= 0.0:
            continue
        rho = min(1.0, max(0.0, (area_sum / n_az) / denom))
        if rho < 0.15:
            continue
        if shared == 0:
            coeff = 1.0
        else:
            kappa = max(0.0, 1.0 - face_areas[v_pos] / max(face_areas[u_pos], 1e-18))
            coeff = float(ws.cfg.canopy_mu) * kappa
        cost = coeff * rho
        if cost > 0.05:
            scored.append((u_eid, v_eid, float(cost)))

    scored.sort(key=lambda item: (-item[2], item[0], item[1]))
    return scored[:max_pairs]


def run_canopy_slide(
    ws: BoundedXYWorkspace,
    layers: np.ndarray,
    delta_vis: float,
) -> dict[str, Any]:
    """Slide non-shared vertices of occluded lower faces out from under upper canopies."""
    if ws.tau_abs <= 0.0:
        return {"attempted": 0, "accepted_moves": 0}
    pairs = extract_residual_canopy_pairs(
        ws, layers, delta_vis, max_pairs=int(ws.cfg.max_canopy_per_round),
    )
    if not pairs:
        return {"attempted": 0, "accepted_moves": 0}

    attempted = 0
    accepted = 0
    step_mag = min(0.65 * ws.tau_abs, 0.04 * ws.s_ref)
    for u_eid, v_eid, _ in pairs:
        pu, pv = ws.cur_polys[u_eid], ws.cur_polys[v_eid]
        if pu is None or pv is None:
            continue
        nonshared_v = [
            int(v)
            for v in (ws.edge_node_sets[v_eid] - ws.edge_node_sets[u_eid])
            if int(v) not in ws.frozen_nodes
        ]
        if not nonshared_v:
            continue
        attempted += 1
        cu = np.array([float(pu.centroid.x), float(pu.centroid.y)], dtype=np.float64)
        cv = np.array([float(pv.centroid.x), float(pv.centroid.y)], dtype=np.float64)
        diff = cv - cu
        dn = float(np.hypot(diff[0], diff[1]))
        primary = (diff / dn) if dn > 1e-12 * ws.s_ref else np.array([1.0, 0.0], dtype=np.float64)
        ortho = np.array([-primary[1], primary[0]], dtype=np.float64)
        # Try primary away-from-canopy direction, then two orthogonal escape directions.
        for direction in (primary, ortho, -ortho):
            prop = {
                v: direction * (step_mag / math.sqrt(ws.node_degrees[v]))
                for v in nonshared_v
            }
            ok, _, _ = ws.try_line_search_move(
                prop,
                step_fractions=(1.0, 0.5),
                target_canopy_pairs=((u_eid, v_eid),),
                layers=layers,
                delta_vis=delta_vis,
                enable_one_ring_absorption=True,
            )
            if ok:
                accepted += 1
                break
    return {"attempted": attempted, "accepted_moves": accepted}


def optimize_z_for_coords(
    data: dict[str, Any],
    *,
    delta_vis: float,
    cfg: ZDrivenXYConfig,
    budget: int,
    seed: int,
    layer_cap: int | None = None,
) -> dict[str, Any]:
    """Run Canopy-Free Layering (CCS or DSATUR + Guided SA) on fixed delta_vis."""
    t0 = time.perf_counter()
    overlaps = extract_overlaps_strtree(data)
    problem = prepare_problem(data, reg=cfg.reg, overlaps=overlaps)
    dsatur_layers = initial_coloring(problem, "dsatur")
    k_dsatur = int(dsatur_layers.max()) + 1 if len(dsatur_layers) else 0
    eff_cap = k_dsatur if layer_cap is None else max(1, min(int(layer_cap), max(1, problem.n)))

    s_cfg = Config(
        method="anneal",
        objective="hybrid",
        alpha=cfg.alpha,
        gamma=cfg.gamma,
        penetration_mode=cfg.penetration_mode,
        canopy_weight=cfg.canopy_weight,
        canopy_mu=cfg.canopy_mu,
        canopy_eta=cfg.canopy_eta,
        canopy_kappa_min=cfg.canopy_kappa_min,
        z_step_ratio=delta_vis,
        guided_prob=cfg.z_guided_prob,
        max_iterations=int(budget),
        seed=int(seed),
        reg=cfg.reg,
        layer_cap=eff_cap if problem.n > 0 else None,
    )

    ext_init: np.ndarray | None = None
    if cfg.z_init_mode == "ccs" and problem.n > 0:
        # Share native C++17 canopy table via Objective -> coerce_canopy_table for speed.
        obj = Objective(
            problem, s_cfg, canopy_cap=max(1, eff_cap),
            native_library=cfg.native_library or DEFAULT_LIBRARY,
        )
        ctbl = coerce_canopy_table(obj, problem, mu=cfg.canopy_mu, eta=cfg.canopy_eta)
        ccs_cfg = CliqueCoreShellConfig(
            alpha=cfg.alpha,
            gamma=cfg.gamma,
            lam=cfg.canopy_weight,
            mu=cfg.canopy_mu,
            eta=cfg.canopy_eta,
            reg=cfg.reg,
            penetration_mode=cfg.penetration_mode,
            kappa_prune_eps=cfg.canopy_kappa_min,
            layer_cap=eff_cap,
            z_step_ratio=delta_vis,
        )
        ext_init, _ = clique_core_shell_layering(problem, ccs_cfg, canopy_table=ctbl)
        if len(ext_init) and (int(ext_init.max()) + 1) > eff_cap:
            # CCS exceeded DSATUR cap on this candidate; fall back safely to DSATUR coloring.
            ext_init = dsatur_layers

    out_layout, solver_report = solve(
        data,
        s_cfg,
        initial_layers=ext_init,
        backend=cfg.backend,
        native_library=cfg.native_library,
    )
    layers = np.array([int(e["layer"]) for e in out_layout["hyperedges"]], dtype=np.int64)
    vis = evaluate_visibility(
        out_layout,
        layers=layers,
        layer_heights=None,
        z_step_ratio=delta_vis,
        overlaps=overlaps,
        penetration_mode=cfg.penetration_mode,
    )
    return {
        "layout": out_layout,
        "layers": layers,
        "problem": problem,
        "overlaps": overlaps,
        "k_dsatur": k_dsatur,
        "num_layers": int(vis["num_layers"]),
        "used_layer_count": int(vis["used_layer_count"]),
        "omega": len(clique_witness(problem.adjacency, max(1, k_dsatur))) if problem.n > 0 else 0,
        "vis": vis,
        "solver_report": solver_report,
        "elapsed_seconds": time.perf_counter() - t0,
    }


def _passes_guarded_monotonic_gate(
    cur_vis: dict[str, Any],
    cand_vis: dict[str, Any],
    cfg: ZDrivenXYConfig,
    *,
    baseline_vis: dict[str, Any] | None = None,
) -> tuple[bool, str]:
    """Guarded lexicographic monotonic XY-Z Paradox Guard (§3.3) with cumulative baseline floor."""
    k_cur = int(cur_vis["used_layer_count"])
    k_cand = int(cand_vis["used_layer_count"])
    mvar_cur = float(cur_vis["mvar"])
    mvar_cand = float(cand_vis["mvar"])
    sop_cur = int(cur_vis["sop50"])
    sop_cand = int(cand_vis["sop50"])
    b_cur = float(cur_vis["b_phys"])
    b_cand = float(cand_vis["b_phys"])
    p_cur = int(cur_vis["penetration_count"])
    p_cand = int(cand_vis["penetration_count"])

    base = baseline_vis if baseline_vis is not None else cur_vis
    base_mvar = float(base["mvar"])
    base_b = float(base["b_phys"])
    b_limit_cur = b_cur * (1.0 + float(cfg.max_bphys_increase_ratio)) + 1e-9
    b_limit_base = base_b * (1.0 + float(cfg.max_bphys_increase_ratio)) + 1e-9
    b_limit = min(b_limit_cur, b_limit_base)
    mvar_floor = max(mvar_cur - float(cfg.eps_mvar), base_mvar - float(cfg.eps_mvar))

    if cand_vis["overlap_violation_count"] != 0:
        return False, "overlap_violation"

    # Priority acceptance: strict reduction in layer count K with cumulative visibility & pillar guard.
    if k_cand < k_cur:
        if mvar_cand >= mvar_floor and b_cand <= b_limit:
            return True, "layer_reduction_accepted"
        return False, "layer_reduction_blocked_by_guard"

    # Same layer count K: strict MVAR improvement without SOP50 / pillar regression.
    if k_cand == k_cur:
        if mvar_cand > mvar_cur + 1e-6 and mvar_cand >= base_mvar - 1e-6 and sop_cand <= sop_cur and b_cand <= b_limit:
            return True, "same_k_mvar_improved"
        # Tie-break: strictly fewer penetrations without regressing MVAR, SOP50, or pillars.
        if (
            p_cand < p_cur
            and mvar_cand >= max(mvar_cur, base_mvar) - 1e-5
            and sop_cand <= sop_cur
            and b_cand <= min(b_cur, base_b) + 1e-9
        ):
            return True, "same_k_piercing_improved"
        return False, "same_k_not_improved"

    return False, "layer_count_increased"


def _finalize_with_adaptive_z_and_audit(
    ref_data: dict[str, Any],
    best_z_res: dict[str, Any],
    *,
    k_ref: int,
    delta_vis: float,
    cfg: ZDrivenXYConfig,
    round_history: list[dict[str, Any]],
    started_at: float,
    method_tag: str,
    include_initial_nodes: bool = True,
    extra_meta: dict[str, Any] | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run Stage-2 Water-Filling Adaptive Z-Spacing and independent audit."""
    best_layout = best_z_res["layout"]
    layers = best_z_res["layers"]
    indep_overlaps = extract_overlaps_independent(best_layout)

    # Stage 2: Fixed-total-height strongly convex Water-Filling on fixed delta_vis.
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
    if include_initial_nodes:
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
    mental_map = evaluate_mental_map(
        ref_data,
        final_layout,
        k_nn=10,
        tau_limit=cfg.tau,
        area_bounds=(cfg.area_ratio_min, cfg.area_ratio_max),
        max_ind_reg_increase=cfg.max_ind_reg_increase,
        max_mean_reg_increase=cfg.max_mean_reg_increase,
        max_hull_deficit_increase=cfg.max_hull_deficit_increase,
        min_dist_rel_floor=cfg.min_dist_rel_floor,
        min_dist_abs_ratio=cfg.min_dist_abs_ratio,
    )

    # Count non-sharing overlaps on final coordinates.
    edge_sets = [frozenset(e.get("nodes", ())) for e in final_layout.get("hyperedges", ())]
    w0_final = sum(1 for a, b in indep_overlaps if edge_sets[a].isdisjoint(edge_sets[b]))

    verified = bool(
        vis_adaptive["overlap_violation_count"] == 0
        and vis_adaptive["height_order_violation_count"] == 0
        and mental_map["all_guards_passed"]
        and spacing["kkt_residual"]["max_residual"] < 1e-10
    )

    report = {
        "method": method_tag,
        "verified": verified,
        "k_ref": int(k_ref),
        "delta_vis": float(delta_vis),
        "tau": float(cfg.tau),
        "omega": int(best_z_res["omega"]),
        "total_overlaps": len(indep_overlaps),
        "nonsharing_overlaps": int(w0_final),
        "uniform": vis_uniform,
        "adaptive": vis_adaptive,
        "z_slice_uniform": {k: v for k, v in zslice_uniform.items() if k != "windows"},
        "z_slice_adaptive": {k: v for k, v in zslice_adaptive.items() if k != "windows"},
        "mental_map": mental_map,
        "adaptive_z_spacing": {
            "delta_h_min": float(min(spacing["delta_h"])) if spacing["delta_h"] else 1.0,
            "delta_h_max": float(max(spacing["delta_h"])) if spacing["delta_h"] else 1.0,
            "kkt_max_residual": float(spacing["kkt_residual"]["max_residual"]),
            "beta_pil": float(cfg.adaptive_beta_pil),
            "beta_reg": float(cfg.adaptive_beta_reg),
        },
        "rounds": round_history,
        "total_elapsed_seconds": float(time.perf_counter() - started_at),
        "config": {k: (str(v) if isinstance(v, Path) else v) for k, v in asdict(cfg).items()},
    }
    if extra_meta:
        report.update(extra_meta)
    return final_layout, report


def _apply_post_z_piercing_suppression(
    ws: BoundedXYWorkspace,
    cand_z: dict[str, Any],
    *,
    prev_gate_vis: dict[str, Any],
    baseline_z: dict[str, Any],
    cfg: ZDrivenXYConfig,
    delta_vis: float,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run safe post-Z Piercing-Pushout with per-move same-layer overlap & Paradox Guard enforcement."""
    if (
        not cfg.enable_piercing_pushout
        or cfg.post_piercing_passes <= 0
        or cfg.post_piercing_max_attempts <= 0
        or ws.tau_abs <= 0.0
        or int(cand_z["vis"]["penetration_count"]) <= 0
    ):
        return cand_z, {"attempted": 0, "accepted_moves": 0, "eliminated": 0, "applied": False}

    pre_post_xy = ws.copy_state()
    post_stats = run_piercing_pushout(
        ws,
        cand_z["layers"],
        delta_vis,
        max_attempts=int(cfg.post_piercing_max_attempts),
        max_passes=int(cfg.post_piercing_passes),
        forbid_same_layer_overlap=True,
    )
    if post_stats["accepted_moves"] <= 0:
        return cand_z, {
            "attempted": int(post_stats["attempted"]),
            "accepted_moves": 0,
            "eliminated": 0,
            "applied": False,
        }

    post_data = ws.export_data(cand_z["layers"])
    post_ov = extract_overlaps_strtree(post_data)
    post_vis = evaluate_visibility(
        post_data,
        layers=cand_z["layers"],
        layer_heights=None,
        z_step_ratio=delta_vis,
        overlaps=post_ov,
        penetration_mode=cfg.penetration_mode,
    )
    gate_ok, _ = _passes_guarded_monotonic_gate(
        prev_gate_vis, post_vis, cfg, baseline_vis=baseline_z["vis"],
    )
    if (
        post_vis["overlap_violation_count"] == 0
        and post_vis["penetration_count"] < cand_z["vis"]["penetration_count"]
        and post_vis["mvar"] >= cand_z["vis"]["mvar"] - 5e-4
        and post_vis["b_phys"] <= cand_z["vis"]["b_phys"] * 1.005 + 1e-9
        and gate_ok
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
        return updated_z, {
            "attempted": int(post_stats["attempted"]),
            "accepted_moves": int(post_stats["accepted_moves"]),
            "eliminated": reduced,
            "applied": True,
        }

    ws.restore_state(pre_post_xy)
    return cand_z, {
        "attempted": int(post_stats["attempted"]),
        "accepted_moves": 0,
        "eliminated": 0,
        "applied": False,
    }


def _apply_operator_overrides(
    config: ZDrivenXYConfig,
    *,
    enable_clique_breaker: bool | None = None,
    enable_piercing_pushout: bool | None = None,
    enable_canopy_slide: bool | None = None,
) -> ZDrivenXYConfig:
    updates: dict[str, Any] = {}
    if enable_clique_breaker is not None:
        updates["enable_clique_breaker"] = bool(enable_clique_breaker)
    if enable_piercing_pushout is not None:
        updates["enable_piercing_pushout"] = bool(enable_piercing_pushout)
    if enable_canopy_slide is not None:
        updates["enable_canopy_slide"] = bool(enable_canopy_slide)
    return replace(config, **updates) if updates else config


def _init_operator_totals(config: ZDrivenXYConfig) -> dict[str, dict[str, Any]]:
    return {
        "clique_breaker": {
            "enabled": bool(config.enable_clique_breaker),
            "attempted": 0,
            "accepted_moves": 0,
            "broken_pairs": 0,
            "cliques_hit": 0,
        },
        "piercing_pushout": {
            "enabled": bool(config.enable_piercing_pushout),
            "attempted": 0,
            "accepted_moves": 0,
            "eliminated": 0,
            "post_attempted": 0,
            "post_accepted_moves": 0,
            "post_eliminated": 0,
        },
        "canopy_slide": {
            "enabled": bool(config.enable_canopy_slide),
            "attempted": 0,
            "accepted_moves": 0,
        },
    }


def _run_staged_z_driven_pipeline(
    input_data: dict[str, Any],
    config: ZDrivenXYConfig,
    *,
    stage_schedule: tuple[float, ...],
    capture_taus: tuple[float, ...],
    k_ref: int | None = None,
    delta_vis: float | None = None,
    include_initial_nodes: bool = True,
) -> list[tuple[float, dict[str, Any], dict[str, Any]]]:
    """Core staged-tau warm-start alternating Z-XY loop with monotonic Pareto guarantee.

    Invariants maintained across every stage `stage_tau`:
      (i)  Bounded displacement ball is ALWAYS centered at original P^(0):
           ||p_v - p_v^(0)||_2 <= stage_tau * S_ref.
      (ii) Cumulative Paradox Guard ALWAYS enforces both non-regression from the
           previous accepted stage solution AND the baseline (tau=0) guard floor.
      (iii) If a larger-tau stage finds no accepted improvement (or its full-budget
           polish fails the guard), the previous stage's verified accepted solution
           is preserved intact (never rolling back to FixedXY).
    """
    started_at = time.perf_counter()

    # Determine fixed reference K_ref and delta_vis(K_ref) from initial coordinates P^(0).
    init_overlaps = extract_overlaps_strtree(input_data)
    init_problem = prepare_problem(input_data, reg=config.reg, overlaps=init_overlaps)
    if k_ref is None:
        k_ref = int(initial_coloring(init_problem, "dsatur").max()) + 1 if init_problem.n > 0 else 1
    if delta_vis is None:
        delta_vis = canonical_z_step(k_ref)

    init_edge_sets = [frozenset(e.get("nodes", ())) for e in input_data.get("hyperedges", ())]
    init_w0 = sum(1 for a, b in init_overlaps if init_edge_sets[a].isdisjoint(init_edge_sets[b]))
    init_omega = len(clique_witness(init_problem.adjacency, max(1, k_ref))) if init_problem.n > 0 else 0

    # Step 0: Initial Z optimization on P^(0) with final full budget.
    # Guarantees: (1) tau=0 is strictly subsumed without budget cherry-picking,
    # (2) if all XY rounds are rejected, output is bit-identical to tau=0, and
    # (3) cumulative Paradox Guard compares against the exact tau=0 baseline.
    baseline_z = optimize_z_for_coords(
        input_data,
        delta_vis=delta_vis,
        cfg=config,
        budget=config.z_budget_final,
        seed=config.seed,
    )
    ws = BoundedXYWorkspace(input_data, config)
    verified_best_xy = ws.ref_xy.copy()
    verified_best_z = baseline_z
    verified_best_stage_tau = 0.0

    round_history: list[dict[str, Any]] = [
        {
            "round": 0,
            "stage_index": 0,
            "stage_tau": 0.0,
            "stage": "initial_fixed_xy",
            "accepted": True,
            "gate_reason": "baseline",
            "omega": baseline_z["omega"],
            "used_layers": baseline_z["used_layer_count"],
            "overlaps": len(baseline_z["overlaps"]),
            "mvar": baseline_z["vis"]["mvar"],
            "cvr80": baseline_z["vis"]["cvr80"],
            "sop50": baseline_z["vis"]["sop50"],
            "penetrations": baseline_z["vis"]["penetration_count"],
            "b_phys": baseline_z["vis"]["b_phys"],
            "elapsed_seconds": baseline_z["elapsed_seconds"],
        }
    ]
    stage_summaries: list[dict[str, Any]] = [
        {
            "stage_index": 0,
            "stage_tau": 0.0,
            "accepted_in_stage": True,
            "active_source_tau": 0.0,
            "omega": int(baseline_z["omega"]),
            "used_layers": int(baseline_z["used_layer_count"]),
            "mvar": float(baseline_z["vis"]["mvar"]),
            "cvr80": float(baseline_z["vis"]["cvr80"]),
            "sop50": int(baseline_z["vis"]["sop50"]),
            "penetrations": int(baseline_z["vis"]["penetration_count"]),
            "b_phys": float(baseline_z["vis"]["b_phys"]),
            "max_disp_norm": 0.0,
            "stage_elapsed_seconds": float(baseline_z["elapsed_seconds"]),
        }
    ]
    op_totals = _init_operator_totals(config)
    any_op_enabled = bool(
        config.enable_clique_breaker or config.enable_piercing_pushout or config.enable_canopy_slide
    )

    def _snapshot(target_tau: float, executed_schedule: list[float], stage_elapsed: float) -> tuple[float, dict[str, Any], dict[str, Any]]:
        cfg_snap = replace(config, tau=float(target_tau))
        layout, rep = _finalize_with_adaptive_z_and_audit(
            input_data,
            verified_best_z,
            k_ref=k_ref,
            delta_vis=delta_vis,
            cfg=cfg_snap,
            round_history=copy.deepcopy(round_history),
            started_at=started_at,
            method_tag="proposed_z_bounded_xy",
            include_initial_nodes=include_initial_nodes,
            extra_meta={
                "initial_omega": int(init_omega),
                "initial_overlaps": len(init_overlaps),
                "initial_nonsharing_overlaps": int(init_w0),
                "tau_schedule": list(executed_schedule),
                "active_source_tau": float(verified_best_stage_tau),
                "stage_elapsed_seconds": float(stage_elapsed),
                "stages": copy.deepcopy(stage_summaries),
                "operator_stats": copy.deepcopy(op_totals),
                "enabled_operators": {
                    "clique_breaker": bool(config.enable_clique_breaker),
                    "piercing_pushout": bool(config.enable_piercing_pushout),
                    "canopy_slide": bool(config.enable_canopy_slide),
                },
            },
        )
        return float(target_tau), layout, rep

    results: list[tuple[float, dict[str, Any], dict[str, Any]]] = []
    captured_flags = [False] * len(capture_taus)

    def _maybe_capture(cur_tau: float, executed_schedule: list[float], stage_elapsed: float) -> None:
        for idx, cap_t in enumerate(capture_taus):
            if not captured_flags[idx] and abs(cap_t - cur_tau) <= 1e-12:
                results.append(_snapshot(cap_t, executed_schedule, stage_elapsed))
                captured_flags[idx] = True

    _maybe_capture(0.0, [], float(baseline_z["elapsed_seconds"]))

    executed_schedule: list[float] = []
    for stage_idx, stage_tau in enumerate(stage_schedule, start=1):
        s_t0 = time.perf_counter()
        executed_schedule.append(float(stage_tau))
        ws.set_tau(stage_tau)
        # Warm-start from previous stage's verified accepted solution (never reset to P^(0)).
        ws.restore_state(verified_best_xy)

        stage_accepted_final = False
        if stage_tau > 0.0 and config.t_alt > 0 and ws.n_valid_faces > 0 and any_op_enabled:
            stage_best_xy = verified_best_xy.copy()
            stage_best_z = verified_best_z
            stage_best_budget = int(config.z_budget_final)
            stage_xy_accepted = False
            work_z = verified_best_z

            for r in range(1, int(config.t_alt) + 1):
                r_t0 = time.perf_counter()
                cur_layers = work_z["layers"]
                cur_problem = work_z["problem"]

                # Step 1: Z-diagnosed bottleneck extraction (skip clique search if Clique-Breaker is off).
                if config.enable_clique_breaker:
                    omega_r, near_max_cliques = extract_bounded_near_max_cliques(
                        cur_problem,
                        layers=cur_layers,
                        max_cliques=config.max_cliques,
                        slack=config.clique_slack,
                        seed=config.seed + (stage_idx - 1) * 1009 + r * 97,
                    )
                else:
                    omega_r = int(work_z["omega"])
                    near_max_cliques = []

                # Step 2a-2b: Dedicated XY operators with local E_XY & hard guards.
                op_stats: dict[str, Any] = {}
                if config.enable_clique_breaker:
                    cb_st = run_clique_breaker(ws, near_max_cliques, cur_layers, delta_vis)
                    op_stats["clique_breaker"] = {"enabled": True, **cb_st}
                    op_totals["clique_breaker"]["attempted"] += int(cb_st["attempted"])
                    op_totals["clique_breaker"]["accepted_moves"] += int(cb_st["accepted_moves"])
                    op_totals["clique_breaker"]["broken_pairs"] += int(cb_st["broken_pairs"])
                    op_totals["clique_breaker"]["cliques_hit"] += int(cb_st["cliques_hit"])
                else:
                    op_stats["clique_breaker"] = {
                        "enabled": False,
                        "attempted": 0,
                        "accepted_moves": 0,
                        "broken_pairs": 0,
                        "cliques_hit": 0,
                    }

                if config.enable_piercing_pushout:
                    pp_st = run_piercing_pushout(ws, cur_layers, delta_vis)
                    op_stats["piercing_pushout"] = {"enabled": True, **pp_st}
                    op_totals["piercing_pushout"]["attempted"] += int(pp_st["attempted"])
                    op_totals["piercing_pushout"]["accepted_moves"] += int(pp_st["accepted_moves"])
                    op_totals["piercing_pushout"]["eliminated"] += int(pp_st["eliminated"])
                else:
                    op_stats["piercing_pushout"] = {
                        "enabled": False,
                        "attempted": 0,
                        "accepted_moves": 0,
                        "eliminated": 0,
                    }

                if config.enable_canopy_slide:
                    cs_st = run_canopy_slide(ws, cur_layers, delta_vis)
                    op_stats["canopy_slide"] = {"enabled": True, **cs_st}
                    op_totals["canopy_slide"]["attempted"] += int(cs_st["attempted"])
                    op_totals["canopy_slide"]["accepted_moves"] += int(cs_st["accepted_moves"])
                else:
                    op_stats["canopy_slide"] = {
                        "enabled": False,
                        "attempted": 0,
                        "accepted_moves": 0,
                    }

                total_xy_moves = sum(int(st.get("accepted_moves", 0)) for st in op_stats.values())
                if total_xy_moves == 0:
                    round_history.append({
                        "round": r,
                        "stage_index": stage_idx,
                        "stage_tau": float(stage_tau),
                        "stage": "z_driven_xy",
                        "accepted": False,
                        "gate_reason": "no_xy_move_found",
                        "omega_before": omega_r,
                        "op_stats": op_stats,
                        "elapsed_seconds": time.perf_counter() - r_t0,
                    })
                    break

                # Step 2c: Re-solve Z on candidate XY with paired seed and apply cumulative guarded monotonic gate.
                cand_data = ws.export_data()
                r_budget = config.z_budget_final if r == int(config.t_alt) else config.z_budget_mid
                cand_z = optimize_z_for_coords(
                    cand_data,
                    delta_vis=delta_vis,
                    cfg=config,
                    budget=r_budget,
                    seed=config.seed,
                )
                accepted, gate_reason = _passes_guarded_monotonic_gate(
                    stage_best_z["vis"], cand_z["vis"], config, baseline_vis=baseline_z["vis"],
                )
                round_history.append({
                    "round": r,
                    "stage_index": stage_idx,
                    "stage_tau": float(stage_tau),
                    "stage": "z_driven_xy",
                    "accepted": accepted,
                    "gate_reason": gate_reason,
                    "omega": cand_z["omega"],
                    "used_layers": cand_z["used_layer_count"],
                    "overlaps": len(cand_z["overlaps"]),
                    "mvar": cand_z["vis"]["mvar"],
                    "cvr80": cand_z["vis"]["cvr80"],
                    "sop50": cand_z["vis"]["sop50"],
                    "penetrations": cand_z["vis"]["penetration_count"],
                    "b_phys": cand_z["vis"]["b_phys"],
                    "op_stats": op_stats,
                    "elapsed_seconds": time.perf_counter() - r_t0,
                })
                if accepted:
                    # Safe post-Z Piercing-Pushout to suppress piercings after layer compression / Z re-solve.
                    cand_z, post_info = _apply_post_z_piercing_suppression(
                        ws,
                        cand_z,
                        prev_gate_vis=stage_best_z["vis"],
                        baseline_z=baseline_z,
                        cfg=config,
                        delta_vis=delta_vis,
                    )
                    op_totals["piercing_pushout"]["post_attempted"] += int(post_info["attempted"])
                    if post_info["applied"]:
                        op_totals["piercing_pushout"]["post_accepted_moves"] += int(post_info["accepted_moves"])
                        op_totals["piercing_pushout"]["post_eliminated"] += int(post_info["eliminated"])
                        round_history[-1]["post_piercing_eliminated"] = int(post_info["eliminated"])
                        round_history[-1]["penetrations"] = int(cand_z["vis"]["penetration_count"])
                        round_history[-1]["mvar"] = float(cand_z["vis"]["mvar"])
                    stage_best_z = cand_z
                    stage_best_xy = ws.copy_state()
                    stage_best_budget = int(r_budget)
                    work_z = cand_z
                    stage_xy_accepted = True
                else:
                    # Allow intermediate bridge round if overlaps/cliques strictly decreased,
                    # while restoring stage_best_xy on rejection.
                    if r < int(config.t_alt) and (
                        len(cand_z["overlaps"]) < len(work_z["overlaps"])
                        or cand_z["omega"] < work_z["omega"]
                    ):
                        work_z = cand_z
                    else:
                        ws.restore_state(stage_best_xy)
                        break

            # Restore stage's best accepted coordinates before stage-end verification.
            ws.restore_state(stage_best_xy)

            if stage_xy_accepted:
                if (
                    stage_best_budget < int(config.z_budget_final)
                    and config.z_budget_final > config.z_budget_mid
                ):
                    polished_z = optimize_z_for_coords(
                        ws.export_data(),
                        delta_vis=delta_vis,
                        cfg=config,
                        budget=config.z_budget_final,
                        seed=config.seed,
                    )
                    ok_final, polish_reason = _passes_guarded_monotonic_gate(
                        verified_best_z["vis"], polished_z["vis"], config, baseline_vis=baseline_z["vis"],
                    )
                    if ok_final:
                        polished_z, post_info = _apply_post_z_piercing_suppression(
                            ws,
                            polished_z,
                            prev_gate_vis=verified_best_z["vis"],
                            baseline_z=baseline_z,
                            cfg=config,
                            delta_vis=delta_vis,
                        )
                        op_totals["piercing_pushout"]["post_attempted"] += int(post_info["attempted"])
                        if post_info["applied"]:
                            op_totals["piercing_pushout"]["post_accepted_moves"] += int(post_info["accepted_moves"])
                            op_totals["piercing_pushout"]["post_eliminated"] += int(post_info["eliminated"])
                        verified_best_z = polished_z
                        verified_best_xy = ws.copy_state()
                        verified_best_stage_tau = float(stage_tau)
                        stage_accepted_final = True
                    else:
                        # Roll back to PREVIOUS STAGE's verified accepted solution (never back to FixedXY).
                        ws.restore_state(verified_best_xy)
                        round_history.append({
                            "round": int(config.t_alt) + 1,
                            "stage_index": stage_idx,
                            "stage_tau": float(stage_tau),
                            "stage": "stage_polish_rollback",
                            "accepted": False,
                            "gate_reason": polish_reason,
                            "omega": polished_z["omega"],
                            "used_layers": polished_z["used_layer_count"],
                            "mvar": polished_z["vis"]["mvar"],
                            "b_phys": polished_z["vis"]["b_phys"],
                        })
                else:
                    verified_best_z = stage_best_z
                    verified_best_xy = stage_best_xy.copy()
                    verified_best_stage_tau = float(stage_tau)
                    stage_accepted_final = True
            else:
                # Preserve previous stage's verified accepted solution unchanged.
                ws.restore_state(verified_best_xy)

        cur_max_disp = (
            float(np.linalg.norm(verified_best_xy - ws.ref_xy, axis=1).max() / ws.s_ref)
            if ws.n_nodes > 0
            else 0.0
        )
        stage_elapsed = time.perf_counter() - s_t0
        stage_summaries.append({
            "stage_index": stage_idx,
            "stage_tau": float(stage_tau),
            "accepted_in_stage": stage_accepted_final,
            "active_source_tau": float(verified_best_stage_tau),
            "omega": int(verified_best_z["omega"]),
            "used_layers": int(verified_best_z["used_layer_count"]),
            "mvar": float(verified_best_z["vis"]["mvar"]),
            "cvr80": float(verified_best_z["vis"]["cvr80"]),
            "sop50": int(verified_best_z["vis"]["sop50"]),
            "penetrations": int(verified_best_z["vis"]["penetration_count"]),
            "b_phys": float(verified_best_z["vis"]["b_phys"]),
            "max_disp_norm": cur_max_disp,
            "stage_elapsed_seconds": float(stage_elapsed),
        })
        _maybe_capture(stage_tau, executed_schedule, stage_elapsed)

    # Capture any remaining requested target tau not equal to the final stage (e.g., empty schedule for tau>0).
    for idx, cap_t in enumerate(capture_taus):
        if not captured_flags[idx]:
            results.append(_snapshot(cap_t, executed_schedule, 0.0))
            captured_flags[idx] = True

    return results


def solve_z_driven_bounded_xy(
    input_data: dict[str, Any],
    cfg: ZDrivenXYConfig | None = None,
    *,
    k_ref: int | None = None,
    delta_vis: float | None = None,
    tau_schedule: Sequence[float] | None = None,
    include_initial_nodes: bool | None = None,
    enable_clique_breaker: bool | None = None,
    enable_piercing_pushout: bool | None = None,
    enable_canopy_slide: bool | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run the full Z-Driven Bounded XY Relaxation + Canopy-Free + Adaptive Z pipeline.

    Supports staged-tau warm-start (`tau_schedule` or automatic staged schedule via
    `cfg.staged_tau`) so larger tau values strictly build on smaller accepted solutions
    and never roll back to FixedXY when a larger-tau step is rejected by Paradox Guard.
    """
    config = _apply_operator_overrides(
        cfg or ZDrivenXYConfig(),
        enable_clique_breaker=enable_clique_breaker,
        enable_piercing_pushout=enable_piercing_pushout,
        enable_canopy_slide=enable_canopy_slide,
    )
    eff_include_initial = (
        bool(config.include_initial_nodes) if include_initial_nodes is None else bool(include_initial_nodes)
    )
    stages = _normalize_tau_schedule(config.tau, tau_schedule, config)
    results = _run_staged_z_driven_pipeline(
        input_data,
        config,
        stage_schedule=stages,
        capture_taus=(float(config.tau),),
        k_ref=k_ref,
        delta_vis=delta_vis,
        include_initial_nodes=eff_include_initial,
    )
    _, final_layout, report = results[-1]
    return final_layout, report


def run_staged_tau_sweep(
    input_data: dict[str, Any],
    taus: Sequence[float] = (0.0, 0.02, 0.04, 0.06, 0.10),
    cfg: ZDrivenXYConfig | None = None,
    *,
    k_ref: int | None = None,
    delta_vis: float | None = None,
    auto_fill_intermediate: bool = False,
    include_initial_nodes: bool | None = None,
    enable_clique_breaker: bool | None = None,
    enable_piercing_pushout: bool | None = None,
    enable_canopy_slide: bool | None = None,
) -> list[tuple[float, dict[str, Any], dict[str, Any]]]:
    """Run a single monotonic staged-tau Pareto sweep over ascending `taus`.

    Each stage warm-starts from the previous stage's verified accepted solution while
    strictly preserving P^(0)-anchored displacement balls, all local shape/topology
    guards, and the cumulative Paradox Guard. Returns [(tau, layout, report), ...].
    """
    if not taus:
        raise ValueError("taus must be a non-empty ascending sequence.")
    clean_taus: list[float] = []
    prev = -1.0
    for raw in taus:
        val = float(raw)
        if not math.isfinite(val) or val < 0.0:
            raise ValueError(f"taus must be finite and nonnegative, got {raw!r}")
        if val + 1e-12 < prev:
            raise ValueError(f"taus must be non-decreasing, got {list(taus)!r}")
        prev = val
        if not clean_taus or val > clean_taus[-1] + 1e-12:
            clean_taus.append(val)

    base_cfg = _apply_operator_overrides(
        cfg or ZDrivenXYConfig(),
        enable_clique_breaker=enable_clique_breaker,
        enable_piercing_pushout=enable_piercing_pushout,
        enable_canopy_slide=enable_canopy_slide,
    )
    max_tau = clean_taus[-1]
    config = replace(base_cfg, tau=float(max_tau))
    eff_include_initial = (
        bool(config.include_initial_nodes) if include_initial_nodes is None else bool(include_initial_nodes)
    )

    pos_taus = [t for t in clean_taus if t > 0.0]
    if auto_fill_intermediate and pos_taus:
        merged: list[float] = []
        auto_grid = build_tau_schedule(
            max_tau, step=float(config.tau_stage_step), max_stages=int(config.max_tau_stages),
        )
        for val in sorted(list(auto_grid) + pos_taus):
            if not merged or val > merged[-1] + 1e-12:
                merged.append(float(val))
        stage_schedule = tuple(merged)
    else:
        stage_schedule = tuple(pos_taus)

    return _run_staged_z_driven_pipeline(
        input_data,
        config,
        stage_schedule=stage_schedule,
        capture_taus=tuple(clean_taus),
        k_ref=k_ref,
        delta_vis=delta_vis,
        include_initial_nodes=eff_include_initial,
    )


def solve_blind_xy_sep(
    input_data: dict[str, Any],
    cfg: ZDrivenXYConfig | None = None,
    *,
    k_ref: int | None = None,
    delta_vis: float | None = None,
    include_initial_nodes: bool | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Controlled 2D separation baseline (Blind-XY-Sep) under identical tau & shape guards.

    Uses polygon_layout.polygon_arrange.PlacementEnergy (C++17 64-direction support
    interval separation + rigid shape preservation) WITHOUT any Z-layer diagnostics,
    clamped strictly to the same bounded displacement ball tau and local shape guards,
    followed by the identical Z-layering + Adaptive Z-Spacing backend on delta_vis(K_ref).
    """
    started_at = time.perf_counter()
    config = cfg or ZDrivenXYConfig()

    init_overlaps = extract_overlaps_strtree(input_data)
    init_problem = prepare_problem(input_data, reg=config.reg, overlaps=init_overlaps)
    if k_ref is None:
        k_ref = int(initial_coloring(init_problem, "dsatur").max()) + 1 if init_problem.n > 0 else 1
    if delta_vis is None:
        delta_vis = canonical_z_step(k_ref)

    init_edge_sets = [frozenset(e.get("nodes", ())) for e in input_data.get("hyperedges", ())]
    init_w0 = sum(1 for a, b in init_overlaps if init_edge_sets[a].isdisjoint(init_edge_sets[b]))
    init_omega = len(clique_witness(init_problem.adjacency, max(1, k_ref))) if init_problem.n > 0 else 0

    ws = BoundedXYWorkspace(input_data, config)
    blind_backend = "none"
    blind_steps_accepted = 0
    blind_elapsed = 0.0

    if config.tau > 0.0 and ws.n_valid_faces >= 2 and init_w0 > 0:
        b_t0 = time.perf_counter()
        # Run C++17 PlacementEnergy 64-direction separation under exact bounded displacement box & L2 ball.
        cpp_used = False
        if not ws.frozen_nodes:
            from polygon_layout.polygon_arrange import PlacementEnergy
            from solve_polygon_layout import PolygonProblem

            poly_prob = PolygonProblem(input_data)
            unit = float(poly_prob.unit) if poly_prob.unit > 0 else 1.0
            origin = np.asarray(poly_prob.origin, dtype=np.float64)
            ref_norm = (ws.ref_xy - origin) / unit
            box_rad = float(ws.tau_abs) / unit
            bounds = [
                (float(ref_norm[i, c]) - box_rad, float(ref_norm[i, c]) + box_rad)
                for i in range(ws.n_nodes)
                for c in range(2)
            ]
            energy = PlacementEnergy(poly_prob, ref_norm, directions=64, shape_tolerance=0.15)
            try:
                best_xy = ws.cur_xy.copy()
                best_w0_area = _compute_w0_overlap_area(ws, best_xy)
                shape_weights = (200.0, 80.0) if int(config.blind_rounds) >= 2 else (200.0,)
                eff_iters = (
                    min(int(config.blind_iterations), 25)
                    if ws.n_valid_faces >= 500
                    else int(config.blind_iterations)
                )
                for _r in range(int(config.blind_rounds)):
                    sw = shape_weights[min(_r, len(shape_weights) - 1)]
                    x0 = ((best_xy - origin) / unit).ravel()
                    # Scale objective & gradient so L-BFGS-B's initial unit step does not overshoot
                    # the steep C++ shape_limit_penalty barrier on non-regularized input polygons.
                    _, g0 = energy.evaluate(x0, shape_weight=sw, shared_weight=0.0, margin=0.01)
                    gmax = float(np.abs(g0).max()) if len(g0) else 0.0
                    gscale = 1.0 / max(1.0, gmax * 200.0)

                    def _scaled_eval(y: np.ndarray, w: float = sw, sc: float = gscale) -> tuple[float, np.ndarray]:
                        v, g = energy.evaluate(y, shape_weight=w, shared_weight=0.0, margin=0.01)
                        return float(v) * sc, g * sc

                    res = minimize(
                        _scaled_eval,
                        x0,
                        jac=True,
                        method="L-BFGS-B",
                        bounds=bounds,
                        options={"maxiter": eff_iters, "maxls": 40, "ftol": 1e-13, "gtol": 1e-13},
                    )
                    prop_xy = res.x.reshape(-1, 2) * unit + origin
                    # Project onto exact bounded L2 displacement ball ||p - p^(0)|| <= tau * S_ref.
                    for alpha in (1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125, 0.015625):
                        cand_xy = best_xy + alpha * (prop_xy - best_xy)
                        cand_xy = np.vstack([ws.project_point(i, cand_xy[i]) for i in range(ws.n_nodes)])
                        cand_data = _data_with_xy(input_data, cand_xy)
                        mm = evaluate_mental_map(
                            input_data,
                            cand_data,
                            k_nn=10,
                            tau_limit=config.tau,
                            area_bounds=(config.area_ratio_min, config.area_ratio_max),
                            max_ind_reg_increase=config.max_ind_reg_increase,
                            max_mean_reg_increase=config.max_mean_reg_increase,
                            max_hull_deficit_increase=config.max_hull_deficit_increase,
                            min_dist_rel_floor=config.min_dist_rel_floor,
                            min_dist_abs_ratio=config.min_dist_abs_ratio,
                        )
                        if not mm["all_guards_passed"]:
                            continue
                        cand_area = _compute_w0_overlap_area(ws, cand_xy)
                        if cand_area < best_w0_area - 1e-12:
                            best_xy = cand_xy
                            best_w0_area = cand_area
                            blind_steps_accepted += 1
                            break
                ws.restore_state(best_xy)
                cpp_used = True
                blind_backend = "cpp_placement_energy_64dir"
            finally:
                energy.close()

        # If C++17 global step made no accepted progress (or frozen nodes exist), run blind uniform W0 separation.
        if (not cpp_used) or blind_steps_accepted == 0:
            rng = random.Random(int(config.seed) + 777)
            w0_pairs = [
                (a, b) for a, b in init_overlaps
                if ws.face_valid_init[a] and ws.face_valid_init[b] and ws.edge_node_sets[a].isdisjoint(ws.edge_node_sets[b])
            ]
            rng.shuffle(w0_pairs)
            limit = min(len(w0_pairs), int(config.max_clique_pairs_per_round) * max(1, int(config.t_alt)))
            for ea, eb in w0_pairs[:limit]:
                pa, pb = ws.cur_polys[ea], ws.cur_polys[eb]
                if pa is None or pb is None or not pa.intersects(pb):
                    continue
                u_ab, d_sep, _ = _estimate_separation_vector(pa, pb, ws.s_ref)
                step_mag = min(max(d_sep * 0.55, 0.005 * ws.s_ref), ws.tau_abs)
                ring_a = ws.face_rings[ea]
                ring_b = ws.face_rings[eb]
                if ring_a is None or ring_b is None:
                    continue
                prop: dict[int, np.ndarray] = {}
                for v in set(ring_a.tolist()):
                    if int(v) not in ws.frozen_nodes:
                        prop[int(v)] = u_ab * (step_mag / math.sqrt(ws.node_degrees[int(v)]))
                for v in set(ring_b.tolist()):
                    if int(v) not in ws.frozen_nodes:
                        prop[int(v)] = -u_ab * (step_mag / math.sqrt(ws.node_degrees[int(v)]))
                if prop:
                    ok, _, _ = ws.try_line_search_move(
                        prop,
                        step_fractions=(1.0, 0.5, 0.25),
                        target_clq_pairs=((ea, eb),),
                        enable_one_ring_absorption=False,
                    )
                    if ok:
                        blind_steps_accepted += 1
            blind_backend = (
                "cpp_64dir_plus_blind_uniform_fallback" if cpp_used else "blind_uniform_w0_separation"
            )
        blind_elapsed = time.perf_counter() - b_t0

    sep_data = ws.export_data()
    z_res = optimize_z_for_coords(
        sep_data,
        delta_vis=delta_vis,
        cfg=config,
        budget=config.z_budget_final,
        seed=config.seed,
    )
    round_history = [
        {
            "round": 1,
            "stage": "blind_xy_sep",
            "blind_backend": blind_backend,
            "blind_steps_accepted": blind_steps_accepted,
            "blind_elapsed_seconds": blind_elapsed,
            "omega": z_res["omega"],
            "used_layers": z_res["used_layer_count"],
            "overlaps": len(z_res["overlaps"]),
            "mvar": z_res["vis"]["mvar"],
            "cvr80": z_res["vis"]["cvr80"],
            "sop50": z_res["vis"]["sop50"],
            "penetrations": z_res["vis"]["penetration_count"],
            "b_phys": z_res["vis"]["b_phys"],
        }
    ]
    eff_include_initial = (
        bool(config.include_initial_nodes) if include_initial_nodes is None else bool(include_initial_nodes)
    )
    return _finalize_with_adaptive_z_and_audit(
        input_data,
        z_res,
        k_ref=k_ref,
        delta_vis=delta_vis,
        cfg=config,
        round_history=round_history,
        started_at=started_at,
        method_tag="blind_xy_sep",
        include_initial_nodes=eff_include_initial,
        extra_meta={
            "blind_backend": blind_backend,
            "blind_steps_accepted": blind_steps_accepted,
            "initial_omega": int(init_omega),
            "initial_overlaps": len(init_overlaps),
            "initial_nonsharing_overlaps": int(init_w0),
        },
    )


def _data_with_xy(ref_data: dict[str, Any], xy: np.ndarray) -> dict[str, Any]:
    out = {
        "nodes": [
            {**n, "x": float(xy[i, 0]), "y": float(xy[i, 1])}
            for i, n in enumerate(ref_data.get("nodes", ()))
        ],
        "hyperedges": ref_data.get("hyperedges", ()),
    }
    return out


def _compute_w0_overlap_area(ws: BoundedXYWorkspace, xy: np.ndarray) -> float:
    polys: list[Polygon] = []
    eids: list[int] = []
    for e_idx in ws.valid_face_ids:
        ring = ws.face_rings[e_idx]
        assert ring is not None
        p = Polygon(xy[ring])
        if p.is_valid and not p.is_empty and p.area > ws.min_valid_area:
            polys.append(p)
            eids.append(e_idx)
    if len(polys) < 2:
        return 0.0
    left, right = STRtree(polys).query(polys, predicate="intersects")
    keep = left < right
    left, right = left[keep], right[keep]
    if not len(left):
        return 0.0
    w0_l: list[int] = []
    w0_r: list[int] = []
    for l_pos, r_pos in zip(left.tolist(), right.tolist(), strict=True):
        if ws.edge_node_sets[eids[l_pos]].isdisjoint(ws.edge_node_sets[eids[r_pos]]):
            w0_l.append(l_pos)
            w0_r.append(r_pos)
    if not w0_l:
        return 0.0
    shapes = np.asarray(polys, dtype=object)
    areas = shapely.area(shapely.intersection(shapes[np.asarray(w0_l, dtype=np.int64)], shapes[np.asarray(w0_r, dtype=np.int64)]))
    return float(np.sum(areas))
