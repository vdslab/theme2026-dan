#!/usr/bin/env python3
"""Cluster Detangler v2: Two-level shared-vertex unfolding & chord compaction.

Implements research_plan_revision.md (Rev. 3, 2026-12-17, §3.1):
  Step 1 (Two-Level Shared-Vertex Decomposition of G_sh):
    (a) Overlapping independent connected components -> distortion-free rigid
        translation + optimal rotation into void regions.
    (b) Dense single-component towers (e.g., Marseilles '13 unit-circle chord
        core, co-authorship LCCs) -> weighted shared-edge Louvain-style
        bottom-up community partitioning (size cap s_max) + bridge-vertex
        identification V_bridge.
  Step 2 (Void-Aware Community Layout):
    Uses the 16 x 16 density grid rho_grid / void cells V_void to compute
    low-dimensional community target centroids {t_c} balancing:
      - layer-pressure-weighted repulsion between non-sharing communities,
      - shared-bridge spring attraction (preventing bridge-face tearing),
      - void-cell attraction into under-utilized canvas regions,
      - fixed padded canvas D_pad & bounded displacement radius tau * S_ref.
  Step 3 (Co-Unfolding + Optimal Rotation + Chord Compaction + Safe Repair):
    Applies iterative community unfolding with optimal per-community rotation,
    Free-mode chord compaction kappa_comp in [0.65, 1.0] (strictly 1.0 in
    Bounded mode), weighted harmonic bridge-vertex placement, selective
    per-violation pullback repair, and full Triple Fairness verification.
    Returns both the verified unfolded layout and per-face target centroids
    (`face_targets`, `has_target`) for symmetry-breaking Phi_void in
    native/co_unfold_kernel.
"""

from __future__ import annotations

from collections import deque
import copy
from dataclasses import dataclass
import heapq
import math
import time
from typing import Any, Sequence

import numpy as np
from scipy.spatial import cKDTree
import shapely
from shapely import STRtree
from shapely.geometry import Polygon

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
    compute_layer_pressure_diagnostics,
    compute_padded_canvas,
    evaluate_triple_fairness,
    extract_face_rings,
    polygon_shape_descriptors,
)
from experiments.visnotes_visibility import AREA_TOLERANCE, canonical_z_step
from solve_layers_compact import clique_witness, extract_overlaps_strtree, initial_coloring
from solve_layers_tree import prepare_problem


@dataclass(frozen=True)
class ClusterDetanglerConfig:
    """Configuration for Cluster Detangler v2."""

    mode: str = "bounded"  # "bounded" or "free"
    tau: float | None = 0.25  # finite in bounded mode; None or inf in free mode
    pad_ratio: float = DEFAULT_PAD_RATIO
    grid_size: int = 16
    max_cliques: int = 128
    clique_slack: int = 2
    min_community_size: int = 4
    max_community_size: int = 20
    max_communities: int = 14
    layout_iterations: int = 70
    unfold_micro_steps: int = 4
    enable_per_community_polish: bool = True
    max_step3a_evals: int = 32
    max_step3b_evals: int = 155
    time_budget_seconds: float = 12.0
    free_chord_compaction_min: float = 0.65
    distorted_reg_threshold: float = DEFAULT_DISTORTED_REG_THRESHOLD
    seed: int = 0
    # Triple Fairness thresholds (kept in exact sync with evaluate_triple_fairness).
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

    def __post_init__(self) -> None:
        if self.mode not in ("bounded", "free"):
            raise ValueError(f"mode must be 'bounded' or 'free', got {self.mode!r}")
        if self.mode == "bounded":
            if self.tau is None or not math.isfinite(self.tau) or self.tau < 0.0:
                raise ValueError(f"bounded mode requires finite nonnegative tau, got {self.tau!r}")
        elif self.tau is not None and not math.isinf(self.tau):
            if not math.isfinite(self.tau) or self.tau < 0.0:
                raise ValueError(f"tau must be nonnegative, inf, or None, got {self.tau!r}")
        if not (0.50 <= self.free_chord_compaction_min <= 1.0):
            raise ValueError("free_chord_compaction_min must lie in [0.50, 1.0].")


def _fast_poly_desc(pts: np.ndarray) -> tuple[bool, Polygon | None, float, float, float]:
    """Fast descriptor without convex_hull: (valid_simple, poly, signed_area, area, reg_ratio)."""
    if len(pts) < 3:
        return False, None, 0.0, 0.0, float("inf")
    x = pts[:, 0]
    y = pts[:, 1]
    s_area = 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y))
    poly = Polygon(pts)
    if not poly.is_valid or poly.is_empty or poly.geom_type != "Polygon":
        return False, None, s_area, 0.0, float("inf")
    area = float(poly.area)
    if area <= 0.0:
        return False, None, s_area, 0.0, float("inf")
    perim = float(poly.length)
    n_v = len(pts)
    denom = 4.0 * n_v * math.tan(math.pi / n_v) * area
    reg_ratio = (perim * perim / denom) if denom > 0.0 else float("inf")
    return True, poly, s_area, area, float(reg_ratio)


class _FastFairnessChecker:
    """Cached Triple-Fairness geometry checker for rapid inner backtracking & repair."""

    def __init__(self, ref_data: dict[str, Any], cfg: ClusterDetanglerConfig) -> None:
        self.ref_data = ref_data
        self.cfg = cfg
        nodes = ref_data.get("nodes", ())
        edges = ref_data.get("hyperedges", ())
        self.n_nodes = len(nodes)
        self.n_edges = len(edges)
        self.node_ids = [n["id"] for n in nodes]
        self.node_idx = {nid: i for i, nid in enumerate(self.node_ids)}
        self.ref_xy = (
            np.asarray([(float(n["x"]), float(n["y"])) for n in nodes], dtype=np.float64)
            if self.n_nodes
            else np.zeros((0, 2), dtype=np.float64)
        )
        self.canvas = compute_padded_canvas(self.ref_xy, pad_ratio=cfg.pad_ratio)
        self.s_ref = self.canvas.s_ref
        self.min_valid_area = 1e-12 * (self.s_ref * self.s_ref)
        self.is_bounded = cfg.mode == "bounded" and cfg.tau is not None and math.isfinite(float(cfg.tau))
        self.tau_abs = (
            float(cfg.tau) * self.s_ref * (1.0 - 1e-9)
            if self.is_bounded and cfg.tau is not None
            else float("inf")
        )

        self.edge_node_sets: list[frozenset[int]] = [
            frozenset(self.node_idx[nid] for nid in e.get("nodes", ()) if nid in self.node_idx)
            for e in edges
        ]
        self.rings = extract_face_rings(ref_data, self.node_idx)

        self.valid_face_ids: list[int] = []
        self.face_pos_map: dict[int, int] = {}
        self.ref_areas_list: list[float] = []
        self.ref_sareas_list: list[float] = []
        self.ref_regs_list: list[float] = []
        self.frozen_nodes: set[int] = set()
        inc_faces: list[list[int]] = [[] for _ in range(self.n_nodes)]

        for e_idx, ring in enumerate(self.rings):
            if ring is None:
                continue
            ok, _, s_area, area, reg_r, _ = polygon_shape_descriptors(self.ref_xy[ring])
            if ok and area > self.min_valid_area:
                pos = len(self.valid_face_ids)
                self.face_pos_map[e_idx] = pos
                self.valid_face_ids.append(e_idx)
                self.ref_areas_list.append(area)
                self.ref_sareas_list.append(s_area)
                self.ref_regs_list.append(reg_r)
                for v in set(ring.tolist()):
                    inc_faces[int(v)].append(e_idx)
            else:
                self.frozen_nodes.update(int(v) for v in ring.tolist())

        self.node_incident_faces: tuple[tuple[int, ...], ...] = tuple(tuple(sorted(lst)) for lst in inc_faces)
        self.ref_areas = np.asarray(self.ref_areas_list, dtype=np.float64)
        self.ref_sareas = np.asarray(self.ref_sareas_list, dtype=np.float64)
        self.ref_regs = np.asarray(self.ref_regs_list, dtype=np.float64)
        self.ref_radii = np.sqrt(self.ref_areas / math.pi) if len(self.ref_areas) else np.zeros(0, dtype=np.float64)
        self.med_ref_radius = float(np.median(self.ref_radii)) if len(self.ref_radii) else 0.0
        self.total_ref_area = float(self.ref_areas.sum()) if len(self.ref_areas) else 0.0
        self.med_ref_area = float(np.median(self.ref_areas)) if len(self.ref_areas) else 0.0
        self.mean_ref_reg = float(self.ref_regs.mean()) if len(self.ref_regs) else 1.0

        r_min_abs = float(cfg.free_radius_abs_ratio) * self.s_ref
        if len(self.ref_radii):
            r_cap = np.minimum(self.ref_radii, float(cfg.free_radius_cap_mult) * self.med_ref_radius)
            self.free_r_floors = np.minimum(
                self.ref_radii,
                np.maximum(r_min_abs, float(cfg.free_radius_rel_floor) * r_cap),
            )
        else:
            self.free_r_floors = np.zeros(0, dtype=np.float64)

        if self.n_nodes >= 2:
            self.ref_dmin = cKDTree(self.ref_xy).query(self.ref_xy, k=2)[0][:, 1]
        else:
            self.ref_dmin = np.zeros(self.n_nodes, dtype=np.float64)
        abs_floor = float(cfg.min_dist_abs_ratio) * self.s_ref
        self.min_dist_floors = np.where(
            self.ref_dmin < abs_floor,
            float(cfg.min_dist_rel_floor) * self.ref_dmin,
            np.maximum(abs_floor, float(cfg.min_dist_rel_floor) * self.ref_dmin),
        )

    def project_xy(self, xy: np.ndarray) -> np.ndarray:
        """Project coordinates into D_pad, bounded tau ball, and freeze invalid-face vertices."""
        out = np.asarray(xy, dtype=np.float64).copy()
        if self.n_nodes == 0:
            return out
        # 1) Bounded displacement ball around P^(0).
        if self.is_bounded:
            if self.tau_abs <= 0.0:
                return self.ref_xy.copy()
            delta = out - self.ref_xy
            dist = np.linalg.norm(delta, axis=1)
            over = dist > self.tau_abs
            if np.any(over):
                scale = self.tau_abs / np.maximum(dist[over], 1e-18)
                out[over] = self.ref_xy[over] + delta[over] * scale[:, None]
        # 2) Clamp inside padded canvas D_pad (tiny inset avoids boundary rounding).
        eps = 1e-7 * self.s_ref
        out[:, 0] = np.clip(out[:, 0], self.canvas.xmin + eps, self.canvas.xmax - eps)
        out[:, 1] = np.clip(out[:, 1], self.canvas.ymin + eps, self.canvas.ymax - eps)
        # 3) Enforce span ratio <= max_span_ratio if needed.
        if self.n_nodes >= 2:
            span = float(max(np.ptp(out, axis=0)))
            max_span = float(self.cfg.max_span_ratio) * self.s_ref * (1.0 - 1e-7)
            if span > max_span and span > 0.0:
                center = 0.5 * (out.max(axis=0) + out.min(axis=0))
                out = center + (out - center) * (max_span / span)
                out[:, 0] = np.clip(out[:, 0], self.canvas.xmin + eps, self.canvas.xmax - eps)
                out[:, 1] = np.clip(out[:, 1], self.canvas.ymin + eps, self.canvas.ymax - eps)
        # 4) Strictly preserve frozen nodes.
        for v in self.frozen_nodes:
            out[v] = self.ref_xy[v]
        return out

    def check(
        self,
        xy: np.ndarray,
        *,
        base_chk: dict[str, Any] | None = None,
        moved_nodes: Sequence[int] | set[int] | None = None,
    ) -> dict[str, Any]:
        """Validate Invariants 1 & 2 (incrementally on moved_nodes when base_chk is given)."""
        if self.n_nodes == 0:
            return {
                "passed": True,
                "bad_topo_faces": [],
                "bad_area_faces": [],
                "bad_dist_nodes": [],
                "worst_reg_faces": [],
                "polys": [None] * self.n_edges,
                "cur_areas": np.zeros(0, dtype=np.float64),
                "cur_regs": np.zeros(0, dtype=np.float64),
            }
        if not np.all(np.isfinite(xy)):
            return {
                "passed": False,
                "bad_topo_faces": list(self.valid_face_ids),
                "bad_area_faces": [],
                "bad_dist_nodes": [],
                "worst_reg_faces": [],
                "polys": [None] * self.n_edges,
                "cur_areas": np.zeros(len(self.valid_face_ids), dtype=np.float64),
                "cur_regs": np.zeros(len(self.valid_face_ids), dtype=np.float64),
            }

        tol_c = 1e-9 * self.s_ref
        in_box = (
            (xy[:, 0] >= self.canvas.xmin - tol_c)
            & (xy[:, 0] <= self.canvas.xmax + tol_c)
            & (xy[:, 1] >= self.canvas.ymin - tol_c)
            & (xy[:, 1] <= self.canvas.ymax + tol_c)
        )
        canvas_ok = bool(np.all(in_box))
        span = float(max(np.ptp(xy, axis=0))) if self.n_nodes >= 2 else 0.0
        span_ok = bool(span / self.s_ref <= float(self.cfg.max_span_ratio) + 1e-9)

        disp_norm = np.linalg.norm(xy - self.ref_xy, axis=1) / self.s_ref
        tau_ok = True
        if self.is_bounded and self.cfg.tau is not None:
            tau_ok = bool(float(disp_norm.max()) <= float(self.cfg.tau) + 1e-9)

        frozen_ok = all(disp_norm[v] <= 1e-9 for v in self.frozen_nodes)

        moved_idx = np.flatnonzero(disp_norm > 1e-9)
        bad_dist_nodes: list[int] = []
        if self.n_nodes >= 2 and len(moved_idx) > 0:
            if len(moved_idx) <= 150 and self.n_nodes <= 4000:
                check_ids = moved_idx
                diff_m = xy[check_ids, None, :] - xy[None, :, :]
                d2 = diff_m[:, :, 0] ** 2 + diff_m[:, :, 1] ** 2
                d2[np.arange(len(check_ids)), check_ids] = np.inf
                dmin_vals = np.sqrt(d2.min(axis=1))
                bad_mask = dmin_vals + 1e-12 < self.min_dist_floors[check_ids]
                if np.any(bad_mask):
                    bad_dist_nodes = [int(check_ids[k]) for k in np.flatnonzero(bad_mask).tolist()]
            else:
                cur_dmin = cKDTree(xy).query(xy, k=2)[0][:, 1]
                bad_mask = cur_dmin[moved_idx] + 1e-12 < self.min_dist_floors[moved_idx]
                if np.any(bad_mask):
                    bad_dist_nodes = [int(moved_idx[k]) for k in np.flatnonzero(bad_mask).tolist()]

        b_lo, b_hi = float(self.cfg.bounded_area_bounds[0]), float(self.cfg.bounded_area_bounds[1])
        if base_chk is not None and moved_nodes is not None:
            polys = list(base_chk["polys"])
            cur_areas = base_chk["cur_areas"].copy()
            cur_regs = base_chk["cur_regs"].copy()
            affected_set: set[int] = set()
            for v in moved_nodes:
                affected_set.update(self.node_incident_faces[int(v)])
            faces_to_eval = [
                (self.face_pos_map[e_idx], e_idx)
                for e_idx in affected_set
                if e_idx in self.face_pos_map
            ]
            # Inherit unaffected faces' violation sets cleanly.
            bad_topo_faces = [e for e in base_chk["bad_topo_faces"] if e not in affected_set]
            bad_area_faces = [e for e in base_chk["bad_area_faces"] if e not in affected_set]
        else:
            polys = [None] * self.n_edges
            cur_areas = np.zeros(len(self.valid_face_ids), dtype=np.float64)
            cur_regs = np.zeros(len(self.valid_face_ids), dtype=np.float64)
            faces_to_eval = list(enumerate(self.valid_face_ids))
            bad_topo_faces = []
            bad_area_faces = []

        for pos, e_idx in faces_to_eval:
            ring = self.rings[e_idx]
            assert ring is not None
            ok, poly, c_sarea, c_area, c_reg = _fast_poly_desc(xy[ring])
            if not ok or poly is None or c_area <= self.min_valid_area:
                bad_topo_faces.append(e_idx)
                polys[e_idx] = None
                cur_areas[pos] = 0.0
                cur_regs[pos] = self.ref_regs[pos] * 2.0
                continue
            r_sarea = self.ref_sareas[pos]
            if (r_sarea > 0.0 and c_sarea <= 0.0) or (r_sarea < 0.0 and c_sarea >= 0.0):
                bad_topo_faces.append(e_idx)
                cur_regs[pos] = c_reg
                polys[e_idx] = poly
                cur_areas[pos] = c_area
                continue

            polys[e_idx] = poly
            cur_areas[pos] = c_area
            cur_regs[pos] = c_reg
            a_ratio = c_area / self.ref_areas[pos]
            if self.cfg.mode == "bounded":
                if a_ratio < b_lo - 1e-9 or a_ratio > b_hi + 1e-9:
                    bad_area_faces.append(e_idx)
            else:
                c_rad = math.sqrt(c_area / math.pi)
                if c_rad + 1e-12 < self.free_r_floors[pos] or a_ratio > float(self.cfg.free_area_max) + 1e-9:
                    bad_area_faces.append(e_idx)

        total_area_ratio = (float(cur_areas.sum()) / self.total_ref_area) if self.total_ref_area > 0.0 else 1.0
        med_area_ratio = (
            float(np.median(cur_areas)) / self.med_ref_area
            if (len(cur_areas) and self.med_ref_area > 0.0)
            else 1.0
        )
        mean_reg_after = float(cur_regs.mean()) if len(cur_regs) else 1.0

        if self.cfg.mode == "bounded":
            agg_ok = bool(
                total_area_ratio >= float(self.cfg.bounded_total_area_min) - 1e-9
                and med_area_ratio >= float(self.cfg.bounded_median_area_min) - 1e-9
            )
            reg_ok = True
        else:
            agg_ok = bool(med_area_ratio >= float(self.cfg.free_median_area_min) - 1e-9)
            reg_ok = bool(mean_reg_after <= self.mean_ref_reg * float(self.cfg.free_mean_reg_max_mult) + 1e-9)

        worst_reg_faces: list[int] = []
        if not reg_ok and len(cur_regs):
            reg_inc = cur_regs - self.ref_regs
            order = np.argsort(-reg_inc)
            reg_cap = min(len(order), max(32, len(order) // 4))
            worst_reg_faces = [
                self.valid_face_ids[int(p)] for p in order[:reg_cap] if reg_inc[p] > 0.0
            ]

        passed = bool(
            canvas_ok
            and span_ok
            and tau_ok
            and frozen_ok
            and not bad_dist_nodes
            and not bad_topo_faces
            and not bad_area_faces
            and agg_ok
            and reg_ok
        )
        return {
            "passed": passed,
            "bad_topo_faces": bad_topo_faces,
            "bad_area_faces": bad_area_faces,
            "bad_dist_nodes": bad_dist_nodes,
            "worst_reg_faces": worst_reg_faces,
            "agg_ok": agg_ok,
            "reg_ok": reg_ok,
            "total_area_ratio": total_area_ratio,
            "med_area_ratio": med_area_ratio,
            "mean_reg_after": mean_reg_after,
            "polys": polys,
            "cur_areas": cur_areas,
            "cur_regs": cur_regs,
        }


def _pair_weight_for_obj(
    checker: _FastFairnessChecker,
    ea: int,
    eb: int,
    face_pressure: np.ndarray,
) -> tuple[float, bool]:
    shared = len(checker.edge_node_sets[ea] & checker.edge_node_sets[eb])
    pi_sum = float(face_pressure[ea] + face_pressure[eb])
    if shared == 0:
        return 1.0 + 3.0 * pi_sum, True
    if shared <= 2:
        return 0.15 * pi_sum, False
    return 0.0, False


def _evaluate_overlap_objective(
    checker: _FastFairnessChecker,
    polys: Sequence[Polygon | None],
    face_pressure: np.ndarray,
    *,
    prev_obj: dict[str, Any] | None = None,
    affected_faces: set[int] | None = None,
) -> dict[str, Any]:
    """Compute omega(C), weighted overlap sum, total overlaps, and W0 overlaps.

    When `prev_obj` and a small `affected_faces` set are provided, updates only pairs
    incident to `affected_faces` via AABB prefiltering and skips `clique_witness` when
    weighted overlap worsened beyond the acceptance margin.
    """
    valid_polys: list[Polygon] = []
    valid_eids: list[int] = []
    for e_idx in checker.valid_face_ids:
        p = polys[e_idx]
        if p is not None and not p.is_empty:
            valid_polys.append(p)
            valid_eids.append(e_idx)

    n_valid = len(valid_polys)
    if n_valid < 2:
        return {
            "omega": 1 if n_valid == 1 else 0,
            "weighted_overlap": 0.0,
            "total_overlaps": 0,
            "w0_overlaps": 0,
            "overlaps": [],
            "pair_weighted": {},
            "pair_w0": set(),
        }

    if (
        prev_obj is not None
        and affected_faces is not None
        and "pair_weighted" in prev_obj
        and 0 < len(affected_faces) < max(4, n_valid // 2)
    ):
        # Incremental update: retain unaffected pairs from prev_obj verbatim.
        aff_set = affected_faces
        old_pw: dict[tuple[int, int], float] = prev_obj["pair_weighted"]
        old_w0: set[tuple[int, int]] = prev_obj["pair_w0"]
        pair_weighted: dict[tuple[int, int], float] = {}
        pair_w0: set[tuple[int, int]] = set()
        weighted_sum = 0.0
        for key, wv in old_pw.items():
            if key[0] not in aff_set and key[1] not in aff_set:
                pair_weighted[key] = wv
                weighted_sum += wv
                if key in old_w0:
                    pair_w0.add(key)

        # Query only affected faces against all valid faces using fast vectorized AABBs.
        bboxes = np.array([p.bounds for p in valid_polys], dtype=np.float64)
        aff_pos = [pos for pos, eid in enumerate(valid_eids) if eid in aff_set]
        cand_l: list[int] = []
        cand_r: list[int] = []
        seen_c: set[tuple[int, int]] = set()
        for a_p in aff_pos:
            bx0, by0, bx1, by1 = bboxes[a_p]
            hit = (
                (bboxes[:, 0] <= bx1)
                & (bboxes[:, 2] >= bx0)
                & (bboxes[:, 1] <= by1)
                & (bboxes[:, 3] >= by0)
            )
            for nb_p in np.flatnonzero(hit).tolist():
                if nb_p == a_p:
                    continue
                k_p = (a_p, nb_p) if a_p < nb_p else (nb_p, a_p)
                if k_p not in seen_c:
                    seen_c.add(k_p)
                    cand_l.append(k_p[0])
                    cand_r.append(k_p[1])

        if cand_l:
            shapes = np.asarray(valid_polys, dtype=object)
            cl = np.asarray(cand_l, dtype=np.int64)
            cr = np.asarray(cand_r, dtype=np.int64)
            ihit = shapely.intersects(shapes[cl], shapes[cr])
            if np.any(ihit):
                cl_h = cl[ihit]
                cr_h = cr[ihit]
                areas = shapely.area(shapely.intersection(shapes[cl_h], shapes[cr_h]))
                for l_pos, r_pos, area_val in zip(cl_h.tolist(), cr_h.tolist(), areas.tolist(), strict=True):
                    if area_val <= AREA_TOLERANCE:
                        continue
                    ea = valid_eids[l_pos]
                    eb = valid_eids[r_pos]
                    key = (ea, eb) if ea < eb else (eb, ea)
                    w_pair, is_w0 = _pair_weight_for_obj(checker, ea, eb, face_pressure)
                    wv = w_pair * float(area_val)
                    pair_weighted[key] = wv
                    weighted_sum += wv
                    if is_w0:
                        pair_w0.add(key)

        w0_count = len(pair_w0)
        # Fast rejection: if weighted_overlap worsened > +15%, even an omega decrease would be rejected.
        if weighted_sum > prev_obj["weighted_overlap"] * 1.15 + 1e-12:
            return {
                "omega": int(prev_obj["omega"]) + 1,
                "weighted_overlap": float(weighted_sum),
                "total_overlaps": len(pair_weighted),
                "w0_overlaps": int(w0_count),
                "overlaps": list(pair_weighted.keys()),
                "pair_weighted": pair_weighted,
                "pair_w0": pair_w0,
            }

        overlaps = list(pair_weighted.keys())
        adj: list[set[int]] = [set() for _ in range(checker.n_edges)]
        for ea, eb in overlaps:
            adj[ea].add(eb)
            adj[eb].add(ea)
        omega = len(clique_witness(adj, max(1, n_valid))) if overlaps else 1
        return {
            "omega": int(omega),
            "weighted_overlap": float(weighted_sum),
            "total_overlaps": len(overlaps),
            "w0_overlaps": int(w0_count),
            "overlaps": overlaps,
            "pair_weighted": pair_weighted,
            "pair_w0": pair_w0,
        }

    left, right = STRtree(valid_polys).query(valid_polys, predicate="intersects")
    keep = left < right
    left, right = left[keep], right[keep]
    if not len(left):
        return {
            "omega": 1,
            "weighted_overlap": 0.0,
            "total_overlaps": 0,
            "w0_overlaps": 0,
            "overlaps": [],
            "pair_weighted": {},
            "pair_w0": set(),
        }

    shapes = np.asarray(valid_polys, dtype=object)
    areas = shapely.area(shapely.intersection(shapes[left], shapes[right]))

    adj = [set() for _ in range(checker.n_edges)]
    overlaps = []
    pair_weighted = {}
    pair_w0 = set()
    weighted_sum = 0.0

    for l_pos, r_pos, area_val in zip(left.tolist(), right.tolist(), areas.tolist(), strict=True):
        if area_val <= AREA_TOLERANCE:
            continue
        ea = valid_eids[l_pos]
        eb = valid_eids[r_pos]
        key = (ea, eb) if ea < eb else (eb, ea)
        overlaps.append(key)
        adj[ea].add(eb)
        adj[eb].add(ea)
        w_pair, is_w0 = _pair_weight_for_obj(checker, ea, eb, face_pressure)
        wv = w_pair * float(area_val)
        pair_weighted[key] = wv
        weighted_sum += wv
        if is_w0:
            pair_w0.add(key)

    omega = len(clique_witness(adj, max(1, n_valid))) if overlaps else 1
    return {
        "omega": int(omega),
        "weighted_overlap": float(weighted_sum),
        "total_overlaps": len(overlaps),
        "w0_overlaps": len(pair_w0),
        "overlaps": overlaps,
        "pair_weighted": pair_weighted,
        "pair_w0": pair_w0,
    }


def _is_better_objective(before: dict[str, Any], after: dict[str, Any]) -> bool:
    """Acceptance predicate (§3.1 Step 3): strict decrease in omega(C) or weighted high-pressure overlap."""
    if after["omega"] < before["omega"]:
        return after["weighted_overlap"] <= before["weighted_overlap"] * 1.15 + 1e-12
    if after["omega"] == before["omega"]:
        if after["weighted_overlap"] < before["weighted_overlap"] * (1.0 - 1e-4) - 1e-12:
            return True
        if (
            after["w0_overlaps"] < before["w0_overlaps"]
            and after["weighted_overlap"] <= before["weighted_overlap"] + 1e-12
        ):
            return True
    return False


def _shared_vertex_components_with_nodes(
    checker: _FastFairnessChecker,
) -> list[dict[str, Any]]:
    """Decompose all hyperedges into connected components of the shared-vertex graph G_sh."""
    n_edges = checker.n_edges
    node_to_edges: dict[int, list[int]] = {}
    for e_idx in range(n_edges):
        for v in checker.edge_node_sets[e_idx]:
            node_to_edges.setdefault(v, []).append(e_idx)

    adj: list[set[int]] = [set() for _ in range(n_edges)]
    for inc in node_to_edges.values():
        if len(inc) < 2:
            continue
        for i_pos in range(len(inc)):
            ea = inc[i_pos]
            for j_pos in range(i_pos + 1, len(inc)):
                eb = inc[j_pos]
                adj[ea].add(eb)
                adj[eb].add(ea)

    visited = [False] * n_edges
    comps: list[dict[str, Any]] = []
    for start in range(n_edges):
        if visited[start] or not checker.edge_node_sets[start]:
            continue
        q = deque([start])
        visited[start] = True
        e_list: list[int] = []
        v_set: set[int] = set()
        while q:
            u = q.popleft()
            e_list.append(u)
            v_set.update(checker.edge_node_sets[u])
            for nb in adj[u]:
                if not visited[nb]:
                    visited[nb] = True
                    q.append(nb)
        e_list.sort()
        v_list = sorted(v_set)
        valid_e = [e for e in e_list if e in checker.face_pos_map]
        comps.append({
            "edges": e_list,
            "valid_faces": valid_e,
            "nodes": v_list,
            "has_frozen": any(v in checker.frozen_nodes for v in v_list),
        })
    comps.sort(key=lambda c: (-len(c["valid_faces"]), -len(c["nodes"]), c["edges"][0]))
    return comps


def _partition_component_communities(
    comp_nodes: Sequence[int],
    comp_edges: Sequence[int],
    checker: _FastFairnessChecker,
    cur_xy: np.ndarray,
    *,
    min_size: int = 4,
    max_size: int = 20,
    max_communities: int = 14,
) -> list[list[int]]:
    """Weighted Louvain-style bottom-up shared-hyperedge community partitioning with size cap."""
    nodes = list(comp_nodes)
    n_c = len(nodes)
    if n_c <= max(2, min_size):
        return [nodes]

    local_idx = {v: i for i, v in enumerate(nodes)}
    # Build weighted shared-hyperedge vertex graph G_V.
    nbr_w: list[dict[int, float]] = [{} for _ in range(n_c)]
    for e_idx in comp_edges:
        verts = [local_idx[v] for v in checker.edge_node_sets[e_idx] if v in local_idx]
        m = len(verts)
        if m < 2:
            continue
        # Stronger cohesion weight for tight small hyperedges (triangles/quads).
        w_edge = (1.5 if m <= 3 else 1.0) / float(m - 1)
        for i_pos in range(m):
            u = verts[i_pos]
            for j_pos in range(i_pos + 1, m):
                w = verts[j_pos]
                nbr_w[u][w] = nbr_w[u].get(w, 0.0) + w_edge
                nbr_w[w][u] = nbr_w[w].get(u, 0.0) + w_edge

    k_deg = np.array([sum(d.values()) for d in nbr_w], dtype=np.float64)
    two_m = float(k_deg.sum())
    if two_m <= 1e-12:
        return [nodes]

    target_k = max(2, min(int(max_communities), int(math.ceil(n_c / max(float(min_size), 7.0)))))
    eff_max_size = max(int(min_size) + 1, min(int(max_size), int(math.ceil(1.35 * n_c / target_k))))

    comm = list(range(n_c))
    comm_size: dict[int, int] = {i: 1 for i in range(n_c)}
    comm_tot: dict[int, float] = {i: float(k_deg[i]) for i in range(n_c)}

    # Phase 1: Greedy modularity local moves with size cap.
    order = sorted(range(n_c), key=lambda i: (-k_deg[i], i))
    for _pass in range(12):
        moved = False
        for u in order:
            c_old = comm[u]
            k_u = float(k_deg[u])
            if k_u <= 0.0:
                continue
            comm_weights: dict[int, float] = {}
            for nb, w_uw in nbr_w[u].items():
                c_nb = comm[nb]
                comm_weights[c_nb] = comm_weights.get(c_nb, 0.0) + w_uw

            # Remove u from c_old.
            comm_size[c_old] -= 1
            comm_tot[c_old] -= k_u
            w_old = comm_weights.get(c_old, 0.0)
            best_c = c_old
            best_gain = 0.0
            for c_cand, w_cand in comm_weights.items():
                if c_cand == c_old:
                    continue
                if comm_size.get(c_cand, 0) >= eff_max_size:
                    continue
                gain = (w_cand - w_old) - (k_u * (comm_tot.get(c_cand, 0.0) - comm_tot[c_old])) / two_m
                if gain > best_gain + 1e-12:
                    best_gain = gain
                    best_c = c_cand
            comm[u] = best_c
            comm_size[best_c] = comm_size.get(best_c, 0) + 1
            comm_tot[best_c] = comm_tot.get(best_c, 0.0) + k_u
            if best_c != c_old:
                moved = True
        if not moved:
            break

    comm_nodes: dict[int, list[int]] = {}
    for u, cid in enumerate(comm):
        comm_nodes.setdefault(cid, []).append(u)
    # Build sparse inter-community adjacency weights in O(E) so Phase 2 & 3 scale to |V| >= 3000.
    comm_adj: dict[int, dict[int, float]] = {cid: {} for cid in comm_nodes}
    for u in range(n_c):
        cu = comm[u]
        for nb, w_uw in nbr_w[u].items():
            if nb <= u:
                continue
            cv = comm[nb]
            if cu == cv:
                continue
            comm_adj[cu][cv] = comm_adj[cu].get(cv, 0.0) + w_uw
            comm_adj[cv][cu] = comm_adj[cv].get(cu, 0.0) + w_uw

    def _merge_comms(dst: int, src: int) -> None:
        comm_nodes[dst].extend(comm_nodes.pop(src))
        src_nbrs = comm_adj.pop(src, {})
        dst_nbrs = comm_adj[dst]
        dst_nbrs.pop(src, None)
        for nb, w_s in src_nbrs.items():
            if nb == dst:
                continue
            nb_dict = comm_adj.get(nb)
            if nb_dict is None:
                continue
            nb_dict.pop(src, None)
            new_w = dst_nbrs.get(nb, 0.0) + w_s
            dst_nbrs[nb] = new_w
            nb_dict[dst] = new_w

    # Phase 2: Merge tiny communities (< min_size) into strongest neighboring community in O(E_comm).
    max_merge_size = int(eff_max_size * 1.4)
    unmergeable: set[int] = set()
    while len(comm_nodes) > 2:
        small_cid: int | None = None
        small_len = min_size
        for cid, members in comm_nodes.items():
            if cid in unmergeable:
                continue
            ml = len(members)
            if ml < small_len or (ml == small_len and (small_cid is None or cid < small_cid)):
                small_len = ml
                small_cid = cid
        if small_cid is None or small_len >= min_size:
            break
        best_nb: int | None = None
        best_w = 0.0
        for nb, w_link in comm_adj.get(small_cid, {}).items():
            if len(comm_nodes[nb]) + small_len > max_merge_size:
                continue
            if w_link > best_w or (w_link == best_w and best_nb is not None and nb < best_nb):
                best_w = w_link
                best_nb = nb
        if best_nb is not None and best_w > 0.0:
            _merge_comms(best_nb, small_cid)
            unmergeable.discard(best_nb)
        else:
            unmergeable.add(small_cid)

    # Phase 3: If too many communities remain (> max_communities), greedily merge highest-link pairs
    # using a sparse max-heap in O(E_comm log G) instead of O(G^3 * deg).
    if len(comm_nodes) > int(max_communities):
        heap: list[tuple[float, int, int]] = []
        for c1, nbrs in comm_adj.items():
            s1 = len(comm_nodes[c1])
            for c2, w_link in nbrs.items():
                if c1 < c2 and w_link > 0.0:
                    sc = w_link / float(s1 * len(comm_nodes[c2]))
                    heapq.heappush(heap, (-sc, c1, c2))

        while len(comm_nodes) > int(max_communities):
            merged_pair = False
            while heap:
                neg_sc, c1, c2 = heapq.heappop(heap)
                if c1 not in comm_nodes or c2 not in comm_nodes:
                    continue
                cur_w = comm_adj[c1].get(c2, 0.0)
                if cur_w <= 0.0:
                    continue
                cur_sc = cur_w / float(len(comm_nodes[c1]) * len(comm_nodes[c2]))
                if abs(-neg_sc - cur_sc) > 1e-12:
                    heapq.heappush(heap, (-cur_sc, c1, c2))
                    continue
                dst, src = (c1, c2) if c1 < c2 else (c2, c1)
                _merge_comms(dst, src)
                s_dst = len(comm_nodes[dst])
                for nb, w_nb in comm_adj[dst].items():
                    if w_nb > 0.0:
                        a, b = (dst, nb) if dst < nb else (nb, dst)
                        sc_nb = w_nb / float(s_dst * len(comm_nodes[nb]))
                        heapq.heappush(heap, (-sc_nb, a, b))
                merged_pair = True
                break
            if not merged_pair:
                # Disconnected residual groups: merge the two smallest remaining communities.
                by_size = sorted(comm_nodes.keys(), key=lambda cid: (len(comm_nodes[cid]), cid))
                if len(by_size) < 2:
                    break
                dst, src = (by_size[0], by_size[1]) if by_size[0] < by_size[1] else (by_size[1], by_size[0])
                _merge_comms(dst, src)

    groups: list[list[int]] = [sorted(members) for members in comm_nodes.values() if members]
    groups.sort(key=lambda g: (-len(g), g[0]))

    # Phase 4: If a single oversized group remains, split angularly around its centroid to enable unfolding.
    final_groups: list[list[int]] = []
    for g in groups:
        if len(g) > max(eff_max_size + 4, int(max_size * 1.3)) and len(groups) < int(max_communities):
            pts = cur_xy[[nodes[u] for u in g]]
            ctr = pts.mean(axis=0)
            angles = np.arctan2(pts[:, 1] - ctr[1], pts[:, 0] - ctr[0])
            sorted_g = [g[int(i)] for i in np.argsort(angles)]
            n_splits = max(2, min(int(max_communities) - len(final_groups), int(math.ceil(len(g) / max(1, eff_max_size)))))
            chunks = np.array_split(sorted_g, n_splits)
            for ch in chunks:
                if len(ch):
                    final_groups.append([int(u) for u in ch.tolist()])
        else:
            final_groups.append(g)

    out_comms = [sorted(nodes[u] for u in g) for g in final_groups if g]
    out_comms.sort(key=lambda c: (-len(c), c[0]))
    return out_comms


def _rotate_points_2d(pts: np.ndarray, center: np.ndarray, angle_rad: float) -> np.ndarray:
    if abs(angle_rad) <= 1e-12:
        return pts.copy()
    c = math.cos(angle_rad)
    s = math.sin(angle_rad)
    rel = pts - center
    rot = np.empty_like(rel)
    rot[:, 0] = c * rel[:, 0] - s * rel[:, 1]
    rot[:, 1] = s * rel[:, 0] + c * rel[:, 1]
    return center + rot


def _compute_void_aware_targets(
    centers: np.ndarray,
    radii: np.ndarray,
    pressures: np.ndarray,
    shared_weights: np.ndarray,
    canvas: CanvasBox,
    void_cells: Sequence[dict[str, Any]],
    *,
    is_bounded: bool,
    tau_abs: float,
    movable_mask: np.ndarray,
    layout_iterations: int = 70,
) -> np.ndarray:
    """Compute void-aware low-dimensional community target centroids {t_c} (§3.1 Step 2)."""
    n_c = len(centers)
    if n_c == 0:
        return np.zeros((0, 2), dtype=np.float64)
    targets = centers.copy()
    s_ref = canvas.s_ref

    # Safe inner canvas box leaving margin for community footprint.
    def _clamp_target(idx: int, pt: np.ndarray) -> np.ndarray:
        out = pt.copy()
        if is_bounded and math.isfinite(tau_abs):
            lim = 0.90 * tau_abs
            d = out - centers[idx]
            dn = float(np.hypot(d[0], d[1]))
            if dn > lim and dn > 0.0:
                out = centers[idx] + d * (lim / dn)
        margin_x = min(0.28 * canvas.width, max(0.03 * s_ref, 0.55 * float(radii[idx])))
        margin_y = min(0.28 * canvas.height, max(0.03 * s_ref, 0.55 * float(radii[idx])))
        out[0] = float(np.clip(out[0], canvas.xmin + margin_x, canvas.xmax - margin_x))
        out[1] = float(np.clip(out[1], canvas.ymin + margin_y, canvas.ymax - margin_y))
        return out

    # Step 2a: Pressure-priority initial void-cell assignment.
    void_pts = (
        np.asarray([(vc["x"], vc["y"]) for vc in void_cells], dtype=np.float64)
        if void_cells
        else np.zeros((0, 2), dtype=np.float64)
    )
    void_dens = (
        np.asarray([vc["density"] for vc in void_cells], dtype=np.float64)
        if void_cells
        else np.zeros(0, dtype=np.float64)
    )
    movable_indices = [i for i in range(n_c) if bool(movable_mask[i])]
    movable_indices.sort(key=lambda i: (-float(pressures[i]), -float(radii[i]), i))

    assigned: list[int] = [i for i in range(n_c) if not bool(movable_mask[i])]
    mean_center = centers[movable_indices].mean(axis=0) if movable_indices else centers.mean(axis=0)

    if len(void_pts) > 0 and len(movable_indices) > 0:
        for rank, c_idx in enumerate(movable_indices):
            c0 = centers[c_idx]
            rad_c = float(radii[c_idx])
            if rank == 0 and len(movable_indices) >= 2:
                # Keep the single anchor highest-pressure cluster near its original / nearest low-density slot.
                cand_pts = void_pts
                d0 = np.linalg.norm(cand_pts - c0, axis=1)
                if is_bounded and math.isfinite(tau_abs):
                    valid_v = d0 <= 0.85 * tau_abs
                    if np.any(valid_v):
                        sub_idx = np.flatnonzero(valid_v)
                        best_local = sub_idx[int(np.argmin(void_dens[sub_idx] + 0.35 * d0[sub_idx] / s_ref))]
                        targets[c_idx] = _clamp_target(c_idx, void_pts[best_local])
                assigned.append(c_idx)
                continue

            # Filter void candidates reachable within tau (for Bounded) or full canvas (for Free).
            d_from_c0 = np.linalg.norm(void_pts - c0, axis=1)
            if is_bounded and math.isfinite(tau_abs):
                reach = d_from_c0 <= 0.92 * tau_abs
                cand_idx = np.flatnonzero(reach)
            else:
                cand_idx = np.arange(len(void_pts), dtype=np.int64)

            if len(cand_idx) == 0:
                # Fallback: push radially outward from movable centroid toward canvas center.
                out_dir = c0 - mean_center
                on = float(np.hypot(out_dir[0], out_dir[1]))
                if on <= 1e-12 * s_ref:
                    ang = 2.0 * math.pi * rank / max(1, len(movable_indices))
                    out_dir = np.array([math.cos(ang), math.sin(ang)], dtype=np.float64)
                else:
                    out_dir = out_dir / on
                step = min(0.75 * tau_abs, 0.25 * s_ref) if is_bounded else 0.25 * s_ref
                targets[c_idx] = _clamp_target(c_idx, c0 + out_dir * step)
                assigned.append(c_idx)
                continue

            c_pts = void_pts[cand_idx]
            c_dens = void_dens[cand_idx]

            # Distance to already-assigned targets (want large separation from non-sharing clusters).
            if assigned:
                asg_pts = targets[assigned]
                dmat = np.linalg.norm(c_pts[:, None, :] - asg_pts[None, :, :], axis=2)
                min_sep = dmat.min(axis=1) / s_ref
                # Shared-bridge proximity preference (keep strongly bridged clusters within reach).
                sh_w = np.array([float(shared_weights[c_idx, j]) for j in assigned], dtype=np.float64)
                if np.any(sh_w > 0.0):
                    w_sum = float(sh_w.sum())
                    bridge_anchor = (sh_w[:, None] * asg_pts).sum(axis=0) / w_sum
                    d_bridge = np.linalg.norm(c_pts - bridge_anchor, axis=1) / s_ref
                    ideal_sep = min(0.32, max(0.08, 1.35 * rad_c / s_ref))
                    bridge_pen = np.abs(d_bridge - ideal_sep)
                else:
                    bridge_pen = np.zeros(len(cand_idx), dtype=np.float64)
            else:
                min_sep = np.zeros(len(cand_idx), dtype=np.float64)
                bridge_pen = np.zeros(len(cand_idx), dtype=np.float64)

            # Mild preference for spreading outward into empty space without chaotic inversions.
            c_dist0 = d_from_c0[cand_idx] / s_ref
            score = (
                1.40 * min_sep
                - 1.10 * c_dens
                - 0.65 * bridge_pen
                - (0.15 if not is_bounded else 0.25) * c_dist0
            )
            best_pos = int(np.argmax(score))
            targets[c_idx] = _clamp_target(c_idx, c_pts[best_pos])
            assigned.append(c_idx)

    # Step 2b: Low-dimensional 4-force equilibrium relaxation (pressure repulsion + bridge spring + void + box).
    if len(movable_indices) >= 2 and layout_iterations > 0:
        init_dists = np.linalg.norm(centers[:, None, :] - centers[None, :, :], axis=2)
        step_size = 0.04 * s_ref
        for it in range(int(layout_iterations)):
            decay = 1.0 - 0.65 * (it / max(1, int(layout_iterations)))
            forces = np.zeros_like(targets)
            for i in movable_indices:
                for j in range(n_c):
                    if i == j:
                        continue
                    diff = targets[i] - targets[j]
                    dist = float(np.hypot(diff[0], diff[1]))
                    if dist <= 1e-12 * s_ref:
                        ang = 2.0 * math.pi * ((i * 7 + j * 13) % 31) / 31.0
                        u = np.array([math.cos(ang), math.sin(ang)], dtype=np.float64)
                        dist = 1e-6 * s_ref
                    else:
                        u = diff / dist
                    w_sh = float(shared_weights[i, j])
                    desired_sep = float(radii[i] + radii[j]) * (0.95 if w_sh > 0.0 else 1.25) + 0.04 * s_ref
                    if dist < desired_sep:
                        rep_w = (1.0 + 2.5 * float(pressures[i] + pressures[j])) * (0.35 if w_sh > 0.0 else 1.0)
                        forces[i] += u * (rep_w * (desired_sep - dist) / s_ref)
                    if w_sh > 0.0:
                        # Rest length prevents tearing bridge faces beyond area_ratio limits.
                        rest_len = max(
                            float(init_dists[i, j]) * (1.25 if is_bounded else 1.55),
                            float(radii[i] + radii[j]) * 0.90,
                        )
                        if dist > rest_len:
                            pull_w = min(2.5, 0.35 * math.sqrt(w_sh))
                            forces[i] -= u * (pull_w * (dist - rest_len) / s_ref)

                # Mild pull toward nearest low-density void cell to keep utilizing dead space.
                if len(void_pts) > 0:
                    dv = np.linalg.norm(void_pts - targets[i], axis=1)
                    nearest_v = int(np.argmin(dv + 0.5 * s_ref * void_dens))
                    to_v = void_pts[nearest_v] - targets[i]
                    vn = float(np.hypot(to_v[0], to_v[1]))
                    if vn > 1e-9 * s_ref:
                        forces[i] += (to_v / vn) * (0.12 * float(pressures[i]) * min(1.0, vn / (0.25 * s_ref)))

            for i in movable_indices:
                fn = float(np.hypot(forces[i, 0], forces[i, 1]))
                if fn > 1e-12:
                    move = forces[i] / max(1.0, fn) * (step_size * decay)
                    targets[i] = _clamp_target(i, targets[i] + move)

    return targets


def _repair_candidate_xy(
    checker: _FastFairnessChecker,
    safe_xy: np.ndarray,
    cand_xy: np.ndarray,
    *,
    max_repair_passes: int = 6,
    base_chk: dict[str, Any] | None = None,
    moved_nodes: set[int] | None = None,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Selectively pull back only violating faces/nodes toward safe_xy to preserve valid unfolding."""
    cur = checker.project_xy(cand_xy)
    chk = checker.check(cur, base_chk=base_chk, moved_nodes=moved_nodes)
    if chk["passed"]:
        return cur, chk

    for rep_pass in range(int(max_repair_passes)):
        pull_nodes: set[int] = set(chk["bad_dist_nodes"])
        for e_idx in chk["bad_topo_faces"]:
            ring = checker.rings[e_idx]
            if ring is not None:
                pull_nodes.update(int(v) for v in ring.tolist())
        for e_idx in chk["bad_area_faces"]:
            ring = checker.rings[e_idx]
            if ring is not None:
                pull_nodes.update(int(v) for v in ring.tolist())
        if not pull_nodes and chk["worst_reg_faces"]:
            n_pull = len(chk["worst_reg_faces"]) if rep_pass >= max_repair_passes - 3 else min(16, len(chk["worst_reg_faces"]))
            for e_idx in chk["worst_reg_faces"][:n_pull]:
                ring = checker.rings[e_idx]
                if ring is not None:
                    pull_nodes.update(int(v) for v in ring.tolist())
        if not pull_nodes and not chk["agg_ok"]:
            # Aggregate area floor missed: gently blend all moved vertices back toward safe_xy.
            cur = checker.project_xy(0.75 * cur + 0.25 * safe_xy)
            chk = checker.check(cur, base_chk=base_chk, moved_nodes=moved_nodes)
            if chk["passed"]:
                return cur, chk
            continue
        if not pull_nodes:
            break

        # Progressive pullback: earlier passes blend 0.45, final passes snap stubborn violators
        # directly to safe_xy. Only on deep kernel line-search repairs (max_repair_passes >= 10)
        # do we expand to 1-hop incident faces on the very last pass to break cascade stalls.
        snap_start = max(1, int(max_repair_passes) - 2) if int(max_repair_passes) < 10 else max(1, int(max_repair_passes) // 2)
        if int(max_repair_passes) >= 10 and rep_pass == int(max_repair_passes) - 1:
            extra_nodes: set[int] = set()
            for v in pull_nodes:
                for e_nb in checker.node_incident_faces[v]:
                    ring_nb = checker.rings[e_nb]
                    if ring_nb is not None:
                        extra_nodes.update(int(u) for u in ring_nb.tolist())
            pull_nodes.update(extra_nodes)
        blend = 0.0 if rep_pass >= snap_start else 0.45
        for v in pull_nodes:
            if v not in checker.frozen_nodes:
                cur[v] = blend * cur[v] + (1.0 - blend) * safe_xy[v]
        cur = checker.project_xy(cur)
        chk = checker.check(cur, base_chk=chk, moved_nodes=pull_nodes)
        if chk["passed"]:
            return cur, chk

    return cur, chk


def _apply_independent_component_unfolding(
    checker: _FastFairnessChecker,
    cur_xy: np.ndarray,
    cur_obj: dict[str, Any],
    cur_chk: dict[str, Any],
    comps: Sequence[dict[str, Any]],
    face_pressure: np.ndarray,
    void_cells: Sequence[dict[str, Any]],
    cfg: ClusterDetanglerConfig,
    deadline: float | None = None,
) -> tuple[np.ndarray, dict[str, Any], dict[str, Any], np.ndarray, np.ndarray, list[dict[str, Any]]]:
    """Step 1(a): Distortion-free rigid translation + optimal rotation for overlapping independent components."""
    n_edges = checker.n_edges
    face_targets = np.zeros((n_edges, 2), dtype=np.float64)
    has_target = np.zeros(n_edges, dtype=np.uint8)
    target_meta: list[dict[str, Any]] = []

    if len(comps) < 2 or (deadline is not None and time.perf_counter() > deadline):
        return cur_xy, cur_obj, cur_chk, face_targets, has_target, target_meta

    # Map each face to its component index and find components participating in cross-component overlaps.
    edge_to_comp: dict[int, int] = {}
    for cid, comp in enumerate(comps):
        for e in comp["edges"]:
            edge_to_comp[e] = cid

    cross_comps: set[int] = set()
    for ea, eb in cur_obj["overlaps"]:
        ca = edge_to_comp.get(ea, -1)
        cb = edge_to_comp.get(eb, -1)
        if ca >= 0 and cb >= 0 and ca != cb:
            cross_comps.add(ca)
            cross_comps.add(cb)

    if len(cross_comps) < 2:
        return cur_xy, cur_obj, cur_chk, face_targets, has_target, target_meta

    n_c = len(comps)
    centers = np.zeros((n_c, 2), dtype=np.float64)
    radii = np.zeros(n_c, dtype=np.float64)
    pressures = np.zeros(n_c, dtype=np.float64)
    movable = np.zeros(n_c, dtype=bool)
    for cid, comp in enumerate(comps):
        pts = cur_xy[comp["nodes"]]
        ctr = pts.mean(axis=0)
        centers[cid] = ctr
        radii[cid] = float(np.linalg.norm(pts - ctr, axis=1).max()) if len(pts) else 0.0
        vf = comp["valid_faces"]
        pressures[cid] = float(np.mean([face_pressure[e] for e in vf])) if vf else 0.0
        movable[cid] = bool((cid in cross_comps) and (not comp["has_frozen"]))

    if not np.any(movable):
        return cur_xy, cur_obj, cur_chk, face_targets, has_target, target_meta

    shared_zero = np.zeros((n_c, n_c), dtype=np.float64)
    targets = _compute_void_aware_targets(
        centers,
        radii,
        pressures,
        shared_zero,
        checker.canvas,
        void_cells,
        is_bounded=checker.is_bounded,
        tau_abs=checker.tau_abs,
        movable_mask=movable,
        layout_iterations=cfg.layout_iterations,
    )

    # Record targets for downstream Phi_void.
    for cid, comp in enumerate(comps):
        if movable[cid]:
            for e in comp["valid_faces"]:
                face_targets[e] = targets[cid]
                has_target[e] = 1
            target_meta.append({
                "kind": "independent_component",
                "id": cid,
                "node_count": len(comp["nodes"]),
                "edge_count": len(comp["valid_faces"]),
                "pressure": float(pressures[cid]),
                "initial_center": [float(centers[cid, 0]), float(centers[cid, 1])],
                "target_center": [float(targets[cid, 0]), float(targets[cid, 1])],
            })

    best_xy = cur_xy.copy()
    best_obj = cur_obj
    best_chk = cur_chk
    # Move overlapping independent components one by one in descending pressure order with rigid rotation search.
    move_order = sorted(
        [cid for cid in range(n_c) if movable[cid]],
        key=lambda cid: (-float(pressures[cid]), -len(comps[cid]["valid_faces"]), cid),
    )
    angles_deg = (0.0, 30.0, -30.0, 60.0, -60.0, 90.0, -90.0, 180.0) if not checker.is_bounded else (0.0, 15.0, -15.0)
    indep_deadline = (
        min(deadline, time.perf_counter() + 0.30 * max(0.5, deadline - time.perf_counter()))
        if deadline is not None
        else None
    )

    for cid in move_order:
        if indep_deadline is not None and time.perf_counter() > indep_deadline:
            break
        nodes_c = comps[cid]["nodes"]
        moved_set = set(nodes_c)
        aff_faces = set(comps[cid]["valid_faces"])
        c_pts0 = best_xy[nodes_c]
        c_ctr0 = c_pts0.mean(axis=0)
        shift_full = targets[cid] - c_ctr0
        if float(np.hypot(shift_full[0], shift_full[1])) <= 1e-9 * checker.s_ref:
            continue

        best_local_xy: np.ndarray | None = None
        best_local_obj = best_obj
        best_local_chk = best_chk
        for alpha in (1.0, 0.75, 0.5, 0.25):
            if indep_deadline is not None and time.perf_counter() > indep_deadline:
                break
            cand_shift = shift_full * alpha
            for ang in angles_deg:
                if indep_deadline is not None and time.perf_counter() > indep_deadline:
                    break
                rot_pts = _rotate_points_2d(c_pts0, c_ctr0, math.radians(ang)) + cand_shift
                cand_xy = best_xy.copy()
                cand_xy[nodes_c] = rot_pts
                cand_xy = checker.project_xy(cand_xy)
                chk = checker.check(cand_xy, base_chk=best_chk, moved_nodes=moved_set)
                if not chk["passed"]:
                    continue
                obj = _evaluate_overlap_objective(
                    checker,
                    chk["polys"],
                    face_pressure,
                    prev_obj=best_obj,
                    affected_faces=aff_faces,
                )
                if _is_better_objective(best_local_obj, obj):
                    best_local_xy = cand_xy
                    best_local_obj = obj
                    best_local_chk = chk
            if best_local_xy is not None:
                break
        if best_local_xy is not None:
            best_xy = best_local_xy
            best_obj = best_local_obj
            best_chk = best_local_chk

    return best_xy, best_obj, best_chk, face_targets, has_target, target_meta


def _apply_community_unfolding(
    checker: _FastFairnessChecker,
    cur_xy: np.ndarray,
    cur_obj: dict[str, Any],
    cur_chk: dict[str, Any],
    comps: Sequence[dict[str, Any]],
    face_pressure: np.ndarray,
    void_cells: Sequence[dict[str, Any]],
    cfg: ClusterDetanglerConfig,
    deadline: float,
) -> tuple[np.ndarray, dict[str, Any], np.ndarray, np.ndarray, list[dict[str, Any]], int, int]:
    """Step 1(b) + Step 2 + Step 3: Shared-community unfolding & Free-mode chord compaction."""
    n_edges = checker.n_edges
    face_targets = np.zeros((n_edges, 2), dtype=np.float64)
    has_target = np.zeros(n_edges, dtype=np.uint8)
    target_meta: list[dict[str, Any]] = []
    total_comms = 0
    total_bridges = 0

    best_xy = cur_xy.copy()
    best_obj = cur_obj
    best_chk = cur_chk

    # Identify dense single connected components needing internal community unfolding.
    ov_deg = np.zeros(n_edges, dtype=np.int64)
    for ea, eb in cur_obj["overlaps"]:
        ov_deg[ea] += 1
        ov_deg[eb] += 1

    for comp_idx, comp in enumerate(comps):
        if time.perf_counter() > deadline:
            break
        vf = comp["valid_faces"]
        if len(vf) < 4 or len(comp["nodes"]) < 6:
            continue
        max_ov_in_comp = int(max(ov_deg[e] for e in vf))
        if max_ov_in_comp < 3:
            continue

        free_nodes_comp = [v for v in comp["nodes"] if v not in checker.frozen_nodes]
        if len(free_nodes_comp) < 6:
            continue

        # On large LCCs (e.g., Vispubdata |V| ~ 3000), focus community unfolding directly on the
        # high-pressure clique core (<= 360 vertices) so each community stays nimble (~15-25 nodes)
        # and incremental fairness/overlap evaluations run 10x faster right at the bottleneck tower.
        target_nodes_comp = free_nodes_comp
        target_edges_comp = comp["edges"]
        if len(free_nodes_comp) >= 600:
            ranked_vf = sorted(
                vf,
                key=lambda e: (-float(face_pressure[e]), -int(ov_deg[e]), e),
            )
            core_nodes_set: set[int] = set()
            core_edges_list: list[int] = []
            free_set_comp = set(free_nodes_comp)
            for e_idx in ranked_vf:
                if len(core_nodes_set) >= 340 and len(core_edges_list) >= 80:
                    break
                e_free = [v for v in checker.edge_node_sets[e_idx] if v in free_set_comp]
                if not e_free:
                    continue
                core_edges_list.append(e_idx)
                core_nodes_set.update(e_free)
            if len(core_nodes_set) >= 12 and len(core_edges_list) >= 4:
                target_nodes_comp = sorted(core_nodes_set)
                target_edges_comp = core_edges_list

        eff_max_comms = min(16, max(int(cfg.max_communities), 14)) if len(target_nodes_comp) >= 240 else int(cfg.max_communities)
        communities = _partition_component_communities(
            target_nodes_comp,
            target_edges_comp,
            checker,
            best_xy,
            min_size=cfg.min_community_size,
            max_size=cfg.max_community_size,
            max_communities=eff_max_comms,
        )
        if len(communities) < 2:
            continue
        total_comms += len(communities)

        n_comm = len(communities)
        node_to_comm: dict[int, int] = {}
        for cid, c_nodes in enumerate(communities):
            for v in c_nodes:
                node_to_comm[v] = cid

        # Classify internal vs bridge faces, bridge vertices, and inter-community shared weights.
        comm_faces: list[list[int]] = [[] for _ in range(n_comm)]
        shared_w = np.zeros((n_comm, n_comm), dtype=np.float64)
        node_comm_votes: dict[int, dict[int, float]] = {}
        bridge_nodes: set[int] = set()

        for e_idx in comp["edges"]:
            e_comms: dict[int, int] = {}
            for v in checker.edge_node_sets[e_idx]:
                if v in node_to_comm:
                    c_v = node_to_comm[v]
                    e_comms[c_v] = e_comms.get(c_v, 0) + 1
            if not e_comms:
                continue
            dom_c = max(e_comms.items(), key=lambda kv: (kv[1], -kv[0]))[0]
            if e_idx in checker.face_pos_map:
                comm_faces[dom_c].append(e_idx)
            if len(e_comms) >= 2:
                c_keys = sorted(e_comms.keys())
                for a_pos in range(len(c_keys)):
                    for b_pos in range(a_pos + 1, len(c_keys)):
                        ca, cb = c_keys[a_pos], c_keys[b_pos]
                        shared_w[ca, cb] += 1.0
                        shared_w[cb, ca] += 1.0
                for v in checker.edge_node_sets[e_idx]:
                    if v in node_to_comm:
                        bridge_nodes.add(v)
                        votes = node_comm_votes.setdefault(v, {})
                        for c_k, cnt in e_comms.items():
                            votes[c_k] = votes.get(c_k, 0.0) + float(cnt)

        total_bridges += len(bridge_nodes)

        # Compute community centers, radii, pressures, and chord-distortion indicators.
        centers = np.zeros((n_comm, 2), dtype=np.float64)
        radii = np.zeros(n_comm, dtype=np.float64)
        pressures = np.zeros(n_comm, dtype=np.float64)
        chord_compact_factor = np.ones(n_comm, dtype=np.float64)

        for cid, c_nodes in enumerate(communities):
            pts = best_xy[c_nodes]
            ctr = pts.mean(axis=0)
            centers[cid] = ctr
            rad = float(np.linalg.norm(pts - ctr, axis=1).max()) if len(pts) else 0.0
            radii[cid] = rad
            c_vf = comm_faces[cid]
            pressures[cid] = float(np.mean([face_pressure[e] for e in c_vf])) if c_vf else 0.0

            # In Free mode only, detect oversized/chord-distorted communities for gentle compaction.
            if cfg.mode == "free" and c_vf:
                regs_c = [checker.ref_regs[checker.face_pos_map[e]] for e in c_vf]
                areas_c = [checker.ref_areas[checker.face_pos_map[e]] for e in c_vf]
                mean_reg_c = float(np.mean(regs_c))
                mean_area_c = float(np.mean(areas_c))
                is_chord_bloated = (
                    mean_reg_c > float(cfg.distorted_reg_threshold)
                    or (checker.med_ref_radius > 0.0 and rad > 2.6 * checker.med_ref_radius)
                    or (checker.med_ref_area > 0.0 and mean_area_c > 1.6 * checker.med_ref_area)
                )
                if is_chord_bloated:
                    # Gentle compaction bounded strictly in [free_chord_compaction_min, 0.94].
                    chord_compact_factor[cid] = max(float(cfg.free_chord_compaction_min), 0.84)

        movable = np.ones(n_comm, dtype=bool)
        targets = _compute_void_aware_targets(
            centers,
            radii,
            pressures,
            shared_w,
            checker.canvas,
            void_cells,
            is_bounded=checker.is_bounded,
            tau_abs=checker.tau_abs,
            movable_mask=movable,
            layout_iterations=cfg.layout_iterations,
        )

        # Store per-face target centroids for downstream co_unfold_kernel Phi_void.
        for cid in range(n_comm):
            for e_idx in comm_faces[cid]:
                face_targets[e_idx] = targets[cid]
                has_target[e_idx] = 1
            target_meta.append({
                "kind": "shared_community",
                "component_id": comp_idx,
                "id": cid,
                "node_count": len(communities[cid]),
                "edge_count": len(comm_faces[cid]),
                "pressure": float(pressures[cid]),
                "chord_compaction": float(chord_compact_factor[cid]),
                "initial_center": [float(centers[cid, 0]), float(centers[cid, 1])],
                "target_center": [float(targets[cid, 0]), float(targets[cid, 1])],
            })

        # Step 3a: Deterministic evaluation-budgeted collective community unfolding toward {t_c}.
        is_large_comp = len(checker.valid_face_ids) >= 600
        eff_max_3a = min(int(cfg.max_step3a_evals), 6) if is_large_comp else int(cfg.max_step3a_evals)
        eff_max_3b = min(int(cfg.max_step3b_evals), 20) if is_large_comp else int(cfg.max_step3b_evals)
        evals_3a = 0
        n_steps = max(1, int(cfg.unfold_micro_steps))
        angle_grid = (0.0, 15.0, -15.0, 30.0, -30.0, 45.0, -45.0) if cfg.mode == "free" else (0.0, 10.0, -10.0)

        for step_idx in range(n_steps):
            if evals_3a >= eff_max_3a or time.perf_counter() > deadline:
                break
            frac_rem = 1.0 / float(n_steps - step_idx)
            cur_centers = np.array([best_xy[c_nodes].mean(axis=0) for c_nodes in communities], dtype=np.float64)
            step_targets = cur_centers + frac_rem * (targets - cur_centers)

            # Optimal per-community rotation minimizing squared bridge edge span.
            best_angles = np.zeros(n_comm, dtype=np.float64)
            for cid, c_nodes in enumerate(communities):
                bridge_in_c = [v for v in c_nodes if v in bridge_nodes]
                if not bridge_in_c or not np.any(shared_w[cid] > 0.0):
                    continue
                nbr_comms = [j for j in range(n_comm) if shared_w[cid, j] > 0.0]
                nbr_target_ctr = np.average(
                    step_targets[nbr_comms],
                    axis=0,
                    weights=[shared_w[cid, j] for j in nbr_comms],
                )
                b_pts = best_xy[bridge_in_c]
                c_ctr = cur_centers[cid]
                t_c = step_targets[cid]
                best_ang = 0.0
                best_cost = float("inf")
                for ang_deg in angle_grid:
                    rot_b = _rotate_points_2d(b_pts, c_ctr, math.radians(ang_deg)) + (t_c - c_ctr)
                    cost = float(np.sum((rot_b - nbr_target_ctr) ** 2))
                    if cost < best_cost:
                        best_cost = cost
                        best_ang = math.radians(ang_deg)
                best_angles[cid] = best_ang

            # Try candidate compaction scales (Free tries chord compaction first, then 1.0 fallback).
            comp_modes = (True, False) if (cfg.mode == "free" and np.any(chord_compact_factor < 0.999)) else (False,)
            step_improved = False
            for use_compact in comp_modes:
                prop_xy = best_xy.copy()
                # Move internal vertices per community: t_c + kappa * R(theta) * (p - c_c).
                comm_shifts = step_targets - cur_centers
                for cid, c_nodes in enumerate(communities):
                    c_ctr = cur_centers[cid]
                    t_c = step_targets[cid]
                    kappa = (
                        float(chord_compact_factor[cid]) ** frac_rem
                        if use_compact
                        else 1.0
                    )
                    pts_c = best_xy[c_nodes]
                    rot_c = _rotate_points_2d(pts_c, c_ctr, float(best_angles[cid]))
                    moved_c = t_c + kappa * (rot_c - c_ctr)
                    prop_xy[c_nodes] = moved_c

                # Weighted harmonic placement for bridge vertices across adjacent community shifts.
                for v in bridge_nodes:
                    votes = node_comm_votes.get(v)
                    if not votes:
                        continue
                    w_tot = sum(votes.values())
                    if w_tot <= 0.0:
                        continue
                    avg_shift = sum(w * comm_shifts[c_k] for c_k, w in votes.items()) / w_tot
                    # Blend direct community placement with neighbor-averaged shift to avoid bridge tearing.
                    prop_xy[v] = 0.55 * prop_xy[v] + 0.45 * (best_xy[v] + avg_shift)

                # Backtrack step sizes with selective per-violation repair.
                for alpha in (1.0, 0.75, 0.5, 0.25):
                    if evals_3a >= eff_max_3a or time.perf_counter() > deadline:
                        break
                    evals_3a += 1
                    trial_xy = best_xy + alpha * (prop_xy - best_xy)
                    rep_xy, chk = _repair_candidate_xy(
                        checker, best_xy, trial_xy, max_repair_passes=6,
                    )
                    if not chk["passed"]:
                        continue
                    cand_obj = _evaluate_overlap_objective(checker, chk["polys"], face_pressure)
                    if _is_better_objective(best_obj, cand_obj):
                        best_xy = rep_xy
                        best_obj = cand_obj
                        best_chk = chk
                        step_improved = True
                        break
                if step_improved or evals_3a >= eff_max_3a or time.perf_counter() > deadline:
                    break
            if (not step_improved) or evals_3a >= eff_max_3a or time.perf_counter() > deadline:
                break

        # Step 3b: Deterministic evaluation-budgeted incremental per-community polish with 1-hop/2-hop bridge co-shift.
        if cfg.enable_per_community_polish and time.perf_counter() < deadline:
            evals_3b = 0
            comm_hop1: list[list[int]] = []
            comm_hop2: list[list[int]] = []
            for cid, c_nodes in enumerate(communities):
                c_set = set(c_nodes)
                h1: set[int] = set()
                for v in c_nodes:
                    for e_idx in checker.node_incident_faces[v]:
                        for u in checker.edge_node_sets[e_idx]:
                            if u not in c_set and u not in checker.frozen_nodes:
                                h1.add(u)
                h2: set[int] = set()
                if len(h1) <= (32 if is_large_comp else 64):
                    for u in h1:
                        for e_idx in checker.node_incident_faces[u]:
                            for w in checker.edge_node_sets[e_idx]:
                                if w not in c_set and w not in h1 and w not in checker.frozen_nodes:
                                    h2.add(w)
                comm_hop1.append(sorted(h1))
                comm_hop2.append(sorted(h2))

            comm_order = sorted(range(n_comm), key=lambda cid: (-float(pressures[cid]), -len(communities[cid]), cid))
            if is_large_comp:
                comm_order = comm_order[: min(len(comm_order), 14)]
            max_passes = 2 if is_large_comp else 4
            alphas_polish = (1.0, 0.5) if is_large_comp else (1.0, 0.6, 0.3)

            for _polish_pass in range(max_passes):
                if evals_3b >= eff_max_3b or time.perf_counter() > deadline:
                    break
                pass_any_accept = False
                for cid in comm_order:
                    if evals_3b >= eff_max_3b or time.perf_counter() > deadline:
                        break
                    c_nodes = communities[cid]
                    h1_nodes = comm_hop1[cid]
                    h2_nodes = comm_hop2[cid]
                    moved_set = set(c_nodes) | set(h1_nodes) | set(h2_nodes)
                    aff_faces: set[int] = set()
                    for v in moved_set:
                        aff_faces.update(checker.node_incident_faces[v])

                    cur_ctr = best_xy[c_nodes].mean(axis=0)
                    to_t = targets[cid] - cur_ctr
                    dist_t = float(np.hypot(to_t[0], to_t[1]))
                    dir_list: list[np.ndarray] = []
                    if dist_t > 1e-6 * checker.s_ref:
                        dir_list.append(to_t)
                    comp_ctr = best_xy[free_nodes_comp].mean(axis=0)
                    rad_v = cur_ctr - comp_ctr
                    rn = float(np.hypot(rad_v[0], rad_v[1]))
                    base_u = (rad_v / rn) if rn > 1e-9 * checker.s_ref else np.array([1.0, 0.0], dtype=np.float64)
                    probe_mag = (
                        min(0.24 * checker.s_ref, 0.70 * checker.tau_abs)
                        if checker.is_bounded
                        else 0.24 * checker.s_ref
                    )
                    if probe_mag > 1e-6 * checker.s_ref:
                        dir_list.append(base_u * probe_mag)
                        if not is_large_comp:
                            ortho = np.array([-base_u[1], base_u[0]], dtype=np.float64)
                            dir_list.extend([ortho * probe_mag, -ortho * probe_mag])

                    kappas_try = (
                        (float(chord_compact_factor[cid]), 1.0)
                        if (cfg.mode == "free" and chord_compact_factor[cid] < 0.999 and not is_large_comp)
                        else (float(chord_compact_factor[cid]) if cfg.mode == "free" else 1.0,)
                    )
                    for shift_vec in dir_list:
                        if evals_3b >= eff_max_3b or time.perf_counter() > deadline:
                            break
                        accepted_dir = False
                        for kappa_p in kappas_try:
                            for alpha in alphas_polish:
                                if evals_3b >= eff_max_3b or time.perf_counter() > deadline:
                                    break
                                evals_3b += 1
                                trial_xy = best_xy.copy()
                                step_v = alpha * shift_vec
                                if kappa_p < 0.999:
                                    k_eff = 1.0 - alpha * (1.0 - kappa_p)
                                    for v in c_nodes:
                                        rel = best_xy[v] - cur_ctr
                                        trial_xy[v] = cur_ctr + k_eff * rel + step_v
                                else:
                                    for v in c_nodes:
                                        trial_xy[v] = best_xy[v] + step_v
                                for u in h1_nodes:
                                    trial_xy[u] = best_xy[u] + 0.55 * step_v
                                for w in h2_nodes:
                                    trial_xy[w] = best_xy[w] + 0.22 * step_v

                                rep_xy, chk = _repair_candidate_xy(
                                    checker,
                                    best_xy,
                                    trial_xy,
                                    max_repair_passes=4,
                                    base_chk=best_chk,
                                    moved_nodes=moved_set,
                                )
                                if not chk["passed"]:
                                    continue
                                cand_obj = _evaluate_overlap_objective(
                                    checker,
                                    chk["polys"],
                                    face_pressure,
                                    prev_obj=best_obj,
                                    affected_faces=aff_faces,
                                )
                                if _is_better_objective(best_obj, cand_obj):
                                    best_xy = rep_xy
                                    best_obj = cand_obj
                                    best_chk = chk
                                    accepted_dir = True
                                    pass_any_accept = True
                                    break
                            if accepted_dir:
                                break
                        if accepted_dir:
                            break
                if not pass_any_accept:
                    break

    return best_xy, best_obj, face_targets, has_target, target_meta, total_comms, total_bridges


def _export_data_with_xy(ref_data: dict[str, Any], xy: np.ndarray) -> dict[str, Any]:
    out = copy.deepcopy(ref_data)
    for i, node in enumerate(out.get("nodes", ())):
        node["x"] = float(xy[i, 0])
        node["y"] = float(xy[i, 1])
    return out


def run_cluster_detangler(
    data: dict[str, Any],
    *,
    ref_data: dict[str, Any] | None = None,
    layers: Sequence[int] | np.ndarray | None = None,
    diagnostics: dict[str, Any] | None = None,
    cfg: ClusterDetanglerConfig | None = None,
    k_ref: int | None = None,
    delta_vis: float | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run Cluster Detangler v2 and return (unfolded_data, report_with_face_targets).

    Strictly guarantees Triple Fairness (0 violations) relative to `ref_data` (or `data`
    when `ref_data` is None) on the returned layout, and provides `face_targets` /
    `has_target` arrays for downstream Phi_void coupling.
    """
    t0 = time.perf_counter()
    config = cfg or ClusterDetanglerConfig()
    ref_source = ref_data if ref_data is not None else data
    checker = _FastFairnessChecker(ref_source, config)
    # Use deterministic evaluation budgets as the primary stop criterion so CPU load never alters
    # results; keep wall-clock deadline only as a generous hang-prevention safety cap.
    safety_budget = (
        max(1.0, float(config.time_budget_seconds))
        if len(checker.valid_face_ids) >= 600
        else max(35.0, 3.0 * float(config.time_budget_seconds))
    )
    deadline = t0 + safety_budget

    # Extract starting coordinates from `data` (preserving exact node-id alignment with `ref_source`).
    if ref_data is None:
        start_xy = checker.ref_xy.copy()
    else:
        cur_map = {n["id"]: (float(n["x"]), float(n["y"])) for n in data.get("nodes", ())}
        start_xy = (
            np.asarray([cur_map[nid] for nid in checker.node_ids], dtype=np.float64)
            if checker.n_nodes
            else np.zeros((0, 2), dtype=np.float64)
        )
        start_xy = checker.project_xy(start_xy)

    # Resolve reference K_ref and delta_vis once for Invariant 3 audit.
    if k_ref is None or delta_vis is None:
        init_ov = extract_overlaps_strtree(ref_source)
        init_prob = prepare_problem(ref_source, reg=REG_EPS, overlaps=init_ov)
        eff_k_ref = (
            int(k_ref)
            if k_ref is not None
            else (int(initial_coloring(init_prob, "dsatur").max()) + 1 if init_prob.n > 0 else 1)
        )
        eff_delta = float(delta_vis) if delta_vis is not None else canonical_z_step(eff_k_ref)
    else:
        eff_k_ref = int(k_ref)
        eff_delta = float(delta_vis)

    diag = diagnostics
    if diag is None:
        diag = compute_layer_pressure_diagnostics(
            data,
            layers=layers,
            delta_vis=eff_delta,
            canvas=checker.canvas,
            pad_ratio=config.pad_ratio,
            max_cliques=config.max_cliques,
            clique_slack=config.clique_slack,
            grid_size=config.grid_size,
            compute_exact_visibility=False,
            seed=config.seed,
        )

    face_pressure = np.asarray(diag["face_pressure"], dtype=np.float64)
    void_cells = diag["void_cells"]

    init_chk = checker.check(start_xy)
    orig_start_obj = _evaluate_overlap_objective(checker, init_chk["polys"], face_pressure) if init_chk["polys"] else None
    if not init_chk["passed"]:
        # Never silently pull a valid intermediate solution back to P^(0) and accept a regressed omega.
        if ref_data is not None:
            out_data = copy.deepcopy(data)
            tf_fail = evaluate_triple_fairness(
                ref_source,
                out_data,
                mode=config.mode,
                tau=config.tau,
                k_ref=eff_k_ref,
                delta_vis=eff_delta,
                pad_ratio=config.pad_ratio,
            )
            fallback_obj = orig_start_obj or _evaluate_overlap_objective(checker, checker.check(checker.ref_xy)["polys"], face_pressure)
            return out_data, {
                "accepted": False,
                "mode": config.mode,
                "tau": None if config.tau is None else float(config.tau),
                "omega_before": int(fallback_obj["omega"]),
                "omega_after": int(fallback_obj["omega"]),
                "weighted_overlap_before": float(fallback_obj["weighted_overlap"]),
                "weighted_overlap_after": float(fallback_obj["weighted_overlap"]),
                "total_overlaps_before": int(fallback_obj["total_overlaps"]),
                "total_overlaps_after": int(fallback_obj["total_overlaps"]),
                "w0_overlaps_before": int(fallback_obj["w0_overlaps"]),
                "w0_overlaps_after": int(fallback_obj["w0_overlaps"]),
                "component_count": 0,
                "community_count": 0,
                "bridge_node_count": 0,
                "community_targets": [],
                "face_targets": np.zeros((checker.n_edges, 2), dtype=np.float64),
                "has_target": np.zeros(checker.n_edges, dtype=np.uint8),
                "triple_fairness": tf_fail,
                "elapsed_seconds": float(time.perf_counter() - t0),
            }
        start_xy = checker.ref_xy.copy()
        init_chk = checker.check(start_xy)
    init_obj = _evaluate_overlap_objective(checker, init_chk["polys"], face_pressure)

    n_edges = checker.n_edges
    face_targets = np.zeros((n_edges, 2), dtype=np.float64)
    has_target = np.zeros(n_edges, dtype=np.uint8)
    community_targets: list[dict[str, Any]] = []
    comps = _shared_vertex_components_with_nodes(checker)

    cur_xy = start_xy.copy()
    cur_obj = init_obj
    cur_chk = init_chk
    n_communities = 0
    n_bridges = 0

    zero_budget = config.mode == "bounded" and config.tau is not None and float(config.tau) <= 0.0
    if not zero_budget and len(checker.valid_face_ids) >= 2 and init_obj["total_overlaps"] > 0 and time.perf_counter() < deadline:
        # Step 1(a): Independent connected components rigid unfolding.
        cur_xy, cur_obj, cur_chk, ft_indep, ht_indep, meta_indep = _apply_independent_component_unfolding(
            checker, cur_xy, cur_obj, cur_chk, comps, face_pressure, void_cells, config, deadline=deadline,
        )
        mask_i = ht_indep > 0
        face_targets[mask_i] = ft_indep[mask_i]
        has_target[mask_i] = 1
        community_targets.extend(meta_indep)

        # Step 1(b)+2+3: Internal shared-community unfolding & Free-mode chord compaction.
        if time.perf_counter() < deadline:
            cur_xy, cur_obj, ft_comm, ht_comm, meta_comm, n_communities, n_bridges = _apply_community_unfolding(
                checker, cur_xy, cur_obj, cur_chk, comps, face_pressure, void_cells, config, deadline,
            )
            mask_c = ht_comm > 0
            face_targets[mask_c] = ft_comm[mask_c]
            has_target[mask_c] = 1
            community_targets.extend(meta_comm)

    accepted = _is_better_objective(init_obj, cur_obj)
    if accepted:
        out_data = _export_data_with_xy(ref_source, cur_xy)
        tf = evaluate_triple_fairness(
            ref_source,
            out_data,
            mode=config.mode,
            tau=config.tau,
            k_ref=eff_k_ref,
            delta_vis=eff_delta,
            pad_ratio=config.pad_ratio,
            bounded_area_bounds=config.bounded_area_bounds,
            bounded_total_area_min=config.bounded_total_area_min,
            bounded_median_area_min=config.bounded_median_area_min,
            free_radius_rel_floor=config.free_radius_rel_floor,
            free_radius_cap_mult=config.free_radius_cap_mult,
            free_radius_abs_ratio=config.free_radius_abs_ratio,
            free_median_area_min=config.free_median_area_min,
            free_area_max=config.free_area_max,
            free_mean_reg_max_mult=config.free_mean_reg_max_mult,
            max_span_ratio=config.max_span_ratio,
            min_dist_rel_floor=config.min_dist_rel_floor,
            min_dist_abs_ratio=config.min_dist_abs_ratio,
        )
        if not tf["triple_fairness_passed"]:
            # Ultimate safety fallback: never return an unverified layout.
            accepted = False
            out_data = copy.deepcopy(data)
            cur_obj = init_obj
            tf = evaluate_triple_fairness(
                ref_source,
                out_data,
                mode=config.mode,
                tau=config.tau,
                k_ref=eff_k_ref,
                delta_vis=eff_delta,
                pad_ratio=config.pad_ratio,
            )
    else:
        out_data = copy.deepcopy(data)
        cur_obj = init_obj
        tf = evaluate_triple_fairness(
            ref_source,
            out_data,
            mode=config.mode,
            tau=config.tau,
            k_ref=eff_k_ref,
            delta_vis=eff_delta,
            pad_ratio=config.pad_ratio,
        )

    report = {
        "accepted": bool(accepted),
        "mode": config.mode,
        "tau": None if config.tau is None else float(config.tau),
        "omega_before": int(init_obj["omega"]),
        "omega_after": int(cur_obj["omega"]),
        "weighted_overlap_before": float(init_obj["weighted_overlap"]),
        "weighted_overlap_after": float(cur_obj["weighted_overlap"]),
        "total_overlaps_before": int(init_obj["total_overlaps"]),
        "total_overlaps_after": int(cur_obj["total_overlaps"]),
        "w0_overlaps_before": int(init_obj["w0_overlaps"]),
        "w0_overlaps_after": int(cur_obj["w0_overlaps"]),
        "component_count": len(comps),
        "community_count": int(n_communities),
        "bridge_node_count": int(n_bridges),
        "community_targets": community_targets,
        "face_targets": face_targets,
        "has_target": has_target,
        "triple_fairness": tf,
        "elapsed_seconds": float(time.perf_counter() - t0),
    }
    return out_data, report
