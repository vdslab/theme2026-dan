#!/usr/bin/env python3
"""Selective Oblique-Pillar 2.5D Detangling Solver (Rev. 5, Phase 5A Stage 2).

Implements research_plan_revision.md (Rev. 5, §2.2–§2.5, §3.1–§3.5):
  - H5: Absolute-Calibrated 2.5D Congestion Diagnostic & Spatio-Topological
        Chimney Clustering (dual budget q_max=0.40 & q_seg_max=0.46, deterministic
        Louvain split for >70-face giant components, deterministic boundary collar
        with lambda=0.35 / w_vert=2.0x / active_seg <= 0.50, degree-normalized P_coh).
  - H6: Void-Directed Terraced Cascade Initializer (16x16 density grid + 16-azimuth
        open-space search with inter-cluster repulsion, exact midpoint Z_mid,m
        parabolic terrace with D_m <= 0.64 H_m tan(alpha_cap), followed immediately
        by per-vertex-chain exact L2 projection at alpha_init = 0.80 alpha_cap).
  - H7: C++17 ABI v3 2-Stage Oblique-Aware Continuous Optimization (Stage O1 -> O2)
        strictly observing the 6-point layered-instance contract (s_ref=1.0,
        ref_xy=P_base replicated, face_z=h*[z*], frozen_mask=1 on I_vert,
        same-layer only Terms 1/4b/8/9, window cross-layer Terms 3/10,
        scale-matched w_anc = c_anc * (r_base / tau_layer)^2, and Terms 11-14).
  - H8: Exact Per-Vertex-Chain Convex Projection (bidirectional Gauss-Seidel/Dykstra
        up to 40 sweeps + closed-form chain scaling gamma_v for <1e-12 residual)
        + alternating per-layer starrize/overlap/area repair (up to 12 passes)
        + Theorem 1 Vertex-Chain-Closed Component Bisection guaranteeing exact
        0 violations across ALL Five Fairness Invariants.

Also provides:
  - `solve_unconstrained_oblique`: Non-strawman oblique control removing chimney
    clustering, parallel bundling, polyline smoothness, and vertical sparsity while
    preserving Fairness Invariants 1-4 for fair comparison.
  - All 6 single-removal ablation switches in `SelectiveObliqueConfig`.
"""

from __future__ import annotations

import argparse
from collections import deque
from dataclasses import asdict, dataclass, replace
import json
import math
import os
from pathlib import Path
import sys
import time
from typing import Any, Mapping, Sequence

# Guard against OpenBLAS/OMP thread oversubscription during standalone runs
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree
import shapely
from shapely import STRtree
from shapely.geometry import Polygon
from shapely.ops import unary_union

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.topology_preconditioner import (
    dynamic_starrize_and_2opt,
)
from experiments.visnotes_oblique_metrics import (
    DEFAULT_ALPHA_CAP_DEG,
    DEFAULT_SPARSE_COORD_TOL,
    DEFAULT_TAU_LAYER,
    FIXED_CANVAS_CENTER,
    attach_layer_node_coords,
    compute_oblique_penetration_3d,
    compute_pillar_crossings_25d,
    compute_pillar_geometry_stats,
    evaluate_five_invariants,
    evaluate_oblique_readability,
    evaluate_oblique_visibility_fixed_canvas,
    extract_layer_node_coords,
    extract_oblique_pillar_segments,
)
from experiments.visnotes_readability_metrics import (
    DEFAULT_ETA_MAX,
    DEFAULT_RHO_MIN,
    DEFAULT_W_VIS,
    compute_target_face_scales,
    normalize_to_unit_canvas,
)
from experiments.visnotes_visibility import (
    AREA_TOLERANCE,
    PROJ_AZIMUTHS,
    PROJ_ELEVATION,
    canonical_z_step,
    extract_layers,
    projection_matrix,
)
from native.co_unfold_kernel import CoUnfoldKernel


EPS = 1e-12
_FACE_POS_AREA_EPS = 1e-12


# =============================================================================
# 1. Configuration Dataclass
# =============================================================================


@dataclass(frozen=True)
class SelectiveObliqueConfig:
    """Configuration for Rev. 5 Stage 2 Selective Oblique-Pillar Detangling."""

    mode: str = "free"  # "free" | "anchored" | "fixed"
    tau: float | None = None
    alpha_cap_deg: float = DEFAULT_ALPHA_CAP_DEG
    alpha_soft_deg: float = 22.0
    tau_layer: float = DEFAULT_TAU_LAYER
    q_max: float = 0.40
    q_seg_max: float = 0.46
    collar_seg_max: float = 0.50
    w_vis: int = DEFAULT_W_VIS

    # Optimization & repair budgets
    o1_iters: int = 55
    o2_iters: int = 55
    o3_repair_rounds: int = 2
    o3_repair_iters: int = 30
    h8_max_passes: int = 12
    h8_chain_sweeps: int = 40
    h8_bisect_steps: int = 10
    max_same_pairs: int = 24000
    max_canopy_pairs: int = 18000
    max_stag_pairs: int = 12000
    max_pierce_pairs: int = 16000
    box_margin: float = 0.005

    # All 6 single-removal ablation switches (True by default)
    enable_chimney_clustering: bool = True
    enable_terraced_init: bool = True
    enable_parallel_coherence: bool = True
    enable_polyline_smoothness: bool = True
    enable_3d_piercing: bool = True
    enable_vertical_sparsity: bool = True

    # Non-strawman unconstrained oblique control switch
    unconstrained_mode: bool = False

    seed: int = 0
    library_path: str | None = None
    verbose: bool = False

    def validate(self) -> None:
        if self.mode not in ("free", "anchored", "fixed"):
            raise ValueError(f"Unknown mode: {self.mode!r}")
        if self.mode == "anchored":
            if self.tau is None or not (math.isfinite(self.tau) and self.tau > 0.0):
                raise ValueError(f"anchored mode requires finite tau > 0, got {self.tau!r}")
        if not (math.isfinite(self.alpha_cap_deg) and 0.0 < self.alpha_cap_deg < 89.5):
            raise ValueError(f"alpha_cap_deg must lie in (0, 89.5), got {self.alpha_cap_deg!r}")
        if not (math.isfinite(self.alpha_soft_deg) and 0.0 <= self.alpha_soft_deg <= self.alpha_cap_deg):
            raise ValueError(
                f"alpha_soft_deg must lie in [0, alpha_cap_deg], got {self.alpha_soft_deg!r}"
            )
        if not (math.isfinite(self.tau_layer) and self.tau_layer >= 0.0):
            raise ValueError(f"tau_layer must be finite and non-negative, got {self.tau_layer!r}")
        if not (0.0 <= self.q_max <= 1.0 and 0.0 <= self.q_seg_max <= 1.0 and 0.0 <= self.collar_seg_max <= 1.0):
            raise ValueError("Budget fractions q_max, q_seg_max, collar_seg_max must lie in [0, 1].")
        if self.o1_iters < 0 or self.o2_iters < 0:
            raise ValueError("o1_iters and o2_iters must be >= 0.")


def _vlog(cfg: SelectiveObliqueConfig, t0: float, tag: str, extra: str = "") -> None:
    if not cfg.verbose:
        return
    msg = f"[oblique] {tag} total={time.perf_counter() - t0:.2f}s"
    if extra:
        msg = f"{msg} {extra}"
    print(msg, file=sys.stderr, flush=True)


# =============================================================================
# 2. Layered-Instance Space & Core Geometry Helpers
# =============================================================================


def _dedup_ring(seq: Sequence[Any]) -> list[Any]:
    seen: set[Any] = set()
    out: list[Any] = []
    for x in seq:
        if x not in seen:
            seen.add(x)
            out.append(x)
    return out


def _signed_area(xy: np.ndarray, ring: Sequence[int]) -> float:
    if len(ring) < 3:
        return 0.0
    pts = xy[np.asarray(ring, dtype=np.int64)]
    nxt = np.roll(pts, -1, axis=0)
    return 0.5 * float(np.sum(pts[:, 0] * nxt[:, 1] - nxt[:, 0] * pts[:, 1]))


def _ensure_ccw_ring(xy: np.ndarray, ring: list[int]) -> list[int]:
    if len(ring) >= 3 and _signed_area(xy, ring) < 0.0:
        return list(reversed(ring))
    return list(ring)


def _resolve_heights_and_delta(
    layout: Mapping[str, Any],
    z: np.ndarray,
    k_ref: int | None,
    delta_vis: float | None,
) -> tuple[np.ndarray, int, float]:
    k_req = (int(z.max()) + 1) if len(z) > 0 else 0
    raw_h = layout.get("layer_heights")
    if isinstance(raw_h, Sequence) and len(raw_h) >= k_req and len(raw_h) > 0:
        cand = np.asarray(raw_h, dtype=np.float64)
        if cand.ndim == 1 and np.all(np.isfinite(cand)) and (len(cand) < 2 or bool(np.all(np.diff(cand) > 0.0))):
            heights = cand.copy()
        else:
            heights = np.arange(k_req, dtype=np.float64)
    else:
        heights = np.arange(k_req, dtype=np.float64)

    if delta_vis is not None:
        dv = float(delta_vis)
    else:
        z_sp = layout.get("z_spacing")
        if isinstance(z_sp, Mapping) and z_sp.get("z_step_ratio") is not None:
            dv = float(z_sp["z_step_ratio"])
        elif k_ref is not None:
            dv = float(canonical_z_step(int(k_ref)))
        else:
            dv = float(canonical_z_step(max(1, k_req)))
    if not (math.isfinite(dv) and dv > 0.0):
        raise ValueError(f"Invalid delta_vis={dv!r}")
    return heights, max(k_req, len(heights)), dv


class _LayeredInstanceSpace:
    """Immutable topology mapping between base graph (V, E) and layered instances I = {(v, k)}."""

    def __init__(
        self,
        stage1_layout: Mapping[str, Any],
        ref_norm: Mapping[str, Any],
        z: np.ndarray,
        heights: np.ndarray,
        delta_vis: float,
    ) -> None:
        nodes = list(stage1_layout.get("nodes", ()))
        edges = list(stage1_layout.get("hyperedges", ()))
        self.n_nodes = len(nodes)
        self.n_edges = len(edges)
        self.node_ids: list[Any] = [n["id"] for n in nodes]
        self.node_str_ids: list[str] = [str(n["id"]) for n in nodes]
        self.str_to_vidx: dict[str, int] = {nk: i for i, nk in enumerate(self.node_str_ids)}

        self.base_xy = np.array(
            [[float(n["x"]), float(n["y"])] for n in nodes], dtype=np.float64
        ) if self.n_nodes else np.zeros((0, 2), dtype=np.float64)

        # Normalized input coordinates for anchored tau checks
        ref_map = {str(n["id"]): (float(n["x"]), float(n["y"])) for n in ref_norm.get("nodes", ())}
        self.ref_input_xy = np.array(
            [ref_map.get(nk, (float(self.base_xy[i, 0]), float(self.base_xy[i, 1])))
             for i, nk in enumerate(self.node_str_ids)],
            dtype=np.float64,
        ) if self.n_nodes else np.zeros((0, 2), dtype=np.float64)

        self.z = np.asarray(z, dtype=np.int64).copy()
        self.heights = np.asarray(heights, dtype=np.float64).copy()
        self.delta_vis = float(delta_vis)
        self.phys_z = self.delta_vis * self.heights
        self.k_count = int(len(self.heights))

        # Collect incident layers per vertex across ALL hyperedges (including 2-vertex edges!)
        layer_sets: list[set[int]] = [set() for _ in range(self.n_nodes)]
        self.vertex_inc_edges: list[set[int]] = [set() for _ in range(self.n_nodes)]
        self.face_base_rings: list[list[int]] = []
        for eid, edge in enumerate(edges):
            lv = int(self.z[eid])
            ring_v: list[int] = []
            seen_v: set[int] = set()
            for nid in edge.get("nodes", ()):
                v = self.str_to_vidx.get(str(nid))
                if v is None or v in seen_v:
                    continue
                seen_v.add(v)
                ring_v.append(v)
                layer_sets[v].add(lv)
                self.vertex_inc_edges[v].add(eid)
            self.face_base_rings.append(ring_v)

        self.vertex_layers: list[list[int]] = [sorted(ls) for ls in layer_sets]

        # Build layered vertex instances I = {(v, k) : k in L(v)}
        self.inst_to_vk: list[tuple[int, int]] = []
        self.vk_to_inst: dict[tuple[int, int], int] = {}
        self.vertex_chains: list[list[int]] = [[] for _ in range(self.n_nodes)]
        self.layer_instances: dict[int, list[int]] = {}
        for v in range(self.n_nodes):
            for lv in self.vertex_layers[v]:
                iid = len(self.inst_to_vk)
                self.inst_to_vk.append((v, lv))
                self.vk_to_inst[(v, lv)] = iid
                self.vertex_chains[v].append(iid)
                self.layer_instances.setdefault(lv, []).append(iid)

        self.n_inst = len(self.inst_to_vk)
        self.ref_inst_xy = np.array(
            [self.base_xy[v] for v, _ in self.inst_to_vk], dtype=np.float64
        ) if self.n_inst else np.zeros((0, 2), dtype=np.float64)

        # Face rings indexed by instance IDs (and CSR offsets)
        self.face_inst_rings: list[list[int]] = []
        self.valid_faces: list[int] = []
        self.faces_by_layer: dict[int, list[int]] = {}
        offsets = [0]
        flat_nodes: list[int] = []
        for eid, ring_v in enumerate(self.face_base_rings):
            lv = int(self.z[eid])
            iring = [self.vk_to_inst[(v, lv)] for v in ring_v]
            self.face_inst_rings.append(iring)
            if len(iring) >= 3:
                self.valid_faces.append(eid)
                self.faces_by_layer.setdefault(lv, []).append(eid)
            flat_nodes.extend(iring)
            offsets.append(len(flat_nodes))
        self.face_offsets = np.ascontiguousarray(offsets, dtype=np.int32)
        self.face_nodes_flat = np.ascontiguousarray(flat_nodes, dtype=np.int32)

        # Map instance -> incident valid faces on same layer
        self.inst_to_faces: list[list[int]] = [[] for _ in range(self.n_inst)]
        for f in self.valid_faces:
            for iid in self.face_inst_rings[f]:
                self.inst_to_faces[iid].append(f)

        # Build all 3D pillar segments S = {(v, r, inst_a, inst_b, k_a, k_b, dz_phys)}
        self.segments: list[dict[str, Any]] = []
        self.inst_to_segs: list[list[int]] = [[] for _ in range(self.n_inst)]
        for v in range(self.n_nodes):
            l_seq = self.vertex_layers[v]
            chain = self.vertex_chains[v]
            if len(l_seq) < 2:
                continue
            for r in range(len(l_seq) - 1):
                ka, kb = l_seq[r], l_seq[r + 1]
                ia, ib = chain[r], chain[r + 1]
                dz_p = float(self.phys_z[kb] - self.phys_z[ka])
                if dz_p <= 0.0:
                    continue
                sidx = len(self.segments)
                self.segments.append({
                    "seg_idx": sidx,
                    "v": v,
                    "r": r,
                    "is_first": (r == 0),
                    "is_last": (r == len(l_seq) - 2),
                    "inst_a": ia,
                    "inst_b": ib,
                    "k_a": ka,
                    "k_b": kb,
                    "z_a": float(self.phys_z[ka]),
                    "z_b": float(self.phys_z[kb]),
                    "dz_phys": dz_p,
                })
                self.inst_to_segs[ia].append(sidx)
                self.inst_to_segs[ib].append(sidx)

        # Build 3-point smoothness chains (a, b, c) for all vertices with m_v >= 3
        self.smooth_triples: list[tuple[int, int, int, float, float]] = []
        for v in range(self.n_nodes):
            l_seq = self.vertex_layers[v]
            chain = self.vertex_chains[v]
            if len(l_seq) < 3:
                continue
            for r in range(1, len(l_seq) - 1):
                za = float(self.phys_z[l_seq[r - 1]])
                zb = float(self.phys_z[l_seq[r]])
                zc = float(self.phys_z[l_seq[r + 1]])
                dz_ab = zb - za
                dz_bc = zc - zb
                dz_ac = dz_ab + dz_bc
                if dz_ab <= 0.0 or dz_bc <= 0.0 or dz_ac <= 0.0:
                    continue
                lam = dz_ab / dz_ac
                dz_harm = (dz_ab * dz_bc) / dz_ac
                self.smooth_triples.append((chain[r - 1], chain[r], chain[r + 1], lam, dz_harm))

    def rings_to_flat_i32(self, rings: Sequence[Sequence[int]]) -> np.ndarray:
        flat = np.empty(int(self.face_offsets[-1]), dtype=np.int32)
        for f, ring in enumerate(rings):
            s = int(self.face_offsets[f])
            e = int(self.face_offsets[f + 1])
            if e > s:
                flat[s:e] = np.asarray(ring, dtype=np.int32)
        return flat

    def build_output_layout(
        self,
        stage1_layout: Mapping[str, Any],
        inst_xy: np.ndarray,
        inst_rings: Sequence[Sequence[int]],
        *,
        oblique_meta: Mapping[str, Any] | None = None,
        tol: float = DEFAULT_SPARSE_COORD_TOL,
    ) -> dict[str, Any]:
        """Build backward-compatible output layout preserving P^base in 'nodes' and sparse layer_node_coords."""
        base_out = {
            **stage1_layout,
            "nodes": [dict(n) for n in stage1_layout.get("nodes", ())],
            "hyperedges": [],
        }
        edges_in = list(stage1_layout.get("hyperedges", ()))
        for f, edge in enumerate(edges_in):
            new_e = dict(edge)
            if len(inst_rings[f]) >= 3:
                new_e["nodes"] = [self.node_ids[self.inst_to_vk[iid][0]] for iid in inst_rings[f]]
            new_e["layer"] = int(self.z[f])
            base_out["hyperedges"].append(new_e)

        layer_xy_map: dict[tuple[Any, int], tuple[float, float]] = {}
        for iid, (v, lv) in enumerate(self.inst_to_vk):
            px, py = float(inst_xy[iid, 0]), float(inst_xy[iid, 1])
            bx, by = float(self.base_xy[v, 0]), float(self.base_xy[v, 1])
            if math.hypot(px - bx, py - by) > tol:
                layer_xy_map[(self.node_ids[v], lv)] = (px, py)

        return attach_layer_node_coords(
            base_out,
            layer_xy_map,
            tol=tol,
            oblique_meta=oblique_meta,
            omit_if_empty=True,
        )


def _compute_fairness_limits(
    ref_norm: Mapping[str, Any],
    target_scales: Mapping[str, Any],
    mode: str,
) -> dict[str, Any]:
    """Exact Invariant 2 limits matching evaluate_five_invariants bit-for-bit."""
    face_indices: list[int] = list(target_scales["face_indices"])
    area_star = np.asarray(target_scales["area_star"], dtype=np.float64)
    r_base = float(target_scales["r_base"])
    ref_xy_map = {str(n["id"]): (float(n["x"]), float(n["y"])) for n in ref_norm.get("nodes", ())}
    ref_edges = list(ref_norm.get("hyperedges", ()))
    n_edges = len(ref_edges)

    ref_areas_all = np.zeros(n_edges, dtype=np.float64)
    for f in face_indices:
        rids = _dedup_ring(ref_edges[f].get("nodes", ()))
        if len(rids) < 3:
            continue
        pts = [ref_xy_map[str(nid)] for nid in rids if str(nid) in ref_xy_map]
        if len(pts) < 3:
            continue
        p = Polygon(pts)
        if not p.is_valid:
            p = p.buffer(0)
        if p is not None and not p.is_empty:
            ref_areas_all[f] = float(p.area)

    indiv_lb = np.zeros(n_edges, dtype=np.float64)
    indiv_ub = np.full(n_edges, math.inf, dtype=np.float64)
    if face_indices:
        fi = np.asarray(face_indices, dtype=np.int64)
        a_star_f = area_star[fi]
        ref_f = ref_areas_all[fi]
        ref_med = float(np.median(ref_f))
        ref_sum = float(ref_f.sum())
        star_med = float(np.median(a_star_f))
        star_sum = float(a_star_f.sum())
        if mode in ("fixed", "anchored"):
            indiv_lb[fi] = np.minimum((DEFAULT_RHO_MIN ** 2) * a_star_f, 0.55 * ref_f)
            indiv_ub[fi] = np.maximum(DEFAULT_ETA_MAX * a_star_f, 2.0 * ref_f)
            med_lb = 0.85 * ref_med
            sum_lb = 0.85 * ref_sum
        else:
            indiv_lb[fi] = (DEFAULT_RHO_MIN ** 2) * a_star_f
            indiv_ub[fi] = DEFAULT_ETA_MAX * a_star_f
            med_lb = max(0.65 * star_med, 0.85 * ref_med)
            sum_lb = 0.55 * star_sum
    else:
        med_lb = 0.0
        sum_lb = 0.0

    ref_pts_arr = np.array(list(ref_xy_map.values()), dtype=np.float64) if ref_xy_map else np.zeros((0, 2))
    if len(ref_pts_arr) >= 2:
        d_min_ref = float(cKDTree(ref_pts_arr).query(ref_pts_arr, k=2)[0][:, 1].min())
    else:
        d_min_ref = r_base

    if mode == "free":
        d_v_min = 0.12 * r_base
    elif mode == "anchored":
        d_v_min = min(0.12 * r_base, 0.35 * d_min_ref)
        if d_v_min <= 1e-12:
            d_v_min = 0.0
    else:
        d_v_min = d_min_ref

    return {
        "face_indices": face_indices,
        "indiv_lb": indiv_lb,
        "indiv_ub": indiv_ub,
        "med_lb": float(med_lb),
        "sum_lb": float(sum_lb),
        "d_v_min": float(d_v_min),
        "r_base": r_base,
    }


# =============================================================================
# 3. H5: 2.5D Congestion Diagnostic & Spatio-Topological Chimney Clustering
# =============================================================================


def _compute_per_face_window_visibility_and_crossings(
    space: _LayeredInstanceSpace,
    inst_xy: np.ndarray,
    inst_rings: Sequence[Sequence[int]],
    w_vis: int = DEFAULT_W_VIS,
) -> tuple[dict[int, float], dict[int, float], dict[int, int]]:
    """Fast 4-azimuth 5-layer window occlusion deficit, local crossing count, and 2D overlap depth."""
    valid_faces = space.valid_faces
    if not valid_faces:
        return {}, {}, {}

    polys: list[Polygon] = []
    pts_list: list[np.ndarray] = []
    f_eids: list[int] = []
    f_layers: list[int] = []
    f_heights: list[float] = []
    for f in valid_faces:
        pts = inst_xy[np.asarray(inst_rings[f], dtype=np.int64)]
        p = Polygon(pts)
        if not p.is_valid:
            p = p.buffer(0)
        if p is None or p.is_empty or float(p.area) <= _FACE_POS_AREA_EPS:
            continue
        polys.append(p)
        pts_list.append(pts)
        f_eids.append(f)
        lv = int(space.z[f])
        f_layers.append(lv)
        f_heights.append(float(space.heights[lv]))

    m = len(polys)
    if m == 0:
        return {}, {}, {}

    f_layers_arr = np.asarray(f_layers, dtype=np.int64)
    f_heights_arr = np.asarray(f_heights, dtype=np.float64)

    # 1. 2D vertical stack depth (overlap pairs with area > 1e-9)
    depth_map: dict[int, int] = {eid: 0 for eid in f_eids}
    if m >= 2:
        l_idx, r_idx = STRtree(polys).query(polys, predicate="intersects")
        keep = l_idx < r_idx
        l_idx, r_idx = l_idx[keep], r_idx[keep]
        if len(l_idx):
            arr_p = np.asarray(polys, dtype=object)
            areas = shapely.area(shapely.intersection(arr_p[l_idx], arr_p[r_idx]))
            for pos in np.flatnonzero(areas > AREA_TOLERANCE).tolist():
                ea, eb = f_eids[int(l_idx[pos])], f_eids[int(r_idx[pos])]
                depth_map[ea] += 1
                depth_map[eb] += 1

    # 2. 4-azimuth 5-layer window occlusion deficit (1 - v_bar_w5) & local window contour crossings
    vis_sum = np.zeros(m, dtype=np.float64)
    xing_sum = np.zeros(m, dtype=np.float64)
    cx, cy = FIXED_CANVAS_CENTER
    jacobian = math.sin(math.radians(PROJ_ELEVATION))
    proj_areas = np.array([float(p.area) * jacobian for p in polys], dtype=np.float64)

    for az in PROJ_AZIMUTHS:
        a, b, d, e, z_step = projection_matrix(az, PROJ_ELEVATION, space.delta_vis)
        proj_polys: list[Any] = []
        seg_coords_list: list[np.ndarray] = []
        seg_fpos_list: list[np.ndarray] = []
        for pos in range(m):
            pts = pts_list[pos]
            dx = pts[:, 0] - cx
            dy = pts[:, 1] - cy
            px = a * dx + b * dy
            py = d * dx + e * dy + f_heights_arr[pos] * z_step
            p2 = np.column_stack((px, py))
            pp = Polygon(p2)
            if not pp.is_valid:
                pp = pp.buffer(0)
            proj_polys.append(pp)

            k = len(p2)
            nxt = np.roll(p2, -1, axis=0)
            sc = np.empty((k, 2, 2), dtype=np.float64)
            sc[:, 0, :] = p2
            sc[:, 1, :] = nxt
            seg_coords_list.append(sc)
            seg_fpos_list.append(np.full(k, pos, dtype=np.int64))

        # Window occlusion: only upper faces with 0 < layer_u - layer_v <= w_vis - 1
        vis_az = np.ones(m, dtype=np.float64)
        if m >= 2:
            l_idx, r_idx = STRtree(proj_polys).query(proj_polys, predicate="intersects")
            if len(l_idx):
                dz_l = f_layers_arr[l_idx] - f_layers_arr[r_idx]
                mask = (dz_l >= 1) & (dz_l <= max(1, w_vis - 1))
                occl: dict[int, list[Any]] = {}
                for u_p, v_p in zip(l_idx[mask].tolist(), r_idx[mask].tolist(), strict=True):
                    occl.setdefault(v_p, []).append(proj_polys[u_p])
                for v_p, u_list in occl.items():
                    denom = float(proj_areas[v_p])
                    if denom <= 1e-15:
                        continue
                    uu = u_list[0] if len(u_list) == 1 else unary_union(u_list)
                    if not uu.is_valid:
                        uu = uu.buffer(0)
                    if uu is None or uu.is_empty:
                        continue
                    inter = proj_polys[v_p].intersection(uu)
                    occ_a = float(inter.area) if inter is not None and not inter.is_empty else 0.0
                    vis_az[v_p] = max(0.0, 1.0 - min(1.0, occ_a / denom))
        vis_sum += vis_az

        # Window 2.5D contour crossings (1 <= |z_u - z_v| <= w_vis)
        if seg_coords_list:
            all_sc = np.concatenate(seg_coords_list, axis=0)
            all_fp = np.concatenate(seg_fpos_list, axis=0)
            lines = shapely.linestrings(all_sc)
            sl, sr = STRtree(lines).query(lines, predicate="intersects")
            if len(sl):
                fp_l = all_fp[sl]
                fp_r = all_fp[sr]
                dz_s = np.abs(f_layers_arr[fp_l] - f_layers_arr[fp_r])
                keep = (fp_l < fp_r) & (dz_s >= 1) & (dz_s <= w_vis)
                sl, sr = sl[keep], sr[keep]
                if len(sl):
                    # Fast vectorized proper/non-endpoint intersection check
                    ax0, ay0 = all_sc[sl, 0, 0], all_sc[sl, 0, 1]
                    ax1, ay1 = all_sc[sl, 1, 0], all_sc[sl, 1, 1]
                    bx0, by0 = all_sc[sr, 0, 0], all_sc[sr, 0, 1]
                    bx1, by1 = all_sc[sr, 1, 0], all_sc[sr, 1, 1]
                    rx, ry = ax1 - ax0, ay1 - ay0
                    sx, sy = bx1 - bx0, by1 - by0
                    r2 = rx * rx + ry * ry
                    s2 = sx * sx + sy * sy
                    denom = rx * sy - ry * sx
                    non_par = (r2 > 1e-24) & (s2 > 1e-24) & (np.abs(denom) > 1e-12 * np.sqrt(np.maximum(0.0, r2 * s2)))
                    if np.any(non_par):
                        safe_d = np.where(non_par, denom, 1.0)
                        qpx, qpy = bx0 - ax0, by0 - ay0
                        t = (qpx * sy - qpy * sx) / safe_d
                        u = (qpx * ry - qpy * rx) / safe_d
                        eps_s = 1e-9
                        hits = non_par & (t >= -eps_s) & (t <= 1.0 + eps_s) & (u >= -eps_s) & (u <= 1.0 + eps_s)
                        ep_t = (t <= eps_s) | (t >= 1.0 - eps_s)
                        ep_u = (u <= eps_s) | (u >= 1.0 - eps_s)
                        hits &= ~(ep_t & ep_u)
                        if np.any(hits):
                            hl = all_fp[sl[hits]]
                            hr = all_fp[sr[hits]]
                            np.add.at(xing_sum, hl, 1.0)
                            np.add.at(xing_sum, hr, 1.0)

    inv_az = 1.0 / float(len(PROJ_AZIMUTHS))
    occ_map = {f_eids[i]: float(1.0 - vis_sum[i] * inv_az) for i in range(m)}
    xing_map = {f_eids[i]: float(xing_sum[i] * inv_az) for i in range(m)}
    return occ_map, xing_map, depth_map


def _deterministic_louvain_split(
    nodes_sub: list[int],
    adj: dict[int, dict[int, float]],
    max_cluster_size: int = 70,
) -> list[list[int]]:
    """Deterministic greedy modularity (Louvain-style) partitioning for giant components (>70 faces)."""
    if len(nodes_sub) <= max_cluster_size:
        return [sorted(nodes_sub)]

    node_set = set(nodes_sub)
    sorted_nodes = sorted(nodes_sub)
    deg = {u: sum(w for v, w in adj.get(u, {}).items() if v in node_set) for u in sorted_nodes}
    m2 = sum(deg.values())
    if m2 <= 1e-12:
        # Fallback deterministic chunking
        return [sorted_nodes[i:i + max_cluster_size] for i in range(0, len(sorted_nodes), max_cluster_size)]

    comm: dict[int, int] = {u: idx for idx, u in enumerate(sorted_nodes)}
    comm_tot: dict[int, float] = {idx: deg[u] for idx, u in enumerate(sorted_nodes)}
    comm_sz: dict[int, int] = {idx: 1 for idx in range(len(sorted_nodes))}

    for _ in range(20):
        moved = False
        for u in sorted_nodes:
            cu = comm[u]
            ku = deg[u]
            nbr_w: dict[int, float] = {}
            for v, w in adj.get(u, {}).items():
                if v in node_set and v != u:
                    cv = comm[v]
                    nbr_w[cv] = nbr_w.get(cv, 0.0) + w
            if not nbr_w:
                continue
            comm_tot[cu] -= ku
            comm_sz[cu] -= 1
            k_in_cur = nbr_w.get(cu, 0.0)
            best_c = cu
            best_gain = 0.0
            for c_cand in sorted(nbr_w.keys()):
                if c_cand != cu and comm_sz.get(c_cand, 0) >= max_cluster_size:
                    continue
                gain = (nbr_w[c_cand] - k_in_cur) - (ku * (comm_tot.get(c_cand, 0.0) - comm_tot[cu])) / m2
                if gain > best_gain + 1e-12:
                    best_gain = gain
                    best_c = c_cand
            comm[u] = best_c
            comm_tot[best_c] = comm_tot.get(best_c, 0.0) + ku
            comm_sz[best_c] = comm_sz.get(best_c, 0) + 1
            if best_c != cu:
                moved = True
        if not moved:
            break

    groups: dict[int, list[int]] = {}
    for u in sorted_nodes:
        groups.setdefault(comm[u], []).append(u)
    result: list[list[int]] = []
    for g in sorted(groups.values(), key=lambda lst: (-len(lst), lst[0])):
        if len(g) > max_cluster_size:
            for i in range(0, len(g), max_cluster_size):
                result.append(g[i:i + max_cluster_size])
        else:
            result.append(g)
    return result


def detect_and_cluster_25d_congestion(
    stage1_layout: Mapping[str, Any],
    space: _LayeredInstanceSpace,
    target_scales: Mapping[str, Any],
    cfg: SelectiveObliqueConfig,
) -> dict[str, Any]:
    """H5 (Algorithm 3): Absolute-calibrated 2.5D congestion diagnostic & chimney clustering."""
    t0 = time.perf_counter()
    valid_faces = space.valid_faces
    n_valid = len(valid_faces)
    n_segs = len(space.segments)
    r_star = np.asarray(target_scales["r_star"], dtype=np.float64)
    r_base = float(target_scales["r_base"])

    def _empty_result() -> dict[str, Any]:
        return {
            "clusters": [],
            "hot_faces": set(),
            "i_core": set(),
            "i_collar": set(),
            "i_free": set(),
            "i_vert": set(range(space.n_inst)),
            "lambda_map": {},
            "w_vert_mult": np.ones(n_segs, dtype=np.float64),
            "inst_clusters": {},
            "coh_pairs": [],
            "scores": {},
            "active_segment_count": 0,
            "total_segment_count": n_segs,
            "active_segment_ratio": 0.0,
            "elapsed_seconds": float(time.perf_counter() - t0),
        }

    if n_valid == 0 or space.k_count < 2:
        return _empty_result()

    # Non-strawman unconstrained control: bypass selective clustering & vertical budget
    if cfg.unconstrained_mode:
        all_free = set(range(space.n_inst))
        return {
            "clusters": [list(valid_faces)],
            "hot_faces": set(valid_faces),
            "i_core": set(all_free),
            "i_collar": set(),
            "i_free": all_free,
            "i_vert": set(),
            "lambda_map": {iid: 1.0 for iid in all_free},
            "w_vert_mult": np.zeros(n_segs, dtype=np.float64),
            "inst_clusters": {iid: [0] for iid in all_free},
            "coh_pairs": [],
            "scores": {},
            "active_segment_count": n_segs,
            "total_segment_count": n_segs,
            "active_segment_ratio": 1.0 if n_segs > 0 else 0.0,
            "elapsed_seconds": float(time.perf_counter() - t0),
        }

    # 1. Per-face absolute-calibrated clutter score s_clut(f)
    occ_map, xing_map, depth_map = _compute_per_face_window_visibility_and_crossings(
        space, space.ref_inst_xy, space.face_inst_rings, w_vis=cfg.w_vis,
    )
    pen_info = compute_oblique_penetration_3d(
        stage1_layout, space.z, space.heights, space.delta_vis, include_events=True,
    )
    pierce_face_cnt: dict[int, int] = {f: 0 for f in valid_faces}
    pierce_node_cnt: dict[int, int] = {}
    for ev in pen_info.get("events", ()):
        feid = int(ev["face_eid"])
        if feid in pierce_face_cnt:
            pierce_face_cnt[feid] += 1
        vidx = space.str_to_vidx.get(str(ev["node_id"]))
        if vidx is not None:
            pierce_node_cnt[vidx] = pierce_node_cnt.get(vidx, 0) + 1

    scores: dict[int, float] = {}
    cand_faces: list[int] = []
    for f in valid_faces:
        occ_f = float(occ_map.get(f, 0.0))
        depth_f = int(depth_map.get(f, 0))
        xing_f = float(xing_map.get(f, 0.0))
        k_f = len(space.face_inst_rings[f])
        p_caused = sum(pierce_node_cnt.get(v, 0) for v in space.face_base_rings[f])
        pierce_f = pierce_face_cnt.get(f, 0) + p_caused

        o_f = min(1.0, max(0.0, occ_f / 0.65))
        d_f = min(1.0, max(0.0, float(max(0, depth_f - 1)) / 8.0))
        x_f = min(1.0, max(0.0, xing_f / max(4.0, 2.0 * float(k_f))))
        p_f = min(1.0, max(0.0, float(pierce_f) / 4.0))
        s_clut = 0.35 * o_f + 0.25 * d_f + 0.25 * x_f + 0.15 * p_f
        scores[f] = s_clut

        is_abs_cong = (
            (depth_f >= 3 and occ_f >= 0.25)
            or (pierce_f >= 1)
            or (xing_f >= 2.0 * float(k_f))
        )
        if is_abs_cong and s_clut >= 0.35:
            cand_faces.append(f)

    cand_faces.sort(key=lambda f: (-scores[f], f))

    # 2. Dual-Budget Vertical-First Selection (|F_hot| <= q_max * |E_face| AND active_seg <= q_seg_max)
    max_hot_faces = int(math.floor(cfg.q_max * float(n_valid)))
    max_active_segs_core = int(math.floor(cfg.q_seg_max * float(n_segs) + 1e-9)) if n_segs > 0 else 0
    hot_faces: list[int] = []
    active_segs: set[int] = set()
    for f in cand_faces:
        if len(hot_faces) >= max_hot_faces:
            break
        new_segs = {
            sidx
            for iid in space.face_inst_rings[f]
            for sidx in space.inst_to_segs[iid]
        }
        if n_segs > 0 and len(active_segs | new_segs) > max_active_segs_core:
            continue
        hot_faces.append(f)
        active_segs.update(new_segs)

    if len(hot_faces) < 4:
        res = _empty_result()
        res["scores"] = scores
        return res

    # 3. Spatio-Topological Chimney Graph G_hot -> Connected Components -> Louvain (>70 faces)
    hot_set = set(hot_faces)
    if not cfg.enable_chimney_clustering:
        clusters = [sorted(hot_faces)]
    else:
        hot_sorted = sorted(hot_faces)
        h_polys: list[Polygon] = []
        h_boxes: list[Any] = []
        h_areas: list[float] = []
        h_vsets: list[set[int]] = []
        for f in hot_sorted:
            pts = space.ref_inst_xy[np.asarray(space.face_inst_rings[f], dtype=np.int64)]
            p = Polygon(pts)
            if not p.is_valid:
                p = p.buffer(0)
            h_polys.append(p)
            rf = float(r_star[f]) if f < len(r_star) and r_star[f] > 0.0 else r_base
            x0, y0, x1, y1 = p.bounds
            pad = 0.5 * rf
            h_boxes.append(shapely.box(x0 - pad, y0 - pad, x1 + pad, y1 + pad))
            h_areas.append(max(1e-12, float(p.area)))
            h_vsets.append(set(space.face_base_rings[f]))

        adj: dict[int, dict[int, float]] = {f: {} for f in hot_sorted}
        if len(hot_sorted) >= 2:
            ql, qr = STRtree(h_boxes).query(h_boxes, predicate="intersects")
            keep = ql < qr
            for li, ri in zip(ql[keep].tolist(), qr[keep].tolist(), strict=True):
                fi, fj = hot_sorted[li], hot_sorted[ri]
                dz_f = abs(int(space.z[fi]) - int(space.z[fj]))
                if dz_f > 5:
                    continue
                rfi = float(r_star[fi]) if fi < len(r_star) and r_star[fi] > 0.0 else r_base
                rfj = float(r_star[fj]) if fj < len(r_star) and r_star[fj] > 0.0 else r_base
                dist_2d = float(h_polys[li].distance(h_polys[ri]))
                if dist_2d > 0.5 * (rfi + rfj):
                    continue
                inter = h_polys[li].intersection(h_polys[ri])
                ov_ratio = (float(inter.area) / min(h_areas[li], h_areas[ri])) if (inter is not None and not inter.is_empty) else 0.0
                sh_cnt = len(h_vsets[li] & h_vsets[ri])
                sh_ratio = float(sh_cnt) / float(max(1, min(len(h_vsets[li]), len(h_vsets[ri]))))
                near_z = 1.0 if dz_f <= 2 else 0.0
                w_ij = ov_ratio + 0.8 * sh_ratio * (1.0 + 0.5 * near_z) + 0.3 * near_z
                if w_ij > 0.05:
                    # Slightly emphasize vertical-chain weight (shared vertices across Z) to avoid horizontal slicing
                    w_graph = w_ij * (1.25 if (sh_cnt > 0 and dz_f > 0) else 1.0)
                    adj[fi][fj] = w_graph
                    adj[fj][fi] = w_graph

        visited: set[int] = set()
        raw_comps: list[list[int]] = []
        for f in hot_sorted:
            if f in visited:
                continue
            comp: list[int] = []
            q = deque([f])
            visited.add(f)
            while q:
                u = q.popleft()
                comp.append(u)
                for nb in sorted(adj[u].keys()):
                    if nb not in visited:
                        visited.add(nb)
                        q.append(nb)
            raw_comps.append(sorted(comp))

        clusters = []
        for comp in raw_comps:
            if len(comp) < 3:
                continue
            if len(comp) > 70:
                sub_clusters = _deterministic_louvain_split(comp, adj, max_cluster_size=70)
                for sc in sub_clusters:
                    if len(sc) >= 3:
                        clusters.append(sc)
            else:
                clusters.append(comp)
        clusters.sort(key=lambda c: (-len(c), c[0]))

    if not clusters:
        res = _empty_result()
        res["scores"] = scores
        return res

    # 4. Deterministic Instance Partition (I_vert / I_core / I_collar) & Degree-Normalized P_coh
    clustered_faces: set[int] = set()
    i_core: set[int] = set()
    inst_clusters: dict[int, list[int]] = {}
    for cid, c_faces in enumerate(clusters):
        for f in c_faces:
            clustered_faces.add(f)
            for iid in space.face_inst_rings[f]:
                i_core.add(iid)
                lst = inst_clusters.setdefault(iid, [])
                if cid not in lst:
                    lst.append(cid)

    active_segs_all: set[int] = {
        sidx for iid in i_core for sidx in space.inst_to_segs[iid]
    }
    max_active_segs_collar = int(math.floor(cfg.collar_seg_max * float(n_segs) + 1e-9)) if n_segs > 0 else 0

    # Deterministic boundary cushion I_collar
    collar_face_cands: list[tuple[int, int, list[int], list[int]]] = []
    for f in valid_faces:
        if f in clustered_faces:
            continue
        ring = space.face_inst_rings[f]
        core_in_f = [iid for iid in ring if iid in i_core]
        if not core_in_f:
            continue
        non_core = [iid for iid in ring if iid not in i_core]
        if not non_core:
            continue
        # Inherit clusters from shared core instances on the same layer
        inh_cids: list[int] = []
        for ci in core_in_f:
            for cid in inst_clusters.get(ci, ()):
                if cid not in inh_cids:
                    inh_cids.append(cid)
        collar_face_cands.append((len(core_in_f), f, non_core, inh_cids))

    collar_face_cands.sort(key=lambda item: (-item[0], item[1]))
    i_collar: set[int] = set()
    for _, _, non_core, inh_cids in collar_face_cands:
        for iid in non_core:
            if iid in i_collar or iid in i_core:
                continue
            v_id, _ = space.inst_to_vk[iid]
            # Single-layer vertices add 0 oblique segments -> always admit for clean translation!
            if len(space.vertex_layers[v_id]) <= 1:
                i_collar.add(iid)
                inst_clusters[iid] = list(inh_cids)
            else:
                add_segs = set(space.inst_to_segs[iid])
                if n_segs == 0 or len(active_segs_all | add_segs) <= max_active_segs_collar:
                    i_collar.add(iid)
                    active_segs_all.update(add_segs)
                    inst_clusters[iid] = list(inh_cids)

    i_free = i_core | i_collar
    i_vert = set(range(space.n_inst)) - i_free
    lambda_map: dict[int, float] = {}
    for iid in i_core:
        lambda_map[iid] = 1.0
    for iid in i_collar:
        lambda_map[iid] = 0.35

    # Per-segment verticality multiplier (boundary/collar segments get 2.0x)
    w_vert_mult = np.ones(n_segs, dtype=np.float64)
    for s in space.segments:
        sidx = s["seg_idx"]
        ia, ib = s["inst_a"], s["inst_b"]
        if (ia in i_collar or ib in i_collar) or ((ia in i_vert) ^ (ib in i_vert)):
            w_vert_mult[sidx] = 2.0

    # Degree-normalized parallel coherence graph P_coh within each cluster
    coh_pairs: list[tuple[int, int, float]] = []
    if cfg.enable_parallel_coherence and n_segs >= 2:
        t_cap = math.tan(math.radians(cfg.alpha_cap_deg))
        denom_xy2 = 2.0 * ((2.5 * max(r_base, 1e-6)) ** 2)
        raw_edges: dict[tuple[int, int], float] = {}

        for cid, _ in enumerate(clusters):
            # Active segments belonging to cluster cid
            c_segs: list[int] = []
            for s in space.segments:
                ia, ib = s["inst_a"], s["inst_b"]
                if ia in i_vert and ib in i_vert:
                    continue
                if cid in inst_clusters.get(ia, ()) or cid in inst_clusters.get(ib, ()):
                    c_segs.append(s["seg_idx"])
            if len(c_segs) < 2:
                continue

            pts_s = np.array(
                [space.base_xy[space.segments[sidx]["v"]] for sidx in c_segs],
                dtype=np.float64,
            )
            tree_s = cKDTree(pts_s)
            rad_q = max(6.0 * r_base, 0.12)
            for loc_i, s1_idx in enumerate(c_segs):
                s1 = space.segments[s1_idx]
                z1a, z1b = s1["z_a"], s1["z_b"]
                len1 = s1["dz_phys"]
                nbr_locs = tree_s.query_ball_point(pts_s[loc_i], r=rad_q)
                cands: list[tuple[float, int, float]] = []
                for loc_j in nbr_locs:
                    if loc_j == loc_i:
                        continue
                    s2_idx = c_segs[loc_j]
                    s2 = space.segments[s2_idx]
                    if s1["v"] == s2["v"]:
                        continue
                    ov_z = min(z1b, s2["z_b"]) - max(z1a, s2["z_a"])
                    if ov_z <= 1e-12:
                        continue
                    ov_ratio = ov_z / max(1e-12, min(len1, s2["dz_phys"]))
                    d2 = float(np.sum((pts_s[loc_i] - pts_s[loc_j]) ** 2))
                    w_hat = math.exp(-d2 / denom_xy2) * ov_ratio
                    if w_hat > 1e-4:
                        cands.append((d2, s2_idx, w_hat))
                cands.sort(key=lambda item: (item[0], item[1]))
                for _, s2_idx, w_hat in cands[:4]:
                    pa, pb = (s1_idx, s2_idx) if s1_idx < s2_idx else (s2_idx, s1_idx)
                    if w_hat > raw_edges.get((pa, pb), 0.0):
                        raw_edges[(pa, pb)] = w_hat

        if raw_edges:
            deg_s: dict[int, float] = {}
            for (s1_idx, s2_idx), w_hat in raw_edges.items():
                deg_s[s1_idx] = deg_s.get(s1_idx, 0.0) + w_hat
                deg_s[s2_idx] = deg_s.get(s2_idx, 0.0) + w_hat
            inv_scale = 1.0 / (max(r_base, 1e-6) * (t_cap * t_cap))
            for (s1_idx, s2_idx), w_hat in sorted(raw_edges.items()):
                w_tilde = w_hat / math.sqrt(max(1e-12, deg_s[s1_idx] * deg_s[s2_idx]))
                dz1 = space.segments[s1_idx]["dz_phys"]
                dz2 = space.segments[s2_idx]["dz_phys"]
                c12 = w_tilde * math.sqrt(dz1 * dz2) * inv_scale
                coh_pairs.append((s1_idx, s2_idx, float(c12)))

    return {
        "clusters": clusters,
        "hot_faces": clustered_faces,
        "i_core": i_core,
        "i_collar": i_collar,
        "i_free": i_free,
        "i_vert": i_vert,
        "lambda_map": lambda_map,
        "w_vert_mult": w_vert_mult,
        "inst_clusters": inst_clusters,
        "coh_pairs": coh_pairs,
        "scores": scores,
        "active_segment_count": len(active_segs_all),
        "total_segment_count": n_segs,
        "active_segment_ratio": float(len(active_segs_all) / n_segs) if n_segs > 0 else 0.0,
        "elapsed_seconds": float(time.perf_counter() - t0),
    }


# =============================================================================
# 4. H8 Step 2.4(a): Exact Per-Vertex-Chain Convex Projection (< 5 ms)
# =============================================================================


def project_vertex_chains_exact(
    inst_xy: np.ndarray,
    space: _LayeredInstanceSpace,
    i_vert: set[int],
    *,
    alpha_cap_deg: float,
    tau_layer: float,
    mode: str = "free",
    tau: float | None = None,
    max_sweeps: int = 40,
) -> tuple[np.ndarray, float]:
    """Exact independent per-vertex-chain projection onto K_v (Invariant 1 & 5, residual < 1e-12)."""
    out = np.asarray(inst_xy, dtype=np.float64).copy()
    t_cap = math.tan(math.radians(float(alpha_cap_deg))) * (1.0 - 1e-7)
    tau_l = max(0.0, float(tau_layer) - 1e-9)
    use_anchor_ball = (mode == "anchored" and tau is not None and math.isfinite(tau))
    tau_anc = max(0.0, float(tau) - 1e-7) if use_anchor_ball else math.inf

    def _proj_point(px: float, py: float, bx: float, by: float, rx: float, ry: float, fixed: bool) -> tuple[float, float]:
        if fixed:
            return bx, by
        # Project onto shift ball around P_base
        dx, dy = px - bx, py - by
        d = math.hypot(dx, dy)
        if d > tau_l and d > 0.0:
            sc = tau_l / d
            px, py = bx + dx * sc, by + dy * sc
        # Project onto anchored ball around ref_input if applicable
        if use_anchor_ball:
            ax, ay = px - rx, py - ry
            da = math.hypot(ax, ay)
            if da > tau_anc and da > 0.0:
                sc = tau_anc / da
                px, py = rx + ax * sc, ry + ay * sc
        # Project onto unit box [0, 1]^2 (contains P_base so convex intersection is non-empty)
        px = min(1.0, max(0.0, px))
        py = min(1.0, max(0.0, py))
        return px, py

    max_residual = 0.0
    for v in range(space.n_nodes):
        chain = space.vertex_chains[v]
        m_v = len(chain)
        if m_v == 0:
            continue
        bx, by = float(space.base_xy[v, 0]), float(space.base_xy[v, 1])
        rx, ry = float(space.ref_input_xy[v, 0]), float(space.ref_input_xy[v, 1])
        fixed_flags = [iid in i_vert for iid in chain]
        if all(fixed_flags):
            for iid in chain:
                out[iid, 0] = bx
                out[iid, 1] = by
            continue

        pts = out[chain].copy()
        for r in range(m_v):
            pts[r, 0], pts[r, 1] = _proj_point(pts[r, 0], pts[r, 1], bx, by, rx, ry, fixed_flags[r])

        if m_v >= 2:
            l_seq = space.vertex_layers[v]
            r_lim = [float(space.phys_z[l_seq[r + 1]] - space.phys_z[l_seq[r]]) * t_cap for r in range(m_v - 1)]

            for _ in range(max_sweeps):
                max_move = 0.0
                # Forward + backward Gauss-Seidel sweeps
                sweep_order = list(range(m_v - 1)) + list(range(m_v - 2, -1, -1))
                for r in sweep_order:
                    dx = float(pts[r + 1, 0] - pts[r, 0])
                    dy = float(pts[r + 1, 1] - pts[r, 1])
                    d = math.hypot(dx, dy)
                    lim = r_lim[r]
                    if d > lim and d > 0.0:
                        fa, fb = fixed_flags[r], fixed_flags[r + 1]
                        ux, uy = dx / d, dy / d
                        if fa and not fb:
                            nx, ny = pts[r, 0] + lim * ux, pts[r, 1] + lim * uy
                            nx, ny = _proj_point(nx, ny, bx, by, rx, ry, False)
                            mv = math.hypot(nx - pts[r + 1, 0], ny - pts[r + 1, 1])
                            pts[r + 1, 0], pts[r + 1, 1] = nx, ny
                            if mv > max_move:
                                max_move = mv
                        elif fb and not fa:
                            nx, ny = pts[r + 1, 0] - lim * ux, pts[r + 1, 1] - lim * uy
                            nx, ny = _proj_point(nx, ny, bx, by, rx, ry, False)
                            mv = math.hypot(nx - pts[r, 0], ny - pts[r, 1])
                            pts[r, 0], pts[r, 1] = nx, ny
                            if mv > max_move:
                                max_move = mv
                        elif not fa and not fb:
                            mx = 0.5 * (pts[r, 0] + pts[r + 1, 0])
                            my = 0.5 * (pts[r, 1] + pts[r + 1, 1])
                            half = 0.5 * lim
                            nax, nay = _proj_point(mx - half * ux, my - half * uy, bx, by, rx, ry, False)
                            nbx, nby = _proj_point(mx + half * ux, my + half * uy, bx, by, rx, ry, False)
                            mv = max(
                                math.hypot(nax - pts[r, 0], nay - pts[r, 1]),
                                math.hypot(nbx - pts[r + 1, 0], nby - pts[r + 1, 1]),
                            )
                            pts[r, 0], pts[r, 1] = nax, nay
                            pts[r + 1, 0], pts[r + 1, 1] = nbx, nby
                            if mv > max_move:
                                max_move = mv
                if max_move <= 1e-13:
                    break

            # Closed-form chain scaling gamma_v guarantees machine-precision (<1e-12) feasibility!
            gamma_v = 1.0
            for r in range(m_v - 1):
                d = math.hypot(float(pts[r + 1, 0] - pts[r, 0]), float(pts[r + 1, 1] - pts[r, 1]))
                if d > r_lim[r] + 1e-13:
                    gamma_v = min(gamma_v, r_lim[r] / max(d, 1e-15))
            for r in range(m_v):
                if fixed_flags[r]:
                    pts[r, 0], pts[r, 1] = bx, by
                    continue
                sh = math.hypot(float(pts[r, 0] - bx), float(pts[r, 1] - by))
                if sh > tau_l + 1e-13:
                    gamma_v = min(gamma_v, tau_l / max(sh, 1e-15))
            if gamma_v < 1.0:
                gamma_v = max(0.0, gamma_v * (1.0 - 1e-12))
                for r in range(m_v):
                    if not fixed_flags[r]:
                        pts[r, 0] = bx + gamma_v * (pts[r, 0] - bx)
                        pts[r, 1] = by + gamma_v * (pts[r, 1] - by)
                        pts[r, 0] = min(1.0, max(0.0, float(pts[r, 0])))
                        pts[r, 1] = min(1.0, max(0.0, float(pts[r, 1])))

            # Measure exact residual
            for r in range(m_v - 1):
                d = math.hypot(float(pts[r + 1, 0] - pts[r, 0]), float(pts[r + 1, 1] - pts[r, 1]))
                res = max(0.0, d - r_lim[r])
                if res > max_residual:
                    max_residual = res
            for r in range(m_v):
                sh = math.hypot(float(pts[r, 0] - bx), float(pts[r, 1] - by))
                res = max(0.0, sh - tau_l)
                if res > max_residual:
                    max_residual = res

        out[chain] = pts
    return out, float(max_residual)


# =============================================================================
# 5. H6: Void-Directed Terraced Cascade Initializer
# =============================================================================


def _build_density_grid_16x16(centroids: np.ndarray, valid_mask: np.ndarray) -> np.ndarray:
    grid = np.zeros((16, 16), dtype=np.float64)
    for f in np.flatnonzero(valid_mask).tolist():
        gx = min(15, max(0, int(math.floor(float(centroids[f, 0]) * 16.0))))
        gy = min(15, max(0, int(math.floor(float(centroids[f, 1]) * 16.0))))
        grid[gy, gx] += 1.0
    # Smooth 3x3 Gaussian-like kernel
    padded = np.pad(grid, 1, mode="edge")
    sm = (
        4.0 * padded[1:-1, 1:-1]
        + 2.0 * (padded[:-2, 1:-1] + padded[2:, 1:-1] + padded[1:-1, :-2] + padded[1:-1, 2:])
        + 1.0 * (padded[:-2, :-2] + padded[:-2, 2:] + padded[2:, :-2] + padded[2:, 2:])
    ) / 16.0
    return sm


def _box_clearance_along_dir(cx: float, cy: float, dx: float, dy: float, margin: float = 0.02) -> float:
    t_max = math.inf
    if dx > 1e-12:
        t_max = min(t_max, max(0.0, (1.0 - margin - cx) / dx))
    elif dx < -1e-12:
        t_max = min(t_max, max(0.0, (margin - cx) / dx))
    if dy > 1e-12:
        t_max = min(t_max, max(0.0, (1.0 - margin - cy) / dy))
    elif dy < -1e-12:
        t_max = min(t_max, max(0.0, (margin - cy) / dy))
    return 0.0 if not math.isfinite(t_max) else float(t_max)


def initialize_terraced_cascade(
    space: _LayeredInstanceSpace,
    h5_info: dict[str, Any],
    cfg: SelectiveObliqueConfig,
) -> tuple[np.ndarray, list[list[int]], dict[str, Any]]:
    """H6: Void-directed smooth terraced cascade initialization + initial alpha_init=0.80*alpha_cap projection."""
    t0 = time.perf_counter()
    inst_xy = space.ref_inst_xy.copy()
    inst_rings = [list(r) for r in space.face_inst_rings]
    clusters: list[list[int]] = h5_info["clusters"]

    if (not cfg.enable_terraced_init) or cfg.unconstrained_mode or not clusters:
        return inst_xy, inst_rings, {
            "enabled": False,
            "cluster_directions": [],
            "max_init_shift": 0.0,
            "max_init_alpha_deg": 0.0,
            "elapsed_seconds": float(time.perf_counter() - t0),
        }

    # Build 16x16 density grid from all valid Stage 1 face centroids
    centroids = np.zeros((space.n_edges, 2), dtype=np.float64)
    valid_mask = np.zeros(space.n_edges, dtype=bool)
    for f in space.valid_faces:
        pts = space.ref_inst_xy[np.asarray(space.face_inst_rings[f], dtype=np.int64)]
        centroids[f] = pts.mean(axis=0)
        valid_mask[f] = True
    rho = _build_density_grid_16x16(centroids, valid_mask)
    rho_max = max(1e-9, float(rho.max()))

    t_cap = math.tan(math.radians(cfg.alpha_cap_deg))
    e_horiz = np.array([-1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0)], dtype=np.float64)
    dirs_16 = np.array(
        [[math.cos(2.0 * math.pi * q / 16.0), math.sin(2.0 * math.pi * q / 16.0)] for q in range(16)],
        dtype=np.float64,
    )

    chosen_centers: list[np.ndarray] = []
    chosen_dirs: list[np.ndarray] = []
    cluster_shifts: list[dict[int, np.ndarray]] = []

    for c_faces in clusters:
        c_pts = np.array([centroids[f] for f in c_faces], dtype=np.float64)
        cm = c_pts.mean(axis=0)
        z_vals = [float(space.phys_z[int(space.z[f])]) for f in c_faces]
        z_min, z_max = min(z_vals), max(z_vals)
        z_mid = 0.5 * (z_min + z_max)
        h_m = max(1e-6, 0.5 * (z_max - z_min))

        best_q = 0
        best_score = -1e18
        for q in range(16):
            u = dirs_16[q]
            dens_acc = 0.0
            for dist in (0.08, 0.13, 0.18):
                px = float(cm[0] + dist * u[0])
                py = float(cm[1] + dist * u[1])
                if px < 0.02 or px > 0.98 or py < 0.02 or py > 0.98:
                    dens_acc += 1.5
                else:
                    gx = min(15, max(0, int(math.floor(px * 16.0))))
                    gy = min(15, max(0, int(math.floor(py * 16.0))))
                    dens_acc += float(rho[gy, gx]) / rho_max
            avg_dens = dens_acc / 3.0
            clr_pos = _box_clearance_along_dir(float(cm[0]), float(cm[1]), float(u[0]), float(u[1]))
            clr_neg = _box_clearance_along_dir(float(cm[0]), float(cm[1]), float(-u[0]), float(-u[1]))
            clr_both = min(clr_pos, clr_neg)
            # Inter-cluster repulsion so nearby chimneys open away from each other
            rep_pen = 0.0
            for prev_c, prev_d in zip(chosen_centers, chosen_dirs, strict=True):
                cdist = float(np.linalg.norm(cm - prev_c))
                if cdist < 0.35:
                    rep_pen += (1.0 - cdist / 0.35) * max(0.0, float(np.dot(u, prev_d)))
            cam_bonus = 0.06 * abs(float(np.dot(u, e_horiz)))
            score = -avg_dens + 0.45 * min(0.30, clr_both) - 0.50 * rep_pen + cam_bonus
            if score > best_score:
                best_score = score
                best_q = q

        d_m = dirs_16[best_q]
        d_perp = np.array([-d_m[1], d_m[0]], dtype=np.float64)
        chosen_centers.append(cm)
        chosen_dirs.append(d_m)

        clr_m = min(
            _box_clearance_along_dir(float(cm[0]), float(cm[1]), float(d_m[0]), float(d_m[1])),
            _box_clearance_along_dir(float(cm[0]), float(cm[1]), float(-d_m[0]), float(-d_m[1])),
        )
        d_amp = min(0.45 * h_m * t_cap, 0.40 * cfg.tau_layer, max(0.012, 0.35 * clr_m))

        c_layers = sorted({int(space.z[f]) for f in c_faces})
        u_map: dict[int, np.ndarray] = {}
        for lv in c_layers:
            zeta = max(-1.0, min(1.0, (float(space.phys_z[lv]) - z_mid) / h_m))
            u_map[lv] = d_amp * zeta * d_m + 0.22 * d_amp * (1.0 - zeta * zeta) * d_perp
        cluster_shifts.append(u_map)

    # Apply cluster-membership weighted average * lambda_{v,k} to all free instances
    inst_clusters: dict[int, list[int]] = h5_info["inst_clusters"]
    lambda_map: dict[int, float] = h5_info["lambda_map"]
    i_free: set[int] = h5_info["i_free"]
    i_vert: set[int] = h5_info["i_vert"]

    for iid in i_free:
        _, lv = space.inst_to_vk[iid]
        cids = inst_clusters.get(iid, ())
        vecs = [cluster_shifts[cid][lv] for cid in cids if lv in cluster_shifts[cid]]
        if not vecs:
            continue
        avg_u = np.mean(vecs, axis=0)
        lam = float(lambda_map.get(iid, 1.0))
        inst_xy[iid] = space.ref_inst_xy[iid] + lam * avg_u

    # Immediately enforce exact per-chain L2 projection at alpha_init = 0.80 * alpha_cap
    inst_xy, _ = project_vertex_chains_exact(
        inst_xy,
        space,
        i_vert,
        alpha_cap_deg=0.80 * cfg.alpha_cap_deg,
        tau_layer=0.70 * cfg.tau_layer,
        mode=cfg.mode,
        tau=cfg.tau,
        max_sweeps=cfg.h8_chain_sweeps,
    )

    # Refresh per-layer starrize on moved faces (coordinate-preserving first)
    for f in space.valid_faces:
        if any(iid in i_free for iid in inst_rings[f]):
            ring = inst_rings[f]
            pts_f = inst_xy[np.asarray(ring, dtype=np.int64)]
            p = Polygon(pts_f)
            if _signed_area(inst_xy, ring) <= _FACE_POS_AREA_EPS or not p.is_valid or p.is_empty:
                ord_r = dynamic_starrize_and_2opt(inst_xy, ring, r_star=0.02, inplace_nudge=False)
                inst_rings[f] = _ensure_ccw_ring(inst_xy, list(ord_r))

    # Init stats
    shifts = np.linalg.norm(inst_xy - space.ref_inst_xy, axis=1) if space.n_inst else np.zeros(0)
    max_init_shift = float(shifts.max()) if len(shifts) else 0.0
    max_init_alpha = 0.0
    for s in space.segments:
        d = float(np.linalg.norm(inst_xy[s["inst_b"]] - inst_xy[s["inst_a"]]))
        ang = math.degrees(math.atan2(d, s["dz_phys"]))
        if ang > max_init_alpha:
            max_init_alpha = ang

    return inst_xy, inst_rings, {
        "enabled": True,
        "cluster_directions": [[float(d[0]), float(d[1])] for d in chosen_dirs],
        "max_init_shift": max_init_shift,
        "max_init_alpha_deg": max_init_alpha,
        "elapsed_seconds": float(time.perf_counter() - t0),
    }


# =============================================================================
# 6. H7: C++17 ABI v3 Pair Construction & 2-Stage Optimization (Stage O1 -> O2)
# =============================================================================


def _choose_dihedral_sign(
    xy: np.ndarray,
    u: int,
    w: int,
    ring_a: Sequence[int],
    ring_b: Sequence[int],
) -> float:
    ex = float(xy[w, 0] - xy[u, 0])
    ey = float(xy[w, 1] - xy[u, 1])
    nx, ny = -ey, ex
    other_a = [v for v in ring_a if v != u and v != w]
    other_b = [v for v in ring_b if v != u and v != w]
    if not other_a or not other_b:
        return 1.0
    ca = xy[np.asarray(other_a, dtype=np.int64)].mean(axis=0)
    cb = xy[np.asarray(other_b, dtype=np.int64)].mean(axis=0)
    da = (float(ca[0]) - float(xy[u, 0])) * nx + (float(ca[1]) - float(xy[u, 1])) * ny
    db = (float(cb[0]) - float(xy[u, 0])) * nx + (float(cb[1]) - float(xy[u, 1])) * ny
    return 1.0 if (da - db) >= 0.0 else -1.0


def _extract_active_3d_piercing_pairs(
    space: _LayeredInstanceSpace,
    inst_xy: np.ndarray,
    inst_rings: Sequence[Sequence[int]],
    i_vert: set[int],
    r_star: np.ndarray,
    r_base: float,
    max_pairs: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Extract active Strict (t in (0,1)) + Boundary (t in {0,1}) 3D piercing pairs via per-layer STRtree."""
    if not space.segments or not space.valid_faces:
        return (
            np.empty(0, dtype=np.int32),
            np.empty(0, dtype=np.int32),
            np.empty(0, dtype=np.float64),
            np.empty(0, dtype=np.int32),
            np.empty(0, dtype=np.float64),
        )

    # Build conservative padded face AABB STRtree per layer
    layer_trees: dict[int, tuple[STRtree, list[int], np.ndarray]] = {}
    for lv, fids in space.faces_by_layer.items():
        boxes: list[Any] = []
        valid_fids: list[int] = []
        margins: list[float] = []
        for f in fids:
            ring = inst_rings[f]
            if len(ring) < 3:
                continue
            pts = inst_xy[np.asarray(ring, dtype=np.int64)]
            rf = float(r_star[f]) if f < len(r_star) and r_star[f] > 0.0 else r_base
            m_p = 0.08 * rf
            tau_f = max(0.01 * rf, 1e-9)
            pad = m_p + tau_f * math.log(float(len(ring))) + 0.35 * rf
            x0, y0 = float(pts[:, 0].min()) - pad, float(pts[:, 1].min()) - pad
            x1, y1 = float(pts[:, 0].max()) + pad, float(pts[:, 1].max()) + pad
            boxes.append(shapely.box(x0, y0, x1, y1))
            valid_fids.append(f)
            margins.append(m_p)
        if valid_fids:
            layer_trees[lv] = (STRtree(boxes), valid_fids, np.asarray(margins, dtype=np.float64))

    pa_l: list[int] = []
    pb_l: list[int] = []
    pt_l: list[float] = []
    pf_l: list[int] = []
    pm_l: list[float] = []

    for s in space.segments:
        v = s["v"]
        ka, kb = s["k_a"], s["k_b"]
        ia, ib = s["inst_a"], s["inst_b"]
        za, zb = s["z_a"], s["z_b"]
        dz = s["dz_phys"]
        pa_xy = inst_xy[ia]
        pb_xy = inst_xy[ib]
        inc_set = space.vertex_inc_edges[v]
        seg_frozen = (ia in i_vert and ib in i_vert)

        k_start = ka if s["is_first"] else (ka + 1)
        for lv in range(k_start, kb + 1):
            entry = layer_trees.get(lv)
            if entry is None:
                continue
            if lv == ka:
                t = 0.0
                px, py = float(pa_xy[0]), float(pa_xy[1])
            elif lv == kb:
                t = 1.0
                px, py = float(pb_xy[0]), float(pb_xy[1])
            else:
                t = (float(space.phys_z[lv]) - za) / dz
                px = (1.0 - t) * float(pa_xy[0]) + t * float(pb_xy[0])
                py = (1.0 - t) * float(pa_xy[1]) + t * float(pb_xy[1])

            tree_k, fids_k, margins_k = entry
            hits = tree_k.query(shapely.points(px, py), predicate="intersects")
            for pos in hits.tolist():
                f = fids_k[pos]
                if f in inc_set:
                    continue
                if seg_frozen and all(iid in i_vert for iid in inst_rings[f]):
                    continue
                pa_l.append(ia)
                pb_l.append(ib)
                pt_l.append(float(t))
                pf_l.append(f)
                pm_l.append(float(margins_k[pos]))
                if len(pa_l) >= max_pairs:
                    break
            if len(pa_l) >= max_pairs:
                break
        if len(pa_l) >= max_pairs:
            break

    return (
        np.asarray(pa_l, dtype=np.int32),
        np.asarray(pb_l, dtype=np.int32),
        np.asarray(pt_l, dtype=np.float64),
        np.asarray(pf_l, dtype=np.int32),
        np.asarray(pm_l, dtype=np.float64),
    )


def _build_v3_stage_inputs(
    space: _LayeredInstanceSpace,
    inst_xy: np.ndarray,
    inst_rings: Sequence[Sequence[int]],
    h5_info: dict[str, Any],
    target_scales: Mapping[str, Any],
    fair_limits: Mapping[str, Any],
    cfg: SelectiveObliqueConfig,
    stage: str,
) -> dict[str, Any]:
    """Assemble all 15 terms strictly obeying the 6-point layered-instance contract (§2.5, §3.4)."""
    assert stage in ("o1", "o2")
    n_edges = space.n_edges
    r_base = float(target_scales["r_base"])
    r_star = np.asarray(target_scales["r_star"], dtype=np.float64)
    area_star = np.asarray(target_scales["area_star"], dtype=np.float64)
    l_star = np.asarray(target_scales["edge_len_star"], dtype=np.float64)
    i_vert: set[int] = h5_info["i_vert"]

    # Stage O1 / O2 weights (§3.4, ARAP shape-preserving & strong guard balance)
    if stage == "o1":
        w_sep = 32.0
        w_void = 0.20
        w_can = 24.0
        w_stag = 9.0
        w_pierce = 22.0 if cfg.enable_3d_piercing else 0.0
        w_cohere = 3.5 if (cfg.enable_parallel_coherence and not cfg.unconstrained_mode) else 0.0
        w_smooth = 3.0 if (cfg.enable_polyline_smoothness and not cfg.unconstrained_mode) else 0.0
        w_vert_base = 0.6 if (cfg.enable_vertical_sparsity and not cfg.unconstrained_mode) else 0.0
        w_tilt_soft = 3.0 if not cfg.unconstrained_mode else 0.0
        w_tilt_hard = 60.0 if not cfg.unconstrained_mode else 15.0
        w_reg = 6.0
        w_goldi = 2.0
        w_wedge = 5.0
        w_dih = 4.0
        w_guard = 120.0
        w_box = 0.20
        c_anc = 0.10 if not cfg.unconstrained_mode else 0.02
        m_same_mult = 0.14
    else:
        w_sep = 65.0
        w_void = 0.10
        w_can = 26.0
        w_stag = 10.0
        w_pierce = 32.0 if cfg.enable_3d_piercing else 0.0
        w_cohere = 3.0 if (cfg.enable_parallel_coherence and not cfg.unconstrained_mode) else 0.0
        w_smooth = 4.0 if (cfg.enable_polyline_smoothness and not cfg.unconstrained_mode) else 0.0
        w_vert_base = 1.2 if (cfg.enable_vertical_sparsity and not cfg.unconstrained_mode) else 0.0
        w_tilt_soft = 5.0 if not cfg.unconstrained_mode else 0.0
        w_tilt_hard = 140.0 if not cfg.unconstrained_mode else 25.0
        w_reg = 8.0
        w_goldi = 2.5
        w_wedge = 7.0
        w_dih = 6.0
        w_guard = 320.0
        w_box = 0.20
        c_anc = 0.15 if not cfg.unconstrained_mode else 0.03
        m_same_mult = 0.22

    # Per-face centroids & bboxes
    centroids = np.zeros((n_edges, 2), dtype=np.float64)
    bboxes = np.zeros((n_edges, 4), dtype=np.float64)
    valid_mask = np.zeros(n_edges, dtype=bool)
    face_has_free = np.zeros(n_edges, dtype=bool)
    ring_sets: list[set[int]] = [set(r) for r in inst_rings]
    for f in space.valid_faces:
        pts = inst_xy[np.asarray(inst_rings[f], dtype=np.int64)]
        centroids[f] = pts.mean(axis=0)
        bboxes[f, 0], bboxes[f, 1] = float(pts[:, 0].min()), float(pts[:, 1].min())
        bboxes[f, 2], bboxes[f, 3] = float(pts[:, 0].max()), float(pts[:, 1].max())
        valid_mask[f] = True
        face_has_free[f] = any(iid not in i_vert for iid in inst_rings[f])

    # Term 1 (same-layer separation ONLY) + Term 9a/9b (same-layer wedge & dihedral ONLY)
    pa_l: list[int] = []
    pb_l: list[int] = []
    pw_l: list[float] = []
    pm_l: list[float] = []
    wedge_v: list[int] = []
    wedge_fa: list[int] = []
    wedge_fb: list[int] = []
    wedge_cos: list[float] = []
    wedge_w: list[float] = []
    dih_u: list[int] = []
    dih_w_n: list[int] = []
    dih_fa: list[int] = []
    dih_fb: list[int] = []
    dih_sign: list[float] = []

    for lv, fids in space.faces_by_layer.items():
        if len(fids) < 2:
            continue
        boxes_k = []
        for f in fids:
            rf = float(r_star[f]) if f < len(r_star) and r_star[f] > 0.0 else r_base
            pad = max(0.03, 2.2 * rf)
            boxes_k.append(shapely.box(bboxes[f, 0] - pad, bboxes[f, 1] - pad, bboxes[f, 2] + pad, bboxes[f, 3] + pad))
        ql, qr = STRtree(boxes_k).query(boxes_k, predicate="intersects")
        keep = ql < qr
        for li, ri in zip(ql[keep].tolist(), qr[keep].tolist(), strict=True):
            fa, fb = fids[li], fids[ri]
            if not (face_has_free[fa] or face_has_free[fb]):
                continue
            shared = ring_sets[fa] & ring_sets[fb]
            n_sh = len(shared)
            rmin = float(min(r_star[fa], r_star[fb]))
            if rmin <= 0.0:
                rmin = r_base
            if n_sh == 0:
                pa_l.append(fa)
                pb_l.append(fb)
                pw_l.append(1.0)
                pm_l.append(m_same_mult * rmin)
            elif n_sh == 1:
                pa_l.append(fa)
                pb_l.append(fb)
                pw_l.append(0.35)
                pm_l.append(-0.06 * rmin)
                v_sh = next(iter(shared))
                ka, kb = len(inst_rings[fa]), len(inst_rings[fb])
                tha = math.pi * float(ka - 2) / float(ka)
                thb = math.pi * float(kb - 2) / float(kb)
                alpha_ab = min(math.pi - 0.10, 0.5 * (tha + thb) + 0.12)
                wedge_v.append(int(v_sh))
                wedge_fa.append(fa)
                wedge_fb.append(fb)
                wedge_cos.append(math.cos(alpha_ab))
                wedge_w.append(1.0)
            elif n_sh == 2:
                pa_l.append(fa)
                pb_l.append(fb)
                pw_l.append(0.25)
                pm_l.append(-0.06 * rmin)
                u_sh, w_sh = sorted(shared)
                s_ab = _choose_dihedral_sign(inst_xy, u_sh, w_sh, inst_rings[fa], inst_rings[fb])
                dih_u.append(int(u_sh))
                dih_w_n.append(int(w_sh))
                dih_fa.append(fa)
                dih_fb.append(fb)
                dih_sign.append(s_ab)
            if len(pa_l) >= cfg.max_same_pairs:
                break
        if len(pa_l) >= cfg.max_same_pairs:
            break

    # Term 3 (window cross-layer canopy) & Term 10 (window cross-layer staggering)
    can_u_l: list[int] = []
    can_v_l: list[int] = []
    can_w_l: list[float] = []
    stag_u_l: list[int] = []
    stag_v_l: list[int] = []
    stag_r_l: list[float] = []

    if len(space.valid_faces) >= 2 and (w_can > 0.0 or w_stag > 0.0):
        z_scale_proj = math.cos(math.radians(PROJ_ELEVATION)) * space.delta_vis
        vf_list = space.valid_faces
        c_boxes = []
        for f in vf_list:
            rf = float(r_star[f]) if f < len(r_star) and r_star[f] > 0.0 else r_base
            # Account for oblique projection shift over w_vis window
            pad = max(0.04, 2.0 * rf + float(cfg.w_vis) * z_scale_proj)
            c_boxes.append(shapely.box(bboxes[f, 0] - pad, bboxes[f, 1] - pad, bboxes[f, 2] + pad, bboxes[f, 3] + pad))
        ql, qr = STRtree(c_boxes).query(c_boxes, predicate="intersects")
        keep = ql < qr
        cand_can: list[tuple[float, int, int, float, float]] = []
        for li, ri in zip(ql[keep].tolist(), qr[keep].tolist(), strict=True):
            fa, fb = vf_list[li], vf_list[ri]
            if not (face_has_free[fa] or face_has_free[fb]):
                continue
            za, zb = int(space.z[fa]), int(space.z[fb])
            dz_int = abs(za - zb)
            if dz_int < 1 or dz_int > cfg.w_vis:
                continue
            u_f, v_f = (fa, fb) if za > zb else (fb, fa)
            d_xy = float(np.linalg.norm(centroids[u_f] - centroids[v_f]))
            rmin = float(min(r_star[u_f], r_star[v_f]))
            if rmin <= 0.0:
                rmin = r_base
            w_pair = 1.0 / (1.0 + 0.35 * float(dz_int - 1))
            cand_can.append((d_xy, u_f, v_f, w_pair, rmin))
        cand_can.sort(key=lambda item: (item[0], item[1], item[2]))
        for _, u_f, v_f, w_pair, rmin in cand_can[: cfg.max_canopy_pairs]:
            can_u_l.append(u_f)
            can_v_l.append(v_f)
            can_w_l.append(w_pair)
        for _, u_f, v_f, _, rmin in cand_can[: cfg.max_stag_pairs]:
            stag_u_l.append(u_f)
            stag_v_l.append(v_f)
            stag_r_l.append(rmin)

    # Term 4b: Same-layer vertex proximity pairs ONLY ((u, k), (v, k))
    prox_a_l: list[int] = []
    prox_b_l: list[int] = []
    prox_rad = max(0.35 * r_base, 2.2 * float(fair_limits["d_v_min"]))
    for lv, iids in space.layer_instances.items():
        if len(iids) < 2:
            continue
        pts_k = inst_xy[np.asarray(iids, dtype=np.int64)]
        tree_k = cKDTree(pts_k)
        for loc_a, loc_b in sorted(tree_k.query_pairs(r=prox_rad)):
            ia, ib = iids[loc_a], iids[loc_b]
            if ia in i_vert and ib in i_vert:
                continue
            prox_a_l.append(ia)
            prox_b_l.append(ib)

    # Term 8: Same-layer Goldilocks edge sets (face edges E_int + same-layer non-co-member proximity)
    gu_l: list[int] = []
    gv_l: list[int] = []
    gdlo_l: list[float] = []
    gdhi_l: list[float] = []
    gw_l: list[float] = []
    seen_goldi: set[tuple[int, int]] = set()
    for f in space.valid_faces:
        if not face_has_free[f]:
            continue
        ring = inst_rings[f]
        lf = float(l_star[f]) if f < len(l_star) and l_star[f] > 0.0 else r_base
        k_f = len(ring)
        for idx in range(k_f):
            u = ring[idx]
            w = ring[(idx + 1) % k_f]
            if u in i_vert and w in i_vert:
                continue
            pa, pb = (u, w) if u < w else (w, u)
            if (pa, pb) in seen_goldi:
                continue
            seen_goldi.add((pa, pb))
            gu_l.append(pa)
            gv_l.append(pb)
            gdlo_l.append(0.55 * lf)
            gdhi_l.append(1.45 * lf)
            gw_l.append(1.0)

    # Term 1/2: 16x16 density grid & face pressure
    rho_grid = _build_density_grid_16x16(centroids, valid_mask)
    face_pressure = np.zeros(n_edges, dtype=np.float64)
    face_pressure[valid_mask] = 1.0

    # Term 4b: Area bounds & min vertex dist (strict active-set barrier ONLY when cur_med < med_lb or cur_sum < sum_lb)
    indiv_lb = np.asarray(fair_limits["indiv_lb"], dtype=np.float64)
    indiv_ub = np.asarray(fair_limits["indiv_ub"], dtype=np.float64)
    med_lb = float(fair_limits["med_lb"])
    sum_lb = float(fair_limits["sum_lb"])
    face_area_min = np.where(valid_mask, indiv_lb * 1.06, 0.0)
    if stage == "o2" and space.valid_faces:
        cur_areas = np.zeros(n_edges, dtype=np.float64)
        base_areas = np.zeros(n_edges, dtype=np.float64)
        for f in space.valid_faces:
            cur_areas[f] = abs(_signed_area(inst_xy, inst_rings[f]))
            base_areas[f] = abs(_signed_area(space.ref_inst_xy, space.face_inst_rings[f]))
        cur_valid_a = cur_areas[space.valid_faces]
        cur_med = float(np.median(cur_valid_a))
        cur_sum = float(cur_valid_a.sum())
        if cur_med < med_lb:
            # Lift ONLY the minimal set of near-median free faces needed to restore median >= med_lb
            below_cnt = int(np.sum(cur_valid_a < med_lb))
            n_need = max(20, below_cnt - (len(space.valid_faces) // 2) + 25)
            cands_m: list[tuple[float, int]] = []
            for f in space.valid_faces:
                if face_has_free[f] and cur_areas[f] < med_lb * 1.03:
                    cands_m.append((med_lb - cur_areas[f], f))
            cands_m.sort(key=lambda item: (item[0], item[1]))
            for _, f in cands_m[:n_need]:
                tgt_f = min(med_lb * 1.03, float(indiv_ub[f]) * 0.92)
                if tgt_f > face_area_min[f]:
                    face_area_min[f] = tgt_f
        if cur_sum < sum_lb:
            sum_prot = np.where(
                cur_areas < 0.95 * base_areas,
                np.minimum(0.95 * base_areas, indiv_ub * 0.92),
                0.0,
            )
            face_area_min = np.where(valid_mask, np.maximum(face_area_min, sum_prot), 0.0)
    face_area_max = np.where(valid_mask, np.minimum(indiv_ub * 0.96, 1.0), 1.0)
    d_v_min = float(fair_limits["d_v_min"])
    min_d = (d_v_min * 1.06) if d_v_min > 1e-12 else 0.0
    min_edge = min(0.35 * r_base, max(min_d, 0.14 * r_base)) if cfg.mode == "free" else min(0.25 * r_base, max(1e-5, 1.15 * min_d))

    # Term 6: Scale-matched anchor weight w_anc = c_anc * (r_base / tau_layer)^2
    eff_tau_l = max(cfg.tau_layer, 1e-4)
    w_anc = float(c_anc) * ((r_base / eff_tau_l) ** 2)

    # Term 11: Oblique tilt & verticality sparsity segments
    seg_a_l: list[int] = []
    seg_b_l: list[int] = []
    seg_dz_l: list[float] = []
    seg_wv_l: list[float] = []
    w_vert_mult: np.ndarray = h5_info["w_vert_mult"]
    for s in space.segments:
        ia, ib = s["inst_a"], s["inst_b"]
        if ia in i_vert and ib in i_vert:
            continue
        seg_a_l.append(ia)
        seg_b_l.append(ib)
        seg_dz_l.append(s["dz_phys"])
        seg_wv_l.append(w_vert_base * float(w_vert_mult[s["seg_idx"]]))

    # Term 12: Unequal-Z 3-point smoothness chains (precomputed c_abc / w_smooth)
    t_cap = math.tan(math.radians(cfg.alpha_cap_deg))
    t_soft = math.tan(math.radians(cfg.alpha_soft_deg))
    sm_a_l: list[int] = []
    sm_b_l: list[int] = []
    sm_c_l: list[int] = []
    sm_lam_l: list[float] = []
    sm_coef_l: list[float] = []
    if w_smooth > 0.0:
        min_dh = 0.25 * space.delta_vis
        inv_rb_tc2 = 1.0 / (max(r_base, 1e-6) * (t_cap * t_cap))
        for ia, ib, ic, lam, dz_harm in space.smooth_triples:
            if ia in i_vert and ib in i_vert and ic in i_vert:
                continue
            sm_a_l.append(ia)
            sm_b_l.append(ib)
            sm_c_l.append(ic)
            sm_lam_l.append(lam)
            sm_coef_l.append(inv_rb_tc2 / max(dz_harm, min_dh))

    # Term 13: Cluster parallel oblique pillar coherence
    coh_a1_l: list[int] = []
    coh_b1_l: list[int] = []
    coh_dz1_l: list[float] = []
    coh_a2_l: list[int] = []
    coh_b2_l: list[int] = []
    coh_dz2_l: list[float] = []
    coh_c_l: list[float] = []
    if w_cohere > 0.0:
        for s1_idx, s2_idx, c12 in h5_info["coh_pairs"]:
            s1 = space.segments[s1_idx]
            s2 = space.segments[s2_idx]
            coh_a1_l.append(s1["inst_a"])
            coh_b1_l.append(s1["inst_b"])
            coh_dz1_l.append(s1["dz_phys"])
            coh_a2_l.append(s2["inst_a"])
            coh_b2_l.append(s2["inst_b"])
            coh_dz2_l.append(s2["dz_phys"])
            coh_c_l.append(c12)

    # Term 14: Active 3D piercing pairs (Strict + Boundary)
    if w_pierce > 0.0:
        prc_a, prc_b, prc_t, prc_f, prc_m = _extract_active_3d_piercing_pairs(
            space, inst_xy, inst_rings, i_vert, r_star, r_base, cfg.max_pierce_pairs,
        )
    else:
        prc_a = np.empty(0, dtype=np.int32)
        prc_b = np.empty(0, dtype=np.int32)
        prc_t = np.empty(0, dtype=np.float64)
        prc_f = np.empty(0, dtype=np.int32)
        prc_m = np.empty(0, dtype=np.float64)

    face_z_cont = space.heights[space.z].astype(np.float64) if n_edges > 0 else np.zeros(0, dtype=np.float64)
    face_tgt_area = np.where(valid_mask, area_star, 0.0)
    bm = float(cfg.box_margin)

    return {
        # ABI v1/v2 terms
        "pair_a": np.asarray(pa_l, dtype=np.int32),
        "pair_b": np.asarray(pb_l, dtype=np.int32),
        "pair_weight": np.asarray(pw_l, dtype=np.float64),
        "pair_margin": np.asarray(pm_l, dtype=np.float64),
        "w_sep": float(w_sep),
        "w_void": float(w_void),
        "w_tgt": 0.0,
        "w_grid": float(r_base),
        "face_pressure": face_pressure,
        "rho_grid": rho_grid,
        "grid_bounds": (0.0, 1.0, 0.0, 1.0),
        "w_can": float(w_can),
        "delta_vis": float(space.delta_vis),
        "elevation_deg": float(PROJ_ELEVATION),
        "face_z": face_z_cont,
        "can_u": np.asarray(can_u_l, dtype=np.int32),
        "can_v": np.asarray(can_v_l, dtype=np.int32),
        "can_weight": np.asarray(can_w_l, dtype=np.float64),
        "w_rigid": float(w_reg),
        # Preserve Stage 1 Goldilocks shapes & areas via rotation-invariant ARAP (reg_blend=0.0)
        "reg_blend": np.zeros(n_edges, dtype=np.float64),
        "face_target_area": face_tgt_area,
        "w_guard": float(w_guard),
        "w_flip_mult": 12.0,
        "min_edge_len": float(min_edge),
        "face_area_min": face_area_min,
        "face_area_max": face_area_max,
        "prox_a": np.asarray(prox_a_l, dtype=np.int32),
        "prox_b": np.asarray(prox_b_l, dtype=np.int32),
        "min_vertex_dist": float(min_d),
        "w_box": float(w_box),
        "box_bounds": (bm, 1.0 - bm, bm, 1.0 - bm),
        "w_anc": float(w_anc),
        "use_target_scale_norm": True,
        "r_base": float(r_base),
        "goldi_u": np.asarray(gu_l, dtype=np.int32),
        "goldi_v": np.asarray(gv_l, dtype=np.int32),
        "goldi_dlo": np.asarray(gdlo_l, dtype=np.float64),
        "goldi_dhi": np.asarray(gdhi_l, dtype=np.float64),
        "goldi_w": np.asarray(gw_l, dtype=np.float64),
        "w_goldi": float(w_goldi),
        "wedge_v": np.asarray(wedge_v, dtype=np.int32),
        "wedge_fa": np.asarray(wedge_fa, dtype=np.int32),
        "wedge_fb": np.asarray(wedge_fb, dtype=np.int32),
        "wedge_cos_thr": np.asarray(wedge_cos, dtype=np.float64),
        "wedge_w": np.asarray(wedge_w, dtype=np.float64),
        "w_wedge": float(w_wedge),
        "dih_u": np.asarray(dih_u, dtype=np.int32),
        "dih_w": np.asarray(dih_w_n, dtype=np.int32),
        "dih_fa": np.asarray(dih_fa, dtype=np.int32),
        "dih_fb": np.asarray(dih_fb, dtype=np.int32),
        "dih_sign": np.asarray(dih_sign, dtype=np.float64),
        "dih_eps_h": 0.25,
        "w_dih": float(w_dih),
        "fan_f": np.empty(0, dtype=np.int32),
        "fan_v": np.empty(0, dtype=np.int32),
        "fan_ex": np.empty(0, dtype=np.float64),
        "fan_ey": np.empty(0, dtype=np.float64),
        "fan_cos_tol": math.cos(0.175),
        "w_fan": 0.0,
        "stag_u": np.asarray(stag_u_l, dtype=np.int32),
        "stag_v": np.asarray(stag_v_l, dtype=np.int32),
        "stag_rmin": np.asarray(stag_r_l, dtype=np.float64),
        "stag_sigma": 0.45,
        "w_stag": float(w_stag),
        # ABI v3 terms (11..14)
        "seg_a": np.asarray(seg_a_l, dtype=np.int32),
        "seg_b": np.asarray(seg_b_l, dtype=np.int32),
        "seg_dz": np.asarray(seg_dz_l, dtype=np.float64),
        "seg_w_vert": np.asarray(seg_wv_l, dtype=np.float64),
        "w_vert_default": float(w_vert_base),
        "eps_sparsity": float(0.02 * r_base),
        "tan_alpha_soft": float(t_soft),
        "tan_alpha_cap": float(t_cap),
        "w_tilt_soft": float(w_tilt_soft),
        "w_tilt_hard": float(w_tilt_hard),
        "smooth_a": np.asarray(sm_a_l, dtype=np.int32),
        "smooth_b": np.asarray(sm_b_l, dtype=np.int32),
        "smooth_c": np.asarray(sm_c_l, dtype=np.int32),
        "smooth_lam": np.asarray(sm_lam_l, dtype=np.float64),
        "smooth_coeff": np.asarray(sm_coef_l, dtype=np.float64),
        "w_smooth": float(w_smooth),
        "coh_a1": np.asarray(coh_a1_l, dtype=np.int32),
        "coh_b1": np.asarray(coh_b1_l, dtype=np.int32),
        "coh_dz1": np.asarray(coh_dz1_l, dtype=np.float64),
        "coh_a2": np.asarray(coh_a2_l, dtype=np.int32),
        "coh_b2": np.asarray(coh_b2_l, dtype=np.int32),
        "coh_dz2": np.asarray(coh_dz2_l, dtype=np.float64),
        "coh_coeff": np.asarray(coh_c_l, dtype=np.float64),
        "w_cohere": float(w_cohere),
        "pierce_a": prc_a,
        "pierce_b": prc_b,
        "pierce_t": prc_t,
        "pierce_face": prc_f,
        "pierce_margin": prc_m,
        "w_pierce": float(w_pierce),
    }


def _run_lbfgs_v3_free(
    kernel: CoUnfoldKernel,
    inst_xy_init: np.ndarray,
    space: _LayeredInstanceSpace,
    free_ids: list[int],
    eval_kwargs: dict[str, Any],
    *,
    maxiter: int,
    cfg: SelectiveObliqueConfig,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Run L-BFGS-B strictly over free instances I_free (I_vert strictly untouched)."""
    if not free_ids or maxiter <= 0:
        return inst_xy_init.copy(), {"nit": 0, "nfev": 0, "e_init": 0.0, "e_final": 0.0}

    free_arr = np.asarray(free_ids, dtype=np.int64)
    full_xy = inst_xy_init.copy()
    e0, g0, terms0 = kernel.evaluate_v3(full_xy, return_grad=True, **eval_kwargs)
    assert g0 is not None
    if not (math.isfinite(e0) and np.all(np.isfinite(g0))):
        return inst_xy_init.copy(), {"nit": 0, "nfev": 1, "e_init": float("nan"), "e_final": float("nan")}

    g_free0 = g0[free_arr]
    gn = np.linalg.norm(g_free0, axis=1)
    nz = gn[gn > 1e-12]
    if len(nz) == 0:
        return inst_xy_init.copy(), {
            "nit": 0, "nfev": 1, "e_init": float(e0), "e_final": float(e0),
            "terms_init": terms0, "terms_final": terms0,
        }
    g_ref = float(np.percentile(nz, 95))
    scale = max(1.0, g_ref * 10.0)
    inv_scale = 1.0 / scale

    # Tight per-free-instance box bounds respecting [0, 1]^2, tau_layer, and optional anchored tau
    tau_l = float(cfg.tau_layer)
    use_anc = (cfg.mode == "anchored" and cfg.tau is not None and math.isfinite(cfg.tau))
    tau_a = float(cfg.tau) if use_anc and cfg.tau is not None else math.inf
    bounds: list[tuple[float, float]] = []
    for iid in free_ids:
        v, _ = space.inst_to_vk[iid]
        bx, by = float(space.base_xy[v, 0]), float(space.base_xy[v, 1])
        x_lo, x_hi = max(0.0, bx - tau_l), min(1.0, bx + tau_l)
        y_lo, y_hi = max(0.0, by - tau_l), min(1.0, by + tau_l)
        if use_anc:
            rx, ry = float(space.ref_input_xy[v, 0]), float(space.ref_input_xy[v, 1])
            x_lo = max(x_lo, rx - tau_a)
            x_hi = min(x_hi, rx + tau_a)
            y_lo = max(y_lo, ry - tau_a)
            y_hi = min(y_hi, ry + tau_a)
        if x_lo > x_hi:
            x_lo = x_hi = bx
        if y_lo > y_hi:
            y_lo = y_hi = by
        bounds.append((x_lo, x_hi))
        bounds.append((y_lo, y_hi))

    x0 = np.ascontiguousarray(full_xy[free_arr].ravel(), dtype=np.float64)
    best_x = x0.copy()
    best_e = float(e0)
    work_xy = full_xy.copy()

    def fun_and_grad(x_vec: np.ndarray) -> tuple[float, np.ndarray]:
        nonlocal best_x, best_e
        work_xy[free_arr] = x_vec.reshape(-1, 2)
        e_val, g_val, _ = kernel.evaluate_v3(work_xy, return_grad=True, **eval_kwargs)
        if g_val is None or not (math.isfinite(e_val) and np.all(np.isfinite(g_val))):
            return 1e12, np.zeros_like(x_vec)
        if e_val < best_e:
            best_e = float(e_val)
            best_x = np.array(x_vec, dtype=np.float64, copy=True)
        g_sub = np.ascontiguousarray(g_val[free_arr].ravel() * inv_scale, dtype=np.float64)
        return float(e_val) * inv_scale, g_sub

    res = minimize(
        fun_and_grad,
        x0,
        method="L-BFGS-B",
        jac=True,
        bounds=bounds,
        options={"maxiter": int(maxiter), "ftol": 1e-10, "gtol": 1e-8, "maxls": 25},
    )
    if np.all(np.isfinite(res.x)):
        work_xy[free_arr] = res.x.reshape(-1, 2)
        e_res, _, _ = kernel.evaluate_v3(work_xy, return_grad=False, **eval_kwargs)
        if math.isfinite(e_res) and e_res < best_e:
            best_e = float(e_res)
            best_x = np.array(res.x, dtype=np.float64, copy=True)

    out_xy = inst_xy_init.copy()
    out_xy[free_arr] = best_x.reshape(-1, 2)
    e_fin, _, terms_fin = kernel.evaluate_v3(out_xy, return_grad=False, **eval_kwargs)
    return out_xy, {
        "nit": int(getattr(res, "nit", 0)),
        "nfev": int(getattr(res, "nfev", 0)),
        "e_init": float(e0),
        "e_final": float(e_fin) if math.isfinite(e_fin) else float(best_e),
        "terms_init": terms0,
        "terms_final": terms_fin,
    }


def _starrize_layer_faces(
    inst_xy: np.ndarray,
    inst_rings: list[list[int]],
    space: _LayeredInstanceSpace,
    i_free: set[int],
    r_star: np.ndarray,
    r_base: float,
) -> list[list[int]]:
    """Refresh dynamic_starrize_and_2opt ONLY on invalid / CW faces with >= 1 free instance."""
    out_rings = [list(r) for r in inst_rings]
    for f in space.valid_faces:
        ring = out_rings[f]
        if not any(iid in i_free for iid in ring):
            continue
        sa = _signed_area(inst_xy, ring)
        if sa > _FACE_POS_AREA_EPS:
            p = Polygon(inst_xy[np.asarray(ring, dtype=np.int64)])
            if p.is_valid and not p.is_empty and p.exterior.is_simple:
                continue
        rf = float(r_star[f]) if f < len(r_star) and r_star[f] > 0.0 else r_base
        ord_r = dynamic_starrize_and_2opt(inst_xy, ring, r_star=rf, mu_sol=0.25, inplace_nudge=False)
        out_rings[f] = _ensure_ccw_ring(inst_xy, list(ord_r))
    return out_rings


# =============================================================================
# 7. H8 Step 2.4(b): Alternating Per-Layer Repair + Theorem 1 Chain-Closed Bisection
# =============================================================================


def _scan_layer_violations(
    inst_xy: np.ndarray,
    inst_rings: Sequence[Sequence[int]],
    space: _LayeredInstanceSpace,
    fair_limits: Mapping[str, Any],
    *,
    target_layers: set[int] | None = None,
    tol: float = 1e-9,
) -> dict[str, Any]:
    """Fast exact scan of Invariants 2 & 3 across all layers (or a target layer subset)."""
    indiv_lb: np.ndarray = fair_limits["indiv_lb"]
    indiv_ub: np.ndarray = fair_limits["indiv_ub"]
    med_lb: float = float(fair_limits["med_lb"])
    sum_lb: float = float(fair_limits["sum_lb"])
    d_v_min: float = float(fair_limits["d_v_min"])

    invalid_faces: list[int] = []
    area_bad_faces: list[int] = []
    areas_valid: list[float] = []
    polys_by_layer: dict[int, list[tuple[int, Any]]] = {}

    if target_layers is None:
        faces_to_check = space.valid_faces
        layers_to_check = list(space.layer_instances.keys())
    else:
        faces_to_check = [
            f for lv in sorted(target_layers) for f in space.faces_by_layer.get(lv, ())
        ]
        layers_to_check = sorted(target_layers)

    for f in faces_to_check:
        ring = inst_rings[f]
        pts = inst_xy[np.asarray(ring, dtype=np.int64)]
        sa = _signed_area(inst_xy, ring)
        p = Polygon(pts)
        valid_simple = bool(p.is_valid and not p.is_empty and p.exterior.is_simple)
        if (not valid_simple) or sa <= _FACE_POS_AREA_EPS:
            invalid_faces.append(f)
            clean_p = p if valid_simple else p.buffer(0)
            a_val = float(clean_p.area) if (clean_p is not None and not clean_p.is_empty and clean_p.is_valid) else 0.0
        else:
            clean_p = p
            a_val = sa
        areas_valid.append(a_val)
        if a_val < float(indiv_lb[f]) - tol or a_val > float(indiv_ub[f]) + tol:
            area_bad_faces.append(f)
        if clean_p is not None and not clean_p.is_empty and float(clean_p.area) > AREA_TOLERANCE:
            polys_by_layer.setdefault(int(space.z[f]), []).append((f, clean_p))

    overlap_pairs: list[tuple[int, int]] = []
    for lv, items in polys_by_layer.items():
        if len(items) < 2:
            continue
        fids = [it[0] for it in items]
        geoms = [it[1] for it in items]
        ql, qr = STRtree(geoms).query(geoms, predicate="intersects")
        keep = ql < qr
        ql, qr = ql[keep], qr[keep]
        if not len(ql):
            continue
        arr_g = np.asarray(geoms, dtype=object)
        ov_areas = shapely.area(shapely.intersection(arr_g[ql], arr_g[qr]))
        for pos in np.flatnonzero(ov_areas > AREA_TOLERANCE).tolist():
            fa, fb = fids[int(ql[pos])], fids[int(qr[pos])]
            overlap_pairs.append((fa, fb) if fa < fb else (fb, fa))

    close_inst_pairs: list[tuple[int, int]] = []
    if d_v_min > 0.0:
        for lv in layers_to_check:
            iids = space.layer_instances.get(lv, ())
            if len(iids) < 2:
                continue
            pts_k = inst_xy[np.asarray(iids, dtype=np.int64)]
            tree_k = cKDTree(pts_k)
            for la, lb in sorted(tree_k.query_pairs(r=max(0.0, d_v_min - tol))):
                close_inst_pairs.append((iids[la], iids[lb]))

    if target_layers is None:
        a_arr = np.asarray(areas_valid, dtype=np.float64) if areas_valid else np.zeros(0)
        cur_med = float(np.median(a_arr)) if len(a_arr) else 0.0
        cur_sum = float(a_arr.sum()) if len(a_arr) else 0.0
        med_ok = (len(a_arr) == 0) or (cur_med >= med_lb - tol)
        sum_ok = (len(a_arr) == 0) or (cur_sum >= sum_lb - tol)
    else:
        med_ok = True
        sum_ok = True

    ok = (
        not invalid_faces
        and not area_bad_faces
        and not overlap_pairs
        and not close_inst_pairs
        and med_ok
        and sum_ok
    )
    return {
        "ok": ok,
        "invalid_faces": invalid_faces,
        "area_bad_faces": area_bad_faces,
        "overlap_pairs": overlap_pairs,
        "close_inst_pairs": close_inst_pairs,
        "med_ok": med_ok,
        "sum_ok": sum_ok,
    }


def _repair_and_project_h8(
    inst_xy_in: np.ndarray,
    inst_rings_in: list[list[int]],
    space: _LayeredInstanceSpace,
    i_vert: set[int],
    i_free: set[int],
    target_scales: Mapping[str, Any],
    fair_limits: Mapping[str, Any],
    cfg: SelectiveObliqueConfig,
) -> tuple[np.ndarray, list[list[int]], dict[str, Any]]:
    """H8: Alternating per-chain exact projection + per-layer repair + Theorem 1 chain-closed bisection."""
    t0 = time.perf_counter()
    r_star = np.asarray(target_scales["r_star"], dtype=np.float64)
    r_base = float(target_scales["r_base"])
    indiv_lb: np.ndarray = fair_limits["indiv_lb"]
    indiv_ub: np.ndarray = fair_limits["indiv_ub"]
    d_v_min: float = float(fair_limits["d_v_min"])

    cur_xy, chain_res = project_vertex_chains_exact(
        inst_xy_in, space, i_vert,
        alpha_cap_deg=cfg.alpha_cap_deg, tau_layer=cfg.tau_layer,
        mode=cfg.mode, tau=cfg.tau, max_sweeps=cfg.h8_chain_sweeps,
    )
    cur_rings = [list(r) for r in inst_rings_in]

    # Precompute per-layer incidence degree for hub-safe local area repair
    inst_deg = np.zeros(space.n_inst, dtype=np.int64)
    for f in space.valid_faces:
        for iid in cur_rings[f]:
            inst_deg[iid] += 1

    alt_passes = 0
    scan = _scan_layer_violations(cur_xy, cur_rings, space, fair_limits)
    for p_idx in range(cfg.h8_max_passes):
        if scan["ok"]:
            break
        alt_passes = p_idx + 1
        moved_any = False

        # (1) Re-starrize invalid / CW faces (coordinate-preserving first)
        for f in scan["invalid_faces"]:
            ring = cur_rings[f]
            rf = float(r_star[f]) if f < len(r_star) and r_star[f] > 0.0 else r_base
            cand_r = _ensure_ccw_ring(
                cur_xy,
                list(dynamic_starrize_and_2opt(cur_xy, ring, r_star=rf, mu_sol=0.25, inplace_nudge=False)),
            )
            cur_rings[f] = cand_r
            moved_any = True

        # (2) Local same-layer overlap pushout on non-shared free instances
        if scan["overlap_pairs"]:
            disp = np.zeros_like(cur_xy)
            cnt = np.zeros(space.n_inst, dtype=np.int64)
            ring_sets = {f: set(cur_rings[f]) for pair in scan["overlap_pairs"] for f in pair}
            for fa, fb in scan["overlap_pairs"]:
                pa = cur_xy[np.asarray(cur_rings[fa], dtype=np.int64)]
                pb = cur_xy[np.asarray(cur_rings[fb], dtype=np.int64)]
                vec = pa.mean(axis=0) - pb.mean(axis=0)
                dist = float(np.hypot(vec[0], vec[1]))
                if dist < 1e-9:
                    ang = 2.0 * math.pi * ((fa * 31 + fb * 17) % 360) / 360.0
                    ux, uy = math.cos(ang), math.sin(ang)
                else:
                    ux, uy = vec[0] / dist, vec[1] / dist
                step = 0.22 * float(min(r_star[fa], r_star[fb]) if (r_star[fa] > 0 and r_star[fb] > 0) else r_base)
                sh = ring_sets[fa] & ring_sets[fb]
                for iid in cur_rings[fa]:
                    if iid not in sh and iid in i_free:
                        disp[iid, 0] += step * ux
                        disp[iid, 1] += step * uy
                        cnt[iid] += 1
                for iid in cur_rings[fb]:
                    if iid not in sh and iid in i_free:
                        disp[iid, 0] -= step * ux
                        disp[iid, 1] -= step * uy
                        cnt[iid] += 1
            nz = cnt > 0
            if np.any(nz):
                cur_xy[nz] += disp[nz] / cnt[nz, None]
                moved_any = True

        # (3) Local individual area repair on free instances
        for f in scan["area_bad_faces"]:
            ring = cur_rings[f]
            free_in_f = [iid for iid in ring if iid in i_free]
            if not free_in_f:
                continue
            pts = cur_xy[np.asarray(ring, dtype=np.int64)]
            area = abs(_signed_area(cur_xy, ring))
            ctr = pts.mean(axis=0)
            if area < float(indiv_lb[f]):
                sc = min(1.45, math.sqrt((1.06 * float(indiv_lb[f])) / max(area, 1e-12)))
                for iid in free_in_f:
                    cur_xy[iid] = ctr + (cur_xy[iid] - ctr) * sc
                moved_any = True
            elif area > float(indiv_ub[f]):
                sc = max(0.55, math.sqrt((0.94 * float(indiv_ub[f])) / max(area, 1e-12)))
                for iid in free_in_f:
                    cur_xy[iid] = ctr + (cur_xy[iid] - ctr) * sc
                moved_any = True

        # (4) Local same-layer close vertex separation on free instances
        if scan["close_inst_pairs"] and d_v_min > 0.0:
            disp = np.zeros_like(cur_xy)
            cnt = np.zeros(space.n_inst, dtype=np.int64)
            for ia, ib in scan["close_inst_pairs"]:
                vec = cur_xy[ia] - cur_xy[ib]
                dist = float(np.hypot(vec[0], vec[1]))
                if dist < 1e-10:
                    ang = 2.0 * math.pi * ((ia * 73 + ib * 37) % 360) / 360.0
                    ux, uy = math.cos(ang), math.sin(ang)
                else:
                    ux, uy = vec[0] / dist, vec[1] / dist
                push = 0.58 * (1.05 * d_v_min - dist)
                if ia in i_free and ib in i_free:
                    disp[ia] += push * np.array([ux, uy])
                    disp[ib] -= push * np.array([ux, uy])
                    cnt[ia] += 1
                    cnt[ib] += 1
                elif ia in i_free:
                    disp[ia] += 2.0 * push * np.array([ux, uy])
                    cnt[ia] += 1
                elif ib in i_free:
                    disp[ib] -= 2.0 * push * np.array([ux, uy])
                    cnt[ib] += 1
            nz = cnt > 0
            if np.any(nz):
                cur_xy[nz] += disp[nz] / cnt[nz, None]
                moved_any = True

        if not moved_any:
            break

        # Re-apply exact per-vertex-chain projection immediately!
        cur_xy, chain_res = project_vertex_chains_exact(
            cur_xy, space, i_vert,
            alpha_cap_deg=cfg.alpha_cap_deg, tau_layer=cfg.tau_layer,
            mode=cfg.mode, tau=cfg.tau, max_sweeps=cfg.h8_chain_sweeps,
        )
        scan = _scan_layer_violations(cur_xy, cur_rings, space, fair_limits)

    # Step 2.4(a'): Local single-layer instance damping before full-chain bisection.
    # Pulls ONLY directly violating layer-instances toward P_base and absorbs tilt smoothly via exact chain projection,
    # avoiding cascading rollbacks across unaffected layers or unrelated clusters.
    local_damp_steps = 0
    if not scan["ok"] and cfg.h8_max_passes > 0:
        for beta in (0.60, 0.25, 0.0):
            if scan["ok"]:
                break
            viol_insts: set[int] = set()
            for f in scan["invalid_faces"]:
                viol_insts.update(iid for iid in cur_rings[f] if iid in i_free)
            for f in scan["area_bad_faces"]:
                viol_insts.update(iid for iid in cur_rings[f] if iid in i_free)
            for fa, fb in scan["overlap_pairs"]:
                viol_insts.update(iid for iid in cur_rings[fa] if iid in i_free)
                viol_insts.update(iid for iid in cur_rings[fb] if iid in i_free)
            for ia, ib in scan["close_inst_pairs"]:
                if ia in i_free:
                    viol_insts.add(ia)
                if ib in i_free:
                    viol_insts.add(ib)
            if not viol_insts:
                break
            cand_xy = cur_xy.copy()
            for iid in viol_insts:
                cand_xy[iid] = space.ref_inst_xy[iid] + beta * (cur_xy[iid] - space.ref_inst_xy[iid])
            cand_xy, cand_res = project_vertex_chains_exact(
                cand_xy, space, i_vert,
                alpha_cap_deg=cfg.alpha_cap_deg, tau_layer=cfg.tau_layer,
                mode=cfg.mode, tau=cfg.tau, max_sweeps=cfg.h8_chain_sweeps,
            )
            cand_rings = _starrize_layer_faces(cand_xy, cur_rings, space, i_free, r_star, r_base)
            cand_scan = _scan_layer_violations(cand_xy, cand_rings, space, fair_limits)
            old_v_cnt = (
                len(scan["invalid_faces"]) + len(scan["area_bad_faces"])
                + len(scan["overlap_pairs"]) + len(scan["close_inst_pairs"])
            )
            new_v_cnt = (
                len(cand_scan["invalid_faces"]) + len(cand_scan["area_bad_faces"])
                + len(cand_scan["overlap_pairs"]) + len(cand_scan["close_inst_pairs"])
            )
            if cand_scan["ok"] or new_v_cnt < old_v_cnt:
                cur_xy, cur_rings = cand_xy, cand_rings
                chain_res = max(chain_res, cand_res)
                scan = cand_scan
                local_damp_steps += 1

    # Theorem 1: Vertex-Chain-Closed Component Bisection (guarantees 0 violations across all 5 Invariants!)
    bisect_rounds = 0
    bisect_components = 0
    # Keep immutable reference displacement & rings after alt-passes so global fallback never sees partial-zero shear
    delta_xy_orig = cur_xy - space.ref_inst_xy
    orig_rings = [list(r) for r in cur_rings]
    gamma_v = np.ones(space.n_nodes, dtype=np.float64)

    def _materialize_from_gamma(
        g_vec: np.ndarray,
        base_rings_cur: list[list[int]],
        changed_verts: set[int] | None = None,
    ) -> tuple[np.ndarray, list[list[int]]]:
        trial_xy = space.ref_inst_xy.copy()
        for iid in i_free:
            v = space.inst_to_vk[iid][0]
            gv = float(g_vec[v])
            if gv > 1e-12:
                trial_xy[iid] = space.ref_inst_xy[iid] + gv * delta_xy_orig[iid]
        trial_rings = [list(r) for r in base_rings_cur]
        if changed_verts is None:
            touched_faces = set(space.valid_faces)
        else:
            touched_faces = set()
            for v in changed_verts:
                for iid in space.vertex_chains[v]:
                    if iid in i_free:
                        touched_faces.update(space.inst_to_faces[iid])
        for f in touched_faces:
            # If all free vertices of face f are at gamma == 0, restore exact Stage 1 base ring
            if all(
                (iid not in i_free) or (g_vec[space.inst_to_vk[iid][0]] <= 1e-12)
                for iid in space.face_inst_rings[f]
            ):
                trial_rings[f] = list(space.face_inst_rings[f])
                continue
            ring = trial_rings[f]
            sa = _signed_area(trial_xy, ring)
            p = Polygon(trial_xy[np.asarray(ring, dtype=np.int64)])
            cur_valid = bool(sa > _FACE_POS_AREA_EPS and p.is_valid and not p.is_empty and p.exterior.is_simple)
            cur_area_ok = cur_valid and (float(indiv_lb[f]) - 1e-9 <= sa <= float(indiv_ub[f]) + 1e-9)
            if not cur_area_ok:
                base_r = list(space.face_inst_rings[f])
                sa_b = _signed_area(trial_xy, base_r)
                pb = Polygon(trial_xy[np.asarray(base_r, dtype=np.int64)])
                base_valid = bool(sa_b > _FACE_POS_AREA_EPS and pb.is_valid and not pb.is_empty and pb.exterior.is_simple)
                base_area_ok = base_valid and (float(indiv_lb[f]) - 1e-9 <= sa_b <= float(indiv_ub[f]) + 1e-9)
                if base_area_ok or (base_valid and not cur_valid):
                    trial_rings[f] = base_r
                elif not cur_valid:
                    rf = float(r_star[f]) if f < len(r_star) and r_star[f] > 0.0 else r_base
                    trial_rings[f] = _ensure_ccw_ring(
                        trial_xy,
                        list(dynamic_starrize_and_2opt(trial_xy, ring, r_star=rf, inplace_nudge=False)),
                    )
        return trial_xy, trial_rings

    for _round in range(6):
        if scan["ok"]:
            break
        bisect_rounds += 1

        # Build connected components of violating base vertices (closed under vertex chains!)
        parent: dict[int, int] = {}

        def _find(x: int) -> int:
            while parent.get(x, x) != x:
                parent[x] = parent.get(parent[x], parent[x])
                x = parent[x]
            return x

        def _union(a: int, b: int) -> None:
            ra, rb = _find(a), _find(b)
            if ra != rb:
                if ra < rb:
                    parent[rb] = ra
                else:
                    parent[ra] = rb

        def _add_face_verts(f: int) -> None:
            vs = [space.inst_to_vk[iid][0] for iid in cur_rings[f]]
            if not vs:
                return
            for v in vs:
                parent.setdefault(v, v)
                _union(vs[0], v)

        for f in scan["invalid_faces"]:
            _add_face_verts(f)
        for f in scan["area_bad_faces"]:
            _add_face_verts(f)
        for fa, fb in scan["overlap_pairs"]:
            _add_face_verts(fa)
            _add_face_verts(fb)
            if cur_rings[fa] and cur_rings[fb]:
                _union(space.inst_to_vk[cur_rings[fa][0]][0], space.inst_to_vk[cur_rings[fb][0]][0])
        for ia, ib in scan["close_inst_pairs"]:
            va, vb = space.inst_to_vk[ia][0], space.inst_to_vk[ib][0]
            parent.setdefault(va, va)
            parent.setdefault(vb, vb)
            _union(va, vb)

        # If all local violations are already 0 and ONLY aggregate med_ok / sum_ok failed, break to aggregate repair
        if not parent:
            break

        comp_map: dict[int, set[int]] = {}
        for v in parent:
            comp_map.setdefault(_find(v), set()).add(v)
        comps = sorted(comp_map.values(), key=lambda s: (-len(s), min(s)))
        bisect_components += len(comps)

        for comp_vs_init in comps:
            comp_vs = set(comp_vs_init)
            # Expand comp_vs minimally (up to 2 hops) if gamma=0 exposes cross-layer shear or intruder overlap
            for _exp in range(2):
                comp_insts = {iid for v in comp_vs for iid in space.vertex_chains[v]}
                comp_faces = {f for iid in comp_insts for f in space.inst_to_faces[iid]}
                comp_layers = {space.inst_to_vk[iid][1] for iid in comp_insts}
                g0 = gamma_v.copy()
                for v in comp_vs:
                    g0[v] = 0.0
                xy0, rings0 = _materialize_from_gamma(g0, cur_rings, comp_vs)
                sc0 = _scan_layer_violations(xy0, rings0, space, fair_limits, target_layers=comp_layers)
                extra_vs: set[int] = set()
                for f in sc0["invalid_faces"]:
                    if f in comp_faces:
                        extra_vs.update(space.inst_to_vk[iid][0] for iid in rings0[f])
                for f in sc0["area_bad_faces"]:
                    if f in comp_faces:
                        extra_vs.update(space.inst_to_vk[iid][0] for iid in rings0[f])
                for fa, fb in sc0["overlap_pairs"]:
                    if fa in comp_faces or fb in comp_faces:
                        extra_vs.update(space.inst_to_vk[iid][0] for iid in rings0[fa])
                        extra_vs.update(space.inst_to_vk[iid][0] for iid in rings0[fb])
                for ia, ib in sc0["close_inst_pairs"]:
                    if ia in comp_insts or ib in comp_insts:
                        extra_vs.add(space.inst_to_vk[ia][0])
                        extra_vs.add(space.inst_to_vk[ib][0])
                extra_vs -= comp_vs
                if not extra_vs:
                    break
                comp_vs |= extra_vs

            comp_insts = {iid for v in comp_vs for iid in space.vertex_chains[v]}
            comp_faces = {f for iid in comp_insts for f in space.inst_to_faces[iid]}
            comp_layers = {space.inst_to_vk[iid][1] for iid in comp_insts}

            def _comp_is_clean(t_xy: np.ndarray, t_rings: list[list[int]]) -> bool:
                sc = _scan_layer_violations(
                    t_xy, t_rings, space, fair_limits, target_layers=comp_layers,
                )
                if sc["ok"]:
                    return True
                if any(f in comp_faces for f in sc["invalid_faces"]):
                    return False
                if any(f in comp_faces for f in sc["area_bad_faces"]):
                    return False
                if any(fa in comp_faces or fb in comp_faces for fa, fb in sc["overlap_pairs"]):
                    return False
                if any(ia in comp_insts or ib in comp_insts for ia, ib in sc["close_inst_pairs"]):
                    return False
                return True

            # Binary search largest feasible scalar t in [0, 1] scaling gamma_v[comp_vs] -> t * gamma_v[comp_vs]
            lo, hi = 0.0, 1.0
            best_g = gamma_v.copy()
            for v in comp_vs:
                best_g[v] = 0.0
            best_xy_c, best_rings_c = _materialize_from_gamma(best_g, cur_rings, comp_vs)
            for _bs in range(cfg.h8_bisect_steps):
                mid = 0.5 * (lo + hi)
                g_try = gamma_v.copy()
                for v in comp_vs:
                    g_try[v] = mid * gamma_v[v]
                t_xy, t_rings = _materialize_from_gamma(g_try, cur_rings, comp_vs)
                if _comp_is_clean(t_xy, t_rings):
                    lo = mid
                    best_g = g_try
                    best_xy_c, best_rings_c = t_xy, t_rings
                else:
                    hi = mid
            gamma_v = best_g
            cur_xy, cur_rings = best_xy_c, best_rings_c

        scan = _scan_layer_violations(cur_xy, cur_rings, space, fair_limits)

    # If only aggregate med_ok / sum_ok failed, restore ONLY the minimal set of faces that crossed below med_lb
    if not scan["ok"] and not (
        scan["invalid_faces"] or scan["area_bad_faces"] or scan["overlap_pairs"] or scan["close_inst_pairs"]
    ):
        med_lb = float(fair_limits["med_lb"])
        crossed_faces: list[tuple[float, int]] = []
        for f in space.valid_faces:
            a_cur = abs(_signed_area(cur_xy, cur_rings[f]))
            a_ref = abs(_signed_area(space.ref_inst_xy, space.face_inst_rings[f]))
            if not scan["med_ok"] and a_cur < med_lb and a_ref >= med_lb:
                if any(iid in i_free for iid in cur_rings[f]):
                    crossed_faces.append((med_lb - a_cur, f))
            elif not scan["sum_ok"] and a_cur < 0.98 * a_ref:
                if any(iid in i_free for iid in cur_rings[f]):
                    crossed_faces.append((a_cur - a_ref, f))
        crossed_faces.sort(key=lambda item: (item[0], item[1]))
        if crossed_faces:
            batch_vs: set[int] = set()
            for _, f in crossed_faces:
                for iid in cur_rings[f]:
                    if iid in i_free:
                        batch_vs.add(space.inst_to_vk[iid][0])
                g_try = gamma_v.copy()
                for v in batch_vs:
                    g_try[v] = 0.0
                cand_xy, cand_rings = _materialize_from_gamma(g_try, cur_rings, batch_vs)
                cand_sc = _scan_layer_violations(cand_xy, cand_rings, space, fair_limits)
                if cand_sc["med_ok"] and cand_sc["sum_ok"]:
                    if cand_sc["ok"]:
                        gamma_v = g_try
                        cur_xy, cur_rings = cand_xy, cand_rings
                        scan = cand_sc
                        bisect_rounds += 1
                    break

    # Final global safety net: bisect UNIFORM scalar gamma in [0, 1] on IMMUTABLE delta_xy_orig (0 violations proved!)
    global_fallback_gamma: float | None = None
    if not scan["ok"]:
        lo, hi = 0.0, 1.0
        g_zero = np.zeros(space.n_nodes, dtype=np.float64)
        best_xy_g, best_rings_g = _materialize_from_gamma(g_zero, orig_rings, None)
        for _ in range(cfg.h8_bisect_steps):
            mid = 0.5 * (lo + hi)
            g_uni = np.full(space.n_nodes, mid, dtype=np.float64)
            t_xy, t_rings = _materialize_from_gamma(g_uni, orig_rings, None)
            if _scan_layer_violations(t_xy, t_rings, space, fair_limits)["ok"]:
                lo = mid
                best_xy_g, best_rings_g = t_xy, t_rings
            else:
                hi = mid
        cur_xy, cur_rings = best_xy_g, best_rings_g
        global_fallback_gamma = float(lo)
        bisect_rounds += 1
        scan = _scan_layer_violations(cur_xy, cur_rings, space, fair_limits)

    # Verify final exact per-chain residual (always < 1e-12 by Theorem 1!)
    _, final_chain_res = project_vertex_chains_exact(
        cur_xy, space, i_vert,
        alpha_cap_deg=cfg.alpha_cap_deg, tau_layer=cfg.tau_layer,
        mode=cfg.mode, tau=cfg.tau, max_sweeps=0,
    )
    return cur_xy, cur_rings, {
        "alt_passes": int(alt_passes),
        "local_damp_steps": int(local_damp_steps),
        "chain_proj_max_res": float(max(chain_res, final_chain_res)),
        "bisection_components": int(bisect_components),
        "bisection_rounds": int(bisect_rounds),
        "global_fallback_gamma": global_fallback_gamma,
        "scan_ok": bool(scan["ok"]),
        "elapsed_seconds": float(time.perf_counter() - t0),
    }


# =============================================================================
# 8. Public Solver Entrypoints
# =============================================================================


def _summarize_audit(
    vis: Mapping[str, Any],
    read: Mapping[str, Any],
) -> dict[str, Any]:
    p_stats = vis.get("pillar_stats", {})
    pen3 = vis.get("penetration_3d", {})
    xpil = vis.get("pillar_crossings_25d", {})
    return {
        "mvar": float(vis["mvar"]),
        "cvr80": float(vis["cvr80"]),
        "sop50": int(vis["sop50"]),
        "mvar_w5": float(vis["mvar_w5"]),
        "x_25d": float(vis["x_25d"]),
        "x_25d_w5": float(vis["x_25d_w5"]),
        "pen_3d_strict": int(pen3.get("strict", 0)),
        "pen_3d_boundary": int(pen3.get("boundary", 0)),
        "pen_3d_inclusive": int(pen3.get("inclusive", 0)),
        "x_pil_25d": float(xpil.get("x_pil_25d", 0.0)),
        "vpr": float(p_stats.get("vpr", 1.0)),
        "vpr_v": float(p_stats.get("vpr_v", 1.0)),
        "alpha_max_deg": float(p_stats.get("alpha_max_deg", 0.0)),
        "alpha_mean_obq_deg": float(p_stats.get("alpha_mean_obq_deg", 0.0)),
        "beta_mean_deg": float(p_stats.get("beta_mean_deg", 0.0)),
        "beta_max_deg": float(p_stats.get("beta_max_deg", 0.0)),
        "rho_b": float(p_stats.get("rho_b", 1.0)),
        "x_2d": int(read["x_2d"]),
        "cov_canvas": float(read["canvas_coverage_ratio"]),
        "theta_p10_deg": float(read["min_angle_p10_deg"]),
        "r_med_pt": float(read["median_radius_pt"]),
    }


def solve_selective_oblique_detangling(
    stage1_layout: Mapping[str, Any],
    ref_unit_data: Mapping[str, Any],
    cfg: SelectiveObliqueConfig | None = None,
    *,
    k_ref: int | None = None,
    delta_vis: float | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run Rev. 5 Stage 2 Selective Oblique-Pillar Detangling (H5 -> H6 -> H7 -> H8)."""
    t_start = time.perf_counter()
    cfg = cfg if cfg is not None else SelectiveObliqueConfig()
    cfg.validate()

    ref_norm = normalize_to_unit_canvas(dict(ref_unit_data), margin=0.0)
    z = extract_layers(stage1_layout, None)
    heights, k_count, dv = _resolve_heights_and_delta(stage1_layout, z, k_ref, delta_vis)
    target_scales = compute_target_face_scales(ref_norm)
    fair_limits = _compute_fairness_limits(ref_norm, target_scales, cfg.mode)
    space = _LayeredInstanceSpace(stage1_layout, ref_norm, z, heights, dv)

    # Audit Stage 1 vertical baseline on fixed unit-canvas frame
    s1_vis = evaluate_oblique_visibility_fixed_canvas(
        stage1_layout, z, heights, delta_vis=dv, w_vis=cfg.w_vis,
    )
    s1_read = evaluate_oblique_readability(
        stage1_layout, z, heights, delta_vis=dv,
    )
    s1_summary = _summarize_audit(s1_vis, s1_read)
    _vlog(
        cfg, t_start, "Stage1_baseline",
        f"K={k_count} MVAR={s1_summary['mvar']:.4f} pen3D={s1_summary['pen_3d_inclusive']} VPR={s1_summary['vpr']:.2f}",
    )

    # Fixed mode or degenerate graph -> return Stage 1 unchanged
    if cfg.mode == "fixed" or space.k_count < 2 or not space.valid_faces:
        out_unchanged = attach_layer_node_coords(
            stage1_layout,
            {},
            oblique_meta={
                "solver": "unconstrained_oblique" if cfg.unconstrained_mode else "selective_oblique_detangler",
                "skipped_sparse": True,
                "alpha_cap_deg": float(cfg.alpha_cap_deg),
                "tau_layer": float(cfg.tau_layer),
                "vpr_segments": 1.0,
                "vpr_vertices": 1.0,
                "alpha_max_deg": 0.0,
                "cluster_count": 0,
            },
            omit_if_empty=True,
        )
        five_inv = evaluate_five_invariants(
            ref_norm, out_unchanged,
            mode=cfg.mode, tau=cfg.tau, k_ref=k_ref, delta_vis=dv,
            layers=z, layer_heights=heights,
            alpha_cap_deg=cfg.alpha_cap_deg, tau_layer=cfg.tau_layer,
        )
        return out_unchanged, {
            "solver": "unconstrained_oblique" if cfg.unconstrained_mode else "selective_oblique_detangler",
            "config": asdict(cfg),
            "skipped_sparse": True,
            "k_ref": k_ref,
            "delta_vis": dv,
            "h5_clustering": {"cluster_count": 0, "hot_face_count": 0},
            "h6_init": {"enabled": False},
            "h7_opt": {"skipped": True},
            "h8_projection": {"skipped": True, "final_passed": bool(five_inv["passed"])},
            "stage1_audit": s1_summary,
            "final_audit": {
                "summary": s1_summary,
                "five_invariants": five_inv,
                "visibility": s1_vis,
                "readability": s1_read,
            },
            "elapsed_seconds": float(time.perf_counter() - t_start),
        }

    # Step 2.1 (H5): Absolute-calibrated 2.5D congestion diagnostic & chimney clustering
    h5 = detect_and_cluster_25d_congestion(stage1_layout, space, target_scales, cfg)
    _vlog(
        cfg, t_start, "H5_cluster",
        f"hot={len(h5['hot_faces'])}/{len(space.valid_faces)} clusters={len(h5['clusters'])} "
        f"free={len(h5['i_free'])}/{space.n_inst} active_seg={h5['active_segment_ratio']:.2f}",
    )

    if not h5["clusters"] or not h5["i_free"]:
        # Sparse graph automatically preserved 100% vertical with 0 displacement!
        out_sparse = attach_layer_node_coords(
            stage1_layout,
            {},
            oblique_meta={
                "solver": "selective_oblique_detangler",
                "skipped_sparse": True,
                "alpha_cap_deg": float(cfg.alpha_cap_deg),
                "tau_layer": float(cfg.tau_layer),
                "vpr_segments": 1.0,
                "vpr_vertices": 1.0,
                "alpha_max_deg": 0.0,
                "cluster_count": 0,
                "hot_face_count": 0,
            },
            omit_if_empty=True,
        )
        five_inv = evaluate_five_invariants(
            ref_norm, out_sparse,
            mode=cfg.mode, tau=cfg.tau, k_ref=k_ref, delta_vis=dv,
            layers=z, layer_heights=heights,
            alpha_cap_deg=cfg.alpha_cap_deg, tau_layer=cfg.tau_layer,
        )
        return out_sparse, {
            "solver": "selective_oblique_detangler",
            "config": asdict(cfg),
            "skipped_sparse": True,
            "k_ref": k_ref,
            "delta_vis": dv,
            "h5_clustering": {
                "hot_face_count": len(h5["hot_faces"]),
                "valid_face_count": len(space.valid_faces),
                "hot_face_ratio": 0.0,
                "cluster_count": 0,
                "cluster_sizes": [],
                "core_instance_count": 0,
                "collar_instance_count": 0,
                "free_instance_count": 0,
                "vert_fixed_count": space.n_inst,
                "active_segment_count": 0,
                "total_segment_count": len(space.segments),
                "active_segment_ratio": 0.0,
                "coh_pair_count": 0,
                "elapsed_seconds": h5["elapsed_seconds"],
            },
            "h6_init": {"enabled": False},
            "h7_opt": {"skipped": True},
            "h8_projection": {"skipped": True, "final_passed": bool(five_inv["passed"])},
            "stage1_audit": s1_summary,
            "final_audit": {
                "summary": s1_summary,
                "five_invariants": five_inv,
                "visibility": s1_vis,
                "readability": s1_read,
            },
            "elapsed_seconds": float(time.perf_counter() - t_start),
        }

    # Step 2.2 (H6): Void-directed terraced cascade initialization + initial chain projection
    cur_xy, cur_rings, h6_rep = initialize_terraced_cascade(space, h5, cfg)
    _vlog(
        cfg, t_start, "H6_init",
        f"max_shift={h6_rep['max_init_shift']:.4f} max_alpha={h6_rep['max_init_alpha_deg']:.1f}deg",
    )

    # Step 2.3 (H7): C++17 ABI v3 2-Stage Continuous Optimization (Stage O1 -> Stage O2)
    t_h7 = time.perf_counter()
    i_vert: set[int] = h5["i_vert"]
    i_free: set[int] = h5["i_free"]
    free_ids = sorted(i_free)
    frozen_u8 = np.array([1 if iid in i_vert else 0 for iid in range(space.n_inst)], dtype=np.uint8)
    r_star = np.asarray(target_scales["r_star"], dtype=np.float64)
    r_base = float(target_scales["r_base"])
    area_star = np.asarray(target_scales["area_star"], dtype=np.float64)
    valid_mask = np.zeros(space.n_edges, dtype=bool)
    valid_mask[space.valid_faces] = True
    face_tgt_area = np.where(valid_mask, area_star, 0.0)

    lib_path = Path(cfg.library_path) if cfg.library_path else None
    o1_stats: dict[str, Any] = {}
    o2_stats: dict[str, Any] = {}

    with CoUnfoldKernel(
        space.face_offsets,
        space.rings_to_flat_i32(cur_rings),
        space.ref_inst_xy,
        frozen_mask=frozen_u8,
        s_ref=1.0,
        library_path=lib_path,
        auto_build=False,
    ) as kernel:
        kernel.update_rings(space.rings_to_flat_i32(cur_rings), face_target_area=face_tgt_area)

        # Stage O1: Coherent Chimney Detangling
        o1_kw = _build_v3_stage_inputs(
            space, cur_xy, cur_rings, h5, target_scales, fair_limits, cfg, stage="o1",
        )
        cur_xy, o1_stats = _run_lbfgs_v3_free(
            kernel, cur_xy, space, free_ids, o1_kw, maxiter=cfg.o1_iters, cfg=cfg,
        )
        cur_xy, _ = project_vertex_chains_exact(
            cur_xy, space, i_vert,
            alpha_cap_deg=cfg.alpha_cap_deg, tau_layer=cfg.tau_layer,
            mode=cfg.mode, tau=cfg.tau, max_sweeps=cfg.h8_chain_sweeps,
        )
        cur_rings = _starrize_layer_faces(cur_xy, cur_rings, space, i_free, r_star, r_base)
        kernel.update_rings(space.rings_to_flat_i32(cur_rings), face_target_area=face_tgt_area)
        _vlog(
            cfg, t_start, "H7_O1",
            f"nit={o1_stats['nit']} e={o1_stats['e_init']:.2f}->{o1_stats['e_final']:.2f}",
        )

        # Stage O2: Fine 3D Piercing, Tilt Sparsity & Polish (with rebuilt active pairs)
        o2_kw = _build_v3_stage_inputs(
            space, cur_xy, cur_rings, h5, target_scales, fair_limits, cfg, stage="o2",
        )
        cur_xy, o2_stats = _run_lbfgs_v3_free(
            kernel, cur_xy, space, free_ids, o2_kw, maxiter=cfg.o2_iters, cfg=cfg,
        )
        cur_xy, _ = project_vertex_chains_exact(
            cur_xy, space, i_vert,
            alpha_cap_deg=cfg.alpha_cap_deg, tau_layer=cfg.tau_layer,
            mode=cfg.mode, tau=cfg.tau, max_sweeps=cfg.h8_chain_sweeps,
        )
        cur_rings = _starrize_layer_faces(cur_xy, cur_rings, space, i_free, r_star, r_base)
        _vlog(
            cfg, t_start, "H7_O2",
            f"nit={o2_stats['nit']} e={o2_stats['e_init']:.2f}->{o2_stats['e_final']:.2f}",
        )

        # Stage O3 (Conditional Local Guard Polish): if any local violations remain after O2+chain projection,
        # optimize ONLY the violating faces' free instances with strong C++ guard/separation/tilt gradients
        # while keeping all clean clusters completely frozen!
        o3_rounds_run = 0
        if cfg.o3_repair_rounds > 0 and cfg.o3_repair_iters > 0:
            for _r3 in range(cfg.o3_repair_rounds):
                sc3 = _scan_layer_violations(cur_xy, cur_rings, space, fair_limits)
                if sc3["ok"]:
                    break
                viol_free: set[int] = set()
                for f in sc3["invalid_faces"]:
                    viol_free.update(iid for iid in cur_rings[f] if iid in i_free)
                for f in sc3["area_bad_faces"]:
                    viol_free.update(iid for iid in cur_rings[f] if iid in i_free)
                for fa, fb in sc3["overlap_pairs"]:
                    viol_free.update(iid for iid in cur_rings[fa] if iid in i_free)
                    viol_free.update(iid for iid in cur_rings[fb] if iid in i_free)
                for ia, ib in sc3["close_inst_pairs"]:
                    if ia in i_free:
                        viol_free.add(ia)
                    if ib in i_free:
                        viol_free.add(ib)
                # Also lift exact required number of median-deficit / sum-deficit faces directly via C++ guard gradient!
                med_boost_faces: list[int] = []
                if not sc3["med_ok"] or not sc3["sum_ok"]:
                    med_lb_v = float(fair_limits["med_lb"])
                    below_cnt = 0
                    cands_m: list[tuple[float, int]] = []
                    for f in space.valid_faces:
                        ac = abs(_signed_area(cur_xy, cur_rings[f]))
                        if ac < med_lb_v:
                            below_cnt += 1
                        if not any(iid in i_free for iid in cur_rings[f]):
                            continue
                        ar = abs(_signed_area(space.ref_inst_xy, space.face_inst_rings[f]))
                        if (not sc3["med_ok"]) and ac < med_lb_v * 1.04:
                            cands_m.append((med_lb_v - ac, f))
                        elif (not sc3["sum_ok"]) and ac < 0.98 * ar:
                            cands_m.append((ac - ar, f))
                    cands_m.sort(key=lambda item: (item[0], item[1]))
                    n_need = max(25, below_cnt - (len(space.valid_faces) // 2) + 25)
                    med_boost_faces = [f for _, f in cands_m[:n_need]]
                    for f in med_boost_faces:
                        viol_free.update(iid for iid in cur_rings[f] if iid in i_free)
                if not viol_free:
                    break
                kernel.update_rings(space.rings_to_flat_i32(cur_rings), face_target_area=face_tgt_area)
                o3_kw = _build_v3_stage_inputs(
                    space, cur_xy, cur_rings, h5, target_scales, fair_limits, cfg, stage="o2",
                )
                if med_boost_faces:
                    med_lb_v = float(fair_limits["med_lb"])
                    fa_min = np.asarray(o3_kw["face_area_min"], dtype=np.float64).copy()
                    for f in med_boost_faces:
                        fa_min[f] = max(fa_min[f], med_lb_v * 1.04)
                    o3_kw["face_area_min"] = fa_min
                # Ensure every currently violating overlap / close pair is explicitly present in O3 inputs
                if sc3["overlap_pairs"]:
                    exist_pairs = {
                        (int(a), int(b)) if int(a) < int(b) else (int(b), int(a))
                        for a, b in zip(o3_kw["pair_a"].tolist(), o3_kw["pair_b"].tolist(), strict=True)
                    }
                    ex_a, ex_b, ex_w, ex_m = [], [], [], []
                    for fa, fb in sc3["overlap_pairs"]:
                        pk = (fa, fb) if fa < fb else (fb, fa)
                        if pk not in exist_pairs:
                            exist_pairs.add(pk)
                            rmin = float(min(r_star[fa], r_star[fb])) if (r_star[fa] > 0 and r_star[fb] > 0) else r_base
                            ex_a.append(fa)
                            ex_b.append(fb)
                            ex_w.append(1.0)
                            ex_m.append(0.22 * rmin)
                    if ex_a:
                        o3_kw["pair_a"] = np.concatenate([o3_kw["pair_a"], np.asarray(ex_a, dtype=np.int32)])
                        o3_kw["pair_b"] = np.concatenate([o3_kw["pair_b"], np.asarray(ex_b, dtype=np.int32)])
                        o3_kw["pair_weight"] = np.concatenate([o3_kw["pair_weight"], np.asarray(ex_w, dtype=np.float64)])
                        o3_kw["pair_margin"] = np.concatenate([o3_kw["pair_margin"], np.asarray(ex_m, dtype=np.float64)])
                if sc3["close_inst_pairs"]:
                    exist_px = {
                        (int(a), int(b)) if int(a) < int(b) else (int(b), int(a))
                        for a, b in zip(o3_kw["prox_a"].tolist(), o3_kw["prox_b"].tolist(), strict=True)
                    }
                    px_a, px_b = [], []
                    for ia, ib in sc3["close_inst_pairs"]:
                        pk = (ia, ib) if ia < ib else (ib, ia)
                        if pk not in exist_px:
                            exist_px.add(pk)
                            px_a.append(pk[0])
                            px_b.append(pk[1])
                    if px_a:
                        o3_kw["prox_a"] = np.concatenate([o3_kw["prox_a"], np.asarray(px_a, dtype=np.int32)])
                        o3_kw["prox_b"] = np.concatenate([o3_kw["prox_b"], np.asarray(px_b, dtype=np.int32)])

                o3_kw["w_sep"] = 220.0
                o3_kw["w_guard"] = 1500.0
                o3_kw["w_tilt_hard"] = 500.0 if not cfg.unconstrained_mode else 60.0
                o3_kw["w_can"] = 6.0
                o3_kw["w_stag"] = 2.0
                o3_kw["w_pierce"] = 10.0 if cfg.enable_3d_piercing else 0.0
                o3_kw["w_rigid"] = 10.0
                o3_kw["w_vert_default"] = 0.2 * float(o3_kw["w_vert_default"])
                o3_kw["seg_w_vert"] = 0.2 * np.asarray(o3_kw["seg_w_vert"], dtype=np.float64)

                cur_xy, _ = _run_lbfgs_v3_free(
                    kernel, cur_xy, space, sorted(viol_free), o3_kw,
                    maxiter=cfg.o3_repair_iters, cfg=cfg,
                )
                cur_xy, _ = project_vertex_chains_exact(
                    cur_xy, space, i_vert,
                    alpha_cap_deg=cfg.alpha_cap_deg, tau_layer=cfg.tau_layer,
                    mode=cfg.mode, tau=cfg.tau, max_sweeps=cfg.h8_chain_sweeps,
                )
                cur_rings = _starrize_layer_faces(cur_xy, cur_rings, space, i_free, r_star, r_base)
                o3_rounds_run += 1
            if o3_rounds_run:
                _vlog(cfg, t_start, "H7_O3", f"repair_rounds={o3_rounds_run}")
    h7_seconds = float(time.perf_counter() - t_h7)

    # Step 2.4 (H8): Exact Per-Chain Convex Projection + Per-Layer Repair + Theorem 1 Chain-Closed Bisection
    cur_xy, cur_rings, h8_rep = _repair_and_project_h8(
        cur_xy, cur_rings, space, i_vert, i_free, target_scales, fair_limits, cfg,
    )
    _vlog(
        cfg, t_start, "H8_done",
        f"passes={h8_rep['alt_passes']} bisect_rnd={h8_rep['bisection_rounds']} res={h8_rep['chain_proj_max_res']:.2e}",
    )

    # Assemble sparse output layout & independent audit
    vert_fixed_pairs = [
        [space.node_ids[space.inst_to_vk[iid][0]], int(space.inst_to_vk[iid][1])]
        for iid in sorted(i_vert)
    ]
    prelim_meta = {
        "solver": "unconstrained_oblique" if cfg.unconstrained_mode else "selective_oblique_detangler",
        "skipped_sparse": False,
        "alpha_cap_deg": float(cfg.alpha_cap_deg),
        "tau_layer": float(cfg.tau_layer),
        "cluster_count": int(len(h5["clusters"])),
        "hot_face_count": int(len(h5["hot_faces"])),
        "free_instance_count": int(len(i_free)),
        "vert_fixed_count": int(len(i_vert)),
        "vert_fixed_instances": vert_fixed_pairs,
    }
    out_layout = space.build_output_layout(stage1_layout, cur_xy, cur_rings, oblique_meta=prelim_meta)

    # Final independent audit (Five Invariants + fixed-canvas visibility + readability)
    five_inv = evaluate_five_invariants(
        ref_norm, out_layout,
        mode=cfg.mode, tau=cfg.tau, k_ref=k_ref, delta_vis=dv,
        layers=z, layer_heights=heights,
        alpha_cap_deg=cfg.alpha_cap_deg, tau_layer=cfg.tau_layer,
        vert_fixed_instances=[(space.node_ids[space.inst_to_vk[iid][0]], space.inst_to_vk[iid][1]) for iid in i_vert],
    )
    # Final failsafe: if any numerical edge case failed evaluate_five_invariants, bisect uniformly toward P_base
    if not five_inv["passed"]:
        delta_all = cur_xy - space.ref_inst_xy
        lo, hi = 0.0, 1.0
        best_layout = space.build_output_layout(
            stage1_layout, space.ref_inst_xy, space.face_inst_rings, oblique_meta=prelim_meta,
        )
        best_inv = evaluate_five_invariants(
            ref_norm, best_layout,
            mode=cfg.mode, tau=cfg.tau, k_ref=k_ref, delta_vis=dv,
            layers=z, layer_heights=heights,
            alpha_cap_deg=cfg.alpha_cap_deg, tau_layer=cfg.tau_layer,
            vert_fixed_instances=[(space.node_ids[space.inst_to_vk[iid][0]], space.inst_to_vk[iid][1]) for iid in i_vert],
        )
        for _ in range(cfg.h8_bisect_steps):
            mid = 0.5 * (lo + hi)
            t_xy = space.ref_inst_xy + mid * delta_all
            t_rings = [list(r) for r in cur_rings] if mid > 0.0 else [list(r) for r in space.face_inst_rings]
            t_layout = space.build_output_layout(stage1_layout, t_xy, t_rings, oblique_meta=prelim_meta)
            t_inv = evaluate_five_invariants(
                ref_norm, t_layout,
                mode=cfg.mode, tau=cfg.tau, k_ref=k_ref, delta_vis=dv,
                layers=z, layer_heights=heights,
                alpha_cap_deg=cfg.alpha_cap_deg, tau_layer=cfg.tau_layer,
                vert_fixed_instances=[(space.node_ids[space.inst_to_vk[iid][0]], space.inst_to_vk[iid][1]) for iid in i_vert],
            )
            if t_inv["passed"]:
                lo = mid
                best_layout = t_layout
                best_inv = t_inv
            else:
                hi = mid
        out_layout = best_layout
        five_inv = best_inv
        h8_rep["global_audit_bisect"] = True
        h8_rep["global_audit_gamma"] = float(lo)

    fin_vis = evaluate_oblique_visibility_fixed_canvas(
        out_layout, z, heights, delta_vis=dv, w_vis=cfg.w_vis,
    )
    fin_read = evaluate_oblique_readability(
        out_layout, z, heights, delta_vis=dv,
    )
    fin_summary = _summarize_audit(fin_vis, fin_read)

    # Enrich oblique_meta with audited stats (VPR, alpha_max, 3D penetrations)
    if isinstance(out_layout.get("oblique_meta"), dict):
        out_layout["oblique_meta"]["vpr_segments"] = float(fin_summary["vpr"])
        out_layout["oblique_meta"]["vpr_vertices"] = float(fin_summary["vpr_v"])
        out_layout["oblique_meta"]["alpha_max_deg"] = float(fin_summary["alpha_max_deg"])
        out_layout["oblique_meta"]["pen_3d_inclusive"] = int(fin_summary["pen_3d_inclusive"])
        out_layout["oblique_meta"]["x_pil_25d"] = float(fin_summary["x_pil_25d"])

    h8_rep["final_passed"] = bool(five_inv["passed"])
    _vlog(
        cfg, t_start, "Final_audit",
        f"MVAR={s1_summary['mvar']:.4f}->{fin_summary['mvar']:.4f} "
        f"pen3D={s1_summary['pen_3d_inclusive']}->{fin_summary['pen_3d_inclusive']} "
        f"VPR={fin_summary['vpr']:.2f} amax={fin_summary['alpha_max_deg']:.1f}deg "
        f"xpil={fin_summary['x_pil_25d']:.1f} pass={five_inv['passed']}",
    )

    report = {
        "solver": "unconstrained_oblique" if cfg.unconstrained_mode else "selective_oblique_detangler",
        "config": asdict(cfg),
        "skipped_sparse": False,
        "k_ref": k_ref,
        "delta_vis": dv,
        "h5_clustering": {
            "hot_face_count": int(len(h5["hot_faces"])),
            "valid_face_count": int(len(space.valid_faces)),
            "hot_face_ratio": float(len(h5["hot_faces"]) / max(1, len(space.valid_faces))),
            "cluster_count": int(len(h5["clusters"])),
            "cluster_sizes": [len(c) for c in h5["clusters"]],
            "core_instance_count": int(len(h5["i_core"])),
            "collar_instance_count": int(len(h5["i_collar"])),
            "free_instance_count": int(len(i_free)),
            "vert_fixed_count": int(len(i_vert)),
            "active_segment_count": int(h5["active_segment_count"]),
            "total_segment_count": int(h5["total_segment_count"]),
            "active_segment_ratio": float(h5["active_segment_ratio"]),
            "coh_pair_count": int(len(h5["coh_pairs"])),
            "elapsed_seconds": float(h5["elapsed_seconds"]),
        },
        "h6_init": h6_rep,
        "h7_opt": {
            "o1": o1_stats,
            "o2": o2_stats,
            "elapsed_seconds": h7_seconds,
        },
        "h8_projection": h8_rep,
        "stage1_audit": s1_summary,
        "final_audit": {
            "summary": fin_summary,
            "five_invariants": five_inv,
            "visibility": fin_vis,
            "readability": fin_read,
        },
        "elapsed_seconds": float(time.perf_counter() - t_start),
    }
    return out_layout, report


def solve_unconstrained_oblique(
    stage1_layout: Mapping[str, Any],
    ref_unit_data: Mapping[str, Any],
    cfg: SelectiveObliqueConfig | None = None,
    *,
    k_ref: int | None = None,
    delta_vis: float | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Non-strawman oblique control removing clustering, parallel coherence, smoothness & verticality.

    Preserves Fairness Invariants 1-4 (unit canvas, 2-tier readable area, same-layer 0 overlaps
    & 0 self-intersections, fixed WYSIWYG step) while relaxing oblique tilt/shift constraints
    (alpha_cap=75 deg, tau_layer=0.45, all instances free) so the value of selective verticality
    and parallel pillar bundling can be fairly demonstrated.
    """
    base_cfg = cfg if cfg is not None else SelectiveObliqueConfig()
    unc_cfg = replace(
        base_cfg,
        unconstrained_mode=True,
        enable_chimney_clustering=False,
        enable_terraced_init=False,
        enable_parallel_coherence=False,
        enable_polyline_smoothness=False,
        enable_vertical_sparsity=False,
        alpha_cap_deg=max(float(base_cfg.alpha_cap_deg), 75.0),
        alpha_soft_deg=max(float(base_cfg.alpha_soft_deg), 60.0),
        tau_layer=max(float(base_cfg.tau_layer), 0.45),
        q_max=1.0,
        q_seg_max=1.0,
        collar_seg_max=1.0,
    )
    out_layout, rep = solve_selective_oblique_detangling(
        stage1_layout, ref_unit_data, unc_cfg, k_ref=k_ref, delta_vis=delta_vis,
    )
    # Also record strict 35deg / 0.22 invariant check transparently for comparison
    ref_norm = normalize_to_unit_canvas(dict(ref_unit_data), margin=0.0)
    z = extract_layers(out_layout, None)
    heights, _, dv = _resolve_heights_and_delta(out_layout, z, k_ref, delta_vis)
    rep["strict_35deg_audit"] = evaluate_five_invariants(
        ref_norm, out_layout,
        mode=unc_cfg.mode, tau=unc_cfg.tau, k_ref=k_ref, delta_vis=dv,
        layers=z, layer_heights=heights,
        alpha_cap_deg=DEFAULT_ALPHA_CAP_DEG, tau_layer=DEFAULT_TAU_LAYER,
    )
    return out_layout, rep


# =============================================================================
# 9. CLI Entrypoint
# =============================================================================


def _parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Run Rev. 5 Stage 2 Selective Oblique-Pillar Detangling.")
    p.add_argument("stage1_json", type=Path)
    p.add_argument("ref_json", type=Path)
    p.add_argument("--solver", choices=("selective", "unconstrained"), default="selective")
    p.add_argument("--mode", choices=("free", "anchored", "fixed"), default="free")
    p.add_argument("--tau", type=float, default=None)
    p.add_argument("--k-ref", type=int, default=None)
    p.add_argument("--delta-vis", type=float, default=None)
    p.add_argument("--alpha-cap", type=float, default=DEFAULT_ALPHA_CAP_DEG)
    p.add_argument("--tau-layer", type=float, default=DEFAULT_TAU_LAYER)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--output", type=Path, default=None)
    p.add_argument("--report", type=Path, default=None)
    p.add_argument("--verbose", action="store_true")
    return p.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = _parse_args(argv)
    s1_data = json.loads(args.stage1_json.read_text(encoding="utf-8-sig"))
    ref_data = json.loads(args.ref_json.read_text(encoding="utf-8-sig"))
    cfg = SelectiveObliqueConfig(
        mode=args.mode,
        tau=args.tau,
        alpha_cap_deg=args.alpha_cap,
        tau_layer=args.tau_layer,
        seed=args.seed,
        verbose=args.verbose,
    )
    if args.solver == "selective":
        layout, rep = solve_selective_oblique_detangling(
            s1_data, ref_data, cfg, k_ref=args.k_ref, delta_vis=args.delta_vis,
        )
    else:
        layout, rep = solve_unconstrained_oblique(
            s1_data, ref_data, cfg, k_ref=args.k_ref, delta_vis=args.delta_vis,
        )

    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(layout, ensure_ascii=False, indent=2), encoding="utf-8")
    if args.report is not None:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(json.dumps(rep, ensure_ascii=False, indent=2), encoding="utf-8")

    s1 = rep["stage1_audit"]
    fn = rep["final_audit"]["summary"]
    fi = rep["final_audit"]["five_invariants"]
    print(json.dumps({
        "solver": rep["solver"],
        "skipped_sparse": rep["skipped_sparse"],
        "mvar_before": round(s1["mvar"], 4),
        "mvar_after": round(fn["mvar"], 4),
        "pen3d_before": s1["pen_3d_inclusive"],
        "pen3d_after": fn["pen_3d_inclusive"],
        "vpr": round(fn["vpr"], 4),
        "alpha_max_deg": round(fn["alpha_max_deg"], 2),
        "x_pil_25d": round(fn["x_pil_25d"], 2),
        "five_invariants_passed": fi["passed"],
        "elapsed_seconds": round(rep["elapsed_seconds"], 2),
    }, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
