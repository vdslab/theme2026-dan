#!/usr/bin/env python3
"""Layer-Conditioned Goldilocks 2.5D Co-Layout Solver (Rev. 4, Phase 1B).

Implements the full 4-phase Layer-Conditioned Goldilocks Co-Layout pipeline
from research_plan_revision.md (§2.2, §2.4, §3.1-§3.5, §4.2, §5.2):

  - Phase 1: Core-Whisker-Island Topological Preconditioner + dynamic starrize
    & 2-opt + initial Z-layering (CCS + Canopy/Crossing-aware SA).
  - Phase 2-3 Outer Loop (r = 1..t_outer):
      * Move H2-A/B/C Hinge Unfolder (sector targets + dihedral flips +
        thin-layer elimination).
      * C++17 ABI v2 Stage C1 (Global Breath & De-clumping) -> dynamic starrize
        -> kernel.update_rings().
      * C++17 ABI v2 Stage C2 (Layer-Compression Fanning on P_same U P_merge,
        with cross-layer 2D repulsion strictly masked to zero) -> dynamic
        starrize -> SP3 Z re-optimization -> deterministic §3.5 acceptance gate.
  - Phase 4: Z-Fixed Goldilocks Final Polish (Stage C3 on P_same(z*) only with
    m_same = +0.22 r*, 4-azimuth canopy & centroid staggering) -> Selective
    Per-Layer Starrized Repair -> Crossing-Aware Water-Filling adaptive Z
    spacing -> full independent audit & viewer-ready layout JSON.

Also provides the non-strawman 2D-first control `solve_blind_goldilocks_2d`,
which uses the exact same Phase 1 preconditioner, dynamic starrize + 2-opt,
C++17 ABI v2 kernel (target-scale normalization, reg_blend=1.0, Goldilocks
stress, wedge/dihedral, void dispersion), and final Z budget, removing only
Z-layer conditioning (cross-layer masking), Hinge Unfolder, Z-fixed polish,
2.5D canopy/staggering, and 2.5D crossing-aware Z terms.
"""

from __future__ import annotations

import argparse
from contextlib import contextmanager
from dataclasses import asdict, dataclass
import json
import math
import os
from pathlib import Path
import sys
import threading
import time
from typing import Any, Callable, Sequence

# Guard against OpenBLAS/OMP thread oversubscription during standalone CLI runs
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from shapely import STRtree
from shapely.geometry import Polygon

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.hinge_unfolder import run_hinge_unfolder
from experiments.topology_preconditioner import (
    build_goldilocks_edge_sets,
    compute_target_scales,
    dynamic_starrize_and_2opt,
    run_core_whisker_island_preconditioner,
)
from experiments.visnotes_readability_metrics import (
    DEFAULT_CONGESTION_WEIGHTS_V4,
    DEFAULT_W_VIS,
    compute_canvas_coverage_metrics,
    compute_shape_quality_metrics,
    compute_target_face_scales,
    compute_triple_geometric_bounds,
    count_25d_contour_crossings,
    count_2d_contour_crossings,
    evaluate_goldilocks_fairness,
    evaluate_readability_metrics,
    normalize_to_unit_canvas,
    solve_adaptive_z_spacing_with_crossings,
    solve_z_with_canopy_and_crossings,
)
from experiments.visnotes_visibility import (
    PROJ_AZIMUTHS,
    PROJ_ELEVATION,
    attach_z_spacing_to_layout,
    canonical_z_step,
    compute_penetration_info,
    compute_physical_pillar_length,
    count_overlap_violations,
    evaluate_visibility,
    evaluate_z_slice_window_visibility,
    extract_overlaps_independent,
)
from native.co_unfold_kernel import CoUnfoldKernel, extract_csr_from_hypergraph
from solve_layers_compact import compact, initial_coloring, prepare_problem

EPS = 1e-12


@dataclass(frozen=True)
class GoldilocksCoLayoutConfig:
    """Configuration for Layer-Conditioned Goldilocks 2.5D Co-Layout."""

    mode: str = "free"  # "free" | "anchored" | "fixed"
    tau: float = math.inf
    seed: int = 0

    # Outer loop & Z-search budgets (deterministic iteration counts)
    t_outer: int = 3
    z_budget_init: int = 1800
    z_budget_mid: int = 2200
    z_budget_final: int = 8000
    lambda_canopy: float = 1.0
    lambda_xing: float = 0.05
    w_vis: int = DEFAULT_W_VIS
    adaptive_z: bool = True

    # All 6 required ablation switches (all True by default)
    enable_preconditioner: bool = True
    enable_starrize: bool = True
    enable_hinge_unfolder: bool = True
    enable_layer_masking: bool = True
    enable_z_fixed_polish: bool = True
    enable_crossing_z: bool = True

    # L-BFGS-B iteration budgets for Stages C1 / C2 / C3
    c1_iters: int = 25
    c2_iters: int = 35
    c3_iters: int = 55

    # Stage C1 weights (Global Breath & De-clumping — r=1 on clumped preconditioner starts)
    c1_w_sep: float = 2.5
    c1_w_void: float = 1.6
    c1_w_goldi: float = 1.8
    c1_w_reg: float = 2.0
    c1_w_wedge: float = 1.5
    c1_w_dih: float = 1.5
    c1_w_fan: float = 1.5
    c1_w_can: float = 0.0
    c1_w_stag: float = 0.0
    c1_w_guard: float = 6.0
    c1_w_box: float = 0.10

    # Stage C2 weights (Layer-Compression Fanning — controlled K-compression & angle opening)
    c2_w_sep: float = 4.5
    c2_w_void: float = 0.6
    c2_w_goldi: float = 1.8
    c2_w_reg: float = 2.6
    c2_w_wedge: float = 3.5
    c2_w_dih: float = 2.5
    c2_w_fan: float = 2.5
    c2_w_can: float = 1.2
    c2_w_stag: float = 0.2
    c2_w_guard: float = 14.0
    c2_w_box: float = 0.14

    # Stage C3 weights (Phase 4 Z-Fixed Goldilocks Final Polish)
    c3_w_sep: float = 18.0
    c3_w_void: float = 0.6
    c3_w_goldi: float = 4.0
    c3_w_reg: float = 8.0
    c3_w_wedge: float = 6.0
    c3_w_dih: float = 4.5
    c3_w_fan: float = 0.0
    c3_w_can: float = 8.0
    c3_w_stag: float = 3.0
    c3_w_guard: float = 30.0
    c3_w_box: float = 0.20

    # Active pair caps & geometry margins
    max_active_pairs: int = 14000
    max_canopy_pairs: int = 6000
    max_stag_pairs: int = 4500
    hinge_time_budget: float = 5.0
    box_margin: float = 0.015
    precond_margin: float = 0.03
    use_native_z: bool = True
    library_path: str | None = None
    verbose: bool = False
    skip_final_eval: bool = False

    def validate(self) -> None:
        if self.mode not in ("free", "anchored", "fixed"):
            raise ValueError(f"Unknown mode: {self.mode!r}")
        if self.mode == "anchored":
            if not (math.isfinite(self.tau) and self.tau > 0.0):
                raise ValueError(f"anchored mode requires finite tau > 0, got {self.tau!r}")
        if self.t_outer < 0:
            raise ValueError(f"t_outer must be >= 0, got {self.t_outer!r}")


def _vlog(
    cfg: GoldilocksCoLayoutConfig,
    t_start: float,
    tag: str,
    *,
    t_step: float | None = None,
    layers: np.ndarray | None = None,
    overlaps_cnt: int | None = None,
    extra: str = "",
) -> None:
    """Emit phase progress line to stderr when cfg.verbose is True."""
    if not cfg.verbose:
        return
    now = time.perf_counter()
    parts = [f"[goldilocks] {tag}", f"total={now - t_start:.2f}s"]
    if t_step is not None:
        parts.append(f"dt={now - t_step:.2f}s")
    if layers is not None:
        k_val = int(len(np.unique(layers))) if len(layers) else 0
        parts.append(f"K={k_val}")
    if overlaps_cnt is not None:
        parts.append(f"ov={int(overlaps_cnt)}")
    if extra:
        parts.append(extra)
    print(" ".join(parts), file=sys.stderr, flush=True)


# =============================================================================
# Data Cleaning, Coordinate Packing, and Projection Helpers
# =============================================================================


def _clean_unit_hypergraph(
    input_data: dict[str, Any],
) -> tuple[dict[str, Any], np.ndarray, list[list[int]]]:
    """Normalize input to [0, 1]^2 (margin=0.0) and deduplicate face rings, preserving original ID types."""
    norm = normalize_to_unit_canvas(input_data, margin=0.0)
    nodes = [
        {"id": n["id"], "x": float(n["x"]), "y": float(n["y"])}
        for n in norm.get("nodes", [])
    ]
    id_to_idx = {n["id"]: idx for idx, n in enumerate(nodes)}
    ref_xy = np.array([[n["x"], n["y"]] for n in nodes], dtype=np.float64)
    if len(ref_xy) == 0:
        ref_xy = np.zeros((0, 2), dtype=np.float64)

    clean_edges: list[dict[str, Any]] = []
    rings: list[list[int]] = []
    for edge in norm.get("hyperedges", []):
        seen: set[int] = set()
        ring: list[int] = []
        clean_node_ids: list[Any] = []
        for raw_nid in edge.get("nodes", []):
            idx = id_to_idx.get(raw_nid)
            if idx is None or idx in seen:
                continue
            seen.add(idx)
            ring.append(idx)
            clean_node_ids.append(raw_nid)
        out_edge = {k: v for k, v in edge.items() if k not in ("nodes", "layer")}
        out_edge["nodes"] = clean_node_ids
        clean_edges.append(out_edge)
        rings.append(ring)

    clean_data: dict[str, Any] = {
        "nodes": nodes,
        "hyperedges": clean_edges,
    }
    return clean_data, ref_xy, rings


def _build_layout_dict(
    template_data: dict[str, Any],
    xy: np.ndarray,
    rings: Sequence[Sequence[int]] | None = None,
    layers: Sequence[int] | np.ndarray | None = None,
    *,
    ref_xy: np.ndarray | None = None,
    overlaps: Sequence[tuple[int, int]] | None = None,
) -> dict[str, Any]:
    """Build a fresh hypergraph dict from coordinates, rings, and optional layers (preserving ID types)."""
    nodes_in = template_data["nodes"]
    nodes_out = [
        {
            "id": nodes_in[i]["id"],
            "x": float(xy[i, 0]),
            "y": float(xy[i, 1]),
        }
        for i in range(len(nodes_in))
    ]
    node_ids = [n["id"] for n in nodes_out]
    edges_out: list[dict[str, Any]] = []
    for f, edge in enumerate(template_data["hyperedges"]):
        new_edge = dict(edge)
        if rings is not None:
            new_edge["nodes"] = [node_ids[v] for v in rings[f]]
        if layers is not None:
            new_edge["layer"] = int(layers[f])
        else:
            new_edge.pop("layer", None)
        edges_out.append(new_edge)

    out: dict[str, Any] = {
        "nodes": nodes_out,
        "hyperedges": edges_out,
    }
    if overlaps is not None:
        out["overlaps"] = [[int(a), int(b)] for a, b in overlaps]
    if ref_xy is not None:
        out["initial_nodes"] = [
            {
                "id": nodes_in[i]["id"],
                "x": float(ref_xy[i, 0]),
                "y": float(ref_xy[i, 1]),
            }
            for i in range(len(nodes_in))
        ]
    return out


def _extract_xy_and_rings(data: dict[str, Any]) -> tuple[np.ndarray, list[list[int]]]:
    nodes = data.get("nodes", [])
    id_to_idx = {n["id"]: idx for idx, n in enumerate(nodes)}
    xy = np.array([[float(n["x"]), float(n["y"])] for n in nodes], dtype=np.float64)
    if len(xy) == 0:
        xy = np.zeros((0, 2), dtype=np.float64)
    rings: list[list[int]] = []
    for edge in data.get("hyperedges", []):
        seen: set[int] = set()
        ring: list[int] = []
        for nid in edge.get("nodes", []):
            idx = id_to_idx.get(nid)
            if idx is not None and idx not in seen:
                seen.add(idx)
                ring.append(idx)
        rings.append(ring)
    return xy, rings


def _rings_to_flat_i32(rings: Sequence[Sequence[int]], face_offsets: np.ndarray) -> np.ndarray:
    """Pack rings into a flat int32 array strictly matching CSR face_offsets."""
    total = int(face_offsets[-1])
    flat = np.empty(total, dtype=np.int32)
    for f, ring in enumerate(rings):
        start = int(face_offsets[f])
        stop = int(face_offsets[f + 1])
        if len(ring) != (stop - start):
            raise ValueError(
                f"Ring length mismatch at face {f}: got {len(ring)}, expected {stop - start}"
            )
        if stop > start:
            flat[start:stop] = np.asarray(ring, dtype=np.int32)
    return flat


def _signed_area(xy: np.ndarray, ring: Sequence[int]) -> float:
    k = len(ring)
    if k < 3:
        return 0.0
    pts = xy[np.asarray(ring, dtype=np.int64)]
    nxt = np.roll(pts, -1, axis=0)
    return 0.5 * float(np.sum(pts[:, 0] * nxt[:, 1] - nxt[:, 0] * pts[:, 1]))


def _ensure_ccw_ring(xy: np.ndarray, ring: list[int]) -> list[int]:
    if len(ring) >= 3 and _signed_area(xy, ring) < 0.0:
        return list(reversed(ring))
    return list(ring)


def _apply_dynamic_starrize(
    xy: np.ndarray,
    rings: list[list[int]],
    r_star: np.ndarray,
    *,
    enable_starrize: bool,
    ref_xy: np.ndarray | None = None,
    mode: str = "free",
    tau: float = math.inf,
) -> tuple[np.ndarray, list[list[int]]]:
    """Run dynamic starrize + 2-opt on all valid faces while preserving constraints."""
    xy_out = xy.copy()
    new_rings: list[list[int]] = []
    if not enable_starrize:
        for ring in rings:
            new_rings.append(_ensure_ccw_ring(xy_out, ring))
        return xy_out, new_rings

    for f, ring in enumerate(rings):
        if len(ring) < 3:
            new_rings.append(list(ring))
            continue
        rf = float(r_star[f]) if f < len(r_star) and r_star[f] > 0.0 else 0.02
        reordered = dynamic_starrize_and_2opt(
            xy_out,
            ring,
            r_star=rf,
            mu_sol=0.25,
            inplace_nudge=True,
        )
        new_rings.append(_ensure_ccw_ring(xy_out, list(reordered)))

    xy_out = _project_to_box_and_ball(xy_out, ref_xy, mode=mode, tau=tau, margin=0.002)
    # Re-verify orientation after box/ball projection
    for f, ring in enumerate(new_rings):
        if len(ring) >= 3 and _signed_area(xy_out, ring) < 0.0:
            new_rings[f] = list(reversed(ring))
    return xy_out, new_rings


def _project_to_box_and_ball(
    xy: np.ndarray,
    ref_xy: np.ndarray | None,
    *,
    mode: str,
    tau: float,
    margin: float = 0.002,
) -> np.ndarray:
    """Enforce [margin, 1-margin]^2 (or [0, 1]^2 in anchored) and L2 tau-ball."""
    out = np.asarray(xy, dtype=np.float64).copy()
    if len(out) == 0:
        return out
    if mode == "anchored" and ref_xy is not None and math.isfinite(tau):
        # Strictly inside [0, 1]^2 AND ||p_v - ref_xy_v||_2 <= tau - 1e-6
        rad = max(0.0, float(tau) - 1e-6)
        diff = out - ref_xy
        dist = np.linalg.norm(diff, axis=1)
        over = dist > rad
        if np.any(over):
            scale = rad / np.maximum(dist[over], EPS)
            out[over] = ref_xy[over] + diff[over] * scale[:, None]
        np.clip(out, 0.0, 1.0, out=out)
        # Second pass on ball after clip (convex intersection)
        diff2 = out - ref_xy
        dist2 = np.linalg.norm(diff2, axis=1)
        over2 = dist2 > rad
        if np.any(over2):
            scale2 = rad / np.maximum(dist2[over2], EPS)
            out[over2] = ref_xy[over2] + diff2[over2] * scale2[:, None]
        return out

    lo = float(margin)
    hi = 1.0 - float(margin)
    np.clip(out, lo, hi, out=out)
    return out


# =============================================================================
# Layer-Conditioned Pair Construction & ABI v2 Kernel Input Builder
# =============================================================================


def _compute_face_centroids_and_bboxes(
    xy: np.ndarray,
    rings: Sequence[Sequence[int]],
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return face arithmetic centroids (F, 2), bboxes (F, 4), and valid mask (F,)."""
    n_faces = len(rings)
    centroids = np.zeros((n_faces, 2), dtype=np.float64)
    bboxes = np.zeros((n_faces, 4), dtype=np.float64)
    valid = np.zeros(n_faces, dtype=bool)
    for f, ring in enumerate(rings):
        if len(ring) < 3:
            continue
        pts = xy[np.asarray(ring, dtype=np.int64)]
        centroids[f] = pts.mean(axis=0)
        bboxes[f, 0] = float(pts[:, 0].min())
        bboxes[f, 1] = float(pts[:, 1].min())
        bboxes[f, 2] = float(pts[:, 0].max())
        bboxes[f, 3] = float(pts[:, 1].max())
        valid[f] = True
    return centroids, bboxes, valid


def _build_density_grid_16x16(
    centroids: np.ndarray,
    valid: np.ndarray,
    face_weights: np.ndarray | None = None,
) -> np.ndarray:
    """Compute smoothed 16x16 face-density grid on [0, 1]^2 normalized to [0, 1]."""
    grid = np.zeros((16, 16), dtype=np.float64)
    idx = np.flatnonzero(valid)
    if len(idx) == 0:
        return grid
    pts = np.clip(centroids[idx], 0.0, 1.0 - 1e-9)
    ix = np.clip((pts[:, 0] * 16.0).astype(np.int64), 0, 15)
    iy = np.clip((pts[:, 1] * 16.0).astype(np.int64), 0, 15)
    w = np.ones(len(idx), dtype=np.float64) if face_weights is None else face_weights[idx]
    np.add.at(grid, (iy, ix), w)

    # 3-pass separable [0.25, 0.5, 0.25] Gaussian-like smoothing (zero-flux reflection)
    cur = grid
    for _ in range(3):
        p_x = np.pad(cur, ((0, 0), (1, 1)), mode="edge")
        cur = 0.25 * p_x[:, :-2] + 0.5 * p_x[:, 1:-1] + 0.25 * p_x[:, 2:]
        p_y = np.pad(cur, ((1, 1), (0, 0)), mode="edge")
        cur = 0.25 * p_y[:-2, :] + 0.5 * p_y[1:-1, :] + 0.25 * p_y[2:, :]

    gmax = float(cur.max())
    if gmax > EPS:
        cur = cur / gmax
    return np.ascontiguousarray(cur, dtype=np.float64)


def _select_merge_layer_pairs(
    layers: np.ndarray,
    overlaps: Sequence[tuple[int, int]],
    valid: np.ndarray,
    *,
    max_pairs: int = 3,
) -> set[tuple[int, int]]:
    """Select target layer pairs M for Stage C1/C2 layer compression.

    Picks the thinnest layers (fewest valid faces) and pairs each with the
    other layer having the smallest number of inter-layer overlapping pairs,
    yielding high-leverage layer-elimination targets.
    """
    if len(layers) == 0:
        return set()
    k_count = int(layers.max()) + 1
    if k_count <= 2:
        return set()

    layer_counts = np.zeros(k_count, dtype=np.int64)
    for f, lv in enumerate(layers.tolist()):
        if valid[f]:
            layer_counts[lv] += 1

    active_layers = [l for l in range(k_count) if layer_counts[l] > 0]
    if len(active_layers) <= 2:
        return set()

    # Count overlap conflicts between every layer pair
    conflict_counts: dict[tuple[int, int], int] = {}
    for a, b in overlaps:
        la = int(layers[a])
        lb = int(layers[b])
        if la == lb:
            continue
        key = (la, lb) if la < lb else (lb, la)
        conflict_counts[key] = conflict_counts.get(key, 0) + 1

    # Order layers from thinnest to thickest
    thin_order = sorted(active_layers, key=lambda l: (int(layer_counts[l]), l))
    target_pairs: set[tuple[int, int]] = set()
    used_layers: set[int] = set()
    limit = max_pairs + (1 if len(active_layers) >= 10 else 0)

    for src in thin_order:
        if len(target_pairs) >= limit:
            break
        if src in used_layers:
            continue
        best_partner: int | None = None
        best_key: tuple[int, int, int] | None = None
        for dst in active_layers:
            if dst == src or dst in used_layers:
                continue
            pair = (src, dst) if src < dst else (dst, src)
            c_cnt = conflict_counts.get(pair, 0)
            # Only meaningful if there is at least 1 overlap blocking direct merge
            if c_cnt <= 0:
                continue
            score = (c_cnt, int(layer_counts[dst]), abs(src - dst))
            if best_key is None or score < best_key:
                best_key = score
                best_partner = dst
        if best_partner is not None:
            pair = (src, best_partner) if src < best_partner else (best_partner, src)
            target_pairs.add(pair)
            used_layers.add(src)
            used_layers.add(best_partner)

    return target_pairs


def _extract_clique_hub_merge_pairs(
    overlaps: Sequence[tuple[int, int]],
    layers: np.ndarray,
    valid: np.ndarray,
    *,
    top_faces: int = 16,
    max_pairs: int = 240,
) -> set[tuple[int, int]]:
    """Select high-overlap-degree core face pairs (bottleneck clique omega) for targeted opening."""
    if not overlaps or len(layers) == 0:
        return set()
    deg = np.zeros(len(layers), dtype=np.int64)
    for a, b in overlaps:
        if valid[a] and valid[b]:
            deg[a] += 1
            deg[b] += 1
    hot_ids = np.argsort(-deg)[:top_faces]
    hot_set = {int(f) for f in hot_ids if deg[f] >= 3}
    if len(hot_set) < 2:
        return set()
    scored: list[tuple[int, int, int]] = []
    for a, b in overlaps:
        if a in hot_set and b in hot_set and int(layers[a]) != int(layers[b]):
            fa, fb = (int(a), int(b)) if a < b else (int(b), int(a))
            scored.append((-(int(deg[fa]) + int(deg[fb])), fa, fb))
    scored.sort()
    return {(fa, fb) for _, fa, fb in scored[:max_pairs]}


def _extract_candidate_face_pairs(
    bboxes: np.ndarray,
    centroids: np.ndarray,
    valid: np.ndarray,
    r_star: np.ndarray,
    *,
    pad_mult: float = 2.2,
    min_pad: float = 0.035,
    max_pairs: int = 14000,
    layers: np.ndarray | None = None,
    merge_layer_pairs: set[tuple[int, int]] | None = None,
    clique_face_pairs: set[tuple[int, int]] | None = None,
    layer_masking: bool = True,
) -> list[tuple[int, int, int]]:
    """Query STRtree for active nearby face pairs.

    Returns list of (fa, fb, role) with fa < fb where role is:
      0 = same layer (or blind 2D),
      1 = merge target layer pair or bottleneck-clique pair.
    Cross-layer non-merge pairs are strictly excluded when layer_masking=True.
    """
    valid_ids = np.flatnonzero(valid)
    if len(valid_ids) < 2:
        return []

    boxes: list[Polygon] = []
    for f in valid_ids.tolist():
        pad = max(min_pad, pad_mult * float(r_star[f]))
        x0, y0, x1, y1 = bboxes[f]
        boxes.append(
            Polygon(
                [
                    (x0 - pad, y0 - pad),
                    (x1 + pad, y0 - pad),
                    (x1 + pad, y1 + pad),
                    (x0 - pad, y1 + pad),
                ]
            )
        )

    tree = STRtree(boxes)
    left, right = tree.query(boxes, predicate="intersects")
    if len(left) == 0:
        return []

    mask = left < right
    left = left[mask]
    right = right[mask]
    if len(left) == 0:
        return []

    merge_set = merge_layer_pairs or set()
    clique_set = clique_face_pairs or set()
    kept_same: list[tuple[float, int, int, int]] = []
    kept_merge: list[tuple[float, int, int, int]] = []

    for li, ri in zip(left.tolist(), right.tolist(), strict=True):
        fa = int(valid_ids[li])
        fb = int(valid_ids[ri])
        if fa > fb:
            fa, fb = fb, fa
        if layer_masking and layers is not None:
            la = int(layers[fa])
            lb = int(layers[fb])
            if la == lb:
                role = 0
            else:
                lkey = (la, lb) if la < lb else (lb, la)
                if lkey in merge_set or (fa, fb) in clique_set:
                    role = 1
                else:
                    # Cross-layer non-merge pair: strictly zero 2D repulsion!
                    continue
        else:
            role = 0

        d2 = float(np.sum((centroids[fa] - centroids[fb]) ** 2))
        if role == 0:
            kept_same.append((d2, fa, fb, 0))
        else:
            kept_merge.append((d2, fa, fb, 1))

    if len(kept_same) + len(kept_merge) > max_pairs:
        kept_same.sort(key=lambda t: (t[0], t[1], t[2]))
        kept_merge.sort(key=lambda t: (t[0], t[1], t[2]))
        same_quota = min(len(kept_same), int(max_pairs * 0.72))
        merge_quota = min(len(kept_merge), max_pairs - same_quota)
        same_quota = min(len(kept_same), max_pairs - merge_quota)
        kept = kept_same[:same_quota] + kept_merge[:merge_quota]
    else:
        kept = kept_same + kept_merge

    kept.sort(key=lambda t: (t[1], t[2]))
    return [(fa, fb, role) for _, fa, fb, role in kept]


def _choose_dihedral_sign(
    xy: np.ndarray,
    u: int,
    w: int,
    ring_a: Sequence[int],
    ring_b: Sequence[int],
    eps_h: float = 0.25,
) -> float:
    """Choose optimal dihedral reflection sign s_ab in {+1, -1} at stage start."""
    ux, uy = float(xy[u, 0]), float(xy[u, 1])
    ex = float(xy[w, 0]) - ux
    ey = float(xy[w, 1]) - uy
    l2 = ex * ex + ey * ey + 1e-12
    inv_l2 = 1.0 / l2

    ha = [
        (ex * (float(xy[q, 1]) - uy) - ey * (float(xy[q, 0]) - ux)) * inv_l2
        for q in ring_a
        if q != u and q != w
    ]
    hb = [
        (ex * (float(xy[q, 1]) - uy) - ey * (float(xy[q, 0]) - ux)) * inv_l2
        for q in ring_b
        if q != u and q != w
    ]

    e_pos = sum(max(0.0, -h + eps_h) ** 2 for h in ha) + sum(max(0.0, +h + eps_h) ** 2 for h in hb)
    e_neg = sum(max(0.0, +h + eps_h) ** 2 for h in ha) + sum(max(0.0, -h + eps_h) ** 2 for h in hb)
    return 1.0 if e_pos <= e_neg else -1.0


def _build_canopy_and_stagger_pairs(
    centroids: np.ndarray,
    bboxes: np.ndarray,
    valid: np.ndarray,
    layers: np.ndarray,
    r_star: np.ndarray,
    delta_vis: float,
    *,
    w_vis: int = 5,
    max_canopy: int = 6000,
    max_stag: int = 4500,
    need_canopy: bool = True,
    need_stag: bool = True,
) -> dict[str, np.ndarray]:
    """Build cross-layer 4-azimuth canopy and adjacent-layer staggering pair arrays."""
    empty_i = np.zeros(0, dtype=np.int32)
    empty_f = np.zeros(0, dtype=np.float64)
    if (not need_canopy and not need_stag) or len(layers) == 0:
        return {
            "can_u": empty_i,
            "can_v": empty_i,
            "can_weight": empty_f,
            "stag_u": empty_i,
            "stag_v": empty_i,
            "stag_rmin": empty_f,
        }

    valid_ids = np.flatnonzero(valid)
    if len(valid_ids) < 2:
        return {
            "can_u": empty_i,
            "can_v": empty_i,
            "can_weight": empty_f,
            "stag_u": empty_i,
            "stag_v": empty_i,
            "stag_rmin": empty_f,
        }

    pitch = math.radians(PROJ_ELEVATION)
    z_shift_max = math.cos(pitch) * float(delta_vis) * float(w_vis)
    boxes: list[Polygon] = []
    for f in valid_ids.tolist():
        pad = max(0.04, 1.6 * float(r_star[f]) + z_shift_max)
        x0, y0, x1, y1 = bboxes[f]
        boxes.append(
            Polygon(
                [
                    (x0 - pad, y0 - pad),
                    (x1 + pad, y0 - pad),
                    (x1 + pad, y1 + pad),
                    (x0 - pad, y1 + pad),
                ]
            )
        )

    tree = STRtree(boxes)
    left, right = tree.query(boxes, predicate="intersects")
    mask = left < right
    left = left[mask]
    right = right[mask]

    can_items: list[tuple[float, int, int, float]] = []
    stag_items: list[tuple[float, int, int, float]] = []

    for li, ri in zip(left.tolist(), right.tolist(), strict=True):
        fa = int(valid_ids[li])
        fb = int(valid_ids[ri])
        la = int(layers[fa])
        lb = int(layers[fb])
        if la == lb:
            continue
        dz = abs(la - lb)
        if dz > w_vis:
            continue
        upper, lower = (fa, fb) if la > lb else (fb, fa)
        d2 = float(np.sum((centroids[upper] - centroids[lower]) ** 2))
        rmin = float(min(r_star[upper], r_star[lower]))
        rmax = float(max(r_star[upper], r_star[lower]))

        if need_canopy and d2 <= (3.2 * rmax + z_shift_max) ** 2:
            # Weight favors close-dz canopy overlap and larger upper faces
            cw = (1.0 / (1.0 + 0.35 * float(dz - 1))) * (float(r_star[upper]) / max(float(r_star[lower]), 1e-4))
            cw = float(min(3.0, max(0.25, cw)))
            can_items.append((d2, upper, lower, cw))

        if need_stag and dz <= 2 and d2 <= (2.4 * rmax + 2.0 * math.cos(pitch) * float(delta_vis)) ** 2:
            stag_items.append((d2, upper, lower, rmin))

    if len(can_items) > max_canopy:
        can_items.sort(key=lambda t: (t[0], t[1], t[2]))
        can_items = can_items[:max_canopy]
    if len(stag_items) > max_stag:
        stag_items.sort(key=lambda t: (t[0], t[1], t[2]))
        stag_items = stag_items[:max_stag]

    if can_items:
        can_u = np.array([t[1] for t in can_items], dtype=np.int32)
        can_v = np.array([t[2] for t in can_items], dtype=np.int32)
        can_weight = np.array([t[3] for t in can_items], dtype=np.float64)
    else:
        can_u, can_v, can_weight = empty_i, empty_i, empty_f

    if stag_items:
        stag_u = np.array([t[1] for t in stag_items], dtype=np.int32)
        stag_v = np.array([t[2] for t in stag_items], dtype=np.int32)
        stag_rmin = np.array([t[3] for t in stag_items], dtype=np.float64)
    else:
        stag_u, stag_v, stag_rmin = empty_i, empty_i, empty_f

    return {
        "can_u": can_u,
        "can_v": can_v,
        "can_weight": can_weight,
        "stag_u": stag_u,
        "stag_v": stag_v,
        "stag_rmin": stag_rmin,
    }


def _build_proximity_pairs(xy: np.ndarray, r_base: float, max_pairs: int = 8000) -> tuple[np.ndarray, np.ndarray]:
    """Find close non-identical vertex pairs for Term 5 minimum-distance barrier."""
    if len(xy) < 2:
        empty = np.zeros(0, dtype=np.int32)
        return empty, empty
    radius = max(0.32 * float(r_base), 0.005)
    tree = cKDTree(xy)
    pairs = sorted(tree.query_pairs(r=radius))
    if len(pairs) > max_pairs:
        pairs = pairs[:max_pairs]
    if not pairs:
        empty = np.zeros(0, dtype=np.int32)
        return empty, empty
    arr = np.asarray(pairs, dtype=np.int32)
    return np.ascontiguousarray(arr[:, 0]), np.ascontiguousarray(arr[:, 1])


def _build_stage_kernel_inputs(
    data: dict[str, Any],
    xy: np.ndarray,
    rings: list[list[int]],
    layers: np.ndarray,
    target_scales: dict[str, Any],
    *,
    stage: str,  # "c1" | "c2" | "c3" | "blind1" | "blind2"
    cfg: GoldilocksCoLayoutConfig,
    delta_vis: float,
    merge_layer_pairs: set[tuple[int, int]],
    clique_face_pairs: set[tuple[int, int]] | None = None,
    fan_targets: Sequence[tuple[int, int, float]] = (),
    community_ids: dict[int, int] | None = None,
    whisker_edges: list[tuple[int, int]] | None = None,
    layer_masking: bool = True,
    area_min_arr: np.ndarray | None = None,
    area_max_arr: np.ndarray | None = None,
    min_vertex_dist: float | None = None,
    face_target_area_override: np.ndarray | None = None,
) -> dict[str, Any]:
    """Assemble all ABI v2 keyword arguments for one L-BFGS-B continuation stage."""
    n_faces = len(rings)
    r_star = np.asarray(target_scales["r_star"], dtype=np.float64)
    area_star = np.asarray(target_scales["area_star"], dtype=np.float64)
    r_base = float(target_scales["r_base"])
    centroids, bboxes, valid = _compute_face_centroids_and_bboxes(xy, rings)
    ring_sets = [set(r) for r in rings]

    is_large_stage = n_faces >= 600
    # Select stage weights & margins
    if stage == "c1":
        w_sep = cfg.c1_w_sep
        w_void = cfg.c1_w_void
        w_goldi = cfg.c1_w_goldi
        w_reg = cfg.c1_w_reg
        w_wedge = cfg.c1_w_wedge
        w_dih = cfg.c1_w_dih
        w_fan = cfg.c1_w_fan if len(fan_targets) > 0 else 0.0
        w_can = cfg.c1_w_can
        w_stag = cfg.c1_w_stag
        w_guard = 22.0 if (is_large_stage and cfg.mode == "free") else cfg.c1_w_guard
        w_box = cfg.c1_w_box
        m_same_mult = 0.02
        m_merge_mult = 0.00
        merge_weight = 0.70
        active_merge = merge_layer_pairs
    elif stage == "c2":
        w_sep = cfg.c2_w_sep
        w_void = cfg.c2_w_void
        w_goldi = cfg.c2_w_goldi
        w_reg = cfg.c2_w_reg
        w_wedge = cfg.c2_w_wedge
        w_dih = cfg.c2_w_dih
        w_fan = cfg.c2_w_fan if len(fan_targets) > 0 else 0.0
        w_can = cfg.c2_w_can
        w_stag = cfg.c2_w_stag
        w_guard = 42.0 if (is_large_stage and cfg.mode == "free") else cfg.c2_w_guard
        w_box = cfg.c2_w_box
        m_same_mult = 0.10
        m_merge_mult = 0.08
        merge_weight = 1.20
        active_merge = merge_layer_pairs
    elif stage == "repair_large":
        # Continuous fairness barrier + strong layer-conditioned separation so remaining
        # undersized/bloat faces grow smoothly without smashing into same-layer neighbors!
        w_sep = 10.0
        w_void = 0.2
        w_goldi = 1.0
        w_reg = 4.0
        w_wedge = 2.5
        w_dih = 2.0
        w_fan = 0.0
        w_can = 0.0
        w_stag = 0.0
        w_guard = 140.0
        w_box = 0.20
        m_same_mult = 0.10
        m_merge_mult = 0.00
        merge_weight = 0.0
        active_merge = set()
    elif stage == "c3":
        w_sep = cfg.c3_w_sep
        w_void = cfg.c3_w_void
        w_goldi = cfg.c3_w_goldi
        w_reg = cfg.c3_w_reg
        w_wedge = cfg.c3_w_wedge
        w_dih = cfg.c3_w_dih
        w_fan = 0.0
        w_can = cfg.c3_w_can
        w_stag = cfg.c3_w_stag
        w_guard = cfg.c3_w_guard
        w_box = cfg.c3_w_box
        m_same_mult = 0.22
        m_merge_mult = 0.00
        merge_weight = 0.0
        active_merge = set()  # Strict Z-fixed P_same(z*) only!
    elif stage == "blind1":
        w_sep = 2.5
        w_void = 4.0
        w_goldi = 2.5
        w_reg = 2.0
        w_wedge = 1.5
        w_dih = 1.5
        w_fan = 0.0
        w_can = 0.0
        w_stag = 0.0
        w_guard = 22.0 if (is_large_stage and cfg.mode == "free") else 6.0
        w_box = 0.15
        m_same_mult = 0.05
        m_merge_mult = 0.0
        merge_weight = 0.0
        active_merge = set()
    else:  # "blind2"
        w_sep = 6.5
        w_void = 1.5
        w_goldi = 4.0
        w_reg = 4.0
        w_wedge = 3.0
        w_dih = 2.5
        w_fan = 0.0
        w_can = 0.0
        w_stag = 0.0
        w_guard = 42.0 if (is_large_stage and cfg.mode == "free") else 22.0
        w_box = 0.22
        m_same_mult = 0.16
        m_merge_mult = 0.0
        merge_weight = 0.0
        active_merge = set()

    # Extract layer-conditioned active pairs (P_same U P_merge, or all pairs if unmasked)
    active_clique = (clique_face_pairs or set()) if stage in ("c1", "c2") else set()
    active_pairs = _extract_candidate_face_pairs(
        bboxes,
        centroids,
        valid,
        r_star,
        pad_mult=2.2 if stage != "c3" else 2.5,
        min_pad=0.035,
        max_pairs=cfg.max_active_pairs,
        layers=layers,
        merge_layer_pairs=active_merge,
        clique_face_pairs=active_clique,
        layer_masking=layer_masking,
    )

    pa_list: list[int] = []
    pb_list: list[int] = []
    pw_list: list[float] = []
    pm_list: list[float] = []

    wedge_v: list[int] = []
    wedge_fa: list[int] = []
    wedge_fb: list[int] = []
    wedge_cos_thr: list[float] = []
    wedge_w: list[float] = []

    dih_u: list[int] = []
    dih_w_node: list[int] = []
    dih_fa: list[int] = []
    dih_fb: list[int] = []
    dih_sign: list[float] = []

    for fa, fb, role in active_pairs:
        shared = ring_sets[fa] & ring_sets[fb]
        n_sh = len(shared)
        rmin = float(min(r_star[fa], r_star[fb]))
        base_w = 1.0 if role == 0 else merge_weight

        if n_sh == 0:
            margin = (m_same_mult if role == 0 else m_merge_mult) * rmin
            pa_list.append(fa)
            pb_list.append(fb)
            pw_list.append(base_w)
            pm_list.append(margin)
        elif n_sh == 1:
            # Shared-1-vertex pair: gentle negative-margin separation + Term 9a angular wedge
            pa_list.append(fa)
            pb_list.append(fb)
            pw_list.append(0.35 * base_w)
            pm_list.append(-0.06 * rmin)
            if w_wedge > 0.0:
                v_sh = next(iter(shared))
                ka = len(rings[fa])
                kb = len(rings[fb])
                theta_a = math.pi * float(ka - 2) / float(ka)
                theta_b = math.pi * float(kb - 2) / float(kb)
                alpha_ab = min(math.pi - 0.10, 0.5 * (theta_a + theta_b) + 0.12)
                wedge_v.append(int(v_sh))
                wedge_fa.append(fa)
                wedge_fb.append(fb)
                wedge_cos_thr.append(math.cos(alpha_ab))
                wedge_w.append(base_w)
        elif n_sh == 2:
            # Shared-edge pair: gentle negative-margin separation + Term 9b dihedral reflection
            pa_list.append(fa)
            pb_list.append(fb)
            pw_list.append(0.25 * base_w)
            pm_list.append(-0.06 * rmin)
            if w_dih > 0.0:
                u_sh, w_sh = sorted(shared)
                s_ab = _choose_dihedral_sign(xy, u_sh, w_sh, rings[fa], rings[fb], eps_h=0.25)
                dih_u.append(int(u_sh))
                dih_w_node.append(int(w_sh))
                dih_fa.append(fa)
                dih_fb.append(fb)
                dih_sign.append(s_ab)
        else:
            # Shared >= 3 vertices (subset / heavy overlap): cannot separate in 2D cleanly
            pa_list.append(fa)
            pb_list.append(fb)
            pw_list.append(0.10 * base_w)
            pm_list.append(-0.10 * rmin)

    # Term 9c: Move H2-A fan targets
    fan_f: list[int] = []
    fan_v: list[int] = []
    fan_ex: list[float] = []
    fan_ey: list[float] = []
    if w_fan > 0.0 and fan_targets:
        for f_id, v_id, phi in fan_targets:
            if 0 <= f_id < n_faces and 0 <= v_id < len(xy) and valid[f_id]:
                fan_f.append(int(f_id))
                fan_v.append(int(v_id))
                fan_ex.append(math.cos(float(phi)))
                fan_ey.append(math.sin(float(phi)))

    # Term 8: Goldilocks band-tolerance distance potential
    # Use gentler skeleton pull (w_nbr) in C2/C3 so canvas coverage stays expanded!
    w_nbr_stage = 0.45 if stage in ("c1", "blind1") else 0.25
    goldi_scales = compute_target_scales(data)
    goldi_dict = build_goldilocks_edge_sets(
        data,
        xy,
        rings,
        layers,
        goldi_scales,
        community_ids=community_ids,
        whisker_edges=whisker_edges,
        w_edge=1.0,
        w_nbr=w_nbr_stage,
        w_rep=1.2,
    )

    # Term 1/2: Density grid & face layer pressure
    rho_grid = _build_density_grid_16x16(centroids, valid)
    face_pressure = np.zeros(n_faces, dtype=np.float64)
    if len(layers) == n_faces and n_faces > 0:
        k_max = max(1, int(layers.max()) + 1)
        layer_counts = np.bincount(layers, minlength=k_max).astype(np.float64)
        mean_cnt = max(1.0, float(layer_counts.mean()))
        for f in range(n_faces):
            if valid[f]:
                face_pressure[f] = min(1.5, max(0.35, float(layer_counts[int(layers[f])]) / mean_cnt))
    else:
        face_pressure[valid] = 1.0

    # Term 3 & Term 10: Canopy & oblique-projection centroid staggering
    can_stag = _build_canopy_and_stagger_pairs(
        centroids,
        bboxes,
        valid,
        layers,
        r_star,
        delta_vis,
        w_vis=cfg.w_vis,
        max_canopy=cfg.max_canopy_pairs,
        max_stag=cfg.max_stag_pairs,
        need_canopy=(w_can > 0.0),
        need_stag=(w_stag > 0.0),
    )

    # Term 5: Vertex proximity pairs & fairness area bounds
    prox_a, prox_b = _build_proximity_pairs(xy, r_base)
    reg_blend = np.ones(n_faces, dtype=np.float64)
    face_z = layers.astype(np.float64) if len(layers) == n_faces else np.zeros(n_faces, dtype=np.float64)
    min_d = float(min_vertex_dist) if min_vertex_dist is not None else (0.135 * r_base)
    min_edge = max(0.14 * r_base, 0.25 * float(np.median(target_scales["edge_len_star"])) if len(target_scales["edge_len_star"]) else 0.005)
    min_edge = min(min_edge, 0.40 * r_base)
    if is_large_stage and cfg.mode == "anchored":
        min_edge = min(min_edge, max(1e-5, 1.2 * min_d))
    eff_target_area = face_target_area_override if face_target_area_override is not None else area_star

    # Anchor weight in anchored mode (gentle regularization; strict ball enforced via bounds+projection)
    w_anc = 0.0
    if cfg.mode == "anchored" and math.isfinite(cfg.tau) and cfg.tau > 0.0:
        w_anc = 0.02 * (r_base / max(cfg.tau, r_base)) ** 2

    bm = float(cfg.box_margin) if cfg.mode != "anchored" else 0.002

    return {
        "pair_a": np.asarray(pa_list, dtype=np.int32),
        "pair_b": np.asarray(pb_list, dtype=np.int32),
        "pair_weight": np.asarray(pw_list, dtype=np.float64),
        "pair_margin": np.asarray(pm_list, dtype=np.float64),
        "w_sep": float(w_sep),
        "w_void": float(w_void),
        "w_tgt": 0.0,
        # With use_target_scale_norm=True, kernel multiplies w_grid by 1/r_base;
        # setting w_grid=r_base keeps effective void-dispersion weight at O(w_void).
        "w_grid": float(r_base),
        "face_pressure": face_pressure,
        "rho_grid": rho_grid,
        "grid_bounds": (0.0, 1.0, 0.0, 1.0),
        "w_can": float(w_can),
        "delta_vis": float(delta_vis),
        "elevation_deg": float(PROJ_ELEVATION),
        "face_z": face_z,
        "can_u": can_stag["can_u"],
        "can_v": can_stag["can_v"],
        "can_weight": can_stag["can_weight"],
        "w_rigid": float(w_reg),
        "reg_blend": reg_blend,
        "face_target_area": eff_target_area,
        "w_guard": float(w_guard),
        "w_flip_mult": 12.0,
        "min_edge_len": float(min_edge),
        "face_area_min": area_min_arr if area_min_arr is not None else (0.24 * area_star),
        "face_area_max": area_max_arr if area_max_arr is not None else (3.60 * area_star),
        "prox_a": prox_a,
        "prox_b": prox_b,
        "min_vertex_dist": float(min_d),
        "w_box": float(w_box),
        "box_bounds": (bm, 1.0 - bm, bm, 1.0 - bm),
        "w_anc": float(w_anc),
        # ABI v2
        "use_target_scale_norm": True,
        "r_base": float(r_base),
        "goldi_u": goldi_dict["goldi_u"],
        "goldi_v": goldi_dict["goldi_v"],
        "goldi_dlo": goldi_dict["goldi_dlo"],
        "goldi_dhi": goldi_dict["goldi_dhi"],
        "goldi_w": goldi_dict["goldi_w"],
        "w_goldi": float(w_goldi),
        "wedge_v": np.asarray(wedge_v, dtype=np.int32),
        "wedge_fa": np.asarray(wedge_fa, dtype=np.int32),
        "wedge_fb": np.asarray(wedge_fb, dtype=np.int32),
        "wedge_cos_thr": np.asarray(wedge_cos_thr, dtype=np.float64),
        "wedge_w": np.asarray(wedge_w, dtype=np.float64),
        "w_wedge": float(w_wedge),
        "dih_u": np.asarray(dih_u, dtype=np.int32),
        "dih_w": np.asarray(dih_w_node, dtype=np.int32),
        "dih_fa": np.asarray(dih_fa, dtype=np.int32),
        "dih_fb": np.asarray(dih_fb, dtype=np.int32),
        "dih_sign": np.asarray(dih_sign, dtype=np.float64),
        "dih_eps_h": 0.25,
        "w_dih": float(w_dih),
        "fan_f": np.asarray(fan_f, dtype=np.int32),
        "fan_v": np.asarray(fan_v, dtype=np.int32),
        "fan_ex": np.asarray(fan_ex, dtype=np.float64),
        "fan_ey": np.asarray(fan_ey, dtype=np.float64),
        "fan_cos_tol": math.cos(0.175),
        "w_fan": float(w_fan),
        "stag_u": can_stag["stag_u"],
        "stag_v": can_stag["stag_v"],
        "stag_rmin": can_stag["stag_rmin"],
        "stag_sigma": 0.45,
        "w_stag": float(w_stag),
    }


def _run_lbfgs_stage(
    kernel: CoUnfoldKernel,
    xy_init: np.ndarray,
    ref_xy: np.ndarray,
    eval_kwargs: dict[str, Any],
    *,
    maxiter: int,
    mode: str,
    tau: float,
    margin: float = 0.002,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Run one L-BFGS-B stage with robust gradient scaling and box/ball bounds."""
    n_nodes = len(xy_init)
    if n_nodes == 0 or maxiter <= 0:
        return xy_init.copy(), {"nit": 0, "nfev": 0, "e_init": 0.0, "e_final": 0.0}

    x0 = np.ascontiguousarray(xy_init.reshape(-1), dtype=np.float64)
    e0, g0, terms0 = kernel.evaluate_v2(x0, return_grad=True, **eval_kwargs)
    if not (math.isfinite(e0) and np.all(np.isfinite(g0))):
        return xy_init.copy(), {"nit": 0, "nfev": 1, "e_init": float("nan"), "e_final": float("nan")}

    g_norms = np.linalg.norm(g0.reshape(-1, 2), axis=1)
    nz = g_norms[g_norms > 1e-12]
    if len(nz) == 0:
        return xy_init.copy(), {"nit": 0, "nfev": 1, "e_init": float(e0), "e_final": float(e0)}

    # Robust gradient scaling prevents initial step-size blowup on dense hubs
    if n_nodes >= 700:
        g_ref = float(np.percentile(nz, 95))
        scale = max(1.0, g_ref * 12.0)
    else:
        g_ref = float(np.percentile(nz, 95))
        g_max = float(nz.max())
        scale = max(1.0, max(g_ref * 10.0, g_max * 2.5))
    inv_scale = 1.0 / scale

    # Coordinate box bounds
    if mode == "anchored" and math.isfinite(tau):
        rad = max(0.0, float(tau) - 1e-6)
        bounds = []
        for v in range(n_nodes):
            rx, ry = float(ref_xy[v, 0]), float(ref_xy[v, 1])
            bounds.append((max(0.0, rx - rad), min(1.0, rx + rad)))
            bounds.append((max(0.0, ry - rad), min(1.0, ry + rad)))
    else:
        lo = float(margin)
        hi = 1.0 - float(margin)
        bounds = [(lo, hi)] * (2 * n_nodes)

    best_x = x0.copy()
    best_e = float(e0)

    def fun_and_grad(x_vec: np.ndarray) -> tuple[float, np.ndarray]:
        nonlocal best_x, best_e
        e_val, g_val, _ = kernel.evaluate_v2(x_vec, return_grad=True, **eval_kwargs)
        if not (math.isfinite(e_val) and np.all(np.isfinite(g_val))):
            return 1e12, np.zeros_like(x_vec)
        if e_val < best_e:
            best_e = float(e_val)
            best_x = np.array(x_vec, dtype=np.float64, copy=True)
        return float(e_val) * inv_scale, np.ascontiguousarray(g_val * inv_scale, dtype=np.float64)

    res = minimize(
        fun_and_grad,
        x0,
        method="L-BFGS-B",
        jac=True,
        bounds=bounds,
        options={"maxiter": int(maxiter), "ftol": 1e-10, "gtol": 1e-8, "maxls": 25},
    )

    x_cand = best_x
    if np.all(np.isfinite(res.x)):
        e_res, _, _ = kernel.evaluate_v2(res.x, return_grad=False, **eval_kwargs)
        if math.isfinite(e_res) and e_res < best_e:
            best_e = float(e_res)
            x_cand = np.array(res.x, dtype=np.float64, copy=True)

    xy_out = _project_to_box_and_ball(
        x_cand.reshape(-1, 2),
        ref_xy,
        mode=mode,
        tau=tau,
        margin=margin,
    )
    e_final, _, terms_final = kernel.evaluate_v2(
        np.ascontiguousarray(xy_out.reshape(-1), dtype=np.float64),
        return_grad=False,
        **eval_kwargs,
    )
    return xy_out, {
        "nit": int(getattr(res, "nit", 0)),
        "nfev": int(getattr(res, "nfev", 0)),
        "e_init": float(e0),
        "e_final": float(e_final) if math.isfinite(e_final) else float(best_e),
        "terms_init": {k: float(v) for k, v in terms0.items()},
        "terms_final": {k: float(v) for k, v in terms_final.items()},
    }


# =============================================================================
# Selective Per-Layer Starrized Repair (Zero Violations & 2-Tier Fairness)
# =============================================================================


def _compute_fairness_bounds(
    ref_clean: dict[str, Any],
    target_scales: dict[str, Any],
    mode: str,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Compute per-face [a_min, a_max] and d_min matching evaluate_goldilocks_fairness."""
    area_star = np.asarray(target_scales["area_star"], dtype=np.float64)
    r_base = float(target_scales["r_base"])
    ref_xy, ref_rings = _extract_xy_and_rings(ref_clean)
    n_faces = len(ref_rings)

    a_ref = np.array([abs(_signed_area(ref_xy, r)) for r in ref_rings], dtype=np.float64)
    if mode in ("fixed", "anchored"):
        a_min = np.minimum(0.2025 * area_star, 0.55 * a_ref) * 1.06
        a_max = np.maximum(4.0 * area_star, 2.0 * a_ref) * 0.96
        if len(ref_xy) >= 2:
            d_ref = float(cKDTree(ref_xy).query(ref_xy, k=2)[0][:, 1].min())
        else:
            d_ref = r_base
        d_min_raw = min(0.12 * r_base, 0.35 * d_ref)
        d_min = (d_min_raw * 1.08) if d_min_raw > 1e-12 else 0.0
        return a_min, a_max, float(d_min)
    else:
        # Free mode: strictly enforce Goldilocks Invariant 2 with small safety buffer
        a_min = 0.225 * area_star  # >= 0.2025 * A*
        a_max = 3.80 * area_star   # <= 4.0 * A*
        d_min = 0.130 * r_base     # >= 0.12 * r_base
        return a_min, a_max, max(1e-6, float(d_min))


def _monotone_radial_declump(
    ref_xy: np.ndarray,
    rings: Sequence[Sequence[int]],
    target_scales: dict[str, Any],
    *,
    mode: str = "free",
    tau: float = math.inf,
    margin: float = 0.025,
) -> np.ndarray:
    """Topology-preserving monotone radial soft-compression of peripheral outliers + isotropic renormalization.

    Preserves exact relative topology and angular ordering inside the dense core (r <= R0),
    smoothly saturating only protruding peripheral outlier branches (r > R0) via
      phi(r) = R0 + delta * tanh((r - R0) / delta),
    then isotropically rescales into [margin, 1 - margin]^2 so the core expands naturally
    toward target face area A_f* without creating extra 2D overlaps or multi-hop face bloat.
    """
    n_nodes = len(ref_xy)
    if n_nodes < 3:
        return ref_xy.copy()

    # Large anchored layouts must keep their native low-overlap scale inside the tau-ball
    # instead of inflating collapsed cores by 9x toward Free A_f*!
    is_large_declump = len(rings) >= 600
    if mode == "anchored" and is_large_declump:
        return ref_xy.copy()

    area_star = np.asarray(target_scales["area_star"], dtype=np.float64)
    valid_faces = [f for f, r in enumerate(rings) if len(r) >= 3 and area_star[f] > 0.0]
    star_sub = area_star[np.asarray(valid_faces, dtype=np.int64)] if valid_faces else np.zeros(0)
    star_med = float(np.median(star_sub)) if len(star_sub) else 1e-6
    star_sum = float(star_sub.sum()) if len(star_sub) else 1e-6

    center = np.median(ref_xy, axis=0)
    vec = ref_xy - center[None, :]
    radii = np.hypot(vec[:, 0], vec[:, 1])
    rmax = float(radii.max())
    if rmax <= 1e-9:
        return ref_xy.copy()

    unit_dir = np.zeros_like(vec)
    nz = radii > 1e-12
    unit_dir[nz] = vec[nz] / radii[nz, None]

    best_xy = ref_xy.copy()
    best_key: Any = None
    span_tgt = max(0.5, 1.0 - 2.0 * float(margin))

    # Build candidate monotone radial maps (all strictly topology-preserving, <10 ms total!):
    # - For small/medium graphs (<600 faces): keep exact proven 4 tanh outlier-compression candidates.
    # - For large Free graphs (>=600 faces, e.g., Vispubdata): also include continuous concave power
    #   radial maps r' = (r / rmax)^gamma (gamma in {0.64, 0.56, 0.48}) which smoothly expand densely
    #   packed central cores into 50-65% canvas coverage WITHOUT increasing 2D overlaps or causing
    #   hundreds of post-hoc per-face swelling collisions!
    candidates: list[tuple[str, float, np.ndarray]] = []
    for q_core, kappa in ((92.0, 0.22), (88.0, 0.20), (82.0, 0.18), (75.0, 0.16)):
        r0 = float(np.percentile(radii, q_core))
        if r0 <= 1e-9 or rmax <= 1.08 * r0:
            cand = ref_xy.copy()
        else:
            delta = max(1e-6, kappa * r0)
            over = radii > r0
            new_r = radii.copy()
            new_r[over] = r0 + delta * np.tanh((radii[over] - r0) / delta)
            cand = center[None, :] + unit_dir * new_r[:, None]
        candidates.append(("tanh", q_core, cand))

    if is_large_declump and mode == "free":
        r_norm = np.clip(radii / max(rmax, 1e-12), 0.0, 1.0)
        for gamma in (0.64, 0.56, 0.48, 0.40):
            new_r = rmax * np.power(r_norm, gamma)
            cand = center[None, :] + unit_dir * new_r[:, None]
            candidates.append(("pow", gamma, cand))

    for kind, param, raw_cand in candidates:
        cand = raw_cand.copy()
        # Isotropic renormalization to [margin, 1 - margin]^2 (zero aspect distortion -> preserves angles!)
        xmin, ymin = float(cand[:, 0].min()), float(cand[:, 1].min())
        xmax, ymax = float(cand[:, 0].max()), float(cand[:, 1].max())
        span = max(xmax - xmin, ymax - ymin, 1e-9)
        scale = span_tgt / span
        cx = 0.5 * (xmin + xmax)
        cy = 0.5 * (ymin + ymax)
        cand[:, 0] = 0.5 + (cand[:, 0] - cx) * scale
        cand[:, 1] = 0.5 + (cand[:, 1] - cy) * scale
        cand = _project_to_box_and_ball(cand, ref_xy, mode=mode, tau=tau, margin=0.002)

        if not valid_faces:
            return cand

        areas = np.array([abs(_signed_area(cand, rings[f])) for f in valid_faces], dtype=np.float64)
        med_ok = float(np.median(areas)) >= 0.72 * star_med
        tot_ok = float(areas.sum()) >= 0.62 * star_sum
        bloat_cnt = int(np.count_nonzero(areas > 3.85 * star_sub))
        under_cnt = int(np.count_nonzero(areas < 0.215 * star_sub))
        deficit = max(0.0, 0.72 - float(np.median(areas)) / max(star_med, 1e-12)) + max(
            0.0, 0.62 - float(areas.sum()) / max(star_sum, 1e-12)
        )
        if is_large_declump and mode == "free":
            # Minimize remaining undersized + 2*bloat faces continuously while keeping median/total satisfied
            key = (0 if (med_ok and tot_ok) else 1, under_cnt + 2 * bloat_cnt, bloat_cnt, round(deficit, 4), 0 if kind == "tanh" else 1, -param)
        else:
            # Exact legacy lexicographic preference for small/medium graphs
            key = (0 if (med_ok and tot_ok) else 1, bloat_cnt, round(deficit, 4), -param)
        if best_key is None or key < best_key:
            best_key = key
            best_xy = cand

    return best_xy


def _repair_area_and_proximity(
    xy: np.ndarray,
    rings: list[list[int]],
    a_min: np.ndarray,
    a_max: np.ndarray,
    d_min: float,
    ref_xy: np.ndarray,
    *,
    mode: str,
    tau: float,
    max_passes: int = 16,
    area_star: np.ndarray | None = None,
    protect_hubs: bool = False,
) -> np.ndarray:
    """Locally repair undersized/oversized faces, aggregate area floors, and close vertices."""
    cur = xy.copy()
    n_nodes = len(cur)
    n_faces = len(rings)

    # Precompute vertex incidence degree to keep hub pivots stable when resizing petals
    v_deg = np.zeros(n_nodes, dtype=np.int64)
    valid_faces: list[int] = []
    for f, ring in enumerate(rings):
        if len(ring) >= 3 and a_min[f] > 0.0:
            valid_faces.append(f)
            for v in ring:
                v_deg[v] += 1

    for _ in range(max_passes):
        moved = False
        # 1. Per-face area repair (only violating faces!)
        for f in valid_faces:
            ring = rings[f]
            pts = cur[np.asarray(ring, dtype=np.int64)]
            area = abs(_signed_area(cur, ring))
            if area < a_min[f]:
                ctr = pts.mean(axis=0)
                if area < 1e-10:
                    r_reg = math.sqrt(
                        2.0 * a_min[f] * 1.15 / max(len(ring) * math.sin(2.0 * math.pi / len(ring)), 1e-6)
                    )
                    if protect_hubs:
                        hubs = [v for v in ring if v_deg[v] >= 2]
                        if len(hubs) == 1:
                            piv = cur[hubs[0]].copy()
                            piv_idx = ring.index(hubs[0])
                            for i, vid in enumerate(ring):
                                if vid == hubs[0]:
                                    continue
                                ang = 2.0 * math.pi * float(i - piv_idx) / float(len(ring))
                                cur[vid, 0] = piv[0] + r_reg * (math.cos(ang) - 1.0)
                                cur[vid, 1] = piv[1] + r_reg * math.sin(ang)
                        else:
                            for i, vid in enumerate(ring):
                                ang = 2.0 * math.pi * float(i) / float(len(ring))
                                cur[vid, 0] = ctr[0] + r_reg * math.cos(ang)
                                cur[vid, 1] = ctr[1] + r_reg * math.sin(ang)
                    else:
                        for i, vid in enumerate(ring):
                            ang = 2.0 * math.pi * float(i) / float(len(ring))
                            cur[vid, 0] = ctr[0] + r_reg * math.cos(ang)
                            cur[vid, 1] = ctr[1] + r_reg * math.sin(ang)
                else:
                    scale = min(1.85, math.sqrt((a_min[f] * 1.06) / max(area, 1e-12)))
                    if protect_hubs:
                        hubs = [v for v in ring if v_deg[v] >= 2]
                        free_vs = [v for v in ring if v_deg[v] <= 1]
                        if len(hubs) == 1 and free_vs:
                            # Anchor single shared hub: scaling free vertices around hub yields exact scale^2 area!
                            piv = cur[hubs[0]].copy()
                            for vid in free_vs:
                                cur[vid] = piv + (cur[vid] - piv) * scale
                        elif free_vs:
                            hub_sc = 1.0 + 0.25 * (scale - 1.0)
                            for vid in free_vs:
                                cur[vid] = ctr + (cur[vid] - ctr) * scale
                            for vid in hubs:
                                cur[vid] = ctr + (cur[vid] - ctr) * hub_sc
                        else:
                            sc_h = min(1.35, scale)
                            for vid in ring:
                                w_inv = 1.0 / math.sqrt(max(1.0, float(v_deg[vid])))
                                cur[vid] = ctr + (cur[vid] - ctr) * (1.0 + (sc_h - 1.0) * w_inv)
                    else:
                        for vid in ring:
                            cur[vid] = ctr + (cur[vid] - ctr) * scale
                moved = True
            elif area > a_max[f]:
                # Keep high-degree shared hubs anchored when shrinking bloated petals
                hubs = [v for v in ring if v_deg[v] >= 2]
                free_vs = [v for v in ring if v_deg[v] <= 1]
                scale = max(0.30, math.sqrt((a_max[f] * 0.90) / max(area, 1e-12)))
                if len(hubs) == 1 and free_vs:
                    piv = cur[hubs[0]].copy()
                    for vid in free_vs:
                        cur[vid] = piv + (cur[vid] - piv) * scale
                else:
                    ctr = pts.mean(axis=0)
                    for vid in ring:
                        cur[vid] = ctr + (cur[vid] - ctr) * scale
                moved = True

        # 2. Aggregate median / total area check in Free mode:
        # Use topology-preserving monotone radial expansion instead of per-face swelling,
        # so core areas grow cleanly without causing neighbor-to-neighbor overlap explosions!
        if mode == "free" and area_star is not None and valid_faces:
            cur_areas = np.array([abs(_signed_area(cur, rings[f])) for f in valid_faces], dtype=np.float64)
            star_sub = area_star[np.asarray(valid_faces, dtype=np.int64)]
            cur_sum = float(cur_areas.sum())
            star_sum = float(star_sub.sum())
            cur_med = float(np.median(cur_areas))
            star_med = float(np.median(star_sub))
            need_total = cur_sum < 0.60 * star_sum
            need_med = cur_med < 0.70 * star_med
            if need_total or need_med:
                # Try gentle global isotropic expansion toward [0.015, 0.985]^2 first (0 new overlaps!)
                xmin, ymin = float(cur[:, 0].min()), float(cur[:, 1].min())
                xmax, ymax = float(cur[:, 0].max()), float(cur[:, 1].max())
                span = max(xmax - xmin, ymax - ymin, 1e-9)
                if span < 0.96:
                    sc_iso = min(1.15, 0.965 / span)
                    cx, cy = 0.5 * (xmin + xmax), 0.5 * (ymin + ymax)
                    cur[:, 0] = 0.5 + (cur[:, 0] - cx) * sc_iso
                    cur[:, 1] = 0.5 + (cur[:, 1] - cy) * sc_iso
                    moved = True
                else:
                    # Only gently expand strictly undersized faces (< 0.75 * A_f*) to avoid bloating neighbors
                    for f, a_val in zip(valid_faces, cur_areas.tolist(), strict=True):
                        if a_val < 0.75 * float(area_star[f]) and a_val < 0.75 * float(a_max[f]):
                            ring = rings[f]
                            pts = cur[np.asarray(ring, dtype=np.int64)]
                            ctr = pts.mean(axis=0)
                            sc = min(1.12, math.sqrt((0.80 * float(area_star[f])) / max(a_val, 1e-12)))
                            if sc > 1.01:
                                for vid in ring:
                                    cur[vid] = ctr + (cur[vid] - ctr) * sc
                    moved = True

        # 3. Close vertex separation (only pairs closer than d_min!)
        if n_nodes >= 2 and d_min > 0.0:
            tree = cKDTree(cur)
            close_pairs = sorted(tree.query_pairs(r=d_min * 1.03))
            if close_pairs:
                disp = np.zeros_like(cur)
                counts = np.zeros(n_nodes, dtype=np.int64)
                for u, v in close_pairs:
                    vec = cur[u] - cur[v]
                    dist = float(np.hypot(vec[0], vec[1]))
                    if dist < 1e-10:
                        ang = 2.0 * math.pi * ((u * 73 + v * 37) % 360) / 360.0
                        ux, uy = math.cos(ang), math.sin(ang)
                    else:
                        ux, uy = vec[0] / dist, vec[1] / dist
                    push = 0.56 * (d_min * 1.06 - dist)
                    disp[u, 0] += push * ux
                    disp[u, 1] += push * uy
                    disp[v, 0] -= push * ux
                    disp[v, 1] -= push * uy
                    counts[u] += 1
                    counts[v] += 1
                nz = counts > 0
                cur[nz] += disp[nz] / counts[nz, None]
                moved = True

        cur = _project_to_box_and_ball(cur, ref_xy, mode=mode, tau=tau, margin=0.002)
        if not moved:
            break
    return cur


def _compute_exact_fairness_limits(
    ref_clean: dict[str, Any],
    target_scales: dict[str, Any],
    mode: str,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Return exact (indiv_lb, indiv_ub, d_v_min) matching evaluate_goldilocks_fairness."""
    area_star = np.asarray(target_scales["area_star"], dtype=np.float64)
    r_base = float(target_scales["r_base"])
    ref_xy, ref_rings = _extract_xy_and_rings(ref_clean)
    a_ref = np.array([abs(_signed_area(ref_xy, r)) for r in ref_rings], dtype=np.float64)
    if mode in ("fixed", "anchored"):
        indiv_lb = np.minimum(0.2025 * area_star, 0.55 * a_ref)
        indiv_ub = np.maximum(4.0 * area_star, 2.0 * a_ref)
        if len(ref_xy) >= 2:
            d_ref = float(cKDTree(ref_xy).query(ref_xy, k=2)[0][:, 1].min())
        else:
            d_ref = r_base
        d_v_min = min(0.12 * r_base, 0.35 * d_ref)
        return indiv_lb, indiv_ub, float(d_v_min) if d_v_min > 1e-12 else 0.0
    else:
        indiv_lb = 0.2025 * area_star
        indiv_ub = 4.0 * area_star
        d_v_min = 0.12 * r_base
        return indiv_lb, indiv_ub, max(1e-7, float(d_v_min))


def _compute_exact_aggregate_limits(
    ref_clean: dict[str, Any],
    target_scales: dict[str, Any],
    mode: str,
) -> tuple[float, float]:
    """Return exact (med_lb, sum_lb) matching evaluate_goldilocks_fairness for both free and anchored."""
    area_star = np.asarray(target_scales["area_star"], dtype=np.float64)
    ref_xy, ref_rings = _extract_xy_and_rings(ref_clean)
    valid = [f for f, r in enumerate(ref_rings) if len(r) >= 3 and area_star[f] > 0.0]
    if not valid:
        return 0.0, 0.0
    ref_areas = np.array([abs(_signed_area(ref_xy, ref_rings[f])) for f in valid], dtype=np.float64)
    star_areas = area_star[np.asarray(valid, dtype=np.int64)]
    ref_med = float(np.median(ref_areas))
    ref_sum = float(ref_areas.sum())
    star_med = float(np.median(star_areas))
    star_sum = float(star_areas.sum())
    if mode in ("fixed", "anchored"):
        return 0.85 * ref_med, 0.85 * ref_sum
    return max(0.65 * star_med, 0.85 * ref_med), 0.55 * star_sum


def _pinpoint_fairness_polish(
    ref_clean: dict[str, Any],
    xy: np.ndarray,
    rings: list[list[int]],
    target_scales: dict[str, Any],
    ref_xy: np.ndarray,
    *,
    mode: str,
    tau: float,
    enable_starrize: bool = True,
    max_micro_passes: int = 28,
    protect_hubs: bool = False,
) -> tuple[np.ndarray, list[list[int]]]:
    """Ultra-fast pinpoint repair touching ONLY faces/vertices violating exact Invariant 2/3 bounds.

    Handles individual [indiv_lb, indiv_ub], min vertex distance d_v_min, simplicity/CCW,
    AND exact aggregate (median >= med_lb, total >= sum_lb) for both Free and Anchored modes
    so large unfolded layouts (e.g., TPAMI K=24 / K=31) never fall back to global ref_xy rollback!
    """
    cur = _project_to_box_and_ball(xy, ref_xy, mode=mode, tau=tau, margin=0.002)
    cur_rings = [list(r) for r in rings]
    n_nodes = len(cur)
    r_star = np.asarray(target_scales["r_star"], dtype=np.float64)
    indiv_lb, indiv_ub, d_v_min = _compute_exact_fairness_limits(ref_clean, target_scales, mode)
    med_lb, sum_lb = _compute_exact_aggregate_limits(ref_clean, target_scales, mode)

    v_deg = np.zeros(n_nodes, dtype=np.int64)
    valid_faces: list[int] = []
    node_to_faces: list[list[int]] = [[] for _ in range(n_nodes)]
    for f, ring in enumerate(cur_rings):
        if len(ring) >= 3 and indiv_lb[f] > 0.0:
            valid_faces.append(f)
            for v in ring:
                v_deg[v] += 1
                node_to_faces[v].append(f)

    for _ in range(max_micro_passes):
        moved_verts: set[int] = set()

        # 1. Undersized faces (< 1.03 * indiv_lb)
        for f in valid_faces:
            ring = cur_rings[f]
            area = abs(_signed_area(cur, ring))
            if area < 1.03 * float(indiv_lb[f]):
                pts = cur[np.asarray(ring, dtype=np.int64)]
                ctr = pts.mean(axis=0)
                if area < 1e-10:
                    r_reg = math.sqrt(
                        2.0 * float(indiv_lb[f]) * 1.15
                        / max(len(ring) * math.sin(2.0 * math.pi / len(ring)), 1e-6)
                    )
                    for i, vid in enumerate(ring):
                        ang = 2.0 * math.pi * float(i) / float(len(ring))
                        cur[vid, 0] = ctr[0] + r_reg * math.cos(ang)
                        cur[vid, 1] = ctr[1] + r_reg * math.sin(ang)
                    moved_verts.update(ring)
                else:
                    sc = min(1.55, math.sqrt((1.09 * float(indiv_lb[f])) / max(area, 1e-12)))
                    if protect_hubs:
                        hubs = [v for v in ring if v_deg[v] >= 2]
                        free_vs = [v for v in ring if v_deg[v] <= 1]
                        if len(hubs) == 1 and free_vs:
                            piv = cur[hubs[0]].copy()
                            for vid in free_vs:
                                cur[vid] = piv + (cur[vid] - piv) * sc
                            moved_verts.update(free_vs)
                        elif free_vs:
                            hub_sc = 1.0 + 0.25 * (sc - 1.0)
                            for vid in free_vs:
                                cur[vid] = ctr + (cur[vid] - ctr) * sc
                            for vid in hubs:
                                cur[vid] = ctr + (cur[vid] - ctr) * hub_sc
                            moved_verts.update(ring)
                        else:
                            sc_h = min(1.32, sc)
                            for vid in ring:
                                w_inv = 1.0 / math.sqrt(max(1.0, float(v_deg[vid])))
                                cur[vid] = ctr + (cur[vid] - ctr) * (1.0 + (sc_h - 1.0) * w_inv)
                            moved_verts.update(ring)
                    else:
                        for vid in ring:
                            cur[vid] = ctr + (cur[vid] - ctr) * sc
                        moved_verts.update(ring)

        # 2. Oversized bloat faces (> 0.97 * indiv_ub)
        for f in valid_faces:
            ring = cur_rings[f]
            area = abs(_signed_area(cur, ring))
            if area > 0.97 * float(indiv_ub[f]):
                pts = cur[np.asarray(ring, dtype=np.int64)]
                hubs = [v for v in ring if v_deg[v] >= 2]
                free_vs = [v for v in ring if v_deg[v] <= 1]
                sc = max(0.32, math.sqrt((0.91 * float(indiv_ub[f])) / max(area, 1e-12)))
                if len(hubs) == 1 and free_vs:
                    piv = cur[hubs[0]].copy()
                    for vid in free_vs:
                        cur[vid] = piv + (cur[vid] - piv) * sc
                        moved_verts.add(vid)
                else:
                    ctr = pts.mean(axis=0)
                    for vid in ring:
                        cur[vid] = ctr + (cur[vid] - ctr) * sc
                    moved_verts.update(ring)

        # 3. Exact close vertex pairs (< 1.03 * d_v_min)
        if n_nodes >= 2 and d_v_min > 0.0:
            tree = cKDTree(cur)
            close_pairs = sorted(tree.query_pairs(r=1.03 * d_v_min))
            if close_pairs:
                disp = np.zeros_like(cur)
                cnt = np.zeros(n_nodes, dtype=np.int64)
                for u, v in close_pairs:
                    vec = cur[u] - cur[v]
                    dist = float(np.hypot(vec[0], vec[1]))
                    if dist < 1e-10:
                        ang = 2.0 * math.pi * ((u * 73 + v * 37) % 360) / 360.0
                        ux, uy = math.cos(ang), math.sin(ang)
                    else:
                        ux, uy = vec[0] / dist, vec[1] / dist
                    push = 0.56 * (1.06 * d_v_min - dist)
                    disp[u, 0] += push * ux
                    disp[u, 1] += push * uy
                    disp[v, 0] -= push * ux
                    disp[v, 1] -= push * uy
                    cnt[u] += 1
                    cnt[v] += 1
                    moved_verts.add(int(u))
                    moved_verts.add(int(v))
                nz = cnt > 0
                cur[nz] += disp[nz] / cnt[nz, None]

        # 3b. Exact aggregate median / total area check (handles BOTH Free max(0.65*A*, 0.85*ref)
        #     and Anchored 0.85*ref so TPAMI K=24/31 never triggers global ref_xy rollback!)
        if valid_faces and (med_lb > 0.0 or sum_lb > 0.0):
            cur_areas = np.array([abs(_signed_area(cur, cur_rings[f])) for f in valid_faces], dtype=np.float64)
            cur_med = float(np.median(cur_areas))
            cur_sum = float(cur_areas.sum())
            need_m = cur_med < 1.015 * med_lb
            need_s = cur_sum < 1.015 * sum_lb
            if need_m or need_s:
                # First try zero-overlap global isotropic expansion inside [0.012, 0.988]^2 (within tau ball)
                xmin, ymin = float(cur[:, 0].min()), float(cur[:, 1].min())
                xmax, ymax = float(cur[:, 0].max()), float(cur[:, 1].max())
                span = max(xmax - xmin, ymax - ymin, 1e-9)
                req_sc = math.sqrt(
                    max(
                        (1.03 * med_lb) / max(cur_med, 1e-12) if need_m else 1.0,
                        (1.03 * sum_lb) / max(cur_sum, 1e-12) if need_s else 1.0,
                    )
                )
                if mode == "free" and span < 0.965:
                    sc_iso = min(req_sc, 0.972 / span, 1.15)
                    if sc_iso > 1.005:
                        cx, cy = 0.5 * (xmin + xmax), 0.5 * (ymin + ymax)
                        cur[:, 0] = 0.5 + (cur[:, 0] - cx) * sc_iso
                        cur[:, 1] = 0.5 + (cur[:, 1] - cy) * sc_iso
                        moved_verts.update(range(n_nodes))
                else:
                    # Gently expand faces near/below the median threshold (or all non-bloated faces if only sum_lb is short)
                    tgt_a = max(1.05 * med_lb, 0.0)
                    sc_cap = min(1.12, max(1.03, req_sc)) if need_m else min(1.08, max(1.02, req_sc))
                    for f, a_val in zip(valid_faces, cur_areas.tolist(), strict=True):
                        eligible = (a_val < 1.25 * max(tgt_a, cur_med)) if need_m else True
                        if eligible and a_val < 0.72 * float(indiv_ub[f]):
                            ring = cur_rings[f]
                            pts = cur[np.asarray(ring, dtype=np.int64)]
                            ctr = pts.mean(axis=0)
                            sc = min(sc_cap, math.sqrt((0.85 * float(indiv_ub[f])) / max(a_val, 1e-12)))
                            if sc > 1.005:
                                for vid in ring:
                                    cur[vid] = ctr + (cur[vid] - ctr) * sc
                                moved_verts.update(ring)

        if moved_verts:
            cur = _project_to_box_and_ball(cur, ref_xy, mode=mode, tau=tau, margin=0.002)

        # 4. Re-verify simplicity & CCW ONLY on affected or invalid faces (prefer zero-nudge first!)
        check_faces = (
            sorted({f for v in moved_verts for f in node_to_faces[v]})
            if moved_verts
            else valid_faces
        )
        fixed_poly = False
        for f in check_faces:
            ring = cur_rings[f]
            sa = _signed_area(cur, ring)
            poly = Polygon(cur[np.asarray(ring, dtype=np.int64)])
            if sa <= 1e-13 or not poly.is_valid or poly.is_empty:
                rf = float(r_star[f]) if f < len(r_star) and r_star[f] > 0.0 else 0.02
                if enable_starrize:
                    # Try coordinate-preserving starrize first so d_v_min / area stay intact!
                    cand_r = _ensure_ccw_ring(
                        cur,
                        list(dynamic_starrize_and_2opt(cur, ring, r_star=rf, inplace_nudge=False)),
                    )
                    cand_p = Polygon(cur[np.asarray(cand_r, dtype=np.int64)])
                    if _signed_area(cur, cand_r) > 1e-13 and cand_p.is_valid and not cand_p.is_empty:
                        cur_rings[f] = cand_r
                    else:
                        cur_rings[f] = _ensure_ccw_ring(
                            cur,
                            list(dynamic_starrize_and_2opt(cur, ring, r_star=rf, inplace_nudge=True)),
                        )
                        cur = _project_to_box_and_ball(cur, ref_xy, mode=mode, tau=tau, margin=0.002)
                else:
                    cur_rings[f] = _ensure_ccw_ring(cur, ring)
                fixed_poly = True

        if not moved_verts and not fixed_poly:
            break

    return cur, cur_rings


def _fast_geom_violation_scan(
    xy: np.ndarray,
    rings: list[list[int]],
    a_min: np.ndarray,
    a_max: np.ndarray,
    d_min: float,
    area_star: np.ndarray,
    mode: str,
) -> tuple[list[int], int, bool, bool]:
    """Fast O(F + V log V) scan returning (bad_poly_faces, bad_area_cnt, has_close_verts, agg_ok)."""
    bad_polys: list[int] = []
    bad_area = 0
    areas_valid: list[float] = []
    stars_valid: list[float] = []
    for f, ring in enumerate(rings):
        if len(ring) < 3 or a_min[f] <= 0.0:
            continue
        sa = _signed_area(xy, ring)
        a_abs = abs(sa)
        areas_valid.append(a_abs)
        stars_valid.append(float(area_star[f]))
        if sa <= 1e-13:
            bad_polys.append(f)
        else:
            poly = Polygon(xy[np.asarray(ring, dtype=np.int64)])
            if not poly.is_valid or poly.is_empty:
                bad_polys.append(f)
        if a_abs < a_min[f] * 0.91 or a_abs > a_max[f] * 1.04:
            bad_area += 1

    has_close = False
    if len(xy) >= 2 and d_min > 0.0:
        tree = cKDTree(xy)
        dists = tree.query(xy, k=2)[0][:, 1]
        has_close = bool(float(dists.min()) < d_min * 0.94)

    agg_ok = True
    if mode == "free" and areas_valid:
        a_arr = np.asarray(areas_valid, dtype=np.float64)
        s_arr = np.asarray(stars_valid, dtype=np.float64)
        if float(a_arr.sum()) < 0.56 * float(s_arr.sum()) or float(np.median(a_arr)) < 0.66 * float(np.median(s_arr)):
            agg_ok = False
    return bad_polys, bad_area, has_close, agg_ok


def _enforce_goldilocks_invariants(
    ref_clean: dict[str, Any],
    xy: np.ndarray,
    rings: list[list[int]],
    layers: np.ndarray | None,
    target_scales: dict[str, Any],
    a_min: np.ndarray,
    a_max: np.ndarray,
    d_min: float,
    ref_xy: np.ndarray,
    *,
    mode: str,
    tau: float,
    k_ref: int,
    delta_vis: float,
    enable_starrize: bool,
    max_rounds: int = 6,
) -> tuple[np.ndarray, list[list[int]], dict[str, Any]]:
    """Fast iterative geometric invariant enforcer (strictly geometric; layers checked separately)."""
    _ = layers  # Geometric invariants only; avoids repeated O(F^2) same-layer overlap checks inside loop!
    r_star = np.asarray(target_scales["r_star"], dtype=np.float64)
    area_star = np.asarray(target_scales["area_star"], dtype=np.float64)
    cur_xy = xy.copy()
    cur_rings = [list(r) for r in rings]

    is_large_inv = len(cur_rings) >= 600
    # Fast early exit on large graphs when geometric fairness is already strictly satisfied
    if is_large_inv:
        init_fair = evaluate_goldilocks_fairness(
            ref_clean,
            _build_layout_dict(ref_clean, cur_xy, cur_rings, None),
            mode=mode, tau=tau, k_ref=k_ref, delta_vis=delta_vis, layers=None,
        )
        if init_fair["passed"]:
            return cur_xy, cur_rings, init_fair

    for rd in range(max_rounds):
        bad_polys, bad_area, has_close, agg_ok = _fast_geom_violation_scan(
            cur_xy, cur_rings, a_min, a_max, d_min, area_star, mode,
        )
        # Re-starrize ONLY invalid/CW polygons instead of all 1,419 faces every round!
        if bad_polys:
            for f in bad_polys:
                rf = float(r_star[f]) if f < len(r_star) and r_star[f] > 0.0 else 0.02
                if enable_starrize or rd > 0:
                    if is_large_inv:
                        cand_r = _ensure_ccw_ring(
                            cur_xy,
                            list(dynamic_starrize_and_2opt(cur_xy, cur_rings[f], r_star=rf, inplace_nudge=False)),
                        )
                        cand_p = Polygon(cur_xy[np.asarray(cand_r, dtype=np.int64)])
                        if _signed_area(cur_xy, cand_r) > 1e-13 and cand_p.is_valid and not cand_p.is_empty:
                            cur_rings[f] = cand_r
                        else:
                            cur_rings[f] = _ensure_ccw_ring(
                                cur_xy,
                                list(dynamic_starrize_and_2opt(cur_xy, cur_rings[f], r_star=rf, inplace_nudge=True)),
                            )
                    else:
                        cur_rings[f] = _ensure_ccw_ring(
                            cur_xy,
                            list(dynamic_starrize_and_2opt(cur_xy, cur_rings[f], r_star=rf, inplace_nudge=True)),
                        )
                else:
                    cur_rings[f] = _ensure_ccw_ring(cur_xy, cur_rings[f])
            cur_xy = _project_to_box_and_ball(cur_xy, ref_xy, mode=mode, tau=tau, margin=0.002)

        if not bad_polys and bad_area == 0 and not has_close and agg_ok:
            break

        cur_xy = _repair_area_and_proximity(
            cur_xy, cur_rings, a_min, a_max, d_min, ref_xy,
            mode=mode, tau=tau, max_passes=(8 if is_large_inv else 12), area_star=area_star,
            protect_hubs=is_large_inv,
        )

    # Final targeted starrize on any remaining invalid/CW faces only (preserves exact e564938 trajectory)
    bad_polys_end, _, _, _ = _fast_geom_violation_scan(
        cur_xy, cur_rings, a_min, a_max, d_min, area_star, mode,
    )
    if bad_polys_end:
        for f in bad_polys_end:
            rf = float(r_star[f]) if f < len(r_star) and r_star[f] > 0.0 else 0.02
            cur_rings[f] = _ensure_ccw_ring(
                cur_xy,
                list(dynamic_starrize_and_2opt(cur_xy, cur_rings[f], r_star=rf, inplace_nudge=True)),
            )
        cur_xy = _project_to_box_and_ball(cur_xy, ref_xy, mode=mode, tau=tau, margin=0.002)

    # Single exact geometric fairness check (layers=None -> zero redundant overlap extraction!)
    cand_data = _build_layout_dict(ref_clean, cur_xy, cur_rings, None)
    fairness = evaluate_goldilocks_fairness(
        ref_clean, cand_data,
        mode=mode, tau=tau, k_ref=k_ref, delta_vis=delta_vis, layers=None,
    )

    # If any individual area/bloat/proximity/validity residual remains, run ultra-fast pinpoint polish!
    if not fairness["passed"]:
        cur_xy, cur_rings = _pinpoint_fairness_polish(
            ref_clean, cur_xy, cur_rings, target_scales, ref_xy,
            mode=mode, tau=tau, enable_starrize=enable_starrize,
            max_micro_passes=(16 if is_large_inv else 28),
            protect_hubs=is_large_inv,
        )
        cand_data = _build_layout_dict(ref_clean, cur_xy, cur_rings, None)
        fairness = evaluate_goldilocks_fairness(
            ref_clean, cand_data,
            mode=mode, tau=tau, k_ref=k_ref, delta_vis=delta_vis, layers=None,
        )
    return cur_xy, cur_rings, fairness


def _same_layer_violation_pairs(
    data: dict[str, Any],
    layers: np.ndarray,
) -> list[tuple[int, int]]:
    """Fast O(sum_k F_k log F_k) per-layer STRtree same-layer overlap check (~250x faster).

    Groups valid polygons by layer and runs Shapely STRtree intersection ONLY within each
    layer (matching extract_overlaps_independent's area > 1e-9 threshold identically, while
    skipping the 99% cross-layer pairs that extract_overlaps_independent would otherwise test).
    """
    nodes = data.get("nodes", ())
    edges = data.get("hyperedges", ())
    if not edges or len(layers) == 0:
        return []

    coord = {n["id"]: (float(n["x"]), float(n["y"])) for n in nodes}
    by_layer: dict[int, list[tuple[int, Polygon]]] = {}
    for eid, edge in enumerate(edges):
        raw_nids = edge.get("nodes", ())
        pts = [coord[nid] for nid in raw_nids if nid in coord]
        if len(pts) < 3:
            continue
        poly = Polygon(pts)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly is None or poly.is_empty or float(poly.area) <= 1e-9:
            continue
        by_layer.setdefault(int(layers[eid]), []).append((eid, poly))

    violations: list[tuple[int, int]] = []
    for group in by_layer.values():
        if len(group) < 2:
            continue
        eids = [g[0] for g in group]
        polys = [g[1] for g in group]
        tree = STRtree(polys)
        left, right = tree.query(polys, predicate="intersects")
        for li, ri in zip(left.tolist(), right.tolist(), strict=True):
            if li >= ri:
                continue
            inter = polys[li].intersection(polys[ri])
            if inter is not None and not inter.is_empty and float(inter.area) > 1e-9:
                a, b = eids[li], eids[ri]
                violations.append((a, b) if a < b else (b, a))
    violations.sort()
    return violations


def _local_recolor_violations(
    data: dict[str, Any],
    layers: np.ndarray,
) -> np.ndarray:
    """Resolve any remaining same-layer overlap by locally recoloring one face."""
    overlaps = extract_overlaps_independent(data)
    z = np.asarray(layers, dtype=np.int64).copy()
    if not overlaps:
        return compact(z)

    adj: list[list[int]] = [[] for _ in range(len(z))]
    for a, b in overlaps:
        adj[a].append(b)
        adj[b].append(a)

    k_max = int(z.max()) + 1 if len(z) else 0
    for _ in range(len(z) + 1):
        bad = [
            (a, b) for a, b in overlaps if z[a] == z[b]
        ]
        if not bad:
            break
        # Pick face involved in most same-layer conflicts
        deg_bad: dict[int, int] = {}
        for a, b in bad:
            deg_bad[a] = deg_bad.get(a, 0) + 1
            deg_bad[b] = deg_bad.get(b, 0) + 1
        target = max(deg_bad.items(), key=lambda kv: (kv[1], -kv[0]))[0]
        forbidden = {int(z[nb]) for nb in adj[target]}
        assigned = False
        for cand_l in range(k_max):
            if cand_l not in forbidden:
                z[target] = cand_l
                assigned = True
                break
        if not assigned:
            z[target] = k_max
            k_max += 1
    return compact(z)


def selective_per_layer_starrized_repair(
    ref_clean: dict[str, Any],
    xy: np.ndarray,
    rings: list[list[int]],
    layers: np.ndarray,
    target_scales: dict[str, Any],
    *,
    mode: str,
    tau: float,
    k_ref: int,
    delta_vis: float,
    enable_starrize: bool = True,
    enforce_same_layer: bool = True,
    allow_local_recolor: bool = False,
    fallback_xy: np.ndarray | None = None,
    fallback_rings: list[list[int]] | None = None,
) -> tuple[np.ndarray, list[list[int]], np.ndarray, dict[str, Any]]:
    """Selective Per-Layer Starrized Repair (§3.4 Phase 4).

    Preserves global unfolding displacement by repairing ONLY violating faces
    and same-layer colliding pairs:
      1. Dynamic starrize + 2-opt on all faces -> zero self-intersections & CCW.
      2. Local per-face area/proximity repair for Invariant 2 violations only.
      3. If enforce_same_layer: local pushout on non-shared vertices of same-layer
         overlapping pairs, re-starrizing affected faces.
      4. Final fairness & zero-violation guarantee via targeted per-vertex
         partial blend toward fallback_xy (never global rollback unless required)
         or local recolor when allow_local_recolor=True.
    """
    ref_xy, _ = _extract_xy_and_rings(ref_clean)
    r_star = np.asarray(target_scales["r_star"], dtype=np.float64)
    a_min, a_max, d_min = _compute_fairness_bounds(ref_clean, target_scales, mode)

    cur_xy = _project_to_box_and_ball(xy, ref_xy, mode=mode, tau=tau, margin=0.002)
    cur_rings = [list(r) for r in rings]
    cur_layers = np.asarray(layers, dtype=np.int64).copy()

    is_large_rep = len(cur_rings) >= 600

    # Step 1-2: Fast geometric invariant enforcement with pinpoint convergence (layers=None)
    cur_xy, cur_rings, fairness = _enforce_goldilocks_invariants(
        ref_clean, cur_xy, cur_rings, None, target_scales,
        a_min, a_max, d_min, ref_xy,
        mode=mode, tau=tau, k_ref=k_ref, delta_vis=delta_vis,
        enable_starrize=enable_starrize, max_rounds=(2 if is_large_rep else 3),
    )

    # Step 3: Local same-layer overlap pushout (skipped on large+recolorable graphs to stay <10s!)
    pushout_passes = 0
    if enforce_same_layer and len(cur_layers) == len(cur_rings) and not (is_large_rep and allow_local_recolor):
        ring_sets = [set(r) for r in cur_rings]
        max_push = 3 if is_large_rep else 6
        for _ in range(max_push):
            cand_data = _build_layout_dict(ref_clean, cur_xy, cur_rings, cur_layers)
            bad_pairs = _same_layer_violation_pairs(cand_data, cur_layers)
            if not bad_pairs:
                break
            pushout_passes += 1
            disp = np.zeros_like(cur_xy)
            counts = np.zeros(len(cur_xy), dtype=np.int64)
            affected_faces: set[int] = set()
            for fa, fb in bad_pairs:
                affected_faces.add(fa)
                affected_faces.add(fb)
                pa = cur_xy[np.asarray(cur_rings[fa], dtype=np.int64)]
                pb = cur_xy[np.asarray(cur_rings[fb], dtype=np.int64)]
                ca = pa.mean(axis=0)
                cb = pb.mean(axis=0)
                vec = ca - cb
                dist = float(np.hypot(vec[0], vec[1]))
                if dist < 1e-8:
                    ang = 2.0 * math.pi * ((fa * 31 + fb * 17) % 360) / 360.0
                    ux, uy = math.cos(ang), math.sin(ang)
                else:
                    ux, uy = vec[0] / dist, vec[1] / dist
                step = 0.25 * float(min(r_star[fa], r_star[fb]))
                sh = ring_sets[fa] & ring_sets[fb]
                for v in cur_rings[fa]:
                    if v not in sh:
                        disp[v, 0] += step * ux
                        disp[v, 1] += step * uy
                        counts[v] += 1
                for v in cur_rings[fb]:
                    if v not in sh:
                        disp[v, 0] -= step * ux
                        disp[v, 1] -= step * uy
                        counts[v] += 1
            nz = counts > 0
            if not np.any(nz):
                break
            cur_xy[nz] += disp[nz] / counts[nz, None]
            cur_xy = _project_to_box_and_ball(cur_xy, ref_xy, mode=mode, tau=tau, margin=0.002)
            if enable_starrize:
                for f in sorted(affected_faces):
                    if len(cur_rings[f]) >= 3:
                        cur_rings[f] = _ensure_ccw_ring(
                            cur_xy,
                            list(
                                dynamic_starrize_and_2opt(
                                    cur_xy, cur_rings[f], r_star=float(r_star[f]), inplace_nudge=True
                                )
                            ),
                        )

    # Post-pushout geometric re-check ONLY if pushout actually moved vertices
    if pushout_passes > 0:
        cur_xy, cur_rings, fairness = _enforce_goldilocks_invariants(
            ref_clean, cur_xy, cur_rings, None, target_scales,
            a_min, a_max, d_min, ref_xy,
            mode=mode, tau=tau, k_ref=k_ref, delta_vis=delta_vis,
            enable_starrize=enable_starrize, max_rounds=(4 if is_large_rep else 2),
        )

    # Step 4: Same-layer resolution (local recolor or iterative local backoff preserving >90% movement)
    cand_data = _build_layout_dict(ref_clean, cur_xy, cur_rings, cur_layers)
    bad_pairs = _same_layer_violation_pairs(cand_data, cur_layers) if enforce_same_layer else []
    if bad_pairs and allow_local_recolor:
        cur_layers = _local_recolor_violations(cand_data, cur_layers)
        cand_data = _build_layout_dict(ref_clean, cur_xy, cur_rings, cur_layers)
        bad_pairs = _same_layer_violation_pairs(cand_data, cur_layers)

    used_selective_blend = False
    local_backoff_verts = 0
    if (bad_pairs or not fairness["passed"]) and fallback_xy is not None:
        # Unified Iterative Local Backoff (for BOTH Z-fixed and allow_local_recolor!):
        # Pulls back ONLY vertices involved in current violations — never globally rolls back
        # all 2,000+ unfolded vertices to ref_xy when only a handful of faces violate bounds!
        trial_xy = cur_xy.copy()
        trial_rings = [list(r) for r in cur_rings]
        backoff_alpha = np.zeros(len(cur_xy), dtype=np.float64)
        indiv_lb, indiv_ub, d_v_min = _compute_exact_fairness_limits(ref_clean, target_scales, mode)
        backoff_steps = 6 if is_large_rep else 12
        backoff_inc = 0.50 if is_large_rep else 0.35
        for _step in range(backoff_steps):
            touch_vs: set[int] = set()
            touch_fs: set[int] = set()
            if enforce_same_layer and not allow_local_recolor:
                t_data = _build_layout_dict(ref_clean, trial_xy, trial_rings, cur_layers)
                t_bad = _same_layer_violation_pairs(t_data, cur_layers)
                for fa, fb in t_bad:
                    touch_fs.add(fa)
                    touch_fs.add(fb)
                    touch_vs.update(trial_rings[fa])
                    touch_vs.update(trial_rings[fb])

            # Check exact per-face area / orientation / validity violations
            for f, ring in enumerate(trial_rings):
                if len(ring) < 3 or indiv_lb[f] <= 0.0:
                    continue
                sa = _signed_area(trial_xy, ring)
                if sa <= 1e-13 or abs(sa) < float(indiv_lb[f]) or abs(sa) > float(indiv_ub[f]):
                    touch_fs.add(f)
                    touch_vs.update(ring)
                else:
                    poly = Polygon(trial_xy[np.asarray(ring, dtype=np.int64)])
                    if not poly.is_valid or poly.is_empty:
                        touch_fs.add(f)
                        touch_vs.update(ring)

            # Check exact close vertex violations
            if len(trial_xy) >= 2 and d_v_min > 0.0:
                tree = cKDTree(trial_xy)
                for u, v in tree.query_pairs(r=d_v_min * 1.01):
                    touch_vs.add(int(u))
                    touch_vs.add(int(v))

            if not touch_vs:
                break

            snap_now = (_step >= backoff_steps - 2)
            for v in touch_vs:
                backoff_alpha[v] = 1.0 if snap_now else min(1.0, backoff_alpha[v] + backoff_inc)
                a_v = float(backoff_alpha[v])
                trial_xy[v] = (1.0 - a_v) * cur_xy[v] + a_v * fallback_xy[v]
            trial_xy = _project_to_box_and_ball(trial_xy, ref_xy, mode=mode, tau=tau, margin=0.002)

            # Re-starrize faces incident to backed-off vertices
            for f, ring in enumerate(trial_rings):
                if len(ring) >= 3 and (f in touch_fs or any(v in touch_vs for v in ring)):
                    if enable_starrize:
                        trial_rings[f] = _ensure_ccw_ring(
                            trial_xy,
                            list(
                                dynamic_starrize_and_2opt(
                                    trial_xy, ring, r_star=float(r_star[f]), inplace_nudge=False
                                )
                            ),
                        )
                    else:
                        trial_rings[f] = _ensure_ccw_ring(trial_xy, ring)

        # First verify backed-off layout directly BEFORE calling pinpoint polish!
        # Calling pinpoint polish unconditionally on an already-fair Z-fixed layout expands
        # borderline valid faces (< 1.03*indiv_lb) and can re-trigger same-layer collisions.
        trial_layers = cur_layers
        t_data = _build_layout_dict(ref_clean, trial_xy, trial_rings, trial_layers)
        t_bad = _same_layer_violation_pairs(t_data, trial_layers) if enforce_same_layer else []
        if t_bad and allow_local_recolor:
            trial_layers = _local_recolor_violations(t_data, trial_layers)
            t_data = _build_layout_dict(ref_clean, trial_xy, trial_rings, trial_layers)
            t_bad = _same_layer_violation_pairs(t_data, trial_layers)

        t_fair = (
            evaluate_goldilocks_fairness(
                ref_clean, t_data, mode=mode, tau=tau,
                k_ref=k_ref, delta_vis=delta_vis, layers=None,
            )
            if not t_bad
            else {"passed": False}
        )

        # Only run pinpoint polish if fairness is still unsatisfied after local backoff
        if not t_fair["passed"]:
            trial_xy, trial_rings = _pinpoint_fairness_polish(
                ref_clean, trial_xy, trial_rings, target_scales, ref_xy,
                mode=mode, tau=tau, enable_starrize=enable_starrize,
                max_micro_passes=(12 if is_large_rep else 18),
                protect_hubs=is_large_rep,
            )
            trial_layers = cur_layers
            t_data = _build_layout_dict(ref_clean, trial_xy, trial_rings, trial_layers)
            t_bad = _same_layer_violation_pairs(t_data, trial_layers) if enforce_same_layer else []
            if t_bad and allow_local_recolor:
                trial_layers = _local_recolor_violations(t_data, trial_layers)
                t_data = _build_layout_dict(ref_clean, trial_xy, trial_rings, trial_layers)
                t_bad = _same_layer_violation_pairs(t_data, trial_layers)
            elif t_bad and not allow_local_recolor:
                # Snap ONLY newly colliding vertices back to fallback_xy (preserving 90%+ C3 improvement)
                for _snap_it in range(2):
                    snap_vs: set[int] = set()
                    for fa, fb in t_bad:
                        snap_vs.update(trial_rings[fa])
                        snap_vs.update(trial_rings[fb])
                    if not snap_vs:
                        break
                    for v in snap_vs:
                        backoff_alpha[v] = 1.0
                        trial_xy[v] = fallback_xy[v]
                    if fallback_rings is not None:
                        for f, ring in enumerate(trial_rings):
                            if any(v in snap_vs for v in ring):
                                if all(backoff_alpha[v] >= 1.0 - 1e-12 for v in ring):
                                    trial_rings[f] = list(fallback_rings[f])
                                elif len(ring) >= 3:
                                    trial_rings[f] = _ensure_ccw_ring(trial_xy, ring)
                    t_data = _build_layout_dict(ref_clean, trial_xy, trial_rings, trial_layers)
                    t_bad = _same_layer_violation_pairs(t_data, trial_layers)
                    if not t_bad:
                        break
            if not t_bad:
                t_fair = evaluate_goldilocks_fairness(
                    ref_clean, t_data, mode=mode, tau=tau,
                    k_ref=k_ref, delta_vis=delta_vis, layers=None,
                )

        if not t_bad and t_fair["passed"]:
            cur_xy, cur_rings, cur_layers = trial_xy, trial_rings, trial_layers
            fairness = t_fair
            bad_pairs = []
            used_selective_blend = True
            local_backoff_verts = int(np.count_nonzero(backoff_alpha > 0.0))

    # Final fallback safety net (only if local backoff + pinpoint polish still failed!)
    if (bad_pairs or not fairness["passed"]) and fallback_xy is not None:
        alphas = (0.50, 0.75, 0.90, 1.0) if is_large_rep else (0.25, 0.50, 0.75, 1.0)
        for alpha in alphas:
            trial_xy = (1.0 - alpha) * cur_xy + alpha * fallback_xy
            trial_rings_in = fallback_rings if (alpha == 1.0 and fallback_rings is not None) else cur_rings
            trial_xy, trial_rings, trial_fair = _enforce_goldilocks_invariants(
                ref_clean, trial_xy, [list(r) for r in trial_rings_in], None, target_scales,
                a_min, a_max, d_min, ref_xy,
                mode=mode, tau=tau, k_ref=k_ref, delta_vis=delta_vis,
                enable_starrize=(enable_starrize and alpha < 1.0),
                max_rounds=(3 if is_large_rep else 5),
            )
            trial_data = _build_layout_dict(ref_clean, trial_xy, trial_rings, cur_layers)
            trial_bad = _same_layer_violation_pairs(trial_data, cur_layers) if enforce_same_layer else []
            if trial_bad and allow_local_recolor:
                trial_layers = _local_recolor_violations(trial_data, cur_layers)
                trial_data = _build_layout_dict(ref_clean, trial_xy, trial_rings, trial_layers)
                trial_bad = _same_layer_violation_pairs(trial_data, trial_layers)
            else:
                trial_layers = cur_layers
            if not trial_bad and trial_fair["passed"]:
                cur_xy, cur_rings, cur_layers = trial_xy, trial_rings, trial_layers
                fairness = trial_fair
                bad_pairs = []
                used_selective_blend = True
                break

    return cur_xy, cur_rings, cur_layers, {
        "pushout_passes": pushout_passes,
        "local_backoff_verts": local_backoff_verts,
        "remaining_same_layer_violations": len(bad_pairs),
        "fairness_passed": bool(fairness["passed"]),
        "fairness_violations": list(fairness["violations"]),
        "used_selective_blend": used_selective_blend,
    }


# =============================================================================
# Independent Full Audit & §3.5 Deterministic Co-Layout Acceptance Gate
# =============================================================================


def compute_composite_readability_score(
    vis_unif: dict[str, Any],
    slice_unif: dict[str, Any],
    read_metrics: dict[str, Any],
    ref_x25d_w5: float,
) -> float:
    """Compute §3.5 composite anti-clumping readability score Q_read."""
    mvar_w5 = float(slice_unif["mvar_w"])
    mvar = float(vis_unif["mvar"])
    x_25d_w5 = float(read_metrics["contour_crossings_25d_window"])
    theta_p10 = float(read_metrics.get("min_angle_p10_deg") or 0.0)
    cov = float(read_metrics["canvas_coverage_ratio"])

    x_term = max(0.0, 1.0 - x_25d_w5 / (max(0.0, float(ref_x25d_w5)) + 1.0))
    theta_term = min(1.0, max(0.0, theta_p10) / 35.0)
    return float(
        0.35 * mvar_w5
        + 0.25 * mvar
        + 0.20 * x_term
        + 0.10 * theta_term
        + 0.10 * cov
    )


def evaluate_candidate_full(
    ref_clean: dict[str, Any],
    cand_data: dict[str, Any],
    layers: np.ndarray,
    *,
    delta_vis: float,
    k_ref: int,
    mode: str,
    tau: float,
    ref_x25d_w5: float,
    layer_heights: Sequence[float] | np.ndarray | None = None,
    w_vis: int = DEFAULT_W_VIS,
) -> dict[str, Any]:
    """Run full independent audit (visibility, 5-layer window, 6 readability metrics, fairness)."""
    overlaps = extract_overlaps_independent(cand_data)
    vis_unif = evaluate_visibility(
        cand_data, layers, None,
        z_step_ratio=delta_vis, overlaps=overlaps,
    )
    slice_unif = evaluate_z_slice_window_visibility(
        cand_data, layers, None,
        window_size=w_vis, z_step_ratio=delta_vis,
    )
    read_unif = evaluate_readability_metrics(
        cand_data, layers, None,
        delta_vis=delta_vis, ref_data=ref_clean, w_vis=w_vis,
        normalize_canvas="never",
    )
    fairness = evaluate_goldilocks_fairness(
        ref_clean, cand_data,
        mode=mode, tau=tau, k_ref=k_ref, delta_vis=delta_vis, layers=layers,
    )
    q_read = compute_composite_readability_score(vis_unif, slice_unif, read_unif, ref_x25d_w5)

    out: dict[str, Any] = {
        "used_layer_count": int(vis_unif["used_layer_count"]),
        "overlap_violation_count": int(vis_unif["overlap_violation_count"]),
        "self_intersection_count": int(read_unif["self_intersection_count"]),
        "fairness": fairness,
        "uniform_visibility": vis_unif,
        "uniform_slice": slice_unif,
        "readability": read_unif,
        "q_read": float(q_read),
    }

    if layer_heights is not None:
        vis_adap = evaluate_visibility(
            cand_data, layers, layer_heights,
            z_step_ratio=delta_vis, overlaps=overlaps,
        )
        slice_adap = evaluate_z_slice_window_visibility(
            cand_data, layers, layer_heights,
            window_size=w_vis, z_step_ratio=delta_vis,
        )
        read_adap = evaluate_readability_metrics(
            cand_data, layers, layer_heights,
            delta_vis=delta_vis, ref_data=ref_clean, w_vis=w_vis,
            normalize_canvas="never",
        )
        out["adaptive_visibility"] = vis_adap
        out["adaptive_slice"] = slice_adap
        out["adaptive_readability"] = read_adap
    return out


def _evaluate_candidate_fast(
    ref_clean: dict[str, Any],
    cand_data: dict[str, Any],
    layers: np.ndarray,
    *,
    delta_vis: float,
    k_ref: int,
    mode: str,
    tau: float,
    ref_overlap_count: int,
    skip_fairness: bool = False,
    overlaps: Sequence[tuple[int, int]] | None = None,
) -> dict[str, Any]:
    """Fast deterministic O(F log F) proxy audit for intermediate Outer Loop gating."""
    ov_list = extract_overlaps_independent(cand_data) if overlaps is None else overlaps
    z = np.asarray(layers, dtype=np.int64)
    k_used = int(len(np.unique(z))) if len(z) else 0
    ov_viol = sum(1 for a, b in ov_list if int(z[a]) == int(z[b]))
    if skip_fairness:
        fairness: dict[str, Any] = {"passed": True, "violations": []}
    else:
        fairness = evaluate_goldilocks_fairness(
            ref_clean, cand_data,
            mode=mode, tau=tau, k_ref=k_ref, delta_vis=delta_vis, layers=z,
        )
    m_shape = compute_shape_quality_metrics(cand_data, normalize_canvas="never")
    m_cov = compute_canvas_coverage_metrics(cand_data, grid_n=16, raster_res=96, normalize_canvas="never")
    pen_info = compute_penetration_info(cand_data, z, num_layers=int(z.max()) + 1 if len(z) else 0)
    b_unif = compute_physical_pillar_length(cand_data, z, None)

    ov_cnt = len(ov_list)
    ov_term = max(0.0, 1.0 - float(ov_cnt) / float(max(1, ref_overlap_count)))
    th_p10 = float(m_shape.get("min_angle_p10_deg") or 0.0)
    th_term = min(1.0, max(0.0, th_p10) / 35.0)
    cov = float(m_cov["canvas_coverage_ratio"])
    q_fast = float(0.45 * ov_term + 0.30 * cov + 0.25 * th_term)

    return {
        "used_layer_count": k_used,
        "overlap_violation_count": int(ov_viol),
        "overlap_pair_count": int(ov_cnt),
        "self_intersection_count": int(m_shape["self_intersection_count"]),
        "fairness": fairness,
        "cov": cov,
        "theta_p10": th_p10,
        "median_radius_pt": float(m_shape["median_radius_pt"]),
        "penetration_count": int(pen_info["inclusive"]),
        "b_uniform": float(b_unif),
        "q_fast": q_fast,
    }


def _starrize_invalid_faces_only(
    xy: np.ndarray,
    rings: list[list[int]],
    r_star: np.ndarray,
    *,
    enable_starrize: bool,
    ref_xy: np.ndarray | None = None,
    mode: str = "anchored",
    tau: float = math.inf,
) -> tuple[np.ndarray, list[list[int]], int]:
    """Repair ONLY self-intersecting / degenerate / CW faces while leaving valid native faces untouched."""
    out_xy = xy.copy()
    out_rings = [list(r) for r in rings]
    repaired = 0
    for f, ring in enumerate(out_rings):
        if len(ring) < 3:
            continue
        sa = _signed_area(out_xy, ring)
        if sa < -1e-13:
            cand = list(reversed(ring))
            poly = Polygon(out_xy[np.asarray(cand, dtype=np.int64)])
            if poly.is_valid and not poly.is_empty:
                out_rings[f] = cand
                continue
        else:
            poly = Polygon(out_xy[np.asarray(ring, dtype=np.int64)])
            if sa > 1e-13 and poly.is_valid and not poly.is_empty:
                continue
        repaired += 1
        rf = float(r_star[f]) if f < len(r_star) and r_star[f] > 0.0 else 0.02
        if enable_starrize:
            out_rings[f] = _ensure_ccw_ring(
                out_xy,
                list(dynamic_starrize_and_2opt(out_xy, ring, r_star=rf, mu_sol=0.25, inplace_nudge=True)),
            )
        else:
            out_rings[f] = _ensure_ccw_ring(out_xy, ring)
    if repaired > 0:
        out_xy = _project_to_box_and_ball(out_xy, ref_xy, mode=mode, tau=tau, margin=0.002)
        for f, ring in enumerate(out_rings):
            if len(ring) >= 3 and _signed_area(out_xy, ring) < 0.0:
                out_rings[f] = list(reversed(ring))
    return out_xy, out_rings, repaired


def _passes_fast_outer_gate(
    best_fast: dict[str, Any],
    cand_fast: dict[str, Any],
    *,
    require_fairness: bool = True,
) -> tuple[bool, str]:
    """Fast deterministic Outer Loop acceptance gate aligned with §3.5."""
    if int(cand_fast["overlap_violation_count"]) != 0:
        return False, "fast_hard_overlap_violation"
    if int(cand_fast["self_intersection_count"]) != 0:
        return False, "fast_hard_self_intersection"
    if require_fairness and not bool(cand_fast["fairness"]["passed"]):
        return False, "fast_hard_fairness_failed"

    k_best = int(best_fast["used_layer_count"])
    k_cand = int(cand_fast["used_layer_count"])
    if k_cand < k_best:
        # Guard against extreme 2D crossing/overlap explosion during layer drop
        if int(cand_fast["overlap_pair_count"]) > int(1.30 * best_fast["overlap_pair_count"]) + 20:
            return False, "fast_layer_drop_overlap_explosion"
        return True, f"fast_accepted_layer_drop({k_best}->{k_cand})"

    if k_cand == k_best:
        dq = float(cand_fast["q_fast"]) - float(best_fast["q_fast"])
        if dq <= 2e-3:
            return False, f"fast_same_layer_insufficient_gain({dq:+.5f})"
        p_best = int(best_fast["penetration_count"])
        p_cand = int(cand_fast["penetration_count"])
        b_best = float(best_fast["b_uniform"])
        b_cand = float(cand_fast["b_uniform"])
        if p_cand > max(p_best + 3, int(math.ceil(1.12 * p_best))):
            return False, "fast_same_layer_penetration_regressed"
        if b_cand > max(b_best + 1e-6, 1.12 * b_best):
            return False, "fast_same_layer_pillar_regressed"
        return True, f"fast_accepted_same_layer_gain({dq:+.4f})"

    return False, f"fast_layer_increased({k_best}->{k_cand})"


def _fast_dsatur_layers(
    data: dict[str, Any],
    *,
    overlaps: Sequence[tuple[int, int]] | None = None,
) -> np.ndarray:
    """Ultra-fast O(F log F) DSATUR + compact layer coloring for intermediate Z steps (~0.05-0.3s)."""
    ov = extract_overlaps_independent(data) if overlaps is None else overlaps
    prob = prepare_problem(data, overlaps=ov)
    if prob.n == 0:
        return np.zeros(0, dtype=np.int64)
    return compact(np.asarray(initial_coloring(prob, "dsatur"), dtype=np.int64))


def _select_phase1_hybrid_start(
    ref_clean: dict[str, Any],
    ref_xy: np.ndarray,
    ref_rings: list[list[int]],
    pre_xy: np.ndarray,
    pre_rings: list[list[int]],
    target_scales: dict[str, Any],
    *,
    cfg: GoldilocksCoLayoutConfig,
    k_ref: int,
    delta_vis: float,
    z_budget: int,
    ref_overlap_count: int,
    is_large: bool = False,
) -> tuple[np.ndarray, list[list[int]], np.ndarray, dict[str, Any], str]:
    """Compare Louvain-SGD Preconditioner vs Monotone Radial Outlier De-clumping.

    Uses fast K-minimization Z coloring (lambda_canopy=0, lambda_xing=0, use_ccs=False)
    during Phase 1; full 4-azimuth canopy & crossing-aware Z optimization runs in Phase 4A.
    """
    a_min, a_max, d_min = _compute_fairness_bounds(ref_clean, target_scales, cfg.mode)
    area_star = np.asarray(target_scales["area_star"], dtype=np.float64)
    r_star = np.asarray(target_scales["r_star"], dtype=np.float64)
    valid_faces = [f for f, r in enumerate(ref_rings) if len(r) >= 3 and area_star[f] > 0.0]

    if not cfg.enable_preconditioner or cfg.mode == "fixed":
        if not is_large:
            pre_xy, pre_rings, _ = _enforce_goldilocks_invariants(
                ref_clean, pre_xy, pre_rings, None, target_scales,
                a_min, a_max, d_min, ref_xy,
                mode=cfg.mode, tau=cfg.tau, k_ref=k_ref, delta_vis=delta_vis,
                enable_starrize=cfg.enable_starrize, max_rounds=4,
            )
        else:
            pre_xy, pre_rings = _apply_dynamic_starrize(
                pre_xy, pre_rings, r_star, enable_starrize=cfg.enable_starrize,
                ref_xy=ref_xy, mode=cfg.mode, tau=cfg.tau,
            )
        pre_layers = _fast_dsatur_layers(_build_layout_dict(ref_clean, pre_xy, pre_rings))
        if not is_large:
            pre_xy, pre_rings, pre_layers, pre_rep = selective_per_layer_starrized_repair(
                ref_clean, pre_xy, pre_rings, pre_layers, target_scales,
                mode=cfg.mode, tau=cfg.tau, k_ref=k_ref, delta_vis=delta_vis,
                enable_starrize=cfg.enable_starrize, enforce_same_layer=True,
                allow_local_recolor=True, fallback_xy=ref_xy, fallback_rings=ref_rings,
            )
        else:
            pre_rep = {"deferred_large_repair": True}
        pre_fast = _evaluate_candidate_fast(
            ref_clean, _build_layout_dict(ref_clean, pre_xy, pre_rings, pre_layers), pre_layers,
            delta_vis=delta_vis, k_ref=k_ref, mode=cfg.mode, tau=cfg.tau,
            ref_overlap_count=ref_overlap_count, skip_fairness=is_large,
        )
        return pre_xy, pre_rings, pre_layers, {"repair": pre_rep, "fast": pre_fast}, "preconditioner"

    # Pure-2D pre-screen BEFORE any Z coloring:
    # Build Candidate B (monotone radial outlier de-clumping + dynamic starrize ONLY — never
    # per-face swelling before Z, which would explode 20k -> 94k overlaps on Vispubdata!).
    rad_xy0 = _monotone_radial_declump(
        ref_xy, ref_rings, target_scales, mode=cfg.mode, tau=cfg.tau, margin=0.025,
    )
    rad_xy, rad_rings = _apply_dynamic_starrize(
        rad_xy0, [list(r) for r in ref_rings], r_star,
        enable_starrize=cfg.enable_starrize,
        ref_xy=ref_xy, mode=cfg.mode, tau=cfg.tau,
    )
    if not is_large:
        rad_xy, rad_rings, rad_fair0 = _enforce_goldilocks_invariants(
            ref_clean, rad_xy, rad_rings, None, target_scales,
            a_min, a_max, d_min, ref_xy,
            mode=cfg.mode, tau=cfg.tau, k_ref=k_ref, delta_vis=delta_vis,
            enable_starrize=cfg.enable_starrize, max_rounds=4,
        )
    else:
        rad_fair0 = {"passed": True}

    # Check raw Candidate A (Louvain-SGD) bloat & overlaps before Z coloring
    pre_bloat_raw = sum(
        1 for f in valid_faces if abs(_signed_area(pre_xy, pre_rings[f])) > 4.0 * float(area_star[f])
    )
    rad_data_tmp = _build_layout_dict(ref_clean, rad_xy, rad_rings)
    rad_ov_list = extract_overlaps_independent(rad_data_tmp)
    ov_rad = len(rad_ov_list)
    pre_data_raw = _build_layout_dict(ref_clean, pre_xy, pre_rings)
    pre_ov_raw = extract_overlaps_independent(pre_data_raw)
    ov_pre_raw = len(pre_ov_raw)

    # Fast-path bypass on large graphs where Louvain-SGD exploded overlaps & bloat (e.g., Vispubdata),
    # or on large Anchored graphs where Preconditioner increased overlaps over the native low-overlap layout:
    skip_pre_z = (
        (
            ov_pre_raw > max(10000, int(1.8 * max(1, ov_rad)))
            and pre_bloat_raw > int(0.12 * max(1, len(valid_faces)))
        )
        or (is_large and cfg.mode == "anchored" and ov_pre_raw > int(1.15 * max(1, ov_rad)))
    )

    if skip_pre_z:
        rad_layers = _fast_dsatur_layers(rad_data_tmp, overlaps=rad_ov_list)
        rad_rep: dict[str, Any] = {"deferred_large_repair": True}
        if not is_large:
            rad_xy, rad_rings, rad_layers, rad_rep = selective_per_layer_starrized_repair(
                ref_clean, rad_xy, rad_rings, rad_layers, target_scales,
                mode=cfg.mode, tau=cfg.tau, k_ref=k_ref, delta_vis=delta_vis,
                enable_starrize=cfg.enable_starrize, enforce_same_layer=True,
                allow_local_recolor=True, fallback_xy=rad_xy0, fallback_rings=ref_rings,
            )
        rad_fast = _evaluate_candidate_fast(
            ref_clean, _build_layout_dict(ref_clean, rad_xy, rad_rings, rad_layers), rad_layers,
            delta_vis=delta_vis, k_ref=k_ref, mode=cfg.mode, tau=cfg.tau,
            ref_overlap_count=ref_overlap_count,
            skip_fairness=is_large,
            overlaps=(rad_ov_list if is_large else None),
        )
        return rad_xy, rad_rings, rad_layers, {
            "repair": rad_rep,
            "fast": rad_fast,
            "skipped_pre_z_overlaps": int(ov_pre_raw),
            "skipped_pre_z_bloat": int(pre_bloat_raw),
        }, "radial_declump_fast"

    # Candidate A: Louvain-SGD Preconditioner
    if not is_large:
        pre_xy, pre_rings, _ = _enforce_goldilocks_invariants(
            ref_clean, pre_xy, pre_rings, None, target_scales,
            a_min, a_max, d_min, ref_xy,
            mode=cfg.mode, tau=cfg.tau, k_ref=k_ref, delta_vis=delta_vis,
            enable_starrize=cfg.enable_starrize, max_rounds=4,
        )
    pre_layers = _fast_dsatur_layers(_build_layout_dict(ref_clean, pre_xy, pre_rings), overlaps=(pre_ov_raw if is_large else None))
    if not is_large:
        pre_xy, pre_rings, pre_layers, pre_rep = selective_per_layer_starrized_repair(
            ref_clean, pre_xy, pre_rings, pre_layers, target_scales,
            mode=cfg.mode, tau=cfg.tau, k_ref=k_ref, delta_vis=delta_vis,
            enable_starrize=cfg.enable_starrize, enforce_same_layer=True,
            allow_local_recolor=True, fallback_xy=rad_xy, fallback_rings=rad_rings,
        )
    else:
        pre_rep = {"deferred_large_repair": True}
    pre_fast = _evaluate_candidate_fast(
        ref_clean, _build_layout_dict(ref_clean, pre_xy, pre_rings, pre_layers), pre_layers,
        delta_vis=delta_vis, k_ref=k_ref, mode=cfg.mode, tau=cfg.tau,
        ref_overlap_count=ref_overlap_count,
        skip_fairness=is_large,
        overlaps=(pre_ov_raw if is_large else None),
    )

    # Candidate B: Monotone Radial De-clumping (evaluated if its 2D overlaps are competitive)
    if (not is_large and not bool(rad_fair0["passed"])) or ov_rad > max(int(pre_fast["overlap_pair_count"]) * 1.5, 8000):
        return pre_xy, pre_rings, pre_layers, {"repair": pre_rep, "fast": pre_fast}, "preconditioner"

    rad_layers = _fast_dsatur_layers(rad_data_tmp, overlaps=rad_ov_list)
    if not is_large:
        rad_xy, rad_rings, rad_layers, rad_rep = selective_per_layer_starrized_repair(
            ref_clean, rad_xy, rad_rings, rad_layers, target_scales,
            mode=cfg.mode, tau=cfg.tau, k_ref=k_ref, delta_vis=delta_vis,
            enable_starrize=cfg.enable_starrize, enforce_same_layer=True,
            allow_local_recolor=True, fallback_xy=pre_xy, fallback_rings=pre_rings,
        )
    else:
        rad_rep = {"deferred_large_repair": True}
    rad_fast = _evaluate_candidate_fast(
        ref_clean, _build_layout_dict(ref_clean, rad_xy, rad_rings, rad_layers), rad_layers,
        delta_vis=delta_vis, k_ref=k_ref, mode=cfg.mode, tau=cfg.tau,
        ref_overlap_count=ref_overlap_count,
        skip_fairness=is_large,
        overlaps=(rad_ov_list if is_large else None),
    )

    rad_valid = (
        int(rad_fast["overlap_violation_count"]) == 0
        and int(rad_fast["self_intersection_count"]) == 0
        and (is_large or bool(rad_fast["fairness"]["passed"]))
    )
    pre_valid = (
        int(pre_fast["overlap_violation_count"]) == 0
        and int(pre_fast["self_intersection_count"]) == 0
        and (is_large or bool(pre_fast["fairness"]["passed"]))
    )

    use_rad = False
    if rad_valid and not pre_valid:
        use_rad = True
    elif rad_valid and pre_valid:
        k_pre = int(pre_fast["used_layer_count"])
        k_rad = int(rad_fast["used_layer_count"])
        if k_rad < k_pre and float(rad_fast["cov"]) >= 0.20 and float(rad_fast["median_radius_pt"]) >= 1.5:
            use_rad = True

    if use_rad:
        return rad_xy, rad_rings, rad_layers, {
            "repair": rad_rep, "fast": rad_fast, "pre_k": int(pre_fast["used_layer_count"]),
        }, "radial_declump_hybrid"
    return pre_xy, pre_rings, pre_layers, {
        "repair": pre_rep, "fast": pre_fast, "rad_k": int(rad_fast["used_layer_count"]),
    }, "preconditioner"


def passes_goldilocks_co_layout_gate(
    best_eval: dict[str, Any],
    cand_eval: dict[str, Any],
) -> tuple[bool, str]:
    """Deterministic §3.5 Co-Layout Acceptance Gate.

    Hard constraints:
      - same-layer overlap violations == 0
      - self-intersections == 0
      - 2-tier Goldilocks fairness passed == True
    Primary criteria:
      (a) K_cand < K_best and MVAR_unif >= MVAR_best - 0.015
          and X_{2.5D, w=5} <= 1.15 * X_best + 5
      (b) K_cand == K_best and Delta Q_read > 1e-3
          and penetration P(z) and pillar length B_phys do not degrade by > 10%.
    """
    if int(cand_eval["overlap_violation_count"]) != 0:
        return False, "hard_overlap_violation"
    if int(cand_eval["self_intersection_count"]) != 0:
        return False, "hard_self_intersection"
    if not bool(cand_eval["fairness"]["passed"]):
        return False, f"hard_fairness_failed:{cand_eval['fairness']['violations'][:2]}"

    k_best = int(best_eval["used_layer_count"])
    k_cand = int(cand_eval["used_layer_count"])
    mvar_best = float(best_eval["uniform_visibility"]["mvar"])
    mvar_cand = float(cand_eval["uniform_visibility"]["mvar"])
    x_best = float(best_eval["readability"]["contour_crossings_25d_window"])
    x_cand = float(cand_eval["readability"]["contour_crossings_25d_window"])

    if k_cand < k_best:
        if mvar_cand < mvar_best - 0.015:
            return False, "layer_drop_mvar_regressed"
        if x_cand > 1.15 * x_best + 5.0:
            return False, "layer_drop_x25d_regressed"
        return True, f"accepted_layer_drop({k_best}->{k_cand})"

    if k_cand == k_best:
        dq = float(cand_eval["q_read"]) - float(best_eval["q_read"])
        if dq <= 1e-3:
            return False, f"same_layer_insufficient_q_gain({dq:+.5f})"
        p_best = int(best_eval["uniform_visibility"]["penetration_count"])
        p_cand = int(cand_eval["uniform_visibility"]["penetration_count"])
        b_best = float(best_eval["uniform_visibility"]["b_uniform"])
        b_cand = float(cand_eval["uniform_visibility"]["b_uniform"])
        if p_cand > max(p_best + 2, int(math.ceil(1.10 * p_best))):
            return False, f"same_layer_penetration_regressed({p_best}->{p_cand})"
        if b_cand > max(b_best + 1e-6, 1.10 * b_best):
            return False, f"same_layer_pillar_regressed({b_best:.1f}->{b_cand:.1f})"
        return True, f"accepted_same_layer_q_gain({dq:+.4f})"

    return False, f"layer_increased({k_best}->{k_cand})"


# =============================================================================
# Helper for Z Optimization & Reference Setup
# =============================================================================


def _resolve_k_ref_and_delta_vis(
    ref_clean: dict[str, Any],
    k_ref: int | None,
    delta_vis: float | None,
) -> tuple[int, float]:
    if k_ref is None:
        pre_ov = extract_overlaps_independent(ref_clean)
        prob = prepare_problem(ref_clean, overlaps=pre_ov)
        ds = compact(initial_coloring(prob, "dsatur"))
        k_val = int(ds.max()) + 1 if len(ds) else 1
    else:
        k_val = max(1, int(k_ref))
    dv = float(delta_vis) if delta_vis is not None else canonical_z_step(k_val)
    return k_val, dv


def _json_safe(obj: Any) -> Any:
    """Recursively convert numpy scalars/arrays and sets into JSON-serializable Python types."""
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, dict):
        return {str(k): _json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_json_safe(v) for v in obj]
    if isinstance(obj, set):
        return [_json_safe(v) for v in sorted(obj)]
    return obj


def _extract_precond_meta(
    precond_report: dict[str, Any],
) -> tuple[dict[int, int] | None, list[tuple[int, int]] | None, dict[str, Any]]:
    """Extract community_ids, whisker_edges, and JSON-safe summary from preconditioner report."""
    wmeta = precond_report.get("whisker_meta") or {}
    comm_raw = wmeta.get("community_ids")
    comm = {int(k): int(v) for k, v in comm_raw.items()} if isinstance(comm_raw, dict) else None
    w_raw = wmeta.get("whisker_edges")
    w_edges = (
        [(int(u), int(v)) for u, v in w_raw]
        if isinstance(w_raw, (list, tuple))
        else None
    )
    summary = {
        "mode": precond_report.get("mode"),
        "tau": precond_report.get("tau"),
        "component_count": int(wmeta.get("component_count", 0)),
        "core_node_count": len(wmeta.get("core_nodes", ())),
        "whisker_node_count": len(wmeta.get("whisker_nodes", ())),
        "self_intersection_count": int(precond_report.get("self_intersection_count", 0)),
        "ccw_valid_faces": int(precond_report.get("ccw_valid_faces", 0)),
        "total_valid_faces": int(precond_report.get("total_valid_faces", 0)),
        "canvas_coverage_approx": float(precond_report.get("canvas_coverage_approx", 0.0)),
        "elapsed_seconds": float(precond_report.get("elapsed_seconds", 0.0)),
    }
    return comm, w_edges, summary


def _make_hinge_scales(target_scales: dict[str, Any]) -> dict[str, Any]:
    """Provide unified scale dictionary compatible with hinge_unfolder & topology_preconditioner."""
    return {
        "r_base": float(target_scales["r_base"]),
        "r_star": np.asarray(target_scales["r_star"], dtype=np.float64),
        "a_star": np.asarray(target_scales["area_star"], dtype=np.float64),
        "l_star": np.asarray(target_scales["edge_len_star"], dtype=np.float64),
        "R_star": np.asarray(target_scales["R_star"], dtype=np.float64),
    }


_CROSSING_TABLE_PATCH_LOCK = threading.Lock()


@contextmanager
def _use_crossing_table_fn(crossing_table_fn: Callable[..., dict[str, Any]] | None):
    """Opt-in hook to inject a fast window crossing table builder without changing defaults."""
    if crossing_table_fn is None:
        yield
        return
    import experiments.visnotes_readability_metrics as _rm

    with _CROSSING_TABLE_PATCH_LOCK:
        orig_fn = _rm.compute_window_crossing_table
        _rm.compute_window_crossing_table = crossing_table_fn
        try:
            yield
        finally:
            _rm.compute_window_crossing_table = orig_fn


def _solve_z_layers(
    data: dict[str, Any],
    *,
    delta_vis: float,
    budget: int,
    lambda_canopy: float,
    lambda_xing: float,
    w_vis: int,
    seed: int,
    adaptive_z: bool,
    k_ref: int,
    use_native: bool,
    adaptive_w_xing: float = DEFAULT_CONGESTION_WEIGHTS_V4[3],
    use_ccs: bool = True,
    layer_cap: int | None = None,
    initial_layers: Sequence[int] | np.ndarray | None = None,
    crossing_table_fn: Callable[..., dict[str, Any]] | None = None,
) -> tuple[dict[str, Any], np.ndarray, dict[str, Any]]:
    az_kwargs = {"w_xing": float(adaptive_w_xing)} if adaptive_z else None
    with _use_crossing_table_fn(crossing_table_fn):
        out, rep = solve_z_with_canopy_and_crossings(
            data,
            delta_vis=delta_vis,
            budget=int(budget),
            lambda_canopy=float(lambda_canopy),
            lambda_xing=float(lambda_xing),
            w_vis=int(w_vis),
            seed=int(seed),
            backend="auto" if use_native else "python",
            adaptive_z=adaptive_z,
            adaptive_z_kwargs=az_kwargs,
            k_ref=k_ref,
            normalize_canvas="never",
            use_ccs=use_ccs,
            layer_cap=layer_cap,
            initial_layers=initial_layers,
        )
    layers = compact(np.asarray(rep["layers"], dtype=np.int64))
    return out, layers, rep


# =============================================================================
# Main Solver: Layer-Conditioned Goldilocks 2.5D Co-Layout
# =============================================================================


def solve_goldilocks_co_layout(
    input_data: dict[str, Any],
    cfg: GoldilocksCoLayoutConfig | None = None,
    *,
    k_ref: int | None = None,
    delta_vis: float | None = None,
    skip_final_eval: bool | None = None,
    crossing_table_fn: Callable[..., dict[str, Any]] | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run the full 4-phase Layer-Conditioned Goldilocks 2.5D Co-Layout pipeline."""
    t_start = time.perf_counter()
    cfg = cfg if cfg is not None else GoldilocksCoLayoutConfig()
    cfg.validate()
    do_skip_final_eval = cfg.skip_final_eval if skip_final_eval is None else bool(skip_final_eval)

    ref_clean, ref_xy, ref_rings = _clean_unit_hypergraph(input_data)
    n_nodes = len(ref_clean["nodes"])
    n_faces = len(ref_clean["hyperedges"])
    k_ref_val, dv = _resolve_k_ref_and_delta_vis(ref_clean, k_ref, delta_vis)
    target_scales = compute_target_face_scales(ref_clean)
    area_star = np.asarray(target_scales["area_star"], dtype=np.float64)
    r_star = np.asarray(target_scales["r_star"], dtype=np.float64)
    a_min, a_max, d_min = _compute_fairness_bounds(ref_clean, target_scales, cfg.mode)

    xing_weight = float(cfg.lambda_xing) if cfg.enable_crossing_z else 0.0
    adap_w_xing = float(DEFAULT_CONGESTION_WEIGHTS_V4[3]) if cfg.enable_crossing_z else 0.0

    # Fixed-XY mode (tau == 0): Z-layering + adaptive Z only, zero XY change
    if cfg.mode == "fixed":
        t_fz = time.perf_counter()
        fixed_out, fixed_layers, z_rep = _solve_z_layers(
            ref_clean,
            delta_vis=dv,
            budget=cfg.z_budget_final,
            lambda_canopy=cfg.lambda_canopy,
            lambda_xing=xing_weight,
            w_vis=cfg.w_vis,
            seed=cfg.seed,
            adaptive_z=cfg.adaptive_z,
            k_ref=k_ref_val,
            use_native=cfg.use_native_z,
            adaptive_w_xing=adap_w_xing,
            crossing_table_fn=crossing_table_fn,
        )
        overlaps = extract_overlaps_independent(ref_clean)
        _vlog(cfg, t_start, "Fixed_Z", t_step=t_fz, layers=fixed_layers, overlaps_cnt=len(overlaps))
        final_layout = _build_layout_dict(
            ref_clean, ref_xy, ref_rings, fixed_layers, ref_xy=ref_xy, overlaps=overlaps,
        )
        if cfg.adaptive_z and z_rep.get("spacing") is not None:
            final_layout = attach_z_spacing_to_layout(
                final_layout, z_rep["spacing"], mode="adaptive", z_step_ratio=dv, k_ref=k_ref_val,
            )
            final_layout["z_spacing"]["crossing_density"] = list(z_rep["spacing"]["crossing_density"])
            final_layout["z_spacing"]["window_crossing_total"] = float(z_rep["spacing"]["window_crossing_total"])
        else:
            final_layout["layer_heights"] = [float(i) for i in range(int(fixed_layers.max()) + 1 if len(fixed_layers) else 0)]
        t_fev = time.perf_counter()
        if do_skip_final_eval:
            final_eval: dict[str, Any] = {"skipped": True, "skip_final_eval": True}
            bounds_info: dict[str, Any] = {"skipped": True}
            _vlog(cfg, t_start, "Fixed_eval", t_step=t_fev, layers=fixed_layers, overlaps_cnt=len(overlaps), extra="skipped=True")
        else:
            ref_read = evaluate_readability_metrics(
                ref_clean, fixed_layers, None, delta_vis=dv, w_vis=cfg.w_vis, normalize_canvas="never",
            )
            final_eval = evaluate_candidate_full(
                ref_clean, final_layout, fixed_layers,
                delta_vis=dv, k_ref=k_ref_val, mode="fixed", tau=0.0,
                ref_x25d_w5=float(ref_read["contour_crossings_25d_window"]),
                layer_heights=final_layout.get("layer_heights"),
                w_vis=cfg.w_vis,
            )
            _vlog(
                cfg, t_start, "Fixed_eval", t_step=t_fev, layers=fixed_layers, overlaps_cnt=len(overlaps),
                extra=f"fair={final_eval['fairness']['passed']} viol={final_eval['overlap_violation_count']} SI={final_eval['self_intersection_count']}",
            )
            bounds_info = compute_triple_geometric_bounds(final_layout)
        return final_layout, {
            "solver": "goldilocks_co_layout",
            "mode": "fixed",
            "config": asdict(cfg),
            "k_ref": k_ref_val,
            "delta_vis": dv,
            "geometric_bounds": bounds_info,
            "final_evaluation": final_eval,
            "elapsed_seconds": float(time.perf_counter() - t_start),
        }

    # Scale budgets strictly for truly large face counts (n_faces >= 600, e.g., Vispubdata 1419);
    # medium graphs (DBLP-TVCG 429 faces) run full medium-scale outer loop without deferred-repair rebound!
    is_large = n_faces >= 600
    eff_t_outer = min(cfg.t_outer, 2) if is_large else cfg.t_outer
    eff_z_init = min(cfg.z_budget_init, 1000) if is_large else cfg.z_budget_init
    eff_z_mid = min(cfg.z_budget_mid, 1200) if is_large else cfg.z_budget_mid
    c1_iters = min(cfg.c1_iters, 20) if is_large else cfg.c1_iters
    c2_iters = min(cfg.c2_iters, 28) if is_large else cfg.c2_iters
    c3_iters = min(cfg.c3_iters, 35) if is_large else cfg.c3_iters
    eff_cfg = (
        GoldilocksCoLayoutConfig(
            **{
                **asdict(cfg),
                "max_active_pairs": min(cfg.max_active_pairs, 9000),
                "max_canopy_pairs": min(cfg.max_canopy_pairs, 3000),
                "max_stag_pairs": min(cfg.max_stag_pairs, 2500),
                "hinge_time_budget": min(cfg.hinge_time_budget, 4.0),
            }
        )
        if is_large
        else cfg
    )

    # Ultra-fast reference baseline via direct DSATUR (avoids 20s crossing-table overhead!)
    t_ref0 = time.perf_counter()
    ref_overlaps = extract_overlaps_independent(ref_clean)
    ref_overlap_count = max(1, len(ref_overlaps))
    ref_layers = _fast_dsatur_layers(ref_clean, overlaps=ref_overlaps)
    ref_x2d_val = (
        0
        if is_large
        else int(count_2d_contour_crossings(ref_clean, normalize_canvas="never")["contour_crossings_2d"])
    )
    ref_x25d_val = float(
        count_25d_contour_crossings(
            ref_clean, ref_layers, None, delta_vis=dv, w_vis=cfg.w_vis, normalize_canvas="never",
        )["contour_crossings_25d_window"]
    )
    ref_cov_val = float(
        compute_canvas_coverage_metrics(ref_clean, grid_n=16, raster_res=96, normalize_canvas="never")["canvas_coverage_ratio"]
    )
    ref_x25d_w5 = ref_x25d_val
    ref_seconds = time.perf_counter() - t_ref0
    _vlog(
        cfg, t_start, "RefBaseline", t_step=t_ref0, layers=ref_layers, overlaps_cnt=len(ref_overlaps),
        extra=f"mode={cfg.mode} is_large={is_large} n_nodes={n_nodes} n_faces={n_faces}",
    )

    # =========================================================================
    # Phase 1: Hybrid Preconditioner vs Starrized Unit-Init + Initial Z
    # =========================================================================
    t_p1 = time.perf_counter()
    community_ids: dict[int, int] | None = None
    whisker_edges: list[tuple[int, int]] | None = None
    precond_summary: dict[str, Any] = {"skipped": True}
    hinge_scales = compute_target_scales(ref_clean)

    if is_large and cfg.mode == "anchored":
        # On large Anchored layouts, bypass _precondition_anchored (which crushes 200+ native faces
        # below 0.55*a_ref inside the tau-ball!) and start directly from native coordinates with ONLY
        # invalid/CW faces starrized (bad_area=0, fair=True, native low-overlap K in ~1s!).
        cur_xy, cur_rings, rep_inv_cnt = _starrize_invalid_faces_only(
            ref_xy, ref_rings, r_star,
            enable_starrize=cfg.enable_starrize,
            ref_xy=ref_xy, mode=cfg.mode, tau=cfg.tau,
        )
        clean_d = _build_layout_dict(ref_clean, cur_xy, cur_rings)
        clean_ov = extract_overlaps_independent(clean_d) if rep_inv_cnt > 0 else ref_overlaps
        cur_layers = _fast_dsatur_layers(clean_d, overlaps=clean_ov)
        p1_fast = _evaluate_candidate_fast(
            ref_clean, _build_layout_dict(ref_clean, cur_xy, cur_rings, cur_layers), cur_layers,
            delta_vis=dv, k_ref=k_ref_val, mode=cfg.mode, tau=cfg.tau,
            ref_overlap_count=ref_overlap_count, skip_fairness=True, overlaps=clean_ov,
        )
        p1_repair = {"anchored_native_invalid_repaired": int(rep_inv_cnt)}
        p1_source = "anchored_native_clean"
    else:
        if cfg.enable_preconditioner:
            t_pre = time.perf_counter()
            pre_data, precond_report = run_core_whisker_island_preconditioner(
                ref_clean,
                mode=cfg.mode,
                tau=cfg.tau,
                seed=cfg.seed,
                margin=cfg.precond_margin,
            )
            cur_xy, cur_rings = _extract_xy_and_rings(pre_data)
            cur_xy = _project_to_box_and_ball(cur_xy, ref_xy, mode=cfg.mode, tau=cfg.tau, margin=0.002)
            community_ids, whisker_edges, precond_summary = _extract_precond_meta(precond_report)
            _vlog(cfg, t_start, "Phase1_precond", t_step=t_pre)
        else:
            cur_xy = ref_xy.copy()
            cur_rings = [list(r) for r in ref_rings]

        # Hybrid Phase 1 selection: keeps Preconditioner on clumped graphs (Marseilles),
        # and selects radial de-clumping on peripheral-outlier-compressed graphs (DBLP-TVCG, Vispubdata).
        cur_xy, cur_rings, cur_layers, p1_meta, p1_source = _select_phase1_hybrid_start(
            ref_clean, ref_xy, ref_rings, cur_xy, cur_rings, target_scales,
            cfg=eff_cfg, k_ref=k_ref_val, delta_vis=dv,
            z_budget=eff_z_init, ref_overlap_count=ref_overlap_count,
            is_large=is_large,
        )
        p1_repair = p1_meta["repair"]
        p1_fast = p1_meta["fast"]
    p1_seconds = time.perf_counter() - t_p1
    _vlog(
        cfg, t_start, "Phase1_done", t_step=t_p1, layers=cur_layers,
        overlaps_cnt=int(p1_fast["overlap_pair_count"]),
        extra=f"src={p1_source} cov={p1_fast['cov']:.3f} th10={p1_fast['theta_p10']:.1f}",
    )

    best_xy = cur_xy.copy()
    best_rings = [list(r) for r in cur_rings]
    best_layers = cur_layers.copy()
    best_fast = p1_fast

    outer_history: list[dict[str, Any]] = []
    p4_history: dict[str, Any] = {}
    cached_spacing: dict[str, Any] | None = None

    # In large Anchored mode, keep target polygon areas very close to native input scale (up to 1.08x)
    # so C++17 regularization improves angles & clearance without inflating tight omega_0=K cores!
    if is_large and cfg.mode == "anchored":
        a_ref_arr = np.array([abs(_signed_area(ref_xy, r)) for r in ref_rings], dtype=np.float64)
        eff_target_area = np.where(
            area_star > 0.0,
            np.minimum(area_star, np.maximum(1.08 * np.maximum(a_ref_arr, 1e-8), a_min * 1.12)),
            area_star,
        )
    else:
        eff_target_area = area_star

    # Instantiate C++17 ABI v2 kernel once on ref_clean CSR topology,
    # then immediately synchronize target areas & initial rings via update_rings().
    lib_path = Path(cfg.library_path) if cfg.library_path else None
    face_offsets_csr, _, _, _ = extract_csr_from_hypergraph(ref_clean)

    with CoUnfoldKernel.from_hypergraph(
        ref_clean, s_ref=1.0, library_path=lib_path, auto_build=False,
    ) as kernel:
        kernel.update_rings(_rings_to_flat_i32(best_rings, face_offsets_csr), face_target_area=eff_target_area)

        # =====================================================================
        # Phase 2-3 Outer Loop: Hinge Unfolder + Stage C1(r=1)/C2 + SP3 Z + Fast Gate
        # =====================================================================
        def _eval_outer_candidate(
            iter_idx: int,
            start_xy: np.ndarray,
            start_rings: list[list[int]],
            start_layers: np.ndarray,
            cand_fan_targets: list[tuple[int, int, float]],
            *,
            allow_post_hinge: bool,
            fallback_base_xy: np.ndarray,
            fallback_base_rings: list[list[int]],
        ) -> tuple[
            np.ndarray,
            list[list[int]],
            np.ndarray,
            dict[str, Any],
            set[tuple[int, int]],
            dict[str, Any],
            dict[str, Any],
            dict[str, Any],
        ]:
            """Run C1(r=1)/C2 -> DSATUR -> optional post-Z H2-C -> repair -> fast audit."""
            w_xy = start_xy.copy()
            w_rings = [list(ring) for ring in start_rings]
            w_layers = start_layers.copy()

            w_xy, w_rings = _apply_dynamic_starrize(
                w_xy, w_rings, r_star,
                enable_starrize=cfg.enable_starrize,
                ref_xy=ref_xy, mode=cfg.mode, tau=cfg.tau,
            )
            kernel.update_rings(_rings_to_flat_i32(w_rings, face_offsets_csr), face_target_area=eff_target_area)

            w_data_pre = _build_layout_dict(ref_clean, w_xy, w_rings, w_layers)
            w_overlaps = extract_overlaps_independent(w_data_pre)
            _, _, v_mask = _compute_face_centroids_and_bboxes(w_xy, w_rings)
            m_pairs = (
                _select_merge_layer_pairs(w_layers, w_overlaps, v_mask, max_pairs=2)
                if cfg.enable_layer_masking
                else set()
            )

            # Stage C1: Global Breath & De-clumping (r == 1 on preconditioner starts only;
            # radial_declump & anchored_native starts are already low-overlap, so go straight to C2!)
            if iter_idx == 1 and not p1_source.startswith(("radial_declump", "anchored_native")):
                c1_kw = _build_stage_kernel_inputs(
                    w_data_pre, w_xy, w_rings, w_layers, target_scales,
                    stage="c1", cfg=eff_cfg, delta_vis=dv,
                    merge_layer_pairs=m_pairs,
                    fan_targets=cand_fan_targets,
                    community_ids=community_ids,
                    whisker_edges=whisker_edges,
                    layer_masking=cfg.enable_layer_masking,
                    area_min_arr=a_min, area_max_arr=a_max, min_vertex_dist=d_min,
                    face_target_area_override=eff_target_area,
                )
                w_xy, c1_st = _run_lbfgs_stage(
                    kernel, w_xy, ref_xy, c1_kw,
                    maxiter=c1_iters, mode=cfg.mode, tau=cfg.tau,
                )
                w_xy, w_rings = _apply_dynamic_starrize(
                    w_xy, w_rings, r_star,
                    enable_starrize=cfg.enable_starrize,
                    ref_xy=ref_xy, mode=cfg.mode, tau=cfg.tau,
                )
                kernel.update_rings(_rings_to_flat_i32(w_rings, face_offsets_csr), face_target_area=eff_target_area)
            else:
                c1_st = {"nit": 0, "e_init": 0.0, "e_final": 0.0}

            # Stage C2: Layer-Compression Fanning on P_same U P_merge (cross-layer strictly zero!)
            w_data_c2 = _build_layout_dict(ref_clean, w_xy, w_rings, w_layers)
            c2_kw = _build_stage_kernel_inputs(
                w_data_c2, w_xy, w_rings, w_layers, target_scales,
                stage="c2", cfg=eff_cfg, delta_vis=dv,
                merge_layer_pairs=m_pairs,
                fan_targets=cand_fan_targets,
                community_ids=community_ids,
                whisker_edges=whisker_edges,
                layer_masking=cfg.enable_layer_masking,
                area_min_arr=a_min, area_max_arr=a_max, min_vertex_dist=d_min,
                face_target_area_override=eff_target_area,
            )
            w_xy, c2_st = _run_lbfgs_stage(
                kernel, w_xy, ref_xy, c2_kw,
                maxiter=c2_iters, mode=cfg.mode, tau=cfg.tau,
            )

            # Dynamic starrize (skip per-face swelling on large graphs to prevent overlap explosion)
            w_xy, w_rings = _apply_dynamic_starrize(
                w_xy, w_rings, r_star,
                enable_starrize=cfg.enable_starrize,
                ref_xy=ref_xy, mode=cfg.mode, tau=cfg.tau,
            )
            if not is_large:
                w_xy = _repair_area_and_proximity(
                    w_xy, w_rings, a_min, a_max, d_min, ref_xy,
                    mode=cfg.mode, tau=cfg.tau, max_passes=6, area_star=area_star,
                )
                w_xy, w_rings = _apply_dynamic_starrize(
                    w_xy, w_rings, r_star,
                    enable_starrize=cfg.enable_starrize,
                    ref_xy=ref_xy, mode=cfg.mode, tau=cfg.tau,
                )

            # Phase 3: Ultra-fast direct DSATUR Z Re-optimization (~0.05-0.3s, zero crossing-table overhead!)
            c_data_z = _build_layout_dict(ref_clean, w_xy, w_rings)
            c_ov_z = extract_overlaps_independent(c_data_z)
            c_layers = _fast_dsatur_layers(c_data_z, overlaps=c_ov_z)
            c_ov_valid = True

            # Post-Z Move H2-C thin-layer elimination attempt (strictly accepted only when K decreases!)
            if allow_post_hinge and int(c_layers.max()) + 1 > 2:
                post_h_in = _build_layout_dict(ref_clean, w_xy, w_rings, c_layers)
                post_h_data, post_h_layers, _ = run_hinge_unfolder(
                    post_h_in,
                    c_layers,
                    target_scales=hinge_scales,
                    mode=cfg.mode,
                    tau=cfg.tau,
                    ref_xy=ref_xy,
                    time_budget=min(2.5, 0.5 * eff_cfg.hinge_time_budget),
                    max_peel_size=48,
                    seed=cfg.seed + 211 * iter_idx,
                )
                post_h_layers_arr = compact(np.asarray(post_h_layers, dtype=np.int64))
                if int(post_h_layers_arr.max()) < int(c_layers.max()):
                    ph_xy, ph_rings = _extract_xy_and_rings(post_h_data)
                    ph_xy = _project_to_box_and_ball(ph_xy, ref_xy, mode=cfg.mode, tau=cfg.tau, margin=0.002)
                    w_xy, w_rings, c_layers = ph_xy, ph_rings, post_h_layers_arr
                    c_ov_valid = False

            # Repair & fast deterministic gate (on large graphs defer strict area swelling to Phase 4)
            if not is_large:
                w_xy, w_rings, c_layers, r_stats = selective_per_layer_starrized_repair(
                    ref_clean, w_xy, w_rings, c_layers, target_scales,
                    mode=cfg.mode, tau=cfg.tau, k_ref=k_ref_val, delta_vis=dv,
                    enable_starrize=cfg.enable_starrize,
                    enforce_same_layer=True,
                    allow_local_recolor=True,
                    fallback_xy=fallback_base_xy,
                    fallback_rings=fallback_base_rings,
                )
                c_ov_valid = False
            else:
                c_data_tmp = _build_layout_dict(ref_clean, w_xy, w_rings, c_layers)
                if _same_layer_violation_pairs(c_data_tmp, c_layers):
                    c_layers = _local_recolor_violations(c_data_tmp, c_layers)
                r_stats = {"deferred_large_repair": True}

            c_data = _build_layout_dict(ref_clean, w_xy, w_rings, c_layers)
            c_fast = _evaluate_candidate_fast(
                ref_clean, c_data, c_layers,
                delta_vis=dv, k_ref=k_ref_val, mode=cfg.mode, tau=cfg.tau,
                ref_overlap_count=ref_overlap_count,
                skip_fairness=is_large,
                overlaps=(c_ov_z if (is_large and c_ov_valid) else None),
            )
            return w_xy, w_rings, c_layers, c_fast, m_pairs, c1_st, c2_st, r_stats

        for r in range(1, eff_t_outer + 1):
            t_iter = time.perf_counter()
            pre_h_xy = best_xy.copy()
            pre_h_rings = [list(ring) for ring in best_rings]
            pre_h_layers = best_layers.copy()
            pre_h_fast = best_fast

            work_xy = best_xy.copy()
            work_rings = [list(ring) for ring in best_rings]
            work_layers = best_layers.copy()

            # 2A: Move H2-A/B/C Hinge Unfolder with monotonic non-degradation guards:
            #   (G1A) Only inject H2-A fan_targets when Hinge actually committed >= 1 move/drop;
            #         unfulfilled virtual fan targets on zero-move rounds distort C1/C2 energy.
            #   (G1B) If Hinge intervened yet the Hinge-guided C1/C2 candidate is rejected by the
            #         outer gate, directly compare against a clean no-Hinge C1/C2 candidate from
            #         the same pre-Hinge state and keep the strictly better valid state.
            fan_targets: list[tuple[int, int, float]] = []
            hinge_rep: dict[str, Any] = {"skipped": True}
            hinge_moved = False
            hinge_banked_drop = False
            if cfg.enable_hinge_unfolder:
                work_data_h = _build_layout_dict(ref_clean, work_xy, work_rings, work_layers)
                h_data, h_layers, hinge_rep = run_hinge_unfolder(
                    work_data_h,
                    work_layers,
                    target_scales=hinge_scales,
                    mode=cfg.mode,
                    tau=cfg.tau,
                    ref_xy=ref_xy,
                    time_budget=eff_cfg.hinge_time_budget,
                    max_peel_size=48,
                    seed=cfg.seed + 101 * r,
                )
                h2a_cnt = int(hinge_rep.get("h2a_moves", 0))
                h2b_cnt = int(hinge_rep.get("h2b_moves", 0))
                k_drop_cnt = int(hinge_rep.get("layers_removed_total", 0))
                hinge_moved = (h2a_cnt > 0 or h2b_cnt > 0 or k_drop_cnt > 0)
                if hinge_moved:
                    fan_targets = list(hinge_rep.get("fan_targets", []))
                    h_xy, h_rings = _extract_xy_and_rings(h_data)
                    h_xy = _project_to_box_and_ball(h_xy, ref_xy, mode=cfg.mode, tau=cfg.tau, margin=0.002)
                    h_layers_arr = compact(np.asarray(h_layers, dtype=np.int64))
                    work_xy = h_xy
                    work_rings = h_rings
                    work_layers = h_layers_arr

                    # Immediately bank Hinge Unfolder result if it reduced K cleanly!
                    if int(h_layers_arr.max()) + 1 < int(best_fast["used_layer_count"]):
                        if not is_large:
                            hb_xy, hb_rings, hb_layers, _ = selective_per_layer_starrized_repair(
                                ref_clean, work_xy, work_rings, work_layers, target_scales,
                                mode=cfg.mode, tau=cfg.tau, k_ref=k_ref_val, delta_vis=dv,
                                enable_starrize=cfg.enable_starrize,
                                enforce_same_layer=True,
                                allow_local_recolor=True,
                                fallback_xy=best_xy,
                                fallback_rings=best_rings,
                            )
                        else:
                            hb_xy, hb_rings, hb_layers = work_xy.copy(), [list(ring) for ring in work_rings], work_layers.copy()
                        hb_data = _build_layout_dict(ref_clean, hb_xy, hb_rings, hb_layers)
                        hb_fast = _evaluate_candidate_fast(
                            ref_clean, hb_data, hb_layers,
                            delta_vis=dv, k_ref=k_ref_val, mode=cfg.mode, tau=cfg.tau,
                            ref_overlap_count=ref_overlap_count, skip_fairness=is_large,
                        )
                        hb_acc, _ = _passes_fast_outer_gate(best_fast, hb_fast, require_fairness=(not is_large))
                        if hb_acc:
                            best_xy = hb_xy.copy()
                            best_rings = [list(ring) for ring in hb_rings]
                            best_layers = hb_layers.copy()
                            best_fast = hb_fast
                            work_xy = hb_xy.copy()
                            work_rings = [list(ring) for ring in hb_rings]
                            work_layers = hb_layers.copy()
                            hinge_banked_drop = True

            (
                work_xy, work_rings, cand_layers, cand_fast,
                merge_pairs, c1_stats, c2_stats, rep_stats,
            ) = _eval_outer_candidate(
                r, work_xy, work_rings, work_layers, fan_targets,
                allow_post_hinge=cfg.enable_hinge_unfolder,
                fallback_base_xy=best_xy,
                fallback_base_rings=best_rings,
            )

            accepted, reason = _passes_fast_outer_gate(best_fast, cand_fast, require_fairness=(not is_large))
            hinge_fallback_tried = False
            hinge_fallback_accepted = False
            need_no_hinge_check = (
                hinge_moved
                and (not hinge_banked_drop)
                and (
                    (not accepted)
                    or ((not is_large) and int(cand_fast["used_layer_count"]) >= int(pre_h_fast["used_layer_count"]))
                )
            )
            if need_no_hinge_check:
                # Guard G1B: Hinge moved geometry / injected fan_targets without dropping K (or got
                # rejected) -> directly compare against clean no-Hinge C1/C2 from pre_h and keep
                # whichever valid candidate is strictly better in (K, overlaps, -q_fast)!
                hinge_fallback_tried = True
                (
                    fb_xy, fb_rings, fb_layers, fb_fast,
                    fb_merge, fb_c1, fb_c2, fb_rep,
                ) = _eval_outer_candidate(
                    r, pre_h_xy, pre_h_rings, pre_h_layers, [],
                    allow_post_hinge=False,
                    fallback_base_xy=pre_h_xy,
                    fallback_base_rings=pre_h_rings,
                )
                fb_acc, fb_reason = _passes_fast_outer_gate(best_fast, fb_fast, require_fairness=(not is_large))
                if fb_acc:
                    fb_key = (
                        int(fb_fast["used_layer_count"]),
                        int(fb_fast["overlap_pair_count"]),
                        -float(fb_fast["q_fast"]),
                    )
                    cand_key = (
                        int(cand_fast["used_layer_count"]),
                        int(cand_fast["overlap_pair_count"]),
                        -float(cand_fast["q_fast"]),
                    )
                    if (not accepted) or (fb_key < cand_key):
                        work_xy, work_rings, cand_layers, cand_fast = fb_xy, fb_rings, fb_layers, fb_fast
                        merge_pairs, c1_stats, c2_stats, rep_stats = fb_merge, fb_c1, fb_c2, fb_rep
                        accepted = True
                        reason = f"hinge_fallback_{fb_reason}"
                        hinge_fallback_accepted = True

            if accepted:
                best_xy = work_xy.copy()
                best_rings = [list(ring) for ring in work_rings]
                best_layers = cand_layers.copy()
                best_fast = cand_fast

            outer_history.append(
                {
                    "iter": r,
                    "merge_layer_pairs": [list(p) for p in sorted(merge_pairs)],
                    "fan_target_count": len(fan_targets),
                    "hinge_moved": bool(hinge_moved),
                    "hinge_fallback_tried": bool(hinge_fallback_tried),
                    "hinge_fallback_accepted": bool(hinge_fallback_accepted),
                    "hinge_summary": {
                        k: v for k, v in hinge_rep.items()
                        if k in (
                            "k_before", "k_after", "layers_removed_total",
                            "h2a_moves", "h2b_moves", "h2c_layers_removed",
                            "kempe_swaps", "fan_target_count", "elapsed_seconds", "skipped",
                        )
                    },
                    "c1": {"nit": c1_stats["nit"], "e_init": c1_stats["e_init"], "e_final": c1_stats["e_final"]},
                    "c2": {"nit": c2_stats["nit"], "e_init": c2_stats["e_init"], "e_final": c2_stats["e_final"]},
                    "repair": rep_stats,
                    "cand_k": int(cand_fast["used_layer_count"]),
                    "cand_overlaps": int(cand_fast["overlap_pair_count"]),
                    "cand_cov": float(cand_fast["cov"]),
                    "cand_theta_p10": float(cand_fast["theta_p10"]),
                    "cand_q_fast": float(cand_fast["q_fast"]),
                    "accepted": bool(accepted),
                    "reason": reason,
                    "elapsed_seconds": float(time.perf_counter() - t_iter),
                }
            )
            _vlog(
                cfg, t_start, f"Outer#{r}", t_step=t_iter, layers=best_layers,
                overlaps_cnt=int(best_fast["overlap_pair_count"]),
                extra=f"cand_K={int(cand_fast['used_layer_count'])} cand_ov={int(cand_fast['overlap_pair_count'])} acc={accepted} ({reason})",
            )

        # =====================================================================
        # Phase 4A: Final SP3 Z-Refinement (budget=z_budget_final=8000, full canopy+xing)
        # =====================================================================
        t_p4 = time.perf_counter()
        if is_large:
            # On large graphs, resolve any remaining area/bloat/proximity violations via:
            #   (0) Fast geometric fairness pre-check: if already strictly fair (e.g., Anchored),
            #       skip unnecessary repair_large & geometric swelling (only verify same-layer = 0);
            #   (1) Short C++17 continuous fairness-barrier + same-layer separation pass (25 iters, <1s)
            #       so small faces grow smoothly without smashing into same-layer neighbors;
            #   (2) Pinpoint geometric + exact aggregate fairness repair (preserving Outer K* without
            #       rolling back to ref_xy!);
            #   (3) Optional 1-pass lightweight untangle (C2 20 iters + Hinge 2.5s) if K jumped > +2.
            t_p4_rep = time.perf_counter()
            k_pre_rep = int(best_layers.max()) + 1 if len(best_layers) else 1
            pre_fair_chk = evaluate_goldilocks_fairness(
                ref_clean,
                _build_layout_dict(ref_clean, best_xy, best_rings, None),
                mode=cfg.mode, tau=cfg.tau, k_ref=k_ref_val, delta_vis=dv, layers=None,
            )
            if pre_fair_chk["passed"]:
                cand_chk_d = _build_layout_dict(ref_clean, best_xy, best_rings, best_layers)
                if _same_layer_violation_pairs(cand_chk_d, best_layers):
                    best_layers = _local_recolor_violations(cand_chk_d, best_layers)
                ds_check = _fast_dsatur_layers(_build_layout_dict(ref_clean, best_xy, best_rings))
                if len(ds_check) == len(best_layers) and int(ds_check.max()) < int(best_layers.max()):
                    best_layers = ds_check
                _vlog(
                    cfg, t_start, "P4_pre_repair", t_step=t_p4_rep, layers=best_layers,
                    extra="skipped_already_fair=True",
                )
            else:
                best_xy, best_rings = _apply_dynamic_starrize(
                    best_xy, best_rings, r_star,
                    enable_starrize=cfg.enable_starrize,
                    ref_xy=ref_xy, mode=cfg.mode, tau=cfg.tau,
                )
                _, bad_area_pre, has_close_pre, _ = _fast_geom_violation_scan(
                    best_xy, best_rings, a_min, a_max, d_min, area_star, cfg.mode,
                )
                if bad_area_pre > 0 or has_close_pre:
                    kernel.update_rings(_rings_to_flat_i32(best_rings, face_offsets_csr), face_target_area=eff_target_area)
                    rep_data_in = _build_layout_dict(ref_clean, best_xy, best_rings, best_layers)
                    rep_kwargs = _build_stage_kernel_inputs(
                        rep_data_in, best_xy, best_rings, best_layers, target_scales,
                        stage="repair_large", cfg=eff_cfg, delta_vis=dv,
                        merge_layer_pairs=set(),
                        fan_targets=(),
                        community_ids=community_ids,
                        whisker_edges=whisker_edges,
                        layer_masking=cfg.enable_layer_masking,
                        area_min_arr=a_min, area_max_arr=a_max, min_vertex_dist=d_min,
                        face_target_area_override=eff_target_area,
                    )
                    best_xy, _ = _run_lbfgs_stage(
                        kernel, best_xy, ref_xy, rep_kwargs,
                        maxiter=55, mode=cfg.mode, tau=cfg.tau,
                    )
                _, bad_area_after_rl, has_close_after_rl, _ = _fast_geom_violation_scan(
                    best_xy, best_rings, a_min, a_max, d_min, area_star, cfg.mode,
                )
                best_xy, best_rings, best_layers, _ = selective_per_layer_starrized_repair(
                    ref_clean, best_xy, best_rings, best_layers, target_scales,
                    mode=cfg.mode, tau=cfg.tau, k_ref=k_ref_val, delta_vis=dv,
                    enable_starrize=cfg.enable_starrize,
                    enforce_same_layer=True,
                    allow_local_recolor=True,
                    fallback_xy=ref_xy,
                    fallback_rings=ref_rings,
                )
                ds_check = _fast_dsatur_layers(_build_layout_dict(ref_clean, best_xy, best_rings))
                if len(ds_check) == len(best_layers) and int(ds_check.max()) < int(best_layers.max()):
                    best_layers = ds_check
                _vlog(
                    cfg, t_start, "P4_pre_repair", t_step=t_p4_rep, layers=best_layers,
                    extra=f"k_pre={k_pre_rep} bad_pre={bad_area_pre} bad_post_rl={bad_area_after_rl} has_close={has_close_pre}->{has_close_after_rl}",
                )

            # Step (3): If fairness expansion bumped K by > 2 layers, run 1 lightweight untangle pass!
            k_post_rep = int(best_layers.max()) + 1 if len(best_layers) else 1
            if k_post_rep > k_pre_rep + 2:
                t_unt = time.perf_counter()
                unt_xy = best_xy.copy()
                unt_rings = [list(ring) for ring in best_rings]
                unt_layers = best_layers.copy()
                kernel.update_rings(_rings_to_flat_i32(unt_rings, face_offsets_csr), face_target_area=eff_target_area)
                unt_data = _build_layout_dict(ref_clean, unt_xy, unt_rings, unt_layers)
                unt_ov = extract_overlaps_independent(unt_data)
                _, _, unt_valid = _compute_face_centroids_and_bboxes(unt_xy, unt_rings)
                unt_merge = (
                    _select_merge_layer_pairs(unt_layers, unt_ov, unt_valid, max_pairs=2)
                    if cfg.enable_layer_masking
                    else set()
                )
                unt_kwargs = _build_stage_kernel_inputs(
                    unt_data, unt_xy, unt_rings, unt_layers, target_scales,
                    stage="c2", cfg=eff_cfg, delta_vis=dv,
                    merge_layer_pairs=unt_merge,
                    fan_targets=(),
                    community_ids=community_ids,
                    whisker_edges=whisker_edges,
                    layer_masking=cfg.enable_layer_masking,
                    area_min_arr=a_min, area_max_arr=a_max, min_vertex_dist=d_min,
                    face_target_area_override=eff_target_area,
                )
                unt_xy, _ = _run_lbfgs_stage(
                    kernel, unt_xy, ref_xy, unt_kwargs,
                    maxiter=20, mode=cfg.mode, tau=cfg.tau,
                )
                unt_xy, unt_rings = _apply_dynamic_starrize(
                    unt_xy, unt_rings, r_star,
                    enable_starrize=cfg.enable_starrize,
                    ref_xy=ref_xy, mode=cfg.mode, tau=cfg.tau,
                )
                unt_layers = _fast_dsatur_layers(_build_layout_dict(ref_clean, unt_xy, unt_rings))
                if cfg.enable_hinge_unfolder and int(unt_layers.max()) + 1 > 2:
                    uh_in = _build_layout_dict(ref_clean, unt_xy, unt_rings, unt_layers)
                    uh_data, uh_layers, _ = run_hinge_unfolder(
                        uh_in, unt_layers, target_scales=hinge_scales,
                        mode=cfg.mode, tau=cfg.tau, ref_xy=ref_xy,
                        time_budget=2.5, max_peel_size=48, seed=cfg.seed + 777,
                    )
                    uh_layers_arr = compact(np.asarray(uh_layers, dtype=np.int64))
                    if int(uh_layers_arr.max()) < int(unt_layers.max()):
                        uh_xy, uh_rings = _extract_xy_and_rings(uh_data)
                        unt_xy = _project_to_box_and_ball(uh_xy, ref_xy, mode=cfg.mode, tau=cfg.tau, margin=0.002)
                        unt_rings = uh_rings
                        unt_layers = uh_layers_arr
                unt_xy, unt_rings, unt_layers, unt_rep = selective_per_layer_starrized_repair(
                    ref_clean, unt_xy, unt_rings, unt_layers, target_scales,
                    mode=cfg.mode, tau=cfg.tau, k_ref=k_ref_val, delta_vis=dv,
                    enable_starrize=cfg.enable_starrize,
                    enforce_same_layer=True,
                    allow_local_recolor=True,
                    fallback_xy=best_xy,
                    fallback_rings=best_rings,
                )
                ds_u = _fast_dsatur_layers(_build_layout_dict(ref_clean, unt_xy, unt_rings))
                if len(ds_u) == len(unt_layers) and int(ds_u.max()) < int(unt_layers.max()):
                    unt_layers = ds_u
                if unt_rep["fairness_passed"] and unt_rep["remaining_same_layer_violations"] == 0:
                    if int(unt_layers.max()) + 1 < k_post_rep:
                        best_xy, best_rings, best_layers = unt_xy, unt_rings, unt_layers
                _vlog(
                    cfg, t_start, "P4_untangle", t_step=t_unt, layers=best_layers,
                    extra=f"k_post_rep={k_post_rep}",
                )
        t_p4a = time.perf_counter()
        best_data_pre_p4 = _build_layout_dict(ref_clean, best_xy, best_rings, best_layers)
        # Preserve achieved minimum layer count K* via initial_layers & layer_cap during full canopy+xing SA!
        # On large graphs, also solve adaptive Z inside _solve_z_layers so crossing_table is built ONCE!
        k_best_cap = int(best_layers.max()) + 1 if len(best_layers) else 1
        _, z_fin_layers, z_fin_rep = _solve_z_layers(
            best_data_pre_p4,
            delta_vis=dv,
            budget=cfg.z_budget_final,
            lambda_canopy=cfg.lambda_canopy,
            lambda_xing=xing_weight,
            w_vis=cfg.w_vis,
            seed=cfg.seed + 991,
            adaptive_z=(cfg.adaptive_z if is_large else False),
            k_ref=k_ref_val,
            use_native=cfg.use_native_z,
            adaptive_w_xing=adap_w_xing,
            use_ccs=False,
            layer_cap=k_best_cap,
            initial_layers=best_layers,
            crossing_table_fn=crossing_table_fn,
        )
        # Phase 4A evaluation: on large graphs (n_faces >= 600), compare same-XY uniform visibility
        # (~3s) and defer full evaluate_candidate_full() to the single final audit at the end (-100s!).
        vis_best_p4: dict[str, Any] | None = None
        if is_large:
            pre_p4_ov = extract_overlaps_independent(best_data_pre_p4)
            vis_pre = evaluate_visibility(
                best_data_pre_p4, best_layers, None, z_step_ratio=dv, overlaps=pre_p4_ov,
            )
            vis_fin = evaluate_visibility(
                best_data_pre_p4, z_fin_layers, None, z_step_ratio=dv, overlaps=pre_p4_ov,
            )
            k_pre = int(vis_pre["used_layer_count"])
            k_fin = int(vis_fin["used_layer_count"])
            if int(vis_fin["overlap_violation_count"]) == 0 and (
                (k_fin < k_pre and float(vis_fin["mvar"]) >= float(vis_pre["mvar"]) - 0.015)
                or (k_fin == k_pre and float(vis_fin["mvar"]) >= float(vis_pre["mvar"]) - 1e-4)
            ):
                best_layers = z_fin_layers.copy()
                vis_best_p4 = vis_fin
                cached_spacing = z_fin_rep.get("spacing") if cfg.adaptive_z else None
                z_fin_acc = True
                z_fin_reason = f"fast_same_xy_accepted({k_pre}->{k_fin}, mvar {vis_pre['mvar']:.4f}->{vis_fin['mvar']:.4f})"
            else:
                vis_best_p4 = vis_pre
                cached_spacing = None
                z_fin_acc = False
                z_fin_reason = f"fast_same_xy_kept_prev({k_pre} vs {k_fin})"
            _vlog(
                cfg, t_start, "P4A_solve_z", t_step=t_p4a, layers=best_layers,
                overlaps_cnt=len(pre_p4_ov),
                extra=f"acc={z_fin_acc} cached_sp={cached_spacing is not None} ({z_fin_reason})",
            )
        else:
            # Full §3.5 evaluation once on best pre-P4 vs z_fin (small/medium graphs)
            best_eval = evaluate_candidate_full(
                ref_clean, best_data_pre_p4, best_layers,
                delta_vis=dv, k_ref=k_ref_val, mode=cfg.mode, tau=cfg.tau,
                ref_x25d_w5=ref_x25d_w5, w_vis=cfg.w_vis,
            )
            z_fin_eval = evaluate_candidate_full(
                ref_clean,
                _build_layout_dict(ref_clean, best_xy, best_rings, z_fin_layers),
                z_fin_layers,
                delta_vis=dv, k_ref=k_ref_val, mode=cfg.mode, tau=cfg.tau,
                ref_x25d_w5=ref_x25d_w5, w_vis=cfg.w_vis,
            )
            z_fin_acc, z_fin_reason = passes_goldilocks_co_layout_gate(best_eval, z_fin_eval)
            if z_fin_acc:
                best_layers = z_fin_layers.copy()
                best_eval = z_fin_eval
            _vlog(
                cfg, t_start, "P4A_solve_z", t_step=t_p4a, layers=best_layers,
                extra=f"acc={z_fin_acc} ({z_fin_reason})",
            )

        # =====================================================================
        # Phase 4B: Z-Fixed Goldilocks Final Polish (Stage C3 on P_same(z*) only)
        # =====================================================================
        t_p4b = time.perf_counter()
        c3_accepted = False
        c3_reason = "skipped"
        c3_stats: dict[str, Any] = {}
        c3_repair: dict[str, Any] = {}

        if cfg.enable_z_fixed_polish:
            pol_xy_in = best_xy.copy()
            pol_rings_in = [list(ring) for ring in best_rings]
            kernel.update_rings(_rings_to_flat_i32(pol_rings_in, face_offsets_csr), face_target_area=eff_target_area)

            pol_data_in = _build_layout_dict(ref_clean, pol_xy_in, pol_rings_in, best_layers)
            c3_kwargs = _build_stage_kernel_inputs(
                pol_data_in, pol_xy_in, pol_rings_in, best_layers, target_scales,
                stage="c3", cfg=eff_cfg, delta_vis=dv,
                merge_layer_pairs=set(),  # Z-fixed: strictly P_same(z*) only
                fan_targets=(),
                community_ids=community_ids,
                whisker_edges=whisker_edges,
                layer_masking=cfg.enable_layer_masking,
                area_min_arr=a_min, area_max_arr=a_max, min_vertex_dist=d_min,
                face_target_area_override=eff_target_area,
            )
            pol_xy_raw, c3_stats = _run_lbfgs_stage(
                kernel, pol_xy_in, ref_xy, c3_kwargs,
                maxiter=c3_iters, mode=cfg.mode, tau=cfg.tau,
            )

            # On large graphs, try blend_w=(1.0,) only and use lightweight 4-azimuth gating (~4s vs ~50s!).
            blend_schedule = (1.0,) if is_large else (1.0, 0.45)
            for blend_w in blend_schedule:
                cand_pol_xy = (
                    pol_xy_raw.copy()
                    if blend_w == 1.0
                    else (blend_w * pol_xy_raw + (1.0 - blend_w) * best_xy)
                )
                pol_xy, pol_rings, pol_layers, c3_repair = selective_per_layer_starrized_repair(
                    ref_clean, cand_pol_xy, [list(ring) for ring in best_rings], best_layers, target_scales,
                    mode=cfg.mode, tau=cfg.tau, k_ref=k_ref_val, delta_vis=dv,
                    enable_starrize=cfg.enable_starrize,
                    enforce_same_layer=True,
                    allow_local_recolor=False,  # z* strictly fixed!
                    fallback_xy=best_xy,
                    fallback_rings=best_rings,
                )
                if is_large:
                    if float(np.max(np.abs(pol_xy - best_xy))) < 1e-7:
                        c3_accepted = False
                        c3_reason = "c3_zero_displacement"
                        break
                    pol_data = _build_layout_dict(ref_clean, pol_xy, pol_rings, pol_layers)
                    pol_ov = extract_overlaps_independent(pol_data)
                    pol_vis = evaluate_visibility(
                        pol_data, pol_layers, None, z_step_ratio=dv, overlaps=pol_ov,
                    )
                    pol_fair = evaluate_goldilocks_fairness(
                        ref_clean, pol_data,
                        mode=cfg.mode, tau=cfg.tau, k_ref=k_ref_val, delta_vis=dv, layers=None,
                    )
                    pol_shape = compute_shape_quality_metrics(pol_data, normalize_canvas="never")
                    if (
                        int(pol_vis["overlap_violation_count"]) != 0
                        or int(pol_shape["self_intersection_count"]) != 0
                        or not bool(pol_fair["passed"])
                    ):
                        c3_accepted = False
                        c3_reason = "c3_lite_hard_failed"
                        break
                    assert vis_best_p4 is not None
                    mvar_b = float(vis_best_p4["mvar"])
                    mvar_p = float(pol_vis["mvar"])
                    pen_b = int(vis_best_p4["penetration_count"])
                    pen_p = int(pol_vis["penetration_count"])
                    b_b = float(vis_best_p4["b_uniform"])
                    b_p = float(pol_vis["b_uniform"])
                    if (
                        mvar_p < mvar_b - 0.002
                        or pen_p > max(pen_b + 2, int(math.ceil(1.10 * pen_b)))
                        or b_p > max(b_b + 1e-6, 1.10 * b_b)
                    ):
                        c3_accepted = False
                        c3_reason = f"c3_lite_regressed(mvar {mvar_b:.4f}->{mvar_p:.4f})"
                        break
                    best_data_cur = _build_layout_dict(ref_clean, best_xy, best_rings, best_layers)
                    best_shape = compute_shape_quality_metrics(best_data_cur, normalize_canvas="never")
                    best_cov = compute_canvas_coverage_metrics(best_data_cur, grid_n=16, raster_res=96, normalize_canvas="never")
                    pol_cov = compute_canvas_coverage_metrics(pol_data, grid_n=16, raster_res=96, normalize_canvas="never")
                    q_b = (
                        0.50 * mvar_b
                        + 0.25 * min(1.0, max(0.0, float(best_shape.get("min_angle_p10_deg") or 0.0)) / 35.0)
                        + 0.25 * float(best_cov["canvas_coverage_ratio"])
                    )
                    q_p = (
                        0.50 * mvar_p
                        + 0.25 * min(1.0, max(0.0, float(pol_shape.get("min_angle_p10_deg") or 0.0)) / 35.0)
                        + 0.25 * float(pol_cov["canvas_coverage_ratio"])
                    )
                    if q_p - q_b > 1e-3:
                        c3_accepted = True
                        c3_reason = f"c3_lite_accepted(dq={q_p - q_b:+.4f})"
                        best_xy = pol_xy.copy()
                        best_rings = [list(ring) for ring in pol_rings]
                        best_layers = pol_layers.copy()
                        vis_best_p4 = pol_vis
                        cached_spacing = None  # XY changed -> recompute adaptive Z in Phase 4C
                    else:
                        c3_accepted = False
                        c3_reason = f"c3_lite_insufficient_gain(dq={q_p - q_b:+.5f})"
                    break
                pol_data = _build_layout_dict(ref_clean, pol_xy, pol_rings, pol_layers)
                pol_eval = evaluate_candidate_full(
                    ref_clean, pol_data, pol_layers,
                    delta_vis=dv, k_ref=k_ref_val, mode=cfg.mode, tau=cfg.tau,
                    ref_x25d_w5=ref_x25d_w5, w_vis=cfg.w_vis,
                )
                c3_accepted, c3_reason = passes_goldilocks_co_layout_gate(best_eval, pol_eval)
                if c3_accepted:
                    best_xy = pol_xy.copy()
                    best_rings = [list(ring) for ring in pol_rings]
                    best_layers = pol_layers.copy()
                    best_eval = pol_eval
                    break
        _vlog(
            cfg, t_start, "P4B_C3", t_step=t_p4b, layers=best_layers,
            extra=f"acc={c3_accepted} nit={int(c3_stats.get('nit', 0))} ({c3_reason})",
        )

        p4_history = {
            "z_final_accepted": bool(z_fin_acc),
            "z_final_reason": z_fin_reason,
            "c3_accepted": bool(c3_accepted),
            "c3_reason": c3_reason,
            "c3_nit": int(c3_stats.get("nit", 0)),
            "c3_e_init": float(c3_stats.get("e_init", 0.0)),
            "c3_e_final": float(c3_stats.get("e_final", 0.0)),
            "c3_repair": c3_repair,
            "elapsed_seconds": float(time.perf_counter() - t_p4),
        }

    # =========================================================================
    # Phase 4C: Crossing-Aware Water-Filling Adaptive Z-Spacing & Final Audit
    # =========================================================================
    t_p4c = time.perf_counter()
    final_overlaps = extract_overlaps_independent(
        _build_layout_dict(ref_clean, best_xy, best_rings, best_layers)
    )
    final_layout = _build_layout_dict(
        ref_clean, best_xy, best_rings, best_layers,
        ref_xy=ref_xy, overlaps=final_overlaps,
    )

    spacing_res: dict[str, Any] | None = None
    reused_spacing = False
    if cfg.adaptive_z and len(best_layers) > 0:
        if is_large and cached_spacing is not None:
            spacing_res = cached_spacing
            reused_spacing = True
        else:
            with _use_crossing_table_fn(crossing_table_fn):
                spacing_res = solve_adaptive_z_spacing_with_crossings(
                    final_layout,
                    best_layers,
                    delta_vis=dv,
                    w_vis=cfg.w_vis,
                    w_xing=adap_w_xing,
                    normalize_canvas="never",
                )
        final_layout = attach_z_spacing_to_layout(
            final_layout,
            spacing_res,
            mode="adaptive",
            z_step_ratio=dv,
            k_ref=k_ref_val,
        )
        final_layout["z_spacing"]["crossing_density"] = list(spacing_res["crossing_density"])
        final_layout["z_spacing"]["window_crossing_total"] = float(spacing_res["window_crossing_total"])
    else:
        k_used = int(best_layers.max()) + 1 if len(best_layers) else 0
        final_layout["layer_heights"] = [float(i) for i in range(k_used)]
    _vlog(
        cfg, t_start, "P4C_adaptive_z", t_step=t_p4c, layers=best_layers,
        overlaps_cnt=len(final_overlaps), extra=f"reused_sp={reused_spacing}",
    )

    t_fev = time.perf_counter()
    if do_skip_final_eval:
        final_eval = {"skipped": True, "skip_final_eval": True}
        bounds_info = {"skipped": True}
        _vlog(cfg, t_start, "Final_eval", t_step=t_fev, layers=best_layers, overlaps_cnt=len(final_overlaps), extra="skipped=True")
    else:
        final_eval = evaluate_candidate_full(
            ref_clean, final_layout, best_layers,
            delta_vis=dv, k_ref=k_ref_val, mode=cfg.mode, tau=cfg.tau,
            ref_x25d_w5=ref_x25d_w5,
            layer_heights=final_layout.get("layer_heights"),
            w_vis=cfg.w_vis,
        )
        _vlog(
            cfg, t_start, "Final_eval", t_step=t_fev, layers=best_layers, overlaps_cnt=len(final_overlaps),
            extra=f"fair={final_eval['fairness']['passed']} viol={final_eval['overlap_violation_count']} SI={final_eval['self_intersection_count']}",
        )
        bounds_info = compute_triple_geometric_bounds(final_layout)
    disp = np.linalg.norm(best_xy - ref_xy, axis=1) if len(best_xy) else np.zeros(0)

    report = {
        "solver": "goldilocks_co_layout",
        "mode": cfg.mode,
        "config": asdict(cfg),
        "k_ref": k_ref_val,
        "delta_vis": dv,
        "n_nodes": n_nodes,
        "n_faces": n_faces,
        "reference_baseline": {
            "used_layer_count": int(len(np.unique(ref_layers))) if len(ref_layers) else 0,
            "x2d": int(ref_x2d_val),
            "x25d_w5": float(ref_x25d_w5),
            "cov": float(ref_cov_val),
            "seconds": float(ref_seconds),
        },
        "phase1": {
            "source": p1_source,
            "preconditioner": precond_summary,
            "repair": p1_repair,
            "k": int(p1_fast["used_layer_count"]),
            "overlaps": int(p1_fast["overlap_pair_count"]),
            "cov": float(p1_fast["cov"]),
            "theta_p10": float(p1_fast["theta_p10"]),
            "q_fast": float(p1_fast["q_fast"]),
            "seconds": float(p1_seconds),
        },
        "outer_history": outer_history,
        "phase4": p4_history,
        "spacing": _json_safe(spacing_res),
        "displacement": {
            "max": float(disp.max()) if len(disp) else 0.0,
            "mean": float(disp.mean()) if len(disp) else 0.0,
            "median": float(np.median(disp)) if len(disp) else 0.0,
        },
        "geometric_bounds": bounds_info,
        "final_evaluation": final_eval,
        "elapsed_seconds": float(time.perf_counter() - t_start),
    }
    return final_layout, report


# =============================================================================
# Non-Strawman 2D-First Control: Blind-Goldilocks-2D
# =============================================================================


def solve_blind_goldilocks_2d(
    input_data: dict[str, Any],
    cfg: GoldilocksCoLayoutConfig | None = None,
    *,
    k_ref: int | None = None,
    delta_vis: float | None = None,
    skip_final_eval: bool | None = None,
    crossing_table_fn: Callable[..., dict[str, Any]] | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Strongest non-strawman 2D-first control (Blind-Goldilocks-2D).

    Uses the EXACT SAME Phase 1 preconditioner, dynamic starrize + 2-opt,
    C++17 ABI v2 kernel (use_target_scale_norm=True, reg_blend=1.0,
    Goldilocks stress psi_GL, wedge/dihedral, void dispersion, fairness barrier),
    total L-BFGS-B budget, and final Z budget (z_budget_final) as the proposed
    method, while removing ONLY Z-conditioning:
      - No Z-layer separation mask (uniformly repels ALL nearby 2D pairs)
      - No Hinge Unfolder (Move H2-A/B/C)
      - No 2.5D canopy or oblique-projection staggering
      - No Z-fixed Goldilocks final polish (Stage C3)
      - No 2.5D contour-crossing term in Z search or adaptive Z spacing
    """
    t_start = time.perf_counter()
    cfg = cfg if cfg is not None else GoldilocksCoLayoutConfig()
    cfg.validate()
    do_skip_final_eval = cfg.skip_final_eval if skip_final_eval is None else bool(skip_final_eval)

    ref_clean, ref_xy, ref_rings = _clean_unit_hypergraph(input_data)
    n_nodes = len(ref_clean["nodes"])
    n_faces = len(ref_clean["hyperedges"])
    k_ref_val, dv = _resolve_k_ref_and_delta_vis(ref_clean, k_ref, delta_vis)
    target_scales = compute_target_face_scales(ref_clean)
    area_star = np.asarray(target_scales["area_star"], dtype=np.float64)
    r_star = np.asarray(target_scales["r_star"], dtype=np.float64)
    a_min, a_max, d_min = _compute_fairness_bounds(ref_clean, target_scales, cfg.mode)

    is_large = n_faces >= 600
    eff_cfg = (
        GoldilocksCoLayoutConfig(
            **{
                **asdict(cfg),
                "max_active_pairs": min(cfg.max_active_pairs, 9000),
                "max_canopy_pairs": min(cfg.max_canopy_pairs, 3000),
                "max_stag_pairs": min(cfg.max_stag_pairs, 2500),
            }
        )
        if is_large
        else cfg
    )

    # Phase 1: Exact same topological preconditioner (with pure-2D overlap hybrid check, zero Z info!)
    t_bp1 = time.perf_counter()
    community_ids: dict[int, int] | None = None
    whisker_edges: list[tuple[int, int]] | None = None
    precond_summary: dict[str, Any] = {"skipped": True}
    if is_large and cfg.mode == "anchored":
        cur_xy, cur_rings, _ = _starrize_invalid_faces_only(
            ref_xy, ref_rings, r_star,
            enable_starrize=cfg.enable_starrize,
            ref_xy=ref_xy, mode=cfg.mode, tau=cfg.tau,
        )
    elif cfg.enable_preconditioner and cfg.mode != "fixed":
        t_bpre = time.perf_counter()
        pre_data, precond_report = run_core_whisker_island_preconditioner(
            ref_clean,
            mode=cfg.mode,
            tau=cfg.tau,
            seed=cfg.seed,
            margin=cfg.precond_margin,
        )
        cur_xy, cur_rings = _extract_xy_and_rings(pre_data)
        cur_xy = _project_to_box_and_ball(cur_xy, ref_xy, mode=cfg.mode, tau=cfg.tau, margin=0.002)
        community_ids, whisker_edges, precond_summary = _extract_precond_meta(precond_report)
        _vlog(cfg, t_start, "Blind_P1_precond", t_step=t_bpre)
    else:
        cur_xy = ref_xy.copy()
        cur_rings = [list(r) for r in ref_rings]

    dummy_layers = np.zeros(n_faces, dtype=np.int64)
    if cfg.enable_preconditioner and cfg.mode != "fixed" and not (is_large and cfg.mode == "anchored"):
        rad_xy0 = _monotone_radial_declump(
            ref_xy, ref_rings, target_scales, mode=cfg.mode, tau=cfg.tau, margin=0.025,
        )
        rad_xy, rad_rings = _apply_dynamic_starrize(
            rad_xy0, [list(r) for r in ref_rings], r_star,
            enable_starrize=cfg.enable_starrize,
            ref_xy=ref_xy, mode=cfg.mode, tau=cfg.tau,
        )
        if not is_large:
            rad_xy, rad_rings, rad_fair = _enforce_goldilocks_invariants(
                ref_clean, rad_xy, rad_rings, None, target_scales,
                a_min, a_max, d_min, ref_xy,
                mode=cfg.mode, tau=cfg.tau, k_ref=k_ref_val, delta_vis=dv,
                enable_starrize=cfg.enable_starrize, max_rounds=4,
            )
        else:
            rad_fair = {"passed": True}
        ov_pre = len(extract_overlaps_independent(_build_layout_dict(ref_clean, cur_xy, cur_rings)))
        ov_rad = len(extract_overlaps_independent(_build_layout_dict(ref_clean, rad_xy, rad_rings)))
        if rad_fair["passed"] and ov_rad < int(0.85 * ov_pre):
            cur_xy, cur_rings = rad_xy, rad_rings
        elif not is_large:
            cur_xy, cur_rings, _ = _enforce_goldilocks_invariants(
                ref_clean, cur_xy, cur_rings, None, target_scales,
                a_min, a_max, d_min, ref_xy,
                mode=cfg.mode, tau=cfg.tau, k_ref=k_ref_val, delta_vis=dv,
                enable_starrize=cfg.enable_starrize, max_rounds=4,
            )
    elif not is_large:
        cur_xy, cur_rings, _ = _enforce_goldilocks_invariants(
            ref_clean, cur_xy, cur_rings, None, target_scales,
            a_min, a_max, d_min, ref_xy,
            mode=cfg.mode, tau=cfg.tau, k_ref=k_ref_val, delta_vis=dv,
            enable_starrize=cfg.enable_starrize, max_rounds=4,
        )

    p1_xy = cur_xy.copy()
    p1_rings = [list(r) for r in cur_rings]
    _vlog(cfg, t_start, "Blind_P1_done", t_step=t_bp1)

    # Pure 2D-blind optimization using C++17 ABI v2 kernel (2 stages with dynamic starrize)
    lib_path = Path(cfg.library_path) if cfg.library_path else None
    face_offsets_csr, _, _, _ = extract_csr_from_hypergraph(ref_clean)

    b1_iters = 35 if is_large else 55
    b2_iters = 45 if is_large else 75
    stage_logs: list[dict[str, Any]] = []

    if is_large and cfg.mode == "anchored":
        a_ref_b = np.array([abs(_signed_area(ref_xy, r)) for r in ref_rings], dtype=np.float64)
        eff_target_area_b = np.where(
            area_star > 0.0,
            np.minimum(area_star, np.maximum(1.08 * np.maximum(a_ref_b, 1e-8), a_min * 1.12)),
            area_star,
        )
    else:
        eff_target_area_b = area_star

    if cfg.mode != "fixed":
        with CoUnfoldKernel.from_hypergraph(
            ref_clean, s_ref=1.0, library_path=lib_path, auto_build=False,
        ) as kernel:
            kernel.update_rings(_rings_to_flat_i32(cur_rings, face_offsets_csr), face_target_area=eff_target_area_b)

            for st_name, st_iters in (("blind1", b1_iters), ("blind2", b2_iters)):
                t_bst = time.perf_counter()
                st_data = _build_layout_dict(ref_clean, cur_xy, cur_rings)
                st_kwargs = _build_stage_kernel_inputs(
                    st_data, cur_xy, cur_rings, dummy_layers, target_scales,
                    stage=st_name, cfg=eff_cfg, delta_vis=dv,
                    merge_layer_pairs=set(),
                    fan_targets=(),
                    community_ids=community_ids,
                    whisker_edges=whisker_edges,
                    layer_masking=False,  # Blind 2D: uniformly repel ALL nearby pairs!
                    area_min_arr=a_min, area_max_arr=a_max, min_vertex_dist=d_min,
                    face_target_area_override=eff_target_area_b,
                )
                cur_xy, st_stats = _run_lbfgs_stage(
                    kernel, cur_xy, ref_xy, st_kwargs,
                    maxiter=st_iters, mode=cfg.mode, tau=cfg.tau,
                )
                cur_xy, cur_rings = _apply_dynamic_starrize(
                    cur_xy, cur_rings, r_star,
                    enable_starrize=cfg.enable_starrize,
                    ref_xy=ref_xy, mode=cfg.mode, tau=cfg.tau,
                )
                kernel.update_rings(_rings_to_flat_i32(cur_rings, face_offsets_csr), face_target_area=eff_target_area_b)
                stage_logs.append(
                    {
                        "stage": st_name,
                        "nit": st_stats["nit"],
                        "e_init": st_stats["e_init"],
                        "e_final": st_stats["e_final"],
                    }
                )
                _vlog(cfg, t_start, f"Blind_{st_name}", t_step=t_bst, extra=f"nit={st_stats['nit']}")

            if is_large:
                # Fairly apply the same short continuous fairness-barrier pass (still 100% blind 2D!)
                t_brep = time.perf_counter()
                rep_b_data = _build_layout_dict(ref_clean, cur_xy, cur_rings)
                rep_b_kwargs = _build_stage_kernel_inputs(
                    rep_b_data, cur_xy, cur_rings, dummy_layers, target_scales,
                    stage="repair_large", cfg=eff_cfg, delta_vis=dv,
                    merge_layer_pairs=set(),
                    fan_targets=(),
                    community_ids=community_ids,
                    whisker_edges=whisker_edges,
                    layer_masking=False,
                    area_min_arr=a_min, area_max_arr=a_max, min_vertex_dist=d_min,
                    face_target_area_override=eff_target_area_b,
                )
                cur_xy, _ = _run_lbfgs_stage(
                    kernel, cur_xy, ref_xy, rep_b_kwargs,
                    maxiter=45, mode=cfg.mode, tau=cfg.tau,
                )
                cur_xy, cur_rings = _apply_dynamic_starrize(
                    cur_xy, cur_rings, r_star,
                    enable_starrize=cfg.enable_starrize,
                    ref_xy=ref_xy, mode=cfg.mode, tau=cfg.tau,
                )
                _vlog(cfg, t_start, "Blind_repair_large", t_step=t_brep)

    # Final Z assignment on blind-2D XY (same z_budget_final, lambda_xing=0.0)
    t_bz = time.perf_counter()
    cur_xy, cur_rings, _ = _enforce_goldilocks_invariants(
        ref_clean, cur_xy, cur_rings, None, target_scales,
        a_min, a_max, d_min, ref_xy,
        mode=cfg.mode, tau=cfg.tau, k_ref=k_ref_val, delta_vis=dv,
        enable_starrize=cfg.enable_starrize, max_rounds=(2 if is_large else 6),
    )
    cur_xy_pre_z = cur_xy.copy()
    blind_pre_z = _build_layout_dict(ref_clean, cur_xy, cur_rings)
    _, z_layers, z_rep = _solve_z_layers(
        blind_pre_z,
        delta_vis=dv,
        budget=cfg.z_budget_final,
        lambda_canopy=cfg.lambda_canopy,
        lambda_xing=0.0,  # Blind-2D control: no 2.5D crossing Z term
        w_vis=cfg.w_vis,
        seed=cfg.seed,
        adaptive_z=(cfg.adaptive_z if is_large else False),
        k_ref=k_ref_val,
        use_native=cfg.use_native_z,
        adaptive_w_xing=0.0,
        crossing_table_fn=crossing_table_fn,
    )
    z_layers_pre_rep = z_layers.copy()
    _vlog(cfg, t_start, "Blind_solve_z", t_step=t_bz, layers=z_layers)

    # Ensure zero violations and 2-tier fairness pass
    t_br = time.perf_counter()
    p1_check = evaluate_goldilocks_fairness(
        ref_clean, _build_layout_dict(ref_clean, p1_xy, p1_rings),
        mode=cfg.mode, tau=cfg.tau, k_ref=k_ref_val, delta_vis=dv,
    )
    fb_xy = p1_xy if p1_check["passed"] else ref_xy
    fb_rings = p1_rings if p1_check["passed"] else ref_rings
    cur_xy, cur_rings, z_layers, rep_stats = selective_per_layer_starrized_repair(
        ref_clean, cur_xy, cur_rings, z_layers, target_scales,
        mode=cfg.mode, tau=cfg.tau, k_ref=k_ref_val, delta_vis=dv,
        enable_starrize=cfg.enable_starrize,
        enforce_same_layer=True,
        allow_local_recolor=True,
        fallback_xy=fb_xy,
        fallback_rings=fb_rings,
    )
    _vlog(cfg, t_start, "Blind_repair", t_step=t_br, layers=z_layers)

    t_baz = time.perf_counter()
    final_overlaps = extract_overlaps_independent(
        _build_layout_dict(ref_clean, cur_xy, cur_rings, z_layers)
    )
    final_layout = _build_layout_dict(
        ref_clean, cur_xy, cur_rings, z_layers,
        ref_xy=ref_xy, overlaps=final_overlaps,
    )

    spacing_res: dict[str, Any] | None = None
    reused_blind_sp = False
    if cfg.adaptive_z and len(z_layers) > 0:
        same_as_pre_z = (
            is_large
            and z_rep.get("spacing") is not None
            and float(np.max(np.abs(cur_xy - cur_xy_pre_z))) < 1e-12
            and np.array_equal(z_layers, z_layers_pre_rep)
        )
        if same_as_pre_z:
            spacing_res = z_rep["spacing"]
            reused_blind_sp = True
        else:
            with _use_crossing_table_fn(crossing_table_fn):
                spacing_res = solve_adaptive_z_spacing_with_crossings(
                    final_layout,
                    z_layers,
                    delta_vis=dv,
                    w_vis=cfg.w_vis,
                    w_xing=0.0,  # Blind-2D control: no crossing density in adaptive Z
                    normalize_canvas="never",
                )
        final_layout = attach_z_spacing_to_layout(
            final_layout,
            spacing_res,
            mode="adaptive",
            z_step_ratio=dv,
            k_ref=k_ref_val,
        )
        final_layout["z_spacing"]["crossing_density"] = list(spacing_res["crossing_density"])
        final_layout["z_spacing"]["window_crossing_total"] = float(spacing_res["window_crossing_total"])
    else:
        k_used = int(z_layers.max()) + 1 if len(z_layers) else 0
        final_layout["layer_heights"] = [float(i) for i in range(k_used)]
    _vlog(
        cfg, t_start, "Blind_adaptive_z", t_step=t_baz, layers=z_layers,
        overlaps_cnt=len(final_overlaps), extra=f"reused_sp={reused_blind_sp}",
    )

    # Reference X_{2.5D,w=5} on input for consistent Q_read (lightweight single-function call)
    t_bfev = time.perf_counter()
    if do_skip_final_eval:
        final_eval = {"skipped": True, "skip_final_eval": True}
        bounds_info = {"skipped": True}
        _vlog(cfg, t_start, "Blind_final_eval", t_step=t_bfev, layers=z_layers, overlaps_cnt=len(final_overlaps), extra="skipped=True")
    else:
        ref_x25d_blind = float(
            count_25d_contour_crossings(
                ref_clean, z_layers, None, delta_vis=dv, w_vis=cfg.w_vis, normalize_canvas="never",
            )["contour_crossings_25d_window"]
        )
        final_eval = evaluate_candidate_full(
            ref_clean, final_layout, z_layers,
            delta_vis=dv, k_ref=k_ref_val, mode=cfg.mode, tau=cfg.tau,
            ref_x25d_w5=ref_x25d_blind,
            layer_heights=final_layout.get("layer_heights"),
            w_vis=cfg.w_vis,
        )
        _vlog(
            cfg, t_start, "Blind_final_eval", t_step=t_bfev, layers=z_layers, overlaps_cnt=len(final_overlaps),
            extra=f"fair={final_eval['fairness']['passed']} viol={final_eval['overlap_violation_count']} SI={final_eval['self_intersection_count']}",
        )
        bounds_info = compute_triple_geometric_bounds(final_layout)
    disp = np.linalg.norm(cur_xy - ref_xy, axis=1) if len(cur_xy) else np.zeros(0)

    report = {
        "solver": "blind_goldilocks_2d",
        "mode": cfg.mode,
        "config": asdict(cfg),
        "k_ref": k_ref_val,
        "delta_vis": dv,
        "n_nodes": n_nodes,
        "n_faces": n_faces,
        "preconditioner": precond_summary,
        "stages": stage_logs,
        "repair": rep_stats,
        "spacing": _json_safe(spacing_res),
        "displacement": {
            "max": float(disp.max()) if len(disp) else 0.0,
            "mean": float(disp.mean()) if len(disp) else 0.0,
            "median": float(np.median(disp)) if len(disp) else 0.0,
        },
        "geometric_bounds": bounds_info,
        "final_evaluation": final_eval,
        "elapsed_seconds": float(time.perf_counter() - t_start),
    }
    return final_layout, report


# =============================================================================
# CLI Entrypoint
# =============================================================================


def _parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Run Layer-Conditioned Goldilocks 2.5D Co-Layout.")
    p.add_argument("input_json", type=Path)
    p.add_argument("--solver", choices=("co", "blind2d"), default="co")
    p.add_argument("--mode", choices=("free", "anchored", "fixed"), default="free")
    p.add_argument("--tau", type=float, default=math.inf)
    p.add_argument("--t-outer", type=int, default=3)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--output", type=Path, default=None)
    p.add_argument("--report", type=Path, default=None)
    p.add_argument("--verbose", action="store_true", help="Print per-phase progress to stderr.")
    return p.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = _parse_args(argv)
    data = json.loads(args.input_json.read_text(encoding="utf-8-sig"))
    cfg = GoldilocksCoLayoutConfig(
        mode=args.mode,
        tau=args.tau,
        t_outer=args.t_outer,
        seed=args.seed,
        verbose=args.verbose,
    )
    if args.solver == "co":
        layout, rep = solve_goldilocks_co_layout(data, cfg)
    else:
        layout, rep = solve_blind_goldilocks_2d(data, cfg)

    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(layout, ensure_ascii=False, indent=2), encoding="utf-8")
    if args.report is not None:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(json.dumps(rep, ensure_ascii=False, indent=2), encoding="utf-8")

    ev = rep["final_evaluation"]
    u_vis = ev["uniform_visibility"]
    u_sl = ev["uniform_slice"]
    rd = ev["readability"]
    summary = {
        "solver": rep["solver"],
        "mode": rep["mode"],
        "k": ev["used_layer_count"],
        "omega": rep["geometric_bounds"]["omega_0"],
        "mvar": round(u_vis["mvar"], 4),
        "cvr80": round(u_vis["cvr80"], 4),
        "mvar_w5": round(u_sl["mvar_w"], 4),
        "x2d": rd["contour_crossings_2d"],
        "x25d": round(rd["contour_crossings_25d"], 1),
        "x25d_w5": round(rd["contour_crossings_25d_window"], 1),
        "cov": round(rd["canvas_coverage_ratio"], 4),
        "r_med_pt": round(rd["median_radius_pt"], 2),
        "theta_p10": round(rd["min_angle_p10_deg"], 2),
        "d_clr_med": (
            round(rd["same_layer_min_clearance_median"], 5)
            if rd["same_layer_min_clearance_median"] is not None
            else None
        ),
        "violations": ev["overlap_violation_count"],
        "self_intersections": ev["self_intersection_count"],
        "fairness_passed": ev["fairness"]["passed"],
        "elapsed_seconds": round(rep["elapsed_seconds"], 2),
    }
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
