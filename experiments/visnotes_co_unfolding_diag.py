#!/usr/bin/env python3
"""Initial K_pack/regime diagnostics, Triple Fairness Auditor, and Layer-Pressure
diagnostics for Layer-Pressure-Driven Global XY-Z Co-Unfolding (Rev. 3, Phase 1A).

Implements research_plan_revision.md (Rev. 3, 2026-12-17, §1.1, §2.1, §2.2(a), §5.1):
  1. Triple Fairness Invariant auditor (`evaluate_triple_fairness`):
       - Invariant 1 (No-Zoom-Cheating): padded canvas D_pad containment,
         span ratio <= 1.10, and (Bounded mode) ||p_v - p_v^(0)||_2 <= tau * S_ref.
       - Invariant 2 (No-Shrink-Cheating & Topology Safety): strict simplicity
         (zero self-intersections), orientation preservation, frozen invalid faces,
         minimum node distance guard, and mode-specific area / readability bounds.
       - Invariant 3 (No-Z-Stretch-Cheating): dataset-fixed WYSIWYG step
         delta_vis(K_ref) = canonical_z_step(K_ref).
       - Area-packing lower bound K_pack(P) = ceil(sum A_i / A(D_pad)) and full
         area/shape/mental-map telemetry.
  2. Layer-Pressure diagnostics (`compute_layer_pressure_diagnostics`):
       - Bounded near-maximum cliques Q_top (cap 128), face layer pressure pi_i in [0,1],
         dynamic sparse active pairs N_act via STRtree expanded BBoxes with non-uniform
         pressure weights w_pres(i, j; z), residual oblique canopy pairs E_can(z),
         and G x G (default 16 x 16) density grid rho_grid / smoothed field / void cells.
  3. All-8 public dataset initial structure & 3-regime classification CLI
     (`diagnose_dataset`, `diagnose_all_datasets`).
"""

from __future__ import annotations

import argparse
from collections import deque
from dataclasses import asdict, dataclass
from itertools import groupby
import json
import math
from pathlib import Path
import sys
from typing import Any, Sequence

import numpy as np
from scipy.spatial import cKDTree
import shapely
from shapely import STRtree
from shapely.affinity import affine_transform
from shapely.geometry import Polygon, box as shapely_box

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_visibility import (
    AREA_TOLERANCE,
    PROJ_AREA_EPS,
    PROJ_AZIMUTHS,
    PROJ_ELEVATION,
    canonical_z_step,
    evaluate_visibility,
    projection_matrix,
)
from experiments.visnotes_z_driven_xy import extract_bounded_near_max_cliques
from solve_layers_compact import clique_witness, extract_overlaps_strtree, initial_coloring
from solve_layers_tree import prepare_problem


DEFAULT_PAD_RATIO = 0.05
DEFAULT_MAX_SPAN_RATIO = 1.10
DEFAULT_BOUNDED_AREA_BOUNDS: tuple[float, float] = (0.55, 1.55)
DEFAULT_BOUNDED_TOTAL_AREA_MIN = 0.85
DEFAULT_BOUNDED_MEDIAN_AREA_MIN = 0.85
DEFAULT_FREE_RADIUS_REL_FLOOR = 0.50
DEFAULT_FREE_RADIUS_CAP_MULT = 2.0
DEFAULT_FREE_RADIUS_ABS_RATIO = 0.004
DEFAULT_FREE_MEDIAN_AREA_MIN = 0.75
DEFAULT_FREE_AREA_MAX = 1.65
DEFAULT_FREE_MEAN_REG_MAX_MULT = 1.10
DEFAULT_MIN_DIST_REL_FLOOR = 0.35
DEFAULT_MIN_DIST_ABS_RATIO = 1e-4
DEFAULT_DISTORTED_REG_THRESHOLD = 2.0
REG_EPS = 1e-5


@dataclass(frozen=True)
class CanvasBox:
    """Fixed padded drawing canvas D_pad derived from initial coordinates P^(0)."""

    xmin: float
    xmax: float
    ymin: float
    ymax: float
    s_ref: float
    area: float
    pad_ratio: float

    @property
    def width(self) -> float:
        return max(0.0, self.xmax - self.xmin)

    @property
    def height(self) -> float:
        return max(0.0, self.ymax - self.ymin)

    def to_dict(self) -> dict[str, float]:
        return {
            "xmin": float(self.xmin),
            "xmax": float(self.xmax),
            "ymin": float(self.ymin),
            "ymax": float(self.ymax),
            "width": float(self.width),
            "height": float(self.height),
            "s_ref": float(self.s_ref),
            "area": float(self.area),
            "pad_ratio": float(self.pad_ratio),
        }


@dataclass(frozen=True)
class PublicDatasetInfo:
    """Metadata for one of the 8 public benchmarks."""

    key: str
    display_name: str
    tier: str  # "public6" or "scale1k"
    path: Path


PUBLIC_DATASETS: tuple[PublicDatasetInfo, ...] = (
    PublicDatasetInfo(
        key="dblp_tpami",
        display_name="DBLP-TPAMI '13-'15",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami.json",
    ),
    PublicDatasetInfo(
        key="dblp_tor_2020",
        display_name="DBLP-TOR '13-'20",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tor_2020.json",
    ),
    PublicDatasetInfo(
        key="dblp_tvcg",
        display_name="DBLP-TVCG '15-'17",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tvcg.json",
    ),
    PublicDatasetInfo(
        key="marseille_fixed",
        display_name="Marseilles '13",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "marseille_fixed.json",
    ),
    PublicDatasetInfo(
        key="dblp_thms_2023",
        display_name="DBLP-THMS+ '13-'23",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_thms_2023.json",
    ),
    PublicDatasetInfo(
        key="dblp_tpami_2020",
        display_name="DBLP-TPAMI '13-'20",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami_2020.json",
    ),
    PublicDatasetInfo(
        key="vispubdata_2010_2021_lcc",
        display_name="Vispubdata '10-'21 LCC",
        tier="scale1k",
        path=ROOT / "experiments" / "visnotes_scale_1k_bench_01" / "data" / "vispubdata_2010_2021_lcc.json",
    ),
    PublicDatasetInfo(
        key="dblp_tvcg_2013_2020",
        display_name="DBLP-TVCG '13-'20 Primal",
        tier="scale1k",
        path=ROOT / "experiments" / "visnotes_scale_1k_bench_01" / "data" / "dblp_tvcg_2013_2020.json",
    ),
)


def signed_area_2d(pts: np.ndarray) -> float:
    """Compute signed area of a 2D polygon ring."""
    if len(pts) < 3:
        return 0.0
    x = pts[:, 0]
    y = pts[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y))


def polygon_shape_descriptors(pts: np.ndarray) -> tuple[bool, Polygon | None, float, float, float, float]:
    """Return (valid_simple, poly, signed_area, area, regularity_ratio, hull_deficit)."""
    if len(pts) < 3:
        return False, None, 0.0, 0.0, float("inf"), 1.0
    s_area = signed_area_2d(pts)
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


def compute_padded_canvas(ref_xy: np.ndarray, *, pad_ratio: float = DEFAULT_PAD_RATIO) -> CanvasBox:
    """Compute the fixed padded drawing frame D_pad from initial coordinates P^(0)."""
    if not math.isfinite(pad_ratio) or pad_ratio < 0.0:
        raise ValueError(f"pad_ratio must be finite and nonnegative, got {pad_ratio!r}")
    if len(ref_xy) == 0:
        pad = float(pad_ratio)
        return CanvasBox(
            xmin=-pad,
            xmax=1.0 + pad,
            ymin=-pad,
            ymax=1.0 + pad,
            s_ref=1.0,
            area=(1.0 + 2.0 * pad) ** 2,
            pad_ratio=float(pad_ratio),
        )
    xmin0 = float(ref_xy[:, 0].min())
    xmax0 = float(ref_xy[:, 0].max())
    ymin0 = float(ref_xy[:, 1].min())
    ymax0 = float(ref_xy[:, 1].max())
    dx = xmax0 - xmin0
    dy = ymax0 - ymin0
    s_ref = max(dx, dy) if len(ref_xy) >= 2 else 1.0
    if s_ref <= 0.0:
        s_ref = 1.0
    pad = float(pad_ratio) * s_ref
    xmin = xmin0 - pad
    xmax = xmax0 + pad
    ymin = ymin0 - pad
    ymax = ymax0 + pad
    area = max((xmax - xmin) * (ymax - ymin), 1e-12 * s_ref * s_ref)
    return CanvasBox(
        xmin=xmin,
        xmax=xmax,
        ymin=ymin,
        ymax=ymax,
        s_ref=s_ref,
        area=area,
        pad_ratio=float(pad_ratio),
    )


def extract_face_rings(
    data: dict[str, Any],
    node_idx: dict[Any, int] | None = None,
) -> list[np.ndarray | None]:
    """Extract cleaned vertex-index rings for all hyperedges with >= 3 distinct nodes."""
    nodes = data.get("nodes", ())
    edges = data.get("hyperedges", ())
    if node_idx is None:
        node_idx = {n["id"]: i for i, n in enumerate(nodes)}
    rings: list[np.ndarray | None] = [None] * len(edges)
    for e_idx, edge in enumerate(edges):
        raw = [node_idx[nid] for nid in edge.get("nodes", ()) if nid in node_idx]
        if len(set(raw)) < 3:
            continue
        ring = [nid for nid, _ in groupby(raw)]
        if ring and ring[-1] == ring[0]:
            ring.pop()
        if len(ring) < 3 or len(set(ring)) < 3:
            continue
        rings[e_idx] = np.asarray(ring, dtype=np.int64)
    return rings


def _compute_knn_preservation(ref_xy: np.ndarray, cur_xy: np.ndarray, k_nn: int) -> tuple[int, float]:
    n_nodes = len(ref_xy)
    eff_k = min(int(k_nn), max(0, n_nodes - 1))
    if eff_k < 1 or n_nodes < 2:
        return 0, 1.0
    _, ref_nbrs = cKDTree(ref_xy).query(ref_xy, k=eff_k + 1)
    _, cur_nbrs = cKDTree(cur_xy).query(cur_xy, k=eff_k + 1)
    if ref_nbrs.ndim == 1:
        ref_nbrs = ref_nbrs[:, None]
        cur_nbrs = cur_nbrs[:, None]
    overlap_sum = 0.0
    for i in range(n_nodes):
        r_set = set([int(j) for j in ref_nbrs[i] if int(j) != i][:eff_k])
        c_set = set([int(j) for j in cur_nbrs[i] if int(j) != i][:eff_k])
        overlap_sum += len(r_set & c_set) / float(eff_k)
    return eff_k, float(overlap_sum / n_nodes)


def evaluate_triple_fairness(
    ref_data: dict[str, Any],
    cur_data: dict[str, Any],
    *,
    mode: str = "bounded",
    tau: float | None = None,
    k_ref: int | None = None,
    delta_vis: float | None = None,
    pad_ratio: float = DEFAULT_PAD_RATIO,
    k_nn: int = 10,
    require_z_spacing: bool = False,
    bounded_area_bounds: tuple[float, float] = DEFAULT_BOUNDED_AREA_BOUNDS,
    bounded_total_area_min: float = DEFAULT_BOUNDED_TOTAL_AREA_MIN,
    bounded_median_area_min: float = DEFAULT_BOUNDED_MEDIAN_AREA_MIN,
    free_radius_rel_floor: float = DEFAULT_FREE_RADIUS_REL_FLOOR,
    free_radius_cap_mult: float = DEFAULT_FREE_RADIUS_CAP_MULT,
    free_radius_abs_ratio: float = DEFAULT_FREE_RADIUS_ABS_RATIO,
    free_median_area_min: float = DEFAULT_FREE_MEDIAN_AREA_MIN,
    free_area_max: float = DEFAULT_FREE_AREA_MAX,
    free_mean_reg_max_mult: float = DEFAULT_FREE_MEAN_REG_MAX_MULT,
    max_span_ratio: float = DEFAULT_MAX_SPAN_RATIO,
    min_dist_rel_floor: float = DEFAULT_MIN_DIST_REL_FLOOR,
    min_dist_abs_ratio: float = DEFAULT_MIN_DIST_ABS_RATIO,
) -> dict[str, Any]:
    """Audit all three fairness invariants (§2.1) for Bounded or Free Co-Unfolding.

    Invariant 1 (No-Zoom-Cheating):
      - All vertices inside padded canvas D_pad (pad_ratio * S_ref).
      - Current XY span / S_ref <= max_span_ratio (default 1.10).
      - In Bounded mode (finite tau): max ||p_v - p_v^(0)||_2 / S_ref <= tau.

    Invariant 2 (No-Shrink-Cheating & Topology Safety):
      - All node IDs, hyperedge incidence, and polygon boundary orders preserved.
      - Every initially simple valid face remains strictly simple (`is_valid`),
        positive-area, and orientation-preserving; initially invalid/degenerate
        faces' vertices remain strictly frozen.
      - Moved vertices obey minimum inter-vertex distance floor.
      - Bounded mode: individual area ratio in [0.55, 1.55], total area ratio >= 0.85,
        median area ratio >= 0.85.
      - Free mode: equivalent radius r_i = sqrt(A_i/pi) >= min(r_i^(0), max(r_min_abs,
        0.50 * r_i^cap)) where r_i^cap = min(r_i^(0), 2.0 * med(r^(0))),
        median area ratio >= 0.75, individual max area ratio <= 1.65,
        and mean regularity ratio <= 1.10 * initial mean regularity ratio.

    Invariant 3 (No-Z-Stretch-Cheating):
      - Dataset-fixed step delta_vis(K_ref) = canonical_z_step(K_ref). If `cur_data`
        carries `z_spacing`, its `z_step_ratio` (and optional `k_ref`) must match.
    """
    if mode not in ("bounded", "free"):
        raise ValueError(f"mode must be 'bounded' or 'free', got {mode!r}")

    ref_nodes = ref_data.get("nodes", ())
    cur_nodes = cur_data.get("nodes", ())
    if len(ref_nodes) != len(cur_nodes):
        raise ValueError(f"Node count mismatch: ref={len(ref_nodes)} vs cur={len(cur_nodes)}.")

    ref_ids = [n["id"] for n in ref_nodes]
    cur_map = {n["id"]: (float(n["x"]), float(n["y"])) for n in cur_nodes}
    if len(cur_map) != len(ref_ids) or any(nid not in cur_map for nid in ref_ids):
        raise ValueError("Node ID sets do not match between reference and candidate layouts.")

    ref_edges = ref_data.get("hyperedges", ())
    cur_edges = cur_data.get("hyperedges", ())
    if len(ref_edges) != len(cur_edges):
        raise ValueError(f"Hyperedge count mismatch: ref={len(ref_edges)} vs cur={len(cur_edges)}.")

    incidence_preserved = True
    boundary_order_preserved = True
    for re_item, ce_item in zip(ref_edges, cur_edges, strict=True):
        if re_item.get("id") != ce_item.get("id"):
            incidence_preserved = False
            boundary_order_preserved = False
            break
        if list(re_item.get("nodes", ())) != list(ce_item.get("nodes", ())):
            boundary_order_preserved = False
            if set(re_item.get("nodes", ())) != set(ce_item.get("nodes", ())):
                incidence_preserved = False

    n_nodes = len(ref_ids)
    ref_xy = (
        np.asarray([(float(n["x"]), float(n["y"])) for n in ref_nodes], dtype=np.float64)
        if n_nodes
        else np.zeros((0, 2), dtype=np.float64)
    )
    cur_xy = (
        np.asarray([cur_map[nid] for nid in ref_ids], dtype=np.float64)
        if n_nodes
        else np.zeros((0, 2), dtype=np.float64)
    )
    if n_nodes and not np.all(np.isfinite(cur_xy)):
        raise ValueError("Candidate layout contains non-finite XY coordinates.")

    canvas = compute_padded_canvas(ref_xy, pad_ratio=pad_ratio)
    s_ref = canvas.s_ref

    # --- Invariant 1: Fixed canvas containment, span ratio, and (Bounded) tau ball ---
    tol_canvas = 1e-9 * s_ref
    if n_nodes:
        in_canvas = (
            (cur_xy[:, 0] >= canvas.xmin - tol_canvas)
            & (cur_xy[:, 0] <= canvas.xmax + tol_canvas)
            & (cur_xy[:, 1] >= canvas.ymin - tol_canvas)
            & (cur_xy[:, 1] <= canvas.ymax + tol_canvas)
        )
        canvas_violation_count = int(np.count_nonzero(~in_canvas))
        cur_span = float(max(np.ptp(cur_xy, axis=0))) if n_nodes >= 2 else 0.0
        span_ratio = float(cur_span / s_ref) if n_nodes >= 2 else 1.0
        disp = np.linalg.norm(cur_xy - ref_xy, axis=1)
        disp_norm = disp / s_ref
        moved_mask = disp_norm > 1e-9
        moved_count = int(np.count_nonzero(moved_mask))
        max_disp = float(disp_norm.max())
        rms_disp = float(math.sqrt(float(np.mean(disp_norm * disp_norm))))
        mean_disp = float(disp_norm.mean())
        p95_disp = float(np.percentile(disp_norm, 95))
    else:
        canvas_violation_count = 0
        span_ratio = 1.0
        disp_norm = np.zeros(0, dtype=np.float64)
        moved_mask = np.zeros(0, dtype=bool)
        moved_count = 0
        max_disp = 0.0
        rms_disp = 0.0
        mean_disp = 0.0
        p95_disp = 0.0

    span_ratio_ok = bool(span_ratio <= float(max_span_ratio) + 1e-9)
    eff_tau: float | None = None
    if mode == "bounded" and tau is not None and math.isfinite(float(tau)):
        eff_tau = float(tau)
        tau_ok = bool(max_disp <= eff_tau + 1e-9)
    else:
        tau_ok = True
    invariant1_passed = bool(canvas_violation_count == 0 and span_ratio_ok and tau_ok)

    # --- Mental map k-NN & minimum node distance guard ---
    eff_k, knn_pres = _compute_knn_preservation(ref_xy, cur_xy, k_nn)
    min_dist_violations = 0
    if n_nodes >= 2 and moved_count > 0:
        ref_dmin = cKDTree(ref_xy).query(ref_xy, k=2)[0][:, 1]
        cur_dmin = cKDTree(cur_xy).query(cur_xy, k=2)[0][:, 1]
        abs_floor = float(min_dist_abs_ratio) * s_ref
        for idx in np.flatnonzero(moved_mask).tolist():
            if ref_dmin[idx] < abs_floor:
                floor_v = float(min_dist_rel_floor) * float(ref_dmin[idx])
            else:
                floor_v = max(abs_floor, float(min_dist_rel_floor) * float(ref_dmin[idx]))
            if cur_dmin[idx] + 1e-12 < floor_v:
                min_dist_violations += 1

    # --- Invariant 2: Face-level simplicity, orientation, area/readability & regularity ---
    node_idx_map = {nid: i for i, nid in enumerate(ref_ids)}
    rings = extract_face_rings(ref_data, node_idx_map)
    min_valid_area = 1e-12 * (s_ref * s_ref)

    valid_ref_indices: list[int] = []
    ref_areas: list[float] = []
    ref_sareas: list[float] = []
    ref_regs: list[float] = []
    ref_hulls: list[float] = []
    init_invalid_faces = 0
    frozen_invalid_nodes: set[int] = set()

    for e_idx, ring in enumerate(rings):
        if ring is None:
            continue
        r_ok, _, r_sarea, r_area, r_reg, r_hull = polygon_shape_descriptors(ref_xy[ring])
        if not r_ok or r_area <= min_valid_area:
            init_invalid_faces += 1
            frozen_invalid_nodes.update(int(v) for v in ring.tolist())
            continue
        valid_ref_indices.append(e_idx)
        ref_areas.append(r_area)
        ref_sareas.append(r_sarea)
        ref_regs.append(r_reg)
        ref_hulls.append(r_hull)

    frozen_invalid_moved = sum(1 for v in frozen_invalid_nodes if disp_norm[v] > 1e-9)

    ref_areas_arr = np.asarray(ref_areas, dtype=np.float64)
    ref_radii_arr = np.sqrt(ref_areas_arr / math.pi) if len(ref_areas_arr) else np.zeros(0, dtype=np.float64)
    med_ref_radius = float(np.median(ref_radii_arr)) if len(ref_radii_arr) else 0.0
    r_min_abs = float(free_radius_abs_ratio) * s_ref

    self_inter_count = 0
    orient_flip_count = 0
    area_bound_violations = 0
    area_max_violations = 0
    radius_floor_violations = 0
    cur_areas: list[float] = []
    area_ratios: list[float] = []
    equiv_radius_ratios: list[float] = []
    cur_regs: list[float] = []
    cur_hulls: list[float] = []
    hull_inc_max = 0.0

    b_lo, b_hi = float(bounded_area_bounds[0]), float(bounded_area_bounds[1])

    for pos, e_idx in enumerate(valid_ref_indices):
        ring = rings[e_idx]
        assert ring is not None
        r_area = ref_areas[pos]
        r_sarea = ref_sareas[pos]
        r_reg = ref_regs[pos]
        r_hull = ref_hulls[pos]
        r_rad = float(ref_radii_arr[pos])

        c_ok, _, c_sarea, c_area, c_reg, c_hull = polygon_shape_descriptors(cur_xy[ring])
        if not c_ok or c_area <= min_valid_area:
            self_inter_count += 1
            cur_areas.append(0.0)
            area_ratios.append(0.0)
            equiv_radius_ratios.append(0.0)
            cur_regs.append(r_reg * 2.0)
            cur_hulls.append(1.0)
            if mode == "bounded":
                area_bound_violations += 1
            else:
                radius_floor_violations += 1
            continue

        if (r_sarea > 0.0 and c_sarea <= 0.0) or (r_sarea < 0.0 and c_sarea >= 0.0):
            orient_flip_count += 1

        cur_areas.append(c_area)
        a_ratio = c_area / r_area
        area_ratios.append(a_ratio)
        cur_regs.append(c_reg)
        cur_hulls.append(c_hull)
        h_inc = c_hull - r_hull
        if h_inc > hull_inc_max:
            hull_inc_max = h_inc

        c_rad = math.sqrt(c_area / math.pi)
        r_cap = min(r_rad, float(free_radius_cap_mult) * med_ref_radius)
        # Ensure identity layout always satisfies its own radius floor even if an initial face is tiny.
        r_floor = min(r_rad, max(r_min_abs, float(free_radius_rel_floor) * r_cap))
        equiv_radius_ratios.append(c_rad / max(r_cap, 1e-18))

        if mode == "bounded":
            if a_ratio < b_lo - 1e-9 or a_ratio > b_hi + 1e-9:
                area_bound_violations += 1
        else:
            if c_rad + 1e-12 < r_floor:
                radius_floor_violations += 1
            if a_ratio > float(free_area_max) + 1e-9:
                area_max_violations += 1

    total_area_before = float(sum(ref_areas))
    total_area_after = float(sum(cur_areas))
    total_area_ratio = (total_area_after / total_area_before) if total_area_before > 0.0 else 1.0
    med_area_before = float(np.median(ref_areas)) if ref_areas else 0.0
    med_area_after = float(np.median(cur_areas)) if cur_areas else 0.0
    median_area_ratio = (med_area_after / med_area_before) if med_area_before > 0.0 else 1.0

    k_pack_before = int(math.ceil(total_area_before / canvas.area)) if total_area_before > 0.0 else 0
    k_pack_after = int(math.ceil(total_area_after / canvas.area)) if total_area_after > 0.0 else 0

    reg_before_mean = float(np.mean(ref_regs)) if ref_regs else 1.0
    reg_after_mean = float(np.mean(cur_regs)) if cur_regs else 1.0
    hull_before_mean = float(np.mean(ref_hulls)) if ref_hulls else 0.0
    hull_after_mean = float(np.mean(cur_hulls)) if cur_hulls else 0.0

    if mode == "bounded":
        total_area_ratio_ok = bool(total_area_ratio >= float(bounded_total_area_min) - 1e-9)
        median_area_ratio_ok = bool(median_area_ratio >= float(bounded_median_area_min) - 1e-9)
        regularity_mean_ok = True  # Bounded relies on area bounds + zero flips/self-intersections
        mode_area_ok = bool(
            area_bound_violations == 0 and total_area_ratio_ok and median_area_ratio_ok
        )
    else:
        total_area_ratio_ok = True  # Disclosed in table; Free protects median area + per-face radius floor
        median_area_ratio_ok = bool(median_area_ratio >= float(free_median_area_min) - 1e-9)
        regularity_mean_ok = bool(reg_after_mean <= reg_before_mean * float(free_mean_reg_max_mult) + 1e-9)
        mode_area_ok = bool(
            radius_floor_violations == 0
            and area_max_violations == 0
            and median_area_ratio_ok
            and regularity_mean_ok
        )

    invariant2_passed = bool(
        incidence_preserved
        and boundary_order_preserved
        and frozen_invalid_moved == 0
        and self_inter_count == 0
        and orient_flip_count == 0
        and min_dist_violations == 0
        and mode_area_ok
    )

    # --- Invariant 3: Fixed-Step WYSIWYG canonical_z_step(K_ref) ---
    expected_k_ref = k_ref
    if expected_k_ref is None and delta_vis is None:
        ref_ov = extract_overlaps_strtree(ref_data)
        ref_prob = prepare_problem(ref_data, reg=REG_EPS, overlaps=ref_ov)
        expected_k_ref = int(initial_coloring(ref_prob, "dsatur").max()) + 1 if ref_prob.n > 0 else 1
    expected_delta = float(delta_vis) if delta_vis is not None else canonical_z_step(int(expected_k_ref or 1))

    z_spacing_raw = cur_data.get("z_spacing")
    z_spacing_present = isinstance(z_spacing_raw, dict) and ("z_step_ratio" in z_spacing_raw)
    observed_delta: float | None = None
    observed_k_ref: int | None = None
    if z_spacing_present:
        raw_step = z_spacing_raw.get("z_step_ratio")
        if isinstance(raw_step, (int, float)) and math.isfinite(float(raw_step)):
            observed_delta = float(raw_step)
        raw_k = z_spacing_raw.get("k_ref")
        if isinstance(raw_k, int):
            observed_k_ref = int(raw_k)
        delta_ok = observed_delta is not None and abs(observed_delta - expected_delta) <= 1e-9
        k_ok = (expected_k_ref is None) or (observed_k_ref is None) or (observed_k_ref == int(expected_k_ref))
        invariant3_passed = bool(delta_ok and k_ok)
    else:
        invariant3_passed = not bool(require_z_spacing)

    failure_reasons: list[str] = []
    if canvas_violation_count > 0:
        failure_reasons.append(f"canvas_out_of_bounds({canvas_violation_count})")
    if not span_ratio_ok:
        failure_reasons.append(f"span_ratio_exceeded({span_ratio:.4f}>{max_span_ratio:.4f})")
    if not tau_ok:
        failure_reasons.append(f"tau_exceeded({max_disp:.6f}>{eff_tau})")
    if not incidence_preserved or not boundary_order_preserved:
        failure_reasons.append("topology_or_boundary_order_changed")
    if frozen_invalid_moved > 0:
        failure_reasons.append(f"frozen_invalid_face_moved({frozen_invalid_moved})")
    if self_inter_count > 0:
        failure_reasons.append(f"self_intersection({self_inter_count})")
    if orient_flip_count > 0:
        failure_reasons.append(f"orientation_flip({orient_flip_count})")
    if min_dist_violations > 0:
        failure_reasons.append(f"min_node_distance({min_dist_violations})")
    if mode == "bounded":
        if area_bound_violations > 0:
            failure_reasons.append(f"bounded_area_bounds({area_bound_violations})")
        if not total_area_ratio_ok:
            failure_reasons.append(f"bounded_total_area_ratio({total_area_ratio:.4f}<{bounded_total_area_min})")
        if not median_area_ratio_ok:
            failure_reasons.append(f"bounded_median_area_ratio({median_area_ratio:.4f}<{bounded_median_area_min})")
    else:
        if radius_floor_violations > 0:
            failure_reasons.append(f"free_radius_floor({radius_floor_violations})")
        if area_max_violations > 0:
            failure_reasons.append(f"free_area_max({area_max_violations})")
        if not median_area_ratio_ok:
            failure_reasons.append(f"free_median_area_ratio({median_area_ratio:.4f}<{free_median_area_min})")
        if not regularity_mean_ok:
            failure_reasons.append(
                f"free_mean_regularity({reg_after_mean:.4f}>{reg_before_mean * free_mean_reg_max_mult:.4f})"
            )
    if not invariant3_passed:
        failure_reasons.append(f"z_step_mismatch(observed={observed_delta},expected={expected_delta:.6f})")

    triple_passed = bool(invariant1_passed and invariant2_passed and invariant3_passed)

    return {
        "mode": mode,
        "triple_fairness_passed": triple_passed,
        "invariant1_passed": invariant1_passed,
        "invariant2_passed": invariant2_passed,
        "invariant3_passed": invariant3_passed,
        "failure_reasons": failure_reasons,
        # Invariant 1 telemetry
        "s_ref": float(s_ref),
        "canvas_box": canvas.to_dict(),
        "canvas_area": float(canvas.area),
        "canvas_violation_count": int(canvas_violation_count),
        "span_ratio": float(span_ratio),
        "span_ratio_ok": span_ratio_ok,
        "tau_limit": eff_tau,
        "tau_satisfied": tau_ok,
        # Invariant 2 telemetry
        "incidence_preserved": incidence_preserved,
        "boundary_order_preserved": boundary_order_preserved,
        "valid_ref_face_count": len(valid_ref_indices),
        "initial_invalid_or_degenerate_face_count": int(init_invalid_faces),
        "frozen_invalid_face_moved_count": int(frozen_invalid_moved),
        "self_intersection_count": int(self_inter_count),
        "orientation_flip_count": int(orient_flip_count),
        "min_node_distance_violations": int(min_dist_violations),
        "area_bound_violation_count": int(area_bound_violations),
        "area_max_violation_count": int(area_max_violations),
        "radius_floor_violation_count": int(radius_floor_violations),
        "total_area_before": float(total_area_before),
        "total_area_after": float(total_area_after),
        "total_area_ratio": float(total_area_ratio),
        "total_area_ratio_ok": total_area_ratio_ok,
        "median_area_ratio": float(median_area_ratio),
        "median_area_ratio_ok": median_area_ratio_ok,
        "area_ratio_min": float(min(area_ratios)) if area_ratios else 1.0,
        "area_ratio_max": float(max(area_ratios)) if area_ratios else 1.0,
        "min_equiv_radius_ratio": float(min(equiv_radius_ratios)) if equiv_radius_ratios else 1.0,
        "k_pack_before": int(k_pack_before),
        "k_pack_after": int(k_pack_after),
        "regularity_ratio_before_mean": float(reg_before_mean),
        "regularity_ratio_after_mean": float(reg_after_mean),
        "regularity_mean_ok": regularity_mean_ok,
        "hull_deficit_before_mean": float(hull_before_mean),
        "hull_deficit_after_mean": float(hull_after_mean),
        "hull_deficit_max_increase": float(hull_inc_max),
        # Invariant 3 telemetry
        "expected_k_ref": None if expected_k_ref is None else int(expected_k_ref),
        "expected_delta_vis": float(expected_delta),
        "observed_delta_vis": observed_delta,
        "z_spacing_present": z_spacing_present,
        # Mental map telemetry
        "max_disp_norm": float(max_disp),
        "rms_disp_norm": float(rms_disp),
        "mean_disp_norm": float(mean_disp),
        "p95_disp_norm": float(p95_disp),
        "moved_node_count": int(moved_count),
        "moved_node_ratio": float(moved_count / n_nodes) if n_nodes else 0.0,
        "knn_k": int(eff_k),
        "knn_preservation": float(knn_pres),
    }


def _smooth_grid_2d(grid: np.ndarray, passes: int = 2) -> np.ndarray:
    """Apply separable 3x3 Gaussian-like smoothing [0.25, 0.5, 0.25] with edge replication."""
    out = np.asarray(grid, dtype=np.float64).copy()
    if out.ndim != 2 or out.shape[0] < 2 or out.shape[1] < 2:
        return out
    for _ in range(max(0, int(passes))):
        padded_y = np.pad(out, ((1, 1), (0, 0)), mode="edge")
        out = 0.25 * padded_y[:-2, :] + 0.50 * padded_y[1:-1, :] + 0.25 * padded_y[2:, :]
        padded_x = np.pad(out, ((0, 0), (1, 1)), mode="edge")
        out = 0.25 * padded_x[:, :-2] + 0.50 * padded_x[:, 1:-1] + 0.25 * padded_x[:, 2:]
    return out


def compute_density_grid(
    polys: Sequence[Polygon | None],
    face_pressure: np.ndarray,
    canvas: CanvasBox,
    *,
    grid_size: int = 16,
    smooth_passes: int = 2,
) -> dict[str, Any]:
    """Compute a G x G pressure-weighted spatial density grid and void cell list on D_pad."""
    g = max(4, int(grid_size))
    grid = np.zeros((g, g), dtype=np.float64)
    w_box = max(canvas.width, 1e-12)
    h_box = max(canvas.height, 1e-12)
    dx = w_box / g
    dy = h_box / g
    cell_area = max(dx * dy, 1e-18)

    for e_idx, poly in enumerate(polys):
        if poly is None or poly.is_empty:
            continue
        bx0, by0, bx1, by1 = poly.bounds
        ix0 = max(0, min(g - 1, int(math.floor((bx0 - canvas.xmin) / dx))))
        ix1 = max(0, min(g - 1, int(math.floor((bx1 - canvas.xmin) / dx))))
        iy0 = max(0, min(g - 1, int(math.floor((by0 - canvas.ymin) / dy))))
        iy1 = max(0, min(g - 1, int(math.floor((by1 - canvas.ymin) / dy))))
        n_cells = max(1, (ix1 - ix0 + 1) * (iy1 - iy0 + 1))
        weight = (1.0 + 2.0 * float(face_pressure[e_idx])) * float(poly.area) / (n_cells * cell_area)
        grid[iy0 : iy1 + 1, ix0 : ix1 + 1] += weight

    smooth = _smooth_grid_2d(grid, passes=smooth_passes)
    max_s = float(smooth.max())
    norm_smooth = (smooth / max_s) if max_s > 1e-12 else smooth.copy()

    xs = canvas.xmin + (np.arange(g, dtype=np.float64) + 0.5) * dx
    ys = canvas.ymin + (np.arange(g, dtype=np.float64) + 0.5) * dy
    flat_vals = norm_smooth.ravel()
    thresh = float(np.percentile(flat_vals, 45)) if len(flat_vals) else 0.0
    void_cells: list[dict[str, Any]] = []
    empty_threshold = 0.05
    empty_count = 0
    for iy in range(g):
        for ix in range(g):
            val = float(norm_smooth[iy, ix])
            if val <= empty_threshold:
                empty_count += 1
            if val <= max(thresh, empty_threshold):
                void_cells.append({
                    "ix": ix,
                    "iy": iy,
                    "x": float(xs[ix]),
                    "y": float(ys[iy]),
                    "density": val,
                    "raw_density": float(grid[iy, ix]),
                })
    void_cells.sort(key=lambda item: (item["density"], item["raw_density"], item["ix"], item["iy"]))
    return {
        "grid_size": g,
        "rho_grid": grid,
        "rho_smooth": norm_smooth,
        "cell_centers_x": xs,
        "cell_centers_y": ys,
        "dx": float(dx),
        "dy": float(dy),
        "empty_cell_ratio": float(empty_count / (g * g)),
        "void_cells": void_cells,
    }


def _extract_canopy_pairs_fast(
    polys: Sequence[Polygon | None],
    valid_face_ids: Sequence[int],
    edge_node_sets: Sequence[frozenset[int]],
    layers: np.ndarray,
    ref_xy: np.ndarray,
    delta_vis: float,
    *,
    canopy_mu: float = 0.5,
    max_pairs: int = 256,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Extract top residual 4-azimuth oblique canopy pairs (u_upper, v_lower, weight)."""
    if len(valid_face_ids) < 2 or len(ref_xy) == 0:
        empty_i = np.zeros(0, dtype=np.int32)
        empty_f = np.zeros(0, dtype=np.float64)
        return empty_i, empty_i, empty_f

    span = float(max(np.ptp(ref_xy, axis=0))) if len(ref_xy) >= 2 else 1.0
    if span <= 0.0:
        span = 1.0
    center = (ref_xy.max(axis=0) + ref_xy.min(axis=0)) / 2.0
    inv_s = 1.0 / span
    cx, cy = float(center[0]), float(center[1])
    norm_polys = [
        affine_transform(polys[e], [inv_s, 0.0, 0.0, inv_s, -cx * inv_s, -cy * inv_s])
        for e in valid_face_ids
    ]
    face_layers = np.array([int(layers[e]) for e in valid_face_ids], dtype=np.int64)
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

    scored: list[tuple[float, int, int]] = []
    n_az = float(len(PROJ_AZIMUTHS))
    for (u_pos, v_pos), area_sum in pair_inter.items():
        u_eid = valid_face_ids[u_pos]
        v_eid = valid_face_ids[v_pos]
        shared = len(edge_node_sets[u_eid] & edge_node_sets[v_eid])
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
            coeff = float(canopy_mu) * kappa
        cost = coeff * rho
        if cost > 0.05:
            scored.append((float(cost), int(u_eid), int(v_eid)))

    scored.sort(key=lambda item: (-item[0], item[1], item[2]))
    chosen = scored[: max(0, int(max_pairs))]
    if not chosen:
        empty_i = np.zeros(0, dtype=np.int32)
        empty_f = np.zeros(0, dtype=np.float64)
        return empty_i, empty_i, empty_f
    can_u = np.array([item[1] for item in chosen], dtype=np.int32)
    can_v = np.array([item[2] for item in chosen], dtype=np.int32)
    can_w = np.array([item[0] for item in chosen], dtype=np.float64)
    return can_u, can_v, can_w


def compute_layer_pressure_diagnostics(
    data: dict[str, Any],
    layers: Sequence[int] | np.ndarray | None = None,
    *,
    delta_vis: float | None = None,
    canvas: CanvasBox | None = None,
    pad_ratio: float = DEFAULT_PAD_RATIO,
    max_cliques: int = 128,
    clique_slack: int = 2,
    beta: tuple[float, float, float] = (0.50, 0.30, 0.20),
    gamma_clq: float = 6.0,
    gamma_pi: float = 3.0,
    eta_sh: float = 0.15,
    pair_margin_ratio: float = 0.008,
    grid_size: int = 16,
    bbox_expand_ratio: float = 0.06,
    max_active_pairs: int = 40000,
    max_canopy_pairs: int = 256,
    compute_exact_visibility: bool = True,
    seed: int = 0,
) -> dict[str, Any]:
    """Compute Z-driven face layer pressure, sparse active pairs, canopy pairs, and density grid (§2.2(a))."""
    nodes = data.get("nodes", ())
    edges = data.get("hyperedges", ())
    n_nodes = len(nodes)
    n_edges = len(edges)
    node_idx = {n["id"]: i for i, n in enumerate(nodes)}
    xy = (
        np.asarray([(float(n["x"]), float(n["y"])) for n in nodes], dtype=np.float64)
        if n_nodes
        else np.zeros((0, 2), dtype=np.float64)
    )
    eff_canvas = canvas or compute_padded_canvas(xy, pad_ratio=pad_ratio)
    s_ref = eff_canvas.s_ref
    min_valid_area = 1e-12 * (s_ref * s_ref)

    rings = extract_face_rings(data, node_idx)
    edge_node_sets: list[frozenset[int]] = [
        frozenset(node_idx[nid] for nid in edge.get("nodes", ()) if nid in node_idx)
        for edge in edges
    ]
    polys: list[Polygon | None] = [None] * n_edges
    valid_face_ids: list[int] = []
    for e_idx, ring in enumerate(rings):
        if ring is None:
            continue
        ok, poly, _, area, _, _ = polygon_shape_descriptors(xy[ring])
        if ok and poly is not None and area > min_valid_area:
            polys[e_idx] = poly
            valid_face_ids.append(e_idx)

    overlaps = extract_overlaps_strtree(data)
    problem = prepare_problem(data, reg=REG_EPS, overlaps=overlaps)

    if layers is None:
        if all("layer" in e for e in edges) and n_edges > 0:
            eff_layers = np.array([int(e["layer"]) for e in edges], dtype=np.int64)
        elif problem.n > 0:
            eff_layers = initial_coloring(problem, "dsatur")
        else:
            eff_layers = np.zeros(0, dtype=np.int64)
    else:
        eff_layers = np.asarray(layers, dtype=np.int64)

    k_used = int(len(np.unique(eff_layers))) if len(eff_layers) else 0
    eff_delta = float(delta_vis) if delta_vis is not None else canonical_z_step(max(1, k_used))

    omega, near_max_cliques = extract_bounded_near_max_cliques(
        problem,
        layers=eff_layers if len(eff_layers) == n_edges else None,
        max_cliques=max_cliques,
        slack=clique_slack,
        seed=seed,
    )

    # 1) Face layer pressure pi_i in [0, 1] (§2.2(a)).
    clq_hits = np.zeros(n_edges, dtype=np.float64)
    clq_pairs: set[tuple[int, int]] = set()
    for q in near_max_cliques:
        for e in q:
            clq_hits[e] += 1.0
        m = len(q)
        for i_pos in range(m):
            ea = q[i_pos]
            for j_pos in range(i_pos + 1, m):
                eb = q[j_pos]
                clq_pairs.add((ea, eb) if ea < eb else (eb, ea))
    clq_norm = clq_hits / float(max(1, len(near_max_cliques)))

    deg_c = np.array([len(problem.adjacency[e]) for e in range(n_edges)], dtype=np.float64) if n_edges else np.zeros(0)
    max_deg = float(deg_c.max()) if n_edges else 0.0
    deg_norm = (deg_c / max_deg) if max_deg > 0.0 else np.zeros(n_edges, dtype=np.float64)

    face_vis = np.ones(n_edges, dtype=np.float64)
    if compute_exact_visibility and len(valid_face_ids) > 0 and len(eff_layers) == n_edges:
        vis_res = evaluate_visibility(
            data,
            layers=eff_layers,
            z_step_ratio=eff_delta,
            overlaps=overlaps,
            include_per_face=True,
        )
        for eid, v_mean in zip(
            vis_res.get("per_face_edge_indices", ()),
            vis_res.get("per_face_visibility_mean", ()),
            strict=True,
        ):
            face_vis[int(eid)] = float(v_mean)
    elif max_deg > 0.0:
        face_vis = 1.0 - 0.5 * deg_norm

    b1, b2, b3 = float(beta[0]), float(beta[1]), float(beta[2])
    b_sum = max(1e-12, b1 + b2 + b3)
    face_pressure = np.clip(
        (b1 * clq_norm + b2 * deg_norm + b3 * (1.0 - face_vis)) / b_sum,
        0.0,
        1.0,
    )

    # 2) Dynamic sparse active pairs N_act via STRtree expanded bounding boxes.
    overlap_set: set[tuple[int, int]] = {(min(a, b), max(a, b)) for a, b in overlaps}
    candidate_pairs: set[tuple[int, int]] = set(overlap_set) | set(clq_pairs)
    if len(valid_face_ids) >= 2:
        expand = float(bbox_expand_ratio) * s_ref
        exp_boxes = []
        for e_idx in valid_face_ids:
            poly = polys[e_idx]
            assert poly is not None
            bx0, by0, bx1, by1 = poly.bounds
            exp_boxes.append(shapely_box(bx0 - expand, by0 - expand, bx1 + expand, by1 + expand))
        left, right = STRtree(exp_boxes).query(exp_boxes, predicate="intersects")
        keep = left < right
        for l_pos, r_pos in zip(left[keep].tolist(), right[keep].tolist(), strict=True):
            ea = valid_face_ids[l_pos]
            eb = valid_face_ids[r_pos]
            candidate_pairs.add((ea, eb) if ea < eb else (eb, ea))

    valid_set = set(valid_face_ids)
    scored_active: list[tuple[int, float, int, int, float]] = []
    margin_abs = float(pair_margin_ratio) * s_ref
    for ea, eb in candidate_pairs:
        if ea not in valid_set or eb not in valid_set or ea == eb:
            continue
        shared = len(edge_node_sets[ea] & edge_node_sets[eb])
        if shared >= 3:
            continue
        pi_sum = float(face_pressure[ea] + face_pressure[eb])
        if shared == 0:
            in_clq = 1.0 if (ea, eb) in clq_pairs else 0.0
            w_pres = 1.0 + float(gamma_clq) * in_clq + float(gamma_pi) * pi_sum
            m_ab = margin_abs
        else:
            w_pres = float(eta_sh) * pi_sum
            m_ab = 0.0
            if w_pres <= 1e-9:
                continue
        is_ov = 1 if (ea, eb) in overlap_set else 0
        scored_active.append((is_ov, float(w_pres), int(ea), int(eb), float(m_ab)))

    scored_active.sort(key=lambda item: (-item[0], -item[1], item[2], item[3]))
    if len(scored_active) > int(max_active_pairs):
        scored_active = scored_active[: int(max_active_pairs)]

    if scored_active:
        pair_a = np.array([item[2] for item in scored_active], dtype=np.int32)
        pair_b = np.array([item[3] for item in scored_active], dtype=np.int32)
        pair_weight = np.array([item[1] for item in scored_active], dtype=np.float64)
        pair_margin = np.array([item[4] for item in scored_active], dtype=np.float64)
    else:
        pair_a = np.zeros(0, dtype=np.int32)
        pair_b = np.zeros(0, dtype=np.int32)
        pair_weight = np.zeros(0, dtype=np.float64)
        pair_margin = np.zeros(0, dtype=np.float64)

    # 3) Residual oblique canopy pairs E_can(z).
    if len(eff_layers) == n_edges and len(valid_face_ids) >= 2:
        can_u, can_v, can_weight = _extract_canopy_pairs_fast(
            polys,
            valid_face_ids,
            edge_node_sets,
            eff_layers,
            xy,
            eff_delta,
            max_pairs=max_canopy_pairs,
        )
    else:
        can_u = np.zeros(0, dtype=np.int32)
        can_v = np.zeros(0, dtype=np.int32)
        can_weight = np.zeros(0, dtype=np.float64)

    # 4) G x G density grid & void cells.
    grid_info = compute_density_grid(polys, face_pressure, eff_canvas, grid_size=grid_size)

    return {
        "canvas": eff_canvas,
        "omega": int(omega),
        "near_max_cliques": near_max_cliques,
        "overlaps": overlaps,
        "face_pressure": face_pressure,
        "face_visibility": face_vis,
        "valid_face_ids": valid_face_ids,
        "pair_a": pair_a,
        "pair_b": pair_b,
        "pair_weight": pair_weight,
        "pair_margin": pair_margin,
        "can_u": can_u,
        "can_v": can_v,
        "can_weight": can_weight,
        "delta_vis": float(eff_delta),
        "layers": eff_layers,
        "grid_size": grid_info["grid_size"],
        "rho_grid": grid_info["rho_grid"],
        "rho_smooth": grid_info["rho_smooth"],
        "cell_centers_x": grid_info["cell_centers_x"],
        "cell_centers_y": grid_info["cell_centers_y"],
        "empty_cell_ratio": grid_info["empty_cell_ratio"],
        "void_cells": grid_info["void_cells"],
    }


def _shared_vertex_components(edge_node_sets: Sequence[frozenset[int]], valid_mask: Sequence[bool]) -> list[list[int]]:
    """Connected components of the shared-vertex hyperedge graph G_sh (W_ij >= 1)."""
    n_edges = len(edge_node_sets)
    node_to_edges: dict[int, list[int]] = {}
    for e_idx in range(n_edges):
        if not valid_mask[e_idx]:
            continue
        for v in edge_node_sets[e_idx]:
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
    comps: list[list[int]] = []
    for start in range(n_edges):
        if not valid_mask[start] or visited[start]:
            continue
        q = deque([start])
        visited[start] = True
        comp: list[int] = []
        while q:
            u = q.popleft()
            comp.append(u)
            for nb in adj[u]:
                if not visited[nb]:
                    visited[nb] = True
                    q.append(nb)
        comps.append(sorted(comp))
    comps.sort(key=lambda c: (-len(c), c[0]))
    return comps


def classify_operating_regime(
    *,
    omega0: int,
    omega_sh: int,
    k_pack: int,
    total_area_to_canvas: float,
    w0_overlaps: int,
    w0_ratio: float,
    distorted_face_ratio: float,
) -> tuple[str, str]:
    """Classify a dataset into one of the three theoretical Operating Regimes (§2.1-4)."""
    if w0_overlaps < 20 or w0_ratio < 0.35 or omega0 <= max(3, omega_sh + 1):
        return (
            "Regime C",
            "Sparse / Strong Shared-Vertex Rigidity (preserve Fixed-XY, piercing-only)",
        )
    if (
        k_pack >= max(2, int(math.ceil(0.45 * omega0)))
        or (total_area_to_canvas >= 6.0 and distorted_face_ratio >= 0.25)
    ):
        return (
            "Regime B",
            "Chord-Bloated / Area-Tight (K_pack ceiling in Bounded; chord compaction in Free)",
        )
    return (
        "Regime A",
        "Spatially Skewed / Unfoldable (omega0 >> max(omega_sh, K_pack); strong unfolding)",
    )


def diagnose_dataset(
    data: dict[str, Any],
    *,
    key: str = "custom",
    display_name: str | None = None,
    tier: str = "custom",
    pad_ratio: float = DEFAULT_PAD_RATIO,
    distorted_reg_threshold: float = DEFAULT_DISTORTED_REG_THRESHOLD,
) -> dict[str, Any]:
    """Compute full initial structure, K_pack, omega_sh, component, and regime diagnostics."""
    nodes = data.get("nodes", ())
    edges = data.get("hyperedges", ())
    n_nodes = len(nodes)
    n_edges = len(edges)
    node_idx = {n["id"]: i for i, n in enumerate(nodes)}
    xy = (
        np.asarray([(float(n["x"]), float(n["y"])) for n in nodes], dtype=np.float64)
        if n_nodes
        else np.zeros((0, 2), dtype=np.float64)
    )
    canvas = compute_padded_canvas(xy, pad_ratio=pad_ratio)
    min_valid_area = 1e-12 * (canvas.s_ref * canvas.s_ref)

    rings = extract_face_rings(data, node_idx)
    edge_node_sets = [
        frozenset(node_idx[nid] for nid in edge.get("nodes", ()) if nid in node_idx)
        for edge in edges
    ]
    polys: list[Polygon | None] = [None] * n_edges
    valid_mask = [False] * n_edges
    areas: list[float] = []
    regs: list[float] = []
    init_invalid = 0
    for e_idx, ring in enumerate(rings):
        if ring is None:
            continue
        ok, poly, _, area, reg_r, _ = polygon_shape_descriptors(xy[ring])
        if ok and poly is not None and area > min_valid_area:
            polys[e_idx] = poly
            valid_mask[e_idx] = True
            areas.append(area)
            regs.append(reg_r)
        else:
            init_invalid += 1

    overlaps = extract_overlaps_strtree(data)
    problem = prepare_problem(data, reg=REG_EPS, overlaps=overlaps)
    if problem.n > 0:
        dsatur = initial_coloring(problem, "dsatur")
        k0 = int(dsatur.max()) + 1
        omega0 = len(clique_witness(problem.adjacency, max(1, k0)))
    else:
        k0 = 0
        omega0 = 0
    delta_vis = canonical_z_step(max(1, k0))

    w0_count = 0
    adj_sh3: list[set[int]] = [set() for _ in range(n_edges)]
    adj_sh1: list[set[int]] = [set() for _ in range(n_edges)]
    for a, b in overlaps:
        shared = len(edge_node_sets[a] & edge_node_sets[b])
        if shared == 0:
            w0_count += 1
        else:
            adj_sh1[a].add(b)
            adj_sh1[b].add(a)
            if shared >= 3:
                adj_sh3[a].add(b)
                adj_sh3[b].add(a)

    omega_sh = len(clique_witness(adj_sh3, max(1, k0))) if n_edges > 0 else 0
    omega_w1 = len(clique_witness(adj_sh1, max(1, k0))) if n_edges > 0 else 0
    w0_ratio = (w0_count / len(overlaps)) if overlaps else 0.0

    total_area = float(sum(areas))
    total_area_to_canvas = (total_area / canvas.area) if canvas.area > 0.0 else 0.0
    k_pack = int(math.ceil(total_area_to_canvas)) if total_area > 0.0 else 0
    med_area = float(np.median(areas)) if areas else 0.0

    n_valid = len(areas)
    distorted_count = sum(1 for r in regs if r > float(distorted_reg_threshold))
    distorted_ratio = (distorted_count / n_valid) if n_valid > 0 else 0.0
    reg_mean = float(np.mean(regs)) if regs else 1.0
    reg_p90 = float(np.percentile(regs, 90)) if regs else 1.0

    comps = _shared_vertex_components(edge_node_sets, valid_mask)
    largest_comp_size = len(comps[0]) if comps else 0
    largest_comp_ratio = (largest_comp_size / n_valid) if n_valid > 0 else 0.0

    uniform_pi = np.ones(n_edges, dtype=np.float64) * 0.5
    grid_info = compute_density_grid(polys, uniform_pi, canvas, grid_size=16)

    regime, regime_note = classify_operating_regime(
        omega0=omega0,
        omega_sh=omega_sh,
        k_pack=k_pack,
        total_area_to_canvas=total_area_to_canvas,
        w0_overlaps=w0_count,
        w0_ratio=w0_ratio,
        distorted_face_ratio=distorted_ratio,
    )

    return {
        "key": key,
        "display_name": display_name or key,
        "tier": tier,
        "n_nodes": int(n_nodes),
        "n_edges": int(n_edges),
        "n_valid_faces": int(n_valid),
        "init_invalid_faces": int(init_invalid),
        "k0_dsatur": int(k0),
        "delta_vis": float(delta_vis),
        "omega0": int(omega0),
        "omega_sh": int(omega_sh),
        "omega_w1": int(omega_w1),
        "k_pack": int(k_pack),
        "total_area_to_canvas": float(total_area_to_canvas),
        "median_area_to_canvas": float(med_area / canvas.area) if canvas.area > 0.0 else 0.0,
        "canvas_area": float(canvas.area),
        "s_ref": float(canvas.s_ref),
        "total_overlaps": len(overlaps),
        "nonsharing_overlaps": int(w0_count),
        "w0_ratio": float(w0_ratio),
        "shared_component_count": len(comps),
        "largest_component_faces": int(largest_comp_size),
        "largest_component_ratio": float(largest_comp_ratio),
        "distorted_face_count": int(distorted_count),
        "distorted_face_ratio": float(distorted_ratio),
        "reg_ratio_mean": float(reg_mean),
        "reg_ratio_p90": float(reg_p90),
        "empty_cell_ratio": float(grid_info["empty_cell_ratio"]),
        "regime": regime,
        "regime_note": regime_note,
    }


def diagnose_all_datasets(
    datasets: Sequence[PublicDatasetInfo] = PUBLIC_DATASETS,
    *,
    pad_ratio: float = DEFAULT_PAD_RATIO,
) -> list[dict[str, Any]]:
    """Run initial K_pack & 3-regime diagnostics across all 8 public benchmarks."""
    rows: list[dict[str, Any]] = []
    for ds in datasets:
        raw = ds.path.read_text(encoding="utf-8-sig")
        data = json.loads(raw)
        row = diagnose_dataset(
            data,
            key=ds.key,
            display_name=ds.display_name,
            tier=ds.tier,
            pad_ratio=pad_ratio,
        )
        row["path"] = str(ds.path)
        rows.append(row)
    return rows


def format_diagnostics_markdown(rows: Sequence[dict[str, Any]]) -> str:
    """Render diagnostics rows as a clean Markdown summary table."""
    lines = [
        "| Dataset | Tier | |V| | |F| | K0 | omega0 | omega_sh | omega_w1 | K_pack (sumA/A_D) | |C| | |C_W0| (%) | Comps (LCC%) | R>2 (%) | Empty% | Regime |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |",
    ]
    for r in rows:
        lines.append(
            f"| {r['display_name']} | {r['tier']} | {r['n_nodes']} | {r['n_valid_faces']} | "
            f"{r['k0_dsatur']} | {r['omega0']} | {r['omega_sh']} | {r['omega_w1']} | "
            f"{r['k_pack']} ({r['total_area_to_canvas']:.2f}x) | {r['total_overlaps']} | "
            f"{r['nonsharing_overlaps']} ({100.0 * r['w0_ratio']:.1f}%) | "
            f"{r['shared_component_count']} ({100.0 * r['largest_component_ratio']:.1f}%) | "
            f"{100.0 * r['distorted_face_ratio']:.1f}% | {100.0 * r['empty_cell_ratio']:.1f}% | "
            f"{r['regime']} |"
        )
    return "\n".join(lines)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Diagnose initial K_pack and 3-regime classification across all 8 public datasets.")
    parser.add_argument("--datasets", nargs="*", default=None, help="Optional subset of dataset keys.")
    parser.add_argument("--pad-ratio", type=float, default=DEFAULT_PAD_RATIO)
    parser.add_argument("--json-out", type=Path, default=None, help="Optional JSON output path.")
    args = parser.parse_args(argv)

    selected = PUBLIC_DATASETS
    if args.datasets:
        want = set(args.datasets)
        selected = tuple(ds for ds in PUBLIC_DATASETS if ds.key in want)
        if not selected:
            raise SystemExit(f"No matching dataset keys in {sorted(want)}")

    rows = diagnose_all_datasets(selected, pad_ratio=args.pad_ratio)
    print(format_diagnostics_markdown(rows))
    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(rows, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
