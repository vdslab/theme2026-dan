#!/usr/bin/env python3
"""Find compact, feasible integer layers without changing the input XY layout.

The quadratic term in the mixed objective is l2_scaled_qp from the existing
solvers. An overlap forbids equal layers; it does not fix their relative order.
"""

from __future__ import annotations

import argparse
from collections import deque
from ctypes import CDLL, CFUNCTYPE, POINTER, Structure, byref, c_double, c_int32, c_uint32
from dataclasses import asdict, dataclass
from hashlib import sha256
from itertools import accumulate, chain, groupby
import json
import math
from pathlib import Path
import random
import sys
import time

import numpy as np
import shapely
from shapely import STRtree
from shapely.affinity import affine_transform
from shapely.geometry import Point, Polygon

from solve_layers import dsatur_coloring
from solve_layers_tree import Problem, layout_metrics, prepare_problem
from native.compact_search import (
    DEFAULT_LIBRARY,
    INT32_MAX,
    DoublePointer,
    IntPointer,
    NativeSearch,
    RandBelow,
    Random,
    Record,
    row_arrays,
)


METHODS = ("greedy-input", "greedy-size", "greedy-degree", "dsatur", "anneal")
OBJECTIVES = ("pillar", "squared", "hybrid", "degree-span")
MOVES = ("move", "kempe", "swap", "shift")
GUIDED_MOVES = ("canopy_flip", "hub_squeeze", "piercing_escape")
BACKENDS = ("auto", "native", "python")
WARM_START_BUDGET_MODES = ("even", "frontloaded", "per-stage")
PENETRATION_MODES = ("inclusive", "strict")
PROJ_MODES = ("4dir", "single")
BUDGET_MODES = ("total", "search")
DEFAULT_MOVE_WEIGHTS = {"move": 40, "kempe": 40, "swap": 10, "shift": 10}
DEFAULT_CANOPY_KAPPA_MIN = 0.05
IMPROVEMENT_TOLERANCE = 1e-9
SHIFT_CACHE_AFTER = 6
AREA_TOLERANCE = 1e-9
PROJ_AREA_EPS = 1e-12
PROJ_ELEVATION = 35.0
PROJ_AZIMUTH_SINGLE = 45.0
PROJ_AZIMUTHS_2AXIS = (45.0, 135.0)
DEFAULT_Z_STEP_RATIO = 0.01
MOVE_RETRY_LIMIT = 4


class SearchInputV3(Structure):
    _fields_ = [
        ("n", c_int32), ("cap", c_int32), ("budget", c_int32), ("flags", c_int32),
        ("quadratic_factor", c_double), ("reg", c_double), ("degree_factor", c_double),
        ("gamma", c_double), ("remaining_seconds", c_double),
        ("target_acceptance", c_double), ("initial_temperature", c_double),
        ("warm_start_reheat_ratio", c_double),
        ("temperature_samples", c_int32), ("free_update_interval", c_int32),
        ("is_warm_start", c_int32),
        ("initial", IntPointer), ("adj_offsets", IntPointer), ("adj", IntPointer),
        ("group_offsets", IntPointer), ("incidence", IntPointer),
        ("group_count", c_int32), ("pair_count", c_int32),
        ("left", IntPointer), ("right", IntPointer), ("weights", DoublePointer),
        ("move_count", c_int32), ("moves", IntPointer), ("move_weights", IntPointer),
        ("component_count", c_int32), ("component_offsets", IntPointer),
        ("free_edges", IntPointer),
        ("pen_vertex_count", c_int32),
        ("pen_inc_offsets", IntPointer), ("pen_inc_edges", IntPointer),
        ("pen_nm_offsets", IntPointer), ("pen_nm_edges", IntPointer),
        ("penetration_mode", c_int32),
        ("proj_weight", c_double),
        ("proj_mode", c_int32), ("proj_stride", c_int32),
        ("proj_offset", c_int32), ("proj_pair_count", c_int32),
        ("proj_adj_offsets", IntPointer), ("proj_adj_neighbors", IntPointer),
        ("proj_adj_row", IntPointer), ("proj_adj_is_left", IntPointer),
        ("proj_table", IntPointer),
        ("randbelow", RandBelow), ("random", Random), ("record", Record),
    ]


class SearchInputV2(Structure):
    _fields_ = [
        ("n", c_int32), ("cap", c_int32), ("budget", c_int32), ("flags", c_int32),
        ("quadratic_factor", c_double), ("reg", c_double), ("degree_factor", c_double),
        ("gamma", c_double), ("remaining_seconds", c_double),
        ("target_acceptance", c_double), ("initial_temperature", c_double),
        ("warm_start_reheat_ratio", c_double),
        ("temperature_samples", c_int32), ("free_update_interval", c_int32),
        ("is_warm_start", c_int32),
        ("initial", IntPointer), ("adj_offsets", IntPointer), ("adj", IntPointer),
        ("group_offsets", IntPointer), ("incidence", IntPointer),
        ("group_count", c_int32), ("pair_count", c_int32),
        ("left", IntPointer), ("right", IntPointer), ("weights", DoublePointer),
        ("move_count", c_int32), ("moves", IntPointer), ("move_weights", IntPointer),
        ("component_count", c_int32), ("component_offsets", IntPointer),
        ("free_edges", IntPointer),
        ("pen_vertex_count", c_int32),
        ("pen_inc_offsets", IntPointer), ("pen_inc_edges", IntPointer),
        ("pen_nm_offsets", IntPointer), ("pen_nm_edges", IntPointer),
        ("randbelow", RandBelow), ("random", Random), ("record", Record),
    ]


class SearchInputV4(Structure):
    _fields_ = [
        ("n", c_int32), ("cap", c_int32), ("budget", c_int32), ("flags", c_int32),
        ("quadratic_factor", c_double), ("reg", c_double), ("degree_factor", c_double),
        ("gamma", c_double), ("remaining_seconds", c_double),
        ("target_acceptance", c_double), ("initial_temperature", c_double),
        ("warm_start_reheat_ratio", c_double),
        ("temperature_samples", c_int32), ("free_update_interval", c_int32),
        ("is_warm_start", c_int32),
        ("initial", IntPointer), ("adj_offsets", IntPointer), ("adj", IntPointer),
        ("group_offsets", IntPointer), ("incidence", IntPointer),
        ("group_count", c_int32), ("pair_count", c_int32),
        ("left", IntPointer), ("right", IntPointer), ("weights", DoublePointer),
        ("move_count", c_int32), ("moves", IntPointer), ("move_weights", IntPointer),
        ("component_count", c_int32), ("component_offsets", IntPointer),
        ("free_edges", IntPointer),
        ("pen_vertex_count", c_int32),
        ("pen_inc_offsets", IntPointer), ("pen_inc_edges", IntPointer),
        ("pen_nm_offsets", IntPointer), ("pen_nm_edges", IntPointer),
        ("penetration_mode", c_int32),
        ("proj_weight", c_double),
        ("proj_mode", c_int32), ("proj_stride", c_int32),
        ("proj_offset", c_int32), ("proj_pair_count", c_int32),
        ("proj_adj_offsets", IntPointer), ("proj_adj_neighbors", IntPointer),
        ("proj_adj_row", IntPointer), ("proj_adj_is_left", IntPointer),
        ("proj_table", IntPointer),
        ("canopy_weight", c_double),
        ("canopy_eta", c_double),
        ("canopy_stride", c_int32), ("canopy_pair_count", c_int32),
        ("canopy_adj_offsets", IntPointer), ("canopy_adj_neighbors", IntPointer),
        ("canopy_adj_row", IntPointer), ("canopy_adj_is_left", IntPointer),
        ("canopy_w_pos", DoublePointer), ("canopy_w_neg", DoublePointer),
        ("edge_inv_proj_area", DoublePointer),
        ("canopy_table", DoublePointer),
        ("guided_prob", c_double),
        ("guided_ops_mask", c_int32),
        ("guided_refresh_accepts", c_int32), ("guided_refresh_iters", c_int32),
        ("guided_top_m", c_int32),
        ("randbelow", RandBelow), ("random", Random), ("record", Record),
    ]


class SearchOutputV2(Structure):
    _fields_ = [
        ("layers", IntPointer), ("iterations", c_int32), ("updates", c_int32),
        ("timed_out", c_int32), ("value", c_double), ("start_temperature", c_double),
        ("attempted", IntPointer), ("evaluated", IntPointer), ("accepted", IntPointer),
    ]


class SearchOutputV4(Structure):
    _fields_ = [
        ("layers", IntPointer), ("iterations", c_int32), ("updates", c_int32),
        ("timed_out", c_int32), ("value", c_double), ("start_temperature", c_double),
        ("attempted", IntPointer), ("evaluated", IntPointer), ("accepted", IntPointer),
        ("guided_attempted", IntPointer), ("guided_evaluated", IntPointer),
        ("guided_accepted", IntPointer),
    ]


@dataclass(frozen=True)
class Config:
    method: str = "anneal"
    objective: str = "hybrid"
    alpha: float = 0.25
    beta: float = 0.005
    seed: int = 0
    reg: float = 1e-5
    max_iterations: int = 20_000
    time_budget: float = 0.0
    layer_cap: int | None = None
    warm_start_extra_layers: int = 0
    moves: tuple[str, ...] = MOVES
    optimize_free_edges: bool | None = None
    gamma: float = 0.0
    z_align: bool | None = None
    initial_temperature: float | None = None
    target_acceptance: float = 0.20
    temperature_samples: int = 64
    warm_start_budget_mode: str = "even"
    warm_start_extra_iterations: int | None = None
    warm_start_reheat_ratio: float = 0.4
    free_update_interval: int = 100
    move_weights: tuple[float, ...] | None = None
    penetration_mode: str = "inclusive"
    proj_weight: float = 0.0
    proj_mode: str = "4dir"
    budget_mode: str = "total"
    canopy_weight: float = 0.0
    canopy_mu: float = 0.5
    canopy_eta: float = 0.0
    canopy_kappa_min: float = DEFAULT_CANOPY_KAPPA_MIN
    z_step_ratio: float = DEFAULT_Z_STEP_RATIO
    guided_prob: float = 0.0
    guided_canopy_flip: bool = True
    guided_hub_squeeze: bool = True
    guided_piercing_escape: bool = True
    guided_refresh_accepts: int = 256
    guided_refresh_iters: int = 500
    guided_top_m: int = 64

    def __post_init__(self):
        if self.method not in METHODS or self.objective not in OBJECTIVES:
            raise ValueError("Unknown method or objective.")
        if self.penetration_mode not in PENETRATION_MODES:
            raise ValueError("Unknown penetration mode.")
        if self.proj_mode not in PROJ_MODES:
            raise ValueError("Unknown projection mode.")
        if self.budget_mode not in BUDGET_MODES:
            raise ValueError("Unknown budget mode.")
        if any(not math.isfinite(value) or value < 0
               for value in (
                   self.alpha, self.beta, self.gamma, self.proj_weight,
                   self.canopy_weight, self.canopy_mu, self.canopy_eta,
                   self.reg, self.time_budget,
               )):
            raise ValueError("Coefficients and the time budget must be finite and nonnegative.")
        if not math.isfinite(self.canopy_kappa_min) or not 0.0 <= self.canopy_kappa_min <= 1.0:
            raise ValueError("canopy_kappa_min must be in [0, 1].")
        if not math.isfinite(self.z_step_ratio) or self.z_step_ratio <= 0.0:
            raise ValueError("z_step_ratio must be finite and strictly positive.")
        if not math.isfinite(self.guided_prob) or not 0.0 <= self.guided_prob <= 1.0:
            raise ValueError("guided_prob must be in [0, 1].")
        if (
            type(self.guided_refresh_accepts) is not int or self.guided_refresh_accepts < 1
            or type(self.guided_refresh_iters) is not int or self.guided_refresh_iters < 1
            or type(self.guided_top_m) is not int or self.guided_top_m < 1
        ):
            raise ValueError("Guided SA refresh intervals and top-M must be positive integers.")
        if type(self.max_iterations) is not int or self.max_iterations < 0:
            raise ValueError("The iteration budget must be a nonnegative integer.")
        if self.layer_cap is not None and (type(self.layer_cap) is not int or self.layer_cap < 1):
            raise ValueError("The layer cap must be a positive integer.")
        if self.warm_start_extra_layers not in (0, 1, 2):
            raise ValueError("Warm starts can add at most two layers.")
        if self.warm_start_extra_layers and self.method != "anneal":
            raise ValueError("Warm starts require annealing.")
        if not self.moves or len(set(self.moves)) != len(self.moves) or set(self.moves) - set(MOVES):
            raise ValueError("Specify one or more distinct supported moves.")
        if self.initial_temperature is not None and (
            not math.isfinite(self.initial_temperature) or self.initial_temperature <= 0
        ):
            raise ValueError("Initial temperature must be finite and positive.")
        if not math.isfinite(self.target_acceptance) or not 0 < self.target_acceptance < 1:
            raise ValueError("Target acceptance must be strictly between zero and one.")
        if type(self.temperature_samples) is not int or self.temperature_samples < 1:
            raise ValueError("Temperature sample count must be a positive integer.")
        if self.warm_start_budget_mode not in WARM_START_BUDGET_MODES:
            raise ValueError("Unknown warm-start budget mode.")
        if self.warm_start_extra_iterations is not None and (
            type(self.warm_start_extra_iterations) is not int or self.warm_start_extra_iterations < 0
        ):
            raise ValueError("Warm-start extra iterations must be a nonnegative integer.")
        if not math.isfinite(self.warm_start_reheat_ratio) or not 0 < self.warm_start_reheat_ratio <= 1:
            raise ValueError("Warm-start reheat ratio must be in (0, 1].")
        if type(self.free_update_interval) is not int or self.free_update_interval < 0:
            raise ValueError("Free-edge update interval must be a nonnegative integer.")
        if self.move_weights is not None:
            if len(self.move_weights) != len(self.moves) or any(
                not math.isfinite(w) or w <= 0 for w in self.move_weights
            ):
                raise ValueError("Move weights must match --moves with finite positive numbers.")

    @property
    def refine_free_edges(self):
        if self.optimize_free_edges is None:
            return self.method == "anneal"
        return self.optimize_free_edges

    @property
    def resolved_move_weights(self):
        if self.move_weights is None:
            return tuple(DEFAULT_MOVE_WEIGHTS[move] for move in self.moves)
        if all(float(w).is_integer() for w in self.move_weights):
            ints = tuple(int(w) for w in self.move_weights)
            if sum(ints) <= INT32_MAX:
                return ints
        total = sum(self.move_weights)
        scaled = tuple(max(1, int(round(w / total * 10_000))) for w in self.move_weights)
        return scaled

    @property
    def guided_ops_mask(self) -> int:
        return (
            (1 if self.guided_canopy_flip else 0)
            | (2 if self.guided_hub_squeeze else 0)
            | (4 if self.guided_piercing_escape else 0)
        )

    @property
    def is_asymmetric(self) -> bool:
        return self.canopy_weight > 0.0 or (self.proj_weight > 0.0 and self.proj_mode == "single")

    def should_z_align(self, iterations):
        if self.z_align is not None:
            return self.z_align
        if self.is_asymmetric:
            return False
        return self.method == "anneal" and iterations > 0


def compact(layers):
    """Remove unused levels while preserving order."""
    occupied = np.bincount(layers) > 0
    return (np.cumsum(occupied) - 1)[layers]


def initial_coloring(problem, method):
    if method in ("dsatur", "anneal"):
        colors = dsatur_coloring(problem.n, problem.overlaps)
        return np.array([colors[index] for index in range(problem.n)], dtype=np.int64)

    order = range(problem.n)
    if method == "greedy-size":
        edges = problem.data["hyperedges"]
        order = sorted(order, key=lambda index: -len(set(edges[index]["nodes"])))
    if method == "greedy-degree":
        order = sorted(order, key=lambda index: -len(problem.adjacency[index]))
    colors = np.full(problem.n, -1, dtype=np.int64)
    for index in order:
        forbidden = {colors[neighbor] for neighbor in problem.adjacency[index]}
        color = 0
        while color in forbidden:
            color += 1
        colors[index] = color
    return colors


def clique_witness(adjacency, upper_bound, deadline=None):
    """Return a verified lower-bound witness, with no claim of maximal size."""
    order = sorted(range(len(adjacency)), key=lambda index: (-len(adjacency[index]), index))
    best = [order[0]]
    for start in order:
        if len(best) == upper_bound or past_deadline(deadline):
            break
        clique = [start]
        candidates = set(adjacency[start])
        while len(clique) + len(candidates) > len(best) and candidates:
            index = max(
                candidates,
                key=lambda candidate: (
                    len(candidates & adjacency[candidate]),
                    len(adjacency[candidate]),
                    -candidate,
                ),
            )
            clique.append(index)
            candidates.intersection_update(adjacency[index])
        if len(clique) > len(best):
            best = clique
    return sorted(best)


def extract_face_geometry(data):
    """Precompute valid face polygons, areas, and edge indices via Shapely."""
    xy = {node["id"]: (float(node["x"]), float(node["y"])) for node in data["nodes"]}
    face_areas = np.zeros(len(data["hyperedges"]), dtype=float)
    valid_faces = []
    for edge_index, edge in enumerate(data["hyperedges"]):
        ring = [point for point, _ in groupby(xy[nid] for nid in edge["nodes"])]
        if ring and ring[-1] == ring[0]:
            ring.pop()
        if len(ring) < 3:
            continue
        poly = Polygon(ring)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly is not None and not poly.is_empty and poly.area > AREA_TOLERANCE:
            area = float(poly.area)
            face_areas[edge_index] = area
            valid_faces.append((edge_index, poly))
    return face_areas, valid_faces


def align_layers_z(problem, layers, *, face_areas=None):
    """Apply exact Z-inversion (z -> K-1-z) to place large/dense faces lower."""
    layers = np.asarray(layers, dtype=np.int64)
    if not len(layers):
        return layers, False
    layer_count = int(layers.max()) + 1
    if layer_count <= 1:
        return layers.copy(), False
    if face_areas is None:
        face_areas, _ = extract_face_geometry(problem.data)
    degs = np.array([len(set(edge["nodes"])) for edge in problem.data["hyperedges"]], dtype=float)
    total_area = float(face_areas.sum())
    total_deg = float(degs.sum())
    weights = (
        (face_areas / total_area if total_area > 0 else np.zeros_like(face_areas))
        + 0.25 * (degs / total_deg if total_deg > 0 else np.zeros_like(degs))
    )
    score = float(np.dot(weights, layers))
    inverted_score = float((layer_count - 1) * weights.sum() - score)
    if inverted_score < score - 1e-12:
        return (layer_count - 1) - layers, True
    return layers.copy(), False


def extract_overlaps_strtree(data):
    """Extract polygon overlaps using Shapely STRtree while matching extract_overlaps."""
    nodes, hyperedges = data.get("nodes", []), data.get("hyperedges", [])
    if not hyperedges:
        return None
    node_by_id = {}
    for node in nodes:
        nid = node.get("id")
        if nid in node_by_id:
            return None
        x, y = float(node["x"]), float(node["y"])
        if not (math.isfinite(x) and math.isfinite(y)):
            return None
        node_by_id[nid] = (x, y)
    edge_ids = [edge.get("id") for edge in hyperedges]
    if len(set(edge_ids)) != len(hyperedges):
        return None
    polys = []
    poly_indices = []
    for index, edge in enumerate(hyperedges):
        pts = []
        for nid in edge.get("nodes", ()):
            if nid not in node_by_id:
                return None
            pt = node_by_id[nid]
            if not pts or pts[-1] != pt:
                pts.append(pt)
        if len(pts) > 1 and pts[-1] == pts[0]:
            pts.pop()
        if len(pts) < 3:
            continue
        poly = Polygon(pts)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly is not None and not poly.is_empty and poly.area > AREA_TOLERANCE:
            polys.append(poly)
            poly_indices.append(index)
    if len(polys) < 2:
        return ()
    left, right = STRtree(polys).query(polys, predicate="intersects")
    keep = left < right
    left, right = left[keep], right[keep]
    if not len(left):
        return ()
    shapes = np.asarray(polys, dtype=object)
    areas = shapely.area(shapely.intersection(shapes[left], shapes[right]))
    hits = np.flatnonzero(areas > AREA_TOLERANCE)
    return tuple(sorted((poly_indices[int(left[k])], poly_indices[int(right[k])]) for k in hits))


def _load_compute_oblique_table(library_path: Path | None = None):
    path = Path(library_path) if library_path is not None else DEFAULT_LIBRARY
    if not path.is_file():
        return None
    try:
        lib = CDLL(str(path.resolve(strict=True)))
        fn = lib.compute_oblique_table
    except (OSError, AttributeError):
        return None
    fn.argtypes = (
        c_int32, IntPointer, DoublePointer, DoublePointer, DoublePointer,
        c_int32, IntPointer, IntPointer, c_int32, c_double, c_double, IntPointer,
    )
    fn.restype = c_int32
    return fn


def _extract_normalized_faces(data):
    """Extract normalized Shapely polygons matching prepare_projection_context."""
    nodes = data["nodes"]
    if not nodes:
        return []
    xy = {node["id"]: (float(node["x"]), float(node["y"])) for node in nodes}
    pts = np.asarray(list(xy.values()), dtype=float)
    center = (pts.max(axis=0) + pts.min(axis=0)) / 2.0
    span = float(max(np.ptp(pts, axis=0))) or 1.0
    normalized = {nid: ((x - center[0]) / span, (y - center[1]) / span) for nid, (x, y) in xy.items()}
    faces = []
    for idx, edge in enumerate(data["hyperedges"]):
        if len(set(edge["nodes"])) < 3:
            continue
        ring = [pt for pt, _ in groupby(normalized[nid] for nid in edge["nodes"])]
        if ring and ring[-1] == ring[0]:
            ring.pop()
        if len(set(ring)) < 3:
            continue
        poly = Polygon(ring)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly is not None and not poly.is_empty and poly.area > 0.0:
            faces.append((idx, poly))
    return faces


def _oblique_table_for_azimuth(
    faces,
    weights,
    cap: int,
    azimuth: float,
    compute_fn=None,
    *,
    z_step_ratio: float = DEFAULT_Z_STEP_RATIO,
):
    """Extract non-sharing candidate pairs via STRtree and compute 35-deg overlap table."""
    n_faces = len(faces)
    if n_faces < 2 or cap < 1:
        empty = np.empty(0, dtype=np.int64)
        return empty, empty, np.zeros((0, max(1, 2 * cap - 1)), dtype=np.int32)
    yaw, pitch = math.radians(azimuth), math.radians(PROJ_ELEVATION)
    z_step_norm = math.cos(pitch) * float(z_step_ratio)
    a, b = -math.sin(yaw), math.cos(yaw)
    d, e = -math.cos(yaw) * math.sin(pitch), -math.sin(yaw) * math.sin(pitch)
    base_polys = [affine_transform(poly, [a, b, d, e, 0.0, 0.0]) for _, poly in faces]
    bounds = np.array([p.bounds for p in base_polys], dtype=np.float64)
    face_eids = np.array([eid for eid, _ in faces], dtype=np.int64)
    max_shift = max(0, cap - 1) * z_step_norm
    boxes = shapely.box(bounds[:, 0], bounds[:, 1] - max_shift, bounds[:, 2], bounds[:, 3] + max_shift)
    left, right = STRtree(base_polys).query(boxes)
    keep = (left < right) & (weights[face_eids[left], face_eids[right]] == 0.0)
    cand_l = np.ascontiguousarray(left[keep], dtype=np.int32)
    cand_r = np.ascontiguousarray(right[keep], dtype=np.int32)
    width = 2 * cap - 1
    if not len(cand_l):
        empty = np.empty(0, dtype=np.int64)
        return empty, empty, np.zeros((0, width), dtype=np.int32)

    shapes = np.asarray(base_polys, dtype=object)
    if compute_fn is not None:
        px_list, py_list, offsets = [], [], [0]
        for poly in base_polys:
            if poly.geom_type == "Polygon" and len(poly.interiors) == 0:
                coords = np.asarray(poly.exterior.coords[:-1], dtype=np.float64)
                area2 = float(
                    np.dot(coords[:, 0], np.roll(coords[:, 1], -1))
                    - np.dot(np.roll(coords[:, 0], -1), coords[:, 1])
                )
                if area2 < 0.0:
                    coords = coords[::-1]
                px_list.append(coords[:, 0])
                py_list.append(coords[:, 1])
                offsets.append(offsets[-1] + len(coords))
            else:
                offsets.append(offsets[-1])
        poly_offsets = np.ascontiguousarray(offsets, dtype=np.int32)
        poly_x = np.ascontiguousarray(np.concatenate(px_list) if px_list else np.empty(0, dtype=np.float64))
        poly_y = np.ascontiguousarray(np.concatenate(py_list) if py_list else np.empty(0, dtype=np.float64))
        bounds_flat = np.ascontiguousarray(bounds.ravel(), dtype=np.float64)
        out = np.empty((len(cand_l), width), dtype=np.int32)
        rc = compute_fn(
            n_faces,
            poly_offsets.ctypes.data_as(IntPointer),
            poly_x.ctypes.data_as(DoublePointer),
            poly_y.ctypes.data_as(DoublePointer),
            bounds_flat.ctypes.data_as(DoublePointer),
            len(cand_l),
            cand_l.ctypes.data_as(IntPointer),
            cand_r.ctypes.data_as(IntPointer),
            cap,
            z_step_norm,
            PROJ_AREA_EPS,
            out.ctypes.data_as(IntPointer),
        )
        if rc != 0:
            raise RuntimeError(f"Native compute_oblique_table failed with status {rc}.")
        unc = np.argwhere(out < 0)
        if len(unc):
            for dz_idx in np.unique(unc[:, 1]):
                rows = unc[unc[:, 1] == dz_idx, 0]
                sh = (int(dz_idx) - (cap - 1)) * z_step_norm
                pa = shapely.transform(shapes[cand_l[rows]], lambda c, s=sh: c + np.array([0.0, s]))
                inter = shapely.intersection(pa, shapes[cand_r[rows]])
                out[rows, dz_idx] = (shapely.area(inter) > PROJ_AREA_EPS).astype(np.int32)
        return face_eids[cand_l], face_eids[cand_r], out

    # Vectorized Shapely fallback when native library is unavailable.
    out = np.zeros((len(cand_l), width), dtype=np.int32)
    v_min, v_max = bounds[:, 1], bounds[:, 3]
    for dz in range(-(cap - 1), cap):
        sh = dz * z_step_norm
        mask = (v_min[cand_l] + sh <= v_max[cand_r]) & (v_min[cand_r] <= v_max[cand_l] + sh)
        rows = np.flatnonzero(mask)
        if len(rows):
            shifted = shapely.transform(shapes[cand_l[rows]], lambda c, s=sh: c + np.array([0.0, s]))
            hits = shapely.intersects(shifted, shapes[cand_r[rows]])
            if np.any(hits):
                hit_rows = rows[hits]
                inter = shapely.intersection(shifted[hits], shapes[cand_r[hit_rows]])
                out[hit_rows, dz + (cap - 1)] = (shapely.area(inter) > PROJ_AREA_EPS).astype(np.int32)
    return face_eids[cand_l], face_eids[cand_r], out


def build_projection_tables(
    problem: Problem,
    cap: int,
    proj_mode: str,
    native_library: Path | None = None,
    *,
    z_step_ratio: float = DEFAULT_Z_STEP_RATIO,
):
    """Precompute projection conflict table using 2-axis 180-deg folding and STRtree."""
    faces = _extract_normalized_faces(problem.data)
    compute_fn = _load_compute_oblique_table(native_library)
    if proj_mode == "single":
        ea, eb, tbl = _oblique_table_for_azimuth(
            faces, problem.weights, cap, PROJ_AZIMUTH_SINGLE, compute_fn, z_step_ratio=z_step_ratio,
        )
        keep = tbl.any(axis=1)
        return (
            np.ascontiguousarray(ea[keep], dtype=np.int64),
            np.ascontiguousarray(eb[keep], dtype=np.int64),
            np.ascontiguousarray(tbl[keep], dtype=np.int32),
            cap - 1,
        )
    if proj_mode == "4dir":
        # 180-deg reflection symmetry: t(225)[dz] == t(45)[-dz], t(315)[dz] == t(135)[-dz].
        # Folded counts4[:, d] = t45[:, +d] + t45[:, -d] + t135[:, +d] + t135[:, -d] for d in [0, cap-1].
        a45, b45, t45 = _oblique_table_for_azimuth(
            faces, problem.weights, cap, PROJ_AZIMUTHS_2AXIS[0], compute_fn, z_step_ratio=z_step_ratio,
        )
        a135, b135, t135 = _oblique_table_for_azimuth(
            faces, problem.weights, cap, PROJ_AZIMUTHS_2AXIS[1], compute_fn, z_step_ratio=z_step_ratio,
        )
        mid = cap - 1
        f45 = t45[:, mid:] + t45[:, mid::-1]
        f135 = t135[:, mid:] + t135[:, mid::-1]
        keep45 = f45.any(axis=1)
        keep135 = f135.any(axis=1)
        a45, b45, f45 = a45[keep45], b45[keep45], f45[keep45]
        a135, b135, f135 = a135[keep135], b135[keep135], f135[keep135]
        if not len(a45) and not len(a135):
            empty = np.empty(0, dtype=np.int64)
            return empty, empty, np.zeros((0, cap), dtype=np.int32), 0
        n = problem.n
        k45 = a45 * n + b45
        k135 = a135 * n + b135
        keys = np.union1d(k45, k135)
        table = np.zeros((len(keys), cap), dtype=np.int32)
        if len(k45):
            pos45 = np.searchsorted(keys, k45)
            table[pos45] += f45
        if len(k135):
            pos135 = np.searchsorted(keys, k135)
            table[pos135] += f135
        proj_a = np.ascontiguousarray(keys // n, dtype=np.int64)
        proj_b = np.ascontiguousarray(keys % n, dtype=np.int64)
        return proj_a, proj_b, np.ascontiguousarray(table, dtype=np.int32), 0
    raise ValueError(f"Unknown projection mode: {proj_mode!r}")


def _load_compute_oblique_area_table(library_path: Path | None = None):
    path = Path(library_path) if library_path is not None else DEFAULT_LIBRARY
    if not path.is_file():
        return None
    try:
        lib = CDLL(str(path.resolve(strict=True)))
        fn = lib.compute_oblique_area_table
    except (OSError, AttributeError):
        return None
    fn.argtypes = (
        c_int32,
        IntPointer, DoublePointer, DoublePointer, DoublePointer,
        IntPointer, DoublePointer, DoublePointer, DoublePointer,
        c_int32, IntPointer, IntPointer, c_int32, c_double, c_double, DoublePointer,
    )
    fn.restype = c_int32
    return fn


def _pack_simple_polygons(base_polys):
    """Pack CCW simple polygons for native overlap routines; non-simple faces get length 0."""
    px_list, py_list, offsets = [], [], [0]
    for poly in base_polys:
        if poly.geom_type == "Polygon" and len(poly.interiors) == 0:
            coords = np.asarray(poly.exterior.coords[:-1], dtype=np.float64)
            if len(coords) >= 3:
                area2 = float(
                    np.dot(coords[:, 0], np.roll(coords[:, 1], -1))
                    - np.dot(np.roll(coords[:, 0], -1), coords[:, 1])
                )
                if area2 < 0.0:
                    coords = coords[::-1]
                px_list.append(coords[:, 0])
                py_list.append(coords[:, 1])
                offsets.append(offsets[-1] + len(coords))
                continue
        offsets.append(offsets[-1])
    poly_offsets = np.ascontiguousarray(offsets, dtype=np.int32)
    poly_x = np.ascontiguousarray(np.concatenate(px_list) if px_list else np.empty(0, dtype=np.float64))
    poly_y = np.ascontiguousarray(np.concatenate(py_list) if py_list else np.empty(0, dtype=np.float64))
    return poly_offsets, poly_x, poly_y


def _project_faces_for_azimuth(faces, azimuth: float):
    yaw, pitch = math.radians(azimuth), math.radians(PROJ_ELEVATION)
    a, b = -math.sin(yaw), math.cos(yaw)
    d, e = -math.cos(yaw) * math.sin(pitch), -math.sin(yaw) * math.sin(pitch)
    base_polys = [affine_transform(poly, [a, b, d, e, 0.0, 0.0]) for _, poly in faces]
    bounds = np.array([p.bounds for p in base_polys], dtype=np.float64)
    return base_polys, bounds


def _shapely_shift_inter_area(shapes, idx_l, idx_r, bounds, shift_y: float) -> np.ndarray:
    """Compute vectorized Shapely intersection areas for shifted left vs right polygons."""
    out = np.zeros(len(idx_l), dtype=np.float64)
    if not len(idx_l):
        return out
    x_ok = (bounds[idx_l, 2] >= bounds[idx_r, 0]) & (bounds[idx_r, 2] >= bounds[idx_l, 0])
    y_ok = (bounds[idx_l, 1] + shift_y <= bounds[idx_r, 3]) & (bounds[idx_r, 1] <= bounds[idx_l, 3] + shift_y)
    rows = np.flatnonzero(x_ok & y_ok)
    if not len(rows):
        return out
    shifted = (
        shapes[idx_l[rows]]
        if shift_y == 0.0
        else shapely.transform(shapes[idx_l[rows]], lambda c, s=shift_y: c + np.array([0.0, s]))
    )
    hits = shapely.intersects(shifted, shapes[idx_r[rows]])
    if np.any(hits):
        hit_rows = rows[hits]
        inter = shapely.intersection(shifted[hits], shapes[idx_r[hit_rows]])
        areas = shapely.area(inter)
        out[hit_rows] = np.where(areas > PROJ_AREA_EPS, areas, 0.0)
    return out


def build_canopy_tables(
    problem: Problem,
    cap: int,
    *,
    mu: float = 0.5,
    kappa_min: float = DEFAULT_CANOPY_KAPPA_MIN,
    z_step_ratio: float = DEFAULT_Z_STEP_RATIO,
    native_library: Path | None = None,
):
    """Build 2-axis 180-deg folded asymmetric canopy coverage table bar_I_ij[d].

    Returns (canopy_a, canopy_b, canopy_w_pos, canopy_w_neg, canopy_table,
    proj_areas, edge_inv_proj_area).
    """
    faces = _extract_normalized_faces(problem.data)
    pitch = math.radians(PROJ_ELEVATION)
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

    base0, bounds0 = _project_faces_for_azimuth(faces, PROJ_AZIMUTHS_2AXIS[0])
    base1, bounds1 = _project_faces_for_azimuth(faces, PROJ_AZIMUTHS_2AXIS[1])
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

    # Keep only pairs with positive coverage at some separation d >= 1.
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
    # Canonical order canopy_a < canopy_b (guaranteed since faces are sorted by edge_index).
    w_pos = np.ascontiguousarray(c_ab * edge_inv_proj_area[canopy_b], dtype=np.float64)
    w_neg = np.ascontiguousarray(c_ba * edge_inv_proj_area[canopy_a], dtype=np.float64)
    return canopy_a, canopy_b, w_pos, w_neg, bar_i, proj_areas, edge_inv_proj_area


class Objective:
    """Sparse pair, incidence, pillar-penetration, projection, and canopy arrays."""

    # Class-level defaults preserve compatibility with legacy callers that
    # construct Objective via Objective.__new__(Objective) without __init__.
    canopy_weight: float = 0.0
    canopy_mu: float = 0.5
    canopy_eta: float = 0.0
    canopy_kappa_min: float = DEFAULT_CANOPY_KAPPA_MIN
    canopy_cap: int = 0
    canopy_a = np.empty(0, dtype=np.int64)
    canopy_b = np.empty(0, dtype=np.int64)
    canopy_w_pos = np.empty(0, dtype=np.float64)
    canopy_w_neg = np.empty(0, dtype=np.float64)
    canopy_table = np.zeros((0, 1), dtype=np.float64)
    canopy_rows = np.empty(0, dtype=np.int64)
    canopy_proj_areas = np.empty(0, dtype=np.float64)
    edge_inv_proj_area = np.empty(0, dtype=np.float64)
    canopy_adj_offsets = np.zeros(1, dtype=np.int32)
    canopy_adj_neighbors = np.empty(0, dtype=np.int32)
    canopy_adj_row = np.empty(0, dtype=np.int32)
    canopy_adj_is_left = np.empty(0, dtype=np.int32)
    _canopy_adj_slices: tuple[tuple[np.ndarray, np.ndarray, np.ndarray], ...] = ()

    def __init__(
        self,
        problem: Problem,
        config: Config,
        *,
        proj_cap: int | None = None,
        canopy_cap: int | None = None,
        native_library: Path | None = None,
    ):
        self.problem = problem
        self.config = config
        self.penetration_mode = config.penetration_mode
        self.proj_weight = float(config.proj_weight)
        self.proj_mode = config.proj_mode
        self.proj_scale = (0.25 * self.proj_weight) if self.proj_mode == "4dir" else self.proj_weight
        self.canopy_weight = float(config.canopy_weight)
        self.canopy_mu = float(config.canopy_mu)
        self.canopy_eta = float(config.canopy_eta)
        self.canopy_kappa_min = float(config.canopy_kappa_min)
        self.z_step_ratio = float(config.z_step_ratio)
        self._native_library = native_library
        node_indices = {node["id"]: i for i, node in enumerate(problem.data["nodes"])}
        incident = [[] for _ in node_indices]
        for edge_index, edge in enumerate(problem.data["hyperedges"]):
            for node_id in set(edge["nodes"]):
                incident[node_indices[node_id]].append(edge_index)
        self.incident = tuple(tuple(edges) for edges in incident)
        self.degrees = np.array([len(edges) for edges in self.incident], dtype=np.int64)
        self.shared_vertices = np.flatnonzero(self.degrees >= 2)
        groups = [self.incident[index] for index in self.shared_vertices]
        self.incidence_edges = np.fromiter((edge for group in groups for edge in group), dtype=int)
        self.group_offsets = np.cumsum(self.degrees[self.shared_vertices]) - self.degrees[self.shared_vertices]
        self.shared_degrees = self.degrees[self.shared_vertices]
        self.incidence_groups = np.repeat(np.arange(len(groups)), self.shared_degrees)

        pair_weights = problem.weights[problem.pair_i, problem.pair_j]
        active = pair_weights > 0
        self.pair_weights = pair_weights[active]
        self.shared_weight_sum = float(self.pair_weights.sum())
        self.left = problem.pair_i[active]
        self.right = problem.pair_j[active]
        self.quadratic_factor = 2.0 * problem.scale * {
            "pillar": 0.0,
            "squared": 1.0,
            "hybrid": config.alpha,
            "degree-span": 0.0,
        }[config.objective]
        self.use_pillars = config.objective != "squared"
        self.degree_factor = config.beta if config.objective == "degree-span" else 0.0

        self.constrained = tuple(i for i, neighbors in enumerate(problem.adjacency) if neighbors)
        self.constrained_degrees = [
            sum(bool(problem.adjacency[edge]) for edge in edges) for edges in self.incident
        ]
        self.free_components = self._free_components()
        self.coordinate_groups = [[] for _ in range(problem.n)]
        for group in groups:
            for edge in group:
                if not problem.adjacency[edge]:
                    others = np.array([member for member in group if member != edge], dtype=int)
                    self.coordinate_groups[edge].append(others)

        # Precompute N(v): non-member valid faces strictly containing (x_v, y_v).
        self.face_areas, valid_faces = extract_face_geometry(problem.data)
        self.nonmember_faces = {}
        pen_groups, pen_inc_lists, pen_nm_lists = [], [], []
        if valid_faces and len(self.shared_vertices):
            tree = STRtree([poly for _, poly in valid_faces])
            nodes = problem.data["nodes"]
            for group_pos, node_idx in enumerate(self.shared_vertices):
                node = nodes[node_idx]
                inc_set = set(self.incident[node_idx])
                hits = tree.query(Point(float(node["x"]), float(node["y"])), predicate="within")
                nonmembers = sorted(
                    valid_faces[pos][0] for pos in hits if valid_faces[pos][0] not in inc_set
                )
                if nonmembers:
                    self.nonmember_faces[node["id"]] = tuple(nonmembers)
                    pen_groups.append(group_pos)
                    pen_inc_lists.append(self.incident[node_idx])
                    pen_nm_lists.append(tuple(nonmembers))
        self.penetration_groups = np.array(pen_groups, dtype=np.int64)
        self.pen_inc_lists = tuple(pen_inc_lists)
        self.pen_nm_lists = tuple(pen_nm_lists)
        if pen_nm_lists:
            lengths = np.array([len(nm) for nm in pen_nm_lists], dtype=np.int64)
            self.pen_group_pos = np.repeat(np.arange(len(pen_nm_lists), dtype=np.int64), lengths)
            self.pen_nonmember_edges = np.fromiter(
                (edge for nm in pen_nm_lists for edge in nm), dtype=np.int64,
            )
        else:
            self.pen_group_pos = np.empty(0, dtype=np.int64)
            self.pen_nonmember_edges = np.empty(0, dtype=np.int64)

        self.pen_incident_updates = [[] for _ in range(problem.n)]
        self.pen_nonmember_updates = [[] for _ in range(problem.n)]
        for inc_tuple, nm_tuple in zip(self.pen_inc_lists, self.pen_nm_lists, strict=True):
            nm_arr = np.array(nm_tuple, dtype=np.int64)
            inc_arr = np.array(inc_tuple, dtype=np.int64)
            for edge in inc_tuple:
                if not problem.adjacency[edge]:
                    others = np.array([m for m in inc_tuple if m != edge], dtype=np.int64)
                    self.pen_incident_updates[edge].append((others, nm_arr))
            for edge in nm_tuple:
                if not problem.adjacency[edge]:
                    self.pen_nonmember_updates[edge].append(inc_arr)

        # Precompute projection penalty tables and CSR adjacency when proj_weight > 0.
        self.proj_cap = 0
        self.proj_offset = 0
        self.proj_a = np.empty(0, dtype=np.int64)
        self.proj_b = np.empty(0, dtype=np.int64)
        self.proj_table = np.zeros((0, 1), dtype=np.int32)
        self.proj_rows = np.empty(0, dtype=np.int64)
        self.proj_adj_offsets = np.zeros(problem.n + 1, dtype=np.int32)
        self.proj_adj_neighbors = np.empty(0, dtype=np.int32)
        self.proj_adj_row = np.empty(0, dtype=np.int32)
        self.proj_adj_is_left = np.empty(0, dtype=np.int32)
        self._proj_adj_slices: list[tuple[np.ndarray, np.ndarray, np.ndarray]] = []
        if self.proj_weight > 0.0:
            if proj_cap is None:
                if config.layer_cap is not None:
                    base = min(config.layer_cap, problem.n)
                else:
                    base = int(initial_coloring(problem, config.method).max()) + 1
                proj_cap = min(base + config.warm_start_extra_layers, problem.n)
            self._init_projection_tables(max(1, int(proj_cap)))

        # Precompute asymmetric canopy coverage tables and CSR adjacency when canopy_weight > 0.
        self.canopy_cap = 0
        self.canopy_a = np.empty(0, dtype=np.int64)
        self.canopy_b = np.empty(0, dtype=np.int64)
        self.canopy_w_pos = np.empty(0, dtype=np.float64)
        self.canopy_w_neg = np.empty(0, dtype=np.float64)
        self.canopy_table = np.zeros((0, 1), dtype=np.float64)
        self.canopy_rows = np.empty(0, dtype=np.int64)
        self.canopy_proj_areas = np.zeros(problem.n, dtype=np.float64)
        self.edge_inv_proj_area = np.zeros(problem.n, dtype=np.float64)
        self.canopy_adj_offsets = np.zeros(problem.n + 1, dtype=np.int32)
        self.canopy_adj_neighbors = np.empty(0, dtype=np.int32)
        self.canopy_adj_row = np.empty(0, dtype=np.int32)
        self.canopy_adj_is_left = np.empty(0, dtype=np.int32)
        self._canopy_adj_slices: list[tuple[np.ndarray, np.ndarray, np.ndarray]] = []
        if self.canopy_weight > 0.0:
            if canopy_cap is None:
                if proj_cap is not None:
                    canopy_cap = proj_cap
                elif config.layer_cap is not None:
                    base = min(config.layer_cap, problem.n)
                    canopy_cap = min(base + config.warm_start_extra_layers, problem.n)
                else:
                    base = int(initial_coloring(problem, config.method).max()) + 1
                    canopy_cap = min(base + config.warm_start_extra_layers, problem.n)
            self._init_canopy_tables(max(1, int(canopy_cap)))

        # Precompute structures for fast multi-edge free-component alignment.
        self._component_records = self._build_component_records(groups)

    def _init_projection_tables(self, cap: int) -> None:
        self.proj_cap = cap
        self.proj_a, self.proj_b, self.proj_table, self.proj_offset = build_projection_tables(
            self.problem,
            cap,
            self.proj_mode,
            self._native_library,
            z_step_ratio=getattr(self, "z_step_ratio", DEFAULT_Z_STEP_RATIO),
        )
        self.proj_rows = np.arange(len(self.proj_a), dtype=np.int64)
        n = self.problem.n
        if not len(self.proj_a):
            self.proj_adj_offsets = np.zeros(n + 1, dtype=np.int32)
            self.proj_adj_neighbors = np.empty(0, dtype=np.int32)
            self.proj_adj_row = np.empty(0, dtype=np.int32)
            self.proj_adj_is_left = np.empty(0, dtype=np.int32)
            self._proj_adj_slices = [
                (np.empty(0, dtype=np.int32), np.empty(0, dtype=np.int32), np.empty(0, dtype=np.int32))
                for _ in range(n)
            ]
            return
        deg = np.bincount(self.proj_a, minlength=n) + np.bincount(self.proj_b, minlength=n)
        offsets = np.zeros(n + 1, dtype=np.int32)
        np.cumsum(deg, out=offsets[1:])
        total = int(offsets[-1])
        neighbors = np.empty(total, dtype=np.int32)
        rows = np.empty(total, dtype=np.int32)
        is_left = np.empty(total, dtype=np.int32)
        cursor = offsets[:-1].copy()
        for r, (ea, eb) in enumerate(zip(self.proj_a.tolist(), self.proj_b.tolist(), strict=True)):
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
        self.proj_adj_offsets = offsets
        self.proj_adj_neighbors = neighbors
        self.proj_adj_row = rows
        self.proj_adj_is_left = is_left
        self._proj_adj_slices = [
            (
                neighbors[offsets[i]:offsets[i + 1]],
                rows[offsets[i]:offsets[i + 1]],
                is_left[offsets[i]:offsets[i + 1]],
            )
            for i in range(n)
        ]

    def _ensure_proj_cap(self, required_cap: int) -> None:
        if self.proj_weight > 0.0 and required_cap > self.proj_cap:
            self._init_projection_tables(required_cap)
            for rec in self._component_records:
                self._populate_comp_proj_records(rec)

    def _populate_comp_proj_records(self, rec: dict) -> None:
        if self.proj_weight <= 0.0 or not len(self.proj_a):
            rec["proj_int"] = (np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64))
            rec["proj_ext"] = (np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64))
            return
        comp_set = set(rec["comp"].tolist())
        int_u, int_v, int_r, int_l = [], [], [], []
        ext_u, ext_v, ext_r, ext_l = [], [], [], []
        for u in rec["comp"].tolist():
            nbrs, rows, is_l = self._proj_adj_slices[u]
            for nb, r, isl in zip(nbrs.tolist(), rows.tolist(), is_l.tolist(), strict=True):
                if nb in comp_set:
                    if u < nb:
                        int_u.append(u)
                        int_v.append(nb)
                        int_r.append(r)
                        int_l.append(isl)
                else:
                    ext_u.append(u)
                    ext_v.append(nb)
                    ext_r.append(r)
                    ext_l.append(isl)
        rec["proj_int"] = (
            np.array(int_u, dtype=np.int64),
            np.array(int_v, dtype=np.int64),
            np.array(int_r, dtype=np.int64),
            np.array(int_l, dtype=np.int64),
        )
        rec["proj_ext"] = (
            np.array(ext_u, dtype=np.int64),
            np.array(ext_v, dtype=np.int64),
            np.array(ext_r, dtype=np.int64),
            np.array(ext_l, dtype=np.int64),
        )

    def _init_canopy_tables(self, cap: int) -> None:
        self.canopy_cap = cap
        (
            self.canopy_a, self.canopy_b,
            self.canopy_w_pos, self.canopy_w_neg,
            self.canopy_table, self.canopy_proj_areas, self.edge_inv_proj_area,
        ) = build_canopy_tables(
            self.problem, cap,
            mu=self.canopy_mu, kappa_min=self.canopy_kappa_min,
            z_step_ratio=getattr(self, "z_step_ratio", DEFAULT_Z_STEP_RATIO),
            native_library=self._native_library,
        )
        self.canopy_rows = np.arange(len(self.canopy_a), dtype=np.int64)
        n = self.problem.n
        if not len(self.canopy_a):
            self.canopy_adj_offsets = np.zeros(n + 1, dtype=np.int32)
            self.canopy_adj_neighbors = np.empty(0, dtype=np.int32)
            self.canopy_adj_row = np.empty(0, dtype=np.int32)
            self.canopy_adj_is_left = np.empty(0, dtype=np.int32)
            self._canopy_adj_slices = [
                (np.empty(0, dtype=np.int32), np.empty(0, dtype=np.int32), np.empty(0, dtype=np.int32))
                for _ in range(n)
            ]
            return
        deg = np.bincount(self.canopy_a, minlength=n) + np.bincount(self.canopy_b, minlength=n)
        offsets = np.zeros(n + 1, dtype=np.int32)
        np.cumsum(deg, out=offsets[1:])
        total = int(offsets[-1])
        neighbors = np.empty(total, dtype=np.int32)
        rows = np.empty(total, dtype=np.int32)
        is_left = np.empty(total, dtype=np.int32)
        cursor = offsets[:-1].copy()
        for r, (ea, eb) in enumerate(zip(self.canopy_a.tolist(), self.canopy_b.tolist(), strict=True)):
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
        self.canopy_adj_offsets = offsets
        self.canopy_adj_neighbors = neighbors
        self.canopy_adj_row = rows
        self.canopy_adj_is_left = is_left
        self._canopy_adj_slices = [
            (
                neighbors[offsets[i]:offsets[i + 1]],
                rows[offsets[i]:offsets[i + 1]],
                is_left[offsets[i]:offsets[i + 1]],
            )
            for i in range(n)
        ]

    def _ensure_canopy_cap(self, required_cap: int) -> None:
        if self.canopy_weight > 0.0 and required_cap > self.canopy_cap:
            self._init_canopy_tables(required_cap)
            for rec in self._component_records:
                self._populate_comp_canopy_records(rec)

    def _populate_comp_canopy_records(self, rec: dict) -> None:
        if self.canopy_weight <= 0.0 or not len(self.canopy_a):
            empty = np.empty(0, dtype=np.int64)
            rec["canopy_int"] = (empty, empty, empty, empty)
            rec["canopy_ext"] = (empty, empty, empty, empty)
            return
        comp_set = set(rec["comp"].tolist())
        int_u, int_v, int_r, int_l = [], [], [], []
        ext_u, ext_v, ext_r, ext_l = [], [], [], []
        for u in rec["comp"].tolist():
            nbrs, rows, is_l = self._canopy_adj_slices[u]
            for nb, r, isl in zip(nbrs.tolist(), rows.tolist(), is_l.tolist(), strict=True):
                if nb in comp_set:
                    if u < nb:
                        int_u.append(u)
                        int_v.append(nb)
                        int_r.append(r)
                        int_l.append(isl)
                else:
                    ext_u.append(u)
                    ext_v.append(nb)
                    ext_r.append(r)
                    ext_l.append(isl)
        rec["canopy_int"] = (
            np.array(int_u, dtype=np.int64),
            np.array(int_v, dtype=np.int64),
            np.array(int_r, dtype=np.int64),
            np.array(int_l, dtype=np.int64),
        )
        rec["canopy_ext"] = (
            np.array(ext_u, dtype=np.int64),
            np.array(ext_v, dtype=np.int64),
            np.array(ext_r, dtype=np.int64),
            np.array(ext_l, dtype=np.int64),
        )

    def _free_components(self):
        remaining = set(range(self.problem.n)).difference(self.constrained)
        components = []
        while remaining:
            first = min(remaining)
            remaining.remove(first)
            component = [first]
            for edge in component:
                neighbors = remaining.intersection(np.flatnonzero(self.problem.weights[edge]))
                component.extend(sorted(neighbors))
                remaining.difference_update(neighbors)
            components.append(tuple(sorted(component)))
        return tuple(components)

    def _build_component_records(self, groups):
        records = []
        weights = self.problem.weights
        reg = self.config.reg
        n = self.problem.n
        for comp in self.free_components:
            if len(comp) < 2:
                continue
            comp_arr = np.array(comp, dtype=np.int64)
            comp_set = set(comp)
            shared_groups = []
            for group in groups:
                if any(edge in comp_set for edge in group):
                    ext = np.array([edge for edge in group if edge not in comp_set], dtype=np.int64)
                    comp_in = np.array([edge for edge in group if edge in comp_set], dtype=np.int64)
                    shared_groups.append((comp_in, ext, len(group)))
            internal_left, internal_right, internal_w = [], [], []
            for idx, left in enumerate(comp):
                for right in comp[idx + 1:]:
                    w = weights[left, right]
                    if w > 0:
                        internal_left.append(left)
                        internal_right.append(right)
                        internal_w.append(w)
            ext_edges, ext_neighbors, ext_weights = [], [], []
            ext_w_per_edge = []
            ext_shared_weight = 0.0
            for edge in comp:
                edge_ext_w = 0.0
                for nb in np.flatnonzero(weights[edge]):
                    if nb not in comp_set:
                        w = float(weights[edge, nb])
                        edge_ext_w += w
                        ext_shared_weight += w
                        ext_edges.append(edge)
                        ext_neighbors.append(int(nb))
                        ext_weights.append(w)
                ext_w_per_edge.append(edge_ext_w)
            ext_shared_weight += reg * len(comp) * (n - len(comp))
            pen_records = []
            for inc_tuple, nm_tuple in zip(self.pen_inc_lists, self.pen_nm_lists, strict=True):
                in_inc = any(edge in comp_set for edge in inc_tuple)
                in_nm = any(edge in comp_set for edge in nm_tuple)
                if in_inc or in_nm:
                    ext_inc = np.array([e for e in inc_tuple if e not in comp_set], dtype=np.int64)
                    ext_nm = np.array([e for e in nm_tuple if e not in comp_set], dtype=np.int64)
                    comp_nm_count = sum(1 for e in nm_tuple if e in comp_set)
                    pen_records.append((
                        np.array(inc_tuple, dtype=np.int64),
                        np.array(nm_tuple, dtype=np.int64),
                        in_inc, ext_inc, ext_nm, comp_nm_count,
                    ))
            rec = {
                "comp": comp_arr,
                "shared_groups": tuple(shared_groups),
                "int_left": np.array(internal_left, dtype=np.int64),
                "int_right": np.array(internal_right, dtype=np.int64),
                "int_w": np.array(internal_w, dtype=float),
                "ext_edge": np.array(ext_edges, dtype=np.int64),
                "ext_nb": np.array(ext_neighbors, dtype=np.int64),
                "ext_w": np.array(ext_weights, dtype=float),
                "ext_w_per_edge": np.array(ext_w_per_edge, dtype=float),
                "ext_shared_weight": ext_shared_weight,
                "pen_records": tuple(pen_records),
            }
            self._populate_comp_proj_records(rec)
            self._populate_comp_canopy_records(rec)
            records.append(rec)
        return tuple(records)

    def shared_bounds(self, layers):
        if not len(self.group_offsets):
            empty = np.empty(0, dtype=np.int64)
            return empty, empty
        incident_layers = layers[self.incidence_edges]
        low = np.minimum.reduceat(incident_layers, self.group_offsets)
        high = np.maximum.reduceat(incident_layers, self.group_offsets)
        return low, high

    def shared_spans(self, layers):
        low, high = self.shared_bounds(layers)
        return high - low

    def penetration_breakdown(self, layers, bounds=None):
        """Return (inclusive_total, strict_interior, boundary_coincidence) penetration counts."""
        if not len(self.pen_nonmember_edges):
            return 0, 0, 0
        low, high = self.shared_bounds(layers) if bounds is None else bounds
        v_low = low[self.penetration_groups][self.pen_group_pos]
        v_high = high[self.penetration_groups][self.pen_group_pos]
        f_layers = layers[self.pen_nonmember_edges]
        valid = v_low < v_high
        strict = int(np.count_nonzero(valid & (v_low < f_layers) & (f_layers < v_high)))
        boundary = int(np.count_nonzero(valid & ((f_layers == v_low) | (f_layers == v_high))))
        return strict + boundary, strict, boundary

    def penetration_count(self, layers, bounds=None):
        return self.penetration_breakdown(layers, bounds)[0]

    def strict_penetration_count(self, layers, bounds=None):
        return self.penetration_breakdown(layers, bounds)[1]

    def boundary_coincidence_count(self, layers, bounds=None):
        return self.penetration_breakdown(layers, bounds)[2]

    def active_penetration_count(self, layers, bounds=None):
        total, strict, _ = self.penetration_breakdown(layers, bounds)
        return strict if self.penetration_mode == "strict" else total

    def proj_raw_sum(self, layers):
        if self.proj_weight <= 0.0 or not len(self.proj_a):
            return 0
        req_cap = int(layers.max()) + 1
        if req_cap > self.proj_cap:
            self._ensure_proj_cap(req_cap)
        if self.proj_mode == "4dir":
            dz = np.abs(layers[self.proj_a] - layers[self.proj_b])
        else:
            dz = layers[self.proj_a] - layers[self.proj_b] + self.proj_offset
        return int(self.proj_table[self.proj_rows, dz].sum())

    def proj_penalty(self, layers):
        if self.proj_weight <= 0.0 or not len(self.proj_a):
            return 0.0
        return self.proj_scale * float(self.proj_raw_sum(layers))

    def _canopy_pair_costs_vec(self, u_arr, zu_arr, nb_arr, znb_arr, row_arr, is_left_arr):
        """Vectorized asymmetric canopy pair cost matching C++ canopy_pair_cost."""
        diff = zu_arr - znb_arr
        nonzero = diff != 0
        if not np.any(nonzero):
            return np.zeros(np.broadcast_shapes(zu_arr.shape, znb_arr.shape), dtype=np.float64)
        out = np.zeros(diff.shape, dtype=np.float64)
        d = np.abs(diff)
        areas = self.canopy_table[row_arr, d]
        u_above = diff > 0
        use_pos = u_above == (is_left_arr != 0)
        w = np.where(use_pos, self.canopy_w_pos[row_arr], self.canopy_w_neg[row_arr])
        lin = np.where(nonzero & (areas > 0.0), w * areas, 0.0)
        if self.canopy_eta > 0.0:
            low_edges = np.where(u_above, nb_arr, u_arr)
            rho = areas * self.edge_inv_proj_area[low_edges]
            out = lin * (1.0 + self.canopy_eta * rho)
        else:
            out = lin
        return out

    def canopy_raw_energy(self, layers):
        if self.canopy_weight <= 0.0 or not len(self.canopy_a):
            return 0.0
        req_cap = int(layers.max()) + 1
        if req_cap > self.canopy_cap:
            self._ensure_canopy_cap(req_cap)
        if not len(self.canopy_a):
            return 0.0
        za = layers[self.canopy_a]
        zb = layers[self.canopy_b]
        diff = za - zb
        nonzero = diff != 0
        if not np.any(nonzero):
            return 0.0
        rows = self.canopy_rows[nonzero]
        d = np.abs(diff[nonzero])
        areas = self.canopy_table[rows, d]
        a_above = diff[nonzero] > 0
        w = np.where(a_above, self.canopy_w_pos[nonzero], self.canopy_w_neg[nonzero])
        lin = w * areas
        if self.canopy_eta > 0.0:
            low_edges = np.where(a_above, self.canopy_b[nonzero], self.canopy_a[nonzero])
            rho = areas * self.edge_inv_proj_area[low_edges]
            return float(np.sum(lin * (1.0 + self.canopy_eta * rho)))
        return float(np.sum(lin))

    def canopy_penalty(self, layers):
        if self.canopy_weight <= 0.0 or not len(self.canopy_a):
            return 0.0
        return self.canopy_weight * self.canopy_raw_energy(layers)

    def value(self, layers):
        value = 0.0
        bounds = None
        if self.use_pillars or (self.config.gamma and len(self.pen_nonmember_edges)):
            bounds = self.shared_bounds(layers)
        if self.use_pillars:
            spans = bounds[1] - bounds[0]
            value = float(spans.sum())
            if self.degree_factor:
                value += self.degree_factor * float(np.dot(self.shared_degrees, spans * spans))
        if self.quadratic_factor:
            differences = layers[self.left] - layers[self.right]
            energy = float(np.dot(self.pair_weights, differences * differences))
            if self.config.reg:
                total = int(layers.sum())
                squared_gaps = self.problem.n * int(np.dot(layers, layers)) - total * total
                energy += self.config.reg * squared_gaps
            value += self.quadratic_factor * energy
        if self.config.gamma and len(self.pen_nonmember_edges):
            value += self.config.gamma * self.active_penetration_count(layers, bounds)
        if self.proj_weight > 0.0 and len(self.proj_a):
            value += self.proj_penalty(layers)
        if self.canopy_weight > 0.0:
            value += self.canopy_penalty(layers)
        return value

    def coordinate_deltas(self, layers, edge, targets):
        """Evaluate every permissible target relative to the current integer layer."""
        old = int(layers[edge])
        values = np.zeros(len(targets), dtype=float)
        if self.use_pillars:
            for others in self.coordinate_groups[edge]:
                levels = layers[others]
                low, high = int(levels.min()), int(levels.max())
                spans = np.maximum(high, targets) - np.minimum(low, targets)
                old_span = max(high, old) - min(low, old)
                values += spans - old_span
                if self.degree_factor:
                    values += self.degree_factor * (len(others) + 1) * (spans ** 2 - old_span ** 2)
        if self.quadratic_factor:
            row_weights = self.problem.regularized[edge]
            values += self.quadratic_factor * (targets - old) * (
                (targets + old) * self.problem.row_sums[edge] - 2 * np.dot(row_weights, layers)
            )
        if self.config.gamma:
            gamma = self.config.gamma
            strict = self.penetration_mode == "strict"
            for others, nm_arr in self.pen_incident_updates[edge]:
                levels = layers[others]
                ol, oh = int(levels.min()), int(levels.max())
                nf_layers = layers[nm_arr]
                old_low, old_high = min(ol, old), max(oh, old)
                if old_low < old_high:
                    old_mask = (
                        (nf_layers > old_low) & (nf_layers < old_high)
                        if strict else (nf_layers >= old_low) & (nf_layers <= old_high)
                    )
                    old_cnt = int(np.count_nonzero(old_mask))
                else:
                    old_cnt = 0
                new_low = np.minimum(ol, targets)
                new_high = np.maximum(oh, targets)
                valid_span = (new_low < new_high)[:, None]
                hits = (
                    valid_span & (nf_layers[None, :] > new_low[:, None]) & (nf_layers[None, :] < new_high[:, None])
                    if strict else
                    valid_span & (nf_layers[None, :] >= new_low[:, None]) & (nf_layers[None, :] <= new_high[:, None])
                )
                values += gamma * (np.count_nonzero(hits, axis=1) - old_cnt)
            for inc_arr in self.pen_nonmember_updates[edge]:
                inc_levels = layers[inc_arr]
                vl, vh = int(inc_levels.min()), int(inc_levels.max())
                if vl < vh:
                    if strict:
                        was_in = 1 if vl < old < vh else 0
                        in_mask = ((targets > vl) & (targets < vh)).astype(np.int64)
                    else:
                        was_in = 1 if vl <= old <= vh else 0
                        in_mask = ((targets >= vl) & (targets <= vh)).astype(np.int64)
                    values += gamma * (in_mask - was_in)
        if self.proj_weight > 0.0 and len(self.proj_a):
            req_cap = max(int(layers.max()), int(targets.max())) + 1
            if req_cap > self.proj_cap:
                self._ensure_proj_cap(req_cap)
            nbrs, rows, is_l = self._proj_adj_slices[edge]
            if len(nbrs):
                nb_layers = layers[nbrs]
                if self.proj_mode == "4dir":
                    old_dz = np.abs(old - nb_layers)
                    new_dz = np.abs(targets[:, None] - nb_layers[None, :])
                else:
                    signs = np.where(is_l > 0, 1, -1)
                    old_dz = signs * (old - nb_layers) + self.proj_offset
                    new_dz = signs[None, :] * (targets[:, None] - nb_layers[None, :]) + self.proj_offset
                old_sum = int(self.proj_table[rows, old_dz].sum())
                new_sums = self.proj_table[rows[None, :], new_dz].sum(axis=1)
                values += self.proj_scale * (new_sums - old_sum)
        if self.canopy_weight > 0.0:
            req_cap = max(int(layers.max()), int(targets.max())) + 1
            if req_cap > self.canopy_cap:
                self._ensure_canopy_cap(req_cap)
            if len(self.canopy_a):
                nbrs, rows, is_l = self._canopy_adj_slices[edge]
                if len(nbrs):
                    nb_layers = layers[nbrs]
                    u_old = np.full(len(nbrs), edge, dtype=np.int64)
                    old_costs = self._canopy_pair_costs_vec(
                        u_old, np.full(len(nbrs), old, dtype=np.int64),
                        nbrs, nb_layers, rows, is_l,
                    )
                    new_costs = self._canopy_pair_costs_vec(
                        u_old[None, :], targets[:, None],
                        nbrs[None, :], nb_layers[None, :], rows[None, :], is_l[None, :],
                    )
                    values += self.canopy_weight * (new_costs.sum(axis=1) - float(old_costs.sum()))
        return values

    def component_shift_deltas(self, layers, record, targets, total_layer_sum):
        """Evaluate moving all edges in one free component to each target layer."""
        deltas = np.zeros(len(targets), dtype=float)
        if self.use_pillars:
            for comp_in, ext, degree in record["shared_groups"]:
                comp_levels = layers[comp_in]
                if len(ext):
                    ext_levels = layers[ext]
                    ext_low, ext_high = int(ext_levels.min()), int(ext_levels.max())
                    old_low = min(ext_low, int(comp_levels.min()))
                    old_high = max(ext_high, int(comp_levels.max()))
                    new_spans = np.maximum(ext_high, targets) - np.minimum(ext_low, targets)
                else:
                    old_low, old_high = int(comp_levels.min()), int(comp_levels.max())
                    new_spans = np.zeros(len(targets), dtype=np.int64)
                old_span = old_high - old_low
                deltas += new_spans - old_span
                if self.degree_factor:
                    deltas += self.degree_factor * degree * (new_spans ** 2 - old_span ** 2)
        if self.quadratic_factor:
            comp = record["comp"]
            m = len(comp)
            comp_layers = layers[comp]
            comp_sum = int(comp_layers.sum())
            comp_sq = int(np.dot(comp_layers, comp_layers))
            ext_weighted = float(
                np.dot(record["ext_w"], layers[record["ext_nb"]]) if len(record["ext_nb"]) else 0.0
            )
            ext_weighted += self.config.reg * m * (total_layer_sum - comp_sum)
            old_term = 0.0
            if len(record["int_w"]):
                gaps = layers[record["int_left"]] - layers[record["int_right"]]
                old_term += float(np.dot(record["int_w"], gaps * gaps))
            if len(record["ext_nb"]):
                old_term += float(np.dot(record["ext_w_per_edge"], comp_layers * comp_layers))
                old_term -= 2.0 * float(
                    np.dot(record["ext_w"], layers[record["ext_edge"]] * layers[record["ext_nb"]])
                )
            if self.config.reg:
                old_term += self.config.reg * (
                    self.problem.n * comp_sq - comp_sum * (2 * total_layer_sum - comp_sum)
                )
            deltas += self.quadratic_factor * (
                record["ext_shared_weight"] * (targets * targets)
                - 2.0 * ext_weighted * targets
                - old_term
            )
        if self.config.gamma:
            gamma = self.config.gamma
            strict = self.penetration_mode == "strict"
            for inc_arr, nm_arr, in_inc, ext_inc, ext_nm, comp_nm_cnt in record["pen_records"]:
                inc_levels = layers[inc_arr]
                old_low, old_high = int(inc_levels.min()), int(inc_levels.max())
                nm_levels = layers[nm_arr]
                if old_low < old_high:
                    old_mask = (
                        (nm_levels > old_low) & (nm_levels < old_high)
                        if strict else (nm_levels >= old_low) & (nm_levels <= old_high)
                    )
                    old_cnt = int(np.count_nonzero(old_mask))
                else:
                    old_cnt = 0
                if in_inc:
                    if len(ext_inc):
                        el, eh = int(layers[ext_inc].min()), int(layers[ext_inc].max())
                        new_low = np.minimum(el, targets)
                        new_high = np.maximum(eh, targets)
                    else:
                        new_low = targets
                        new_high = targets
                else:
                    new_low = np.full(len(targets), old_low, dtype=np.int64)
                    new_high = np.full(len(targets), old_high, dtype=np.int64)
                valid_span = new_low < new_high
                new_cnts = np.zeros(len(targets), dtype=np.int64)
                if len(ext_nm):
                    ext_nm_levels = layers[ext_nm]
                    hits = (
                        valid_span[:, None] & (ext_nm_levels[None, :] > new_low[:, None]) & (ext_nm_levels[None, :] < new_high[:, None])
                        if strict else
                        valid_span[:, None] & (ext_nm_levels[None, :] >= new_low[:, None]) & (ext_nm_levels[None, :] <= new_high[:, None])
                    )
                    new_cnts += np.count_nonzero(hits, axis=1)
                if comp_nm_cnt:
                    hits_comp = (
                        valid_span & (targets > new_low) & (targets < new_high)
                        if strict else valid_span & (targets >= new_low) & (targets <= new_high)
                    )
                    new_cnts += comp_nm_cnt * hits_comp.astype(np.int64)
                deltas += gamma * (new_cnts - old_cnt)
        if self.proj_weight > 0.0 and len(self.proj_a):
            req_cap = max(int(layers.max()), int(targets.max())) + 1
            if req_cap > self.proj_cap:
                self._ensure_proj_cap(req_cap)
            int_u, int_v, int_r, int_l = record["proj_int"]
            ext_u, ext_v, ext_r, ext_l = record["proj_ext"]
            int_delta = 0
            if len(int_r):
                if self.proj_mode == "4dir":
                    old_dz = np.abs(layers[int_u] - layers[int_v])
                else:
                    signs = np.where(int_l > 0, 1, -1)
                    old_dz = signs * (layers[int_u] - layers[int_v]) + self.proj_offset
                old_int = int(self.proj_table[int_r, old_dz].sum())
                new_int = int(self.proj_table[int_r, self.proj_offset].sum())
                int_delta = new_int - old_int
            ext_deltas = np.zeros(len(targets), dtype=np.int64)
            if len(ext_r):
                ext_z = layers[ext_v]
                if self.proj_mode == "4dir":
                    old_dz = np.abs(layers[ext_u] - ext_z)
                    new_dz = np.abs(targets[:, None] - ext_z[None, :])
                else:
                    signs = np.where(ext_l > 0, 1, -1)
                    old_dz = signs * (layers[ext_u] - ext_z) + self.proj_offset
                    new_dz = signs[None, :] * (targets[:, None] - ext_z[None, :]) + self.proj_offset
                old_ext = int(self.proj_table[ext_r, old_dz].sum())
                new_ext = self.proj_table[ext_r[None, :], new_dz].sum(axis=1)
                ext_deltas = new_ext - old_ext
            if int_delta or len(ext_r):
                deltas += self.proj_scale * (int_delta + ext_deltas)
        if self.canopy_weight > 0.0:
            req_cap = max(int(layers.max()), int(targets.max())) + 1
            if req_cap > self.canopy_cap:
                self._ensure_canopy_cap(req_cap)
            if len(self.canopy_a):
                int_u, int_v, int_r, int_l = record["canopy_int"]
                ext_u, ext_v, ext_r, ext_l = record["canopy_ext"]
                int_delta = 0.0
                if len(int_r):
                    old_int = self._canopy_pair_costs_vec(
                        int_u, layers[int_u], int_v, layers[int_v], int_r, int_l,
                    )
                    int_delta = -float(old_int.sum())
                ext_deltas = np.zeros(len(targets), dtype=np.float64)
                if len(ext_r):
                    ext_z = layers[ext_v]
                    old_ext = self._canopy_pair_costs_vec(
                        ext_u, layers[ext_u], ext_v, ext_z, ext_r, ext_l,
                    )
                    new_ext = self._canopy_pair_costs_vec(
                        ext_u[None, :], targets[:, None],
                        ext_v[None, :], ext_z[None, :], ext_r[None, :], ext_l[None, :],
                    )
                    ext_deltas = new_ext.sum(axis=1) - float(old_ext.sum())
                if int_delta != 0.0 or len(ext_r):
                    deltas += self.canopy_weight * (int_delta + ext_deltas)
        return deltas

    def metrics(self, layers):
        result = layout_metrics(self.problem, layers)
        bounds = self.shared_bounds(layers)
        spans = np.zeros(len(self.incident), dtype=np.int64)
        spans[self.shared_vertices] = bounds[1] - bounds[0]
        penetration, strict_pen, boundary_pen = self.penetration_breakdown(layers, bounds)
        nodes = self.problem.data["nodes"]
        ranked = sorted(
            (index for index, degree in enumerate(self.constrained_degrees) if degree >= 2),
            key=lambda index: (-self.constrained_degrees[index], -self.degrees[index], index),
        )
        hubs = [
            {"node_id": nodes[index]["id"], "degree": int(self.degrees[index]),
             "constrained_degree": self.constrained_degrees[index], "span": int(spans[index])}
            for index in ranked[:5]
        ]
        result.update(
            layer_count=result["used_layer_count"],
            pillar_square_sum=int(np.dot(spans, spans)),
            degree_span_square_sum=int(np.dot(self.degrees, spans * spans)),
            pillar_penetration_count=penetration,
            strict_interior_penetration_count=strict_pen,
            boundary_layer_coincidence_count=boundary_pen,
            proj35_penalty=self.proj_penalty(layers),
            canopy_penalty=self.canopy_penalty(layers),
            top5_constrained_hub_mean_span=(sum(hub["span"] for hub in hubs) / len(hubs) if hubs else None),
            constrained_hubs=hubs,
        )
        if self.proj_weight > 0.0:
            raw_sum = self.proj_raw_sum(layers)
            if self.proj_mode == "4dir":
                result["proj35_4dir_mean_fp"] = 0.25 * float(raw_sum)
            else:
                result["proj35_az45_fp"] = raw_sum
        if self.canopy_weight > 0.0:
            result["canopy_occlusion_energy"] = self.canopy_raw_energy(layers)
        if result["pillar_length"] != int(spans.sum()):
            raise RuntimeError("Pillar lengths differ between proposal and report evaluation.")
        return result

    def reported_value(self, metrics):
        pillar = metrics["pillar_length"]
        quadratic = metrics["l2_scaled_qp"]
        values = {
            "pillar": pillar,
            "squared": quadratic,
            "hybrid": pillar + self.config.alpha * quadratic,
            "degree-span": pillar + self.config.beta * metrics["degree_span_square_sum"],
        }
        pen_count = (
            metrics["strict_interior_penetration_count"]
            if self.penetration_mode == "strict"
            else metrics["pillar_penetration_count"]
        )
        return (
            values[self.config.objective]
            + self.config.gamma * pen_count
            + metrics.get("proj35_penalty", 0.0)
            + metrics.get("canopy_penalty", 0.0)
        )


def insertion_permutation(layer_count, source, target):
    permutation = np.arange(layer_count)
    if source < target:
        permutation[source + 1:target + 1] -= 1
    else:
        permutation[target:source] += 1
    permutation[source] = target
    return permutation


def rectangle_sum(prefix, row_start, row_stop, col_start, col_stop):
    return ((prefix[row_stop, col_stop] - prefix[row_start, col_stop])
            - (prefix[row_stop, col_start] - prefix[row_start, col_start]))


class ShiftCosts:
    """Layer aggregates for insertions from one fixed search state."""

    @staticmethod
    def supported(objective, layer_count):
        if type(objective) is not Objective or not getattr(objective, "supports_shift_cache", True):
            return False
        if (
            objective.config.gamma > 0
            or objective.config.proj_weight > 0
            or getattr(objective.config, "canopy_weight", 0.0) > 0
            or objective.config.penetration_mode != "inclusive"
        ):
            return False
        return (
            layer_count ** 2 <= 250_000
            and layer_count * len(objective.shared_vertices) <= 1_000_000
            and 2 * objective.shared_weight_sum * max((layer_count - 1) ** 2, 2 * layer_count - 1) <= 2 ** 53
        )

    def __init__(self, objective, layers, layer_count):
        self.objective = objective
        self.layer_count = layer_count
        if objective.use_pillars and len(objective.shared_vertices):
            labels = layers[objective.incidence_edges]
            groups = objective.incidence_groups
            starts = objective.group_offsets
            self.low = np.minimum.reduceat(labels, starts)
            self.high = np.maximum.reduceat(labels, starts)
            self.second_low = np.minimum.reduceat(
                np.where(labels != self.low[groups], labels, layer_count), starts,
            )
            self.second_high = np.maximum.reduceat(
                np.where(labels != self.high[groups], labels, -1), starts,
            )
            self.member = np.zeros((layer_count, len(self.low)), dtype=bool)
            self.member[labels, groups] = True
            self.member[:, self.low == self.high] = False

        if objective.quadratic_factor:
            self.levels = np.arange(layer_count)
            self.population = np.bincount(layers, minlength=layer_count)
            bins = layers[objective.left] * layer_count + layers[objective.right]
            weight = np.bincount(
                bins, objective.pair_weights, minlength=layer_count ** 2,
            ).reshape(layer_count, layer_count)
            self.weight = weight + weight.T
            differences = self.levels[:, None] - self.levels
            self.shared_energy = float(np.sum(weight * differences ** 2))
            self.crossing = np.zeros((layer_count + 1, layer_count + 1))
            weights = self.weight * (2 * differences + 1)
            self.crossing[1:, 1:] = weights.cumsum(0).cumsum(1)

    def value(self, permutation, source, target):
        objective = self.objective
        value = 0.0
        if objective.use_pillars and len(objective.shared_vertices):
            spans = permutation[self.high] - permutation[self.low]
            affected = self.member[source]
            low, high = self.low[affected], self.high[affected]
            other_low = np.where(low == source, self.second_low[affected], low)
            other_high = np.where(high == source, self.second_high[affected], high)
            spans[affected] = (
                np.maximum(target, permutation[other_high]) - np.minimum(target, permutation[other_low])
            )
            value = float(spans.sum())
            if objective.degree_factor:
                value += objective.degree_factor * float(np.dot(objective.shared_degrees, spans * spans))

        if objective.quadratic_factor:
            before = source - self.levels
            after = target - permutation
            energy = self.shared_energy + float(np.dot(self.weight[source], after ** 2 - before ** 2))
            if source < target:
                translated_start, translated_stop = source + 1, target + 1
                outside_left, outside_right = source, target + 1
                crossing = self.crossing.T
            else:
                translated_start, translated_stop = target, source
                outside_left, outside_right = target, source + 1
                crossing = self.crossing
            energy += rectangle_sum(crossing, translated_start, translated_stop, 0, outside_left)
            energy += rectangle_sum(
                crossing, translated_start, translated_stop, outside_right, self.layer_count,
            )
            if objective.config.reg:
                total = int(np.dot(self.population, permutation))
                gaps = objective.problem.n * int(np.dot(self.population, permutation ** 2)) - total ** 2
                energy += objective.config.reg * gaps
            value += objective.quadratic_factor * energy
        return value


def past_deadline(deadline):
    return deadline is not None and time.perf_counter() >= deadline


def shift_free_components(objective, layers, cap, deadline=None):
    """Align multi-edge unconstrained components to single optimal layers."""
    layers = layers.copy()
    targets = np.arange(cap, dtype=np.int64)
    updates = 0
    total_sum = int(layers.sum())
    for record in objective._component_records:
        if past_deadline(deadline):
            return layers, updates
        deltas = objective.component_shift_deltas(layers, record, targets, total_sum)
        best_target = int(np.argmin(deltas))
        if deltas[best_target] < -IMPROVEMENT_TOLERANCE:
            comp = record["comp"]
            old_sum = int(layers[comp].sum())
            changed = int(np.count_nonzero(layers[comp] != best_target))
            layers[comp] = best_target
            total_sum += len(comp) * best_target - old_sum
            updates += changed
    return layers, updates


def sweep_free_edges_once(objective, layers, cap, deadline=None):
    """Run one sequential coordinate-descent sweep over unconstrained edges."""
    layers = layers.copy()
    targets = np.arange(cap, dtype=np.int64)
    updates = 0
    for component in objective.free_components:
        for edge in component:
            if past_deadline(deadline):
                return layers, updates
            deltas = objective.coordinate_deltas(layers, edge, targets)
            target = int(np.argmin(deltas))
            if deltas[target] < -IMPROVEMENT_TOLERANCE:
                layers[edge] = target
                updates += 1
    return layers, updates


def place_free_edges(objective, layers, cap, deadline=None, *, compact_result=True):
    """Sweep shared-vertex components using exact single-coordinate and block minimizers."""
    layers = layers.copy()
    updates = 0
    while not past_deadline(deadline):
        layers, sweep_updates = sweep_free_edges_once(objective, layers, cap, deadline)
        updates += sweep_updates
        layers, comp_updates = shift_free_components(objective, layers, cap, deadline)
        updates += comp_updates
        moved = bool(sweep_updates or comp_updates)
        if compact_result:
            compacted = compact(layers)
            if not moved and np.array_equal(layers, compacted):
                break
            layers = compacted
        elif not moved:
            break
    return (compact(layers) if compact_result else layers), updates


def propose(objective, layers, cap, move, rng, *, compact_result=True):
    if cap < 2:
        return None
    if move in ("swap", "shift"):
        source, target = rng.sample(range(cap), 2)
        if move == "swap":
            permutation = np.arange(cap)
            permutation[[source, target]] = [target, source]
        else:
            if not compact_result:
                if not np.any(layers == source):
                    return None
                permutation = insertion_permutation(cap, source, target)
            else:
                permutation = insertion_permutation(cap, source, target)
        candidate = permutation[layers]
    else:
        if not objective.constrained:
            return None
        adjacency = objective.problem.adjacency
        if move == "move":
            max_tries = min(MOVE_RETRY_LIMIT, len(objective.constrained))
            candidate = None
            for _ in range(max_tries):
                edge = rng.choice(objective.constrained)
                source = int(layers[edge])
                forbidden = {int(layers[neighbor]) for neighbor in adjacency[edge]}
                forbidden.add(source)
                legal = [level for level in range(cap) if level not in forbidden]
                if legal:
                    target = legal[rng.randrange(len(legal))]
                    candidate = layers.copy()
                    candidate[edge] = target
                    break
            if candidate is None:
                return None
        else:
            edge = rng.choice(objective.constrained)
            source = layers[edge]
            target = rng.randrange(cap - 1)
            if target >= source:
                target += 1
            candidate = layers.copy()
            chain_set = {edge}
            queue = deque([edge])
            while queue:
                index = queue.popleft()
                for neighbor in adjacency[index]:
                    if neighbor not in chain_set and layers[neighbor] in (source, target):
                        chain_set.add(neighbor)
                        queue.append(neighbor)
            indices = list(chain_set)
            candidate[indices] = source + target - layers[indices]
    if compact_result:
        return compact(candidate)
    return None if np.array_equal(candidate, layers) else candidate


def check_layout(problem, layers, cap):
    if (layers.shape != (problem.n,) or layers.min() != 0 or layers.max() >= cap
            or not np.array_equal(layers, compact(layers))):
        raise RuntimeError("Invalid layout dimensions or noncompact layer coordinates.")
    if np.any(layers[problem.edges[:, 0]] == layers[problem.edges[:, 1]]):
        raise RuntimeError("Proposed layout violates overlap separation.")


def record_improvement(trajectory, layers, value, step, started_at):
    trajectory.append({
        "iteration": step,
        "elapsed_seconds": time.perf_counter() - started_at,
        "optimized_value": value,
        "used_layer_count": int(layers.max()) + 1,
    })


def better(layers, value, incumbent, incumbent_value):
    return value < incumbent_value - IMPROVEMENT_TOLERANCE or (
        value <= incumbent_value and layers.max() < incumbent.max()
    )


def pick_weighted_move(moves, weights, total_weight, rng):
    draw = rng.randrange(total_weight)
    cumulative = 0
    for move, weight in zip(moves, weights, strict=True):
        cumulative += weight
        if draw < cumulative:
            return move
    return moves[-1]


def _build_kempe_candidate(adjacency, layers, seed_edge, source, target):
    candidate = layers.copy()
    chain_set = {seed_edge}
    queue = deque([seed_edge])
    while queue:
        index = queue.popleft()
        for neighbor in adjacency[index]:
            if neighbor not in chain_set and layers[neighbor] in (source, target):
                chain_set.add(neighbor)
                queue.append(neighbor)
    indices = list(chain_set)
    candidate[indices] = source + target - layers[indices]
    return candidate


def _in_pen_py(z: int, lo: int, hi: int, strict: bool) -> bool:
    return (lo < hi) and ((lo < z < hi) if strict else (lo <= z <= hi))


def _refresh_python_hotspots(objective: Objective, layers, config: Config):
    """Build top-M canopy/hub hotspots and active piercing events for Python Guided SA."""
    top_m = config.guided_top_m
    mask = config.guided_ops_mask

    canopy_hotspots = []
    canopy_prefix = []
    if (mask & 1) and objective.canopy_weight > 0.0 and len(objective.canopy_a):
        za = layers[objective.canopy_a]
        zb = layers[objective.canopy_b]
        diff = za - zb
        nonzero = np.flatnonzero(diff != 0)
        if len(nonzero):
            rows = objective.canopy_rows[nonzero]
            d = np.abs(diff[nonzero])
            areas = objective.canopy_table[rows, d]
            a_above = diff[nonzero] > 0
            w = np.where(a_above, objective.canopy_w_pos[nonzero], objective.canopy_w_neg[nonzero])
            costs = w * areas
            if objective.canopy_eta > 0.0:
                low_e = np.where(a_above, objective.canopy_b[nonzero], objective.canopy_a[nonzero])
                costs = costs * (1.0 + objective.canopy_eta * (areas * objective.edge_inv_proj_area[low_e]))
            pos_idx = np.flatnonzero(costs > 1e-12)
            if len(pos_idx):
                order = pos_idx[np.argsort(-costs[pos_idx])[:top_m]]
                acc = 0.0
                for idx in order.tolist():
                    r = int(nonzero[idx])
                    ea, eb = int(objective.canopy_a[r]), int(objective.canopy_b[r])
                    top_e, bot_e = (ea, eb) if int(za[r]) > int(zb[r]) else (eb, ea)
                    wt = float(costs[idx])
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


def _sample_prefix_py(prefix, rng) -> int:
    target = rng.random() * prefix[-1]
    lo, hi = 0, len(prefix) - 1
    while lo < hi:
        mid = (lo + hi) // 2
        if prefix[mid] <= target:
            lo = mid + 1
        else:
            hi = mid
    return lo


def _pick_active_guided_op_py(hotspots, mask: int, rng) -> int:
    active = []
    if (mask & 1) and hotspots["canopy"]:
        active.append(0)
    if (mask & 2) and hotspots["hub"]:
        active.append(1)
    if (mask & 4) and hotspots["piercing"]:
        active.append(2)
    if not active:
        return -1
    return active[0] if len(active) == 1 else active[rng.randrange(len(active))]


def _propose_guided_py(objective: Objective, layers, cap: int, op: int, hotspots, rng):
    if cap < 2:
        return None
    adjacency = objective.problem.adjacency
    if op == 0:  # Canopy-Flip
        c_list = hotspots["canopy"]
        c_pref = hotspots["canopy_prefix"]
        if not c_list:
            return None
        for _ in range(MOVE_RETRY_LIMIT):
            top_e, bot_e, _ = c_list[_sample_prefix_py(c_pref, rng)]
            z_top, z_bot = int(layers[top_e]), int(layers[bot_e])
            if z_top == z_bot:
                continue
            if z_top < z_bot:
                top_e, bot_e = bot_e, top_e
                z_top, z_bot = z_bot, z_top
            if rng.random() < 0.5:
                forb_top = {int(layers[nb]) for nb in adjacency[top_e]} | {z_top}
                evade_top = [lv for lv in range(0, z_bot + 1) if lv not in forb_top]
                forb_bot = {int(layers[nb]) for nb in adjacency[bot_e]} | {z_bot}
                evade_bot = [lv for lv in range(z_top, cap) if lv not in forb_bot]
                if evade_top or evade_bot:
                    move_top = (rng.random() < 0.5) if (evade_top and evade_bot) else bool(evade_top)
                    edge = top_e if move_top else bot_e
                    cands = evade_top if move_top else evade_bot
                    target = cands[rng.randrange(len(cands))]
                    if target != int(layers[edge]):
                        cand = layers.copy()
                        cand[edge] = target
                        return cand
            return _build_kempe_candidate(adjacency, layers, top_e, z_top, z_bot)
        return None

    if op == 1:  # Hub-Squeeze
        h_list = hotspots["hub"]
        h_pref = hotspots["hub_prefix"]
        if not h_list:
            return None
        for _ in range(MOVE_RETRY_LIMIT):
            node_idx, _ = h_list[_sample_prefix_py(h_pref, rng)]
            inc = objective.incident[node_idx]
            levels = [int(layers[e]) for e in inc]
            lo, hi = min(levels), max(levels)
            if lo >= hi:
                continue
            lo_edges = [e for e, lv in zip(inc, levels, strict=True) if lv == lo]
            hi_edges = [e for e, lv in zip(inc, levels, strict=True) if lv == hi]
            if len(hi_edges) == 1 and len(lo_edges) > 1:
                pick_hi = rng.random() < 0.75
            elif len(lo_edges) == 1 and len(hi_edges) > 1:
                pick_hi = rng.random() < 0.25
            else:
                pick_hi = rng.random() < 0.5
            side = hi_edges if pick_hi else lo_edges
            edge = side[rng.randrange(len(side))]
            old_z = int(layers[edge])
            r_lo, r_hi = (lo, hi - 1) if pick_hi else (lo + 1, hi)
            forb = {int(layers[nb]) for nb in adjacency[edge]} | {old_z}
            legal = [lv for lv in range(r_lo, r_hi + 1) if lv not in forb]
            if legal and rng.random() < 0.70:
                cand = layers.copy()
                cand[edge] = legal[rng.randrange(len(legal))]
                return cand
            target = r_lo + rng.randrange(r_hi - r_lo + 1)
            if target != old_z:
                return _build_kempe_candidate(adjacency, layers, edge, old_z, target)
        return None

    # op == 2: Piercing-Escape
    p_list = hotspots["piercing"]
    if not p_list:
        return None
    strict = objective.penetration_mode == "strict"
    for _ in range(MOVE_RETRY_LIMIT):
        p_idx, f = p_list[rng.randrange(len(p_list))]
        inc = objective.pen_inc_lists[p_idx]
        levels = [int(layers[e]) for e in inc]
        lo, hi = min(levels), max(levels)
        z_f = int(layers[f])
        if not _in_pen_py(z_f, lo, hi, strict):
            continue
        if rng.random() < 0.70:
            forb = {int(layers[nb]) for nb in adjacency[f]} | {z_f}
            outside_legal = [
                lv for lv in range(cap)
                if lv not in forb and not _in_pen_py(lv, lo, hi, strict)
            ]
            if outside_legal:
                below = [lv for lv in outside_legal if lv < z_f]
                above = [lv for lv in outside_legal if lv > z_f]
                target = outside_legal[rng.randrange(len(outside_legal))]
                if (below or above) and rng.random() < 0.70:
                    if below and above:
                        target = below[-1] if rng.random() < 0.5 else above[0]
                    else:
                        target = below[-1] if below else above[0]
                cand = layers.copy()
                cand[f] = target
                return cand
            near_below = next((lv for lv in range(z_f - 1, -1, -1) if not _in_pen_py(lv, lo, hi, strict)), -1)
            near_above = next((lv for lv in range(z_f + 1, cap) if not _in_pen_py(lv, lo, hi, strict)), -1)
            if near_below >= 0 or near_above >= 0:
                if near_below >= 0 and near_above >= 0:
                    target = near_below if rng.random() < 0.5 else near_above
                else:
                    target = near_below if near_below >= 0 else near_above
                return _build_kempe_candidate(adjacency, layers, f, z_f, target)
        lo_edges = [e for e, lv in zip(inc, levels, strict=True) if lv == lo]
        hi_edges = [e for e, lv in zip(inc, levels, strict=True) if lv == hi]
        pick_hi = rng.random() < 0.5
        side = hi_edges if pick_hi else lo_edges
        edge = side[rng.randrange(len(side))]
        old_z = int(layers[edge])
        r_lo, r_hi = (lo, hi - 1) if pick_hi else (lo + 1, hi)
        if pick_hi:
            tight = min(hi - 1, z_f if strict else z_f - 1)
            if tight >= lo:
                r_hi = tight
        else:
            tight = max(lo + 1, z_f if strict else z_f + 1)
            if tight <= hi:
                r_lo = tight
        forb = {int(layers[nb]) for nb in adjacency[edge]} | {old_z}
        legal = [lv for lv in range(r_lo, r_hi + 1) if lv not in forb]
        if legal:
            cand = layers.copy()
            cand[edge] = legal[rng.randrange(len(legal))]
            return cand
        target = r_lo + rng.randrange(r_hi - r_lo + 1)
        if target != old_z:
            return _build_kempe_candidate(adjacency, layers, edge, old_z, target)
    return None


def calibrate_temperature(objective, layers, current_value, cap, config, is_warm_start, rng, deadline, *, hotspots=None):
    reheat = config.warm_start_reheat_ratio if is_warm_start else 1.0
    if config.initial_temperature is not None:
        return max(1e-3, config.initial_temperature * reheat)
    moves = config.moves
    weights = config.resolved_move_weights
    total_weight = sum(weights)
    max_attempts = max(64, 4 * config.temperature_samples)
    has_guided = config.guided_prob > 0.0 and config.guided_ops_mask != 0 and hotspots is not None
    pos_deltas = []
    for _ in range(max_attempts):
        if past_deadline(deadline):
            break
        guided_op = -1
        if has_guided and rng.random() < config.guided_prob:
            guided_op = _pick_active_guided_op_py(hotspots, config.guided_ops_mask, rng)
        if guided_op >= 0:
            candidate = _propose_guided_py(objective, layers, cap, guided_op, hotspots, rng)
        else:
            move = pick_weighted_move(moves, weights, total_weight, rng)
            candidate = propose(objective, layers, cap, move, rng, compact_result=False)
        if candidate is None:
            continue
        delta = objective.value(candidate) - current_value
        if delta > IMPROVEMENT_TOLERANCE:
            pos_deltas.append(delta)
            if len(pos_deltas) >= config.temperature_samples:
                break
    if not pos_deltas:
        return 1e-3
    target_acc = config.target_acceptance * reheat
    lo = 1e-9
    hi = max(pos_deltas) / max(1e-9, -math.log(target_acc)) * 2.0 + 1.0
    count = len(pos_deltas)
    for _ in range(48):
        mid = 0.5 * (lo + hi)
        acc = sum(math.exp(-d / mid) for d in pos_deltas) / count
        if acc < target_acc:
            lo = mid
        else:
            hi = mid
    return max(1e-3, 0.5 * (lo + hi))


def search_stage(objective, initial, cap, budget, first_iteration, rng, started_at, deadline, *, is_warm_start=False):
    config = objective.config
    stage_start = time.perf_counter()
    best = initial
    best_value = objective.value(best)
    iterations = updates = 0
    trajectory = []
    record_improvement(trajectory, best, best_value, first_iteration, started_at)

    if config.refine_free_edges:
        best, updates = place_free_edges(objective, best, cap, deadline)
        refined_value = objective.value(best)
        if better(best, refined_value, initial, best_value):
            record_improvement(trajectory, best, refined_value, first_iteration, started_at)
        best_value = refined_value

    current, current_value = best.copy(), best_value
    shift_costs = None
    shift_candidates = 0
    has_guided = config.guided_prob > 0.0 and config.guided_ops_mask != 0
    hotspots = _refresh_python_hotspots(objective, current, config) if (has_guided and budget > 0) else None
    start_temperature = (
        calibrate_temperature(
            objective, current, current_value, cap, config, is_warm_start, rng, deadline,
            hotspots=hotspots,
        )
        if budget > 0 else 0.0
    )
    moves = config.moves
    weights = config.resolved_move_weights
    total_weight = sum(weights)
    move_stats = {move: {"attempted": 0, "evaluated": 0, "accepted": 0} for move in moves}
    guided_stats = {name: {"attempted": 0, "evaluated": 0, "accepted": 0} for name in GUIDED_MOVES}
    accepts_since_refresh = 0
    iters_since_refresh = 0
    for index in range(budget):
        if past_deadline(deadline):
            break
        iterations += 1
        if has_guided and (
            accepts_since_refresh >= config.guided_refresh_accepts
            or iters_since_refresh >= config.guided_refresh_iters
        ):
            hotspots = _refresh_python_hotspots(objective, current, config)
            accepts_since_refresh = 0
            iters_since_refresh = 0
        iters_since_refresh += 1

        guided_op = -1
        if has_guided and rng.random() < config.guided_prob:
            guided_op = _pick_active_guided_op_py(hotspots, config.guided_ops_mask, rng)

        if guided_op >= 0:
            stats = guided_stats[GUIDED_MOVES[guided_op]]
            stats["attempted"] += 1
            candidate = _propose_guided_py(objective, current, cap, guided_op, hotspots, rng)
            if candidate is None:
                continue
            value = objective.value(candidate)
        else:
            move = pick_weighted_move(moves, weights, total_weight, rng)
            stats = move_stats[move]
            stats["attempted"] += 1
            if move == "shift" and cap >= 2:
                source, target = rng.sample(range(cap), 2)
                if not np.any(current == source):
                    continue
                permutation = insertion_permutation(cap, source, target)
                candidate = permutation[current]
                if np.array_equal(candidate, current):
                    continue
                shift_candidates += 1
                if shift_candidates == SHIFT_CACHE_AFTER and ShiftCosts.supported(objective, cap):
                    shift_costs = ShiftCosts(objective, current, cap)
                value = (objective.value(candidate) if shift_costs is None
                         else shift_costs.value(permutation, source, target))
            else:
                candidate = propose(objective, current, cap, move, rng, compact_result=False)
                if candidate is None:
                    continue
                value = objective.value(candidate)
        stats["evaluated"] += 1
        delta = value - current_value
        temperature = start_temperature * 0.001 ** (index / max(1, budget - 1))
        if delta <= 0 or rng.random() < math.exp(-delta / temperature):
            stats["accepted"] += 1
            current, current_value = candidate, value
            accepts_since_refresh += 1
            shift_costs = None
            shift_candidates = 0
            comp_cur = compact(current)
            comp_val = current_value if np.array_equal(comp_cur, current) else objective.value(comp_cur)
            if better(comp_cur, comp_val, best, best_value):
                best, best_value = comp_cur, comp_val
                record_improvement(trajectory, best, best_value, first_iteration + iterations, started_at)

        if config.refine_free_edges and config.free_update_interval > 0 and (index + 1) % config.free_update_interval == 0:
            refined_cur, sweep_upd = sweep_free_edges_once(objective, current, cap, deadline)
            comp_upd = 0
            if (index + 1) % (10 * config.free_update_interval) == 0:
                refined_cur, comp_upd = shift_free_components(objective, refined_cur, cap, deadline)
            step_upd = sweep_upd + comp_upd
            if step_upd:
                updates += step_upd
                current = refined_cur
                current_value = objective.value(current)
                if has_guided:
                    accepts_since_refresh = config.guided_refresh_accepts
                shift_costs = None
                shift_candidates = 0
                comp_cur = compact(current)
                comp_val = current_value if np.array_equal(comp_cur, current) else objective.value(comp_cur)
                if better(comp_cur, comp_val, best, best_value):
                    best, best_value = comp_cur, comp_val
                    record_improvement(trajectory, best, best_value, first_iteration + iterations, started_at)

    if config.refine_free_edges and iterations:
        refined, last_updates = place_free_edges(objective, best, cap, deadline)
        updates += last_updates
        refined_value = objective.value(refined)
        if better(refined, refined_value, best, best_value):
            best, best_value = refined, refined_value
            record_improvement(trajectory, best, best_value, first_iteration + iterations, started_at)

    stage_stats = {
        "iterations": iterations,
        "elapsed_seconds": time.perf_counter() - stage_start,
        "trajectory": trajectory,
        "moves": move_stats,
        "free_coordinate_updates": updates,
        "start_temperature": start_temperature,
    }
    if config.guided_prob > 0.0:
        stage_stats["guided_moves"] = guided_stats
    return finish_stage(objective, initial, best, best_value, cap, budget, deadline, stage_stats)


def finish_stage(objective, initial, best, best_value, cap, budget, deadline, stats, timed_out=False):
    check_layout(objective.problem, best, cap)
    metrics = objective.metrics(best)
    reported_value = objective.reported_value(metrics)
    if not math.isclose(best_value, reported_value, rel_tol=1e-10, abs_tol=1e-8):
        raise RuntimeError("Proposal objective differs from the reported metric.")
    if timed_out or past_deadline(deadline):
        reason = "time_budget"
    else:
        reason = "iteration_budget" if objective.config.method == "anneal" else "initialization_only"
    return best, {
        "cap": cap,
        "initial_layers": initial.tolist(),
        "layers": best.tolist(),
        "iteration_budget": budget,
        "termination_reason": reason,
        "optimized_value": reported_value,
        "metrics": metrics,
        **stats,
    }


class NativeSearchV2:
    """Bridge all v2 search capabilities (adaptive T0, P(z), weights) to C++."""

    def __init__(self, objective: Objective, moves, library_path):
        path = Path(library_path).resolve(strict=True)
        self.library = CDLL(str(path))
        self.search = self.library.compact_search_v2
        self.search.argtypes = (POINTER(SearchInputV2), POINTER(SearchOutputV2))
        self.search.restype = c_int32
        if max(objective.problem.n, len(objective.left)) > INT32_MAX:
            raise ValueError("Native search index capacity exceeded.")
        groups = tuple(objective.incident[index] for index in objective.shared_vertices)
        adj_offsets, adj = row_arrays(tuple(sorted(row) for row in objective.problem.adjacency))
        group_offsets, incidence = row_arrays(groups)
        component_offsets, free_edges = row_arrays(objective.free_components)
        pen_inc_offsets, pen_inc_edges = row_arrays(objective.pen_inc_lists)
        pen_nm_offsets, pen_nm_edges = row_arrays(objective.pen_nm_lists)
        left = np.ascontiguousarray(objective.left, dtype=np.int32)
        right = np.ascontiguousarray(objective.right, dtype=np.int32)
        weights = np.ascontiguousarray(objective.pair_weights, dtype=np.float64)
        self.move_names = moves
        self.selected_moves = objective.config.moves
        move_ids = np.array([moves.index(move) for move in self.selected_moves], dtype=np.int32)
        move_weights = np.array(objective.config.resolved_move_weights, dtype=np.int32)
        self.flags = int(objective.use_pillars) | (int(objective.config.refine_free_edges) << 1)
        self.config = objective.config
        self.factors = (
            objective.quadratic_factor,
            objective.config.reg,
            objective.degree_factor,
            objective.config.gamma,
        )
        self.graph = (
            adj_offsets, adj, group_offsets, incidence, len(groups), len(left),
            left, right, weights, len(move_ids), move_ids, move_weights,
            len(objective.free_components), component_offsets, free_edges,
            len(objective.pen_inc_lists), pen_inc_offsets, pen_inc_edges,
            pen_nm_offsets, pen_nm_edges,
        )

    def run(self, initial, cap, budget, first_iteration, rng, started_at, deadline, *, is_warm_start=False):
        stage_start = time.perf_counter()
        trace = []
        callback_errors = []

        @Record
        def record(iteration, layers, value, seconds):
            try:
                trace.append({
                    "iteration": first_iteration + iteration,
                    "elapsed_seconds": native_offset + seconds,
                    "optimized_value": value,
                    "used_layer_count": layers,
                })
            except BaseException as error:
                callback_errors.append(error)

        @RandBelow
        def randbelow(limit):
            try:
                if not callback_errors:
                    return rng.randrange(limit)
            except BaseException as error:
                callback_errors.append(error)
            return (1 << 32) - 1

        @Random
        def random_cb():
            try:
                if not callback_errors:
                    return rng.random()
            except BaseException as error:
                callback_errors.append(error)
            return float("nan")

        source = np.ascontiguousarray(initial, dtype=np.int32)
        destination = np.empty_like(source)
        stats = np.zeros((3, len(self.move_names)), dtype=np.int32)
        graph_ptrs = [
            entry.ctypes.data_as(DoublePointer if entry.dtype == np.float64 else IntPointer)
            if isinstance(entry, np.ndarray) else entry
            for entry in self.graph
        ]
        native_start = time.perf_counter()
        native_offset = native_start - started_at
        remaining = -1.0 if deadline is None else max(0.0, deadline - native_start)
        init_temp = -1.0 if self.config.initial_temperature is None else float(self.config.initial_temperature)
        request = SearchInputV2(
            len(source), cap, budget, self.flags,
            *self.factors, remaining,
            self.config.target_acceptance, init_temp, self.config.warm_start_reheat_ratio,
            self.config.temperature_samples, self.config.free_update_interval,
            int(is_warm_start),
            source.ctypes.data_as(IntPointer),
            *graph_ptrs,
            randbelow, random_cb, record,
        )
        response = SearchOutputV2(
            destination.ctypes.data_as(IntPointer), 0, 0, 0, 0.0, 0.0,
            *(row.ctypes.data_as(IntPointer) for row in stats),
        )
        code = self.search(byref(request), byref(response))
        if callback_errors:
            raise callback_errors[0]
        if code:
            raise RuntimeError(f"Native search failed with status {code}.")
        if not trace:
            raise RuntimeError("Native search returned no initial trajectory point.")
        move_stats = {
            move: dict(zip(("attempted", "evaluated", "accepted"),
                           stats[:, self.move_names.index(move)].tolist(), strict=True))
            for move in self.selected_moves
        }
        return destination.astype(np.int64), {
            "iterations": response.iterations,
            "free_coordinate_updates": response.updates,
            "trajectory": trace,
            "moves": move_stats,
            "elapsed_seconds": time.perf_counter() - stage_start,
            "start_temperature": response.start_temperature,
        }, response.value, bool(response.timed_out)


class NativeSearchV3:
    """Bridge all v3 search capabilities (v2 + CSR proj35_4dir/single + penetration mode) to C++."""

    def __init__(self, objective: Objective, moves, library_path):
        path = Path(library_path).resolve(strict=True)
        self.library = CDLL(str(path))
        self.search = self.library.compact_search_v3
        self.search.argtypes = (POINTER(SearchInputV3), POINTER(SearchOutputV2))
        self.search.restype = c_int32
        if max(objective.problem.n, len(objective.left), len(objective.proj_a)) > INT32_MAX:
            raise ValueError("Native search index capacity exceeded.")
        groups = tuple(objective.incident[index] for index in objective.shared_vertices)
        adj_offsets, adj = row_arrays(tuple(sorted(row) for row in objective.problem.adjacency))
        group_offsets, incidence = row_arrays(groups)
        component_offsets, free_edges = row_arrays(objective.free_components)
        pen_inc_offsets, pen_inc_edges = row_arrays(objective.pen_inc_lists)
        pen_nm_offsets, pen_nm_edges = row_arrays(objective.pen_nm_lists)
        left = np.ascontiguousarray(objective.left, dtype=np.int32)
        right = np.ascontiguousarray(objective.right, dtype=np.int32)
        weights = np.ascontiguousarray(objective.pair_weights, dtype=np.float64)
        proj_adj_offsets = np.ascontiguousarray(objective.proj_adj_offsets, dtype=np.int32)
        proj_adj_neighbors = np.ascontiguousarray(objective.proj_adj_neighbors, dtype=np.int32)
        proj_adj_row = np.ascontiguousarray(objective.proj_adj_row, dtype=np.int32)
        proj_adj_is_left = np.ascontiguousarray(objective.proj_adj_is_left, dtype=np.int32)
        proj_table = np.ascontiguousarray(objective.proj_table, dtype=np.int32)
        self.move_names = moves
        self.selected_moves = objective.config.moves
        move_ids = np.array([moves.index(move) for move in self.selected_moves], dtype=np.int32)
        move_weights = np.array(objective.config.resolved_move_weights, dtype=np.int32)
        self.flags = int(objective.use_pillars) | (int(objective.config.refine_free_edges) << 1)
        self.config = objective.config
        self.factors = (
            objective.quadratic_factor,
            objective.config.reg,
            objective.degree_factor,
            objective.config.gamma,
        )
        self.penetration_mode = 1 if objective.penetration_mode == "strict" else 0
        self.proj_params = (
            objective.proj_weight,
            0 if objective.proj_mode == "4dir" else 1,
            int(proj_table.shape[1]) if proj_table.ndim == 2 else 1,
            int(objective.proj_offset),
            len(objective.proj_a),
        )
        self.graph = (
            adj_offsets, adj, group_offsets, incidence, len(groups), len(left),
            left, right, weights, len(move_ids), move_ids, move_weights,
            len(objective.free_components), component_offsets, free_edges,
            len(objective.pen_inc_lists), pen_inc_offsets, pen_inc_edges,
            pen_nm_offsets, pen_nm_edges,
        )
        self.proj_arrays = (
            proj_adj_offsets, proj_adj_neighbors, proj_adj_row, proj_adj_is_left, proj_table,
        )

    def run(self, initial, cap, budget, first_iteration, rng, started_at, deadline, *, is_warm_start=False):
        stage_start = time.perf_counter()
        trace = []
        callback_errors = []

        @Record
        def record(iteration, layers, value, seconds):
            try:
                trace.append({
                    "iteration": first_iteration + iteration,
                    "elapsed_seconds": native_offset + seconds,
                    "optimized_value": value,
                    "used_layer_count": layers,
                })
            except BaseException as error:
                callback_errors.append(error)

        @RandBelow
        def randbelow(limit):
            try:
                if not callback_errors:
                    return rng.randrange(limit)
            except BaseException as error:
                callback_errors.append(error)
            return (1 << 32) - 1

        @Random
        def random_cb():
            try:
                if not callback_errors:
                    return rng.random()
            except BaseException as error:
                callback_errors.append(error)
            return float("nan")

        source = np.ascontiguousarray(initial, dtype=np.int32)
        destination = np.empty_like(source)
        stats = np.zeros((3, len(self.move_names)), dtype=np.int32)
        graph_ptrs = [
            entry.ctypes.data_as(DoublePointer if entry.dtype == np.float64 else IntPointer)
            if isinstance(entry, np.ndarray) else entry
            for entry in self.graph
        ]
        proj_ptrs = [
            entry.ctypes.data_as(IntPointer)
            for entry in self.proj_arrays
        ]
        native_start = time.perf_counter()
        native_offset = native_start - started_at
        remaining = -1.0 if deadline is None else max(0.0, deadline - native_start)
        init_temp = -1.0 if self.config.initial_temperature is None else float(self.config.initial_temperature)
        request = SearchInputV3(
            len(source), cap, budget, self.flags,
            *self.factors, remaining,
            self.config.target_acceptance, init_temp, self.config.warm_start_reheat_ratio,
            self.config.temperature_samples, self.config.free_update_interval,
            int(is_warm_start),
            source.ctypes.data_as(IntPointer),
            *graph_ptrs,
            self.penetration_mode,
            *self.proj_params,
            *proj_ptrs,
            randbelow, random_cb, record,
        )
        response = SearchOutputV2(
            destination.ctypes.data_as(IntPointer), 0, 0, 0, 0.0, 0.0,
            *(row.ctypes.data_as(IntPointer) for row in stats),
        )
        code = self.search(byref(request), byref(response))
        if callback_errors:
            raise callback_errors[0]
        if code:
            raise RuntimeError(f"Native search failed with status {code}.")
        if not trace:
            raise RuntimeError("Native search returned no initial trajectory point.")
        move_stats = {
            move: dict(zip(("attempted", "evaluated", "accepted"),
                           stats[:, self.move_names.index(move)].tolist(), strict=True))
            for move in self.selected_moves
        }
        return destination.astype(np.int64), {
            "iterations": response.iterations,
            "free_coordinate_updates": response.updates,
            "trajectory": trace,
            "moves": move_stats,
            "elapsed_seconds": time.perf_counter() - stage_start,
            "start_temperature": response.start_temperature,
        }, response.value, bool(response.timed_out)


class NativeSearchV4:
    """Bridge all v4 search capabilities (v3 + Canopy-Free Omega_asym + Guided SA) to C++."""

    def __init__(self, objective: Objective, moves, library_path):
        path = Path(library_path).resolve(strict=True)
        self.library = CDLL(str(path))
        self.search = self.library.compact_search_v4
        self.search.argtypes = (POINTER(SearchInputV4), POINTER(SearchOutputV4))
        self.search.restype = c_int32
        if max(objective.problem.n, len(objective.left), len(objective.proj_a), len(objective.canopy_a)) > INT32_MAX:
            raise ValueError("Native search index capacity exceeded.")
        groups = tuple(objective.incident[index] for index in objective.shared_vertices)
        adj_offsets, adj = row_arrays(tuple(sorted(row) for row in objective.problem.adjacency))
        group_offsets, incidence = row_arrays(groups)
        component_offsets, free_edges = row_arrays(objective.free_components)
        pen_inc_offsets, pen_inc_edges = row_arrays(objective.pen_inc_lists)
        pen_nm_offsets, pen_nm_edges = row_arrays(objective.pen_nm_lists)
        left = np.ascontiguousarray(objective.left, dtype=np.int32)
        right = np.ascontiguousarray(objective.right, dtype=np.int32)
        weights = np.ascontiguousarray(objective.pair_weights, dtype=np.float64)
        proj_adj_offsets = np.ascontiguousarray(objective.proj_adj_offsets, dtype=np.int32)
        proj_adj_neighbors = np.ascontiguousarray(objective.proj_adj_neighbors, dtype=np.int32)
        proj_adj_row = np.ascontiguousarray(objective.proj_adj_row, dtype=np.int32)
        proj_adj_is_left = np.ascontiguousarray(objective.proj_adj_is_left, dtype=np.int32)
        proj_table = np.ascontiguousarray(objective.proj_table, dtype=np.int32)
        canopy_adj_offsets = (
            np.ascontiguousarray(objective.canopy_adj_offsets, dtype=np.int32)
            if len(objective.canopy_adj_offsets) == objective.problem.n + 1
            else np.zeros(objective.problem.n + 1, dtype=np.int32)
        )
        canopy_adj_neighbors = np.ascontiguousarray(objective.canopy_adj_neighbors, dtype=np.int32)
        canopy_adj_row = np.ascontiguousarray(objective.canopy_adj_row, dtype=np.int32)
        canopy_adj_is_left = np.ascontiguousarray(objective.canopy_adj_is_left, dtype=np.int32)
        canopy_w_pos = np.ascontiguousarray(objective.canopy_w_pos, dtype=np.float64)
        canopy_w_neg = np.ascontiguousarray(objective.canopy_w_neg, dtype=np.float64)
        edge_inv_proj_area = (
            np.ascontiguousarray(objective.edge_inv_proj_area, dtype=np.float64)
            if len(objective.edge_inv_proj_area) == objective.problem.n
            else np.zeros(objective.problem.n, dtype=np.float64)
        )
        canopy_table = np.ascontiguousarray(objective.canopy_table, dtype=np.float64)

        self.move_names = moves
        self.selected_moves = objective.config.moves
        move_ids = np.array([moves.index(move) for move in self.selected_moves], dtype=np.int32)
        move_weights = np.array(objective.config.resolved_move_weights, dtype=np.int32)
        self.flags = int(objective.use_pillars) | (int(objective.config.refine_free_edges) << 1)
        self.config = objective.config
        self.factors = (
            objective.quadratic_factor,
            objective.config.reg,
            objective.degree_factor,
            objective.config.gamma,
        )
        self.penetration_mode = 1 if objective.penetration_mode == "strict" else 0
        self.proj_params = (
            objective.proj_weight,
            0 if objective.proj_mode == "4dir" else 1,
            int(proj_table.shape[1]) if proj_table.ndim == 2 else 1,
            int(objective.proj_offset),
            len(objective.proj_a),
        )
        self.canopy_params = (
            objective.canopy_weight,
            objective.canopy_eta,
            int(canopy_table.shape[1]) if canopy_table.ndim == 2 else 1,
            len(objective.canopy_a),
        )
        self.guided_params = (
            float(objective.config.guided_prob),
            int(objective.config.guided_ops_mask),
            int(objective.config.guided_refresh_accepts),
            int(objective.config.guided_refresh_iters),
            int(objective.config.guided_top_m),
        )
        self.graph = (
            adj_offsets, adj, group_offsets, incidence, len(groups), len(left),
            left, right, weights, len(move_ids), move_ids, move_weights,
            len(objective.free_components), component_offsets, free_edges,
            len(objective.pen_inc_lists), pen_inc_offsets, pen_inc_edges,
            pen_nm_offsets, pen_nm_edges,
        )
        self.proj_arrays = (
            proj_adj_offsets, proj_adj_neighbors, proj_adj_row, proj_adj_is_left, proj_table,
        )
        self.canopy_int_arrays = (
            canopy_adj_offsets, canopy_adj_neighbors, canopy_adj_row, canopy_adj_is_left,
        )
        self.canopy_double_arrays = (
            canopy_w_pos, canopy_w_neg, edge_inv_proj_area, canopy_table,
        )

    def run(self, initial, cap, budget, first_iteration, rng, started_at, deadline, *, is_warm_start=False):
        stage_start = time.perf_counter()
        trace = []
        callback_errors = []

        @Record
        def record(iteration, layers, value, seconds):
            try:
                trace.append({
                    "iteration": first_iteration + iteration,
                    "elapsed_seconds": native_offset + seconds,
                    "optimized_value": value,
                    "used_layer_count": layers,
                })
            except BaseException as error:
                callback_errors.append(error)

        @RandBelow
        def randbelow(limit):
            try:
                if not callback_errors:
                    return rng.randrange(limit)
            except BaseException as error:
                callback_errors.append(error)
            return (1 << 32) - 1

        @Random
        def random_cb():
            try:
                if not callback_errors:
                    return rng.random()
            except BaseException as error:
                callback_errors.append(error)
            return float("nan")

        source = np.ascontiguousarray(initial, dtype=np.int32)
        destination = np.empty_like(source)
        stats = np.zeros((3, len(self.move_names)), dtype=np.int32)
        guided_stats = np.zeros((3, len(GUIDED_MOVES)), dtype=np.int32)
        graph_ptrs = [
            entry.ctypes.data_as(DoublePointer if entry.dtype == np.float64 else IntPointer)
            if isinstance(entry, np.ndarray) else entry
            for entry in self.graph
        ]
        proj_ptrs = [entry.ctypes.data_as(IntPointer) for entry in self.proj_arrays]
        canopy_int_ptrs = [entry.ctypes.data_as(IntPointer) for entry in self.canopy_int_arrays]
        canopy_dbl_ptrs = [entry.ctypes.data_as(DoublePointer) for entry in self.canopy_double_arrays]
        native_start = time.perf_counter()
        native_offset = native_start - started_at
        remaining = -1.0 if deadline is None else max(0.0, deadline - native_start)
        init_temp = -1.0 if self.config.initial_temperature is None else float(self.config.initial_temperature)
        request = SearchInputV4(
            len(source), cap, budget, self.flags,
            *self.factors, remaining,
            self.config.target_acceptance, init_temp, self.config.warm_start_reheat_ratio,
            self.config.temperature_samples, self.config.free_update_interval,
            int(is_warm_start),
            source.ctypes.data_as(IntPointer),
            *graph_ptrs,
            self.penetration_mode,
            *self.proj_params,
            *proj_ptrs,
            *self.canopy_params,
            *canopy_int_ptrs,
            *canopy_dbl_ptrs,
            *self.guided_params,
            randbelow, random_cb, record,
        )
        response = SearchOutputV4(
            destination.ctypes.data_as(IntPointer), 0, 0, 0, 0.0, 0.0,
            *(row.ctypes.data_as(IntPointer) for row in stats),
            *(row.ctypes.data_as(IntPointer) for row in guided_stats),
        )
        code = self.search(byref(request), byref(response))
        if callback_errors:
            raise callback_errors[0]
        if code:
            raise RuntimeError(f"Native search failed with status {code}.")
        if not trace:
            raise RuntimeError("Native search returned no initial trajectory point.")
        move_stats = {
            move: dict(zip(("attempted", "evaluated", "accepted"),
                           stats[:, self.move_names.index(move)].tolist(), strict=True))
            for move in self.selected_moves
        }
        out_stats = {
            "iterations": response.iterations,
            "free_coordinate_updates": response.updates,
            "trajectory": trace,
            "moves": move_stats,
            "elapsed_seconds": time.perf_counter() - stage_start,
            "start_temperature": response.start_temperature,
        }
        if self.config.guided_prob > 0.0:
            out_stats["guided_moves"] = {
                name: dict(zip(("attempted", "evaluated", "accepted"),
                               guided_stats[:, idx].tolist(), strict=True))
                for idx, name in enumerate(GUIDED_MOVES)
            }
        return destination.astype(np.int64), out_stats, response.value, bool(response.timed_out)


def _supports_v2_native(library_path):
    try:
        lib = CDLL(str(Path(library_path).resolve(strict=True)))
        return hasattr(lib, "compact_search_v2")
    except OSError:
        return False


def _supports_v3_native(library_path):
    try:
        lib = CDLL(str(Path(library_path).resolve(strict=True)))
        return hasattr(lib, "compact_search_v3")
    except OSError:
        return False


def _supports_v4_native(library_path):
    try:
        lib = CDLL(str(Path(library_path).resolve(strict=True)))
        return hasattr(lib, "compact_search_v4")
    except OSError:
        return False


def allocate_stage_budgets(config, caps):
    if config.method != "anneal":
        return [0] * len(caps)
    if config.warm_start_extra_iterations is not None:
        return [config.max_iterations] + [config.warm_start_extra_iterations] * (len(caps) - 1)
    if len(caps) == 1 or config.warm_start_budget_mode == "even":
        each, remainder = divmod(config.max_iterations, len(caps))
        return [each + int(index < remainder) for index in range(len(caps))]
    if config.warm_start_budget_mode == "per-stage":
        return [config.max_iterations] * len(caps)
    # "frontloaded": give the base stage 60% of the budget and split 40% across extra layers.
    if config.max_iterations == 0:
        return [0] * len(caps)
    base = max(1, int(round(config.max_iterations * 0.6)))
    rem_budget = config.max_iterations - base
    each, remainder = divmod(rem_budget, len(caps) - 1)
    return [base] + [each + int(i < remainder) for i in range(len(caps) - 1)]


def solve(
    data,
    config=Config(),
    *,
    overlaps=None,
    initial_layers=None,
    started_at=None,
    backend="auto",
    native_library=None,
):
    """Return viewer JSON and metrics for every cap that reached initialization."""
    started_at = time.perf_counter() if started_at is None else started_at
    if backend not in BACKENDS:
        raise ValueError(f"Unknown search backend: {backend}")
    library = Path(native_library) if native_library is not None else DEFAULT_LIBRARY
    budget = config.max_iterations if config.method == "anneal" else 0
    if backend == "native" and budget > INT32_MAX:
        raise ValueError("Native search supports at most 2,147,483,647 proposals.")
    use_native = backend == "native" or (
        backend == "auto" and budget <= INT32_MAX
        and (native_library is not None or library.is_file())
    )
    if use_native and not library.is_file():
        raise FileNotFoundError(f"Native search library not found: {library}. Build it first.")

    pre_overlaps = extract_overlaps_strtree(data) if overlaps is None else overlaps
    problem = prepare_problem(data, reg=config.reg, overlaps=pre_overlaps)
    if initial_layers is not None:
        raw_init = np.asarray(initial_layers)
        if raw_init.ndim != 1 or len(raw_init) != problem.n:
            raise ValueError(
                f"initial_layers must be a 1D integer sequence of length {problem.n}."
            )
        if not np.issubdtype(raw_init.dtype, np.integer):
            raise ValueError("initial_layers must contain integer layer indices.")
        initial = raw_init.astype(np.int64, copy=True)
        if initial.min() < 0:
            raise ValueError("initial_layers must be nonnegative.")
        if len(problem.edges) and np.any(initial[problem.edges[:, 0]] == initial[problem.edges[:, 1]]):
            raise ValueError("Provided initial_layers violates overlap separation.")
        initial = compact(initial)
    else:
        initial = initial_coloring(problem, config.method)
    colors = int(initial.max()) + 1
    base_cap = min(config.layer_cap or colors, problem.n)
    if base_cap < colors:
        src_name = "external initial_layers" if initial_layers is not None else config.method
        raise ValueError(f"Cannot initialize at cap {base_cap}; {src_name} found {colors} colors.")
    last_cap = min(base_cap + config.warm_start_extra_layers, problem.n)
    caps = tuple(range(base_cap, last_cap + 1))

    objective = Objective(
        problem, config, proj_cap=last_cap, canopy_cap=last_cap,
        native_library=library if use_native else None,
    )
    native_v2 = False
    native = None
    needs_v4 = config.canopy_weight > 0.0 or config.guided_prob > 0.0
    if use_native:
        if _supports_v4_native(library):
            native = NativeSearchV4(objective, MOVES, library)
            native_v2 = True
        elif _supports_v3_native(library):
            if needs_v4:
                if backend == "native":
                    raise ValueError(
                        "Provided native library lacks compact_search_v4 required for canopy/guided SA."
                    )
                use_native = False
            else:
                native = NativeSearchV3(objective, MOVES, library)
                native_v2 = True
        elif _supports_v2_native(library):
            if needs_v4 or config.proj_weight > 0 or config.penetration_mode != "inclusive":
                if backend == "native":
                    raise ValueError(
                        "Provided native library lacks compact_search_v3/v4 required for canopy/guided/proj35/penetration-mode."
                    )
                use_native = False
            else:
                native = NativeSearchV2(objective, MOVES, library)
                native_v2 = True
        else:
            needs_v2 = (
                needs_v4
                or config.gamma > 0
                or config.proj_weight > 0
                or config.penetration_mode != "inclusive"
                or config.initial_temperature is not None
                or config.move_weights is not None
            )
            if needs_v2:
                if backend == "native":
                    raise ValueError(
                        "Provided native library lacks compact_search_v2/v3/v4 required for requested features."
                    )
                use_native = False
            else:
                native = NativeSearch(objective, MOVES, library)

    stage_budgets = allocate_stage_budgets(config, caps)
    iterations, stages = 0, []
    rng = random.Random(config.seed)
    initial_metrics = objective.metrics(initial)
    search_started_at = time.perf_counter()
    preprocessing_seconds = search_started_at - started_at
    if config.budget_mode == "search":
        deadline = search_started_at + config.time_budget if config.time_budget else None
        stage_time_origin = search_started_at
    else:
        deadline = started_at + config.time_budget if config.time_budget else None
        stage_time_origin = started_at
    layers = initial
    for stage_index, (cap, stage_budget) in enumerate(zip(caps, stage_budgets, strict=True)):
        if stage_index and past_deadline(deadline):
            break
        is_warm = stage_index > 0
        if native is None:
            layers, stage = search_stage(
                objective, layers, cap, stage_budget, iterations, rng, stage_time_origin, deadline,
                is_warm_start=is_warm,
            )
        elif native_v2:
            best, stats, value, timed_out = native.run(
                layers, cap, stage_budget, iterations, rng, stage_time_origin, deadline,
                is_warm_start=is_warm,
            )
            layers, stage = finish_stage(
                objective, layers, best, value, cap, stage_budget, deadline, stats, timed_out,
            )
        else:
            best, stats, value, timed_out = native.run(
                layers, cap, stage_budget, iterations, rng, stage_time_origin, deadline,
            )
            layers, stage = finish_stage(
                objective, layers, best, value, cap, stage_budget, deadline, stats, timed_out,
            )
        stages.append(stage)
        iterations += stage["iterations"]
    search_seconds = time.perf_counter() - search_started_at
    search_past_deadline = past_deadline(deadline)

    z_inverted = False
    if config.should_z_align(iterations):
        aligned, candidate_inverted = align_layers_z(problem, layers, face_areas=objective.face_areas)
        if candidate_inverted:
            check_layout(problem, aligned, stages[-1]["cap"])
            aligned_metrics = objective.metrics(aligned)
            aligned_value = objective.reported_value(aligned_metrics)
            if config.is_asymmetric:
                # Asymmetric objectives break Z-inversion symmetry: accept only if strictly better.
                if aligned_value < stages[-1]["optimized_value"] - IMPROVEMENT_TOLERANCE:
                    z_inverted = True
                    layers = aligned
                    stages[-1]["layers"] = aligned.tolist()
                    stages[-1]["metrics"] = aligned_metrics
                    stages[-1]["optimized_value"] = aligned_value
            else:
                if not math.isclose(aligned_value, stages[-1]["optimized_value"], rel_tol=1e-10, abs_tol=1e-8):
                    raise RuntimeError("Z-inversion changed the objective value.")
                z_inverted = True
                layers = aligned
                stages[-1]["layers"] = aligned.tolist()
                stages[-1]["metrics"] = aligned_metrics
                stages[-1]["optimized_value"] = aligned_value

    final = stages[-1]
    output = {
        "nodes": problem.data["nodes"],
        "hyperedges": [
            {**edge, "layer": layer} for edge, layer in zip(problem.data["hyperedges"], final["layers"])
        ],
        "overlaps": problem.overlaps,
    }
    upper_bound = min(colors, *(stage["metrics"]["used_layer_count"] for stage in stages))
    witness = clique_witness(problem.adjacency, upper_bound, deadline)
    report = {
        "backend": "native" if use_native else "python",
        "settings": {**asdict(config), "optimize_free_edges": config.refine_free_edges},
        "quadratic_metric": "l2_scaled_qp",
        "problem_signature": problem.signature,
        "initial_layers": initial.tolist(),
        "initial_layers_source": "external" if initial_layers is not None else config.method,
        "initial_metrics": initial_metrics,
        "initial_color_count": colors,
        "dsatur_upper_bound": (
            colors if (initial_layers is None and config.method in ("dsatur", "anneal")) else None
        ),
        "clique_witness": witness,
        "clique_lower_bound": len(witness),
        "coloring_upper_bound": upper_bound,
        "proven_minimum_layers": upper_bound if len(witness) == upper_bound else None,
        "planned_caps": caps,
        "stages": stages,
        "iterations": iterations,
        "sa_iterations": iterations,
        "z_inverted": z_inverted,
        "preprocessing_seconds": preprocessing_seconds,
        "search_seconds": search_seconds,
        "elapsed_seconds": time.perf_counter() - started_at,
        "termination_reason": "time_budget" if search_past_deadline else final["termination_reason"],
        "optimized_value": final["optimized_value"],
        "metrics": final["metrics"],
    }
    return output, report


def check_output_paths(input_path, output_path, report_path):
    paths = [path.resolve() for path in (input_path, output_path, report_path)]
    if len(set(paths)) != len(paths):
        raise ValueError("Input, output and report must use distinct paths.")
    for path in (output_path, report_path):
        if path.exists() or path.is_symlink():
            raise FileExistsError(f"Choose a new output path: {path}")


def save_results(files):
    """Serialize both payloads first and create a new file for each result."""
    contents = [
        (path, json.dumps(payload, ensure_ascii=False, allow_nan=False, indent=2) + "\n")
        for path, payload in files
    ]
    for path, _ in contents:
        path.parent.mkdir(parents=True, exist_ok=True)
    published = []
    try:
        for path, content in contents:
            with path.open("x", encoding="utf-8") as handle:
                published.append(path)
                handle.write(content)
    except BaseException:
        for path in reversed(published):
            path.unlink()
        raise


def parse_args(argv=None):
    defaults = Config()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--report", required=True, type=Path)
    parser.add_argument("--backend", choices=BACKENDS, default="auto",
                        help="Use the native search when a built library is available, or select a backend.")
    parser.add_argument("--native-library", type=Path, help="Path to a built C++ search library.")
    parser.add_argument("--method", choices=METHODS, default=defaults.method)
    parser.add_argument("--objective", choices=OBJECTIVES, default=defaults.objective)
    parser.add_argument("--alpha", type=float, default=defaults.alpha)
    parser.add_argument("--beta", type=float, default=defaults.beta)
    parser.add_argument("--gamma", type=float, default=defaults.gamma,
                        help="Weight for the 3D non-member pillar penetration penalty P(z).")
    parser.add_argument("--penetration-mode", choices=PENETRATION_MODES, default=defaults.penetration_mode,
                        help="Count inclusive (v_low <= fz <= v_high) or strict interior (v_low < fz < v_high) P(z).")
    parser.add_argument("--proj-weight", type=float, default=defaults.proj_weight,
                        help="Weight for the 35-deg oblique projected false-crossing penalty.")
    parser.add_argument("--proj-mode", choices=PROJ_MODES, default=defaults.proj_mode,
                        help="Projection penalty mode: 4dir (45/135/225/315 mean) or single (45 deg).")
    parser.add_argument("--canopy-weight", type=float, default=defaults.canopy_weight,
                        help="Weight lambda for the asymmetric canopy coverage penalty Omega_asym(z).")
    parser.add_argument("--canopy-mu", type=float, default=defaults.canopy_mu,
                        help="Weight mu for sharing-pair umbrella penalty kappa(u->v) in Omega_asym(z).")
    parser.add_argument("--canopy-eta", type=float, default=defaults.canopy_eta,
                        help="Quadratic severity coefficient eta in psi(rho) = rho + eta * rho^2.")
    parser.add_argument("--canopy-kappa-min", type=float, default=defaults.canopy_kappa_min,
                        help="Pruning threshold for sharing-pair umbrella factor max(kappa) (default 0.05).")
    parser.add_argument("--z-step-ratio", type=float, default=defaults.z_step_ratio,
                        help="Fixed-step elevation ratio delta_vis for oblique projection and canopy tables.")
    parser.add_argument("--guided-sa", action="store_true",
                        help="Enable Visual-Defect-Driven Guided SA with default p_def=0.50.")
    parser.add_argument("--guided-prob", "--p-def", dest="guided_prob", type=float, default=None,
                        help="Probability p_def of proposing a visual-defect-driven guided move.")
    parser.add_argument("--guided-canopy-flip", action=argparse.BooleanOptionalAction,
                        default=defaults.guided_canopy_flip,
                        help="Enable/disable Canopy-Flip guided operator.")
    parser.add_argument("--guided-hub-squeeze", action=argparse.BooleanOptionalAction,
                        default=defaults.guided_hub_squeeze,
                        help="Enable/disable Hub-Squeeze guided operator.")
    parser.add_argument("--guided-piercing-escape", action=argparse.BooleanOptionalAction,
                        default=defaults.guided_piercing_escape,
                        help="Enable/disable Piercing-Escape guided operator.")
    parser.add_argument("--guided-refresh-accepts", type=int, default=defaults.guided_refresh_accepts,
                        help="Refresh guided hotspot lists after this many accepted moves.")
    parser.add_argument("--guided-refresh-iters", type=int, default=defaults.guided_refresh_iters,
                        help="Refresh guided hotspot lists after this many SA iterations.")
    parser.add_argument("--guided-top-m", type=int, default=defaults.guided_top_m,
                        help="Maximum top-M hotspots tracked for Canopy-Flip and Hub-Squeeze.")
    parser.add_argument("--initial-layers", type=Path, default=None,
                        help="Optional JSON file containing external initial layers (list of ints or layout JSON).")
    parser.add_argument("--seed", type=int, default=defaults.seed)
    parser.add_argument("--reg", type=float, default=defaults.reg)
    parser.add_argument("--max-iterations", type=int, default=defaults.max_iterations,
                        help="Total proposals across all caps (or base stage when extra iterations/per-stage are used).")
    parser.add_argument("--time-budget", type=float, default=defaults.time_budget,
                        help="Cooperative wall-clock limit in seconds; 0 disables the deadline.")
    parser.add_argument("--budget-mode", choices=BUDGET_MODES, default=defaults.budget_mode,
                        help="Measure --time-budget from total start ('total') or after preprocessing ('search').")
    parser.add_argument("--layer-cap", type=int)
    parser.add_argument("--warm-start-extra-layers", choices=(0, 1, 2), type=int, default=0)
    parser.add_argument("--warm-start-budget-mode", choices=WARM_START_BUDGET_MODES,
                        default=defaults.warm_start_budget_mode)
    parser.add_argument("--warm-start-extra-iterations", type=int, default=None)
    parser.add_argument("--warm-start-reheat-ratio", type=float, default=defaults.warm_start_reheat_ratio)
    parser.add_argument("--moves", choices=MOVES, nargs="+", default=MOVES)
    parser.add_argument("--move-weights", type=float, nargs="+", default=None)
    parser.add_argument("--optimize-free-edges", action=argparse.BooleanOptionalAction,
                        help="Refine unconstrained hyperedges (enabled by default for anneal).")
    parser.add_argument("--z-align", action=argparse.BooleanOptionalAction, default=None,
                        help="Invert z -> K-1-z at post-processing to place large/dense faces lower.")
    parser.add_argument("--initial-temperature", type=float, default=None)
    parser.add_argument("--target-acceptance", type=float, default=defaults.target_acceptance)
    parser.add_argument("--temperature-samples", type=int, default=defaults.temperature_samples)
    parser.add_argument("--free-update-interval", type=int, default=defaults.free_update_interval)
    return parser.parse_args(argv)


def _load_initial_layers_file(path: Path):
    payload = json.loads(path.read_bytes().decode("utf-8-sig"))
    if isinstance(payload, list):
        return payload
    if isinstance(payload, dict):
        if "layers" in payload and isinstance(payload["layers"], list):
            return payload["layers"]
        if "hyperedges" in payload and isinstance(payload["hyperedges"], list):
            return [int(edge["layer"]) for edge in payload["hyperedges"]]
    raise ValueError(f"Unsupported initial layers JSON format: {path}")


def main(argv=None):
    args = parse_args(argv)
    settings = vars(args).copy()
    guided_sa_flag = settings.pop("guided_sa")
    initial_layers_path = settings.pop("initial_layers")
    if settings["guided_prob"] is None:
        settings["guided_prob"] = 0.50 if guided_sa_flag else 0.0
    for key in ("input", "output", "report", "backend", "native_library"):
        del settings[key]
    if settings["move_weights"] is not None:
        settings["move_weights"] = tuple(settings["move_weights"])
    try:
        check_output_paths(args.input, args.output, args.report)
        config = Config(**{**settings, "moves": tuple(args.moves)})
        started_at = time.perf_counter()
        raw = args.input.read_bytes()
        data = json.loads(raw.decode("utf-8-sig"))
        ext_initial = (
            _load_initial_layers_file(initial_layers_path)
            if initial_layers_path is not None else None
        )
        output, report = solve(
            data, config, initial_layers=ext_initial,
            started_at=started_at, backend=args.backend, native_library=args.native_library,
        )
        report.update(input_path=str(args.input), input_sha256=sha256(raw).hexdigest())
        save_results(((args.output, output), (args.report, report)))
    except (OSError, ValueError, RuntimeError, KeyError, TypeError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    print(
        f"{report['metrics']['used_layer_count']} layers; "
        f"objective {report['optimized_value']:.6g}; "
        f"{report['iterations']} proposals; {report['termination_reason']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
