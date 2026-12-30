"""Python ctypes bridge for native C++17 compact_search_v5 (Phase 1 P1-1).

Provides zero-callback deterministic SA (xoshiro256++ RNG + internal trajectory
and curve buffers), pillar_scale (s * B_int), strict_fixed_k incremental
layer_counts enforcement, optional secondary elevation canopy CSR tables
(two-elevation 0.5 * Omega_35 + 0.5 * Omega_18), and exact objective term
decomposition parity with RecalibratedObjective.
"""

from __future__ import annotations

from ctypes import (
    CDLL,
    POINTER,
    Structure,
    byref,
    c_double,
    c_int32,
    c_int64,
    c_uint64,
)
from hashlib import sha256
from pathlib import Path
import time
from typing import Any, Sequence

import numpy as np

from native.compact_search import (
    DEFAULT_LIBRARY as DEFAULT_SEARCH_LIBRARY,
    INT32_MAX,
    DoublePointer,
    IntPointer,
    RandBelow,
    Random,
    Record,
    row_arrays,
)

DEFAULT_V5_MOVES: tuple[str, ...] = ("move", "kempe", "swap", "shift")
DEFAULT_V5_GUIDED_MOVES: tuple[str, ...] = ("canopy_flip", "hub_squeeze", "piercing_escape")
DEFAULT_V5_MOVE_WEIGHTS: tuple[float, ...] = (40.0, 40.0, 10.0, 10.0)
EXPECTED_V5_ABI_VERSION = 5


class DecompositionTerms(Structure):
    _fields_ = [
        ("t_pillar", c_double),
        ("t_quad", c_double),
        ("t_degree_span", c_double),
        ("t_pen", c_double),
        ("t_canopy_prim", c_double),
        ("t_canopy_sec", c_double),
        ("t_xing", c_double),
        ("total", c_double),
        ("raw_b_int", c_double),
        ("raw_quad_energy", c_double),
        ("raw_pen", c_int64),
        ("raw_omega_prim", c_double),
        ("raw_omega_sec", c_double),
        ("raw_xing", c_int64),
    ]


class SearchInputV5(Structure):
    _fields_ = [
        ("n", c_int32), ("cap", c_int32), ("budget", c_int32), ("flags", c_int32),
        ("pillar_scale", c_double),
        ("quadratic_factor", c_double), ("reg", c_double), ("degree_factor", c_double),
        ("gamma", c_double), ("remaining_seconds", c_double),
        ("target_acceptance", c_double), ("initial_temperature", c_double),
        ("warm_start_reheat_ratio", c_double),
        ("temperature_samples", c_int32), ("temperature_walk_samples", c_int32),
        ("free_update_interval", c_int32), ("is_warm_start", c_int32),
        ("strict_fixed_k", c_int32), ("adaptive_t0", c_int32),
        ("use_internal_rng", c_int32), ("eval_only", c_int32),
        ("rng_seed", c_uint64),
        ("verify_drift_interval", c_int32),
        ("record_capacity", c_int32), ("curve_sample_every", c_int32), ("curve_capacity", c_int32),
        ("initial", IntPointer), ("adj_offsets", IntPointer), ("adj", IntPointer),
        ("group_offsets", IntPointer), ("incidence", IntPointer),
        ("group_count", c_int32), ("pair_count", c_int32),
        ("left", IntPointer), ("right", IntPointer), ("weights", DoublePointer),
        ("move_count", c_int32), ("moves", IntPointer), ("move_weights", DoublePointer),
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
        ("canopy_weight", c_double), ("canopy_eta", c_double),
        ("canopy_stride", c_int32), ("canopy_pair_count", c_int32),
        ("canopy_adj_offsets", IntPointer), ("canopy_adj_neighbors", IntPointer),
        ("canopy_adj_row", IntPointer), ("canopy_adj_is_left", IntPointer),
        ("canopy_w_pos", DoublePointer), ("canopy_w_neg", DoublePointer),
        ("edge_inv_proj_area", DoublePointer), ("canopy_table", DoublePointer),
        ("sec_canopy_weight", c_double), ("sec_canopy_eta", c_double),
        ("sec_canopy_stride", c_int32), ("sec_canopy_pair_count", c_int32),
        ("sec_canopy_adj_offsets", IntPointer), ("sec_canopy_adj_neighbors", IntPointer),
        ("sec_canopy_adj_row", IntPointer), ("sec_canopy_adj_is_left", IntPointer),
        ("sec_canopy_w_pos", DoublePointer), ("sec_canopy_w_neg", DoublePointer),
        ("sec_edge_inv_proj_area", DoublePointer), ("sec_canopy_table", DoublePointer),
        ("guided_prob", c_double),
        ("guided_ops_mask", c_int32),
        ("guided_refresh_accepts", c_int32), ("guided_refresh_iters", c_int32),
        ("guided_top_m", c_int32),
        ("randbelow", RandBelow), ("random", Random), ("record", Record),
    ]


class SearchOutputV5(Structure):
    _fields_ = [
        ("layers", IntPointer),
        ("iterations", c_int32), ("updates", c_int32), ("timed_out", c_int32),
        ("value", c_double), ("init_value", c_double), ("start_temperature", c_double),
        ("empty_layer_rejects", c_int32),
        ("attempted", IntPointer), ("evaluated", IntPointer), ("accepted", IntPointer),
        ("empty_rejects", IntPointer), ("improvements", IntPointer),
        ("guided_attempted", IntPointer), ("guided_evaluated", IntPointer),
        ("guided_accepted", IntPointer), ("guided_empty_rejects", IntPointer),
        ("guided_improvements", IntPointer),
        ("init_terms", DecompositionTerms),
        ("best_terms", DecompositionTerms),
        ("traj_count", c_int32),
        ("traj_iter", IntPointer), ("traj_layers", IntPointer),
        ("traj_value", DoublePointer), ("traj_elapsed", DoublePointer),
        ("curve_count", c_int32),
        ("curve_iter", IntPointer),
        ("curve_current_value", DoublePointer), ("curve_best_value", DoublePointer),
        ("curve_temperature", DoublePointer), ("curve_elapsed", DoublePointer),
        ("curve_w_attempted", IntPointer), ("curve_w_evaluated", IntPointer),
        ("curve_w_accepted", IntPointer), ("curve_w_uphill_eval", IntPointer),
        ("curve_w_uphill_acc", IntPointer), ("curve_w_improvements", IntPointer),
    ]


def _sha256_file(path: Path) -> str:
    h = sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _int_ptr(arr: np.ndarray | None) -> IntPointer:
    if arr is None or arr.size == 0:
        return IntPointer()
    return arr.ctypes.data_as(IntPointer)


def _dbl_ptr(arr: np.ndarray | None) -> DoublePointer:
    if arr is None or arr.size == 0:
        return DoublePointer()
    return arr.ctypes.data_as(DoublePointer)


def _build_pair_csr(
    n: int, pair_a: np.ndarray, pair_b: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    if len(pair_a) == 0:
        return (
            np.zeros(n + 1, dtype=np.int32),
            np.empty(0, dtype=np.int32),
            np.empty(0, dtype=np.int32),
            np.empty(0, dtype=np.int32),
        )
    pa = np.asarray(pair_a, dtype=np.int64)
    pb = np.asarray(pair_b, dtype=np.int64)
    deg = np.bincount(pa, minlength=n) + np.bincount(pb, minlength=n)
    offsets = np.zeros(n + 1, dtype=np.int32)
    np.cumsum(deg, out=offsets[1:])
    total = int(offsets[-1])
    if total > INT32_MAX:
        raise ValueError("Native search CSR capacity exceeded.")
    neighbors = np.empty(total, dtype=np.int32)
    rows = np.empty(total, dtype=np.int32)
    is_left = np.empty(total, dtype=np.int32)
    cursor = offsets[:-1].copy()
    for r, (ea, eb) in enumerate(zip(pa.tolist(), pb.tolist(), strict=True)):
        pos_a = int(cursor[ea])
        neighbors[pos_a] = eb
        rows[pos_a] = r
        is_left[pos_a] = 1
        cursor[ea] = pos_a + 1
        pos_b = int(cursor[eb])
        neighbors[pos_b] = ea
        rows[pos_b] = r
        is_left[pos_b] = 0
        cursor[eb] = pos_b + 1
    return offsets, neighbors, rows, is_left


def _terms_to_dict(terms: DecompositionTerms) -> dict[str, Any]:
    t_canopy = float(terms.t_canopy_prim) + float(terms.t_canopy_sec)
    t_quad_all = float(terms.t_quad) + float(terms.t_degree_span)
    return {
        "t_pillar": float(terms.t_pillar),
        "t_quad": t_quad_all,
        "t_quad_pure": float(terms.t_quad),
        "t_degree_span": float(terms.t_degree_span),
        "t_pen": float(terms.t_pen),
        "t_canopy": t_canopy,
        "t_canopy_35": float(terms.t_canopy_prim),
        "t_canopy_18": float(terms.t_canopy_sec),
        "t_xing": float(terms.t_xing),
        "raw_b_int": float(terms.raw_b_int),
        "raw_quad_energy": float(terms.raw_quad_energy),
        "raw_pen": int(terms.raw_pen),
        "raw_omega_35": float(terms.raw_omega_prim),
        "raw_omega_18": float(terms.raw_omega_sec),
        "raw_xing": int(terms.raw_xing),
        "total": float(terms.total),
    }


def load_compact_search_v5(library_path: Path | str | None = None) -> tuple[CDLL, str]:
    """Load compact_search shared library, assert ABI v5, and return (lib, sha256)."""
    path = Path(library_path if library_path is not None else DEFAULT_SEARCH_LIBRARY).resolve(strict=True)
    lib = CDLL(str(path))
    try:
        v5_abi = lib.compact_search_v5_abi_version
        search_v5 = lib.compact_search_v5
        eval_v5 = lib.compact_eval_v5
    except AttributeError as exc:
        raise RuntimeError(f"compact_search v5 entrypoints missing in {path}.") from exc
    v5_abi.argtypes = ()
    v5_abi.restype = c_int32
    got = int(v5_abi())
    if got != EXPECTED_V5_ABI_VERSION:
        raise RuntimeError(
            f"Unsupported compact_search v5 ABI version {got} (expected {EXPECTED_V5_ABI_VERSION}) in {path}."
        )
    search_v5.argtypes = (POINTER(SearchInputV5), POINTER(SearchOutputV5))
    search_v5.restype = c_int32
    eval_v5.argtypes = (POINTER(SearchInputV5), POINTER(DecompositionTerms))
    eval_v5.restype = c_int32
    return lib, _sha256_file(path)


class CompactSearchV5:
    """Reusable ctypes wrapper caching CSR arrays for a prepared Objective."""

    def __init__(self, objective: Any, *, library_path: Path | str | None = None):
        self.objective = objective
        self.library, self.dll_sha256 = load_compact_search_v5(library_path)
        self._search_fn = self.library.compact_search_v5
        self._eval_fn = self.library.compact_eval_v5

        problem = objective.problem
        cfg = objective.config
        self.n = int(problem.n)
        if max(self.n, len(objective.left)) > INT32_MAX:
            raise ValueError("Native search index capacity exceeded.")

        groups = tuple(objective.incident[index] for index in objective.shared_vertices)
        self.adj_offsets, self.adj = row_arrays(tuple(sorted(row) for row in problem.adjacency))
        self.group_offsets, self.incidence = row_arrays(groups)
        self.group_count = len(groups)
        self.comp_offsets, self.free_edges = row_arrays(objective.free_components)
        self.component_count = len(objective.free_components)
        self.left = np.ascontiguousarray(objective.left, dtype=np.int32)
        self.right = np.ascontiguousarray(objective.right, dtype=np.int32)
        self.weights = np.ascontiguousarray(objective.pair_weights, dtype=np.float64)
        self.pair_count = int(len(self.left))

        # Penetration CSR
        self.pen_vertex_count = int(len(objective.pen_inc_lists))
        if self.pen_vertex_count > 0:
            self.pen_inc_offsets, self.pen_inc_edges = row_arrays(objective.pen_inc_lists)
            self.pen_nm_offsets, self.pen_nm_edges = row_arrays(objective.pen_nm_lists)
        else:
            self.pen_inc_offsets = np.zeros(1, dtype=np.int32)
            self.pen_inc_edges = np.empty(0, dtype=np.int32)
            self.pen_nm_offsets = np.zeros(1, dtype=np.int32)
            self.pen_nm_edges = np.empty(0, dtype=np.int32)
        self.penetration_mode = 1 if objective.penetration_mode == "strict" else 0

        # Projection / window crossing table CSR
        self.proj_weight = float(getattr(objective, "proj_weight", 0.0))
        self.proj_mode = 0 if getattr(objective, "proj_mode", "4dir") == "4dir" else 1
        self.proj_offset = int(getattr(objective, "proj_offset", 0))
        proj_a = getattr(objective, "proj_a", np.empty(0, dtype=np.int64))
        self.proj_pair_count = int(len(proj_a))
        if self.proj_weight > 0.0 and self.proj_pair_count > 0:
            self.proj_table = np.ascontiguousarray(objective.proj_table, dtype=np.int32)
            self.proj_stride = int(self.proj_table.shape[1])
            self.proj_adj_offsets = np.ascontiguousarray(objective.proj_adj_offsets, dtype=np.int32)
            self.proj_adj_neighbors = np.ascontiguousarray(objective.proj_adj_neighbors, dtype=np.int32)
            self.proj_adj_row = np.ascontiguousarray(objective.proj_adj_row, dtype=np.int32)
            self.proj_adj_is_left = np.ascontiguousarray(objective.proj_adj_is_left, dtype=np.int32)
        else:
            self.proj_table = np.empty((0, 0), dtype=np.int32)
            self.proj_stride = 0
            self.proj_adj_offsets = np.zeros(self.n + 1, dtype=np.int32)
            self.proj_adj_neighbors = np.empty(0, dtype=np.int32)
            self.proj_adj_row = np.empty(0, dtype=np.int32)
            self.proj_adj_is_left = np.empty(0, dtype=np.int32)

        # Primary canopy CSR (e.g. 35 deg)
        self.canopy_weight = float(getattr(objective, "canopy_weight", 0.0))
        self.canopy_eta = float(getattr(objective, "canopy_eta", 0.0))
        canopy_a = getattr(objective, "canopy_a", np.empty(0, dtype=np.int64))
        self.canopy_pair_count = int(len(canopy_a))
        if self.canopy_weight > 0.0 and self.canopy_pair_count > 0:
            self.canopy_table = np.ascontiguousarray(objective.canopy_table, dtype=np.float64)
            self.canopy_stride = int(self.canopy_table.shape[1])
            self.canopy_w_pos = np.ascontiguousarray(objective.canopy_w_pos, dtype=np.float64)
            self.canopy_w_neg = np.ascontiguousarray(objective.canopy_w_neg, dtype=np.float64)
            self.edge_inv_proj_area = np.ascontiguousarray(objective.edge_inv_proj_area, dtype=np.float64)
            canopy_off = getattr(objective, "canopy_adj_offsets", None)
            if canopy_off is not None and len(canopy_off) == self.n + 1:
                self.canopy_adj_offsets = np.ascontiguousarray(canopy_off, dtype=np.int32)
                self.canopy_adj_neighbors = np.ascontiguousarray(objective.canopy_adj_neighbors, dtype=np.int32)
                self.canopy_adj_row = np.ascontiguousarray(objective.canopy_adj_row, dtype=np.int32)
                self.canopy_adj_is_left = np.ascontiguousarray(objective.canopy_adj_is_left, dtype=np.int32)
            else:
                (
                    self.canopy_adj_offsets,
                    self.canopy_adj_neighbors,
                    self.canopy_adj_row,
                    self.canopy_adj_is_left,
                ) = _build_pair_csr(self.n, canopy_a, objective.canopy_b)
        else:
            self.canopy_table = np.empty((0, 0), dtype=np.float64)
            self.canopy_stride = 0
            self.canopy_w_pos = np.empty(0, dtype=np.float64)
            self.canopy_w_neg = np.empty(0, dtype=np.float64)
            self.edge_inv_proj_area = np.empty(0, dtype=np.float64)
            self.canopy_adj_offsets = np.zeros(self.n + 1, dtype=np.int32)
            self.canopy_adj_neighbors = np.empty(0, dtype=np.int32)
            self.canopy_adj_row = np.empty(0, dtype=np.int32)
            self.canopy_adj_is_left = np.empty(0, dtype=np.int32)

        # Secondary canopy CSR (e.g. 18 deg for two-elevation)
        self.sec_canopy_weight = float(getattr(objective, "secondary_canopy_weight", 0.0))
        self.sec_canopy_eta = float(getattr(objective, "sec_canopy_eta", self.canopy_eta))
        sec_a = getattr(objective, "sec_a", np.empty(0, dtype=np.int64))
        self.sec_canopy_pair_count = int(len(sec_a))
        if self.sec_canopy_weight > 0.0 and self.sec_canopy_pair_count > 0:
            self.sec_canopy_table = np.ascontiguousarray(objective.sec_table, dtype=np.float64)
            self.sec_canopy_stride = int(self.sec_canopy_table.shape[1])
            self.sec_canopy_w_pos = np.ascontiguousarray(objective.sec_w_pos, dtype=np.float64)
            self.sec_canopy_w_neg = np.ascontiguousarray(objective.sec_w_neg, dtype=np.float64)
            self.sec_edge_inv_proj_area = np.ascontiguousarray(objective.sec_inv_proj_area, dtype=np.float64)
            (
                self.sec_canopy_adj_offsets,
                self.sec_canopy_adj_neighbors,
                self.sec_canopy_adj_row,
                self.sec_canopy_adj_is_left,
            ) = _build_pair_csr(self.n, sec_a, objective.sec_b)
        else:
            self.sec_canopy_table = np.empty((0, 0), dtype=np.float64)
            self.sec_canopy_stride = 0
            self.sec_canopy_w_pos = np.empty(0, dtype=np.float64)
            self.sec_canopy_w_neg = np.empty(0, dtype=np.float64)
            self.sec_edge_inv_proj_area = np.empty(0, dtype=np.float64)
            self.sec_canopy_adj_offsets = np.zeros(self.n + 1, dtype=np.int32)
            self.sec_canopy_adj_neighbors = np.empty(0, dtype=np.int32)
            self.sec_canopy_adj_row = np.empty(0, dtype=np.int32)
            self.sec_canopy_adj_is_left = np.empty(0, dtype=np.int32)

        self.default_pillar_scale = float(getattr(objective, "pillar_scale", 1.0))
        self.use_pillars = bool(objective.use_pillars)
        self.quadratic_factor = float(objective.quadratic_factor)
        self.reg = float(cfg.reg)
        self.degree_factor = float(objective.degree_factor)
        self.gamma = float(cfg.gamma)
        self.default_moves = tuple(cfg.moves)
        self.default_move_weights = tuple(float(w) for w in cfg.resolved_move_weights)
        self.default_guided_prob = float(cfg.guided_prob)
        self.default_guided_ops_mask = int(cfg.guided_ops_mask)
        self.default_guided_refresh_accepts = int(cfg.guided_refresh_accepts)
        self.default_guided_refresh_iters = int(cfg.guided_refresh_iters)
        self.default_guided_top_m = int(cfg.guided_top_m)
        self.default_temperature_samples = int(cfg.temperature_samples)

    def _make_request(
        self,
        source: np.ndarray,
        *,
        cap: int,
        budget: int,
        flags: int,
        pillar_scale: float,
        remaining_seconds: float,
        target_acceptance: float,
        initial_temperature: float,
        warm_start_reheat_ratio: float,
        temperature_samples: int,
        temperature_walk_samples: int,
        free_update_interval: int,
        is_warm_start: int,
        strict_fixed_k: int,
        adaptive_t0: int,
        use_internal_rng: int,
        eval_only: int,
        rng_seed: int,
        verify_drift_interval: int,
        record_capacity: int,
        curve_sample_every: int,
        curve_capacity: int,
        move_ids: np.ndarray,
        move_weights_arr: np.ndarray,
        guided_prob: float,
        guided_ops_mask: int,
        guided_refresh_accepts: int,
        guided_refresh_iters: int,
        guided_top_m: int,
    ) -> SearchInputV5:
        return SearchInputV5(
            self.n, int(cap), int(budget), int(flags),
            float(pillar_scale),
            self.quadratic_factor, self.reg, self.degree_factor,
            self.gamma, float(remaining_seconds),
            float(target_acceptance), float(initial_temperature),
            float(warm_start_reheat_ratio),
            int(temperature_samples), int(temperature_walk_samples),
            int(free_update_interval), int(is_warm_start),
            int(strict_fixed_k), int(adaptive_t0),
            int(use_internal_rng), int(eval_only),
            int(rng_seed) & 0xFFFFFFFFFFFFFFFF,
            int(verify_drift_interval),
            int(record_capacity), int(curve_sample_every), int(curve_capacity),
            _int_ptr(source), _int_ptr(self.adj_offsets), _int_ptr(self.adj),
            _int_ptr(self.group_offsets), _int_ptr(self.incidence),
            self.group_count, self.pair_count,
            _int_ptr(self.left), _int_ptr(self.right), _dbl_ptr(self.weights),
            int(len(move_ids)), _int_ptr(move_ids), _dbl_ptr(move_weights_arr),
            self.component_count, _int_ptr(self.comp_offsets), _int_ptr(self.free_edges),
            self.pen_vertex_count,
            _int_ptr(self.pen_inc_offsets), _int_ptr(self.pen_inc_edges),
            _int_ptr(self.pen_nm_offsets), _int_ptr(self.pen_nm_edges),
            self.penetration_mode,
            self.proj_weight,
            self.proj_mode, self.proj_stride, self.proj_offset, self.proj_pair_count,
            _int_ptr(self.proj_adj_offsets), _int_ptr(self.proj_adj_neighbors),
            _int_ptr(self.proj_adj_row), _int_ptr(self.proj_adj_is_left),
            _int_ptr(self.proj_table),
            self.canopy_weight, self.canopy_eta,
            self.canopy_stride, self.canopy_pair_count,
            _int_ptr(self.canopy_adj_offsets), _int_ptr(self.canopy_adj_neighbors),
            _int_ptr(self.canopy_adj_row), _int_ptr(self.canopy_adj_is_left),
            _dbl_ptr(self.canopy_w_pos), _dbl_ptr(self.canopy_w_neg),
            _dbl_ptr(self.edge_inv_proj_area), _dbl_ptr(self.canopy_table),
            self.sec_canopy_weight, self.sec_canopy_eta,
            self.sec_canopy_stride, self.sec_canopy_pair_count,
            _int_ptr(self.sec_canopy_adj_offsets), _int_ptr(self.sec_canopy_adj_neighbors),
            _int_ptr(self.sec_canopy_adj_row), _int_ptr(self.sec_canopy_adj_is_left),
            _dbl_ptr(self.sec_canopy_w_pos), _dbl_ptr(self.sec_canopy_w_neg),
            _dbl_ptr(self.sec_edge_inv_proj_area), _dbl_ptr(self.sec_canopy_table),
            float(guided_prob),
            int(guided_ops_mask),
            int(guided_refresh_accepts), int(guided_refresh_iters), int(guided_top_m),
            RandBelow(), Random(), Record(),
        )

    def eval_terms(
        self,
        layers: Sequence[int] | np.ndarray,
        *,
        cap: int | None = None,
        pillar_scale: float | None = None,
    ) -> dict[str, Any]:
        """Exact C++ v5 objective and 5-term/7-term decomposition evaluation."""
        src = np.ascontiguousarray(layers, dtype=np.int32)
        if len(src) != self.n:
            raise ValueError(f"Expected {self.n} layers, got {len(src)}.")
        resolved_cap = int(cap) if cap is not None else (int(src.max()) + 1 if len(src) else 1)
        s = self.default_pillar_scale if pillar_scale is None else float(pillar_scale)
        flags = int(self.use_pillars)
        empty_i = np.empty(0, dtype=np.int32)
        empty_d = np.empty(0, dtype=np.float64)
        req = self._make_request(
            src,
            cap=resolved_cap,
            budget=0,
            flags=flags,
            pillar_scale=s,
            remaining_seconds=-1.0,
            target_acceptance=0.20,
            initial_temperature=-1.0,
            warm_start_reheat_ratio=0.4,
            temperature_samples=1,
            temperature_walk_samples=0,
            free_update_interval=0,
            is_warm_start=0,
            strict_fixed_k=0,
            adaptive_t0=0,
            use_internal_rng=1,
            eval_only=1,
            rng_seed=0,
            verify_drift_interval=1024,
            record_capacity=0,
            curve_sample_every=0,
            curve_capacity=0,
            move_ids=empty_i,
            move_weights_arr=empty_d,
            guided_prob=0.0,
            guided_ops_mask=0,
            guided_refresh_accepts=0,
            guided_refresh_iters=0,
            guided_top_m=0,
        )
        out = DecompositionTerms()
        rc = int(self._eval_fn(byref(req), byref(out)))
        if rc != 0:
            raise RuntimeError(f"compact_eval_v5 failed with status {rc}.")
        return _terms_to_dict(out)

    def run(
        self,
        initial_layers: Sequence[int] | np.ndarray,
        *,
        cap: int | None = None,
        budget: int = 8000,
        seed: int = 0,
        strict_fixed_k: bool = True,
        pillar_scale: float | None = None,
        moves: Sequence[str] | None = None,
        move_weights: Sequence[float] | None = None,
        p_def: float | None = None,
        guided_ops_mask: int | None = None,
        guided_refresh_accepts: int | None = None,
        guided_refresh_iters: int | None = None,
        guided_top_m: int | None = None,
        temp_mode: str = "heuristic",
        target_acc: float = 0.20,
        initial_temperature: float = -1.0,
        temperature_samples: int | None = None,
        walk_samples: int = 128,
        free_update_interval: int = 400,
        refine_free_edges: bool | None = None,
        is_warm_start: bool = False,
        warm_start_reheat_ratio: float = 0.4,
        verify_drift_interval: int = 1024,
        record_capacity: int = 4096,
        sample_every: int = 250,
        remaining_seconds: float = -1.0,
    ) -> tuple[np.ndarray, dict[str, Any]]:
        """Run deterministic C++17 SA (zero Python callbacks during iterations)."""
        started_at = time.perf_counter()
        src = np.ascontiguousarray(initial_layers, dtype=np.int32)
        if len(src) != self.n:
            raise ValueError(f"Expected {self.n} initial layers, got {len(src)}.")
        resolved_cap = int(cap) if cap is not None else (int(src.max()) + 1 if len(src) else 1)
        if strict_fixed_k:
            counts_init = np.bincount(src, minlength=resolved_cap)
            if resolved_cap < 1 or int(counts_init.min()) < 1:
                raise ValueError(f"initial_layers must occupy all K={resolved_cap} layers in strict_fixed_k mode.")
        if temp_mode == "heuristic":
            adaptive_t0 = 0
        elif temp_mode == "adaptive_rw":
            adaptive_t0 = 1
        else:
            raise ValueError(f"Unknown temp_mode: {temp_mode!r}")

        s = self.default_pillar_scale if pillar_scale is None else float(pillar_scale)
        selected_moves = tuple(self.default_moves if moves is None else moves)
        move_ids = np.array([DEFAULT_V5_MOVES.index(m) for m in selected_moves], dtype=np.int32)
        if move_weights is None:
            if moves is None:
                mw = self.default_move_weights
            else:
                mw = tuple(DEFAULT_V5_MOVE_WEIGHTS[int(mid)] for mid in move_ids)
        else:
            mw = tuple(float(w) for w in move_weights)
        if len(mw) != len(move_ids):
            raise ValueError("move_weights length must match moves length.")
        move_weights_arr = np.ascontiguousarray(mw, dtype=np.float64)

        guided_prob = self.default_guided_prob if p_def is None else float(p_def)
        g_mask = self.default_guided_ops_mask if guided_ops_mask is None else int(guided_ops_mask)
        g_acc = self.default_guided_refresh_accepts if guided_refresh_accepts is None else int(guided_refresh_accepts)
        g_it = self.default_guided_refresh_iters if guided_refresh_iters is None else int(guided_refresh_iters)
        g_top = self.default_guided_top_m if guided_top_m is None else int(guided_top_m)
        t_samples = self.default_temperature_samples if temperature_samples is None else int(temperature_samples)

        if refine_free_edges is None:
            use_free = (self.component_count > 0) if strict_fixed_k else bool(self.objective.config.refine_free_edges)
        else:
            use_free = bool(refine_free_edges)
        flags = int(self.use_pillars) | (int(use_free) << 1)

        rec_cap = max(0, int(record_capacity))
        curve_every = max(0, int(sample_every))
        curve_cap = (int(budget) // curve_every + 4) if (curve_every > 0 and budget >= 0) else 0

        req = self._make_request(
            src,
            cap=resolved_cap,
            budget=int(budget),
            flags=flags,
            pillar_scale=s,
            remaining_seconds=remaining_seconds,
            target_acceptance=float(target_acc),
            initial_temperature=float(initial_temperature),
            warm_start_reheat_ratio=float(warm_start_reheat_ratio),
            temperature_samples=t_samples,
            temperature_walk_samples=int(walk_samples),
            free_update_interval=int(free_update_interval),
            is_warm_start=int(bool(is_warm_start)),
            strict_fixed_k=int(bool(strict_fixed_k)),
            adaptive_t0=adaptive_t0,
            use_internal_rng=1,
            eval_only=0,
            rng_seed=int(seed),
            verify_drift_interval=int(verify_drift_interval),
            record_capacity=rec_cap,
            curve_sample_every=curve_every,
            curve_capacity=curve_cap,
            move_ids=move_ids,
            move_weights_arr=move_weights_arr,
            guided_prob=guided_prob,
            guided_ops_mask=g_mask,
            guided_refresh_accepts=g_acc,
            guided_refresh_iters=g_it,
            guided_top_m=g_top,
        )

        dst = np.empty(self.n, dtype=np.int32)
        attempted = np.zeros(4, dtype=np.int32)
        evaluated = np.zeros(4, dtype=np.int32)
        accepted = np.zeros(4, dtype=np.int32)
        empty_rejects = np.zeros(4, dtype=np.int32)
        improvements = np.zeros(4, dtype=np.int32)
        g_attempted = np.zeros(3, dtype=np.int32)
        g_evaluated = np.zeros(3, dtype=np.int32)
        g_accepted = np.zeros(3, dtype=np.int32)
        g_empty_rejects = np.zeros(3, dtype=np.int32)
        g_improvements = np.zeros(3, dtype=np.int32)

        traj_iter = np.empty(rec_cap, dtype=np.int32) if rec_cap > 0 else np.empty(0, dtype=np.int32)
        traj_layers = np.empty(rec_cap, dtype=np.int32) if rec_cap > 0 else np.empty(0, dtype=np.int32)
        traj_value = np.empty(rec_cap, dtype=np.float64) if rec_cap > 0 else np.empty(0, dtype=np.float64)
        traj_elapsed = np.empty(rec_cap, dtype=np.float64) if rec_cap > 0 else np.empty(0, dtype=np.float64)

        c_iter = np.empty(curve_cap, dtype=np.int32) if curve_cap > 0 else np.empty(0, dtype=np.int32)
        c_cur = np.empty(curve_cap, dtype=np.float64) if curve_cap > 0 else np.empty(0, dtype=np.float64)
        c_best = np.empty(curve_cap, dtype=np.float64) if curve_cap > 0 else np.empty(0, dtype=np.float64)
        c_temp = np.empty(curve_cap, dtype=np.float64) if curve_cap > 0 else np.empty(0, dtype=np.float64)
        c_elap = np.empty(curve_cap, dtype=np.float64) if curve_cap > 0 else np.empty(0, dtype=np.float64)
        c_att = np.empty(curve_cap, dtype=np.int32) if curve_cap > 0 else np.empty(0, dtype=np.int32)
        c_ev = np.empty(curve_cap, dtype=np.int32) if curve_cap > 0 else np.empty(0, dtype=np.int32)
        c_acc = np.empty(curve_cap, dtype=np.int32) if curve_cap > 0 else np.empty(0, dtype=np.int32)
        c_up_ev = np.empty(curve_cap, dtype=np.int32) if curve_cap > 0 else np.empty(0, dtype=np.int32)
        c_up_acc = np.empty(curve_cap, dtype=np.int32) if curve_cap > 0 else np.empty(0, dtype=np.int32)
        c_imp = np.empty(curve_cap, dtype=np.int32) if curve_cap > 0 else np.empty(0, dtype=np.int32)

        resp = SearchOutputV5(
            _int_ptr(dst),
            0, 0, 0,
            0.0, 0.0, 0.0,
            0,
            _int_ptr(attempted), _int_ptr(evaluated), _int_ptr(accepted),
            _int_ptr(empty_rejects), _int_ptr(improvements),
            _int_ptr(g_attempted), _int_ptr(g_evaluated), _int_ptr(g_accepted),
            _int_ptr(g_empty_rejects), _int_ptr(g_improvements),
            DecompositionTerms(),
            DecompositionTerms(),
            0,
            _int_ptr(traj_iter), _int_ptr(traj_layers),
            _dbl_ptr(traj_value), _dbl_ptr(traj_elapsed),
            0,
            _int_ptr(c_iter),
            _dbl_ptr(c_cur), _dbl_ptr(c_best), _dbl_ptr(c_temp), _dbl_ptr(c_elap),
            _int_ptr(c_att), _int_ptr(c_ev), _int_ptr(c_acc),
            _int_ptr(c_up_ev), _int_ptr(c_up_acc), _int_ptr(c_imp),
        )

        rc = int(self._search_fn(byref(req), byref(resp)))
        if rc != 0:
            raise RuntimeError(f"compact_search_v5 failed with status {rc}.")

        best_layers = dst.astype(np.int64)
        final_counts = np.bincount(best_layers, minlength=resolved_cap)
        used_layers = int(np.count_nonzero(final_counts > 0))
        if strict_fixed_k and (used_layers != resolved_cap or int(final_counts.min()) < 1):
            raise RuntimeError(
                f"compact_search_v5 violated strict_fixed_k: used={used_layers} vs K={resolved_cap}."
            )

        nt = int(resp.traj_count)
        trajectory = [
            {
                "iteration": int(traj_iter[i]),
                "layers": int(traj_layers[i]),
                "value": float(traj_value[i]),
                "elapsed_seconds": float(traj_elapsed[i]),
            }
            for i in range(nt)
        ]
        imp_iters = [ev["iteration"] for ev in trajectory if ev["iteration"] > 0]

        nc = int(resp.curve_count)
        curve = [
            {
                "iteration": int(c_iter[i]),
                "current_value": float(c_cur[i]),
                "best_value": float(c_best[i]),
                "temperature": float(c_temp[i]),
                "window_attempted": int(c_att[i]),
                "window_evaluated": int(c_ev[i]),
                "window_accepted": int(c_acc[i]),
                "window_accept_rate": float(c_acc[i] / c_ev[i]) if int(c_ev[i]) > 0 else 0.0,
                "window_uphill_eval": int(c_up_ev[i]),
                "window_uphill_acc": int(c_up_acc[i]),
                "window_uphill_accept_rate": (
                    float(c_up_acc[i] / c_up_ev[i]) if int(c_up_ev[i]) > 0 else 0.0
                ),
                "window_improvements": int(c_imp[i]),
                "elapsed_seconds": float(c_elap[i]),
            }
            for i in range(nc)
        ]

        move_stats = {
            m: {
                "attempted": int(attempted[idx]),
                "evaluated": int(evaluated[idx]),
                "accepted": int(accepted[idx]),
                "empty_rejects": int(empty_rejects[idx]),
                "improvements": int(improvements[idx]),
            }
            for idx, m in enumerate(DEFAULT_V5_MOVES)
            if m in selected_moves
        }
        has_guided = guided_prob > 0.0 and (g_mask & 7) != 0
        guided_stats = (
            {
                m: {
                    "attempted": int(g_attempted[idx]),
                    "evaluated": int(g_evaluated[idx]),
                    "accepted": int(g_accepted[idx]),
                    "empty_rejects": int(g_empty_rejects[idx]),
                    "improvements": int(g_improvements[idx]),
                }
                for idx, m in enumerate(DEFAULT_V5_GUIDED_MOVES)
            }
            if has_guided
            else {}
        )

        stats: dict[str, Any] = {
            "backend": "cpp_v5",
            "dll_sha256": self.dll_sha256,
            "fixed_k": resolved_cap,
            "used_layers": used_layers,
            "empty_layer_count": resolved_cap - used_layers,
            "budget": int(budget),
            "iterations": int(resp.iterations),
            "free_coordinate_updates": int(resp.updates),
            "timed_out": bool(resp.timed_out),
            "seed": int(seed),
            "pillar_scale": float(s),
            "init_value": float(resp.init_value),
            "final_value": float(resp.value),
            "start_temperature": float(resp.start_temperature),
            "temp_mode": temp_mode,
            "target_acc": float(target_acc),
            "empty_layer_rejects": int(resp.empty_layer_rejects),
            "imp_total": len(imp_iters),
            "imp_0_4k": sum(1 for it in imp_iters if it <= 4000),
            "imp_4k_6k": sum(1 for it in imp_iters if 4000 < it <= 6000),
            "imp_6k_8k": sum(1 for it in imp_iters if 6000 < it <= 8000),
            "imp_8k_16k": sum(1 for it in imp_iters if 8000 < it <= 16000),
            "first_imp_iter": imp_iters[0] if imp_iters else 0,
            "last_imp": imp_iters[-1] if imp_iters else 0,
            "moves": move_stats,
            "guided_moves": guided_stats,
            "init_terms": _terms_to_dict(resp.init_terms),
            "best_terms": _terms_to_dict(resp.best_terms),
            "curve": curve,
            "trajectory": trajectory,
            "sa_seconds": time.perf_counter() - started_at,
        }
        return best_layers, stats


def eval_objective_v5(
    objective: Any,
    layers: Sequence[int] | np.ndarray,
    *,
    cap: int | None = None,
    pillar_scale: float | None = None,
    library_path: Path | str | None = None,
) -> dict[str, Any]:
    """One-shot exact C++ v5 decomposition evaluation helper."""
    return CompactSearchV5(objective, library_path=library_path).eval_terms(
        layers, cap=cap, pillar_scale=pillar_scale
    )


def solve_recal_fixed_k_sa_v5(
    objective: Any,
    initial_layers: Sequence[int] | np.ndarray,
    *,
    budget: int = 8000,
    seed: int = 0,
    sample_every: int = 250,
    temp_mode: str = "heuristic",
    target_acc: float = 0.20,
    move_weights: Sequence[float] | None = None,
    p_def: float | None = None,
    walk_samples: int = 128,
    free_update_interval: int = 400,
    refine_free_edges: bool | None = None,
    library_path: Path | str | None = None,
    **kwargs: Any,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Drop-in C++17 v5 replacement for run_opt_sa.solve_recal_fixed_k_sa."""
    runner = CompactSearchV5(objective, library_path=library_path)
    return runner.run(
        initial_layers,
        budget=budget,
        seed=seed,
        strict_fixed_k=True,
        move_weights=move_weights,
        p_def=p_def,
        temp_mode=temp_mode,
        target_acc=target_acc,
        walk_samples=walk_samples,
        free_update_interval=free_update_interval,
        refine_free_edges=refine_free_edges,
        sample_every=sample_every,
        **kwargs,
    )
