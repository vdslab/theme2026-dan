#!/usr/bin/env python3
"""Unit tests for v3 scale-fair C++17 kernel extensions (E_area_log, E_area_barrier, scale_fair_mode)."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from pathlib import Path
import sys
import unittest

import numpy as np
from shapely.geometry import Polygon

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.free_xy_coopt_01.coopt_v2 import (
    CooptV2Config,
    _build_flat_face_arrays,
    _compute_node_z_spans,
    _eval_shape_energy_and_grad,
    _eval_total_xy_energy_and_grad,
    _refresh_active_constraints_v2,
    simple_ring_non_crossing,
)
from native.coopt_25d import (
    COOPT_ABI_VERSION,
    COOPT_SCALE_FAIR,
    COOPT_SCALE_LEGACY,
    build_coopt_library,
    compute_sublinear_area_targets,
    eval_xy_native,
    load_coopt_library,
    optimize_xy_coopt_25d,
)
from solve_polygon_layout import PolygonProblem


@dataclass
class _ZeroBaseCfg:
    """Minimal config with all legacy terms disabled for isolated finite-difference checks."""

    mu: float = 0.0
    free_init: bool = True
    inner_steps: int = 50
    refresh_interval: int = 5
    w_pr: float = 0.0
    w_pa: float = 0.0
    w_conv: float = 0.0
    w_sep: float = 0.0
    w_fi: float = 0.0
    fi_pillar_boost: float = 1.0
    w_coh: float = 0.0
    w_proj: float = 0.0
    w_scale: float = 0.0
    w_edge2: float = 0.0
    sep_margin_frac: float = 0.08
    pen_margin_frac: float = 0.06
    proj_margin_frac: float = 0.03
    lse_tau_frac: float = 0.14
    step_scale: float = 0.28
    max_step_frac: float = 0.04
    max_disp_frac: float | None = None
    allow_starrize: bool = True
    strict_starrize_improve: bool = True
    w_area_log: float = 0.0
    w_area_barrier: float = 0.0
    area_barrier_frac: float = 0.25
    fill_target_lo: float = 0.0
    fill_target_hi: float = 0.0
    scale_fair_mode: int = COOPT_SCALE_LEGACY


def _signed_area(pts: np.ndarray) -> float:
    x = pts[:, 0]
    y = pts[:, 1]
    return 0.5 * float(np.sum(x * np.roll(y, -1) - y * np.roll(x, -1)))


def _face_abs_areas(pos: np.ndarray, members: list[np.ndarray], face_indices: list[int]) -> np.ndarray:
    return np.array([abs(_signed_area(pos[members[fi]])) for fi in face_indices], dtype=np.float64)


def _rms_radius(pos: np.ndarray) -> float:
    centered = pos - pos.mean(axis=0, keepdims=True)
    return float(np.sqrt(np.mean(np.sum(centered * centered, axis=1))))


def _central_fd_grad(eval_fn, pos: np.ndarray, eps: float = 1e-6) -> np.ndarray:
    fd = np.zeros_like(pos, dtype=np.float64)
    for i in range(len(pos)):
        for c in range(2):
            p_plus = pos.copy()
            p_minus = pos.copy()
            p_plus[i, c] += eps
            p_minus[i, c] -= eps
            ep = eval_fn(p_plus)
            em = eval_fn(p_minus)
            fd[i, c] = (ep - em) / (2.0 * eps)
    return fd


def _max_rel_err(g_ana: np.ndarray, g_fd: np.ndarray) -> float:
    denom = np.maximum(np.maximum(np.abs(g_ana), np.abs(g_fd)), 1e-12)
    return float(np.max(np.abs(g_ana - g_fd) / denom))


def _make_mixed_orientation_problem():
    """Synthetic multi-face problem with mixed CCW/CW orientations, varying degrees, and shared vertices."""
    pos = np.array(
        [
            # Face 0: CCW triangle (small, degree 3)
            [0.00, 0.00],
            [0.32, 0.04],
            [0.14, 0.28],
            # Face 1: CW quad (reversed order, degree 4, shares v1)
            [0.32, 0.72],
            [0.88, 0.68],
            [0.95, 0.08],
            # Face 2: CCW pentagon (large, degree 5, shares v4, v5)
            [1.45, 0.15],
            [1.62, 0.78],
            [1.18, 1.12],
            # Face 3: CW triangle (tiny, degree 3, disjoint)
            [-0.70, -0.45],
            [-0.64, -0.35],
            [-0.56, -0.46],
        ],
        dtype=np.float64,
    )
    members = [
        np.array([0, 1, 2], dtype=np.int64),           # CCW (sa > 0)
        np.array([1, 3, 4, 5], dtype=np.int64),        # CW  (sa < 0)
        np.array([5, 6, 7, 8, 4], dtype=np.int64),     # CCW (sa > 0)
        np.array([9, 10, 11], dtype=np.int64),         # CW  (sa < 0)
    ]
    face_indices = [0, 1, 2, 3]
    edge2_indices: list[int] = []
    layers = np.array([0, 1, 2, 0], dtype=np.int64)
    min_face_areas = np.full(len(face_indices), 1e-5, dtype=np.float64)
    edge2_target_len = np.zeros(0, dtype=np.float64)
    node_z_span = _compute_node_z_spans(len(pos), members, layers)
    return {
        "pos": pos,
        "xy0": pos.copy(),
        "members": members,
        "face_indices": face_indices,
        "edge2_indices": edge2_indices,
        "layers": layers,
        "min_face_areas": min_face_areas,
        "edge2_target_len": edge2_target_len,
        "node_z_span": node_z_span,
    }


def _make_rich_v2_problem():
    """Same rich layout structure as test_native_coopt_25d for backward-compatibility parity."""
    nodes = [
        {"id": 0, "x": 0.0, "y": 0.0},
        {"id": 1, "x": 2.0, "y": 0.2},
        {"id": 2, "x": 1.0, "y": 0.7},
        {"id": 3, "x": 1.6, "y": 2.0},
        {"id": 4, "x": -0.2, "y": 1.5},
        {"id": 5, "x": 0.7, "y": 0.5},
        {"id": 6, "x": 2.4, "y": 0.5},
        {"id": 7, "x": 2.4, "y": 2.1},
        {"id": 8, "x": 0.7, "y": 2.1},
        {"id": 9, "x": 1.2, "y": 0.8},
        {"id": 10, "x": 1.0, "y": -1.2},
        {"id": 11, "x": 0.4, "y": 1.6},
        {"id": 12, "x": -0.8, "y": 0.8},
        {"id": 13, "x": 3.0, "y": 1.2},
    ]
    hyperedges = [
        {"id": "e0", "nodes": [0, 1, 2, 3, 4], "layer": 0},
        {"id": "e1", "nodes": [5, 6, 7, 8], "layer": 1},
        {"id": "e2", "nodes": [0, 10, 1, 9], "layer": 0},
        {"id": "e3", "nodes": [5, 11, 12], "layer": 2},
        {"id": "e4", "nodes": [6, 13], "layer": 1},
    ]
    data = {"nodes": nodes, "hyperedges": hyperedges}
    prob = PolygonProblem(data)
    xy = prob.initial.copy()
    lo, hi = xy.min(axis=0), xy.max(axis=0)
    span = max(float(hi[0] - lo[0]), float(hi[1] - lo[1]), 1e-6)
    center = 0.5 * (lo + hi)
    xy_norm = (xy - center) / span
    xy0_norm = xy_norm.copy()
    xy_norm[5] += np.array([0.02, -0.01])

    layers = np.array([int(e["layer"]) for e in hyperedges], dtype=int)
    members = [m.copy() for m in prob.members]
    face_indices = prob.faces
    edge2_indices = [i for i, m in enumerate(members) if len(m) == 2]
    face_sets = [set(map(int, members[fi])) for fi in face_indices]

    vert_to_face_pos: list[list[int]] = [[] for _ in range(prob.n)]
    for a_i, s in enumerate(face_sets):
        for v in s:
            vert_to_face_pos[v].append(a_i)
    pair_shared: Counter[tuple[int, int]] = Counter()
    for v_faces in vert_to_face_pos:
        lf = len(v_faces)
        for p in range(lf):
            for q in range(p + 1, lf):
                a, b = v_faces[p], v_faces[q]
                pair_shared[(a, b) if a < b else (b, a)] += 1
    shared_face_pairs = [(a, b, cnt) for (a, b), cnt in pair_shared.items()]
    shared_pair_set = set(pair_shared.keys())

    return {
        "xy_norm": xy_norm,
        "xy0_norm": xy0_norm,
        "members": members,
        "face_indices": face_indices,
        "edge2_indices": edge2_indices,
        "face_sets": face_sets,
        "shared_face_pairs": shared_face_pairs,
        "shared_pair_set": shared_pair_set,
        "min_face_areas": np.full(len(face_indices), 1e-4, dtype=float),
        "edge2_target_len": np.array([0.25 for _ in edge2_indices], dtype=float),
        "layers": layers,
        "node_z_span": _compute_node_z_spans(prob.n, members, layers),
        "med_edge_ref": 0.25,
        "rms_ref": 0.35,
        "d_min_norm": 0.005,
    }


class TestNativeCooptV3ScaleFair(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.lib_path = build_coopt_library(force=False)

    def test_abi_version_v2_loaded(self) -> None:
        lib = load_coopt_library(self.lib_path, auto_build=False)
        self.assertIsNotNone(lib)
        self.assertEqual(int(lib.coopt_25d_abi_version()), COOPT_ABI_VERSION)
        self.assertEqual(COOPT_ABI_VERSION, 2)

    def test_central_fd_area_log_ccw_and_cw(self) -> None:
        ctx = _make_mixed_orientation_problem()
        pos = ctx["pos"]
        sas = [_signed_area(pos[ctx["members"][fi]]) for fi in ctx["face_indices"]]
        # Confirm fixture actually exercises both CCW (>0) and CW (<0) faces
        self.assertGreater(sas[0], 0.0)
        self.assertLess(sas[1], 0.0)
        self.assertGreater(sas[2], 0.0)
        self.assertLess(sas[3], 0.0)

        targets = compute_sublinear_area_targets(
            ctx["members"], ctx["face_indices"], base_area=0.12, beta=0.30, ref_degree=3.0
        )
        # Ensure we test both A_e < A_e* (faces 0, 3) and A_e > A_e* (faces 1, 2)
        areas = _face_abs_areas(pos, ctx["members"], ctx["face_indices"])
        self.assertLess(areas[0], targets[0])
        self.assertGreater(areas[1], targets[1])
        self.assertGreater(areas[2], targets[2])
        self.assertLess(areas[3], targets[3])

        cfg = _ZeroBaseCfg(w_area_log=4.5)
        e_nat, g_nat, det = eval_xy_native(
            pos, ctx["xy0"], ctx["members"], ctx["face_indices"], ctx["edge2_indices"],
            ctx["min_face_areas"], ctx["edge2_target_len"], ctx["layers"], ctx["node_z_span"],
            cfg, med_edge_ref=0.5, rms_ref=0.8, d_min_norm=1e-3,
            w_area_floor=0.0, area_target_per_face=targets,
            compute_grad=True, library_path=self.lib_path,
        )
        expected_e = 0.5 * 4.5 * float(np.sum(np.log(np.sqrt(np.square(sas) + 1e-22) / targets) ** 2))
        self.assertAlmostEqual(e_nat, expected_e, places=10)
        self.assertAlmostEqual(det["e_area_log"], expected_e, places=10)
        self.assertEqual(det["e_area_barrier"], 0.0)
        self.assertEqual(det["e_shape"], 0.0)

        fd = _central_fd_grad(
            lambda p: eval_xy_native(
                p, ctx["xy0"], ctx["members"], ctx["face_indices"], ctx["edge2_indices"],
                ctx["min_face_areas"], ctx["edge2_target_len"], ctx["layers"], ctx["node_z_span"],
                cfg, med_edge_ref=0.5, rms_ref=0.8, d_min_norm=1e-3,
                w_area_floor=0.0, area_target_per_face=targets,
                compute_grad=False, library_path=self.lib_path,
            )[0],
            pos,
            eps=1e-6,
        )
        rel_err = _max_rel_err(g_nat, fd)
        self.assertLess(rel_err, 1e-5, f"E_area_log central FD relative error too large: {rel_err}")

        # Flipping all face orientations (CCW <-> CW) must give identical energy & gradient
        flipped_members = [m[::-1].copy() for m in ctx["members"]]
        e_flip, g_flip, _ = eval_xy_native(
            pos, ctx["xy0"], flipped_members, ctx["face_indices"], ctx["edge2_indices"],
            ctx["min_face_areas"], ctx["edge2_target_len"], ctx["layers"], ctx["node_z_span"],
            cfg, med_edge_ref=0.5, rms_ref=0.8, d_min_norm=1e-3,
            w_area_floor=0.0, area_target_per_face=targets,
            compute_grad=True, library_path=self.lib_path,
        )
        self.assertAlmostEqual(e_nat, e_flip, places=12)
        np.testing.assert_allclose(g_nat, g_flip, rtol=1e-12, atol=1e-12)

        # NULL area_target_per_face auto-derives targets from xy0 (constant w.r.t. perturbed pos)
        pos_scaled = pos * 0.72
        e_null, g_null, det_null = eval_xy_native(
            pos_scaled, ctx["xy0"], ctx["members"], ctx["face_indices"], ctx["edge2_indices"],
            ctx["min_face_areas"], ctx["edge2_target_len"], ctx["layers"], ctx["node_z_span"],
            cfg, med_edge_ref=0.5, rms_ref=0.8, d_min_norm=1e-3,
            w_area_floor=0.0, area_target_per_face=None,
            compute_grad=True, library_path=self.lib_path,
        )
        self.assertGreater(det_null["e_area_log"], 0.0)
        fd_null = _central_fd_grad(
            lambda p: eval_xy_native(
                p, ctx["xy0"], ctx["members"], ctx["face_indices"], ctx["edge2_indices"],
                ctx["min_face_areas"], ctx["edge2_target_len"], ctx["layers"], ctx["node_z_span"],
                cfg, med_edge_ref=0.5, rms_ref=0.8, d_min_norm=1e-3,
                w_area_floor=0.0, area_target_per_face=None,
                compute_grad=False, library_path=self.lib_path,
            )[0],
            pos_scaled,
            eps=1e-6,
        )
        self.assertLess(_max_rel_err(g_null, fd_null), 1e-5)

    def test_central_fd_area_barrier_and_zero_area_safety(self) -> None:
        ctx = _make_mixed_orientation_problem()
        pos = ctx["pos"]
        areas = _face_abs_areas(pos, ctx["members"], ctx["face_indices"])
        # Make Face 0 (CCW) and Face 3 (CW) fall below 0.25 * target, while Face 1 & 2 stay above
        targets = np.array([areas[0] * 6.0, areas[1] * 1.5, areas[2] * 1.2, areas[3] * 8.0], dtype=np.float64)
        cfg = _ZeroBaseCfg(w_area_barrier=9.0, area_barrier_frac=0.25)

        e_nat, g_nat, det = eval_xy_native(
            pos, ctx["xy0"], ctx["members"], ctx["face_indices"], ctx["edge2_indices"],
            ctx["min_face_areas"], ctx["edge2_target_len"], ctx["layers"], ctx["node_z_span"],
            cfg, med_edge_ref=0.5, rms_ref=0.8, d_min_norm=1e-3,
            w_area_floor=0.0, area_target_per_face=targets,
            compute_grad=True, library_path=self.lib_path,
        )
        self.assertEqual(det["e_area_log"], 0.0)
        self.assertGreater(det["e_area_barrier"], 0.0)
        self.assertAlmostEqual(e_nat, det["e_area_barrier"], places=12)

        # Vertices belonging exclusively to inactive faces (Face 1 & 2 -> nodes 3,4,5,6,7,8) must have zero gradient
        for v in (3, 4, 5, 6, 7, 8):
            np.testing.assert_allclose(g_nat[v], 0.0, atol=1e-15)
        # Active face vertices (0,1,2 and 9,10,11) must have non-zero gradient
        self.assertGreater(float(np.linalg.norm(g_nat[[0, 1, 2]])), 0.0)
        self.assertGreater(float(np.linalg.norm(g_nat[[9, 10, 11]])), 0.0)

        fd = _central_fd_grad(
            lambda p: eval_xy_native(
                p, ctx["xy0"], ctx["members"], ctx["face_indices"], ctx["edge2_indices"],
                ctx["min_face_areas"], ctx["edge2_target_len"], ctx["layers"], ctx["node_z_span"],
                cfg, med_edge_ref=0.5, rms_ref=0.8, d_min_norm=1e-3,
                w_area_floor=0.0, area_target_per_face=targets,
                compute_grad=False, library_path=self.lib_path,
            )[0],
            pos,
            eps=1e-6,
        )
        rel_err = _max_rel_err(g_nat, fd)
        self.assertLess(rel_err, 1e-5, f"E_area_barrier central FD relative error too large: {rel_err}")

        # Near-zero / collinear triangle: must remain strictly finite (no NaN/Inf)
        collinear_pos = np.array([[0.0, 0.0], [0.5, 0.0], [1.0, 0.0]], dtype=np.float64)
        cfg_both = _ZeroBaseCfg(w_area_log=2.0, w_area_barrier=5.0, area_barrier_frac=0.25)
        e_col, g_col, det_col = eval_xy_native(
            collinear_pos, collinear_pos, [np.array([0, 1, 2], dtype=np.int64)], [0], [],
            np.array([1e-4]), np.zeros(0), np.array([0], dtype=np.int64), [None] * 3,
            cfg_both, med_edge_ref=0.5, rms_ref=0.5, d_min_norm=1e-3,
            w_area_floor=0.0, area_target_per_face=np.array([0.1]),
            compute_grad=True, library_path=self.lib_path,
        )
        self.assertTrue(np.isfinite(e_col))
        self.assertTrue(np.all(np.isfinite(g_col)))
        self.assertGreater(det_col["e_area_log"], 0.0)
        self.assertGreater(det_col["e_area_barrier"], 0.0)

    def test_central_fd_scale_fair_mode_rms_symmetry_and_fill(self) -> None:
        ctx = _make_mixed_orientation_problem()
        base_pos = ctx["pos"] - ctx["pos"].mean(axis=0, keepdims=True)
        rms0 = _rms_radius(base_pos)

        # (a) Pure RMS symmetry (1.5 : 1.5) & absence of kRLimit = 0.78 pull
        # Scale up by 1.6x (outer vertices > 1.5 > 0.78) vs scale down by 1/1.6x
        pos_hi = base_pos * 1.6
        pos_lo = base_pos / 1.6
        self.assertGreater(float(np.max(np.linalg.norm(pos_hi, axis=1))), 1.2)

        cfg_rms = _ZeroBaseCfg(w_scale=5.0, scale_fair_mode=COOPT_SCALE_FAIR)
        e_hi, g_hi, det_hi = eval_xy_native(
            pos_hi, ctx["xy0"], ctx["members"], ctx["face_indices"], ctx["edge2_indices"],
            ctx["min_face_areas"], ctx["edge2_target_len"], ctx["layers"], ctx["node_z_span"],
            cfg_rms, med_edge_ref=0.5, rms_ref=rms0, d_min_norm=1e-3,
            w_area_floor=0.0, compute_grad=True, library_path=self.lib_path,
        )
        e_lo, g_lo, det_lo = eval_xy_native(
            pos_lo, ctx["xy0"], ctx["members"], ctx["face_indices"], ctx["edge2_indices"],
            ctx["min_face_areas"], ctx["edge2_target_len"], ctx["layers"], ctx["node_z_span"],
            cfg_rms, med_edge_ref=0.5, rms_ref=rms0, d_min_norm=1e-3,
            w_area_floor=0.0, compute_grad=True, library_path=self.lib_path,
        )
        # Exact log-scale symmetry: E_scale(1.6 * rms0) == E_scale((1/1.6) * rms0)
        self.assertGreater(e_hi, 0.0)
        self.assertAlmostEqual(e_hi, e_lo, places=10)
        self.assertAlmostEqual(det_hi["e_scale"], e_hi, places=12)

        # Confirm within deadband [1/1.18, 1.18] there is zero penalty even if radii > 0.78!
        pos_big = base_pos * 2.5
        e_dead, g_dead, _ = eval_xy_native(
            pos_big, ctx["xy0"], ctx["members"], ctx["face_indices"], ctx["edge2_indices"],
            ctx["min_face_areas"], ctx["edge2_target_len"], ctx["layers"], ctx["node_z_span"],
            cfg_rms, med_edge_ref=0.5, rms_ref=2.5 * rms0, d_min_norm=1e-3,
            w_area_floor=0.0, compute_grad=True, library_path=self.lib_path,
        )
        self.assertEqual(e_dead, 0.0)
        np.testing.assert_allclose(g_dead, 0.0, atol=1e-15)

        for label, pos_test, g_ana in (("rms_hi", pos_hi, g_hi), ("rms_lo", pos_lo, g_lo)):
            with self.subTest(case=label):
                fd = _central_fd_grad(
                    lambda p: eval_xy_native(
                        p, ctx["xy0"], ctx["members"], ctx["face_indices"], ctx["edge2_indices"],
                        ctx["min_face_areas"], ctx["edge2_target_len"], ctx["layers"], ctx["node_z_span"],
                        cfg_rms, med_edge_ref=0.5, rms_ref=rms0, d_min_norm=1e-3,
                        w_area_floor=0.0, compute_grad=False, library_path=self.lib_path,
                    )[0],
                    pos_test,
                    eps=1e-6,
                )
                rel_err = _max_rel_err(g_ana, fd)
                self.assertLess(rel_err, 1e-5, f"{label} central FD relative error too large: {rel_err}")

        # (b) Fill-density range preservation: low-fill violation & high-fill violation
        for label, flo, fhi in (("fill_lo_viol", 0.50, 0.80), ("fill_hi_viol", 0.02, 0.08)):
            with self.subTest(case=label):
                cfg_fill = _ZeroBaseCfg(
                    w_scale=4.0,
                    scale_fair_mode=COOPT_SCALE_FAIR,
                    fill_target_lo=flo,
                    fill_target_hi=fhi,
                )
                # Keep rms_ref == rms0 so RMS term is in deadband and fill term is isolated
                e_f, g_f, det_f = eval_xy_native(
                    base_pos, ctx["xy0"], ctx["members"], ctx["face_indices"], ctx["edge2_indices"],
                    ctx["min_face_areas"], ctx["edge2_target_len"], ctx["layers"], ctx["node_z_span"],
                    cfg_fill, med_edge_ref=0.5, rms_ref=rms0, d_min_norm=1e-3,
                    w_area_floor=0.0, compute_grad=True, library_path=self.lib_path,
                )
                self.assertGreater(det_f["e_scale"], 0.0)
                fd = _central_fd_grad(
                    lambda p: eval_xy_native(
                        p, ctx["xy0"], ctx["members"], ctx["face_indices"], ctx["edge2_indices"],
                        ctx["min_face_areas"], ctx["edge2_target_len"], ctx["layers"], ctx["node_z_span"],
                        cfg_fill, med_edge_ref=0.5, rms_ref=rms0, d_min_norm=1e-3,
                        w_area_floor=0.0, compute_grad=False, library_path=self.lib_path,
                    )[0],
                    base_pos,
                    eps=1e-6,
                )
                rel_err = _max_rel_err(g_f, fd)
                self.assertLess(rel_err, 1e-5, f"{label} central FD relative error too large: {rel_err}")

                # Scale invariance check: uniform 3x scaling preserves fill energy
                e_f3, _, _ = eval_xy_native(
                    base_pos * 3.0, ctx["xy0"], ctx["members"], ctx["face_indices"], ctx["edge2_indices"],
                    ctx["min_face_areas"], ctx["edge2_target_len"], ctx["layers"], ctx["node_z_span"],
                    cfg_fill, med_edge_ref=0.5, rms_ref=rms0 * 3.0, d_min_norm=1e-3,
                    w_area_floor=0.0, compute_grad=False, library_path=self.lib_path,
                )
                self.assertAlmostEqual(e_f, e_f3, places=8)

    def test_central_fd_combined_v3_all_new_terms(self) -> None:
        ctx = _make_mixed_orientation_problem()
        pos = ctx["pos"] * 1.45
        rms0 = _rms_radius(ctx["pos"])
        areas = _face_abs_areas(pos, ctx["members"], ctx["face_indices"])
        targets = np.array([areas[0] * 5.0, areas[1] * 0.6, areas[2] * 1.3, areas[3] * 6.0], dtype=np.float64)
        cfg = _ZeroBaseCfg(
            mu=0.5,
            w_pr=1.2,
            w_pa=0.6,
            w_coh=0.8,
            w_scale=3.5,
            w_area_log=2.5,
            w_area_barrier=7.0,
            area_barrier_frac=0.25,
            fill_target_lo=0.45,
            fill_target_hi=0.75,
            scale_fair_mode=COOPT_SCALE_FAIR,
        )
        e_nat, g_nat, det = eval_xy_native(
            pos, ctx["xy0"], ctx["members"], ctx["face_indices"], ctx["edge2_indices"],
            ctx["min_face_areas"], ctx["edge2_target_len"], ctx["layers"], ctx["node_z_span"],
            cfg, med_edge_ref=0.5, rms_ref=rms0, d_min_norm=1e-3,
            area_target_per_face=targets, compute_grad=True, library_path=self.lib_path,
        )
        self.assertGreater(det["e_area_log"], 0.0)
        self.assertGreater(det["e_area_barrier"], 0.0)
        self.assertGreater(det["e_scale"], 0.0)
        fd = _central_fd_grad(
            lambda p: eval_xy_native(
                p, ctx["xy0"], ctx["members"], ctx["face_indices"], ctx["edge2_indices"],
                ctx["min_face_areas"], ctx["edge2_target_len"], ctx["layers"], ctx["node_z_span"],
                cfg, med_edge_ref=0.5, rms_ref=rms0, d_min_norm=1e-3,
                area_target_per_face=targets, compute_grad=False, library_path=self.lib_path,
            )[0],
            pos,
            eps=1e-6,
        )
        rel_err = _max_rel_err(g_nat, fd)
        self.assertLess(rel_err, 1e-5, f"Combined v3 central FD relative error too large: {rel_err}")

    def test_backward_compatibility_matches_coopt_v2_exactly(self) -> None:
        ctx = _make_rich_v2_problem()
        cfg = CooptV2Config(
            level_id="v2_compat",
            mu=1.2,
            free_init=False,
            inner_steps=25,
            w_pr=1.8,
            w_pa=0.9,
            w_conv=3.0,
            w_sep=14.0,
            w_fi=12.0,
            fi_pillar_boost=2.5,
            w_coh=0.4,
            w_proj=4.5,
            w_scale=6.0,
            w_edge2=0.35,
            sep_margin_frac=0.12,
            pen_margin_frac=0.10,
            proj_margin_frac=0.05,
            lse_tau_frac=0.14,
        )

        # Native default call (no v3 kwargs)
        e_def, g_def, det_def = eval_xy_native(
            pos=ctx["xy_norm"], xy0=ctx["xy0_norm"], members=ctx["members"],
            face_indices=ctx["face_indices"], edge2_indices=ctx["edge2_indices"],
            min_face_areas=ctx["min_face_areas"], edge2_target_len=ctx["edge2_target_len"],
            layers=ctx["layers"], node_z_span=ctx["node_z_span"], cfg=cfg,
            med_edge_ref=ctx["med_edge_ref"], rms_ref=ctx["rms_ref"],
            d_min_norm=ctx["d_min_norm"], compute_grad=True, library_path=self.lib_path,
        )
        # Native explicit-zero call
        e_zero, g_zero, det_zero = eval_xy_native(
            pos=ctx["xy_norm"], xy0=ctx["xy0_norm"], members=ctx["members"],
            face_indices=ctx["face_indices"], edge2_indices=ctx["edge2_indices"],
            min_face_areas=ctx["min_face_areas"], edge2_target_len=ctx["edge2_target_len"],
            layers=ctx["layers"], node_z_span=ctx["node_z_span"], cfg=cfg,
            med_edge_ref=ctx["med_edge_ref"], rms_ref=ctx["rms_ref"],
            d_min_norm=ctx["d_min_norm"],
            area_target_per_face=None, w_area_log=0.0, w_area_barrier=0.0,
            area_barrier_frac=0.25, fill_target_lo=0.0, fill_target_hi=0.0,
            scale_fair_mode=COOPT_SCALE_LEGACY,
            compute_grad=True, library_path=self.lib_path,
        )
        self.assertEqual(det_def["e_area_log"], 0.0)
        self.assertEqual(det_def["e_area_barrier"], 0.0)
        self.assertEqual(det_def["e_area"], 0.0)
        self.assertEqual(e_def, e_zero)
        np.testing.assert_array_equal(g_def, g_zero)
        self.assertEqual(det_def, det_zero)

        # Compare against Python coopt_v2 reference
        flat = _build_flat_face_arrays(ctx["members"], ctx["face_indices"])
        layers_face = np.array([int(ctx["layers"][fi]) for fi in ctx["face_indices"]], dtype=float)
        coh_ia_l, coh_ib_l, coh_w_l = [], [], []
        for a_i, b_i, cnt in ctx["shared_face_pairs"]:
            fi, fj = ctx["face_indices"][a_i], ctx["face_indices"][b_i]
            dz = abs(int(ctx["layers"][fi]) - int(ctx["layers"][fj]))
            if dz > 0:
                ki, kj = len(ctx["members"][fi]), len(ctx["members"][fj])
                coh_ia_l.append(a_i)
                coh_ib_l.append(b_i)
                coh_w_l.append((float(cnt) / np.sqrt(float(ki * kj))) * (1.0 + 0.15 * dz))

        sep_margin = cfg.sep_margin_frac * ctx["med_edge_ref"]
        pen_margin = cfg.pen_margin_frac * ctx["med_edge_ref"]
        proj_margin = cfg.proj_margin_frac * max(ctx["med_edge_ref"], 0.05)
        sep_tau = max(cfg.lse_tau_frac * sep_margin, 1e-4)
        _, _, sa_init, _, _ = _eval_shape_energy_and_grad(
            ctx["xy_norm"], flat, ctx["members"], ctx["face_indices"],
            ctx["min_face_areas"], cfg.w_pr, cfg.w_pa, cfg.w_conv, 0.45 * cfg.w_scale,
            compute_grad=False,
        )
        active = _refresh_active_constraints_v2(
            pos=ctx["xy_norm"], members=ctx["members"], face_indices=ctx["face_indices"],
            face_sets=ctx["face_sets"], shared_pair_set=ctx["shared_pair_set"],
            layers=ctx["layers"], node_z_span=ctx["node_z_span"], sa_all=sa_init,
            sep_margin=sep_margin, pen_margin=pen_margin, proj_margin=proj_margin,
            fi_pillar_boost=cfg.fi_pillar_boost,
        )
        e2_u = np.array([int(ctx["members"][ei][0]) for ei in ctx["edge2_indices"]], dtype=int)
        e2_v = np.array([int(ctx["members"][ei][1]) for ei in ctx["edge2_indices"]], dtype=int)
        e_py, g_py, _, _ = _eval_total_xy_energy_and_grad(
            pos=ctx["xy_norm"], xy0=ctx["xy0_norm"], flat=flat, members=ctx["members"],
            face_indices=ctx["face_indices"], min_face_areas=ctx["min_face_areas"],
            active=active, coh_ia=np.asarray(coh_ia_l, dtype=int),
            coh_ib=np.asarray(coh_ib_l, dtype=int), coh_w=np.asarray(coh_w_l, dtype=float),
            e2_u=e2_u, e2_v=e2_v, e2_target=ctx["edge2_target_len"],
            layers_face=layers_face, cfg=cfg, med_edge_ref=ctx["med_edge_ref"],
            rms_ref=ctx["rms_ref"], sep_tau=sep_tau, pen_margin=pen_margin,
            proj_margin=proj_margin, compute_grad=True,
        )
        self.assertAlmostEqual(e_def, e_py, places=7)
        np.testing.assert_allclose(g_def, g_py, rtol=1e-6, atol=1e-6)

        # Optimization bit-for-bit parity between default and explicit-zero kwargs
        xy_def, mem_def, info_def = optimize_xy_coopt_25d(
            ctx["xy_norm"], ctx["xy0_norm"], ctx["members"], ctx["face_indices"],
            ctx["edge2_indices"], ctx["min_face_areas"], ctx["edge2_target_len"],
            ctx["layers"], ctx["node_z_span"], cfg,
            med_edge_ref=ctx["med_edge_ref"], rms_ref=ctx["rms_ref"], d_min_norm=ctx["d_min_norm"],
            backend="native", library_path=self.lib_path,
        )
        xy_zero, mem_zero, info_zero = optimize_xy_coopt_25d(
            ctx["xy_norm"], ctx["xy0_norm"], ctx["members"], ctx["face_indices"],
            ctx["edge2_indices"], ctx["min_face_areas"], ctx["edge2_target_len"],
            ctx["layers"], ctx["node_z_span"], cfg,
            med_edge_ref=ctx["med_edge_ref"], rms_ref=ctx["rms_ref"], d_min_norm=ctx["d_min_norm"],
            area_target_per_face=None, w_area_log=0.0, w_area_barrier=0.0,
            scale_fair_mode=COOPT_SCALE_LEGACY,
            backend="native", library_path=self.lib_path,
        )
        np.testing.assert_array_equal(xy_def, xy_zero)
        self.assertEqual(info_def["energy_after"], info_zero["energy_after"])
        for a, b in zip(mem_def, mem_zero):
            np.testing.assert_array_equal(a, b)

    def test_no_area_or_rms_collapse_under_strong_shrink_pressure(self) -> None:
        """Under strong cohesion + separation + scale pressure, v3 area preservation + scale_fair_mode
        must prevent bean-shrinking polygon collapse and RMS collapse."""
        # Well-shaped regular polygons around origin (outer radius > legacy kRLimit=0.78),
        # bridged across layers (strong E_coh) plus a small squeezed triangle (strong E_sep).
        pts_list: list[list[float]] = []
        members: list[np.ndarray] = []
        layers_l: list[int] = []

        def _add_reg(cx: float, cy: float, r: float, k: int, layer: int, shared_v: int | None = None) -> None:
            idxs: list[int] = []
            if shared_v is not None:
                idxs.append(shared_v)
                ang0 = float(np.arctan2(pts_list[shared_v][1] - cy, pts_list[shared_v][0] - cx))
                for j in range(1, k):
                    a = ang0 + 2.0 * np.pi * j / k
                    idxs.append(len(pts_list))
                    pts_list.append([cx + r * float(np.cos(a)), cy + r * float(np.sin(a))])
            else:
                for j in range(k):
                    a = 2.0 * np.pi * j / k + 0.2
                    idxs.append(len(pts_list))
                    pts_list.append([cx + r * float(np.cos(a)), cy + r * float(np.sin(a))])
            members.append(np.array(idxs, dtype=np.int64))
            layers_l.append(layer)

        _add_reg(-0.85, -0.55, 0.35, 4, 0)
        _add_reg(0.85, -0.55, 0.35, 4, 1)
        _add_reg(0.85, 0.55, 0.38, 5, 0)
        _add_reg(-0.85, 0.55, 0.38, 5, 1)
        _add_reg(-0.30, -0.15, 0.25, 3, 2, shared_v=0)
        _add_reg(0.30, 0.15, 0.25, 3, 2, shared_v=4)
        _add_reg(0.00, -0.05, 0.16, 3, 0)

        pos0 = np.array(pts_list, dtype=np.float64)
        face_indices = list(range(len(members)))
        layers = np.array(layers_l, dtype=np.int64)
        min_face_areas = np.full(len(face_indices), 1e-6, dtype=np.float64)
        node_z_span = _compute_node_z_spans(len(pos0), members, layers)
        init_areas = _face_abs_areas(pos0, members, face_indices)
        rms_ref = _rms_radius(pos0)
        self.assertGreater(float(np.max(np.linalg.norm(pos0, axis=1))), 1.0)

        # Strong shrink pressure: strong w_coh + strong w_sep + strong w_scale, mu=0 (free)
        stress_cfg = CooptV2Config(
            level_id="shrink_stress",
            mu=0.0,
            free_init=True,
            inner_steps=80,
            refresh_interval=5,
            w_pr=1.6,
            w_pa=0.8,
            w_conv=2.0,
            w_sep=20.0,
            w_fi=10.0,
            w_coh=3.5,
            w_proj=2.0,
            w_scale=10.0,
            w_edge2=0.0,
            step_scale=0.30,
            max_step_frac=0.05,
        )

        # (1) Legacy mode (w_area_log=0, w_area_barrier=0, scale_fair_mode=0)
        xy_leg, mem_leg, info_leg = optimize_xy_coopt_25d(
            pos0, pos0, members, face_indices, [], min_face_areas, np.zeros(0),
            layers, node_z_span, stress_cfg,
            med_edge_ref=0.40, rms_ref=rms_ref, d_min_norm=0.005,
            optimizer_mode="lbfgs", backend="native", library_path=self.lib_path,
        )
        areas_leg = _face_abs_areas(xy_leg, mem_leg, face_indices)
        rms_leg = _rms_radius(xy_leg)

        # (2) v3 scale-fair mode (w_area_log > 0 + w_area_barrier > 0 + scale_fair_mode=1)
        xy_v3, mem_v3, info_v3 = optimize_xy_coopt_25d(
            pos0, pos0, members, face_indices, [], min_face_areas, np.zeros(0),
            layers, node_z_span, stress_cfg,
            med_edge_ref=0.40, rms_ref=rms_ref, d_min_norm=0.005,
            area_target_per_face=init_areas,
            w_area_log=8.0,
            w_area_barrier=20.0,
            area_barrier_frac=0.40,
            scale_fair_mode=COOPT_SCALE_FAIR,
            optimizer_mode="lbfgs", backend="native", library_path=self.lib_path,
        )
        areas_v3 = _face_abs_areas(xy_v3, mem_v3, face_indices)
        rms_v3 = _rms_radius(xy_v3)

        self.assertEqual(info_v3["invalid_faces_after"], 0)
        self.assertEqual(info_v3["degenerate_faces_after"], 0)
        for fi in face_indices:
            self.assertEqual(Counter(mem_v3[fi].tolist()), Counter(members[fi].tolist()))
            pts = xy_v3[mem_v3[fi]]
            self.assertTrue(simple_ring_non_crossing(pts))
            self.assertTrue(Polygon(pts).is_valid)

        # v3 preserves both face area ratios and RMS scale without collapsing
        min_ratio_v3 = float(np.min(areas_v3 / init_areas))
        med_ratio_v3 = float(np.median(areas_v3 / init_areas))
        min_ratio_leg = float(np.min(areas_leg / init_areas))
        self.assertLess(min_ratio_leg, 0.30, f"Expected legacy mode to exhibit area collapse, got {min_ratio_leg}")
        self.assertGreater(min_ratio_v3, 0.80, f"v3 min area ratio collapsed: {min_ratio_v3}")
        self.assertGreater(med_ratio_v3, 0.85, f"v3 median area ratio collapsed: {med_ratio_v3}")
        self.assertGreater(rms_v3 / rms_ref, 0.85, f"v3 RMS collapsed: {rms_v3 / rms_ref}")
        # v3 resists shrinkage pressure dramatically better than legacy mode
        self.assertGreater(min_ratio_v3, min_ratio_leg)
        self.assertGreater(rms_v3, rms_leg)

    def test_invalid_v3_params_rejected(self) -> None:
        ctx = _make_mixed_orientation_problem()
        cfg = _ZeroBaseCfg()
        with self.assertRaises(RuntimeError):
            eval_xy_native(
                ctx["pos"], ctx["xy0"], ctx["members"], ctx["face_indices"], [],
                ctx["min_face_areas"], ctx["edge2_target_len"], ctx["layers"], ctx["node_z_span"],
                cfg, med_edge_ref=0.5, rms_ref=0.8, d_min_norm=1e-3,
                w_area_log=-1.0, library_path=self.lib_path,
            )
        with self.assertRaises(RuntimeError):
            eval_xy_native(
                ctx["pos"], ctx["xy0"], ctx["members"], ctx["face_indices"], [],
                ctx["min_face_areas"], ctx["edge2_target_len"], ctx["layers"], ctx["node_z_span"],
                cfg, med_edge_ref=0.5, rms_ref=0.8, d_min_norm=1e-3,
                scale_fair_mode=2, library_path=self.lib_path,
            )
        with self.assertRaises(RuntimeError):
            eval_xy_native(
                ctx["pos"], ctx["xy0"], ctx["members"], ctx["face_indices"], [],
                ctx["min_face_areas"], ctx["edge2_target_len"], ctx["layers"], ctx["node_z_span"],
                cfg, med_edge_ref=0.5, rms_ref=0.8, d_min_norm=1e-3,
                fill_target_lo=0.6, fill_target_hi=0.3, scale_fair_mode=COOPT_SCALE_FAIR,
                library_path=self.lib_path,
            )
        with self.assertRaises(ValueError):
            eval_xy_native(
                ctx["pos"], ctx["xy0"], ctx["members"], ctx["face_indices"], [],
                ctx["min_face_areas"], ctx["edge2_target_len"], ctx["layers"], ctx["node_z_span"],
                cfg, med_edge_ref=0.5, rms_ref=0.8, d_min_norm=1e-3,
                area_target_per_face=np.array([0.1, 0.2]), library_path=self.lib_path,
            )


if __name__ == "__main__":
    unittest.main()
