"""Unit tests for the sparse C++17 Layer-Pressure Co-Unfolding kernel."""

from __future__ import annotations

import math
import time
import unittest

import numpy as np
from scipy.optimize import minimize

from native.co_unfold_kernel import (
    DEFAULT_LIBRARY,
    TERM_NAMES,
    CoUnfoldKernel,
)


def _signed_area(pts: np.ndarray) -> float:
    x = pts[:, 0]
    y = pts[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y))


def _regularity_ratio(pts: np.ndarray) -> float:
    k = len(pts)
    diffs = np.roll(pts, -1, axis=0) - pts
    perim = float(np.sum(np.hypot(diffs[:, 0], diffs[:, 1])))
    area = abs(_signed_area(pts))
    return (perim * perim) / (4.0 * k * math.tan(math.pi / k) * max(area, 1e-12))


def _make_mixed_fixture():
    """6 faces (CCW & CW, healthy & elongated, overlapping & disjoint, plus 1 binary edge)."""
    # 18 vertices total
    ref_xy = np.array([
        # F0: CCW square [0, 2] x [0, 2]
        [0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0],
        # F1: overlapping CCW square [0.8, 2.8] x [0.5, 2.5] (shares no vertices with F0)
        [0.8, 0.5], [2.8, 0.5], [2.8, 2.5], [0.8, 2.5],
        # F2: CW pentagon overlapping F1 & sharing vertex 5
        [2.8, 0.5], [2.2, 2.9], [4.1, 3.3], [4.8, 1.8], [3.9, 0.2],
        # F3: elongated skinny triangle (high regularity ratio > 2.0) overlapping F0
        [-0.4, 0.6], [3.6, 0.9], [1.4, 1.35],
        # F4: small triangle sharing vertex 3 with F0
        [-1.2, 1.5], [-0.4, 3.2],
    ], dtype=np.float64)
    # Note: vertex 8 is duplicate position of 5; keep distinct node indices for clean CSR
    # Faces:
    #   F0: [0, 1, 2, 3] (CCW)
    #   F1: [4, 5, 6, 7] (CCW)
    #   F2: [8, 9, 10, 11, 12] (CW)
    #   F3: [13, 14, 15] (CCW skinny triangle)
    #   F4: [3, 16, 17] (CCW, shares vertex 3 with F0)
    #   F5: [0, 16] (binary edge, k=2)
    faces = [
        [0, 1, 2, 3],
        [4, 5, 6, 7],
        [8, 9, 10, 11, 12],
        [13, 14, 15],
        [3, 16, 17],
        [0, 16],
    ]
    offsets = [0]
    flat = []
    for f in faces:
        flat.extend(f)
        offsets.append(len(flat))
    return (
        np.array(offsets, dtype=np.int32),
        np.array(flat, dtype=np.int32),
        ref_xy,
        faces,
    )


def _central_fd_gradient(kernel: CoUnfoldKernel, xy: np.ndarray, eval_kwargs: dict, eps: float = 1e-6) -> np.ndarray:
    x0 = np.asarray(xy, dtype=np.float64).ravel().copy()
    fd = np.zeros_like(x0)
    for i in range(len(x0)):
        xp = x0.copy()
        xm = x0.copy()
        xp[i] += eps
        xm[i] -= eps
        ep, _, _ = kernel.evaluate(xp, return_grad=False, **eval_kwargs)
        em, _, _ = kernel.evaluate(xm, return_grad=False, **eval_kwargs)
        fd[i] = (ep - em) / (2.0 * eps)
    return fd.reshape(xy.shape)


class CoUnfoldKernelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        if not DEFAULT_LIBRARY.is_file():
            raise unittest.SkipTest(
                f"Native co_unfold_kernel library not built at {DEFAULT_LIBRARY}."
            )

    def _assert_grad_matches_fd(
        self,
        kernel: CoUnfoldKernel,
        xy: np.ndarray,
        eval_kwargs: dict,
        *,
        eps: float = 1e-6,
        atol: float = 1e-6,
        rtol: float = 1e-6,
        unfrozen_only: np.ndarray | None = None,
    ) -> tuple[float, np.ndarray, dict[str, float]]:
        energy, grad, terms = kernel.evaluate(xy, return_grad=True, **eval_kwargs)
        self.assertIsNotNone(grad)
        assert grad is not None
        self.assertTrue(math.isfinite(energy))
        self.assertTrue(np.all(np.isfinite(grad)))
        self.assertAlmostEqual(energy, sum(terms.values()), places=10)

        fd = _central_fd_gradient(kernel, xy, eval_kwargs, eps=eps)
        if unfrozen_only is not None:
            mask = (np.asarray(unfrozen_only) == 0)
            g_cmp = grad[mask]
            fd_cmp = fd[mask]
        else:
            g_cmp = grad
            fd_cmp = fd
        abs_err = np.abs(g_cmp - fd_cmp)
        rel_err = abs_err / np.maximum(1.0, np.maximum(np.abs(g_cmp), np.abs(fd_cmp)))
        max_abs = float(np.max(abs_err)) if abs_err.size else 0.0
        max_rel = float(np.max(rel_err)) if rel_err.size else 0.0
        self.assertLess(
            max_rel, rtol,
            f"Gradient relative error {max_rel:.3e} >= {rtol:.1e} (max_abs={max_abs:.3e})",
        )
        self.assertLess(
            max_abs, atol * max(1.0, float(np.max(np.abs(fd_cmp))) if fd_cmp.size else 1.0),
            f"Gradient absolute error {max_abs:.3e} exceeded tolerance",
        )
        return energy, grad, terms

    def _build_full_eval_kwargs(self, ref_xy: np.ndarray, faces: list[list[int]]) -> dict:
        rng = np.random.default_rng(1234)
        n_faces = len(faces)
        G = 8
        rho_grid = rng.uniform(0.1, 2.5, size=(G, G))
        ref_areas = np.array([
            abs(_signed_area(ref_xy[f])) if len(f) >= 3 else 0.0
            for f in faces
        ], dtype=np.float64)
        return {
            # Term (1)
            "pair_a": np.array([0, 0, 1, 0, 2], dtype=np.int32),
            "pair_b": np.array([1, 3, 2, 4, 3], dtype=np.int32),
            "pair_weight": np.array([4.5, 2.8, 3.2, 0.4, 1.7], dtype=np.float64),
            "pair_margin": np.array([0.25, 0.15, 0.10, 0.0, 0.20], dtype=np.float64),
            "w_sep": 1.3,
            # Term (2)
            "w_void": 2.1,
            "w_tgt": 1.4,
            "w_grid": 0.9,
            "face_pressure": np.array([0.9, 0.85, 0.6, 0.75, 0.3, 0.2], dtype=np.float64),
            "face_target_xy": np.array([
                [-2.0, -1.5], [3.5, 4.0], [5.5, 1.0], [1.0, -2.0], [-2.5, 3.5], [0.0, 0.0],
            ], dtype=np.float64),
            "has_target": np.array([1, 1, 0, 1, 1, 0], dtype=np.uint8),
            "rho_grid": rho_grid,
            "grid_bounds": (-2.5, 6.0, -2.0, 5.0),
            # Term (3)
            "w_can": 1.6,
            "delta_vis": 0.035,
            "elevation_deg": 35.0,
            "face_z": np.array([0.0, 1.2, 2.5, 0.5, 3.0, 1.0], dtype=np.float64),
            "can_u": np.array([1, 2, 3], dtype=np.int32),
            "can_v": np.array([0, 1, 0], dtype=np.int32),
            "can_weight": np.array([1.0, 0.65, 0.8], dtype=np.float64),
            # Term (4a)
            "w_rigid": 3.5,
            "reg_blend": np.array([0.0, 0.25, 0.5, 1.0, 0.35, 0.0], dtype=np.float64),
            "face_target_area": np.array([4.0, 3.2, 4.5, 1.2, 1.4, 0.0], dtype=np.float64),
            # Term (4b)
            "w_guard": 4.2,
            "w_flip_mult": 8.0,
            "min_edge_len": 1.6,
            "face_area_min": np.maximum(0.85 * ref_areas, 0.0),
            "face_area_max": np.maximum(1.15 * ref_areas, 0.0),
            "prox_a": np.array([1, 2, 5], dtype=np.int32),
            "prox_b": np.array([4, 7, 8], dtype=np.int32),
            "min_vertex_dist": 1.5,
            # Term (5)
            "w_box": 2.7,
            "box_bounds": (-0.6, 4.2, 0.1, 3.0),
            # Term (6)
            "w_anc": 1.8,
        }

    def test_finite_difference_gradients_all_six_terms_individual_and_combined(self):
        offsets, flat, ref_xy, faces = _make_mixed_fixture()
        rng = np.random.default_rng(42)
        # Perturb enough to activate area lower/upper, flip, edge, proximity, and box barriers.
        xy = ref_xy + rng.normal(0.0, 0.22, size=ref_xy.shape)
        # Deliberately push vertex 10 outside box_bounds and squeeze face 3 area below min/flip.
        xy[10] = [5.3, 4.1]
        xy[13] = [-1.4, -0.5]
        # Invert face 4 to also verify smooth orientation-flip gradient through negative area!
        xy[16], xy[17] = xy[17].copy(), xy[16].copy()

        full_kw = self._build_full_eval_kwargs(ref_xy, faces)

        with CoUnfoldKernel(offsets, flat, ref_xy, n_dirs_2d=64, n_dirs_proj=16) as kernel:
            # 1. Each term individually
            individual_configs = [
                ("term1_sep_2d", {
                    "pair_a": full_kw["pair_a"], "pair_b": full_kw["pair_b"],
                    "pair_weight": full_kw["pair_weight"], "pair_margin": full_kw["pair_margin"],
                    "w_sep": full_kw["w_sep"],
                }, "sep_2d"),
                ("term2a_void_target", {
                    "w_sep": 0.0, "w_void": full_kw["w_void"], "w_tgt": full_kw["w_tgt"], "w_grid": 0.0,
                    "face_pressure": full_kw["face_pressure"],
                    "face_target_xy": full_kw["face_target_xy"],
                    "has_target": full_kw["has_target"],
                }, "void_target"),
                ("term2b_void_grid", {
                    "w_sep": 0.0, "w_void": full_kw["w_void"], "w_tgt": 0.0, "w_grid": full_kw["w_grid"],
                    "face_pressure": full_kw["face_pressure"],
                    "rho_grid": full_kw["rho_grid"], "grid_bounds": full_kw["grid_bounds"],
                }, "void_grid"),
                ("term3_canopy_proj", {
                    "w_sep": 0.0, "w_can": full_kw["w_can"], "delta_vis": full_kw["delta_vis"],
                    "elevation_deg": full_kw["elevation_deg"], "face_z": full_kw["face_z"],
                    "can_u": full_kw["can_u"], "can_v": full_kw["can_v"],
                    "can_weight": full_kw["can_weight"],
                }, "canopy_proj"),
                ("term4a_shape_arap_reg", {
                    "w_sep": 0.0, "w_rigid": full_kw["w_rigid"],
                    "reg_blend": full_kw["reg_blend"],
                    "face_target_area": full_kw["face_target_area"],
                }, "shape_arap_reg"),
                ("term4b_guard_soft", {
                    "w_sep": 0.0, "w_guard": full_kw["w_guard"],
                    "w_flip_mult": full_kw["w_flip_mult"],
                    "min_edge_len": full_kw["min_edge_len"],
                    "face_area_min": full_kw["face_area_min"],
                    "face_area_max": full_kw["face_area_max"],
                    "prox_a": full_kw["prox_a"], "prox_b": full_kw["prox_b"],
                    "min_vertex_dist": full_kw["min_vertex_dist"],
                }, "guard_soft"),
                ("term5_box_canvas", {
                    "w_sep": 0.0, "w_box": full_kw["w_box"], "box_bounds": full_kw["box_bounds"],
                }, "box_canvas"),
                ("term6_anchor_ref", {
                    "w_sep": 0.0, "w_anc": full_kw["w_anc"],
                }, "anchor_ref"),
            ]

            for label, kw, expected_term in individual_configs:
                with self.subTest(term=label):
                    energy, grad, terms = self._assert_grad_matches_fd(kernel, xy, kw)
                    self.assertGreater(terms[expected_term], 0.0, f"{label} should be active (>0)")
                    self.assertGreater(float(np.linalg.norm(grad)), 0.0)
                    for name in TERM_NAMES:
                        if name != expected_term:
                            self.assertEqual(terms[name], 0.0)

            # 2. All 6 terms combined across multiple random perturbations
            for seed in (101, 202, 303):
                with self.subTest(combined_seed=seed):
                    rng_s = np.random.default_rng(seed)
                    xy_s = ref_xy + rng_s.normal(0.0, 0.25, size=ref_xy.shape)
                    xy_s[10] = [5.2, 3.8]
                    e_all, g_all, terms_all = self._assert_grad_matches_fd(kernel, xy_s, full_kw)
                    self.assertGreater(e_all, 0.0)
                    self.assertGreater(float(np.linalg.norm(g_all)), 0.0)
                    for name in TERM_NAMES:
                        self.assertGreater(terms_all[name], 0.0)

            # 3. Exact symmetry tie-case for Term (1): two concentric axis-aligned squares
            #    (verifies C^1 smooth-max eliminates hard-max axis-switching kinks).
            with self.subTest(term="term1_concentric_tie"):
                sq_a = np.array([[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]], dtype=np.float64)
                sq_b = np.array([[-0.8, -0.8], [0.8, -0.8], [0.8, 0.8], [-0.8, 0.8]], dtype=np.float64)
                xy_tie = np.vstack([sq_a, sq_b])
                off_tie = np.array([0, 4, 8], dtype=np.int32)
                flat_tie = np.arange(8, dtype=np.int32)
                with CoUnfoldKernel(off_tie, flat_tie, xy_tie, n_dirs_2d=64, n_dirs_proj=16) as k_tie:
                    e_t, _, terms_t = self._assert_grad_matches_fd(
                        k_tie,
                        xy_tie,
                        {
                            "pair_a": np.array([0], dtype=np.int32),
                            "pair_b": np.array([1], dtype=np.int32),
                            "pair_weight": np.array([3.0], dtype=np.float64),
                            "pair_margin": np.array([0.1], dtype=np.float64),
                            "w_sep": 1.5,
                        },
                    )
                    self.assertGreater(e_t, 0.0)
                    self.assertGreater(terms_t["sep_2d"], 0.0)

    def test_frozen_mask_strict_zero_gradient_and_unfrozen_exactness(self):
        offsets, flat, ref_xy, faces = _make_mixed_fixture()
        n_nodes = len(ref_xy)
        frozen = np.zeros(n_nodes, dtype=np.uint8)
        frozen[[0, 3, 5, 10, 14]] = 1

        rng = np.random.default_rng(77)
        xy = ref_xy + rng.normal(0.0, 0.18, size=ref_xy.shape)
        xy[10] = [5.5, 4.2]  # frozen vertex outside box -> must STILL have exact 0.0 grad!
        full_kw = self._build_full_eval_kwargs(ref_xy, faces)

        with CoUnfoldKernel(offsets, flat, ref_xy, frozen_mask=frozen) as kernel:
            _, grad, _ = self._assert_grad_matches_fd(
                kernel, xy, full_kw, unfrozen_only=frozen,
            )
            assert grad is not None
            # Strict exact 0.0 on every frozen vertex
            np.testing.assert_array_equal(grad[frozen == 1], 0.0)
            # Nonzero gradients on unfrozen vertices
            self.assertGreater(float(np.max(np.abs(grad[frozen == 0]))), 1e-3)

            # Verify L-BFGS-B optimization keeps frozen vertices bit-for-bit fixed
            obj_fn = kernel.make_lbfgs_objective(**full_kw)
            res = minimize(obj_fn, xy.ravel(), method="L-BFGS-B", jac=True, options={"maxiter": 15})
            xy_opt = res.x.reshape(ref_xy.shape)
            np.testing.assert_array_equal(xy_opt[frozen == 1], xy[frozen == 1])
            self.assertGreater(float(np.max(np.abs(xy_opt[frozen == 0] - xy[frozen == 0]))), 1e-4)

    def test_oblique_projection_matches_visnotes_visibility_sign_and_axis(self):
        """Verify Term (3) oblique projection shift direction matches visnotes_visibility.py."""
        from experiments.visnotes_visibility import projection_matrix

        # Two identical small squares at different XY offsets.
        # Choose offset so at az=45 deg, elevated F1 (z=10) projects directly ON TOP of F0 (z=0),
        # whereas at z_1=-10 (or swapped z) they are well separated in az=45.
        a, b, d, e, z_step = projection_matrix(45.0, elevation=35.0, z_step_ratio=0.05)
        M = np.array([[a, b], [d, e]], dtype=np.float64)
        # Normalized canvas span S_ref = 10.0; shift for dz=+10 is +10 * z_step * S_ref along +v.
        s_ref = 10.0
        # We want M @ delta_p + [0, 10 * z_step * s_ref] == [0, 0] => delta_p = M^{-1} @ [0, -10*z_step*s_ref].
        delta_p = np.linalg.solve(M, np.array([0.0, -10.0 * z_step * s_ref]))
        sq = np.array([[-0.3, -0.3], [0.3, -0.3], [0.3, 0.3], [-0.3, 0.3]], dtype=np.float64)
        # Add 2 anchor vertices at (-5, -5) and (5, 5) (not in F0/F1) so s_ref=10.0 naturally.
        # Slight asymmetric jitter avoids exact axis-tie kinks in central FD while keeping strong overlap.
        ref_xy = np.vstack([sq, sq + delta_p + np.array([0.07, -0.04]), [[-5.0, -5.0], [5.0, 5.0]]])
        offsets = np.array([0, 4, 8], dtype=np.int32)
        flat = np.array([0, 1, 2, 3, 4, 5, 6, 7], dtype=np.int32)

        with CoUnfoldKernel(offsets, flat, ref_xy, s_ref=s_ref, n_dirs_2d=64, n_dirs_proj=16) as kernel:
            kw_base = dict(
                w_sep=0.0, w_can=1.0, delta_vis=0.05, elevation_deg=35.0,
                can_u=np.array([1], dtype=np.int32),
                can_v=np.array([0], dtype=np.int32),
                can_weight=np.array([1.0], dtype=np.float64),
            )
            # At face_z=[0, 10], F1 projects straight onto F0 at az=45 (and symmetrically at 225 -> separated).
            # At face_z=[0, 0], F0 and F1 are disjoint in 2D (|delta_p| ~ 7.1 >> 0.6), so ALL 4 azimuths have 0 overlap!
            e_zero, _, t_zero = kernel.evaluate(ref_xy, face_z=np.array([0.0, 0.0]), **kw_base)
            e_hit, g_hit, t_hit = kernel.evaluate(ref_xy, face_z=np.array([0.0, 10.0]), **kw_base)
            self.assertEqual(t_zero["canopy_proj"], 0.0)
            self.assertGreater(t_hit["canopy_proj"], 0.1)
            self.assertGreater(e_hit, e_zero)
            self.assertGreater(float(np.linalg.norm(g_hit)), 0.0)
            self._assert_grad_matches_fd(kernel, ref_xy, {**kw_base, "face_z": np.array([0.0, 10.0])})

    def test_elastic_phase_e_to_rigid_phase_r_unfolding_and_recovery(self):
        """Verify Phase E allows large displacement (no hardcoded wall) and Phase R recovers area & shape."""
        # 4 overlapping polygons clustered near the center of a [-5, 5] x [-5, 5] canvas:
        # F0, F1, F2: healthy squares overlapping tightly at center
        # F3: severely elongated skinny triangle (regularity ratio > 3.0) overlapping center
        sq0 = np.array([[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]])
        sq1 = sq0 + np.array([0.25, 0.20])
        sq2 = sq0 + np.array([-0.20, 0.25])
        skinny = np.array([[-2.2, -0.15], [2.2, -0.15], [0.0, 0.35]])  # very skinny triangle
        # Canvas boundary anchor vertices (frozen)
        corners = np.array([[-5.0, -5.0], [5.0, 5.0]])
        ref_xy = np.vstack([sq0, sq1, sq2, skinny, corners])
        offsets = np.array([0, 4, 8, 12, 15], dtype=np.int32)
        flat = np.arange(15, dtype=np.int32)
        frozen = np.zeros(len(ref_xy), dtype=np.uint8)
        frozen[15:] = 1

        ref_areas = np.array([
            abs(_signed_area(ref_xy[offsets[f]:offsets[f + 1]]))
            for f in range(4)
        ], dtype=np.float64)
        init_skinny_ratio = _regularity_ratio(skinny)
        self.assertGreater(init_skinny_ratio, 3.0)

        pairs_a = np.array([0, 0, 0, 1, 1, 2], dtype=np.int32)
        pairs_b = np.array([1, 2, 3, 2, 3, 3], dtype=np.int32)
        pair_w = np.array([6.0, 6.0, 5.0, 6.0, 5.0, 5.0], dtype=np.float64)
        pair_m = np.full(len(pairs_a), 0.15, dtype=np.float64)
        reg_blend = np.array([0.0, 0.0, 0.0, 0.85], dtype=np.float64)
        box = (-5.0, 5.0, -5.0, 5.0)
        targets = np.array([[-2.8, -2.5], [2.8, -2.2], [-2.5, 2.8], [2.6, 2.6]], dtype=np.float64)
        has_tgt = np.array([1, 1, 1, 1], dtype=np.uint8)
        pressure = np.array([1.0, 1.0, 1.0, 1.0], dtype=np.float64)

        with CoUnfoldKernel(offsets, flat, ref_xy, frozen_mask=frozen, s_ref=10.0) as kernel:
            # Phase E: Elastic unfolding (low w_rigid, low w_guard, w_anc=0 Free mode)
            kw_e = dict(
                pair_a=pairs_a, pair_b=pairs_b, pair_weight=pair_w, pair_margin=pair_m, w_sep=2.0,
                w_void=1.5, w_tgt=1.0, w_grid=0.0, face_pressure=pressure,
                face_target_xy=targets, has_target=has_tgt,
                w_rigid=8.0, reg_blend=reg_blend,
                w_guard=10.0, w_flip_mult=10.0, min_edge_len=0.25,
                face_area_min=0.55 * ref_areas, face_area_max=1.55 * ref_areas,
                w_box=50.0, box_bounds=box, w_anc=0.0,
            )
            e0, _, t0 = kernel.evaluate(ref_xy, **kw_e)
            res_e = minimize(
                kernel.make_lbfgs_objective(**kw_e),
                ref_xy.ravel(),
                method="L-BFGS-B",
                jac=True,
                options={"maxiter": 80},
            )
            xy_e = res_e.x.reshape(ref_xy.shape)
            _, _, te = kernel.evaluate(xy_e, **kw_e)

            # Verify large motion (far exceeding legacy ~0.1% paralysis) & huge separation drop.
            max_disp_e = float(np.max(np.hypot(xy_e[:15, 0] - ref_xy[:15, 0], xy_e[:15, 1] - ref_xy[:15, 1]))) / 10.0
            self.assertGreater(max_disp_e, 0.10, f"Phase E displacement too small: {max_disp_e:.4f}")
            self.assertLess(te["sep_2d"], 0.15 * t0["sep_2d"])
            self.assertLess(res_e.fun, e0)

            # Phase R: Rigid & Quality Shape Recovery (high w_rigid, high w_guard, hysteresis w_sep)
            kw_r = dict(
                pair_a=pairs_a, pair_b=pairs_b, pair_weight=pair_w, pair_margin=pair_m, w_sep=1.5,
                w_void=0.2, w_tgt=1.0, w_grid=0.0, face_pressure=pressure,
                face_target_xy=targets, has_target=has_tgt,
                w_rigid=150.0, reg_blend=reg_blend,
                w_guard=600.0, w_flip_mult=15.0, min_edge_len=0.25,
                face_area_min=0.70 * ref_areas, face_area_max=1.35 * ref_areas,
                w_box=200.0, box_bounds=box, w_anc=0.0,
            )
            res_r = minimize(
                kernel.make_lbfgs_objective(**kw_r),
                xy_e.ravel(),
                method="L-BFGS-B",
                jac=True,
                options={"maxiter": 80},
            )
            xy_r = res_r.x.reshape(ref_xy.shape)

            # Frozen corners untouched
            np.testing.assert_array_equal(xy_r[15:], ref_xy[15:])
            # All 4 faces keep positive orientation and recover within tightened area bounds
            for f in range(4):
                pts_r = xy_r[offsets[f]:offsets[f + 1]]
                sa = _signed_area(pts_r)
                self.assertGreater(sa, 0.0, f"Face {f} flipped orientation.")
                ratio = sa / ref_areas[f]
                self.assertGreater(ratio, 0.65, f"Face {f} area ratio too small: {ratio:.3f}")
                self.assertLess(ratio, 1.40, f"Face {f} area ratio too large: {ratio:.3f}")
            # Skinny triangle improved its regularity dramatically via quality-adaptive reg_blend!
            final_skinny_ratio = _regularity_ratio(xy_r[12:15])
            self.assertLess(final_skinny_ratio, 0.7 * init_skinny_ratio)

    def test_vispubdata_scale_performance_under_100ms(self):
        """Vispubdata-scale dense-cluster benchmark: |E|=1,200, |N_act|=15,000, all 6 terms < 100ms."""
        rng = np.random.default_rng(2026)
        n_faces = 1200
        n_nodes = 3000
        n_pairs = 15000
        n_can = 500
        n_clusters = 24
        cluster_centers = rng.uniform(-42.0, 42.0, size=(n_clusters, 2))

        centers = np.zeros((n_nodes, 2), dtype=np.float64)
        offsets = [0]
        flat = []
        cluster_faces: list[list[int]] = [[] for _ in range(n_clusters)]
        nodes_per_cluster = n_nodes // n_clusters
        faces_per_cluster = n_faces // n_clusters
        for f in range(n_faces):
            deg = int(rng.integers(3, 8))
            cid = min(n_clusters - 1, f // faces_per_cluster)
            local_f = f - cid * faces_per_cluster
            cluster_faces[cid].append(f)
            c_node_start = cid * nodes_per_cluster
            base = c_node_start + (local_f * 2) % (nodes_per_cluster - deg)
            # Place overlapping polygons inside the same spatial cluster so AABB passes realistically.
            cx = float(cluster_centers[cid, 0] + rng.normal(0.0, 2.2))
            cy = float(cluster_centers[cid, 1] + rng.normal(0.0, 2.2))
            rad = float(rng.uniform(1.5, 4.0))
            vids = [base + j for j in range(deg)]
            for j, vid in enumerate(vids):
                ang = 2.0 * math.pi * j / deg
                centers[vid, 0] = cx + rad * math.cos(ang)
                centers[vid, 1] = cy + rad * math.sin(ang)
            flat.extend(vids)
            offsets.append(len(flat))

        offsets_arr = np.array(offsets, dtype=np.int32)
        flat_arr = np.array(flat, dtype=np.int32)
        # Generate intra-cluster pairs (high real overlap fraction) + cross-cluster pairs.
        pair_a_list = []
        pair_b_list = []
        for _ in range(n_pairs):
            cid = int(rng.integers(0, n_clusters))
            members = cluster_faces[cid]
            i1 = int(rng.integers(0, len(members)))
            i2 = int(rng.integers(0, len(members) - 1))
            if i2 >= i1:
                i2 += 1
            pair_a_list.append(members[i1])
            pair_b_list.append(members[i2])
        pair_a = np.array(pair_a_list, dtype=np.int32)
        pair_b = np.array(pair_b_list, dtype=np.int32)
        pair_w = rng.uniform(1.0, 8.0, size=n_pairs)
        pair_m = rng.uniform(0.0, 0.2, size=n_pairs)
        can_u = pair_a[:n_can].copy()
        can_v = pair_b[:n_can].copy()
        can_w = rng.uniform(0.2, 1.0, size=n_can)
        face_z = rng.integers(0, 38, size=n_faces).astype(np.float64)
        face_p = rng.uniform(0.0, 1.0, size=n_faces)
        face_t = rng.uniform(-50.0, 50.0, size=(n_faces, 2))
        has_t = rng.integers(0, 2, size=n_faces, dtype=np.uint8)
        rho_grid = rng.uniform(0.0, 2.0, size=(16, 16))
        reg_blend = rng.uniform(0.0, 0.5, size=n_faces)
        frozen = np.zeros(n_nodes, dtype=np.uint8)
        frozen[:20] = 1

        kw = dict(
            pair_a=pair_a, pair_b=pair_b, pair_weight=pair_w, pair_margin=pair_m, w_sep=1.0,
            w_void=1.0, w_tgt=1.0, w_grid=0.5, face_pressure=face_p,
            face_target_xy=face_t, has_target=has_t,
            rho_grid=rho_grid, grid_bounds=(-60.0, 60.0, -60.0, 60.0),
            w_can=0.8, delta_vis=0.02, elevation_deg=35.0, face_z=face_z,
            can_u=can_u, can_v=can_v, can_weight=can_w,
            w_rigid=25.0, reg_blend=reg_blend,
            w_guard=10.0, w_flip_mult=10.0, min_edge_len=0.1,
            w_box=50.0, box_bounds=(-60.0, 60.0, -60.0, 60.0),
            w_anc=0.5,
        )

        with CoUnfoldKernel(offsets_arr, flat_arr, centers, frozen_mask=frozen, n_dirs_2d=64, n_dirs_proj=16) as kernel:
            # Warm-up
            e0, g0, t0 = kernel.evaluate(centers, **kw)
            self.assertTrue(math.isfinite(e0))
            self.assertGreater(t0["sep_2d"], 100.0, "Dense-cluster benchmark must exercise real overlaps")
            assert g0 is not None
            np.testing.assert_array_equal(g0[:20], 0.0)

            times_ms = []
            for _ in range(5):
                t_start = time.perf_counter()
                kernel.evaluate(centers, **kw)
                times_ms.append((time.perf_counter() - t_start) * 1000.0)
            median_ms = float(np.median(times_ms))
            print(f" [Vispubdata-scale 1200E/15000P dense median={median_ms:.2f}ms]", end="")
            self.assertLess(median_ms, 100.0, f"Evaluation took {median_ms:.2f}ms (target < 100ms)")

    def test_from_hypergraph_and_edge_cases(self):
        data = {
            "nodes": [
                {"id": "a", "x": 0.0, "y": 0.0},
                {"id": "b", "x": 2.0, "y": 0.0},
                {"id": "c", "x": 1.0, "y": 2.0},
                {"id": "d", "x": 1.0, "y": 0.0},  # collinear degenerate face
            ],
            "hyperedges": [
                {"id": 0, "nodes": ["a", "b", "c", "a"]},  # closed ring dedup
                {"id": 1, "nodes": ["a", "d", "b"]},       # zero-area degenerate face
            ],
        }
        with CoUnfoldKernel.from_hypergraph(data) as kernel:
            xy = np.array([[0.0, 0.0], [2.0, 0.0], [1.0, 2.0], [1.0, 0.0]], dtype=np.float64)
            e, g, terms = kernel.evaluate(xy, w_sep=0.0, w_rigid=10.0, w_guard=10.0, w_anc=0.0)
            self.assertTrue(math.isfinite(e))
            assert g is not None
            self.assertTrue(np.all(np.isfinite(g)))
            self.assertEqual(terms["anchor_ref"], 0.0)

            with self.assertRaises(ValueError):
                kernel.evaluate(xy, w_box=1.0, box_bounds=None)
            with self.assertRaises(ValueError):
                kernel.evaluate(
                    xy, w_can=1.0, face_z=None,
                    can_u=np.array([0], dtype=np.int32),
                    can_v=np.array([1], dtype=np.int32),
                    can_weight=np.array([1.0], dtype=np.float64),
                )


if __name__ == "__main__":
    unittest.main()
