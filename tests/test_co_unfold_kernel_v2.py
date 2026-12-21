"""Unit tests for ABI v2 extensions of the sparse C++17 Co-Unfolding kernel."""

from __future__ import annotations

import math
import time
import unittest

import numpy as np
from scipy.optimize import minimize

from native.co_unfold_kernel import (
    DEFAULT_LIBRARY,
    TERM_NAMES,
    TERM_NAMES_V2,
    CoUnfoldKernel,
)


def _signed_area(pts: np.ndarray) -> float:
    x = pts[:, 0]
    y = pts[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y))


def _make_v2_unit_fixture():
    """Unit-canvas fixture with CCW/CW faces, shared 1-vertex wedge, shared edge, and binary edge."""
    # 16 vertices in [0.05, 0.95]^2
    ref_xy = np.array([
        # F0 (CCW quad): [0, 1, 2, 3]
        [0.25, 0.25], [0.45, 0.25], [0.45, 0.45], [0.25, 0.45],
        # F1 (CCW quad overlapping F0, sharing 1 vertex 2): [2, 4, 5, 6]
        [0.42, 0.28], [0.60, 0.34], [0.52, 0.52],
        # F2 (CCW quad sharing edge (0, 1) with F0, folded on SAME side +y): [0, 1, 7, 8]
        [0.43, 0.42], [0.27, 0.43],
        # F3 (CW pentagon overlapping F1): [9, 10, 11, 12, 13] (CW order)
        [0.48, 0.48], [0.46, 0.66], [0.64, 0.72], [0.74, 0.56], [0.62, 0.42],
        # F4 (CCW triangle sharing vertex 3 with F0): [3, 14, 15]
        [0.14, 0.48], [0.20, 0.62],
    ], dtype=np.float64)
    faces = [
        [0, 1, 2, 3],         # F0: CCW
        [2, 4, 5, 6],         # F1: shares vertex 2 with F0 (W=1)
        [0, 1, 7, 8],         # F2: shares edge (0, 1) with F0 (W=2), same half-plane
        [9, 10, 11, 12, 13],  # F3: CW pentagon
        [3, 14, 15],          # F4: shares vertex 3 with F0 (W=1)
        [0, 14],              # F5: binary edge (k=2)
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


def _central_fd_gradient_v2(
    kernel: CoUnfoldKernel,
    xy: np.ndarray,
    eval_kwargs: dict,
    eps: float = 1e-6,
) -> np.ndarray:
    x0 = np.asarray(xy, dtype=np.float64).ravel().copy()
    fd = np.zeros_like(x0)
    for i in range(len(x0)):
        xp = x0.copy()
        xm = x0.copy()
        xp[i] += eps
        xm[i] -= eps
        ep, _, _ = kernel.evaluate_v2(xp, return_grad=False, **eval_kwargs)
        em, _, _ = kernel.evaluate_v2(xm, return_grad=False, **eval_kwargs)
        fd[i] = (ep - em) / (2.0 * eps)
    return fd.reshape(xy.shape)


class CoUnfoldKernelV2Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        if not DEFAULT_LIBRARY.is_file():
            raise unittest.SkipTest(
                f"Native co_unfold_kernel library not built at {DEFAULT_LIBRARY}."
            )

    def _assert_grad_v2_matches_fd(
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
        energy, grad, terms = kernel.evaluate_v2(xy, return_grad=True, **eval_kwargs)
        self.assertIsNotNone(grad)
        assert grad is not None
        self.assertTrue(math.isfinite(energy))
        self.assertTrue(np.all(np.isfinite(grad)))
        self.assertEqual(tuple(terms.keys()), TERM_NAMES_V2)
        self.assertAlmostEqual(energy, sum(terms.values()), places=10)

        fd = _central_fd_gradient_v2(kernel, xy, eval_kwargs, eps=eps)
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
            f"V2 gradient relative error {max_rel:.3e} >= {rtol:.1e} (max_abs={max_abs:.3e})",
        )
        self.assertLess(
            max_abs, atol * max(1.0, float(np.max(np.abs(fd_cmp))) if fd_cmp.size else 1.0),
            f"V2 gradient absolute error {max_abs:.3e} exceeded tolerance",
        )
        return energy, grad, terms

    def _build_full_v2_kwargs(self, ref_xy: np.ndarray, faces: list[list[int]]) -> dict:
        rng = np.random.default_rng(777)
        G = 8
        rho_grid = rng.uniform(0.1, 2.0, size=(G, G))
        target_areas = np.array([0.042, 0.036, 0.038, 0.050, 0.025, 0.0], dtype=np.float64)
        return {
            # ABI v2 target-scale normalization
            "use_target_scale_norm": True,
            "r_base": 0.095,
            # Term (0): sep_2d
            "pair_a": np.array([0, 0, 1, 2], dtype=np.int32),
            "pair_b": np.array([1, 2, 3, 3], dtype=np.int32),
            "pair_weight": np.array([4.0, 2.5, 3.0, 1.5], dtype=np.float64),
            "pair_margin": np.array([0.02, -0.005, 0.025, 0.0], dtype=np.float64),
            "w_sep": 2.2,
            # Term (1, 2): void_target + void_grid
            "w_void": 1.8,
            "w_tgt": 1.2,
            "w_grid": 0.8,
            "face_pressure": np.array([0.9, 0.85, 0.7, 0.8, 0.5, 0.2], dtype=np.float64),
            "face_target_xy": np.array([
                [0.20, 0.20], [0.75, 0.30], [0.25, 0.78],
                [0.80, 0.75], [0.15, 0.75], [0.50, 0.50],
            ], dtype=np.float64),
            "has_target": np.array([1, 1, 1, 0, 1, 0], dtype=np.uint8),
            "rho_grid": rho_grid,
            "grid_bounds": (0.0, 1.0, 0.0, 1.0),
            # Term (3): canopy_proj
            "w_can": 2.5,
            "delta_vis": 0.04,
            "elevation_deg": 35.0,
            "face_z": np.array([0.0, 1.0, 2.0, 1.0, 3.0, 0.0], dtype=np.float64),
            "can_u": np.array([1, 2, 3], dtype=np.int32),
            "can_v": np.array([0, 0, 1], dtype=np.int32),
            "can_weight": np.array([1.2, 0.9, 0.7], dtype=np.float64),
            # Term (4a): shape_arap_reg
            "w_rigid": 2.4,
            "reg_blend": np.array([1.0, 0.5, 1.0, 1.0, 0.75, 0.0], dtype=np.float64),
            "face_target_area": target_areas,
            # Term (4b): guard_soft
            "w_guard": 3.0,
            "w_flip_mult": 10.0,
            "min_edge_len": 0.14,
            "face_area_min": np.array([0.015, 0.014, 0.015, 0.020, 0.012, 0.0], dtype=np.float64),
            "face_area_max": np.array([0.055, 0.050, 0.050, 0.060, 0.040, 0.0], dtype=np.float64),
            "prox_a": np.array([1, 3, 4], dtype=np.int32),
            "prox_b": np.array([4, 8, 9], dtype=np.int32),
            "min_vertex_dist": 0.22,
            # Term (5): box_canvas
            "w_box": 1.5,
            "box_bounds": (0.18, 0.70, 0.20, 0.68),
            # Term (6): anchor_ref
            "w_anc": 0.9,
            # Term (8): goldi_stress (exercises d < d_lo, deadzone, and d > d_hi simultaneously)
            "goldi_u": np.array([0, 1, 2, 5, 0], dtype=np.int32),
            "goldi_v": np.array([1, 4, 6, 12, 13], dtype=np.int32),
            "goldi_dlo": np.array([0.28, 0.30, 0.05, 0.20, 0.15], dtype=np.float64),
            "goldi_dhi": np.array([0.40, 0.45, 0.35, 0.30, 0.32], dtype=np.float64),
            "goldi_w": np.array([1.0, 1.5, 1.0, 0.8, 1.2], dtype=np.float64),
            "w_goldi": 2.6,
            # Term (9a): shared-1-vertex angular wedge fan repulsion
            "wedge_v": np.array([2, 3], dtype=np.int32),
            "wedge_fa": np.array([0, 0], dtype=np.int32),
            "wedge_fb": np.array([1, 4], dtype=np.int32),
            "wedge_cos_thr": np.array([-0.85, -0.80], dtype=np.float64),
            "wedge_w": np.array([1.0, 0.75], dtype=np.float64),
            "w_wedge": 2.2,
            # Term (9b): shared-edge dihedral reflection
            "dih_u": np.array([0], dtype=np.int32),
            "dih_w": np.array([1], dtype=np.int32),
            "dih_fa": np.array([0], dtype=np.int32),
            "dih_fb": np.array([2], dtype=np.int32),
            "dih_sign": np.array([1.0], dtype=np.float64),
            "dih_eps_h": 0.25,
            "w_dih": 1.9,
            # Term (9c): Move H2-A target angular wedge guidance
            "fan_f": np.array([1, 4], dtype=np.int32),
            "fan_v": np.array([2, 3], dtype=np.int32),
            "fan_ex": np.array([-0.8, 0.6], dtype=np.float64),
            "fan_ey": np.array([0.6, -0.8], dtype=np.float64),
            "fan_cos_tol": math.cos(0.175),
            "w_fan": 1.7,
            # Term (10): 4-azimuth oblique-projection centroid staggering
            "stag_u": np.array([1, 2, 3], dtype=np.int32),
            "stag_v": np.array([0, 0, 1], dtype=np.int32),
            "stag_rmin": np.array([0.15, 0.14, 0.15], dtype=np.float64),
            "stag_sigma": 1.8,  # large enough so centroids trigger active staggering across azimuths
            "w_stag": 2.1,
        }

    def test_abi_v2_version_and_v1_parity(self):
        offsets, flat, ref_xy, faces = _make_v2_unit_fixture()
        rng = np.random.default_rng(11)
        xy = ref_xy + rng.normal(0.0, 0.02, size=ref_xy.shape)
        full_kw = self._build_full_v2_kwargs(ref_xy, faces)
        v1_keys = (
            "pair_a", "pair_b", "pair_weight", "pair_margin", "w_sep",
            "w_void", "w_tgt", "w_grid", "face_pressure", "face_target_xy", "has_target",
            "rho_grid", "grid_bounds",
            "w_can", "delta_vis", "elevation_deg", "face_z", "can_u", "can_v", "can_weight",
            "w_rigid", "reg_blend", "face_target_area",
            "w_guard", "w_flip_mult", "min_edge_len", "face_area_min", "face_area_max",
            "prox_a", "prox_b", "min_vertex_dist",
            "w_box", "box_bounds", "w_anc",
        )
        v1_kw = {k: full_kw[k] for k in v1_keys}

        with CoUnfoldKernel(offsets, flat, ref_xy, s_ref=1.0) as kernel:
            self.assertGreaterEqual(kernel.abi_version, 2)
            e1, g1, t1 = kernel.evaluate(xy, **v1_kw)
            e2, g2, t2 = kernel.evaluate_v2(xy, use_target_scale_norm=False, **v1_kw)
            self.assertAlmostEqual(e1, e2, places=13)
            assert g1 is not None and g2 is not None
            np.testing.assert_allclose(g1, g2, rtol=0.0, atol=1e-13)
            for name in TERM_NAMES:
                self.assertAlmostEqual(t1[name], t2[name], places=13)
            self.assertEqual(t2["goldi_stress"], 0.0)
            self.assertEqual(t2["hinge_wedge_dih_fan"], 0.0)
            self.assertEqual(t2["canopy_stagger"], 0.0)

    def test_all_eleven_terms_individual_and_combined_fd_gradients(self):
        offsets, flat, ref_xy, faces = _make_v2_unit_fixture()
        rng = np.random.default_rng(42)
        xy = ref_xy + rng.normal(0.0, 0.025, size=ref_xy.shape)
        # Push vertex 11 outside box_bounds and invert face 4 to test orientation flip too
        xy[11] = [0.76, 0.78]
        xy[14], xy[15] = xy[15].copy(), xy[14].copy()

        full_kw = self._build_full_v2_kwargs(ref_xy, faces)
        ts_base = {
            "use_target_scale_norm": True,
            "r_base": full_kw["r_base"],
            "face_target_area": full_kw["face_target_area"],
            "w_sep": 0.0,
        }

        with CoUnfoldKernel(offsets, flat, ref_xy, s_ref=1.0) as kernel:
            individual_configs = [
                ("term0_sep_2d", {
                    **ts_base,
                    "pair_a": full_kw["pair_a"], "pair_b": full_kw["pair_b"],
                    "pair_weight": full_kw["pair_weight"], "pair_margin": full_kw["pair_margin"],
                    "w_sep": full_kw["w_sep"],
                }, "sep_2d"),
                ("term1_void_target", {
                    **ts_base, "w_void": full_kw["w_void"], "w_tgt": full_kw["w_tgt"], "w_grid": 0.0,
                    "face_pressure": full_kw["face_pressure"],
                    "face_target_xy": full_kw["face_target_xy"],
                    "has_target": full_kw["has_target"],
                }, "void_target"),
                ("term2_void_grid", {
                    **ts_base, "w_void": full_kw["w_void"], "w_tgt": 0.0, "w_grid": full_kw["w_grid"],
                    "face_pressure": full_kw["face_pressure"],
                    "rho_grid": full_kw["rho_grid"], "grid_bounds": full_kw["grid_bounds"],
                }, "void_grid"),
                ("term3_canopy_proj", {
                    **ts_base, "w_can": full_kw["w_can"], "delta_vis": full_kw["delta_vis"],
                    "elevation_deg": full_kw["elevation_deg"], "face_z": full_kw["face_z"],
                    "can_u": full_kw["can_u"], "can_v": full_kw["can_v"],
                    "can_weight": full_kw["can_weight"],
                }, "canopy_proj"),
                ("term4a_shape_arap_reg", {
                    **ts_base, "w_rigid": full_kw["w_rigid"], "reg_blend": full_kw["reg_blend"],
                }, "shape_arap_reg"),
                ("term4b_guard_soft", {
                    **ts_base, "w_guard": full_kw["w_guard"], "w_flip_mult": full_kw["w_flip_mult"],
                    "min_edge_len": full_kw["min_edge_len"],
                    "face_area_min": full_kw["face_area_min"],
                    "face_area_max": full_kw["face_area_max"],
                    "prox_a": full_kw["prox_a"], "prox_b": full_kw["prox_b"],
                    "min_vertex_dist": full_kw["min_vertex_dist"],
                }, "guard_soft"),
                ("term5_box_canvas", {
                    **ts_base, "w_box": full_kw["w_box"], "box_bounds": full_kw["box_bounds"],
                }, "box_canvas"),
                ("term6_anchor_ref", {
                    **ts_base, "w_anc": full_kw["w_anc"],
                }, "anchor_ref"),
                ("term8_goldi_stress", {
                    **ts_base,
                    "goldi_u": full_kw["goldi_u"], "goldi_v": full_kw["goldi_v"],
                    "goldi_dlo": full_kw["goldi_dlo"], "goldi_dhi": full_kw["goldi_dhi"],
                    "goldi_w": full_kw["goldi_w"], "w_goldi": full_kw["w_goldi"],
                }, "goldi_stress"),
                ("term9a_wedge_only", {
                    **ts_base,
                    "wedge_v": full_kw["wedge_v"], "wedge_fa": full_kw["wedge_fa"],
                    "wedge_fb": full_kw["wedge_fb"], "wedge_cos_thr": full_kw["wedge_cos_thr"],
                    "wedge_w": full_kw["wedge_w"], "w_wedge": full_kw["w_wedge"],
                }, "hinge_wedge_dih_fan"),
                ("term9b_dih_only", {
                    **ts_base,
                    "dih_u": full_kw["dih_u"], "dih_w": full_kw["dih_w"],
                    "dih_fa": full_kw["dih_fa"], "dih_fb": full_kw["dih_fb"],
                    "dih_sign": full_kw["dih_sign"], "dih_eps_h": full_kw["dih_eps_h"],
                    "w_dih": full_kw["w_dih"],
                }, "hinge_wedge_dih_fan"),
                ("term9c_fan_only", {
                    **ts_base,
                    "fan_f": full_kw["fan_f"], "fan_v": full_kw["fan_v"],
                    "fan_ex": full_kw["fan_ex"], "fan_ey": full_kw["fan_ey"],
                    "fan_cos_tol": full_kw["fan_cos_tol"], "w_fan": full_kw["w_fan"],
                }, "hinge_wedge_dih_fan"),
                ("term9_all_hinge", {
                    **ts_base,
                    "wedge_v": full_kw["wedge_v"], "wedge_fa": full_kw["wedge_fa"],
                    "wedge_fb": full_kw["wedge_fb"], "wedge_cos_thr": full_kw["wedge_cos_thr"],
                    "wedge_w": full_kw["wedge_w"], "w_wedge": full_kw["w_wedge"],
                    "dih_u": full_kw["dih_u"], "dih_w": full_kw["dih_w"],
                    "dih_fa": full_kw["dih_fa"], "dih_fb": full_kw["dih_fb"],
                    "dih_sign": full_kw["dih_sign"], "dih_eps_h": full_kw["dih_eps_h"],
                    "w_dih": full_kw["w_dih"],
                    "fan_f": full_kw["fan_f"], "fan_v": full_kw["fan_v"],
                    "fan_ex": full_kw["fan_ex"], "fan_ey": full_kw["fan_ey"],
                    "fan_cos_tol": full_kw["fan_cos_tol"], "w_fan": full_kw["w_fan"],
                }, "hinge_wedge_dih_fan"),
                ("term10_canopy_stagger", {
                    **ts_base,
                    "delta_vis": full_kw["delta_vis"], "elevation_deg": full_kw["elevation_deg"],
                    "face_z": full_kw["face_z"],
                    "stag_u": full_kw["stag_u"], "stag_v": full_kw["stag_v"],
                    "stag_rmin": full_kw["stag_rmin"], "stag_sigma": full_kw["stag_sigma"],
                    "w_stag": full_kw["w_stag"],
                }, "canopy_stagger"),
            ]

            for label, kw, expected_term in individual_configs:
                with self.subTest(term=label):
                    _, grad, terms = self._assert_grad_v2_matches_fd(kernel, xy, kw)
                    self.assertGreater(terms[expected_term], 0.0, f"{label} should be active (>0)")
                    self.assertGreater(float(np.linalg.norm(grad)), 0.0)
                    for name in TERM_NAMES_V2:
                        if name != expected_term:
                            self.assertEqual(terms[name], 0.0)

            # Verify Goldilocks deadzone gives exact zero energy & gradient
            with self.subTest(term="term8_goldi_deadzone"):
                e_dz, g_dz, t_dz = kernel.evaluate_v2(
                    ref_xy,
                    w_sep=0.0,
                    goldi_u=np.array([0], dtype=np.int32),
                    goldi_v=np.array([1], dtype=np.int32),
                    goldi_dlo=np.array([0.10], dtype=np.float64),
                    goldi_dhi=np.array([0.30], dtype=np.float64),  # exact dist = 0.20 in [0.10, 0.30]
                    w_goldi=5.0,
                )
                self.assertEqual(e_dz, 0.0)
                self.assertEqual(t_dz["goldi_stress"], 0.0)
                assert g_dz is not None
                np.testing.assert_array_equal(g_dz, 0.0)

            # Combined all 11 terms across 3 random seeds
            for seed in (101, 202, 303):
                with self.subTest(combined_seed=seed):
                    rng_s = np.random.default_rng(seed)
                    xy_s = ref_xy + rng_s.normal(0.0, 0.025, size=ref_xy.shape)
                    xy_s[11] = [0.76, 0.77]
                    e_all, g_all, terms_all = self._assert_grad_v2_matches_fd(kernel, xy_s, full_kw)
                    self.assertGreater(e_all, 0.0)
                    self.assertGreater(float(np.linalg.norm(g_all)), 0.0)
                    for name in TERM_NAMES_V2:
                        self.assertGreater(terms_all[name], 0.0, f"{name} must be > 0 in combined test")

    def test_update_rings_cw_to_ccw_invariants_and_fd_gradient(self):
        """CW initial faces flipped to CCW via co_unfold_update_rings must sync all 5 invariants."""
        # Build 2 CW faces: F0 is CW triangle, F1 is CW pentagon
        tri_cw = np.array([[0.20, 0.20], [0.28, 0.36], [0.38, 0.22]], dtype=np.float64)
        self.assertLess(_signed_area(tri_cw), 0.0)

        angs_cw = -2.0 * math.pi * np.arange(5) / 5.0
        pent_cw = np.column_stack([0.60 + 0.08 * np.cos(angs_cw), 0.55 + 0.08 * np.sin(angs_cw)])
        self.assertLess(_signed_area(pent_cw), 0.0)

        ref_xy = np.vstack([tri_cw, pent_cw])
        offsets = np.array([0, 3, 8], dtype=np.int32)
        flat_cw = np.array([0, 1, 2, 3, 4, 5, 6, 7], dtype=np.int32)
        # Reversed rings -> strictly CCW
        flat_ccw = np.array([0, 2, 1, 3, 7, 6, 5, 4], dtype=np.int32)
        self.assertGreater(_signed_area(ref_xy[flat_ccw[:3]]), 0.0)
        self.assertGreater(_signed_area(ref_xy[flat_ccw[3:]]), 0.0)

        new_target_areas = np.array([0.045, 0.065], dtype=np.float64)

        with CoUnfoldKernel(offsets, flat_cw, ref_xy, s_ref=1.0) as kernel:
            kernel.update_rings(flat_ccw, new_target_areas)

            # Construct exact CCW regular polygons matching new_target_areas.
            # If unit_reg_y was NOT rebuilt to +sin, E_reg would be huge!
            r3 = math.sqrt(2.0 * new_target_areas[0] / (3.0 * math.sin(2.0 * math.pi / 3.0)))
            r5 = math.sqrt(2.0 * new_target_areas[1] / (5.0 * math.sin(2.0 * math.pi / 5.0)))
            xy_exact_ccw = np.zeros_like(ref_xy)
            for i, vid in enumerate(flat_ccw[:3]):
                ang = 2.0 * math.pi * i / 3.0 + 0.37
                xy_exact_ccw[vid] = [0.25 + r3 * math.cos(ang), 0.25 + r3 * math.sin(ang)]
            for i, vid in enumerate(flat_ccw[3:]):
                ang = 2.0 * math.pi * i / 5.0 - 0.51
                xy_exact_ccw[vid] = [0.65 + r5 * math.cos(ang), 0.60 + r5 * math.sin(ang)]

            e_reg, g_reg, t_reg = kernel.evaluate_v2(
                xy_exact_ccw,
                use_target_scale_norm=True,
                r_base=0.12,
                w_sep=0.0,
                w_rigid=10.0,
                reg_blend=np.array([1.0, 1.0], dtype=np.float64),
                w_guard=10.0,
                w_flip_mult=10.0,
            )
            self.assertLess(t_reg["shape_arap_reg"], 1e-12, "unit_reg_y (+sin) invariant failed after update_rings!")
            self.assertEqual(t_reg["guard_soft"], 0.0, "init_sign (+1 CCW) invariant failed after update_rings!")
            self.assertLess(e_reg, 1e-12)
            assert g_reg is not None
            self.assertLess(float(np.max(np.abs(g_reg))), 1e-10)

            # Verify FD gradients (< 1e-6) right after CW->CCW ring update across ARAP+Reg, guard, and sep_2d
            rng = np.random.default_rng(909)
            xy_pert = xy_exact_ccw + rng.normal(0.0, 0.03, size=ref_xy.shape)
            # Bring F1 close to F0 to trigger sep_2d (verifies face_lse_pad_target synchronization)
            xy_pert[3:] -= np.array([0.28, 0.25])
            kw_after = dict(
                use_target_scale_norm=True,
                r_base=0.12,
                pair_a=np.array([0], dtype=np.int32),
                pair_b=np.array([1], dtype=np.int32),
                pair_weight=np.array([3.5], dtype=np.float64),
                pair_margin=np.array([0.02], dtype=np.float64),
                w_sep=2.0,
                w_rigid=3.0,
                reg_blend=np.array([0.5, 1.0], dtype=np.float64),  # tests synced ref_cx/ref_cy too!
                w_guard=4.0,
                w_flip_mult=10.0,
                face_area_min=np.array([0.055, 0.015], dtype=np.float64),
                face_area_max=np.array([0.090, 0.045], dtype=np.float64),  # F0 hits min, F1 hits max
            )
            self._assert_grad_v2_matches_fd(kernel, xy_pert, kw_after)

            # Optimize perturbed former-CW faces with L-BFGS-B -> must remain strictly CCW and converge cleanly
            kw_opt = dict(
                use_target_scale_norm=True,
                r_base=0.12,
                pair_a=np.array([0], dtype=np.int32),
                pair_b=np.array([1], dtype=np.int32),
                pair_weight=np.array([4.0], dtype=np.float64),
                pair_margin=np.array([0.02], dtype=np.float64),
                w_sep=3.0,
                w_rigid=5.0,
                reg_blend=np.array([1.0, 1.0], dtype=np.float64),
                w_guard=15.0,
                w_flip_mult=10.0,
            )
            res = minimize(
                kernel.make_lbfgs_objective_v2(**kw_opt),
                xy_pert.ravel(),
                method="L-BFGS-B",
                jac=True,
                options={"maxiter": 60},
            )
            xy_opt = res.x.reshape(ref_xy.shape)
            self.assertGreater(_signed_area(xy_opt[flat_ccw[:3]]), 0.7 * new_target_areas[0])
            self.assertGreater(_signed_area(xy_opt[flat_ccw[3:]]), 0.7 * new_target_areas[1])

    def test_dihedral_reflection_quotient_rule_fd_and_translation_invariance(self):
        """Verify Term 9b dihedral quotient-rule gradient (-2*h*e/l^2), sum(grad)=0, and separation."""
        # Shared edge (u=0, w=1); both F0=[0,1,2] and F1=[0,1,3,4] lie on the SAME (+y) side.
        xy = np.array([
            [0.25, 0.45],  # 0: u
            [0.58, 0.52],  # 1: w (tilted edge to test both ex and ey!)
            [0.40, 0.72],  # 2: F0 apex
            [0.52, 0.69],  # 3: F1 vertex
            [0.32, 0.66],  # 4: F1 vertex
        ], dtype=np.float64)
        offsets = np.array([0, 3, 7], dtype=np.int32)
        flat = np.array([0, 1, 2, 0, 1, 3, 4], dtype=np.int32)

        with CoUnfoldKernel(offsets, flat, xy, s_ref=1.0) as kernel:
            for sign_val in (+1.0, -1.0):
                with self.subTest(dih_sign=sign_val):
                    kw = dict(
                        w_sep=0.0,
                        dih_u=np.array([0], dtype=np.int32),
                        dih_w=np.array([1], dtype=np.int32),
                        dih_fa=np.array([0], dtype=np.int32),
                        dih_fb=np.array([1], dtype=np.int32),
                        dih_sign=np.array([sign_val], dtype=np.float64),
                        dih_eps_h=0.25,
                        w_dih=2.5,
                    )
                    e, grad, terms = self._assert_grad_v2_matches_fd(kernel, xy, kw)
                    self.assertGreater(e, 0.0)
                    self.assertGreater(terms["hinge_wedge_dih_fan"], 0.0)
                    # Strict translation invariance: sum of all vertex gradients == 0
                    grad_sum = np.sum(grad, axis=0)
                    self.assertLess(float(np.linalg.norm(grad_sum)), 1e-12)

            # Also verify translation invariance of Term 9a (wedge)
            kw_w = dict(
                w_sep=0.0,
                wedge_v=np.array([0], dtype=np.int32),
                wedge_fa=np.array([0], dtype=np.int32),
                wedge_fb=np.array([1], dtype=np.int32),
                wedge_cos_thr=np.array([-0.5], dtype=np.float64),
                w_wedge=3.0,
            )
            _, grad_w, _ = self._assert_grad_v2_matches_fd(kernel, xy, kw_w)
            self.assertLess(float(np.linalg.norm(np.sum(grad_w, axis=0))), 1e-12)

            # L-BFGS-B optimization with dihedral energy separates F0 and F1 onto opposite half-planes
            kw_opt = dict(
                w_sep=0.0,
                dih_u=np.array([0], dtype=np.int32),
                dih_w=np.array([1], dtype=np.int32),
                dih_fa=np.array([0], dtype=np.int32),
                dih_fb=np.array([1], dtype=np.int32),
                dih_sign=np.array([1.0], dtype=np.float64),
                dih_eps_h=0.35,
                w_dih=4.0,
                w_anc=0.1,
            )
            res = minimize(
                kernel.make_lbfgs_objective_v2(**kw_opt),
                xy.ravel(),
                method="L-BFGS-B",
                jac=True,
                options={"maxiter": 40},
            )
            xy_opt = res.x.reshape(xy.shape)
            edge = xy_opt[1] - xy_opt[0]
            h_f0 = float(edge[0] * (xy_opt[2, 1] - xy_opt[0, 1]) - edge[1] * (xy_opt[2, 0] - xy_opt[0, 0]))
            h_f1_a = float(edge[0] * (xy_opt[3, 1] - xy_opt[0, 1]) - edge[1] * (xy_opt[3, 0] - xy_opt[0, 0]))
            h_f1_b = float(edge[0] * (xy_opt[4, 1] - xy_opt[0, 1]) - edge[1] * (xy_opt[4, 0] - xy_opt[0, 0]))
            self.assertGreater(h_f0, 0.0)
            self.assertLess(h_f1_a, 0.0)
            self.assertLess(h_f1_b, 0.0)

    def test_collinear_zero_area_face_guard_with_target_scale_norm(self):
        """Initially collinear (zero-area) face must activate area/flip barrier under use_target_scale_norm=1."""
        # Perfectly collinear triangle along y = 0.5 (signed area == 0.0)
        ref_xy = np.array([
            [0.2, 0.5],
            [0.5, 0.5],
            [0.8, 0.5],
        ], dtype=np.float64)
        offsets = np.array([0, 3], dtype=np.int32)
        flat = np.array([0, 1, 2], dtype=np.int32)
        target_area = np.array([0.05], dtype=np.float64)

        with CoUnfoldKernel(offsets, flat, ref_xy, s_ref=1.0) as kernel:
            # ABI v1 skips zero-area reference faces
            e_v1, _, t_v1 = kernel.evaluate(ref_xy, w_sep=0.0, w_guard=5.0, w_flip_mult=10.0)
            self.assertEqual(e_v1, 0.0)
            self.assertEqual(t_v1["guard_soft"], 0.0)

            # ABI v2 with use_target_scale_norm=True activates area/flip barrier cleanly!
            xy_nudge = ref_xy.copy()
            xy_nudge[2, 1] = 0.505  # tiny positive area, well below 0.2025 * 0.05
            kw = dict(
                use_target_scale_norm=True,
                r_base=0.12,
                w_sep=0.0,
                face_target_area=target_area,
                w_guard=5.0,
                w_flip_mult=10.0,
            )
            e_v2, g_v2, t_v2 = self._assert_grad_v2_matches_fd(kernel, xy_nudge, kw)
            self.assertGreater(t_v2["guard_soft"], 0.0)
            self.assertGreater(e_v2, 0.0)
            self.assertGreater(float(np.linalg.norm(g_v2)), 0.0)

            # L-BFGS-B inflates the degenerate face to positive CCW area >= rho_min^2 * A*
            res = minimize(
                kernel.make_lbfgs_objective_v2(**kw),
                xy_nudge.ravel(),
                method="L-BFGS-B",
                jac=True,
                options={"maxiter": 40},
            )
            xy_opt = res.x.reshape(ref_xy.shape)
            self.assertGreater(_signed_area(xy_opt), 0.19 * float(target_area[0]))

    def test_canopy_stagger_four_azimuth_chain_rule_and_direction(self):
        """Verify Term 10 matches independent Python M_theta^T reference to < 1e-12 and FD < 1e-6."""
        from experiments.visnotes_visibility import projection_matrix

        sq = np.array([[0.30, 0.30], [0.46, 0.30], [0.46, 0.46], [0.30, 0.46]], dtype=np.float64)
        tri = np.array([[0.34, 0.31], [0.51, 0.33], [0.41, 0.49]], dtype=np.float64)
        ref_xy = np.vstack([sq, tri])
        offsets = np.array([0, 4, 7], dtype=np.int32)
        flat = np.arange(7, dtype=np.int32)
        face_z = np.array([0.0, 2.0], dtype=np.float64)
        delta_vis = 0.03
        elev_deg = 35.0
        stag_rmin = np.array([0.12], dtype=np.float64)
        stag_sigma = 1.5
        w_stag = 3.2
        s_ref = 1.0

        # Independent Python reference matching research_plan_revision.md §2.4(6)
        mu = np.mean(sq, axis=0)
        mv = np.mean(tri, axis=0)
        r_stag = stag_sigma * float(stag_rmin[0])
        eps_sq = 1e-12
        e_ref = 0.0
        g_ref = np.zeros_like(ref_xy)
        for az in (45.0, 135.0, 225.0, 315.0):
            a, b, d, e, z_step = projection_matrix(az, elevation=elev_deg, z_step_ratio=delta_vis)
            M = np.array([[a, b], [d, e]], dtype=np.float64)
            s_vec = np.array([0.0, z_step * s_ref], dtype=np.float64)
            q = M @ (mu - mv) + s_vec * (face_z[0] - face_z[1])
            rho = math.sqrt(float(np.dot(q, q)) + eps_sq)
            t = 1.0 - rho / r_stag
            if t > 0.0:
                e_ref += 0.25 * w_stag * t * t
                f_vec = -(w_stag * t) / (2.0 * r_stag * rho) * (M.T @ q)
                g_ref[:4] += f_vec / 4.0
                g_ref[4:] -= f_vec / 3.0

        with CoUnfoldKernel(offsets, flat, ref_xy, s_ref=s_ref) as kernel:
            kw = dict(
                w_sep=0.0,
                delta_vis=delta_vis,
                elevation_deg=elev_deg,
                face_z=face_z,
                stag_u=np.array([0], dtype=np.int32),
                stag_v=np.array([1], dtype=np.int32),
                stag_rmin=stag_rmin,
                stag_sigma=stag_sigma,
                w_stag=w_stag,
            )
            e_cpp, g_cpp, t_cpp = self._assert_grad_v2_matches_fd(kernel, ref_xy, kw)
            self.assertAlmostEqual(e_cpp, e_ref, places=12)
            self.assertAlmostEqual(t_cpp["canopy_stagger"], e_ref, places=12)
            assert g_cpp is not None
            np.testing.assert_allclose(g_cpp, g_ref, rtol=1e-12, atol=1e-12)

            # Exact projected overlap (q == 0) must stay finite with zero NaN
            tri_same_mean = tri + (mu - mv)
            xy_zero_q = np.vstack([sq, tri_same_mean])
            e_z, g_z, _ = kernel.evaluate_v2(
                xy_zero_q,
                w_sep=0.0,
                delta_vis=0.0,
                elevation_deg=elev_deg,
                face_z=np.array([0.0, 0.0]),
                stag_u=np.array([0], dtype=np.int32),
                stag_v=np.array([1], dtype=np.int32),
                stag_rmin=stag_rmin,
                stag_sigma=stag_sigma,
                w_stag=w_stag,
            )
            self.assertTrue(math.isfinite(e_z))
            assert g_z is not None
            self.assertTrue(np.all(np.isfinite(g_z)))

    def test_frozen_mask_strict_zero_gradient_v2(self):
        offsets, flat, ref_xy, faces = _make_v2_unit_fixture()
        n_nodes = len(ref_xy)
        frozen = np.zeros(n_nodes, dtype=np.uint8)
        frozen[[0, 2, 5, 11, 14]] = 1

        rng = np.random.default_rng(515)
        xy = ref_xy + rng.normal(0.0, 0.02, size=ref_xy.shape)
        xy[11] = [0.80, 0.80]  # outside box, frozen -> must remain strictly 0.0 grad!
        full_kw = self._build_full_v2_kwargs(ref_xy, faces)

        with CoUnfoldKernel(offsets, flat, ref_xy, frozen_mask=frozen, s_ref=1.0) as kernel:
            _, grad, _ = self._assert_grad_v2_matches_fd(
                kernel, xy, full_kw, unfrozen_only=frozen,
            )
            assert grad is not None
            np.testing.assert_array_equal(grad[frozen == 1], 0.0)
            self.assertGreater(float(np.max(np.abs(grad[frozen == 0]))), 1e-3)

            res = minimize(
                kernel.make_lbfgs_objective_v2(**full_kw),
                xy.ravel(),
                method="L-BFGS-B",
                jac=True,
                options={"maxiter": 15},
            )
            xy_opt = res.x.reshape(ref_xy.shape)
            np.testing.assert_array_equal(xy_opt[frozen == 1], xy[frozen == 1])
            self.assertGreater(float(np.max(np.abs(xy_opt[frozen == 0] - xy[frozen == 0]))), 1e-4)

    def test_vispubdata_scale_v2_performance_under_100ms(self):
        """Vispubdata-scale ABI v2 benchmark: 1200E / 15000P / 15000 Goldi / 2000 Hinge / 1000 Stag < 100ms."""
        rng = np.random.default_rng(2027)
        n_faces = 1200
        n_nodes = 3000
        n_pairs = 15000
        n_goldi = 15000
        n_wedge = 800
        n_dih = 600
        n_fan = 600
        n_stag = 1000
        n_can = 500
        n_clusters = 24
        cluster_centers = rng.uniform(0.10, 0.90, size=(n_clusters, 2))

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
            cx = float(cluster_centers[cid, 0] + rng.normal(0.0, 0.022))
            cy = float(cluster_centers[cid, 1] + rng.normal(0.0, 0.022))
            rad = float(rng.uniform(0.015, 0.038))
            vids = [base + j for j in range(deg)]
            for j, vid in enumerate(vids):
                ang = 2.0 * math.pi * j / deg
                centers[vid, 0] = cx + rad * math.cos(ang)
                centers[vid, 1] = cy + rad * math.sin(ang)
            flat.extend(vids)
            offsets.append(len(flat))

        offsets_arr = np.array(offsets, dtype=np.int32)
        flat_arr = np.array(flat, dtype=np.int32)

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
        pair_w = rng.uniform(1.0, 6.0, size=n_pairs)
        pair_m = rng.uniform(-0.002, 0.005, size=n_pairs)

        goldi_u = rng.integers(0, n_nodes, size=n_goldi, dtype=np.int32)
        goldi_v = (goldi_u + rng.integers(1, 12, size=n_goldi, dtype=np.int32)) % n_nodes
        goldi_dlo = rng.uniform(0.015, 0.035, size=n_goldi)
        goldi_dhi = goldi_dlo * rng.uniform(1.4, 2.2, size=n_goldi)
        goldi_w = rng.uniform(0.35, 2.0, size=n_goldi)

        wedge_fa = pair_a[:n_wedge].copy()
        wedge_fb = pair_b[:n_wedge].copy()
        wedge_v = np.array([flat_arr[offsets_arr[int(f)]] for f in wedge_fa], dtype=np.int32)
        wedge_cos = rng.uniform(-0.6, 0.3, size=n_wedge)

        dih_fa = pair_a[n_wedge:n_wedge + n_dih].copy()
        dih_fb = pair_b[n_wedge:n_wedge + n_dih].copy()
        dih_u = np.array([flat_arr[offsets_arr[int(f)]] for f in dih_fa], dtype=np.int32)
        dih_w = np.array([flat_arr[offsets_arr[int(f)] + 1] for f in dih_fa], dtype=np.int32)
        dih_sign = rng.choice([-1.0, 1.0], size=n_dih)

        fan_f = rng.integers(0, n_faces, size=n_fan, dtype=np.int32)
        fan_v = np.array([flat_arr[offsets_arr[int(f)]] for f in fan_f], dtype=np.int32)
        fan_ang = rng.uniform(0.0, 2.0 * math.pi, size=n_fan)
        fan_ex = np.cos(fan_ang)
        fan_ey = np.sin(fan_ang)

        stag_u = pair_a[:n_stag].copy()
        stag_v = pair_b[:n_stag].copy()
        stag_rmin = rng.uniform(0.015, 0.030, size=n_stag)

        target_areas = rng.uniform(0.0008, 0.0025, size=n_faces)
        face_z = rng.integers(0, 30, size=n_faces).astype(np.float64)
        face_p = rng.uniform(0.0, 1.0, size=n_faces)
        face_t = rng.uniform(0.05, 0.95, size=(n_faces, 2))
        has_t = rng.integers(0, 2, size=n_faces, dtype=np.uint8)
        rho_grid = rng.uniform(0.0, 1.0, size=(16, 16))
        reg_blend = np.ones(n_faces, dtype=np.float64)
        frozen = np.zeros(n_nodes, dtype=np.uint8)
        frozen[:20] = 1

        kw = dict(
            use_target_scale_norm=True,
            r_base=0.0203,
            pair_a=pair_a, pair_b=pair_b, pair_weight=pair_w, pair_margin=pair_m, w_sep=2.0,
            w_void=1.5, w_tgt=1.0, w_grid=0.5, face_pressure=face_p,
            face_target_xy=face_t, has_target=has_t,
            rho_grid=rho_grid, grid_bounds=(0.0, 1.0, 0.0, 1.0),
            w_can=1.2, delta_vis=0.015, elevation_deg=35.0, face_z=face_z,
            can_u=pair_a[:n_can], can_v=pair_b[:n_can], can_weight=rng.uniform(0.3, 1.5, size=n_can),
            w_rigid=2.5, reg_blend=reg_blend, face_target_area=target_areas,
            w_guard=4.0, w_flip_mult=10.0, min_edge_len=0.008,
            w_box=4.0, box_bounds=(0.03, 0.97, 0.03, 0.97),
            w_anc=0.0,
            goldi_u=goldi_u, goldi_v=goldi_v, goldi_dlo=goldi_dlo, goldi_dhi=goldi_dhi,
            goldi_w=goldi_w, w_goldi=2.5,
            wedge_v=wedge_v, wedge_fa=wedge_fa, wedge_fb=wedge_fb, wedge_cos_thr=wedge_cos, w_wedge=2.0,
            dih_u=dih_u, dih_w=dih_w, dih_fa=dih_fa, dih_fb=dih_fb, dih_sign=dih_sign,
            dih_eps_h=0.25, w_dih=2.0,
            fan_f=fan_f, fan_v=fan_v, fan_ex=fan_ex, fan_ey=fan_ey, w_fan=1.5,
            stag_u=stag_u, stag_v=stag_v, stag_rmin=stag_rmin, stag_sigma=0.45, w_stag=2.0,
        )

        with CoUnfoldKernel(
            offsets_arr, flat_arr, centers, frozen_mask=frozen, s_ref=1.0, n_dirs_2d=64, n_dirs_proj=16
        ) as kernel:
            kernel.update_rings(flat_arr, target_areas)
            e0, g0, t0 = kernel.evaluate_v2(centers, **kw)
            self.assertTrue(math.isfinite(e0))
            self.assertGreater(t0["sep_2d"], 1.0)
            self.assertGreater(t0["goldi_stress"], 1.0)
            self.assertGreater(t0["hinge_wedge_dih_fan"], 1.0)
            assert g0 is not None
            np.testing.assert_array_equal(g0[:20], 0.0)

            times_ms = []
            for _ in range(5):
                t_start = time.perf_counter()
                kernel.evaluate_v2(centers, **kw)
                times_ms.append((time.perf_counter() - t_start) * 1000.0)
            median_ms = float(np.median(times_ms))
            print(f" [Vispubdata-scale V2 1200E/15kP/15kG/2kH/1kS median={median_ms:.2f}ms]", end="")
            self.assertLess(median_ms, 100.0, f"ABI v2 evaluation took {median_ms:.2f}ms (target < 100ms)")


if __name__ == "__main__":
    unittest.main()
