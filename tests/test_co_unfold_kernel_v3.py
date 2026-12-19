"""Unit tests for ABI v3 Selective Oblique-Pillar extensions of the C++17 Co-Unfolding kernel."""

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
    TERM_NAMES_V3,
    CoUnfoldKernel,
)


def _make_layered_oblique_fixture():
    """Layered-instance unit-canvas fixture exercising all 15 terms simultaneously.

    20 vertex-layer instances across 4 layers (z=0, 1, 2, 3), 6 faces (5 polygons + 1 binary edge).
    """
    ref_xy = np.array([
        # Layer 0: F0 [0,1,2,3], F1 [2,4,5,6] (shared vertex 2), F2 [0,1,7,8] (shared edge (0,1))
        [0.24, 0.24], [0.44, 0.24], [0.44, 0.44], [0.24, 0.44],  # 0..3
        [0.41, 0.28], [0.59, 0.34], [0.51, 0.51],                # 4..6
        [0.42, 0.41], [0.26, 0.42],                              # 7..8
        # Layer 1: F3 [9,10,11,12] (middle layer face pierced by oblique pillars!)
        [0.28, 0.26], [0.52, 0.27], [0.50, 0.50], [0.27, 0.48],  # 9..12
        # Layer 2: F4 [13,14,15,16] (upper layer face)
        [0.32, 0.30], [0.56, 0.31], [0.54, 0.54], [0.30, 0.52],  # 13..16
        # Layer 3: F5 [17,18] (binary edge) + isolated upper pillar endpoint 19
        [0.37, 0.36], [0.48, 0.46], [0.40, 0.40],                # 17..19
    ], dtype=np.float64)
    faces = [
        [0, 1, 2, 3],         # F0 (z=0)
        [2, 4, 5, 6],         # F1 (z=0, shares v2 with F0)
        [0, 1, 7, 8],         # F2 (z=0, shares edge (0,1) with F0)
        [9, 10, 11, 12],      # F3 (z=1, pierced by segments)
        [13, 14, 15, 16],     # F4 (z=2, pierced by boundary t=1 and strict segments)
        [17, 18],             # F5 (z=3, binary edge)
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


def _central_fd_gradient_v3(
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
        ep, _, _ = kernel.evaluate_v3(xp, return_grad=False, **eval_kwargs)
        em, _, _ = kernel.evaluate_v3(xm, return_grad=False, **eval_kwargs)
        fd[i] = (ep - em) / (2.0 * eps)
    return fd.reshape(xy.shape)


class CoUnfoldKernelV3Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        if not DEFAULT_LIBRARY.is_file():
            raise unittest.SkipTest(
                f"Native co_unfold_kernel library not built at {DEFAULT_LIBRARY}."
            )

    def _assert_grad_v3_matches_fd(
        self,
        kernel: CoUnfoldKernel,
        xy: np.ndarray,
        eval_kwargs: dict,
        *,
        eps: float = 1e-6,
        atol: float = 1e-6,
        rtol: float = 1e-6,
        unfrozen_only: np.ndarray | None = None,
    ) -> tuple[float, np.ndarray, dict[str, float], float, float]:
        energy, grad, terms = kernel.evaluate_v3(xy, return_grad=True, **eval_kwargs)
        self.assertIsNotNone(grad)
        assert grad is not None
        self.assertTrue(math.isfinite(energy))
        self.assertTrue(np.all(np.isfinite(grad)))
        self.assertEqual(tuple(terms.keys()), TERM_NAMES_V3)
        self.assertAlmostEqual(energy, sum(terms.values()), places=10)

        fd = _central_fd_gradient_v3(kernel, xy, eval_kwargs, eps=eps)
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
            f"V3 gradient relative error {max_rel:.3e} >= {rtol:.1e} (max_abs={max_abs:.3e})",
        )
        self.assertLess(
            max_abs, atol * max(1.0, float(np.max(np.abs(fd_cmp))) if fd_cmp.size else 1.0),
            f"V3 gradient absolute error {max_abs:.3e} exceeded tolerance",
        )
        return energy, grad, terms, max_rel, max_abs

    def _build_full_v3_kwargs(self, ref_xy: np.ndarray, faces: list[list[int]]) -> dict:
        rng = np.random.default_rng(505)
        G = 8
        rho_grid = rng.uniform(0.1, 2.0, size=(G, G))
        target_areas = np.array([0.042, 0.036, 0.038, 0.052, 0.055, 0.0], dtype=np.float64)
        r_base = 0.095
        t_soft = math.tan(math.radians(22.0))
        t_cap = math.tan(math.radians(35.0))
        return {
            # Target-scale normalization
            "use_target_scale_norm": True,
            "r_base": r_base,
            # Term (0): same-layer sep_2d
            "pair_a": np.array([0, 0, 1], dtype=np.int32),
            "pair_b": np.array([1, 2, 2], dtype=np.int32),
            "pair_weight": np.array([4.0, 2.5, 3.0], dtype=np.float64),
            "pair_margin": np.array([0.02, -0.005, 0.025], dtype=np.float64),
            "w_sep": 2.2,
            # Term (1, 2): void_target + void_grid
            "w_void": 1.6,
            "w_tgt": 1.1,
            "w_grid": 0.8,
            "face_pressure": np.array([0.9, 0.85, 0.7, 0.8, 0.6, 0.2], dtype=np.float64),
            "face_target_xy": np.array([
                [0.20, 0.20], [0.75, 0.30], [0.25, 0.78],
                [0.65, 0.25], [0.75, 0.75], [0.50, 0.50],
            ], dtype=np.float64),
            "has_target": np.array([1, 1, 1, 1, 0, 0], dtype=np.uint8),
            "rho_grid": rho_grid,
            "grid_bounds": (0.0, 1.0, 0.0, 1.0),
            # Term (3): cross-layer canopy_proj
            "w_can": 2.4,
            "delta_vis": 0.04,
            "elevation_deg": 35.0,
            "face_z": np.array([0.0, 0.0, 0.0, 1.1, 2.4, 3.5], dtype=np.float64),
            "can_u": np.array([3, 4, 4], dtype=np.int32),
            "can_v": np.array([0, 0, 3], dtype=np.int32),
            "can_weight": np.array([1.2, 0.9, 1.0], dtype=np.float64),
            # Term (4a): shape_arap_reg
            "w_rigid": 2.3,
            "reg_blend": np.array([1.0, 0.5, 1.0, 1.0, 0.8, 0.0], dtype=np.float64),
            "face_target_area": target_areas,
            # Term (4b): guard_soft
            "w_guard": 3.0,
            "w_flip_mult": 10.0,
            "min_edge_len": 0.14,
            "face_area_min": np.array([0.015, 0.014, 0.015, 0.020, 0.020, 0.0], dtype=np.float64),
            "face_area_max": np.array([0.055, 0.050, 0.050, 0.065, 0.065, 0.0], dtype=np.float64),
            "prox_a": np.array([1, 3, 4], dtype=np.int32),
            "prox_b": np.array([4, 8, 7], dtype=np.int32),
            "min_vertex_dist": 0.22,
            # Term (5): box_canvas
            "w_box": 1.5,
            "box_bounds": (0.18, 0.58, 0.20, 0.56),
            # Term (6): anchor_ref
            "w_anc": 0.08,
            # Term (8): same-layer goldi_stress
            "goldi_u": np.array([0, 1, 9, 13], dtype=np.int32),
            "goldi_v": np.array([1, 4, 11, 15], dtype=np.int32),
            "goldi_dlo": np.array([0.28, 0.26, 0.25, 0.24], dtype=np.float64),
            "goldi_dhi": np.array([0.40, 0.35, 0.30, 0.30], dtype=np.float64),
            "goldi_w": np.array([1.0, 1.2, 0.9, 1.1], dtype=np.float64),
            "w_goldi": 2.4,
            # Term (9a): wedge
            "wedge_v": np.array([2], dtype=np.int32),
            "wedge_fa": np.array([0], dtype=np.int32),
            "wedge_fb": np.array([1], dtype=np.int32),
            "wedge_cos_thr": np.array([-0.85], dtype=np.float64),
            "wedge_w": np.array([1.0], dtype=np.float64),
            "w_wedge": 2.0,
            # Term (9b): dihedral
            "dih_u": np.array([0], dtype=np.int32),
            "dih_w": np.array([1], dtype=np.int32),
            "dih_fa": np.array([0], dtype=np.int32),
            "dih_fb": np.array([2], dtype=np.int32),
            "dih_sign": np.array([1.0], dtype=np.float64),
            "dih_eps_h": 0.25,
            "w_dih": 1.8,
            # Term (9c): target fan
            "fan_f": np.array([1], dtype=np.int32),
            "fan_v": np.array([2], dtype=np.int32),
            "fan_ex": np.array([-0.8], dtype=np.float64),
            "fan_ey": np.array([0.6], dtype=np.float64),
            "fan_cos_tol": math.cos(0.175),
            "w_fan": 1.6,
            # Term (10): canopy_stagger
            "stag_u": np.array([3, 4], dtype=np.int32),
            "stag_v": np.array([0, 3], dtype=np.int32),
            "stag_rmin": np.array([0.14, 0.14], dtype=np.float64),
            "stag_sigma": 1.8,
            "w_stag": 2.0,
            # Term (11): oblique_tilt_and_sparsity (exercises Charbonnier + soft + hard tilt!)
            "seg_a": np.array([0, 9, 1, 10, 14], dtype=np.int32),
            "seg_b": np.array([9, 13, 10, 14, 18], dtype=np.int32),
            "seg_dz": np.array([0.044, 0.052, 0.044, 0.052, 0.044], dtype=np.float64),
            "seg_w_vert": np.array([0.8, 1.6, 0.8, 1.2, 2.0], dtype=np.float64),
            "w_vert_default": 0.8,
            "eps_sparsity": 0.02 * r_base,
            "tan_alpha_soft": t_soft,
            "tan_alpha_cap": t_cap,
            "w_tilt_soft": 4.0,
            "w_tilt_hard": 25.0,
            # Term (12): pillar_smoothness (3-point unequal Z chains)
            "smooth_a": np.array([0, 1, 10], dtype=np.int32),
            "smooth_b": np.array([9, 10, 14], dtype=np.int32),
            "smooth_c": np.array([13, 14, 18], dtype=np.int32),
            "smooth_lam": np.array([0.458, 0.458, 0.542], dtype=np.float64),
            "smooth_coeff": np.array([12.5, 11.0, 14.0], dtype=np.float64),
            "w_smooth": 3.5,
            # Term (13): cluster_pillar_coherence
            "coh_a1": np.array([0, 9], dtype=np.int32),
            "coh_b1": np.array([9, 13], dtype=np.int32),
            "coh_dz1": np.array([0.044, 0.052], dtype=np.float64),
            "coh_a2": np.array([1, 10], dtype=np.int32),
            "coh_b2": np.array([10, 14], dtype=np.int32),
            "coh_dz2": np.array([0.044, 0.052], dtype=np.float64),
            "coh_coeff": np.array([0.85, 0.92], dtype=np.float64),
            "w_cohere": 4.0,
            # Term (14): oblique_3d_piercing (Strict t=0.45, Boundary t=0.0, Boundary t=1.0)
            "pierce_a": np.array([2, 17, 7], dtype=np.int32),
            "pierce_b": np.array([19, 18, 17], dtype=np.int32),
            "pierce_t": np.array([0.45, 0.0, 1.0], dtype=np.float64),
            "pierce_face": np.array([3, 3, 4], dtype=np.int32),
            "pierce_margin": np.array([0.015, 0.015, 0.015], dtype=np.float64),
            "w_pierce": 6.0,
        }

    def test_abi_v3_version_and_v1_v2_bit_parity(self):
        offsets, flat, ref_xy, faces = _make_layered_oblique_fixture()
        rng = np.random.default_rng(19)
        xy = ref_xy + rng.normal(0.0, 0.02, size=ref_xy.shape)
        full_kw = self._build_full_v3_kwargs(ref_xy, faces)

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
        v2_only_keys = (
            "use_target_scale_norm", "r_base",
            "goldi_u", "goldi_v", "goldi_dlo", "goldi_dhi", "goldi_w", "w_goldi",
            "wedge_v", "wedge_fa", "wedge_fb", "wedge_cos_thr", "wedge_w", "w_wedge",
            "dih_u", "dih_w", "dih_fa", "dih_fb", "dih_sign", "dih_eps_h", "w_dih",
            "fan_f", "fan_v", "fan_ex", "fan_ey", "fan_cos_tol", "w_fan",
            "stag_u", "stag_v", "stag_rmin", "stag_sigma", "w_stag",
        )
        v1_kw = {k: full_kw[k] for k in v1_keys}
        v2_kw = {k: full_kw[k] for k in (*v1_keys, *v2_only_keys)}

        with CoUnfoldKernel(offsets, flat, ref_xy, s_ref=1.0) as kernel:
            self.assertEqual(kernel.abi_version, 3)

            # ABI v1 vs v3 parity
            e1, g1, t1 = kernel.evaluate(xy, **v1_kw)
            e3_from_v1, g3_from_v1, t3_from_v1 = kernel.evaluate_v3(
                xy, use_target_scale_norm=False, **v1_kw
            )
            self.assertAlmostEqual(e1, e3_from_v1, places=13)
            assert g1 is not None and g3_from_v1 is not None
            np.testing.assert_allclose(g1, g3_from_v1, rtol=0.0, atol=1e-13)
            for name in TERM_NAMES:
                self.assertAlmostEqual(t1[name], t3_from_v1[name], places=13)
            for name in TERM_NAMES_V3[8:]:
                self.assertEqual(t3_from_v1[name], 0.0)

            # ABI v2 vs v3 parity
            e2, g2, t2 = kernel.evaluate_v2(xy, **v2_kw)
            e3_from_v2, g3_from_v2, t3_from_v2 = kernel.evaluate_v3(xy, **v2_kw)
            self.assertAlmostEqual(e2, e3_from_v2, places=13)
            assert g2 is not None and g3_from_v2 is not None
            np.testing.assert_allclose(g2, g3_from_v2, rtol=0.0, atol=1e-13)
            for name in TERM_NAMES_V2:
                self.assertAlmostEqual(t2[name], t3_from_v2[name], places=13)
            for name in TERM_NAMES_V3[11:]:
                self.assertEqual(t3_from_v2[name], 0.0)

    def test_all_fifteen_terms_individual_and_combined_fd_free_and_frozen(self):
        offsets, flat, ref_xy, faces = _make_layered_oblique_fixture()
        rng = np.random.default_rng(314)
        xy = ref_xy + rng.normal(0.0, 0.025, size=ref_xy.shape)
        # Ensure strong tilt (>35 deg -> both soft & hard tilt barriers active!),
        # box exit, and guaranteed strict + boundary piercings.
        xy[9] = xy[0] + np.array([0.045, 0.032])    # |d|=0.055, dz=0.044 -> tan=1.25 > tan(35)=0.70
        xy[13] = xy[9] + np.array([0.025, -0.018])  # moderate tilt >22 deg
        xy[16] = [0.65, 0.64]                       # outside box_bounds
        xy[17] = [0.39, 0.38]                       # inside F3 (t=0) and F4 (t=1)!
        xy[19] = [0.38, 0.37]                       # segment (2->19) at t=0.45 is deep inside F3

        full_kw = self._build_full_v3_kwargs(ref_xy, faces)
        ts_base = {
            "use_target_scale_norm": True,
            "r_base": full_kw["r_base"],
            "face_target_area": full_kw["face_target_area"],
            "w_sep": 0.0,
        }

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
                "face_target_xy": full_kw["face_target_xy"], "has_target": full_kw["has_target"],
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
            ("term9_hinge_all", {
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
            ("term11_tilt_and_sparsity_per_seg", {
                **ts_base,
                "seg_a": full_kw["seg_a"], "seg_b": full_kw["seg_b"], "seg_dz": full_kw["seg_dz"],
                "seg_w_vert": full_kw["seg_w_vert"], "w_vert_default": full_kw["w_vert_default"],
                "eps_sparsity": full_kw["eps_sparsity"],
                "tan_alpha_soft": full_kw["tan_alpha_soft"], "tan_alpha_cap": full_kw["tan_alpha_cap"],
                "w_tilt_soft": full_kw["w_tilt_soft"], "w_tilt_hard": full_kw["w_tilt_hard"],
            }, "oblique_tilt_and_sparsity"),
            ("term11_tilt_nullable_w_vert", {
                **ts_base,
                "seg_a": full_kw["seg_a"], "seg_b": full_kw["seg_b"], "seg_dz": full_kw["seg_dz"],
                "seg_w_vert": None, "w_vert_default": 1.1, "eps_sparsity": 0.0,
                "tan_alpha_soft": full_kw["tan_alpha_soft"], "tan_alpha_cap": full_kw["tan_alpha_cap"],
                "w_tilt_soft": full_kw["w_tilt_soft"], "w_tilt_hard": full_kw["w_tilt_hard"],
            }, "oblique_tilt_and_sparsity"),
            ("term12_pillar_smoothness", {
                **ts_base,
                "smooth_a": full_kw["smooth_a"], "smooth_b": full_kw["smooth_b"],
                "smooth_c": full_kw["smooth_c"], "smooth_lam": full_kw["smooth_lam"],
                "smooth_coeff": full_kw["smooth_coeff"], "w_smooth": full_kw["w_smooth"],
            }, "pillar_smoothness"),
            ("term13_cluster_coherence", {
                **ts_base,
                "coh_a1": full_kw["coh_a1"], "coh_b1": full_kw["coh_b1"], "coh_dz1": full_kw["coh_dz1"],
                "coh_a2": full_kw["coh_a2"], "coh_b2": full_kw["coh_b2"], "coh_dz2": full_kw["coh_dz2"],
                "coh_coeff": full_kw["coh_coeff"], "w_cohere": full_kw["w_cohere"],
            }, "cluster_pillar_coherence"),
            ("term14_oblique_3d_piercing", {
                **ts_base,
                "pierce_a": full_kw["pierce_a"], "pierce_b": full_kw["pierce_b"],
                "pierce_t": full_kw["pierce_t"], "pierce_face": full_kw["pierce_face"],
                "pierce_margin": full_kw["pierce_margin"], "w_pierce": full_kw["w_pierce"],
            }, "oblique_3d_piercing"),
        ]

        frozen_mixed = np.zeros(len(ref_xy), dtype=np.uint8)
        frozen_mixed[[0, 3, 6, 11, 16, 18]] = 1

        worst_rel = 0.0
        worst_abs = 0.0

        # Mode A: frozen_mask=0 (all free) AND Mode B: frozen_mask mixed (I_vert frozen)
        for mode_label, fmask in (("all_free", None), ("mixed_frozen", frozen_mixed)):
            with CoUnfoldKernel(offsets, flat, ref_xy, frozen_mask=fmask, s_ref=1.0) as kernel:
                for label, kw, expected_term in individual_configs:
                    with self.subTest(mode=mode_label, term=label):
                        _, grad, terms, mrel, mabs = self._assert_grad_v3_matches_fd(
                            kernel, xy, kw, unfrozen_only=fmask,
                        )
                        worst_rel = max(worst_rel, mrel)
                        worst_abs = max(worst_abs, mabs)
                        self.assertGreater(terms[expected_term], 0.0, f"{label} should be active (>0)")
                        if fmask is not None:
                            np.testing.assert_array_equal(grad[fmask == 1], 0.0)
                            self.assertGreater(float(np.linalg.norm(grad[fmask == 0])), 0.0)
                        else:
                            self.assertGreater(float(np.linalg.norm(grad)), 0.0)
                        for name in TERM_NAMES_V3:
                            if name != expected_term:
                                self.assertEqual(terms[name], 0.0)

                # All 15 terms combined across 3 random seeds
                for seed in (101, 202, 303):
                    with self.subTest(mode=mode_label, combined_seed=seed):
                        rng_s = np.random.default_rng(seed)
                        xy_s = xy + rng_s.normal(0.0, 0.012, size=ref_xy.shape)
                        xy_s[16] = [0.66, 0.65]
                        e_all, g_all, terms_all, mrel, mabs = self._assert_grad_v3_matches_fd(
                            kernel, xy_s, full_kw, unfrozen_only=fmask,
                        )
                        worst_rel = max(worst_rel, mrel)
                        worst_abs = max(worst_abs, mabs)
                        self.assertGreater(e_all, 0.0)
                        for name in TERM_NAMES_V3:
                            self.assertGreater(terms_all[name], 0.0, f"{name} must be > 0")
                        if fmask is not None:
                            np.testing.assert_array_equal(g_all[fmask == 1], 0.0)

                if fmask is not None:
                    res = minimize(
                        kernel.make_lbfgs_objective_v3(**full_kw),
                        xy.ravel(),
                        method="L-BFGS-B",
                        jac=True,
                        options={"maxiter": 15},
                    )
                    xy_opt = res.x.reshape(ref_xy.shape)
                    np.testing.assert_array_equal(xy_opt[fmask == 1], xy[fmask == 1])
                    self.assertGreater(float(np.max(np.abs(xy_opt[fmask == 0] - xy[fmask == 0]))), 1e-4)

        print(f" [V3 15-term FD worst_rel={worst_rel:.2e}, worst_abs={worst_abs:.2e}]", end="")

    def test_oblique_terms_translation_invariance_and_zero_states(self):
        offsets, flat, ref_xy, faces = _make_layered_oblique_fixture()
        xy = ref_xy.copy()
        xy[9] = xy[0] + np.array([0.050, 0.025])
        xy[13] = xy[9] + np.array([0.015, -0.028])
        xy[17] = [0.39, 0.38]
        xy[19] = [0.38, 0.37]
        full_kw = self._build_full_v3_kwargs(ref_xy, faces)
        ts_base = {"use_target_scale_norm": True, "r_base": full_kw["r_base"],
                   "face_target_area": full_kw["face_target_area"], "w_sep": 0.0}

        with CoUnfoldKernel(offsets, flat, ref_xy, s_ref=1.0) as kernel:
            # Term 11: translation invariance & exact zero when vertical
            _, g11, _ = kernel.evaluate_v3(
                xy, **ts_base,
                seg_a=full_kw["seg_a"], seg_b=full_kw["seg_b"], seg_dz=full_kw["seg_dz"],
                seg_w_vert=full_kw["seg_w_vert"], eps_sparsity=full_kw["eps_sparsity"],
                tan_alpha_soft=full_kw["tan_alpha_soft"], tan_alpha_cap=full_kw["tan_alpha_cap"],
                w_tilt_soft=full_kw["w_tilt_soft"], w_tilt_hard=full_kw["w_tilt_hard"],
            )
            assert g11 is not None
            self.assertLess(float(np.linalg.norm(np.sum(g11, axis=0))), 1e-12)

            xy_vert = xy.copy()
            xy_vert[9] = xy_vert[0].copy()
            e11_0, g11_0, _ = kernel.evaluate_v3(
                xy_vert, **ts_base,
                seg_a=np.array([0], dtype=np.int32), seg_b=np.array([9], dtype=np.int32),
                seg_dz=np.array([0.044], dtype=np.float64), w_vert_default=1.5,
                w_tilt_soft=4.0, w_tilt_hard=25.0,
            )
            self.assertAlmostEqual(e11_0, 0.0, places=15)
            assert g11_0 is not None
            np.testing.assert_array_equal(g11_0, 0.0)

            # Term 12: translation invariance & exact zero on exact 3D line
            _, g12, _ = kernel.evaluate_v3(
                xy, **ts_base,
                smooth_a=full_kw["smooth_a"], smooth_b=full_kw["smooth_b"],
                smooth_c=full_kw["smooth_c"], smooth_lam=full_kw["smooth_lam"],
                smooth_coeff=full_kw["smooth_coeff"], w_smooth=full_kw["w_smooth"],
            )
            assert g12 is not None
            self.assertLess(float(np.linalg.norm(np.sum(g12, axis=0))), 1e-12)

            xy_line = xy.copy()
            lam = 0.4
            xy_line[9] = (1.0 - lam) * xy_line[0] + lam * xy_line[13]
            e12_0, g12_0, _ = kernel.evaluate_v3(
                xy_line, **ts_base,
                smooth_a=np.array([0], dtype=np.int32), smooth_b=np.array([9], dtype=np.int32),
                smooth_c=np.array([13], dtype=np.int32), smooth_lam=np.array([lam], dtype=np.float64),
                smooth_coeff=np.array([10.0], dtype=np.float64), w_smooth=3.0,
            )
            self.assertAlmostEqual(e12_0, 0.0, places=15)
            assert g12_0 is not None
            self.assertLess(float(np.max(np.abs(g12_0))), 1e-12)

            # Term 13: per-segment translation invariance & exact zero when parallel
            _, g13, _ = kernel.evaluate_v3(
                xy, **ts_base,
                coh_a1=np.array([0], dtype=np.int32), coh_b1=np.array([9], dtype=np.int32),
                coh_dz1=np.array([0.044], dtype=np.float64),
                coh_a2=np.array([1], dtype=np.int32), coh_b2=np.array([10], dtype=np.int32),
                coh_dz2=np.array([0.055], dtype=np.float64),
                coh_coeff=np.array([0.9], dtype=np.float64), w_cohere=4.0,
            )
            assert g13 is not None
            self.assertLess(float(np.linalg.norm(g13[0] + g13[9])), 1e-12)
            self.assertLess(float(np.linalg.norm(g13[1] + g13[10])), 1e-12)

            xy_par = xy.copy()
            v_slope = np.array([0.35, -0.22])
            xy_par[9] = xy_par[0] + 0.044 * v_slope
            xy_par[10] = xy_par[1] + 0.055 * v_slope
            e13_0, g13_0, _ = kernel.evaluate_v3(
                xy_par, **ts_base,
                coh_a1=np.array([0], dtype=np.int32), coh_b1=np.array([9], dtype=np.int32),
                coh_dz1=np.array([0.044], dtype=np.float64),
                coh_a2=np.array([1], dtype=np.int32), coh_b2=np.array([10], dtype=np.int32),
                coh_dz2=np.array([0.055], dtype=np.float64),
                coh_coeff=np.array([0.9], dtype=np.float64), w_cohere=4.0,
            )
            self.assertAlmostEqual(e13_0, 0.0, places=15)
            assert g13_0 is not None
            self.assertLess(float(np.max(np.abs(g13_0))), 1e-12)

            # Term 14: global translation invariance (pillar endpoints + pierced face vertices == 0)
            _, g14, _ = kernel.evaluate_v3(
                xy, **ts_base,
                pierce_a=full_kw["pierce_a"], pierce_b=full_kw["pierce_b"],
                pierce_t=full_kw["pierce_t"], pierce_face=full_kw["pierce_face"],
                pierce_margin=full_kw["pierce_margin"], w_pierce=full_kw["w_pierce"],
            )
            assert g14 is not None
            self.assertLess(float(np.linalg.norm(np.sum(g14, axis=0))), 1e-12)

            # Term 14: outside face -> exact zero
            xy_far = xy.copy()
            xy_far[17] = [0.92, 0.91]
            xy_far[18] = [0.95, 0.94]
            e14_0, g14_0, t14_0 = kernel.evaluate_v3(
                xy_far, **ts_base,
                pierce_a=np.array([17], dtype=np.int32), pierce_b=np.array([18], dtype=np.int32),
                pierce_t=np.array([0.5], dtype=np.float64), pierce_face=np.array([3], dtype=np.int32),
                pierce_margin=np.array([0.015], dtype=np.float64), w_pierce=6.0,
            )
            self.assertEqual(e14_0, 0.0)
            self.assertEqual(t14_0["oblique_3d_piercing"], 0.0)
            assert g14_0 is not None
            np.testing.assert_array_equal(g14_0, 0.0)

    def test_boundary_piercing_t0_t1_face_cache_consistency_and_escape(self):
        """Verify Boundary t=0 / t=1 endpoint gradients, multi-pillar face cache parity, and L-BFGS-B escape."""
        # Single square face F0=[0,1,2,3], plus 3 independent pillar segments (4->5, 6->7, 8->9) piercing F0
        xy = np.array([
            [0.30, 0.30], [0.54, 0.30], [0.54, 0.54], [0.30, 0.54],  # F0: [0.30, 0.54]^2
            [0.36, 0.37], [0.85, 0.85],  # seg 0: t=0.0 Boundary (lower end 4 inside F0, upper 5 far)
            [0.10, 0.12], [0.46, 0.45],  # seg 1: t=1.0 Boundary (lower 6 far, upper end 7 inside F0)
            [0.26, 0.40], [0.58, 0.44],  # seg 2: t=0.42 Strict (midpoint inside F0)
        ], dtype=np.float64)
        offsets = np.array([0, 4], dtype=np.int32)
        flat = np.array([0, 1, 2, 3], dtype=np.int32)
        target_area = np.array([0.0576], dtype=np.float64)

        with CoUnfoldKernel(offsets, flat, xy, s_ref=1.0) as kernel:
            base = dict(use_target_scale_norm=True, r_base=0.12, face_target_area=target_area, w_sep=0.0)

            # 1. Boundary t=0.0: upper endpoint (5) gets strictly 0 grad, lower (4) & face get nonzero grad
            e0, g0, _, _, _ = self._assert_grad_v3_matches_fd(
                kernel, xy, {
                    **base,
                    "pierce_a": np.array([4], dtype=np.int32),
                    "pierce_b": np.array([5], dtype=np.int32),
                    "pierce_t": np.array([0.0], dtype=np.float64),
                    "pierce_face": np.array([0], dtype=np.int32),
                    "w_pierce": 8.0,
                },
            )
            self.assertGreater(e0, 0.0)
            np.testing.assert_array_equal(g0[5], 0.0)
            self.assertGreater(float(np.linalg.norm(g0[4])), 1e-2)
            self.assertGreater(float(np.linalg.norm(g0[:4])), 1e-2)

            # 2. Boundary t=1.0: lower endpoint (6) gets strictly 0 grad, upper (7) & face get nonzero grad
            e1, g1, _, _, _ = self._assert_grad_v3_matches_fd(
                kernel, xy, {
                    **base,
                    "pierce_a": np.array([6], dtype=np.int32),
                    "pierce_b": np.array([7], dtype=np.int32),
                    "pierce_t": np.array([1.0], dtype=np.float64),
                    "pierce_face": np.array([0], dtype=np.int32),
                    "w_pierce": 8.0,
                },
            )
            self.assertGreater(e1, 0.0)
            np.testing.assert_array_equal(g1[6], 0.0)
            self.assertGreater(float(np.linalg.norm(g1[7])), 1e-2)

            # 3. Strict t=0.42
            e2, g2, _, _, _ = self._assert_grad_v3_matches_fd(
                kernel, xy, {
                    **base,
                    "pierce_a": np.array([8], dtype=np.int32),
                    "pierce_b": np.array([9], dtype=np.int32),
                    "pierce_t": np.array([0.42], dtype=np.float64),
                    "pierce_face": np.array([0], dtype=np.int32),
                    "w_pierce": 8.0,
                },
            )
            self.assertGreater(e2, 0.0)
            # Ratio of endpoint gradients must equal (1-t)/t exactly!
            np.testing.assert_allclose(g2[8] / (1.0 - 0.42), g2[9] / 0.42, rtol=1e-12, atol=1e-12)

            # 4. Batched 3 pillars on same face F0 == exact sum of 3 individual calls (proves face cache parity!)
            eb, gb, _ = kernel.evaluate_v3(
                xy, **base,
                pierce_a=np.array([4, 6, 8], dtype=np.int32),
                pierce_b=np.array([5, 7, 9], dtype=np.int32),
                pierce_t=np.array([0.0, 1.0, 0.42], dtype=np.float64),
                pierce_face=np.array([0, 0, 0], dtype=np.int32),
                w_pierce=8.0,
            )
            self.assertAlmostEqual(eb, e0 + e1 + e2, places=13)
            assert gb is not None
            np.testing.assert_allclose(gb, g0 + g1 + g2, rtol=1e-13, atol=1e-13)

            # 5. L-BFGS-B escapes all 3 piercings cleanly to ~0 energy
            kw_esc = dict(
                **base,
                pierce_a=np.array([4, 6, 8], dtype=np.int32),
                pierce_b=np.array([5, 7, 9], dtype=np.int32),
                pierce_t=np.array([0.0, 1.0, 0.42], dtype=np.float64),
                pierce_face=np.array([0, 0, 0], dtype=np.int32),
                w_pierce=10.0,
            )
            res = minimize(
                kernel.make_lbfgs_objective_v3(**kw_esc),
                xy.ravel(),
                method="L-BFGS-B",
                jac=True,
                options={"maxiter": 40},
            )
            self.assertLess(res.fun, 1e-8)

    def test_oblique_terms_11_12_13_independent_python_reference_parity(self):
        """Verify Terms 11, 12, 13 match independent Python §2.5 formulas to < 1e-12."""
        xy = np.array([
            [0.20, 0.30], [0.27, 0.33], [0.31, 0.39],
            [0.45, 0.25], [0.49, 0.31],
        ], dtype=np.float64)
        offsets = np.array([0, 3], dtype=np.int32)
        flat = np.array([0, 1, 2], dtype=np.int32)
        r_base = 0.05
        eps_sp = 0.02 * r_base
        t_soft = math.tan(math.radians(22.0))
        t_cap = math.tan(math.radians(35.0))
        w_vert = np.array([1.2, 2.0], dtype=np.float64)
        dz = np.array([0.05, 0.08], dtype=np.float64)
        w_ts, w_th = 4.0, 30.0

        # Independent Term 11
        e11_ref = 0.0
        g11_ref = np.zeros_like(xy)
        for s, (a, b) in enumerate(((0, 1), (1, 2))):
            d = xy[b] - xy[a]
            d2 = float(np.dot(d, d))
            sp = math.sqrt(d2 + eps_sp * eps_sp)
            e11_ref += (w_vert[s] / r_base) * (sp - eps_sp)
            gc = (w_vert[s] / r_base) / sp
            rs = math.sqrt(d2 + 1e-12)
            ts = rs / dz[s]
            if ts > t_soft:
                e11_ref += w_ts * ((ts - t_soft) / t_cap) ** 2
                gc += (2.0 * w_ts * (ts - t_soft)) / (t_cap * t_cap * dz[s] * rs)
            if ts > t_cap:
                e11_ref += w_th * ((ts - t_cap) / t_cap) ** 2
                gc += (2.0 * w_th * (ts - t_cap)) / (t_cap * t_cap * dz[s] * rs)
            g11_ref[b] += gc * d
            g11_ref[a] -= gc * d

        # Independent Term 12
        lam = 0.05 / (0.05 + 0.08)
        c_sm = 7.5
        w_sm = 3.2
        e_vec = xy[1] - (1.0 - lam) * xy[0] - lam * xy[2]
        e12_ref = (w_sm * c_sm) * float(np.dot(e_vec, e_vec))
        g12_ref = np.zeros_like(xy)
        g12_ref[1] += 2.0 * w_sm * c_sm * e_vec
        g12_ref[0] -= 2.0 * w_sm * c_sm * (1.0 - lam) * e_vec
        g12_ref[2] -= 2.0 * w_sm * c_sm * lam * e_vec

        # Independent Term 13
        dz1, dz2 = 0.05, 0.07
        c_coh = 1.4
        w_coh = 4.5
        r_vec = (xy[1] - xy[0]) / dz1 - (xy[4] - xy[3]) / dz2
        e13_ref = (w_coh * c_coh) * float(np.dot(r_vec, r_vec))
        g13_ref = np.zeros_like(xy)
        g13_ref[1] += (2.0 * w_coh * c_coh / dz1) * r_vec
        g13_ref[0] -= (2.0 * w_coh * c_coh / dz1) * r_vec
        g13_ref[4] -= (2.0 * w_coh * c_coh / dz2) * r_vec
        g13_ref[3] += (2.0 * w_coh * c_coh / dz2) * r_vec

        with CoUnfoldKernel(offsets, flat, xy, s_ref=1.0) as kernel:
            e, g, terms = kernel.evaluate_v3(
                xy,
                use_target_scale_norm=True,
                r_base=r_base,
                w_sep=0.0,
                seg_a=np.array([0, 1], dtype=np.int32),
                seg_b=np.array([1, 2], dtype=np.int32),
                seg_dz=dz,
                seg_w_vert=w_vert,
                eps_sparsity=eps_sp,
                tan_alpha_soft=t_soft,
                tan_alpha_cap=t_cap,
                w_tilt_soft=w_ts,
                w_tilt_hard=w_th,
                smooth_a=np.array([0], dtype=np.int32),
                smooth_b=np.array([1], dtype=np.int32),
                smooth_c=np.array([2], dtype=np.int32),
                smooth_lam=np.array([lam], dtype=np.float64),
                smooth_coeff=np.array([c_sm], dtype=np.float64),
                w_smooth=w_sm,
                coh_a1=np.array([0], dtype=np.int32),
                coh_b1=np.array([1], dtype=np.int32),
                coh_dz1=np.array([dz1], dtype=np.float64),
                coh_a2=np.array([3], dtype=np.int32),
                coh_b2=np.array([4], dtype=np.int32),
                coh_dz2=np.array([dz2], dtype=np.float64),
                coh_coeff=np.array([c_coh], dtype=np.float64),
                w_cohere=w_coh,
            )
            self.assertAlmostEqual(terms["oblique_tilt_and_sparsity"], e11_ref, places=12)
            self.assertAlmostEqual(terms["pillar_smoothness"], e12_ref, places=12)
            self.assertAlmostEqual(terms["cluster_pillar_coherence"], e13_ref, places=12)
            self.assertAlmostEqual(e, e11_ref + e12_ref + e13_ref, places=12)
            assert g is not None
            np.testing.assert_allclose(g, g11_ref + g12_ref + g13_ref, rtol=1e-12, atol=1e-12)

    def test_vispubdata_scale_layered_instance_v3_performance_under_100ms(self):
        """Vispubdata-scale layered-instance ABI v3 benchmark: |I|=5800, |E|=1228, all 15 terms < 100ms."""
        rng = np.random.default_rng(2028)
        n_nodes = 5800
        n_faces = 1228
        n_clusters = 24
        n_pairs = 10000
        n_goldi = 12000
        n_wedge = 600
        n_dih = 450
        n_fan = 450
        n_can = 800
        n_stag = 1000
        n_segs = 2800
        n_smooth = 1600
        n_coh = 5600
        n_pierce = 1200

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
            base = c_node_start + (local_f * 3) % (nodes_per_cluster - deg)
            cx = float(cluster_centers[cid, 0] + rng.normal(0.0, 0.022))
            cy = float(cluster_centers[cid, 1] + rng.normal(0.0, 0.022))
            rad = float(rng.uniform(0.015, 0.036))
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

        # Pillar segments connecting nearby instances inside clusters
        seg_a = rng.integers(0, n_nodes - 2, size=n_segs, dtype=np.int32)
        seg_b = (seg_a + 1) % n_nodes
        seg_dz = rng.uniform(0.015, 0.060, size=n_segs)
        seg_w_vert = rng.uniform(0.8, 1.6, size=n_segs)

        smooth_a = rng.integers(0, n_nodes - 3, size=n_smooth, dtype=np.int32)
        smooth_b = smooth_a + 1
        smooth_c = smooth_a + 2
        smooth_lam = rng.uniform(0.25, 0.75, size=n_smooth)
        smooth_coeff = rng.uniform(5.0, 20.0, size=n_smooth)

        coh_idx1 = rng.integers(0, n_segs, size=n_coh)
        coh_idx2 = (coh_idx1 + rng.integers(1, 8, size=n_coh)) % n_segs
        coh_coeff = rng.uniform(0.2, 1.2, size=n_coh)

        # Piercing pairs: aim segment endpoints near face centroids so piercing actually triggers
        pierce_face = rng.integers(0, n_faces, size=n_pierce, dtype=np.int32)
        pierce_a = np.array([flat_arr[offsets_arr[int(f)]] for f in pierce_face], dtype=np.int32)
        pierce_b = np.array([flat_arr[offsets_arr[int(f)] + 2] for f in pierce_face], dtype=np.int32)
        pierce_t = rng.choice([0.0, 0.25, 0.5, 0.75, 1.0], size=n_pierce)

        target_areas = rng.uniform(0.0008, 0.0025, size=n_faces)
        face_z = rng.uniform(0.0, 25.0, size=n_faces)
        frozen = np.zeros(n_nodes, dtype=np.uint8)
        frozen[: int(0.55 * n_nodes)] = 1  # 55% I_vert vertical preservation

        goldi_u = rng.integers(0, n_nodes, size=n_goldi, dtype=np.int32)
        goldi_v = (goldi_u + rng.integers(1, 10, size=n_goldi, dtype=np.int32)) % n_nodes
        goldi_dlo = rng.uniform(0.015, 0.032, size=n_goldi)
        goldi_dhi = goldi_dlo * rng.uniform(1.4, 2.1, size=n_goldi)

        wedge_fa = pair_a[:n_wedge]
        wedge_fb = pair_b[:n_wedge]
        wedge_v = np.array([flat_arr[offsets_arr[int(f)]] for f in wedge_fa], dtype=np.int32)

        dih_fa = pair_a[n_wedge:n_wedge + n_dih]
        dih_fb = pair_b[n_wedge:n_wedge + n_dih]
        dih_u = np.array([flat_arr[offsets_arr[int(f)]] for f in dih_fa], dtype=np.int32)
        dih_w = np.array([flat_arr[offsets_arr[int(f)] + 1] for f in dih_fa], dtype=np.int32)

        fan_f = rng.integers(0, n_faces, size=n_fan, dtype=np.int32)
        fan_v = np.array([flat_arr[offsets_arr[int(f)]] for f in fan_f], dtype=np.int32)
        fan_ang = rng.uniform(0.0, 2.0 * math.pi, size=n_fan)

        kw = dict(
            use_target_scale_norm=True,
            r_base=0.0203,
            pair_a=pair_a, pair_b=pair_b,
            pair_weight=rng.uniform(1.0, 6.0, size=n_pairs),
            pair_margin=rng.uniform(-0.002, 0.005, size=n_pairs),
            w_sep=14.0,
            w_void=0.3, w_tgt=1.0, w_grid=0.5,
            face_pressure=rng.uniform(0.0, 1.0, size=n_faces),
            face_target_xy=rng.uniform(0.05, 0.95, size=(n_faces, 2)),
            has_target=rng.integers(0, 2, size=n_faces, dtype=np.uint8),
            rho_grid=rng.uniform(0.0, 1.0, size=(16, 16)),
            grid_bounds=(0.0, 1.0, 0.0, 1.0),
            w_can=16.0, delta_vis=0.015, elevation_deg=35.0, face_z=face_z,
            can_u=pair_a[:n_can], can_v=pair_b[:n_can],
            can_weight=rng.uniform(0.3, 1.5, size=n_can),
            w_rigid=8.0, reg_blend=np.ones(n_faces, dtype=np.float64),
            face_target_area=target_areas,
            w_guard=30.0, w_flip_mult=10.0, min_edge_len=0.008,
            w_box=0.20, box_bounds=(0.03, 0.97, 0.03, 0.97),
            w_anc=0.0013,
            goldi_u=goldi_u, goldi_v=goldi_v, goldi_dlo=goldi_dlo, goldi_dhi=goldi_dhi,
            w_goldi=3.5,
            wedge_v=wedge_v, wedge_fa=wedge_fa, wedge_fb=wedge_fb,
            wedge_cos_thr=rng.uniform(-0.6, 0.3, size=n_wedge), w_wedge=4.0,
            dih_u=dih_u, dih_w=dih_w, dih_fa=dih_fa, dih_fb=dih_fb,
            dih_sign=rng.choice([-1.0, 1.0], size=n_dih), dih_eps_h=0.25, w_dih=3.0,
            fan_f=fan_f, fan_v=fan_v, fan_ex=np.cos(fan_ang), fan_ey=np.sin(fan_ang), w_fan=1.5,
            stag_u=pair_a[:n_stag], stag_v=pair_b[:n_stag],
            stag_rmin=rng.uniform(0.015, 0.030, size=n_stag), stag_sigma=0.45, w_stag=5.0,
            seg_a=seg_a, seg_b=seg_b, seg_dz=seg_dz, seg_w_vert=seg_w_vert,
            w_vert_default=0.8, w_tilt_soft=4.0, w_tilt_hard=40.0,
            smooth_a=smooth_a, smooth_b=smooth_b, smooth_c=smooth_c,
            smooth_lam=smooth_lam, smooth_coeff=smooth_coeff, w_smooth=4.0,
            coh_a1=seg_a[coh_idx1], coh_b1=seg_b[coh_idx1], coh_dz1=seg_dz[coh_idx1],
            coh_a2=seg_a[coh_idx2], coh_b2=seg_b[coh_idx2], coh_dz2=seg_dz[coh_idx2],
            coh_coeff=coh_coeff, w_cohere=5.0,
            pierce_a=pierce_a, pierce_b=pierce_b, pierce_t=pierce_t,
            pierce_face=pierce_face, w_pierce=12.0,
        )

        with CoUnfoldKernel(
            offsets_arr, flat_arr, centers, frozen_mask=frozen, s_ref=1.0, n_dirs_2d=64, n_dirs_proj=16
        ) as kernel:
            kernel.update_rings(flat_arr, target_areas)
            e0, g0, t0 = kernel.evaluate_v3(centers, **kw)
            self.assertTrue(math.isfinite(e0))
            self.assertGreater(t0["oblique_tilt_and_sparsity"], 1.0)
            self.assertGreater(t0["pillar_smoothness"], 1.0)
            self.assertGreater(t0["cluster_pillar_coherence"], 1.0)
            self.assertGreater(t0["oblique_3d_piercing"], 1.0)
            assert g0 is not None
            np.testing.assert_array_equal(g0[frozen == 1], 0.0)

            times_ms = []
            for _ in range(5):
                t_start = time.perf_counter()
                kernel.evaluate_v3(centers, **kw)
                times_ms.append((time.perf_counter() - t_start) * 1000.0)
            median_ms = float(np.median(times_ms))
            print(
                f" [Vispubdata-scale V3 |I|=5800/1228E/10kP/2.8kSeg/5.6kCoh/1.2kPrc median={median_ms:.2f}ms]",
                end="",
            )
            self.assertLess(median_ms, 100.0, f"ABI v3 evaluation took {median_ms:.2f}ms (target < 100ms)")


if __name__ == "__main__":
    unittest.main()
