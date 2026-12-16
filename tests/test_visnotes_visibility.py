"""Unit tests for independent union visibility evaluation and Stage-2 water-filling Z-spacing."""

from __future__ import annotations

import copy
import json
import math
from pathlib import Path
import unittest

import numpy as np
from shapely.geometry import Polygon

from experiments.visnotes_visibility import (
    PROJ_AZIMUTHS,
    PROJ_ELEVATION,
    Z_STEP_RATIO,
    attach_z_spacing_to_layout,
    build_z_spacing_payload,
    compare_uniform_vs_adaptive,
    compute_gap_congestion,
    compute_gap_pillars,
    compute_kkt_residual,
    compute_physical_pillar_length,
    count_overlap_violations,
    evaluate_visibility,
    extract_normalized_faces,
    pairwise_coverage_ratio,
    project_polygon,
    projection_matrix,
    solve_adaptive_z_spacing,
    solve_water_filling,
    water_filling_objective,
)


REPO_ROOT = Path(__file__).resolve().parents[1]
DBLP_TVCG_LEGACY_LAYOUT = (
    REPO_ROOT
    / "results"
    / "experiments"
    / "visnotes_final_bench_01"
    / "cases"
    / "dblp_tvcg"
    / "proj35_4dir_w05"
    / "seed-0"
    / "layout.json"
)


def _rect_coords(x0: float, y0: float, x1: float, y1: float) -> list[tuple[float, float]]:
    return [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]


def _projection_cancel_offset(
    delta_h: float,
    azimuth: float,
    elevation: float = PROJ_ELEVATION,
    z_step_ratio: float = Z_STEP_RATIO,
) -> tuple[float, float]:
    """Return (dx, dy) in normalized XY so Pi_theta(P + (dx, dy), h + delta_h) == Pi_theta(P, h)."""
    yaw = math.radians(azimuth)
    pitch = math.radians(elevation)
    z_step = math.cos(pitch) * z_step_ratio
    scale = (delta_h * z_step) / math.sin(pitch)
    return scale * math.cos(yaw), scale * math.sin(yaw)


def _make_anchored_hypergraph(
    rects: list[tuple[list[tuple[float, float]], int]],
) -> tuple[dict, list[int]]:
    """Build a hypergraph whose bounding box is fixed to [0, 1] x [0, 1] (span == 1.0)."""
    nodes = [
        {"id": "anchor_min", "x": 0.0, "y": 0.0},
        {"id": "anchor_max", "x": 1.0, "y": 1.0},
    ]
    hyperedges = []
    layers = []
    next_id = 0
    for edge_idx, (coords, layer) in enumerate(rects):
        node_ids = []
        for x, y in coords:
            nid = f"n{next_id}"
            next_id += 1
            nodes.append({"id": nid, "x": float(x), "y": float(y)})
            node_ids.append(nid)
        hyperedges.append({"id": f"e{edge_idx}", "nodes": node_ids, "layer": int(layer)})
        layers.append(int(layer))
    return {"nodes": nodes, "hyperedges": hyperedges}, layers


class TestVisibilityEvaluator(unittest.TestCase):
    def test_projection_matrix_jacobian_is_sin_elevation(self):
        expected_det = math.sin(math.radians(PROJ_ELEVATION))
        unit_square = Polygon([(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)])
        for az in PROJ_AZIMUTHS:
            a, b, d, e, z_step = projection_matrix(az, PROJ_ELEVATION, Z_STEP_RATIO)
            det = a * e - b * d
            self.assertAlmostEqual(det, expected_det, places=14)
            self.assertAlmostEqual(z_step, math.cos(math.radians(PROJ_ELEVATION)) / 100.0, places=15)
            projected = project_polygon(unit_square, 3.5, az)
            self.assertAlmostEqual(projected.area, expected_det, places=14)

    def test_jacobian_complete_occlusion_equals_one(self):
        # Single-azimuth exact alignment: upper face projects identically onto lower face.
        az = 45.0
        dx, dy = _projection_cancel_offset(delta_h=1.0, azimuth=az)
        base = _rect_coords(0.2, 0.2, 0.4, 0.4)
        upper = [(x + dx, y + dy) for x, y in base]
        data, layers = _make_anchored_hypergraph([(base, 0), (upper, 1)])

        faces = extract_normalized_faces(data)
        self.assertEqual(len(faces), 2)
        (_, poly_low, area_low), (_, poly_up, _) = faces
        proj_low = project_polygon(poly_low, 0.0, az)
        proj_up = project_polygon(poly_up, 1.0, az)

        # Jacobian-normalized coverage ratio must equal 1.0 (not capped at sin(35 deg) ~ 0.574).
        cov = pairwise_coverage_ratio(proj_up, proj_low, area_low, elevation=PROJ_ELEVATION)
        self.assertAlmostEqual(cov, 1.0, places=12)

        vis = evaluate_visibility(data, layers, azimuths=(az,), include_per_face=True)
        self.assertAlmostEqual(vis["per_face_visibility_by_azimuth"][az][0], 0.0, places=12)
        self.assertAlmostEqual(vis["per_face_visibility_by_azimuth"][az][1], 1.0, places=12)
        self.assertAlmostEqual(vis["mvar"], 0.5, places=12)
        self.assertEqual(vis["sop50"], 1)
        self.assertEqual(vis["sop50_worst"], 1)
        self.assertEqual(vis["sop50_worst_azimuth"], 1)

    def test_canopy_complete_occlusion_across_all_four_azimuths(self):
        # Large canopy on layer 1 completely covers small face on layer 0 from all 4 azimuths.
        small = _rect_coords(0.45, 0.45, 0.55, 0.55)  # area = 0.01
        large = _rect_coords(0.10, 0.10, 0.90, 0.90)  # area = 0.64
        data, layers = _make_anchored_hypergraph([(small, 0), (large, 1)])

        vis = evaluate_visibility(data, layers, include_per_face=True)
        self.assertAlmostEqual(vis["per_face_visibility_mean"][0], 0.0, places=12)
        self.assertAlmostEqual(vis["per_face_visibility_mean"][1], 1.0, places=12)
        self.assertAlmostEqual(vis["mvar"], 0.5, places=12)
        self.assertAlmostEqual(vis["mvar_worst"], 0.5, places=12)
        self.assertAlmostEqual(vis["mvar_area_weighted"], 0.64 / (0.01 + 0.64), places=12)
        self.assertAlmostEqual(vis["mvar_area_weighted_worst"], 0.64 / (0.01 + 0.64), places=12)
        self.assertEqual(vis["sop50"], 1)
        self.assertEqual(vis["sop50_worst"], 1)
        self.assertEqual(vis["sop50_worst_azimuth"], 1)
        self.assertEqual(vis["overlap_violation_count"], 0)

    def test_union_occlusion_no_double_counting(self):
        az = 45.0
        dx1, dy1 = _projection_cancel_offset(delta_h=1.0, azimuth=az)
        dx2, dy2 = _projection_cancel_offset(delta_h=2.0, azimuth=az)

        # Case A: P1 covers left 60% and P2 covers left 70% (pairwise sum = 1.30, true union = 0.70).
        p0 = _rect_coords(0.20, 0.20, 0.40, 0.40)
        p1 = [(x + dx1, y + dy1) for x, y in _rect_coords(0.20, 0.20, 0.32, 0.40)]
        p2 = [(x + dx2, y + dy2) for x, y in _rect_coords(0.20, 0.20, 0.34, 0.40)]
        data_a, layers_a = _make_anchored_hypergraph([(p0, 0), (p1, 1), (p2, 2)])
        vis_a = evaluate_visibility(data_a, layers_a, azimuths=(az,), include_per_face=True)
        v_a = vis_a["per_face_visibility_by_azimuth"][az]
        self.assertAlmostEqual(v_a[0], 0.30, places=12)
        self.assertAlmostEqual(v_a[1], 0.00, places=12)
        self.assertAlmostEqual(v_a[2], 1.00, places=12)
        self.assertAlmostEqual(vis_a["mvar"], 1.30 / 3.0, places=12)
        self.assertEqual(vis_a["sop50"], 2)

        # Case B: Partially overlapping upper faces (40% + 40% with 20% overlap -> union 60%, visible 40%).
        q1 = [(x + dx1, y + dy1) for x, y in _rect_coords(0.20, 0.20, 0.28, 0.40)]
        q2 = [(x + dx2, y + dy2) for x, y in _rect_coords(0.24, 0.20, 0.32, 0.40)]
        data_b, layers_b = _make_anchored_hypergraph([(p0, 0), (q1, 1), (q2, 2)])
        vis_b = evaluate_visibility(data_b, layers_b, azimuths=(az,), include_per_face=True)
        v_b = vis_b["per_face_visibility_by_azimuth"][az]
        self.assertAlmostEqual(v_b[0], 0.40, places=12)
        self.assertAlmostEqual(v_b[1], 0.50, places=12)
        self.assertAlmostEqual(v_b[2], 1.00, places=12)

    def test_same_layer_overlap_violation_and_non_occlusion(self):
        r0 = _rect_coords(0.2, 0.2, 0.6, 0.6)
        r1 = _rect_coords(0.4, 0.4, 0.8, 0.8)
        data, layers = _make_anchored_hypergraph([(r0, 0), (r1, 0)])
        self.assertEqual(count_overlap_violations(data, layers), 1)
        vis = evaluate_visibility(data, layers)
        self.assertEqual(vis["overlap_violation_count"], 1)
        # Same-layer faces have neither z_i > z_j nor z_j > z_i, so no upper-layer occlusion occurs.
        self.assertAlmostEqual(vis["mvar"], 1.0, places=12)

        vis_sep = evaluate_visibility(data, [0, 1])
        self.assertEqual(vis_sep["overlap_violation_count"], 0)


class TestWaterFillingAdaptiveZSpacing(unittest.TestCase):
    def test_water_filling_closed_form_and_newton_kkt_and_global_optimality(self):
        rng = np.random.default_rng(20261217)
        test_cases = [
            # Balanced moderate variation
            (np.array([0.2, 1.5, 0.8, 2.2, 0.4]), np.array([10.0, 5.0, 12.0, 3.0, 8.0])),
            # Extreme spikes forcing both lower and upper box constraints active
            (np.array([1e-3, 1e-3, 50.0, 1e-3, 40.0, 0.5]), np.array([20.0, 15.0, 1.0, 25.0, 2.0, 10.0])),
            # Random 20-gap stack
            (rng.uniform(0.05, 5.0, size=20), rng.integers(0, 40, size=20).astype(float)),
            # Large 49-gap (K = 50) stack
            (rng.uniform(0.01, 10.0, size=49), rng.integers(0, 80, size=49).astype(float)),
        ]

        for congestion, pillars in test_cases:
            m = len(congestion)
            k_count = m + 1
            for beta_pil in (0.0, 0.25, 1.0):
                for beta_reg in (0.0, 0.1, 0.5, 2.0):
                    sol = solve_water_filling(
                        congestion,
                        pillars,
                        delta_min=0.45,
                        delta_max=2.25,
                        beta_pil=beta_pil,
                        beta_reg=beta_reg,
                    )
                    dh = np.asarray(sol["delta_h"], dtype=np.float64)
                    heights = np.asarray(sol["layer_heights"], dtype=np.float64)
                    t_norm = np.asarray(sol["normalized_pillars"], dtype=np.float64)

                    # Exact total height K - 1 and monotonic heights starting at 0.
                    self.assertEqual(len(dh), m)
                    self.assertEqual(len(heights), k_count)
                    self.assertAlmostEqual(float(dh.sum()), float(k_count - 1), places=11)
                    self.assertAlmostEqual(float(heights[0]), 0.0, places=15)
                    self.assertAlmostEqual(float(heights[-1]), float(k_count - 1), places=11)
                    self.assertTrue(np.all(np.diff(heights) > 0.0))

                    # Box constraints and KKT residuals.
                    self.assertTrue(np.all(dh >= 0.45 - 1e-12))
                    self.assertTrue(np.all(dh <= 2.25 + 1e-12))
                    kkt = sol["kkt_residual"]
                    self.assertLess(kkt["equality_residual"], 1e-12)
                    self.assertLess(kkt["box_residual"], 1e-12)
                    self.assertLess(kkt["stationarity_residual"], 1e-10)
                    self.assertLess(kkt["projected_gradient_norm"], 1e-10)
                    self.assertLess(kkt["max_residual"], 1e-10)

                    # Direct global optimality check against feasible pairwise perturbations.
                    opt_val = water_filling_objective(
                        dh, congestion, t_norm, beta_pil=beta_pil, beta_reg=beta_reg,
                    )
                    self.assertAlmostEqual(opt_val, sol["objective"], places=12)
                    eps = 1e-5
                    for i in range(min(m, 6)):
                        for j in range(i + 1, min(m, 6)):
                            for sgn in (-1.0, 1.0):
                                cand = dh.copy()
                                cand[i] += sgn * eps
                                cand[j] -= sgn * eps
                                if np.all(cand >= 0.45) and np.all(cand <= 2.25):
                                    cand_val = water_filling_objective(
                                        cand, congestion, t_norm, beta_pil=beta_pil, beta_reg=beta_reg,
                                    )
                                    self.assertGreaterEqual(cand_val, opt_val - 1e-11)

    def test_closed_form_matches_vanishing_regularization_newton(self):
        c = np.array([0.3, 2.4, 0.9, 1.7, 0.15])
        p = np.array([4.0, 9.0, 2.0, 7.0, 1.0])
        sol_closed = solve_water_filling(c, p, beta_pil=0.25, beta_reg=0.0)
        sol_newton = solve_water_filling(c, p, beta_pil=0.25, beta_reg=1e-11)
        np.testing.assert_allclose(sol_closed["delta_h"], sol_newton["delta_h"], atol=1e-9, rtol=1e-9)

    def test_kkt_residual_detects_non_optimal_and_infeasible_points(self):
        c = np.array([0.2, 2.0, 0.8])
        p = np.array([2.0, 1.0, 3.0])
        sol = solve_water_filling(c, p, beta_pil=0.25, beta_reg=0.1)
        t_norm = np.asarray(sol["normalized_pillars"], dtype=np.float64)
        # Optimal solution has near-zero residual.
        res_opt = compute_kkt_residual(
            sol["delta_h"], sol["nu"], c, t_norm,
            total_height=3.0, delta_min=0.45, delta_max=2.25, beta_pil=0.25, beta_reg=0.1,
        )
        self.assertLess(res_opt["max_residual"], 1e-10)
        # Uniform [1, 1, 1] is non-optimal for highly skewed congestion -> large stationarity residual.
        res_unif = compute_kkt_residual(
            [1.0, 1.0, 1.0], sol["nu"], c, t_norm,
            total_height=3.0, delta_min=0.45, delta_max=2.25, beta_pil=0.25, beta_reg=0.1,
        )
        self.assertGreater(res_unif["stationarity_residual"], 0.1)
        self.assertGreater(res_unif["projected_gradient_norm"], 0.1)

    def test_boundary_cases_k_le_2_and_uniform_symmetry(self):
        # K = 0 (empty hypergraph)
        empty_data = {"nodes": [], "hyperedges": []}
        sol0 = solve_adaptive_z_spacing(empty_data, [])
        self.assertEqual(sol0["num_layers"], 0)
        self.assertEqual(sol0["layer_heights"], [])
        self.assertEqual(sol0["delta_h"], [])
        self.assertTrue(sol0["trivial"])

        # K = 1 (single layer)
        r0 = _rect_coords(0.2, 0.2, 0.5, 0.5)
        data1, layers1 = _make_anchored_hypergraph([(r0, 0)])
        sol1 = solve_adaptive_z_spacing(data1, layers1)
        self.assertEqual(sol1["num_layers"], 1)
        self.assertEqual(sol1["layer_heights"], [0.0])
        self.assertEqual(sol1["delta_h"], [])
        self.assertAlmostEqual(sol1["total_height"], 0.0, places=15)
        self.assertTrue(sol1["trivial"])

        # K = 2 (two layers -> 0 degrees of freedom, must return delta_h = [1.0])
        r1 = _rect_coords(0.3, 0.3, 0.7, 0.7)
        data2, layers2 = _make_anchored_hypergraph([(r0, 0), (r1, 1)])
        sol2 = solve_adaptive_z_spacing(data2, layers2)
        self.assertEqual(sol2["num_layers"], 2)
        self.assertEqual(sol2["delta_h"], [1.0])
        self.assertEqual(sol2["layer_heights"], [0.0, 1.0])
        self.assertAlmostEqual(sol2["total_height"], 1.0, places=15)
        self.assertLess(sol2["kkt_residual"]["max_residual"], 1e-12)
        self.assertTrue(sol2["trivial"])

        # Equal congestion and pillars must yield exact uniform spacing delta_h = 1.
        sol_sym = solve_water_filling(np.ones(5), np.full(5, 3.0), beta_pil=0.5, beta_reg=0.2)
        np.testing.assert_allclose(sol_sym["delta_h"], np.ones(5), atol=1e-12)
        np.testing.assert_allclose(sol_sym["layer_heights"], np.arange(6, dtype=float), atol=1e-12)

        # Invalid arguments raise ValueError.
        with self.assertRaises(ValueError):
            solve_water_filling([1.0, 1.0], [1.0, 1.0], delta_min=1.2, delta_max=2.0)
        with self.assertRaises(ValueError):
            solve_water_filling([0.0, 1.0], [1.0, 1.0])
        with self.assertRaises(ValueError):
            solve_water_filling([1.0, 1.0], [1.0, 1.0], beta_pil=-0.1)

    def test_b_phys_linear_identity_and_adaptive_spacing_on_synthetic_stack(self):
        # 5-layer hypergraph with shared hubs, non-member piercing, and dense lower layers.
        nodes = [
            {"id": 0, "x": 0.0, "y": 0.0},
            {"id": 1, "x": 1.0, "y": 0.0},
            {"id": 2, "x": 1.0, "y": 1.0},
            {"id": 3, "x": 0.0, "y": 1.0},
            {"id": 4, "x": 0.5, "y": 0.5},  # Hub strictly inside large faces
            {"id": 5, "x": 0.2, "y": 0.2},
            {"id": 6, "x": 0.8, "y": 0.2},
            {"id": 7, "x": 0.8, "y": 0.8},
            {"id": 8, "x": 0.2, "y": 0.8},
            {"id": 9, "x": 0.5, "y": 0.25},
            {"id": 10, "x": 0.65, "y": 0.65},
            {"id": 11, "x": 0.35, "y": 0.65},
        ]
        hyperedges = [
            {"id": "e0", "nodes": [4, 9, 10], "layer": 0},          # small face with hub 4
            {"id": "e1", "nodes": [0, 1, 2, 3], "layer": 1},        # large non-member piercing hub 4
            {"id": "e2", "nodes": [5, 6, 7, 8], "layer": 2},        # medium non-member piercing hub 4
            {"id": "e3", "nodes": [4, 10, 11], "layer": 3},         # connects hub 4 across layers 0..3
            {"id": "e4", "nodes": [5, 9, 11], "layer": 4},          # connects vertex 5 across 2..4, 9 across 0..4
        ]
        data = {"nodes": nodes, "hyperedges": hyperedges}
        layers = [0, 1, 2, 3, 4]

        t_k = compute_gap_pillars(data, layers)
        self.assertEqual(len(t_k), 4)

        # Verify B_phys == sum_k T_k * delta_h_k for arbitrary custom spacing vectors.
        custom_deltas = [
            np.array([1.0, 1.0, 1.0, 1.0]),
            np.array([0.5, 1.8, 0.7, 1.0]),
            np.array([2.0, 0.45, 0.45, 1.1]),
        ]
        for dh in custom_deltas:
            heights = np.concatenate(([0.0], np.cumsum(dh)))
            b_direct = compute_physical_pillar_length(data, layers, heights)
            b_linear = float(np.dot(t_k, dh))
            self.assertAlmostEqual(b_direct, b_linear, places=12)

        # Verify Stage-2 adaptive solver end-to-end.
        spacing = solve_adaptive_z_spacing(data, layers, beta_pil=0.25, beta_reg=0.05)
        self.assertAlmostEqual(spacing["layer_heights"][0], 0.0, places=15)
        self.assertAlmostEqual(spacing["layer_heights"][-1], 4.0, places=11)
        self.assertLess(spacing["kkt_residual"]["max_residual"], 1e-10)
        self.assertAlmostEqual(
            spacing["b_phys"],
            float(np.dot(t_k, spacing["delta_h"])),
            places=12,
        )

        # Verify congestion statistics detect piercing on gaps adjacent to layers 1 and 2.
        cong = compute_gap_congestion(data, layers)
        self.assertGreater(cong["penetration_counts"]["strict"], 0)
        self.assertGreater(float(cong["piercing_raw"].sum()), 0.0)

        # Verify payload helper and immutability of original layout dict.
        snapshot = copy.deepcopy(data)
        payload = build_z_spacing_payload(spacing)
        self.assertIn("layer_heights", payload)
        self.assertIn("z_spacing", payload)
        for key in ("mode", "delta_h", "congestion", "pillars"):
            self.assertIn(key, payload["z_spacing"])
        attached = attach_z_spacing_to_layout(data, spacing)
        self.assertEqual(data, snapshot)
        self.assertNotIn("layer_heights", data)
        self.assertEqual(attached["layer_heights"], payload["layer_heights"])
        serialized = json.dumps(attached, allow_nan=False)
        self.assertTrue(len(serialized) > 0)

    def test_public_benchmark_dblp_tvcg_uniform_vs_adaptive(self):
        if not DBLP_TVCG_LEGACY_LAYOUT.is_file():
            self.skipTest(f"Public benchmark fixture not found: {DBLP_TVCG_LEGACY_LAYOUT}")

        layout = json.loads(DBLP_TVCG_LEGACY_LAYOUT.read_text(encoding="utf-8-sig"))
        comp = compare_uniform_vs_adaptive(layout)
        u = comp["uniform"]
        a = comp["adaptive"]
        sp = comp["spacing"]

        self.assertEqual(u["overlap_violation_count"], 0)
        self.assertEqual(a["overlap_violation_count"], 0)
        self.assertEqual(a["height_order_violation_count"], 0)
        self.assertAlmostEqual(a["total_height"], u["total_height"], places=11)
        self.assertAlmostEqual(a["total_height"], float(sp["num_layers"] - 1), places=11)
        self.assertLess(sp["kkt_residual"]["max_residual"], 1e-10)

        # Verify exact B_phys linear identity on the real public benchmark.
        t_k = compute_gap_pillars(layout)
        self.assertAlmostEqual(a["b_phys"], float(np.dot(t_k, sp["delta_h"])), places=9)
        self.assertAlmostEqual(u["b_phys"], u["b_uniform"], places=9)

        # Sanity bounds on visibility metrics.
        for metrics in (u, a):
            self.assertGreaterEqual(metrics["mvar"], 0.0)
            self.assertLessEqual(metrics["mvar"], 1.0)
            self.assertLessEqual(metrics["mvar_worst"], metrics["mvar"] + 1e-12)
            self.assertGreaterEqual(metrics["sop50"], 0)
            self.assertLessEqual(metrics["sop50"], metrics["valid_face_count"])
            self.assertGreaterEqual(metrics["sop50_worst"], metrics["sop50"])


if __name__ == "__main__":
    unittest.main()
