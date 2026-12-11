#!/usr/bin/env python3
"""Unit tests for Phase-1 2.5D XY-Z Co-Optimization prototype (`coopt_v2.py`)."""

from __future__ import annotations

import json
from pathlib import Path
import sys
import unittest

import numpy as np
from shapely.geometry import Polygon
from shapely.strtree import STRtree

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.free_xy_coopt_01.coopt_v2 import (
    CooptV2Config,
    _build_flat_face_arrays,
    _eval_shape_energy_and_grad,
    _lse_convex_hull_separation,
    _repair_layers_greedy,
    initialize_mode_b_spectral_25d,
    run_coopt_v2,
    verify_same_layer_zero_overlaps,
)
from native.coopt_25d import is_native_available, optimize_xy_coopt_25d
from solve_layers_compact import Config as LayerConfig, solve as solve_layers
from solve_polygon_layout import assert_preserved


def _make_overlapping_synthetic_dataset() -> dict:
    """Create a synthetic dataset with 0-shared overlaps, shared clusters, and a false inclusion."""
    nodes = [
        # Face 0 (square) and Face 1 (square) overlap in XY with 0 shared vertices
        {"id": "a0", "x": 0.0, "y": 0.0},
        {"id": "a1", "x": 2.0, "y": 0.0},
        {"id": "a2", "x": 2.0, "y": 2.0},
        {"id": "a3", "x": 0.0, "y": 2.0},
        {"id": "b0", "x": 0.8, "y": 0.8},
        {"id": "b1", "x": 2.8, "y": 0.8},
        {"id": "b2", "x": 2.8, "y": 2.8},
        {"id": "b3", "x": 0.8, "y": 2.8},
        # Face 2 shares a0, a1 with Face 0 (1/2-shared cluster)
        {"id": "c0", "x": 1.0, "y": -1.5},
        # Face 3 (0-shared with 0,1,2) overlaps Face 0 and encloses b0 (false inclusion)
        {"id": "d0", "x": -0.5, "y": 0.4},
        {"id": "d1", "x": 1.5, "y": 0.4},
        {"id": "d2", "x": 1.5, "y": 1.6},
        {"id": "d3", "x": -0.5, "y": 1.6},
    ]
    hyperedges = [
        {"id": "e0", "nodes": ["a0", "a1", "a2", "a3"]},
        {"id": "e1", "nodes": ["b0", "b1", "b2", "b3"]},
        {"id": "e2", "nodes": ["a0", "a1", "c0"]},
        {"id": "e3", "nodes": ["d0", "d1", "d2", "d3"]},
    ]
    return {"nodes": nodes, "hyperedges": hyperedges}


def _strip_layer_fields(layout: dict) -> dict:
    return {
        **{k: v for k, v in layout.items() if k != "overlaps"},
        "hyperedges": [{k: v for k, v in e.items() if k != "layer"} for e in layout["hyperedges"]],
    }


def _independent_strtree_check(layout: dict) -> tuple[int, int]:
    """Independent Shapely STRtree check for same-layer overlaps and invalid faces."""
    xy = {n["id"]: (float(n["x"]), float(n["y"])) for n in layout["nodes"]}
    by_layer: dict[int, list[Polygon]] = {}
    invalid = 0
    for edge in layout["hyperedges"]:
        if len(edge["nodes"]) < 3:
            continue
        poly = Polygon([xy[nid] for nid in edge["nodes"]])
        if not poly.is_valid or poly.area <= 1e-12:
            invalid += 1
        by_layer.setdefault(int(edge["layer"]), []).append(poly)

    violations = 0
    for polys in by_layer.values():
        if len(polys) < 2:
            continue
        tree = STRtree(polys)
        ia, ib = tree.query(polys, predicate="intersects")
        for a, b in zip(ia.tolist(), ib.tolist()):
            if a < b and polys[a].intersection(polys[b]).area > 1e-9:
                violations += 1
    return invalid, violations


class TestCooptV2(unittest.TestCase):
    def test_shape_energy_scale_invariance_and_gradient(self) -> None:
        # Concave pentagon (dart) to exercise PR, PA, and convexity hull-deficit terms
        pos = np.array(
            [
                [0.0, 0.0],
                [2.0, 0.3],
                [1.0, 0.6],
                [1.5, 2.0],
                [-0.2, 1.4],
            ],
            dtype=float,
        )
        members = [np.array([0, 1, 2, 3, 4], dtype=int)]
        flat = _build_flat_face_arrays(members, [0])
        min_areas = np.array([1e-6], dtype=float)

        e1, g1, _, _, _ = _eval_shape_energy_and_grad(
            pos, flat, members, [0], min_areas,
            w_pr=1.5, w_pa=0.8, w_conv=2.5, w_area_floor=0.0, compute_grad=True,
        )
        e_scaled, _, _, _, _ = _eval_shape_energy_and_grad(
            pos * 3.75, flat, members, [0], min_areas,
            w_pr=1.5, w_pa=0.8, w_conv=2.5, w_area_floor=0.0, compute_grad=False,
        )
        self.assertAlmostEqual(e1, e_scaled, places=8)

        # Finite-difference check on analytic gradient
        eps = 1e-6
        fd = np.zeros_like(pos)
        for i in range(len(pos)):
            for c in range(2):
                p_plus = pos.copy()
                p_minus = pos.copy()
                p_plus[i, c] += eps
                p_minus[i, c] -= eps
                ep, _, _, _, _ = _eval_shape_energy_and_grad(
                    p_plus, flat, members, [0], min_areas,
                    w_pr=1.5, w_pa=0.8, w_conv=2.5, w_area_floor=0.0, compute_grad=False,
                )
                em, _, _, _, _ = _eval_shape_energy_and_grad(
                    p_minus, flat, members, [0], min_areas,
                    w_pr=1.5, w_pa=0.8, w_conv=2.5, w_area_floor=0.0, compute_grad=False,
                )
                fd[i, c] = (ep - em) / (2.0 * eps)
        np.testing.assert_allclose(g1, fd, rtol=1e-4, atol=1e-5)

    def test_lse_separation_gradient(self) -> None:
        pos = np.array(
            [
                [0.0, 0.0], [1.2, 0.0], [1.2, 1.2], [0.0, 1.2],
                [0.8, 0.3], [2.0, 0.3], [2.0, 1.5], [0.8, 1.5],
            ],
            dtype=float,
        )
        members = [np.array([0, 1, 2, 3]), np.array([4, 5, 6, 7])]
        flat = _build_flat_face_arrays(members, [0, 1])
        ia = np.array([0], dtype=int)
        ib = np.array([1], dtype=int)
        req = np.array([0.2], dtype=float)
        pw = np.array([1.0], dtype=float)
        shared = np.array([False], dtype=bool)

        e0, g0 = _lse_convex_hull_separation(
            pos, flat, ia, ib, req, pw, shared,
            tau=0.05, weight=3.0, norm_scale=1.0, compute_grad=True,
        )
        self.assertGreater(e0, 0.0)
        eps = 1e-6
        fd = np.zeros_like(pos)
        for i in range(len(pos)):
            for c in range(2):
                p_plus = pos.copy()
                p_minus = pos.copy()
                p_plus[i, c] += eps
                p_minus[i, c] -= eps
                ep, _ = _lse_convex_hull_separation(
                    p_plus, flat, ia, ib, req, pw, shared,
                    tau=0.05, weight=3.0, norm_scale=1.0, compute_grad=False,
                )
                em, _ = _lse_convex_hull_separation(
                    p_minus, flat, ia, ib, req, pw, shared,
                    tau=0.05, weight=3.0, norm_scale=1.0, compute_grad=False,
                )
                fd[i, c] = (ep - em) / (2.0 * eps)
        np.testing.assert_allclose(g0, fd, rtol=1e-4, atol=1e-5)

    def test_strict_monotonic_acceptance_including_cycle0_rejects_worsening(self) -> None:
        # Start with well-separated polygons (K=1, ov0=0, FI=0)
        data = {
            "nodes": [
                {"id": 0, "x": 0.0, "y": 0.0},
                {"id": 1, "x": 1.0, "y": 0.0},
                {"id": 2, "x": 0.5, "y": 0.866},
                {"id": 3, "x": 4.0, "y": 0.0},
                {"id": 4, "x": 5.0, "y": 0.0},
                {"id": 5, "x": 4.5, "y": 0.866},
            ],
            "hyperedges": [
                {"id": "f0", "nodes": [0, 1, 2]},
                {"id": "f1", "nodes": [3, 4, 5]},
            ],
        }
        cfg = CooptV2Config(
            level_id="mode_a_test",
            mu=2.5,
            free_init=False,
            outer_cycles=2,
            inner_steps=10,
            inter_z_budget=0.4,
            inter_z_iters=300,
            final_z_budget=0.6,
            final_z_iters=500,
        )

        # Proposal intentionally collapses f1 onto f0, worsening K, ov0, and displacement
        def bad_proposal(*, cycle, xy_norm, members, layers):
            bad_xy = xy_norm.copy()
            bad_xy[3:6] = bad_xy[0:3] + np.array([0.02, 0.02])
            return bad_xy, members

        layout, report = run_coopt_v2(data, data, cfg, _xy_proposal_fn=bad_proposal)
        hist = report["outer_history"]
        self.assertEqual(hist[0]["cycle"], 0)
        self.assertTrue(hist[0]["accepted"])
        self.assertEqual(hist[0]["K"], 1)
        self.assertEqual(hist[0]["ov_0shared"], 0)

        for entry in hist[1:]:
            self.assertFalse(entry["accepted"])
            self.assertGreater(entry["cycle_score"], hist[0]["cycle_score"])
            self.assertAlmostEqual(entry["incumbent_score"], hist[0]["cycle_score"], places=9)

        self.assertEqual(report["metrics_3d"]["K"], 1)
        self.assertEqual(report["overlaps"]["shared_0"], 0)
        self.assertLess(report["mental_map_vs_input"]["displacement_norm_span"]["max"], 1e-6)
        invalid, violations = _independent_strtree_check(layout)
        self.assertEqual((invalid, violations), (0, 0))

    def test_synthetic_25d_coopt_improves_or_preserves_and_passes_strtree(self) -> None:
        data = _make_overlapping_synthetic_dataset()
        _, base_rep = solve_layers(
            data,
            LayerConfig(method="anneal", objective="hybrid", alpha=0.25, gamma=0.25, proj_weight=1.0, max_iterations=1500),
            backend="auto",
        )
        base_k = int(base_rep["metrics"]["used_layer_count"])

        for free_init, mu in ((False, 0.25), (True, 0.0)):
            cfg = CooptV2Config(
                level_id="test_mode_b" if free_init else "test_mode_a",
                mu=mu,
                free_init=free_init,
                outer_cycles=3,
                inner_steps=60,
                w_sep=18.0,
                w_scale=5.0,
                step_scale=0.35,
                inter_z_budget=0.6,
                inter_z_iters=800,
                final_z_budget=1.2,
                final_z_iters=2000,
            )
            layout, report = run_coopt_v2(data, data, cfg)
            assert_preserved(data, _strip_layer_fields(layout))
            invalid, violations = _independent_strtree_check(layout)
            self.assertEqual(invalid, 0)
            self.assertEqual(violations, 0)
            self.assertEqual(report["verification"]["invalid_faces"], 0)
            self.assertEqual(report["verification"]["same_layer_overlap_violations"], 0)
            self.assertEqual(
                report["verification"]["non_crossing_faces"],
                report["verification"]["face_count"],
            )
            self.assertLessEqual(report["metrics_3d"]["K"], base_k)
            if free_init:
                self.assertEqual(report["overlaps"]["shared_0"], 0)
                self.assertEqual(report["metrics_2d"]["false_inclusion_covers"], 0)
            else:
                # Bounded mental map (mu=0.25) strictly improves over initial (ov0=3, FI=6, K=3)
                self.assertLess(report["overlaps"]["shared_0"], 3)
                self.assertLess(report["metrics_2d"]["false_inclusion_covers"], 6)

    def test_repair_layers_greedy_produces_feasible_compact_layers(self) -> None:
        prev = np.array([0, 0, 0, 1, 2], dtype=np.int64)
        adj = [
            frozenset({1, 2}),
            frozenset({0, 2}),
            frozenset({0, 1}),
            frozenset({4}),
            frozenset({3}),
        ]
        repaired = _repair_layers_greedy(prev, adj)
        self.assertEqual(len(repaired), 5)
        for u, nbrs in enumerate(adj):
            for v in nbrs:
                self.assertNotEqual(int(repaired[u]), int(repaired[v]))
        self.assertEqual(set(repaired.tolist()), set(range(int(repaired.max()) + 1)))

    def test_marseille_fixed_excerpt_lightweight(self) -> None:
        marseille_path = REPO_ROOT / "experiments" / "visnotes_revision_01" / "data" / "marseille_fixed.json"
        raw = json.loads(marseille_path.read_text(encoding="utf-8-sig"))
        # Deterministic 30-hyperedge connected slice for fast CI unit verification
        sub_edges = raw["hyperedges"][:30]
        used_ids = {nid for e in sub_edges for nid in e["nodes"]}
        sub_nodes = [n for n in raw["nodes"] if n["id"] in used_ids]
        sub_data = {"nodes": sub_nodes, "hyperedges": sub_edges}

        _, base_rep = solve_layers(
            sub_data,
            LayerConfig(method="anneal", objective="hybrid", alpha=0.25, gamma=0.25, proj_weight=1.0, max_iterations=1500),
            backend="auto",
        )
        base_k = int(base_rep["metrics"]["used_layer_count"])

        cfg = CooptV2Config(
            level_id="mode_b_test_slice",
            mu=0.0,
            free_init=True,
            outer_cycles=2,
            inner_steps=35,
            inter_z_budget=0.6,
            inter_z_iters=800,
            final_z_budget=1.2,
            final_z_iters=2000,
        )
        layout, report = run_coopt_v2(sub_data, sub_data, cfg)
        assert_preserved(sub_data, _strip_layer_fields(layout))
        verif = verify_same_layer_zero_overlaps(layout)
        self.assertEqual(verif["invalid_faces"], 0)
        self.assertEqual(verif["degenerate_faces"], 0)
        self.assertEqual(verif["same_layer_overlap_violations"], 0)
        self.assertEqual(verif["non_crossing_faces"], verif["face_count"])
        invalid, violations = _independent_strtree_check(layout)
        self.assertEqual((invalid, violations), (0, 0))
        self.assertLessEqual(report["metrics_3d"]["K"], base_k)

    def test_native_vs_python_backend_consistency_and_unified_report(self) -> None:
        self.assertTrue(is_native_available(auto_build=True))
        data = _make_overlapping_synthetic_dataset()

        for free_init, mu in ((False, 0.25), (True, 0.0)):
            cfg = CooptV2Config(
                level_id="backend_cons_b" if free_init else "backend_cons_a",
                mu=mu,
                free_init=free_init,
                outer_cycles=2,
                inner_steps=30,
                w_sep=22.0,
                w_scale=4.0,
                step_scale=0.45,
                inter_z_budget=0.5,
                inter_z_iters=600,
                final_z_budget=1.0,
                final_z_iters=1200,
            )
            lay_nat, rep_nat = run_coopt_v2(data, data, cfg, backend="native")
            lay_py, rep_py = run_coopt_v2(data, data, cfg, backend="python")

            self.assertEqual(rep_nat["xy_backend_used"], "native")
            self.assertEqual(rep_py["xy_backend_used"], "python")
            for lay, rep in ((lay_nat, rep_nat), (lay_py, rep_py)):
                assert_preserved(data, _strip_layer_fields(lay))
                self.assertEqual(_independent_strtree_check(lay), (0, 0))
                self.assertEqual(rep["verification"]["invalid_faces"], 0)
                self.assertEqual(rep["verification"]["degenerate_faces"], 0)
                self.assertEqual(rep["verification"]["same_layer_overlap_violations"], 0)
                self.assertIsNotNone(rep["metrics_3d"]["proj4_median_edge_mean_fp"])
                self.assertIsNotNone(rep["metrics_3d"]["proj4_core_q5_95_mean_fp"])
                self.assertIsNotNone(rep["bounds_summary"])
                self.assertGreaterEqual(rep["bounds_summary"]["combined_topo_lower_bound"], 1)
                self.assertIn("unified_evaluation", rep)
                self.assertTrue(rep["unified_evaluation"]["verification"]["all_valid"])

            # Native (L-BFGS+2-opt) and Python (BB-Jacobi) both preserve/improve K and 0-shared overlaps
            self.assertLessEqual(rep_nat["metrics_3d"]["K"], 3)
            self.assertLessEqual(rep_py["metrics_3d"]["K"], 3)
            self.assertLessEqual(rep_nat["metrics_3d"]["K"], rep_py["metrics_3d"]["K"])
            if free_init:
                self.assertEqual(rep_nat["metrics_3d"]["K"], rep_py["metrics_3d"]["K"])
                self.assertEqual(rep_nat["overlaps"]["shared_0"], 0)
                self.assertEqual(rep_py["overlaps"]["shared_0"], 0)

        # Direct single-step XY consistency between optimize_xy_coopt_25d native vs python
        xy_init, members = initialize_mode_b_spectral_25d(data)
        lo, hi = xy_init.min(axis=0), xy_init.max(axis=0)
        span = max(float(hi[0] - lo[0]), float(hi[1] - lo[1]), 1.0)
        xy_norm = (xy_init - 0.5 * (lo + hi)) / span
        face_indices = [i for i, m in enumerate(members) if len(m) >= 3]
        layers = np.arange(len(members), dtype=int) % 2
        cfg_step = CooptV2Config(level_id="step_cmp", mu=0.0, free_init=True, inner_steps=20)
        min_areas = np.full(len(face_indices), 1e-4, dtype=float)
        _, mem_nat, info_nat = optimize_xy_coopt_25d(
            xy_norm, xy_norm, members, face_indices, [], min_areas, np.zeros(0),
            layers, [None] * len(xy_norm), cfg_step,
            med_edge_ref=0.25, rms_ref=0.35, d_min_norm=0.003, backend="native",
        )
        _, mem_py, info_py = optimize_xy_coopt_25d(
            xy_norm, xy_norm, members, face_indices, [], min_areas, np.zeros(0),
            layers, [None] * len(xy_norm), cfg_step,
            med_edge_ref=0.25, rms_ref=0.35, d_min_norm=0.003, backend="python",
        )
        self.assertEqual(info_nat["backend"], "native")
        self.assertEqual(info_py["backend"], "python")
        self.assertEqual(len(mem_nat), len(mem_py))

    def test_mode_b_multilevel_integration_and_warm_start_selection(self) -> None:
        # 1. Heavily overlapping input -> Mode B selects multilevel init and eliminates 0-shared overlaps
        bad_input = _make_overlapping_synthetic_dataset()
        cfg = CooptV2Config(
            level_id="mode_b_ml",
            mu=0.0,
            free_init=True,
            outer_cycles=2,
            inner_steps=25,
            inter_z_budget=0.4,
            inter_z_iters=500,
            final_z_budget=0.8,
            final_z_iters=1000,
        )
        lay_ml, rep_ml = run_coopt_v2(bad_input, bad_input, cfg, backend="native")
        self.assertIsNotNone(rep_ml["init_selection"])
        self.assertEqual(rep_ml["overlaps"]["shared_0"], 0)
        self.assertEqual(rep_ml["verification"]["same_layer_overlap_violations"], 0)
        assert_preserved(bad_input, _strip_layer_fields(lay_ml))

        # 2. High-quality warm-start candidate (0 overlaps, low regularity) -> selected over degraded raw/multilevel
        clean_warm = {
            "nodes": [
                {"id": "a0", "x": 0.0, "y": 0.0},
                {"id": "a1", "x": 2.0, "y": 0.0},
                {"id": "a2", "x": 2.0, "y": 2.0},
                {"id": "a3", "x": 0.0, "y": 2.0},
                {"id": "b0", "x": 4.0, "y": 0.0},
                {"id": "b1", "x": 6.0, "y": 0.0},
                {"id": "b2", "x": 6.0, "y": 2.0},
                {"id": "b3", "x": 4.0, "y": 2.0},
                {"id": "c0", "x": 1.0, "y": -2.0},
                {"id": "d0", "x": 8.0, "y": 0.0},
                {"id": "d1", "x": 10.0, "y": 0.0},
                {"id": "d2", "x": 10.0, "y": 2.0},
                {"id": "d3", "x": 8.0, "y": 2.0},
            ],
            "hyperedges": bad_input["hyperedges"],
        }
        lay_ws, rep_ws = run_coopt_v2(
            bad_input,
            bad_input,
            cfg,
            backend="native",
            warm_start_candidates=[("L1_clean", clean_warm)],
        )
        self.assertEqual(rep_ws["overlaps"]["shared_0"], 0)
        self.assertEqual(rep_ws["metrics_3d"]["K"], 1)
        self.assertEqual(rep_ws["verification"]["same_layer_overlap_violations"], 0)
        assert_preserved(bad_input, _strip_layer_fields(lay_ws))

    def test_verify_same_layer_zero_overlaps_tiny_scale_and_pinched_quad(self) -> None:
        # 1. Tiny-scale (1e-5 x 1e-5) overlapping squares on same layer must NOT pass due to fixed 1e-9 tolerance
        tiny_same = {
            "nodes": [
                {"id": 0, "x": 0.0, "y": 0.0},
                {"id": 1, "x": 1e-5, "y": 0.0},
                {"id": 2, "x": 1e-5, "y": 1e-5},
                {"id": 3, "x": 0.0, "y": 1e-5},
                {"id": 4, "x": 0.0, "y": 0.0},
                {"id": 5, "x": 1e-5, "y": 0.0},
                {"id": 6, "x": 1e-5, "y": 1e-5},
                {"id": 7, "x": 0.0, "y": 1e-5},
            ],
            "hyperedges": [
                {"id": "e0", "nodes": [0, 1, 2, 3], "layer": 0},
                {"id": "e1", "nodes": [4, 5, 6, 7], "layer": 0},
            ],
        }
        ver_tiny = verify_same_layer_zero_overlaps(tiny_same)
        self.assertEqual(ver_tiny["invalid_faces"], 0)
        self.assertEqual(ver_tiny["degenerate_faces"], 0)
        self.assertEqual(ver_tiny["same_layer_overlap_violations"], 1)

        # Different layers on 1e-5 scale -> 0 violations
        tiny_diff = {
            "nodes": tiny_same["nodes"],
            "hyperedges": [
                {"id": "e0", "nodes": [0, 1, 2, 3], "layer": 0},
                {"id": "e1", "nodes": [4, 5, 6, 7], "layer": 1},
            ],
        }
        ver_tiny_ok = verify_same_layer_zero_overlaps(tiny_diff)
        self.assertEqual(ver_tiny_ok["same_layer_overlap_violations"], 0)

        # 2. Adjacent coincident vertex pinched quad [(0,0),(1,0),(1,1),(0,0)] must be rejected
        pinched = {
            "nodes": [
                {"id": 0, "x": 0.0, "y": 0.0},
                {"id": 1, "x": 1.0, "y": 0.0},
                {"id": 2, "x": 1.0, "y": 1.0},
                {"id": 3, "x": 0.0, "y": 0.0},
            ],
            "hyperedges": [{"id": "pinched_q", "nodes": [0, 1, 2, 3], "layer": 0}],
        }
        ver_pinch = verify_same_layer_zero_overlaps(pinched)
        self.assertEqual(ver_pinch["pinched_faces"], 1)
        self.assertEqual(ver_pinch["degenerate_faces"], 1)
        self.assertEqual(ver_pinch["invalid_faces"], 1)
        self.assertEqual(ver_pinch["non_crossing_faces"], 0)

        # 3. Empty input guard
        empty_layout = {"nodes": [], "hyperedges": []}
        ver_empty = verify_same_layer_zero_overlaps(empty_layout)
        self.assertTrue(ver_empty["empty_input"])
        self.assertEqual(ver_empty["face_count"], 0)
        self.assertEqual(ver_empty["invalid_faces"], 0)
        self.assertEqual(ver_empty["same_layer_overlap_violations"], 0)

        cfg_empty = CooptV2Config(level_id="empty", mu=0.0, free_init=True)
        lay_e, rep_e = run_coopt_v2(empty_layout, empty_layout, cfg_empty, backend="native")
        self.assertEqual(lay_e["nodes"], [])
        self.assertTrue(rep_e["verification"]["empty_input"])

    def test_small_span_standalone_zero_same_layer_violations(self) -> None:
        # Tiny-scale (1e-5) overlapping squares must produce 0 violations standalone in coopt_v2
        s = 1e-5
        tiny = {
            "nodes": [
                {"id": 0, "x": 0.0, "y": 0.0},
                {"id": 1, "x": s, "y": 0.0},
                {"id": 2, "x": s, "y": s},
                {"id": 3, "x": 0.0, "y": s},
                {"id": 4, "x": 0.2 * s, "y": 0.2 * s},
                {"id": 5, "x": 1.2 * s, "y": 0.2 * s},
                {"id": 6, "x": 1.2 * s, "y": 1.2 * s},
                {"id": 7, "x": 0.2 * s, "y": 1.2 * s},
            ],
            "hyperedges": [
                {"id": "e0", "nodes": [0, 1, 2, 3]},
                {"id": "e1", "nodes": [4, 5, 6, 7]},
            ],
        }
        cfg = CooptV2Config(
            level_id="tiny_standalone",
            mu=16.0,
            free_init=False,
            outer_cycles=1,
            inner_steps=5,
            max_disp_frac=0.01,
            inter_z_budget=0.3,
            inter_z_iters=200,
            final_z_budget=0.4,
            final_z_iters=300,
        )
        layout, report = run_coopt_v2(tiny, tiny, cfg, backend="native")
        assert_preserved(tiny, _strip_layer_fields(layout))
        ver = verify_same_layer_zero_overlaps(layout)
        self.assertEqual(ver["same_layer_overlap_violations"], 0)
        self.assertEqual(ver["invalid_faces"], 0)
        self.assertEqual(ver["degenerate_faces"], 0)
        self.assertEqual(ver["pinched_faces"], 0)
        self.assertEqual(report["verification"]["same_layer_overlap_violations"], 0)

    def test_dblp_tpami_2020_fast_solve_quality_and_zero_violations(self) -> None:
        from dataclasses import asdict
        from experiments.free_xy_coopt_01.coopt_v2 import get_preset

        path = REPO_ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami_2020.json"
        if not path.is_file():
            self.skipTest("dblp_tpami_2020.json not present")
        raw = json.loads(path.read_text(encoding="utf-8-sig"))
        clean = {
            "nodes": [dict(n) for n in raw["nodes"]],
            "hyperedges": [{k: v for k, v in e.items() if k != "layer"} for e in raw["hyperedges"]],
        }
        base = get_preset("mode_b_free_25d")
        cfg = CooptV2Config(
            **{
                **asdict(base),
                "seed": 0,
                "backend": "native",
                "final_z_budget": 2.0,
                "final_z_iters": 5000,
            }
        )
        layout, report = run_coopt_v2(clean, clean, cfg, backend="native", unified_eval="fast")
        assert_preserved(clean, _strip_layer_fields(layout))

        ver = report["verification"]
        self.assertEqual(ver["same_layer_overlap_violations"], 0)
        self.assertEqual(ver["invalid_faces"], 0)
        self.assertEqual(ver["degenerate_faces"], 0)
        self.assertEqual(ver["pinched_faces"], 0)
        self.assertEqual(_independent_strtree_check(layout), (0, 0))

        m3 = report["metrics_3d"]
        m2 = report["metrics_2d"]
        ov = report["overlaps"]
        tm = report["timing"]
        self.assertLessEqual(tm["solve_seconds"], 5.5, f"dblp_tpami_2020 solve_s={tm['solve_seconds']:.3f}s")
        self.assertLessEqual(m3["K"], 20)
        self.assertLessEqual(m3["B_pillar_length"], 2800.0)
        self.assertLessEqual(m3["P_penetration_inclusive"], 200)
        self.assertLessEqual(ov["shared_0"], 2600)
        self.assertLessEqual(m3["proj4_core_q5_95_mean_fp"], 3000.0)
        self.assertLessEqual(m2["false_inclusion_covers"], 1800)


if __name__ == "__main__":
    unittest.main()
