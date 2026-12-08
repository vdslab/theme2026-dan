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
    run_coopt_v2,
    verify_same_layer_zero_overlaps,
)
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


if __name__ == "__main__":
    unittest.main()
