#!/usr/bin/env python3
"""Unit tests for Phase 1A (WYSIWYG scale, CVR_80, MVAR_w5, Mental Map) and
Phase 1B (Z-Driven Bounded XY Relaxation + controlled Blind-XY-Sep)."""

from __future__ import annotations

import copy
import math
import unittest

import numpy as np

from experiments.clique_core_shell import (
    CliqueCoreShellConfig,
    build_canopy_table,
    clique_core_shell_layering,
)
from experiments.visnotes_visibility import (
    canonical_z_step,
    evaluate_mental_map,
    evaluate_visibility,
    evaluate_z_slice_window_visibility,
)
from experiments.visnotes_z_driven_xy import (
    BoundedXYWorkspace,
    ZDrivenXYConfig,
    extract_bounded_near_max_cliques,
    run_canopy_slide,
    run_clique_breaker,
    run_piercing_pushout,
    solve_blind_xy_sep,
    solve_z_driven_bounded_xy,
)
from solve_layers_compact import Config, Objective, build_canopy_tables, extract_overlaps_strtree, solve
from solve_layers_tree import prepare_problem


def _rect_nodes(prefix: str, x0: float, y0: float, x1: float, y1: float) -> tuple[list[dict], list[str]]:
    ids = [f"{prefix}_0", f"{prefix}_1", f"{prefix}_2", f"{prefix}_3"]
    pts = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
    return [{"id": nid, "x": float(x), "y": float(y)} for nid, (x, y) in zip(ids, pts)], ids


def _make_corner_clique_4() -> dict:
    """4 non-sharing squares overlapping slightly around (5, 5) => K=omega=4, breakable with small tau."""
    nodes: list[dict] = []
    edges: list[dict] = []
    # Anchor frame corners so S_ref = 10.0 cleanly.
    rects = [
        ("e0", 0.0, 0.0, 5.15, 5.15),
        ("e1", 4.85, 0.0, 10.0, 5.15),
        ("e2", 0.0, 4.85, 5.15, 10.0),
        ("e3", 4.85, 4.85, 10.0, 10.0),
    ]
    for eid, x0, y0, x1, y1 in rects:
        rn, rids = _rect_nodes(eid, x0, y0, x1, y1)
        nodes.extend(rn)
        edges.append({"id": eid, "nodes": rids})
    return {"nodes": nodes, "hyperedges": edges}


def _make_piercing_case() -> dict:
    """Shared vertex v_hub spans layers 0 and 2 while lying just inside non-member face f_mid on layer 1."""
    # Frame size S_ref = 10.0.
    nodes = [
        # f_mid (layer 1): [2.0, 8.0] x [2.0, 8.0]
        {"id": "m0", "x": 2.0, "y": 2.0},
        {"id": "m1", "x": 8.0, "y": 2.0},
        {"id": "m2", "x": 8.0, "y": 8.0},
        {"id": "m3", "x": 2.0, "y": 8.0},
        # Shared hub vertex v_hub just inside left edge of f_mid (x=2.12, d_in=0.12 = 0.012 * S_ref).
        {"id": "v_hub", "x": 2.12, "y": 5.0},
        # e_low (layer 0): triangle to the left sharing v_hub, overlapping f_mid slightly so distinct layers.
        {"id": "l1", "x": 0.0, "y": 3.5},
        {"id": "l2", "x": 0.0, "y": 6.5},
        # e_high (layer 2): triangle sharing v_hub, overlapping both e_low and f_mid.
        {"id": "h1", "x": 0.2, "y": 4.0},
        {"id": "h2", "x": 0.2, "y": 7.0},
        # Frame corner to fix S_ref = 10.0
        {"id": "pad", "x": 10.0, "y": 10.0},
        {"id": "pad2", "x": 0.0, "y": 0.0},
    ]
    edges = [
        {"id": "e_low", "nodes": ["l1", "v_hub", "l2"], "layer": 0},
        {"id": "f_mid", "nodes": ["m0", "m1", "m2", "m3"], "layer": 1},
        {"id": "e_high", "nodes": ["h1", "v_hub", "h2"], "layer": 2},
    ]
    return {"nodes": nodes, "hyperedges": edges}


class TestPhase1AWYSIWYGAndMetrics(unittest.TestCase):
    def test_canonical_z_step_matches_viewer_closed_form(self) -> None:
        # Matches viewer_visnotes.js adaptiveLayerStep(K_ref - 1) across all regimes.
        expected = {
            0: 0.030,
            1: 0.030,
            2: 0.055,
            3: 0.055,
            10: 0.48 / 9.0,
            16: 0.48 / 15.0,
            17: 0.032,
            34: 0.75 / 33.0,
            46: 0.75 / 45.0,
            85: 0.016,
        }
        for k_ref, exp in expected.items():
            self.assertAlmostEqual(canonical_z_step(k_ref), exp, places=12)

    def test_custom_z_step_ratio_propagation_solver_and_ccs(self) -> None:
        data = _make_corner_clique_4()
        overlaps = extract_overlaps_strtree(data)
        prob = prepare_problem(data, reg=1e-5, overlaps=overlaps)
        z_step = canonical_z_step(4)
        cfg = Config(
            method="anneal",
            objective="hybrid",
            alpha=0.25,
            gamma=0.25,
            canopy_weight=4.0,
            canopy_mu=0.5,
            canopy_eta=1.0,
            z_step_ratio=z_step,
            guided_prob=0.5,
            max_iterations=200,
            seed=0,
            layer_cap=4,
        )
        obj = Objective(prob, cfg, canopy_cap=4)
        ctbl = build_canopy_table(prob, 4, mu=0.5, eta=1.0, z_step_ratio=z_step)
        self.assertEqual(len(obj.canopy_a), len(ctbl.pair_a))
        if len(obj.canopy_a):
            np.testing.assert_allclose(obj.canopy_table, ctbl.area_table, atol=1e-9, rtol=1e-7)

        # Native vs Python backend consistency under custom z_step_ratio.
        out_py, rep_py = solve(data, cfg, backend="python")
        out_nat, rep_nat = solve(data, cfg, backend="auto")
        self.assertEqual(rep_py["metrics"]["overlap_violation_count"], 0)
        self.assertEqual(rep_nat["metrics"]["overlap_violation_count"], 0)
        self.assertAlmostEqual(rep_py["optimized_value"], rep_nat["optimized_value"], places=6)

    def test_cvr80_distinguishes_fragmented_vs_clean_visibility(self) -> None:
        # Lower square [0, 10] x [0, 10] on layer 0.
        # Case A (fragmented): thin upper strip across the middle cuts visible area into 2 pieces (~90% visible).
        # Case B (clean): same-area upper strip shifted to one edge leaves 1 single visible piece (~90% visible).
        n_low, id_low = _rect_nodes("low", 0.0, 0.0, 10.0, 10.0)
        n_mid, id_mid = _rect_nodes("mid", 4.5, -1.0, 5.5, 11.0)
        n_edge, id_edge = _rect_nodes("edge", -1.0, -1.0, 1.0, 11.0)

        data_frag = {
            "nodes": n_low + n_mid,
            "hyperedges": [
                {"id": "low", "nodes": id_low, "layer": 0},
                {"id": "up", "nodes": id_mid, "layer": 1},
            ],
        }
        data_clean = {
            "nodes": n_low + n_edge,
            "hyperedges": [
                {"id": "low", "nodes": id_low, "layer": 0},
                {"id": "up", "nodes": id_edge, "layer": 1},
            ],
        }
        # Tiny z_step so strip projects cleanly across middle / edge.
        vis_frag = evaluate_visibility(data_frag, z_step_ratio=0.001, clean_threshold=0.80, include_per_face=True)
        vis_clean = evaluate_visibility(data_clean, z_step_ratio=0.001, clean_threshold=0.80, include_per_face=True)

        # Lower face has ~90% visibility in both cases, yet is fragmented in Case A and 1-piece in Case B.
        self.assertGreater(vis_frag["per_face_visibility_mean"][0], 0.85)
        self.assertGreater(vis_clean["per_face_visibility_mean"][0], 0.85)
        self.assertLess(vis_frag["per_face_clean_mean"][0], 0.01)
        self.assertGreater(vis_clean["per_face_clean_mean"][0], 0.99)
        self.assertLess(vis_frag["cvr80"], vis_clean["cvr80"])

    def test_z_slice_window_visibility_consistency_and_high_stack(self) -> None:
        # 8 identical stacked squares (K=8 > window_size=5).
        nodes: list[dict] = []
        edges: list[dict] = []
        for k in range(8):
            rn, rids = _rect_nodes(f"s{k}", 0.0, 0.0, 1.0, 1.0)
            nodes.extend(rn)
            edges.append({"id": f"e{k}", "nodes": rids, "layer": k})
        data = {"nodes": nodes, "hyperedges": edges}

        # When window_size >= K, single window equals full visibility.
        full_vis = evaluate_visibility(data, z_step_ratio=0.03)
        w8 = evaluate_z_slice_window_visibility(data, window_size=8, z_step_ratio=0.03)
        self.assertEqual(w8["window_count"], 1)
        self.assertAlmostEqual(w8["mvar_w"], full_vis["mvar"], places=10)

        # When window_size = 5 < K = 8, local window visibility is strictly higher than full stack.
        w5 = evaluate_z_slice_window_visibility(data, window_size=5, z_step_ratio=0.03)
        self.assertEqual(w5["window_count"], 4)
        self.assertGreater(w5["mvar_w"], full_vis["mvar"])

    def test_mental_map_guards_detect_violations(self) -> None:
        ref = _make_corner_clique_4()
        mm_id = evaluate_mental_map(ref, ref, tau_limit=0.05)
        self.assertTrue(mm_id["all_guards_passed"])
        self.assertEqual(mm_id["max_disp_norm"], 0.0)
        self.assertAlmostEqual(mm_id["knn_preservation"], 1.0, places=12)

        # Exceed tau limit.
        far = copy.deepcopy(ref)
        far["nodes"][0]["x"] -= 2.0  # 0.2 * S_ref > 0.05
        mm_far = evaluate_mental_map(ref, far, tau_limit=0.05)
        self.assertFalse(mm_far["tau_satisfied"])
        self.assertFalse(mm_far["all_guards_passed"])

        # Induce self-intersection (bowtie) by swapping two adjacent vertices' positions.
        bowtie = copy.deepcopy(ref)
        bowtie["nodes"][1]["x"], bowtie["nodes"][2]["x"] = bowtie["nodes"][2]["x"], bowtie["nodes"][1]["x"]
        bowtie["nodes"][1]["y"], bowtie["nodes"][2]["y"] = bowtie["nodes"][2]["y"], bowtie["nodes"][1]["y"]
        mm_bow = evaluate_mental_map(ref, bowtie, tau_limit=1.0)
        self.assertGreater(mm_bow["self_intersection_count"], 0)
        self.assertFalse(mm_bow["all_guards_passed"])


class TestPhase1BZDrivenBoundedXY(unittest.TestCase):
    def test_tau_zero_subsumes_fixed_xy_strictly(self) -> None:
        data = _make_corner_clique_4()
        cfg = ZDrivenXYConfig(tau=0.0, t_alt=2, z_budget_mid=100, z_budget_final=200, seed=0)
        layout, report = solve_z_driven_bounded_xy(data, cfg)
        self.assertTrue(report["verified"])
        self.assertEqual(report["mental_map"]["max_disp_norm"], 0.0)
        self.assertEqual(report["mental_map"]["moved_node_count"], 0)
        self.assertEqual(report["adaptive"]["overlap_violation_count"], 0)
        self.assertEqual(len(report["rounds"]), 1)

    def test_clique_breaker_compresses_synthetic_w0_clique(self) -> None:
        data = _make_corner_clique_4()
        cfg = ZDrivenXYConfig(
            tau=0.06,
            t_alt=2,
            z_budget_mid=200,
            z_budget_final=400,
            enable_clique_breaker=True,
            enable_piercing_pushout=False,
            enable_canopy_slide=False,
            seed=0,
        )
        layout, report = solve_z_driven_bounded_xy(data, cfg)
        self.assertTrue(report["verified"])
        self.assertEqual(report["adaptive"]["overlap_violation_count"], 0)
        self.assertTrue(report["mental_map"]["all_guards_passed"])
        self.assertLessEqual(report["mental_map"]["max_disp_norm"], cfg.tau + 1e-9)
        # Initial K=omega=4 should be strictly compressed once corner overlaps are broken.
        self.assertEqual(report["initial_omega"], 4)
        self.assertLess(report["adaptive"]["used_layer_count"], 4)
        self.assertLess(report["omega"], 4)

    def test_piercing_pushout_eliminates_active_piercing(self) -> None:
        data = _make_piercing_case()
        cfg = ZDrivenXYConfig(tau=0.05, t_alt=1, seed=0)
        ws = BoundedXYWorkspace(data, cfg)
        layers = np.array([0, 1, 2], dtype=np.int64)
        before_vis = evaluate_visibility(data, layers=layers, z_step_ratio=0.05)
        self.assertGreater(before_vis["penetration_count"], 0)

        stats = run_piercing_pushout(ws, layers, delta_vis=0.05)
        self.assertGreater(stats["eliminated"], 0)
        after_data = ws.export_data(layers)
        after_vis = evaluate_visibility(after_data, layers=layers, z_step_ratio=0.05)
        self.assertEqual(after_vis["penetration_count"], 0)
        mm = evaluate_mental_map(data, after_data, tau_limit=cfg.tau)
        self.assertTrue(mm["all_guards_passed"])

    def test_canopy_slide_exposes_occluded_lower_face(self) -> None:
        # Upper large square [2, 8] x [2, 8] (layer 1), lower small square [2.1, 3.3] x [4.4, 5.6] (layer 0),
        # plus anchor corners to fix S_ref=10.0. Sliding lower square left exposes it from under canopy.
        n_up, id_up = _rect_nodes("up", 2.0, 2.0, 8.0, 8.0)
        n_lo, id_lo = _rect_nodes("lo", 2.1, 4.4, 3.3, 5.6)
        anchors = [{"id": "a0", "x": 0.0, "y": 0.0}, {"id": "a1", "x": 10.0, "y": 10.0}]
        data = {
            "nodes": n_up + n_lo + anchors,
            "hyperedges": [
                {"id": "lo", "nodes": id_lo, "layer": 0},
                {"id": "up", "nodes": id_up, "layer": 1},
            ],
        }
        cfg = ZDrivenXYConfig(tau=0.10, w_bar=0.5, seed=0)
        ws = BoundedXYWorkspace(data, cfg)
        layers = np.array([0, 1], dtype=np.int64)
        before_vis = evaluate_visibility(data, layers=layers, z_step_ratio=0.03)
        stats = run_canopy_slide(ws, layers, delta_vis=0.03)
        self.assertGreater(stats["accepted_moves"], 0)
        after_data = ws.export_data(layers)
        after_vis = evaluate_visibility(after_data, layers=layers, z_step_ratio=0.03)
        self.assertGreater(after_vis["mvar"], before_vis["mvar"])
        mm = evaluate_mental_map(data, after_data, tau_limit=cfg.tau)
        self.assertTrue(mm["all_guards_passed"])

    def test_initial_nonsimple_bowtie_face_is_safely_frozen_without_blocking_valid_faces(self) -> None:
        data = _make_corner_clique_4()
        # Add an initially self-intersecting bowtie polygon far away.
        bowtie_nodes = [
            {"id": "bw0", "x": 12.0, "y": 0.0},
            {"id": "bw1", "x": 14.0, "y": 2.0},
            {"id": "bw2", "x": 14.0, "y": 0.0},
            {"id": "bw3", "x": 12.0, "y": 2.0},
        ]
        data["nodes"].extend(bowtie_nodes)
        data["hyperedges"].append({"id": "bowtie", "nodes": ["bw0", "bw1", "bw2", "bw3"]})

        cfg = ZDrivenXYConfig(tau=0.08, t_alt=2, z_budget_mid=150, z_budget_final=250, seed=0)
        ws = BoundedXYWorkspace(data, cfg)
        self.assertEqual(len(ws.frozen_nodes), 4)
        layout, report = solve_z_driven_bounded_xy(data, cfg)
        self.assertTrue(report["verified"])
        self.assertEqual(report["mental_map"]["initial_invalid_or_degenerate_face_count"], 1)
        self.assertEqual(report["mental_map"]["self_intersection_count"], 0)
        # Valid corner clique should still be compressed even though bowtie existed.
        self.assertLess(report["adaptive"]["used_layer_count"], 4)

    def test_empty_and_no_overlap_edge_cases(self) -> None:
        n0, id0 = _rect_nodes("a", 0.0, 0.0, 2.0, 2.0)
        n1, id1 = _rect_nodes("b", 5.0, 0.0, 7.0, 2.0)
        data_disjoint = {
            "nodes": n0 + n1,
            "hyperedges": [
                {"id": "a", "nodes": id0},
                {"id": "b", "nodes": id1},
            ],
        }
        cfg = ZDrivenXYConfig(tau=0.05, t_alt=2, z_budget_mid=50, z_budget_final=50, seed=0)
        layout, report = solve_z_driven_bounded_xy(data_disjoint, cfg)
        self.assertTrue(report["verified"])
        self.assertEqual(report["adaptive"]["used_layer_count"], 1)
        self.assertEqual(report["mental_map"]["moved_node_count"], 0)

    def test_blind_xy_sep_controlled_baseline_respects_all_guards(self) -> None:
        data = _make_corner_clique_4()
        cfg = ZDrivenXYConfig(
            tau=0.06, t_alt=1, z_budget_mid=150, z_budget_final=250,
            blind_iterations=40, blind_rounds=1, seed=0,
        )
        layout, report = solve_blind_xy_sep(data, cfg)
        self.assertTrue(report["verified"])
        self.assertEqual(report["method"], "blind_xy_sep")
        self.assertEqual(report["adaptive"]["overlap_violation_count"], 0)
        self.assertTrue(report["mental_map"]["all_guards_passed"])
        self.assertLessEqual(report["mental_map"]["max_disp_norm"], cfg.tau + 1e-9)

    def test_bounded_near_max_clique_extraction_respects_cap(self) -> None:
        data = _make_corner_clique_4()
        overlaps = extract_overlaps_strtree(data)
        prob = prepare_problem(data, reg=1e-5, overlaps=overlaps)
        omega, cliques = extract_bounded_near_max_cliques(prob, max_cliques=16, slack=1, seed=0)
        self.assertEqual(omega, 4)
        self.assertGreaterEqual(len(cliques), 1)
        self.assertLessEqual(len(cliques), 16)
        self.assertEqual(len(cliques[0]), 4)


if __name__ == "__main__":
    unittest.main()
