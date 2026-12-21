#!/usr/bin/env python3
"""Unit tests for Phase 1A (WYSIWYG scale, CVR_80, MVAR_w5, Mental Map) and
Phase 1B (Z-Driven Bounded XY Relaxation + controlled Blind-XY-Sep)."""

from __future__ import annotations

import copy
import math
import unittest
from unittest import mock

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
    _passes_guarded_monotonic_gate,
    attach_initial_nodes_to_layout,
    build_tau_schedule,
    extract_bounded_near_max_cliques,
    run_canopy_slide,
    run_clique_breaker,
    run_piercing_pushout,
    run_staged_tau_sweep,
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
        self.assertIn("cpp", report["blind_backend"])
        self.assertEqual(report["adaptive"]["overlap_violation_count"], 0)
        self.assertTrue(report["mental_map"]["all_guards_passed"])
        self.assertLessEqual(report["mental_map"]["max_disp_norm"], cfg.tau + 1e-9)

    def test_no_budget_cherry_picking_when_xy_rejected(self) -> None:
        # With all XY operators disabled, tau>0 must produce the exact same result as tau=0
        # even when z_budget_mid < z_budget_final.
        data = _make_corner_clique_4()
        cfg0 = ZDrivenXYConfig(tau=0.0, t_alt=2, z_budget_mid=50, z_budget_final=200, seed=0)
        cfg1 = ZDrivenXYConfig(
            tau=0.05,
            t_alt=2,
            z_budget_mid=50,
            z_budget_final=200,
            enable_clique_breaker=False,
            enable_piercing_pushout=False,
            enable_canopy_slide=False,
            seed=0,
        )
        lay0, rep0 = solve_z_driven_bounded_xy(data, cfg0)
        lay1, rep1 = solve_z_driven_bounded_xy(data, cfg1)
        self.assertEqual(rep1["mental_map"]["max_disp_norm"], 0.0)
        self.assertAlmostEqual(rep0["adaptive"]["mvar"], rep1["adaptive"]["mvar"], places=12)
        self.assertAlmostEqual(rep0["adaptive"]["b_phys"], rep1["adaptive"]["b_phys"], places=12)
        self.assertEqual(
            [e["layer"] for e in lay0["hyperedges"]],
            [e["layer"] for e in lay1["hyperedges"]],
        )

    def test_bidirectional_min_distance_guard_matches_audit(self) -> None:
        # Node u has ref_dmin=0.3; v1 & v2 are coincident (ref_dmin=0.0).
        # After u moves slightly, moving v1 right onto u must be rejected by min_distance.
        data = {
            "nodes": [
                {"id": "u", "x": 5.0, "y": 5.0},
                {"id": "v1", "x": 5.3, "y": 5.0},
                {"id": "v2", "x": 5.3, "y": 5.0},
                {"id": "p0", "x": 0.0, "y": 0.0},
                {"id": "p1", "x": 10.0, "y": 0.0},
                {"id": "p2", "x": 10.0, "y": 10.0},
            ],
            "hyperedges": [{"id": "f0", "nodes": ["p0", "p1", "p2"]}],
        }
        ws = BoundedXYWorkspace(data, ZDrivenXYConfig(tau=0.10))
        ws.commit_move({0: np.array([4.9, 5.0])}, {})
        ok, reason, _, _, _, _ = ws._validate_and_score_move({1: np.array([4.91, 5.0])})
        self.assertFalse(ok)
        self.assertEqual(reason, "min_distance")

    def test_cumulative_paradox_guard_blocks_multi_round_mvar_drift(self) -> None:
        cfg = ZDrivenXYConfig(eps_mvar=0.005, max_bphys_increase_ratio=0.05)
        base = {"used_layer_count": 34, "mvar": 0.620, "sop50": 40, "b_phys": 360.0, "penetration_count": 0, "overlap_violation_count": 0}
        r1 = {"used_layer_count": 32, "mvar": 0.616, "sop50": 40, "b_phys": 360.0, "penetration_count": 0, "overlap_violation_count": 0}
        r2 = {"used_layer_count": 30, "mvar": 0.612, "sop50": 40, "b_phys": 360.0, "penetration_count": 0, "overlap_violation_count": 0}
        ok1, _ = _passes_guarded_monotonic_gate(base, r1, cfg, baseline_vis=base)
        ok2, reason2 = _passes_guarded_monotonic_gate(r1, r2, cfg, baseline_vis=base)
        self.assertTrue(ok1)
        self.assertFalse(ok2)
        self.assertEqual(reason2, "layer_reduction_blocked_by_guard")

    def test_mental_map_catches_moved_frozen_invalid_face_and_preserves_knn_order(self) -> None:
        ref = _make_corner_clique_4()
        ref["nodes"].extend([
            {"id": "bw0", "x": 12.0, "y": 0.0},
            {"id": "bw1", "x": 14.0, "y": 2.0},
            {"id": "bw2", "x": 14.0, "y": 0.0},
            {"id": "bw3", "x": 12.0, "y": 2.0},
        ])
        ref["hyperedges"].append({"id": "bw", "nodes": ["bw0", "bw1", "bw2", "bw3"]})
        moved = copy.deepcopy(ref)
        moved["nodes"][-1]["x"] += 0.2
        mm = evaluate_mental_map(ref, moved, tau_limit=0.10)
        self.assertEqual(mm["frozen_invalid_face_moved_count"], 1)
        self.assertFalse(mm["all_guards_passed"])

        # Coincident vertices k-NN preservation: moving unrelated far vertex must not alter k-NN of coincident cluster.
        knn_ref = {
            "nodes": [
                {"id": "far0", "x": 100.0, "y": 0.0},
                {"id": "far1", "x": 110.0, "y": 0.0},
                {"id": "c0", "x": 0.0, "y": 0.0},
                {"id": "c1", "x": 0.0, "y": 0.0},
                {"id": "c2", "x": 0.0, "y": 0.0},
            ],
            "hyperedges": [],
        }
        knn_cur = copy.deepcopy(knn_ref)
        knn_cur["nodes"][0]["x"] = 120.0  # swap order of far0 and far1 only
        mm_knn = evaluate_mental_map(knn_ref, knn_cur, k_nn=2)
        # For c0,c1,c2 (3 of 5 nodes), their exact 2-NN are the other two coincident points (unchanged = 1.0 each).
        # For far0, far1, each has 2-NN among {far_other, one of c}; overall knn_preservation must be >= 0.8.
        self.assertGreaterEqual(mm_knn["knn_preservation"], 0.8)

    def test_incremental_overlap_cache_matches_uncached_energy(self) -> None:
        data = _make_corner_clique_4()
        ws = BoundedXYWorkspace(data, ZDrivenXYConfig(tau=0.06))
        prop = {i: ws.cur_xy[i] + np.array([-0.25, -0.25]) for i in range(4)}
        res_cold = ws._validate_and_score_move(prop, target_clq_pairs=((0, 1), (0, 2), (0, 3)))
        res_warm = ws._validate_and_score_move(prop, target_clq_pairs=((0, 1), (0, 2), (0, 3)))
        self.assertEqual(res_cold[0], res_warm[0])
        self.assertAlmostEqual(res_cold[2], res_warm[2], places=12)

    def test_bounded_near_max_clique_extraction_respects_cap(self) -> None:
        data = _make_corner_clique_4()
        overlaps = extract_overlaps_strtree(data)
        prob = prepare_problem(data, reg=1e-5, overlaps=overlaps)
        omega, cliques = extract_bounded_near_max_cliques(prob, max_cliques=16, slack=1, seed=0)
        self.assertEqual(omega, 4)
        self.assertGreaterEqual(len(cliques), 1)
        self.assertLessEqual(len(cliques), 16)
        self.assertEqual(len(cliques[0]), 4)


def _make_staged_two_depth_clique() -> dict:
    """4-clique with shallow (e0,e1) overlap (breakable at tau=0.02) and deep (e2,e3) overlap (needs tau>=0.06)."""
    nodes: list[dict] = []
    edges: list[dict] = []
    # S_ref = 10.0.
    # e0-e1 overlap x in [4.92, 5.08] (width 0.16 => breakable at tau=0.02, radius 0.20).
    # e2-e3 overlap x in [4.70, 5.30] (width 0.60 => NOT breakable at tau=0.02, breakable at tau=0.06).
    rects = [
        ("e0", 0.0, 0.0, 5.08, 5.08),
        ("e1", 4.92, 0.0, 10.0, 5.08),
        ("e2", 0.0, 4.70, 5.30, 10.0),
        ("e3", 4.70, 4.70, 10.0, 10.0),
    ]
    for eid, x0, y0, x1, y1 in rects:
        rn, rids = _rect_nodes(eid, x0, y0, x1, y1)
        nodes.extend(rn)
        edges.append({"id": eid, "nodes": rids})
    return {"nodes": nodes, "hyperedges": edges}


class TestPhase2StagedTauAndAblation(unittest.TestCase):
    def test_build_tau_schedule_and_validation(self) -> None:
        self.assertEqual(build_tau_schedule(0.0), ())
        self.assertEqual(build_tau_schedule(0.02), (0.02,))
        self.assertEqual(build_tau_schedule(0.04), (0.02, 0.04))
        self.assertEqual(build_tau_schedule(0.05), (0.02, 0.04, 0.05))
        self.assertEqual(build_tau_schedule(0.06), (0.02, 0.04, 0.06))
        self.assertEqual(build_tau_schedule(0.08), (0.02, 0.04, 0.06, 0.08))
        self.assertEqual(build_tau_schedule(0.10), (0.02, 0.04, 0.06, 0.10))
        with self.assertRaises(ValueError):
            build_tau_schedule(-0.01)

        data = _make_corner_clique_4()
        cfg = ZDrivenXYConfig(tau=0.05, t_alt=1, z_budget_mid=50, z_budget_final=50, seed=0)
        with self.assertRaises(ValueError):
            solve_z_driven_bounded_xy(data, cfg, tau_schedule=(0.04, 0.02))
        with self.assertRaises(ValueError):
            solve_z_driven_bounded_xy(data, cfg, tau_schedule=(0.02, 0.08))

    def test_staged_tau_warm_start_preserves_smaller_tau_solution_on_rejection(self) -> None:
        # Stage 1 (tau=0.02) breaks shallow overlap -> K=4 -> <4; Stage 2 (tau=0.06) proposes
        # new moves on remaining deep overlaps, but Paradox Guard rejects Stage 2 candidates.
        # Solver must preserve Stage 1's accepted solution (NOT roll back to FixedXY).
        data = _make_staged_two_depth_clique()
        cfg = ZDrivenXYConfig(
            tau=0.06,
            t_alt=1,
            z_budget_mid=150,
            z_budget_final=250,
            enable_clique_breaker=True,
            enable_piercing_pushout=False,
            enable_canopy_slide=False,
            seed=0,
        )
        _, rep_small = solve_z_driven_bounded_xy(
            data,
            ZDrivenXYConfig(
                tau=0.02,
                t_alt=1,
                z_budget_mid=150,
                z_budget_final=250,
                enable_clique_breaker=True,
                enable_piercing_pushout=False,
                enable_canopy_slide=False,
                seed=0,
            ),
            tau_schedule=(0.02,),
        )
        self.assertLess(rep_small["adaptive"]["used_layer_count"], 4)

        orig_gate = _passes_guarded_monotonic_gate
        orig_set_tau = BoundedXYWorkspace.set_tau
        active_stage_tau = [0.0]
        stage2_rejects = 0

        def _track_set_tau(ws_self, st):
            active_stage_tau[0] = float(st)
            return orig_set_tau(ws_self, st)

        def _reject_stage2(cur_vis, cand_vis, c, *, baseline_vis=None):
            nonlocal stage2_rejects
            if active_stage_tau[0] >= 0.05:
                stage2_rejects += 1
                return False, "layer_reduction_blocked_by_guard"
            return orig_gate(cur_vis, cand_vis, c, baseline_vis=baseline_vis)

        with (
            mock.patch.object(BoundedXYWorkspace, "set_tau", autospec=True, side_effect=_track_set_tau),
            mock.patch("experiments.visnotes_z_driven_xy._passes_guarded_monotonic_gate", side_effect=_reject_stage2),
        ):
            layout, rep = solve_z_driven_bounded_xy(data, cfg, tau_schedule=(0.02, 0.06))

        self.assertGreaterEqual(stage2_rejects, 1)
        self.assertTrue(rep["verified"])
        self.assertTrue(rep["mental_map"]["all_guards_passed"])
        self.assertEqual(rep["tau_schedule"], [0.02, 0.06])
        self.assertAlmostEqual(rep["active_source_tau"], 0.02, places=12)
        self.assertEqual(rep["adaptive"]["used_layer_count"], rep_small["adaptive"]["used_layer_count"])
        self.assertLess(rep["adaptive"]["used_layer_count"], 4)
        self.assertLessEqual(rep["mental_map"]["max_disp_norm"], 0.02 + 1e-9)
        self.assertEqual(len(rep["stages"]), 3)  # stage 0 (0.0), stage 1 (0.02), stage 2 (0.06)
        self.assertTrue(rep["stages"][1]["accepted_in_stage"])
        self.assertFalse(rep["stages"][2]["accepted_in_stage"])
        self.assertAlmostEqual(rep["stages"][2]["active_source_tau"], 0.02, places=12)
        self.assertEqual(rep["stages"][2]["used_layers"], rep["stages"][1]["used_layers"])
        self.assertIn("initial_nodes", layout)

    def test_staged_tau_polish_failure_rolls_back_to_previous_stage_not_fixed_xy(self) -> None:
        # Stage 1 (tau=0.02) accepts at full budget; Stage 2 (tau=0.06) accepts at r=1 (mid budget),
        # rejects r=2 (or ends before full budget), and then fails stage-end full-budget polish.
        # Must roll back cleanly to Stage 1's solution (NOT FixedXY).
        data = _make_staged_two_depth_clique()
        cfg = ZDrivenXYConfig(
            tau=0.06,
            t_alt=2,
            z_budget_mid=80,
            z_budget_final=200,
            enable_clique_breaker=True,
            enable_piercing_pushout=False,
            enable_canopy_slide=False,
            seed=0,
        )
        orig_gate = _passes_guarded_monotonic_gate
        orig_set_tau = BoundedXYWorkspace.set_tau
        active_stage_tau = [0.0]
        stage2_calls = 0

        def _track_set_tau(ws_self, st):
            active_stage_tau[0] = float(st)
            return orig_set_tau(ws_self, st)

        def _gate_script(cur_vis, cand_vis, c, *, baseline_vis=None):
            nonlocal stage2_calls
            if active_stage_tau[0] >= 0.05:
                stage2_calls += 1
                # Accept Stage 2 round 1 (mid budget), reject subsequent gate checks (r=2 & polish).
                if stage2_calls == 1:
                    return True, "same_k_mvar_improved"
                return False, "layer_reduction_blocked_by_guard"
            return orig_gate(cur_vis, cand_vis, c, baseline_vis=baseline_vis)

        with (
            mock.patch.object(BoundedXYWorkspace, "set_tau", autospec=True, side_effect=_track_set_tau),
            mock.patch("experiments.visnotes_z_driven_xy._passes_guarded_monotonic_gate", side_effect=_gate_script),
        ):
            _, rep = solve_z_driven_bounded_xy(data, cfg, tau_schedule=(0.02, 0.06))

        self.assertGreaterEqual(stage2_calls, 2)
        self.assertIn("stage_polish_rollback", [r["stage"] for r in rep["rounds"]])
        self.assertTrue(rep["verified"])
        self.assertLess(rep["adaptive"]["used_layer_count"], 4)
        self.assertAlmostEqual(rep["active_source_tau"], 0.02, places=12)
        self.assertLessEqual(rep["mental_map"]["max_disp_norm"], 0.02 + 1e-9)

    def test_run_staged_tau_sweep_monotonic_pareto_and_p0_ball(self) -> None:
        data = _make_corner_clique_4()
        cfg = ZDrivenXYConfig(
            tau=0.10,
            t_alt=1,
            z_budget_mid=150,
            z_budget_final=250,
            seed=0,
        )
        taus = (0.0, 0.02, 0.04, 0.06, 0.10)
        sweep = run_staged_tau_sweep(data, taus=taus, cfg=cfg)
        self.assertEqual([round(t, 6) for t, _, _ in sweep], list(taus))

        prev_k = 10**9
        for tau_val, lay, rep in sweep:
            self.assertTrue(rep["verified"])
            self.assertTrue(rep["mental_map"]["all_guards_passed"])
            self.assertEqual(rep["adaptive"]["overlap_violation_count"], 0)
            self.assertLessEqual(rep["mental_map"]["max_disp_norm"], tau_val + 1e-9)
            self.assertLessEqual(rep["active_source_tau"], tau_val + 1e-12)
            cur_k = rep["adaptive"]["used_layer_count"]
            self.assertLessEqual(cur_k, prev_k)
            prev_k = cur_k
            # Independent check of displacement relative to original P^(0).
            ref_pts = np.asarray([(n["x"], n["y"]) for n in data["nodes"]], dtype=np.float64)
            cur_pts = np.asarray([(n["x"], n["y"]) for n in lay["nodes"]], dtype=np.float64)
            s_ref = float(max(np.ptp(ref_pts, axis=0)))
            max_d = float(np.linalg.norm(cur_pts - ref_pts, axis=1).max() / s_ref)
            self.assertLessEqual(max_d, tau_val + 1e-9)

        # Final tau=0.10 strictly compresses the synthetic 4-clique.
        self.assertLess(sweep[-1][2]["adaptive"]["used_layer_count"], 4)

        # Standalone solve at tau=0.06 with automatic schedule (0.02, 0.04, 0.06) matches sweep's tau=0.06.
        _, rep_single = solve_z_driven_bounded_xy(
            data,
            ZDrivenXYConfig(tau=0.06, t_alt=1, z_budget_mid=150, z_budget_final=250, seed=0),
        )
        rep_sweep_006 = sweep[3][2]
        self.assertEqual(rep_single["tau_schedule"], [0.02, 0.04, 0.06])
        self.assertEqual(rep_single["adaptive"]["used_layer_count"], rep_sweep_006["adaptive"]["used_layer_count"])
        self.assertAlmostEqual(rep_single["adaptive"]["mvar"], rep_sweep_006["adaptive"]["mvar"], places=10)
        self.assertAlmostEqual(
            rep_single["mental_map"]["max_disp_norm"],
            rep_sweep_006["mental_map"]["max_disp_norm"],
            places=10,
        )

    def test_post_z_piercing_forbids_same_layer_overlap_and_dual_push_retract(self) -> None:
        # Part A: forbid_same_layer_overlap rejects moves that create a same-layer overlap.
        n0, id0 = _rect_nodes("a", 0.0, 0.0, 4.0, 4.0)
        n1, id1 = _rect_nodes("b", 4.1, 0.0, 8.1, 4.0)
        same_layer_data = {
            "nodes": n0 + n1 + [{"id": "pad", "x": 10.0, "y": 10.0}],
            "hyperedges": [
                {"id": "ea", "nodes": id0, "layer": 0},
                {"id": "eb", "nodes": id1, "layer": 0},
            ],
        }
        ws_sl = BoundedXYWorkspace(same_layer_data, ZDrivenXYConfig(tau=0.10))
        layers_sl = np.array([0, 0], dtype=np.int64)
        prop_collide = {i: ws_sl.cur_xy[i] + np.array([0.4, 0.0]) for i in range(4)}
        ok_sl, reason_sl, _, _, _, _ = ws_sl._validate_and_score_move(
            prop_collide, layers=layers_sl, forbid_same_layer_overlap=True,
        )
        self.assertFalse(ok_sl)
        self.assertEqual(reason_sl, "same_layer_overlap")

        # Part B: Piercing at depth d_in = 0.25 (0.025 * S_ref) with tau = 0.02 (0.20 abs):
        # Neither v_hub alone nor f_mid edge alone can clear it within tau=0.02,
        # so Strategy 3 (Dual Push-Retract) clears it with zero same-layer overlaps.
        p_data = _make_piercing_case()
        for n in p_data["nodes"]:
            if n["id"] == "v_hub":
                n["x"] = 2.25  # d_in = 0.25 > tau_abs = 0.20, but < 2 * tau_abs = 0.40
        cfg_p = ZDrivenXYConfig(tau=0.02, seed=0)
        ws_p = BoundedXYWorkspace(p_data, cfg_p)
        layers_p = np.array([0, 1, 2], dtype=np.int64)
        stats = run_piercing_pushout(
            ws_p, layers_p, delta_vis=0.05, max_passes=2, forbid_same_layer_overlap=True,
        )
        self.assertGreater(stats["eliminated"], 0)
        after_p = ws_p.export_data(layers_p)
        vis_after = evaluate_visibility(after_p, layers=layers_p, z_step_ratio=0.05)
        self.assertEqual(vis_after["overlap_violation_count"], 0)
        self.assertEqual(vis_after["penetration_count"], 0)
        mm_after = evaluate_mental_map(p_data, after_p, tau_limit=cfg_p.tau)
        self.assertTrue(mm_after["all_guards_passed"])

    def test_individual_operator_ablation_flags_and_metrics(self) -> None:
        data = _make_corner_clique_4()
        base_cfg = ZDrivenXYConfig(tau=0.06, t_alt=1, z_budget_mid=150, z_budget_final=200, seed=0)

        # 1) w/o Clique-Breaker (via keyword override)
        _, rep_no_cb = solve_z_driven_bounded_xy(data, base_cfg, enable_clique_breaker=False)
        self.assertFalse(rep_no_cb["enabled_operators"]["clique_breaker"])
        self.assertTrue(rep_no_cb["enabled_operators"]["piercing_pushout"])
        self.assertTrue(rep_no_cb["enabled_operators"]["canopy_slide"])
        self.assertFalse(rep_no_cb["operator_stats"]["clique_breaker"]["enabled"])
        self.assertEqual(rep_no_cb["operator_stats"]["clique_breaker"]["attempted"], 0)
        self.assertEqual(rep_no_cb["operator_stats"]["clique_breaker"]["accepted_moves"], 0)
        self.assertEqual(rep_no_cb["adaptive"]["used_layer_count"], 4)

        # 2) w/o Piercing-Pushout (via config flag)
        cfg_no_pp = ZDrivenXYConfig(
            tau=0.06, t_alt=1, z_budget_mid=150, z_budget_final=200,
            enable_piercing_pushout=False, seed=0,
        )
        _, rep_no_pp = solve_z_driven_bounded_xy(data, cfg_no_pp)
        self.assertFalse(rep_no_pp["operator_stats"]["piercing_pushout"]["enabled"])
        self.assertEqual(rep_no_pp["operator_stats"]["piercing_pushout"]["attempted"], 0)
        self.assertEqual(rep_no_pp["operator_stats"]["piercing_pushout"]["accepted_moves"], 0)
        self.assertEqual(rep_no_pp["operator_stats"]["piercing_pushout"]["post_attempted"], 0)
        self.assertEqual(rep_no_pp["operator_stats"]["piercing_pushout"]["post_accepted_moves"], 0)
        self.assertGreater(rep_no_pp["operator_stats"]["clique_breaker"]["attempted"], 0)
        self.assertGreater(rep_no_pp["operator_stats"]["clique_breaker"]["accepted_moves"], 0)

        # 3) w/o Canopy-Slide (via keyword override)
        _, rep_no_cs = solve_z_driven_bounded_xy(data, base_cfg, enable_canopy_slide=False)
        self.assertFalse(rep_no_cs["operator_stats"]["canopy_slide"]["enabled"])
        self.assertEqual(rep_no_cs["operator_stats"]["canopy_slide"]["attempted"], 0)
        self.assertEqual(rep_no_cs["operator_stats"]["canopy_slide"]["accepted_moves"], 0)
        self.assertGreater(rep_no_cs["operator_stats"]["clique_breaker"]["accepted_moves"], 0)

    def test_initial_nodes_attachment_and_backward_compatibility(self) -> None:
        data = _make_corner_clique_4()
        cfg = ZDrivenXYConfig(tau=0.06, t_alt=1, z_budget_mid=150, z_budget_final=200, seed=0)

        # Default includes lightweight initial_nodes aligned 1-to-1 with nodes.
        lay_with, rep_with = solve_z_driven_bounded_xy(data, cfg)
        self.assertIn("initial_nodes", lay_with)
        self.assertEqual(len(lay_with["initial_nodes"]), len(data["nodes"]))
        for idx, orig_n in enumerate(data["nodes"]):
            self.assertAlmostEqual(lay_with["initial_nodes"][idx][0], orig_n["x"], places=12)
            self.assertAlmostEqual(lay_with["initial_nodes"][idx][1], orig_n["y"], places=12)
        # Displacement computed from initial_nodes matches audited max_disp_norm.
        init_arr = np.asarray(lay_with["initial_nodes"], dtype=np.float64)
        cur_arr = np.asarray([(n["x"], n["y"]) for n in lay_with["nodes"]], dtype=np.float64)
        s_ref = float(max(np.ptp(init_arr, axis=0)))
        max_disp = float(np.linalg.norm(cur_arr - init_arr, axis=1).max() / s_ref)
        self.assertAlmostEqual(max_disp, rep_with["mental_map"]["max_disp_norm"], places=10)
        self.assertGreater(max_disp, 0.0)

        # Opt-out preserves strict backward compatibility without initial_nodes key.
        lay_without, _ = solve_z_driven_bounded_xy(data, cfg, include_initial_nodes=False)
        self.assertNotIn("initial_nodes", lay_without)

        # Standalone helper works both non-mutating and inplace.
        attached = attach_initial_nodes_to_layout(lay_without, data, inplace=False)
        self.assertNotIn("initial_nodes", lay_without)
        self.assertEqual(attached["initial_nodes"], lay_with["initial_nodes"])

        # Blind-XY-Sep also attaches initial_nodes by default.
        lay_blind, rep_blind = solve_blind_xy_sep(
            data,
            ZDrivenXYConfig(tau=0.06, t_alt=1, z_budget_mid=100, z_budget_final=150, blind_iterations=25, blind_rounds=1, seed=0),
        )
        self.assertTrue(rep_blind["verified"])
        self.assertIn("initial_nodes", lay_blind)
        self.assertEqual(len(lay_blind["initial_nodes"]), len(data["nodes"]))


if __name__ == "__main__":
    unittest.main()
