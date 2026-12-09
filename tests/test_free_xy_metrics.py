"""Unit tests for Phase 0/1 Z-step scale invariance, 4-Dir metrics, and topological lower bounds."""

from __future__ import annotations

import copy
import json
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.free_xy_coopt_01.metrics_and_bounds import (
    compute_4dir_fp_tp_multi,
    compute_xy_scales,
    diagnose_overlaps_and_bounds,
    evaluate_layout_unified,
)
from experiments.visnotes_xy_constraint_study_01.run_constraint_spectrum import (
    compute_4dir_fp_tp as legacy_compute_4dir_fp_tp,
)


def _make_layered_outlier_fixture() -> dict:
    """Create a 2-layer multi-face core in [0, 1]^2 with far boundary vertices.

    Two non-sharing squares in [0.1, 0.9]^2 on layers 0 and 1 are stacked close
    enough that with a tiny Z-step (0.01) they falsely overlap in 4-Dir projection,
    while with a huge span-inflated Z-step (10.0) they separate.
    """
    nodes = []
    # 20 core anchor vertices spanning [0, 1]^2 so 5-95% quantiles lie inside [0, 1]^2
    for i in range(20):
        t = i / 19.0
        nodes.append({"id": i, "x": t, "y": t})

    # Add two disjoint square faces in the core on layers 0 and 1
    # Square A (layer 0): [0.2, 0.4] x [0.2, 0.4]
    # Square B (layer 1): [0.25, 0.45] x [0.25, 0.45]  (close enough for 0.01*1 step to cross)
    nodes.extend([
        {"id": 100, "x": 0.20, "y": 0.20},
        {"id": 101, "x": 0.40, "y": 0.20},
        {"id": 102, "x": 0.40, "y": 0.40},
        {"id": 103, "x": 0.20, "y": 0.40},
        {"id": 104, "x": 0.25, "y": 0.25},
        {"id": 105, "x": 0.45, "y": 0.25},
        {"id": 106, "x": 0.45, "y": 0.45},
        {"id": 107, "x": 0.25, "y": 0.45},
    ])
    # Add 2 existing outer-5% vertices (indices out of 30 nodes -> < 5% and > 95%)
    nodes.append({"id": 200, "x": -10.0, "y": -10.0})
    nodes.append({"id": 201, "x": 10.0, "y": 10.0})

    hyperedges = [
        {"id": 0, "nodes": [100, 101, 102, 103], "layer": 0},
        {"id": 1, "nodes": [104, 105, 106, 107], "layer": 1},
    ]
    return {"nodes": nodes, "hyperedges": hyperedges}


def _transform_payload(payload: dict, *, scale: float = 1.0, shift: tuple[float, float] = (0.0, 0.0), rot90: bool = False) -> dict:
    out = copy.deepcopy(payload)
    sx, sy = shift
    for n in out["nodes"]:
        x = float(n["x"])
        y = float(n["y"])
        if rot90:
            x, y = -y, x
        n["x"] = x * scale + sx
        n["y"] = y * scale + sy
    return out


class TestFreeXyMetricsAndBounds(unittest.TestCase):
    def test_span_mode_matches_legacy_compute_4dir_fp_tp(self):
        bench_path = ROOT / "results" / "experiments" / "visnotes_final_bench_01" / "cases" / "marseille_fixed" / "proj35_4dir_w10" / "seed-0" / "layout.json"
        if not bench_path.is_file():
            self.skipTest(f"Benchmark layout not present: {bench_path}")
        payload = json.loads(bench_path.read_text(encoding="utf-8-sig"))
        legacy = legacy_compute_4dir_fp_tp(payload, elevation=35.0)
        multi = compute_4dir_fp_tp_multi(payload, elevation=35.0)
        span_res = multi["span"]
        self.assertEqual(span_res["mean_fp"], legacy["mean_fp"])
        self.assertEqual(span_res["max_fp"], legacy["max_fp"])
        self.assertEqual(span_res["mean_tp"], legacy["mean_tp"])
        self.assertEqual(span_res["per_dir"], legacy["per_dir"])

    def test_rigid_scaling_translation_and_rot90_invariance(self):
        base = _make_layered_outlier_fixture()
        res_base = compute_4dir_fp_tp_multi(base)

        scaled = _transform_payload(base, scale=137.5, shift=(1200.0, -450.0))
        res_scaled = compute_4dir_fp_tp_multi(scaled)

        for mode in ("span", "median_edge", "core_q5_95"):
            self.assertEqual(res_scaled[mode]["mean_fp"], res_base[mode]["mean_fp"])
            self.assertEqual(res_scaled[mode]["max_fp"], res_base[mode]["max_fp"])
            self.assertEqual(res_scaled[mode]["mean_tp"], res_base[mode]["mean_tp"])
            self.assertEqual(res_scaled[mode]["per_dir"], res_base[mode]["per_dir"])

        self.assertAlmostEqual(
            res_scaled["scales"]["median_edge_length"],
            res_base["scales"]["median_edge_length"] * 137.5,
            places=6,
        )
        self.assertAlmostEqual(
            res_scaled["scales"]["core_span_q5_95"],
            res_base["scales"]["core_span_q5_95"] * 137.5,
            places=6,
        )

        # 90-degree rigid rotation preserves 4-direction aggregate FP/TP
        rot = _transform_payload(base, scale=0.02, shift=(-5.0, 9.0), rot90=True)
        res_rot = compute_4dir_fp_tp_multi(rot)
        for mode in ("span", "median_edge", "core_q5_95"):
            self.assertEqual(res_rot[mode]["mean_fp"], res_base[mode]["mean_fp"])
            self.assertEqual(res_rot[mode]["max_fp"], res_base[mode]["max_fp"])
            self.assertEqual(res_rot[mode]["mean_tp"], res_base[mode]["mean_tp"])

    def test_outlier_invariance_decouples_from_xy_span_confound(self):
        base = _make_layered_outlier_fixture()
        res_base = compute_4dir_fp_tp_multi(base)

        # Move the extreme (<5%, >95%) outlier vertices way out to +/- 50000:
        # `span` inflates enormously and distorts its projected FP, while both
        # `median_edge` and `core_q5_95` remain strictly invariant.
        inflated = copy.deepcopy(base)
        for n in inflated["nodes"]:
            if n["id"] == 200:
                n["x"], n["y"] = -50000.0, -50000.0
            elif n["id"] == 201:
                n["x"], n["y"] = 50000.0, 50000.0
        res_inflated = compute_4dir_fp_tp_multi(inflated)

        self.assertGreater(res_inflated["scales"]["xy_span"], 1000.0 * res_base["scales"]["xy_span"])
        self.assertNotEqual(res_inflated["span"]["mean_fp"], res_base["span"]["mean_fp"])

        self.assertAlmostEqual(
            res_inflated["scales"]["median_edge_length"],
            res_base["scales"]["median_edge_length"],
            places=12,
        )
        self.assertAlmostEqual(
            res_inflated["scales"]["core_span_q5_95"],
            res_base["scales"]["core_span_q5_95"],
            places=12,
        )
        for mode in ("median_edge", "core_q5_95"):
            self.assertEqual(res_inflated[mode]["mean_fp"], res_base[mode]["mean_fp"])
            self.assertEqual(res_inflated[mode]["max_fp"], res_base[mode]["max_fp"])
            self.assertEqual(res_inflated[mode]["mean_tp"], res_base[mode]["mean_tp"])
            self.assertEqual(res_inflated[mode]["per_dir"], res_base[mode]["per_dir"])

        # Adding new isolated far-away outlier nodes leaves `median_edge` strictly invariant
        added_outliers = copy.deepcopy(base)
        added_outliers["nodes"].extend([
            {"id": 990, "x": 1e6, "y": -1e6},
            {"id": 991, "x": -1e6, "y": 1e6},
        ])
        res_added = compute_4dir_fp_tp_multi(added_outliers)
        self.assertAlmostEqual(
            res_added["scales"]["median_edge_length"],
            res_base["scales"]["median_edge_length"],
            places=12,
        )
        self.assertEqual(res_added["median_edge"]["per_dir"], res_base["median_edge"]["per_dir"])

    def test_topo_ge3_clique_invariant_under_xy_rearrangement(self):
        # 4 triangles/quads: e0, e1 share {0,1,2} (>=3 vertices -> forced overlap),
        # while e2=[0,4,5], e3=[0,6,7] share only vertex 0 with e0, e1.
        # - In `bad_xy`, all 4 overlap pairwise -> omega(C_ge1) = 4.
        # - In `spread_xy`, e2 and e3 sit in separate sectors around vertex 0 -> omega(C_ge1) = 2.
        # - In `degen_xy`, all vertices are collinear -> area=0 -> omega(C_ge1) = 1.
        # Regardless of XY, omega(C_{>=3}^{topo}) MUST remain 2.
        bad_xy = {
            "nodes": [
                {"id": 0, "x": 0.0, "y": 0.0},
                {"id": 1, "x": 2.0, "y": 0.0},
                {"id": 2, "x": 1.0, "y": 2.0},
                {"id": 3, "x": 1.0, "y": 0.5},
                {"id": 4, "x": 0.2, "y": 0.4},
                {"id": 5, "x": 1.8, "y": 0.4},
                {"id": 6, "x": 0.3, "y": 0.6},
                {"id": 7, "x": 1.7, "y": 0.6},
            ],
            "hyperedges": [
                {"id": "e0", "nodes": [0, 1, 2]},
                {"id": "e1", "nodes": [0, 1, 2, 3]},
                {"id": "e2", "nodes": [0, 4, 5]},
                {"id": "e3", "nodes": [0, 6, 7]},
            ],
        }
        spread_xy = copy.deepcopy(bad_xy)
        # Place e2 in negative-x quadrant and e3 in negative-y quadrant around (0, 0)
        spread_xy["nodes"][4] = {"id": 4, "x": -2.0, "y": 1.0}
        spread_xy["nodes"][5] = {"id": 5, "x": -1.0, "y": 2.0}
        spread_xy["nodes"][6] = {"id": 6, "x": 1.0, "y": -2.0}
        spread_xy["nodes"][7] = {"id": 7, "x": -1.0, "y": -2.0}

        degen_xy = copy.deepcopy(bad_xy)
        for n in degen_xy["nodes"]:
            n["x"] = float(n["id"])
            n["y"] = 0.0  # all collinear!

        d_bad = diagnose_overlaps_and_bounds(bad_xy)
        d_spread = diagnose_overlaps_and_bounds(spread_xy)
        d_degen = diagnose_overlaps_and_bounds(degen_xy)

        self.assertEqual(d_bad["summary"]["xy_omega_ge1"], 4)
        self.assertEqual(d_spread["summary"]["xy_omega_ge1"], 2)
        self.assertEqual(d_degen["summary"]["xy_omega_ge1"], 1)
        for diag in (d_bad, d_spread, d_degen):
            self.assertEqual(diag["summary"]["topo_omega_ge3"], 2)
            self.assertTrue(diag["topo_ge3_diagnosis"]["omega_is_exact"])

        # 4-clique sharing 3 vertices {0, 1, 2}
        clique4 = {
            "nodes": [{"id": i, "x": float(i), "y": float((i * i) % 5)} for i in range(7)],
            "hyperedges": [
                {"id": "a", "nodes": [0, 1, 2, 3]},
                {"id": "b", "nodes": [0, 1, 2, 4]},
                {"id": "c", "nodes": [0, 1, 2, 5]},
                {"id": "d", "nodes": [0, 1, 2, 6]},
            ],
        }
        d_c4 = diagnose_overlaps_and_bounds(clique4)
        self.assertEqual(d_c4["summary"]["topo_omega_ge3"], 4)
        self.assertTrue(d_c4["topo_ge3_diagnosis"]["omega_is_exact"])

    def test_two_adjacent_bundle_lower_bound_ceil_q_over_2(self):
        # 5 triangles share ONLY 2 vertices {0, 1} and distinct 3rd vertices {2,3,4,5,6}.
        # Hence >=3-shared pairs = 0 (topo_omega_ge3 = 1), yet 2-adjacent bundle gives ceil(5/2) = 3!
        nodes = [
            {"id": 0, "x": -1.0, "y": 0.0},
            {"id": 1, "x": 1.0, "y": 0.0},
            {"id": 2, "x": 0.0, "y": 1.0},
            {"id": 3, "x": 0.0, "y": 2.0},
            {"id": 4, "x": 0.0, "y": 3.0},
            {"id": 5, "x": 0.0, "y": -1.0},
            {"id": 6, "x": 0.0, "y": -2.0},
        ]
        hyperedges = [{"id": f"b{i}", "nodes": [0, 1, i + 2], "layer": i % 3} for i in range(5)]
        payload = {"nodes": nodes, "hyperedges": hyperedges}
        diag = diagnose_overlaps_and_bounds(payload)

        self.assertEqual(diag["topo_ge3_diagnosis"]["pair_count"], 0)
        self.assertEqual(diag["summary"]["topo_omega_ge3"], 1)
        self.assertEqual(diag["two_adjacent_bundle_diagnosis"]["bundle_count_q_ge_3"], 1)
        self.assertEqual(diag["two_adjacent_bundle_diagnosis"]["max_q_ge_3"], 5)
        self.assertEqual(diag["summary"]["bundle_lower_bound"], 3)
        self.assertEqual(diag["summary"]["combined_topo_lower_bound"], 3)

        # Boundary case q=2: no >=3 bundle, lower bound is 1
        q2_payload = {"nodes": nodes[:4], "hyperedges": hyperedges[:2]}
        d_q2 = diagnose_overlaps_and_bounds(q2_payload)
        self.assertEqual(d_q2["two_adjacent_bundle_diagnosis"]["bundle_count_q_ge_3"], 0)
        self.assertEqual(d_q2["summary"]["bundle_lower_bound"], 1)

    def test_marseille_unified_evaluation_consistency(self):
        p = ROOT / "experiments" / "visnotes_revision_01" / "data" / "marseille_fixed.json"
        if not p.is_file():
            self.skipTest("marseille_fixed.json not present")
        data = json.loads(p.read_text(encoding="utf-8-sig"))
        for idx, edge in enumerate(data["hyperedges"]):
            edge["layer"] = idx  # valid trivial layering for evaluation sanity check
        ev = evaluate_layout_unified(data, ref_payload=data, dataset_name="marseille_fixed", method_id="sanity")
        bs = ev["bounds_diagnosis"]["summary"]
        self.assertLessEqual(bs["topo_omega_ge3"], bs["xy_omega_ge1"])
        self.assertLessEqual(bs["xy_omega_ge1"], bs["xy_dsatur_K_ge1"])
        self.assertLessEqual(bs["combined_topo_lower_bound"], bs["xy_dsatur_K_ge1"])
        self.assertTrue(ev["verification"]["all_valid"])

    def test_sequential_sfdp_missing_fallback_and_strict_error(self):
        import tempfile
        from unittest.mock import patch
        from experiments.free_xy_coopt_01 import run_sequential_baseline as rsb

        with tempfile.TemporaryDirectory() as tmpdir:
            out_root = Path(tmpdir)
            with patch.object(rsb, "detect_sfdp", return_value=(False, None, "sfdp missing")):
                strict_res = rsb.run_single_case(
                    "marseille_fixed",
                    "B2_scratch_paper",
                    seed=0,
                    out_root=out_root,
                    xy_iterations=10,
                    xy_max_cycles=1,
                    xy_init="auto",
                    strict_sfdp=True,
                    sfdp_path=None,
                    z_max_iterations=100,
                    z_time_budget=1.0,
                    native_library=rsb.resolve_compact_native_library(),
                    overwrite=True,
                )
                self.assertEqual(strict_res["status"], "failed")
                self.assertIn("sfdp unavailable", strict_res["error"])

                # With strict_sfdp=False, it falls back to circular scratch initialization
                fb_res = rsb.run_single_case(
                    "marseille_fixed",
                    "B2_scratch_paper",
                    seed=0,
                    out_root=out_root,
                    xy_iterations=20,
                    xy_max_cycles=1,
                    xy_init="auto",
                    strict_sfdp=False,
                    sfdp_path=None,
                    z_max_iterations=500,
                    z_time_budget=1.5,
                    native_library=rsb.resolve_compact_native_library(),
                    overwrite=True,
                )
                self.assertEqual(fb_res["status"], "ok")
                self.assertEqual(fb_res["xy_init_used"], "circular")
                self.assertTrue(any("circular" in note for note in fb_res["fallback_notes"]))
                self.assertTrue(fb_res["evaluation"]["verification"]["all_valid"])

    def test_tiny_scale_overlap_detected_not_bypassed_by_area_tol(self):
        # Case 1: Fully overlapping 1e-5 x 1e-5 squares (area = 1e-10 < 1e-9) on the same layer
        tiny_full = {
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
        diag_full = diagnose_overlaps_and_bounds(tiny_full)
        ev_full = evaluate_layout_unified(tiny_full)
        self.assertEqual(diag_full["xy_overlap_diagnosis"]["overlaps_0_shared"], 1)
        self.assertEqual(diag_full["xy_overlap_diagnosis"]["same_layer_violations"], 1)
        self.assertFalse(ev_full["verification"]["all_valid"])

        # Case 2: Partially overlapping 1e-4 squares with overlap area 5e-10 < 1e-9
        tiny_partial = {
            "nodes": [
                {"id": 0, "x": 0.0, "y": 0.0},
                {"id": 1, "x": 1e-4, "y": 0.0},
                {"id": 2, "x": 1e-4, "y": 1e-4},
                {"id": 3, "x": 0.0, "y": 1e-4},
                {"id": 4, "x": 0.95e-4, "y": 0.0},
                {"id": 5, "x": 1.95e-4, "y": 0.0},
                {"id": 6, "x": 1.95e-4, "y": 1e-4},
                {"id": 7, "x": 0.95e-4, "y": 1e-4},
            ],
            "hyperedges": [
                {"id": "e0", "nodes": [0, 1, 2, 3], "layer": 0},
                {"id": "e1", "nodes": [4, 5, 6, 7], "layer": 0},
            ],
        }
        diag_part = diagnose_overlaps_and_bounds(tiny_partial)
        ev_part = evaluate_layout_unified(tiny_partial)
        self.assertEqual(diag_part["xy_overlap_diagnosis"]["overlaps_0_shared"], 1)
        self.assertEqual(diag_part["xy_overlap_diagnosis"]["same_layer_violations"], 1)
        self.assertFalse(ev_part["verification"]["all_valid"])

        # Putting the two overlapping tiny squares on different layers makes it valid
        tiny_sep_layers = copy.deepcopy(tiny_partial)
        tiny_sep_layers["hyperedges"][1]["layer"] = 1
        ev_sep = evaluate_layout_unified(tiny_sep_layers)
        self.assertTrue(ev_sep["verification"]["all_valid"])

    def test_pinched_adjacent_coincident_quad_rejected(self):
        pinched = {
            "nodes": [
                {"id": 0, "x": 0.0, "y": 0.0},
                {"id": 1, "x": 1.0, "y": 0.0},
                {"id": 2, "x": 1.0, "y": 1.0},
                {"id": 3, "x": 0.0, "y": 0.0},  # adjacent coincident with node 0!
            ],
            "hyperedges": [
                {"id": "pinched_quad", "nodes": [0, 1, 2, 3], "layer": 0},
            ],
        }
        diag = diagnose_overlaps_and_bounds(pinched)
        ev = evaluate_layout_unified(pinched)
        self.assertEqual(diag["graph_counts"]["pinched_or_degenerate_count"], 1)
        self.assertEqual(diag["graph_counts"]["invalid_or_self_crossing_count"], 1)
        self.assertEqual(ev["verification"]["pinched_or_degenerate_faces"], 1)
        self.assertEqual(ev["verification"]["invalid_or_self_intersecting_faces"], 1)
        self.assertFalse(ev["verification"]["all_valid"])

    def test_empty_nodes_input_consistency(self):
        empty_payload = {"nodes": [], "hyperedges": []}
        diag = diagnose_overlaps_and_bounds(empty_payload)
        ev = evaluate_layout_unified(empty_payload)
        self.assertTrue(diag["graph_counts"]["empty_input"])
        self.assertEqual(diag["graph_counts"]["node_count"], 0)
        self.assertEqual(diag["xy_overlap_diagnosis"]["overlaps_total"], 0)
        self.assertTrue(ev["verification"]["empty_input"])
        self.assertTrue(ev["verification"]["all_valid"])

        nonempty_ref = {
            "nodes": [{"id": 0, "x": 0.0, "y": 0.0}],
            "hyperedges": [],
        }
        ev_mismatch = evaluate_layout_unified(empty_payload, ref_payload=nonempty_ref)
        self.assertFalse(ev_mismatch["verification"]["node_ids_preserved"])
        self.assertFalse(ev_mismatch["verification"]["all_valid"])

        # Dangling edge references with empty nodes must fail consistently in both functions
        dangling = {"nodes": [], "hyperedges": [{"id": 0, "nodes": [1, 2, 3]}]}
        with self.assertRaises(ValueError):
            diagnose_overlaps_and_bounds(dangling)
        with self.assertRaises(ValueError):
            evaluate_layout_unified(dangling)

    def test_oliver_forbidden_strangled_vertex_and_hyperedge_diagnosis(self):
        # Strangled vertex `0`: 3 faces around `0` form a 6-cycle in B - 0:
        # e0=[0,1,2], e1=[0,2,3], e2=[0,3,1], plus extra face e3=[0,4,5].
        # Note: no 3-adjacent 2-bundle and no 2-adjacent 3-bundle exist!
        sv_payload = {
            "nodes": [
                {"id": 0, "x": 0.0, "y": 0.0},
                {"id": 1, "x": 1.0, "y": 0.0},
                {"id": 2, "x": -0.5, "y": 0.9},
                {"id": 3, "x": -0.5, "y": -0.9},
                {"id": 4, "x": 0.2, "y": 0.4},
                {"id": 5, "x": -0.2, "y": 0.4},
            ],
            "hyperedges": [
                {"id": "e0", "nodes": [0, 1, 2]},
                {"id": "e1", "nodes": [0, 2, 3]},
                {"id": "e2", "nodes": [0, 3, 1]},
                {"id": "e3", "nodes": [0, 4, 5]},
            ],
        }
        d_sv = diagnose_overlaps_and_bounds(sv_payload)
        ol_sv = d_sv["oliver_forbidden_diagnosis"]
        self.assertEqual(ol_sv["three_adjacent_2_bundle_pair_count"], 0)
        self.assertEqual(ol_sv["two_adjacent_3_bundle_count"], 0)
        self.assertGreaterEqual(ol_sv["strangled_vertex_candidate_count"], 1)
        self.assertEqual(ol_sv["strangled_vertex_samples"][0]["vertex_id"], 0)
        self.assertFalse(ol_sv["convex_polygon_planar_necessary_ok"])
        self.assertGreaterEqual(d_sv["summary"]["combined_topo_lower_bound"], 2)

        # Strangled hyperedge `e_center`=[0,1,2,3]:
        # Faces e1=[0,1,4], e2=[1,2,5], e3=[2,0,6] form a 6-cycle on proper subset {0,1,2} of e_center,
        # leaving vertex 3 outside the cycle. No 3-adjacent 2-bundle or 2-adjacent 3-bundle.
        se_payload = {
            "nodes": [
                {"id": 0, "x": 0.0, "y": 0.0},
                {"id": 1, "x": 2.0, "y": 0.0},
                {"id": 2, "x": 1.0, "y": 2.0},
                {"id": 3, "x": 1.0, "y": 0.5},
                {"id": 4, "x": 1.0, "y": -1.0},
                {"id": 5, "x": 2.5, "y": 1.5},
                {"id": 6, "x": -0.5, "y": 1.5},
            ],
            "hyperedges": [
                {"id": "e_center", "nodes": [0, 1, 2, 3]},
                {"id": "e1", "nodes": [0, 1, 4]},
                {"id": "e2", "nodes": [1, 2, 5]},
                {"id": "e3", "nodes": [2, 0, 6]},
            ],
        }
        d_se = diagnose_overlaps_and_bounds(se_payload)
        ol_se = d_se["oliver_forbidden_diagnosis"]
        self.assertEqual(ol_se["three_adjacent_2_bundle_pair_count"], 0)
        self.assertEqual(ol_se["two_adjacent_3_bundle_count"], 0)
        self.assertGreaterEqual(ol_se["strangled_hyperedge_candidate_count"], 1)
        self.assertEqual(ol_se["strangled_hyperedge_samples"][0]["edge_id"], "e_center")
        self.assertGreaterEqual(d_se["summary"]["combined_topo_lower_bound"], 2)

        # Planar fan around vertex 0 (no cycle in B - 0) must not trigger strangled false positives
        planar_fan = {
            "nodes": [
                {"id": i, "x": float(i), "y": float((i % 2) + 0.1 * i)} for i in range(6)
            ],
            "hyperedges": [
                {"id": "f0", "nodes": [0, 1, 2]},
                {"id": "f1", "nodes": [0, 2, 3]},
                {"id": "f2", "nodes": [0, 3, 4]},
                {"id": "f3", "nodes": [0, 4, 5]},
            ],
        }
        d_fan = diagnose_overlaps_and_bounds(planar_fan)
        ol_fan = d_fan["oliver_forbidden_diagnosis"]
        self.assertEqual(ol_fan["strangled_vertex_candidate_count"], 0)
        self.assertEqual(ol_fan["strangled_hyperedge_candidate_count"], 0)
        self.assertTrue(ol_fan["convex_polygon_planar_necessary_ok"])
        self.assertEqual(d_fan["summary"]["combined_topo_lower_bound"], 1)


if __name__ == "__main__":
    unittest.main()
