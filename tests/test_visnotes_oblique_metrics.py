"""Unit tests for Rev. 5 Phase 5A 3D oblique pillar metrics and Five-Invariant auditor."""

from __future__ import annotations

import copy
import json
import math
from pathlib import Path
import unittest

import numpy as np

from experiments.visnotes_oblique_metrics import (
    attach_layer_node_coords,
    compute_oblique_penetration_3d,
    compute_pillar_crossings_25d,
    compute_pillar_geometry_stats,
    evaluate_five_invariants,
    evaluate_oblique_readability,
    evaluate_oblique_visibility_fixed_canvas,
    extract_layer_node_coords,
    extract_oblique_pillar_segments,
    node_xy_at_layer,
)
from experiments.visnotes_readability_metrics import (
    compute_target_face_scales,
    normalize_to_unit_canvas,
)
from experiments.visnotes_visibility import (
    canonical_z_step,
    compute_penetration_info,
    compute_physical_pillar_length,
    evaluate_visibility,
    evaluate_z_slice_window_visibility,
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


class TestSparseLayerNodeCoords(unittest.TestCase):
    def test_sparse_roundtrip_mixed_ids_and_vertical_fallback(self):
        base = {
            "nodes": [
                {"id": 0, "x": 0.20, "y": 0.30},
                {"id": 1, "x": 0.50, "y": 0.50},
                {"id": "v2", "x": 0.80, "y": 0.70},
            ],
            "hyperedges": [
                {"id": "e0", "nodes": [0, 1, "v2"], "layer": 0},
                {"id": "e1", "nodes": [0, 1, "v2"], "layer": 2},
            ],
        }
        snapshot = copy.deepcopy(base)

        # Absent layer_node_coords falls back cleanly to base coordinates.
        self.assertEqual(extract_layer_node_coords(base), {})

        # Attach both negligible (<= 1e-9, must be pruned) and non-trivial shifts.
        layer_map = {
            0: {0: (0.20 + 1e-12, 0.30), 1: (0.50, 0.50)},
            2: {0: (0.24, 0.33), "v2": (0.76, 0.68)},
        }
        attached = attach_layer_node_coords(
            base,
            layer_map,
            tol=1e-9,
            oblique_meta={"alpha_cap_deg": 35.0, "cluster_count": 1},
        )
        self.assertEqual(base, snapshot)
        self.assertNotIn("layer_node_coords", base)
        self.assertEqual(attached["nodes"], base["nodes"])
        self.assertIn("layer_node_coords", attached)
        self.assertNotIn("0", attached["layer_node_coords"])
        self.assertEqual(sorted(attached["layer_node_coords"]["2"].keys()), ["0", "v2"])

        # JSON roundtrip preserves exact values and supports int/str ID lookups identically.
        reloaded = json.loads(json.dumps(attached, allow_nan=False))
        parsed = extract_layer_node_coords(reloaded)
        base_xy = {str(n["id"]): (float(n["x"]), float(n["y"])) for n in reloaded["nodes"]}
        self.assertEqual(node_xy_at_layer(base_xy, parsed, 0, 0), (0.20, 0.30))
        self.assertEqual(node_xy_at_layer(base_xy, parsed, 0, 2), (0.24, 0.33))
        self.assertEqual(node_xy_at_layer(base_xy, parsed, "0", 2), (0.24, 0.33))
        self.assertEqual(node_xy_at_layer(base_xy, parsed, "v2", 2), (0.76, 0.68))
        self.assertEqual(node_xy_at_layer(base_xy, parsed, 1, 2), (0.50, 0.50))

        # Tuple-keyed {(node_id, layer): (x, y)} produces identical sparse payload.
        tuple_map = {(0, 2): (0.24, 0.33), ("v2", 2): (0.76, 0.68), (1, 0): (0.50, 0.50)}
        attached_t = attach_layer_node_coords(base, tuple_map, tol=1e-9)
        self.assertEqual(attached_t["layer_node_coords"], attached["layer_node_coords"])


class TestVerticalParityAndFixedCanvasProjection(unittest.TestCase):
    def _build_vertical_multi_layer_graph(self) -> tuple[dict, list[int], list[float]]:
        # Includes a 3-layer hub (intermediate shared layer + interior piercing) and a 2-vertex edge.
        nodes = [
            {"id": 0, "x": 0.0, "y": 0.0},
            {"id": 1, "x": 1.0, "y": 0.0},
            {"id": 2, "x": 1.0, "y": 1.0},
            {"id": 3, "x": 0.0, "y": 1.0},
            {"id": 4, "x": 0.50, "y": 0.50},  # Hub on layers 0, 2, 4
            {"id": 5, "x": 0.20, "y": 0.20},
            {"id": 6, "x": 0.80, "y": 0.20},
            {"id": 7, "x": 0.80, "y": 0.80},
            {"id": 8, "x": 0.20, "y": 0.80},
            {"id": 9, "x": 0.55, "y": 0.35},
            {"id": 10, "x": 0.65, "y": 0.55},
            {"id": 11, "x": 0.35, "y": 0.55},
            {"id": 12, "x": 0.50, "y": 0.70},
        ]
        hyperedges = [
            {"id": "e0", "nodes": [4, 9, 10], "layer": 0},          # hub 4 on layer 0
            {"id": "e1", "nodes": [0, 1, 2, 3], "layer": 1},        # strict interior piercing of hub 4
            {"id": "e2", "nodes": [4, 10, 11], "layer": 2},         # hub 4 on intermediate layer 2
            {"id": "e3", "nodes": [5, 6, 7, 8], "layer": 2},        # non-member face on intermediate layer 2 (strict!)
            {"id": "e4", "nodes": [5, 6, 7, 8], "layer": 4},        # non-member face on boundary layer 4 (boundary!)
            {"id": "e5", "nodes": [4, 12], "layer": 4},             # 2-vertex edge endpoint on layer 4
        ]
        layers = [e["layer"] for e in hyperedges]
        heights = [0.0, 0.7, 1.8, 2.9, 4.0]
        return {"nodes": nodes, "hyperedges": hyperedges}, layers, heights

    def test_vertical_penetration_and_b_phys_match_visnotes_visibility_100_percent(self):
        data, layers, heights = self._build_vertical_multi_layer_graph()
        delta_vis = canonical_z_step(5)

        old_pen = compute_penetration_info(data, layers, penetration_mode="inclusive")
        new_pen = compute_oblique_penetration_3d(
            data, layers, heights, delta_vis, penetration_mode="inclusive",
        )
        self.assertEqual(new_pen["strict"], old_pen["strict"])
        self.assertEqual(new_pen["boundary"], old_pen["boundary"])
        self.assertEqual(new_pen["inclusive"], old_pen["inclusive"])
        self.assertEqual(new_pen["active"], old_pen["active"])
        np.testing.assert_allclose(new_pen["gap_piercings"], old_pen["gap_piercings"], atol=1e-12)
        self.assertGreater(new_pen["strict"], 0)
        self.assertGreater(new_pen["boundary"], 0)
        self.assertGreater(new_pen["strict_intermediate_node"], 0)

        old_b_phys = compute_physical_pillar_length(data, layers, heights)
        stats = compute_pillar_geometry_stats(data, layers, heights, delta_vis)
        self.assertAlmostEqual(stats["b_phys"], old_b_phys, places=12)
        self.assertAlmostEqual(stats["b_3d"], old_b_phys, places=12)
        self.assertAlmostEqual(stats["rho_b"], 1.0, places=12)
        self.assertAlmostEqual(stats["vpr"], 1.0, places=12)
        self.assertAlmostEqual(stats["vpr_v"], 1.0, places=12)
        self.assertAlmostEqual(stats["alpha_max_deg"], 0.0, places=12)
        self.assertAlmostEqual(stats["beta_max_deg"], 0.0, places=12)

        # Also verify 100% parity on real public benchmark DBLP-TVCG if present.
        if DBLP_TVCG_LEGACY_LAYOUT.is_file():
            raw = json.loads(DBLP_TVCG_LEGACY_LAYOUT.read_text(encoding="utf-8-sig"))
            tvcg = normalize_to_unit_canvas(raw, margin=0.0)
            tvcg_layers = [int(e["layer"]) for e in tvcg["hyperedges"]]
            k_val = max(tvcg_layers) + 1
            dv = canonical_z_step(k_val)
            old_t = compute_penetration_info(tvcg, tvcg_layers)
            new_t = compute_oblique_penetration_3d(tvcg, tvcg_layers, None, dv)
            self.assertEqual(new_t["strict"], old_t["strict"])
            self.assertEqual(new_t["boundary"], old_t["boundary"])
            self.assertEqual(new_t["inclusive"], old_t["inclusive"])
            old_bp = compute_physical_pillar_length(tvcg, tvcg_layers, None)
            new_st = compute_pillar_geometry_stats(tvcg, tvcg_layers, None, dv)
            self.assertAlmostEqual(new_st["b_phys"], old_bp, places=11)
            self.assertAlmostEqual(new_st["rho_b"], 1.0, places=12)

    def test_fixed_canvas_projection_matches_unit_bbox_and_exposes_renorm_bias(self):
        # Case A: Strict unit-box [0, 1]^2 (span=1.0, center=(0.5, 0.5)) -> exact match.
        unit_layout = {
            "nodes": [
                {"id": "anc0", "x": 0.0, "y": 0.0}, {"id": "anc1", "x": 1.0, "y": 1.0},
                {"id": 0, "x": 0.30, "y": 0.30}, {"id": 1, "x": 0.55, "y": 0.30},
                {"id": 2, "x": 0.55, "y": 0.55}, {"id": 3, "x": 0.30, "y": 0.55},
                {"id": 4, "x": 0.35, "y": 0.35}, {"id": 5, "x": 0.65, "y": 0.35},
                {"id": 6, "x": 0.65, "y": 0.65}, {"id": 7, "x": 0.35, "y": 0.65},
            ],
            "hyperedges": [
                {"id": "e0", "nodes": [0, 1, 2, 3], "layer": 0},
                {"id": "e1", "nodes": [4, 5, 6, 7], "layer": 3},
            ],
        }
        dv = 0.04
        old_vis = evaluate_visibility(unit_layout, [0, 3], None, z_step_ratio=dv)
        old_win = evaluate_z_slice_window_visibility(unit_layout, [0, 3], None, window_size=5, z_step_ratio=dv)
        new_vis = evaluate_oblique_visibility_fixed_canvas(unit_layout, [0, 3], "uniform", delta_vis=dv)
        self.assertAlmostEqual(new_vis["mvar"], old_vis["mvar"], places=12)
        self.assertAlmostEqual(new_vis["cvr80"], old_vis["cvr80"], places=12)
        self.assertEqual(new_vis["sop50"], old_vis["sop50"])
        self.assertAlmostEqual(new_vis["mvar_w5"], old_win["mvar_w"], places=12)

        # Case B: Sub-box layout without [0, 1] anchors -> span = 0.40 (< 1.0).
        # Fixed-canvas projection uses span=1.0; legacy bbox re-norm scales XY by 1/0.40 = 2.5x,
        # which is mathematically identical to z_step_ratio = dv / 0.40 in legacy evaluator.
        sub_layout = {
            "nodes": [
                {"id": 0, "x": 0.30, "y": 0.30}, {"id": 1, "x": 0.55, "y": 0.30},
                {"id": 2, "x": 0.55, "y": 0.55}, {"id": 3, "x": 0.30, "y": 0.55},
                {"id": 4, "x": 0.38, "y": 0.38}, {"id": 5, "x": 0.70, "y": 0.38},
                {"id": 6, "x": 0.70, "y": 0.70}, {"id": 7, "x": 0.38, "y": 0.70},
            ],
            "hyperedges": [
                {"id": "e0", "nodes": [0, 1, 2, 3], "layer": 0},
                {"id": "e1", "nodes": [4, 5, 6, 7], "layer": 4},
            ],
        }
        span_sub = 0.40
        fixed_res = evaluate_oblique_visibility_fixed_canvas(sub_layout, [0, 4], "uniform", delta_vis=0.05)
        legacy_same_dv = evaluate_visibility(sub_layout, [0, 4], None, z_step_ratio=0.05)
        legacy_scaled_dv = evaluate_visibility(sub_layout, [0, 4], None, z_step_ratio=0.05 / span_sub)
        self.assertNotAlmostEqual(fixed_res["mvar"], legacy_same_dv["mvar"], places=3)
        self.assertAlmostEqual(fixed_res["mvar"], legacy_scaled_dv["mvar"], places=12)


class TestObliquePenetrationCrossingsAndStats(unittest.TestCase):
    def test_oblique_strict_and_boundary_penetration_with_adaptive_z(self):
        # Vertex 'p' connects layer 0 (face e0) and layer 2 (2-vertex edge e3).
        # Base vertical position is (0.20, 0.50); shifted on layer 2 to (0.80, 0.50).
        base = {
            "nodes": [
                {"id": "anc0", "x": 0.0, "y": 0.0}, {"id": "anc1", "x": 1.0, "y": 1.0},
                {"id": "p", "x": 0.20, "y": 0.50},
                {"id": "a1", "x": 0.15, "y": 0.40}, {"id": "a2", "x": 0.25, "y": 0.40},
                {"id": "w", "x": 0.85, "y": 0.60},
                # Face on layer 1 around x=0.50 (hit by uniform oblique intersection (0.50, 0.50))
                {"id": "m0", "x": 0.45, "y": 0.45}, {"id": "m1", "x": 0.55, "y": 0.45},
                {"id": "m2", "x": 0.55, "y": 0.55}, {"id": "m3", "x": 0.45, "y": 0.55},
                # Face on layer 1 around x=0.35 (hit when adaptive Z puts t=0.25 -> (0.35, 0.50))
                {"id": "q0", "x": 0.30, "y": 0.45}, {"id": "q1", "x": 0.40, "y": 0.45},
                {"id": "q2", "x": 0.40, "y": 0.55}, {"id": "q3", "x": 0.30, "y": 0.55},
                # Face on layer 2 around (0.80, 0.50) (boundary hit at 2-edge endpoint!)
                {"id": "b0", "x": 0.75, "y": 0.45}, {"id": "b1", "x": 0.85, "y": 0.45},
                {"id": "b2", "x": 0.85, "y": 0.55}, {"id": "b3", "x": 0.75, "y": 0.55},
            ],
            "hyperedges": [
                {"id": "e0", "nodes": ["p", "a1", "a2"], "layer": 0},
                {"id": "e_mid_unif", "nodes": ["m0", "m1", "m2", "m3"], "layer": 1},
                {"id": "e_mid_adap", "nodes": ["q0", "q1", "q2", "q3"], "layer": 1},
                {"id": "e_top_bnd", "nodes": ["b0", "b1", "b2", "b3"], "layer": 2},
                {"id": "e_2edge", "nodes": ["p", "w"], "layer": 2},
            ],
        }
        obq = attach_layer_node_coords(base, {2: {"p": (0.80, 0.50)}})

        # Uniform heights [0, 1, 2]: t = 0.5 -> x_s(1) = (0.50, 0.50) hits e_mid_unif; layer 2 hits e_top_bnd.
        pen_u = compute_oblique_penetration_3d(
            obq, None, [0.0, 1.0, 2.0], delta_vis=0.05, include_events=True,
        )
        self.assertEqual(pen_u["strict"], 1)
        self.assertEqual(pen_u["boundary"], 1)
        self.assertEqual(pen_u["inclusive"], 2)
        strict_ev = [ev for ev in pen_u["events"] if ev["kind"] == "strict"][0]
        self.assertEqual(strict_ev["face_eid"], 1)
        self.assertAlmostEqual(strict_ev["x"], 0.50, places=12)

        # Adaptive heights [0, 0.5, 2.0]: t = 0.25 -> x_s(1) = (0.35, 0.50) hits e_mid_adap instead!
        pen_a = compute_oblique_penetration_3d(
            obq, None, [0.0, 0.5, 2.0], delta_vis=0.05, include_events=True,
        )
        self.assertEqual(pen_a["strict"], 1)
        self.assertEqual(pen_a["boundary"], 1)
        strict_ev_a = [ev for ev in pen_a["events"] if ev["kind"] == "strict"][0]
        self.assertEqual(strict_ev_a["face_eid"], 2)
        self.assertAlmostEqual(strict_ev_a["x"], 0.35, places=12)

    def test_pillar_crossings_25d_parallel_zero_vs_crossing_one(self):
        # Two shared vertices u, v spanning layers 0..1.
        base = {
            "nodes": [
                {"id": "anc0", "x": 0.0, "y": 0.0}, {"id": "anc1", "x": 1.0, "y": 1.0},
                {"id": "u", "x": 0.40, "y": 0.50},
                {"id": "v", "x": 0.60, "y": 0.50},
            ],
            "hyperedges": [
                {"id": "e0", "nodes": ["u", "v"], "layer": 0},
                {"id": "e1", "nodes": ["u", "v"], "layer": 1},
            ],
        }
        dv = 0.10

        # 1. Parallel vertical pillars -> strictly 0 crossings.
        c_vert = compute_pillar_crossings_25d(base, [0, 1], [0.0, 1.0], delta_vis=dv)
        self.assertAlmostEqual(c_vert["x_pil_25d"], 0.0, places=12)

        # 2. Parallel bundled oblique pillars (both shift +0.05 in x) -> strictly 0 crossings.
        parallel_obq = attach_layer_node_coords(base, {1: {"u": (0.45, 0.50), "v": (0.65, 0.50)}})
        c_par = compute_pillar_crossings_25d(parallel_obq, [0, 1], [0.0, 1.0], delta_vis=dv)
        self.assertAlmostEqual(c_par["x_pil_25d"], 0.0, places=12)

        # 3. X-crossing oblique pillars swapping x=0.40 <-> 0.60 -> 1 crossing in all 4 azimuths => mean 1.0.
        cross_obq = attach_layer_node_coords(base, {1: {"u": (0.60, 0.50), "v": (0.40, 0.50)}})
        c_cross = compute_pillar_crossings_25d(cross_obq, [0, 1], [0.0, 1.0], delta_vis=dv)
        self.assertAlmostEqual(c_cross["x_pil_25d"], 1.0, places=12)
        self.assertEqual(c_cross["x_pil_25d_worst"], 1)

    def test_pillar_geometry_stats_analytical_tilt_bend_vpr_and_rho_b(self):
        # 2 shared vertices across layers 0, 1, 2 (4 segments total, 2 bends).
        # Vertex 'v_vert' stays vertical; 'v_obq' tilts +30 deg on 0->1 and -30 deg on 1->2 (bend = 60 deg).
        dv = 0.10
        dx_30 = dv * math.tan(math.radians(30.0))
        base = {
            "nodes": [
                {"id": "anc0", "x": 0.0, "y": 0.0}, {"id": "anc1", "x": 1.0, "y": 1.0},
                {"id": "v_vert", "x": 0.20, "y": 0.50},
                {"id": "v_obq", "x": 0.50, "y": 0.50},
            ],
            "hyperedges": [
                {"id": "e0", "nodes": ["v_vert", "v_obq"], "layer": 0},
                {"id": "e1", "nodes": ["v_vert", "v_obq"], "layer": 1},
                {"id": "e2", "nodes": ["v_vert", "v_obq"], "layer": 2},
            ],
        }
        obq = attach_layer_node_coords(base, {1: {"v_obq": (0.50 + dx_30, 0.50)}})
        seg_info = extract_oblique_pillar_segments(obq, [0, 1, 2], [0.0, 1.0, 2.0], delta_vis=dv)
        self.assertEqual(seg_info["segment_count"], 4)

        stats = compute_pillar_geometry_stats(obq, [0, 1, 2], [0.0, 1.0, 2.0], delta_vis=dv)
        self.assertAlmostEqual(stats["vpr"], 0.5, places=12)
        self.assertAlmostEqual(stats["vpr_v"], 0.5, places=12)
        self.assertAlmostEqual(stats["alpha_max_deg"], 30.0, places=11)
        self.assertAlmostEqual(stats["alpha_mean_obq_deg"], 30.0, places=11)
        self.assertAlmostEqual(stats["alpha_p90_obq_deg"], 30.0, places=11)
        self.assertAlmostEqual(stats["beta_max_deg"], 60.0, places=11)
        self.assertAlmostEqual(stats["beta_mean_deg"], 30.0, places=11)
        self.assertAlmostEqual(stats["b_phys"], 4.0, places=12)
        expected_b3d = 2.0 + 2.0 / math.cos(math.radians(30.0))
        self.assertAlmostEqual(stats["b_3d"], expected_b3d, places=12)
        self.assertAlmostEqual(stats["rho_b"], expected_b3d / 4.0, places=12)


class TestLayerAwareReadabilityAndFiveInvariants(unittest.TestCase):
    def test_layer_aware_x2d_captures_cross_layer_same_id_edge_crossings(self):
        # Two triangles sharing vertex ID 'v0' on layers 0 and 1.
        base = {
            "nodes": [
                {"id": "anc0", "x": 0.0, "y": 0.0}, {"id": "anc1", "x": 1.0, "y": 1.0},
                {"id": "v0", "x": 0.30, "y": 0.50},
                {"id": "a1", "x": 0.50, "y": 0.30},
                {"id": "a2", "x": 0.50, "y": 0.70},
                {"id": "b1", "x": 0.10, "y": 0.30},
                {"id": "b2", "x": 0.10, "y": 0.70},
            ],
            "hyperedges": [
                {"id": "e0", "nodes": ["v0", "a1", "a2"], "layer": 0},
                {"id": "e1", "nodes": ["v0", "b2", "b1"], "layer": 1},
            ],
        }
        # Vertical: both faces touch only at (0.30, 0.50) -> 0 crossings.
        r_vert = evaluate_oblique_readability(base, [0, 1], delta_vis=0.04)
        self.assertEqual(r_vert["x_2d"], 0)
        self.assertEqual(r_vert["self_intersection_count"], 0)
        self.assertEqual(r_vert["non_ccw_face_count"], 0)

        # Shift 'v0' on layer 1 to (0.60, 0.50): edges incident to 'v0' cross both
        # v0-incident edges and the opposite vertical edge of e0 -> exactly 4 crossings!
        obq = attach_layer_node_coords(base, {1: {"v0": (0.60, 0.50)}})
        r_obq = evaluate_oblique_readability(obq, [0, 1], delta_vis=0.04)
        self.assertEqual(r_obq["x_2d"], 4)
        self.assertGreater(r_obq["canvas_coverage_ratio"], 0.0)
        self.assertGreater(r_obq["median_radius_pt"], 0.0)
        self.assertGreater(r_obq["min_angle_p10_deg"], 0.0)

    def _build_valid_five_invariant_fixture(self) -> tuple[dict, dict, int, float, list[tuple[str, int]]]:
        # 4 readable squares across layers 0 and 1, with 2 shared vertices:
        # 'sh_vert' stays strictly vertical (in I_vert), 'sh_free' tilts gently within 35 deg.
        ref = {
            "nodes": [
                {"id": "anc0", "x": 0.02, "y": 0.02}, {"id": "anc1", "x": 0.98, "y": 0.98},
                {"id": "sh_vert", "x": 0.25, "y": 0.50},
                {"id": "sh_free", "x": 0.65, "y": 0.50},
                {"id": "p0", "x": 0.15, "y": 0.40}, {"id": "p1", "x": 0.25, "y": 0.40}, {"id": "p2", "x": 0.15, "y": 0.50},
                {"id": "p3", "x": 0.35, "y": 0.60}, {"id": "p4", "x": 0.25, "y": 0.60}, {"id": "p5", "x": 0.35, "y": 0.50},
                {"id": "q0", "x": 0.65, "y": 0.40}, {"id": "q1", "x": 0.75, "y": 0.40}, {"id": "q2", "x": 0.75, "y": 0.50},
                {"id": "q3", "x": 0.75, "y": 0.50}, {"id": "q4", "x": 0.75, "y": 0.60}, {"id": "q5", "x": 0.65, "y": 0.60},
            ],
            "hyperedges": [
                {"id": "e0", "nodes": ["p0", "p1", "sh_vert", "p2"], "layer": 0},
                {"id": "e1", "nodes": ["sh_vert", "p5", "p3", "p4"], "layer": 1},
                {"id": "e2", "nodes": ["q0", "q1", "q2", "sh_free"], "layer": 0},
                {"id": "e3", "nodes": ["sh_free", "q3", "q4", "q5"], "layer": 1},
            ],
        }
        # Scale all 4 squares to target circumradius R_star so Free-2.5D Invariant 2 passes cleanly.
        ref_norm = normalize_to_unit_canvas(ref, margin=0.0)
        scales = compute_target_face_scales(ref_norm)
        side = float(scales["edge_len_star"][0])  # ~0.115 for r_base=0.065

        # Construct clean non-overlapping CCW squares of side length `side` on layers 0 and 1.
        cur = copy.deepcopy(ref_norm)
        nidx = {n["id"]: i for i, n in enumerate(cur["nodes"])}

        def set_xy(nid: str, x: float, y: float) -> None:
            cur["nodes"][nidx[nid]]["x"] = float(x)
            cur["nodes"][nidx[nid]]["y"] = float(y)

        # Layer 0 faces: e0 at [0.15, 0.15+s] x [0.35, 0.35+s], e2 at [0.65, 0.65+s] x [0.35, 0.35+s]
        set_xy("p0", 0.15, 0.35)
        set_xy("p1", 0.15 + side, 0.35)
        set_xy("sh_vert", 0.15 + side, 0.35 + side)
        set_xy("p2", 0.15, 0.35 + side)

        set_xy("q0", 0.65, 0.35)
        set_xy("q1", 0.65 + side, 0.35)
        set_xy("q2", 0.65 + side, 0.35 + side)
        set_xy("sh_free", 0.65, 0.35 + side)

        # Layer 1 faces: e1 shares sh_vert (stays vertical), e3 shares sh_free (tilted by 0.015 < dz*tan(35)).
        vx, vy = 0.15 + side, 0.35 + side
        set_xy("p5", vx + side, vy)
        set_xy("p3", vx + side, vy + side)
        set_xy("p4", vx, vy + side)

        fx, fy = 0.65, 0.35 + side
        set_xy("q3", fx + side, fy)
        set_xy("q4", fx + side, fy + side)
        set_xy("q5", fx, fy + side)

        k_ref = 2
        delta_vis = canonical_z_step(k_ref)  # 0.055; 0.055 * tan(35) ~ 0.0385
        # Gentle oblique shift of sh_free on layer 1 (+0.015 in x, alpha ~ 15.2 deg <= 35 deg).
        cur = attach_layer_node_coords(
            cur,
            {1: {"sh_free": (fx + 0.015, fy), "q3": (fx + 0.015 + side, fy),
                 "q4": (fx + 0.015 + side, fy + side), "q5": (fx + 0.015, fy + side)}},
        )
        cur["z_spacing"] = {"mode": "uniform", "z_step_ratio": delta_vis}
        vert_fixed = [("sh_vert", 0), ("sh_vert", 1)]
        return ref, cur, k_ref, delta_vis, vert_fixed

    def test_five_invariants_pass_and_detect_every_violation(self):
        ref, cur, k_ref, delta_vis, vert_fixed = self._build_valid_five_invariant_fixture()

        # Baseline valid selective-oblique layout MUST PASS all 5 invariants.
        ok = evaluate_five_invariants(
            ref, cur, mode="free", k_ref=k_ref, delta_vis=delta_vis,
            alpha_cap_deg=35.0, tau_layer=0.22, vert_fixed_instances=vert_fixed,
        )
        self.assertTrue(ok["passed"], msg=f"Expected PASS, got violations: {ok['violations']}")
        for i in range(1, 6):
            self.assertTrue(ok["invariants"][f"invariant_{i}"]["passed"])

        # 1. Invariant 1 violation: layer coordinate escapes [0, 1]^2.
        bad1 = copy.deepcopy(cur)
        bad1["layer_node_coords"]["1"]["q3"] = [1.05, bad1["layer_node_coords"]["1"]["q3"][1]]
        r1 = evaluate_five_invariants(
            ref, bad1, mode="free", k_ref=k_ref, delta_vis=delta_vis, vert_fixed_instances=vert_fixed,
        )
        self.assertFalse(r1["passed"])
        self.assertFalse(r1["invariants"]["invariant_1"]["passed"])

        # 2a. Invariant 2 violation: shrink face e2 below 0.45 * r_star.
        bad2a = copy.deepcopy(cur)
        nidx = {n["id"]: i for i, n in enumerate(bad2a["nodes"])}
        for nid, dx, dy in (("q0", 0.0, 0.0), ("q1", 0.02, 0.0), ("q2", 0.02, 0.02), ("sh_free", 0.0, 0.02)):
            bad2a["nodes"][nidx[nid]]["x"] = 0.65 + dx
            bad2a["nodes"][nidx[nid]]["y"] = 0.35 + dy
        r2a = evaluate_five_invariants(
            ref, bad2a, mode="free", k_ref=k_ref, delta_vis=delta_vis, vert_fixed_instances=vert_fixed,
        )
        self.assertFalse(r2a["passed"])
        self.assertFalse(r2a["invariants"]["invariant_2"]["passed"])
        self.assertGreater(r2a["invariants"]["invariant_2"]["indiv_min_violations"], 0)

        # 2b. Invariant 2 violation: same-layer minimum vertex distance < 0.12 * r_base.
        bad2b = copy.deepcopy(cur)
        # Move q0 (layer 0) very close (0.002) to p1 (layer 0).
        p1_x = bad2b["nodes"][nidx["p1"]]["x"]
        p1_y = bad2b["nodes"][nidx["p1"]]["y"]
        bad2b["nodes"][nidx["q0"]]["x"] = p1_x + 0.002
        bad2b["nodes"][nidx["q0"]]["y"] = p1_y
        r2b = evaluate_five_invariants(
            ref, bad2b, mode="free", k_ref=k_ref, delta_vis=delta_vis, vert_fixed_instances=vert_fixed,
        )
        self.assertFalse(r2b["passed"])
        self.assertFalse(r2b["invariants"]["invariant_2"]["passed"])
        self.assertLess(
            r2b["invariants"]["invariant_2"]["same_layer_min_vertex_distance"],
            r2b["invariants"]["invariant_2"]["same_layer_min_vertex_distance_required"],
        )

        # 3a. Invariant 3 violation: same-layer overlap induced by layer_node_coords shift.
        bad3a = copy.deepcopy(cur)
        # Shift e3 (layer 1) left on top of e1 (layer 1).
        vx = bad3a["nodes"][nidx["sh_vert"]]["x"]
        vy = bad3a["nodes"][nidx["sh_vert"]]["y"]
        bad3a["layer_node_coords"]["1"]["sh_free"] = [vx + 0.02, vy + 0.02]
        bad3a["layer_node_coords"]["1"]["q3"] = [vx + 0.14, vy + 0.02]
        bad3a["layer_node_coords"]["1"]["q4"] = [vx + 0.14, vy + 0.14]
        bad3a["layer_node_coords"]["1"]["q5"] = [vx + 0.02, vy + 0.14]
        r3a = evaluate_five_invariants(
            ref, bad3a, mode="free", k_ref=k_ref, delta_vis=delta_vis, vert_fixed_instances=vert_fixed,
        )
        self.assertFalse(r3a["passed"])
        self.assertFalse(r3a["invariants"]["invariant_3"]["passed"])
        self.assertGreater(r3a["invariants"]["invariant_3"]["same_layer_overlap_violations"], 0)

        # 3b. Invariant 3 violation: self-intersection (bowtie) and CW winding.
        bad3b = copy.deepcopy(cur)
        e0n = bad3b["hyperedges"][0]["nodes"]
        bad3b["hyperedges"][0]["nodes"] = [e0n[0], e0n[2], e0n[1], e0n[3]]
        r3b = evaluate_five_invariants(
            ref, bad3b, mode="free", k_ref=k_ref, delta_vis=delta_vis, vert_fixed_instances=vert_fixed,
        )
        self.assertFalse(r3b["passed"])
        self.assertGreater(r3b["invariants"]["invariant_3"]["self_intersection_count"], 0)

        bad3c = copy.deepcopy(cur)
        bad3c["hyperedges"][0]["nodes"] = list(reversed(bad3c["hyperedges"][0]["nodes"]))
        r3c = evaluate_five_invariants(
            ref, bad3c, mode="free", k_ref=k_ref, delta_vis=delta_vis, vert_fixed_instances=vert_fixed,
        )
        self.assertFalse(r3c["passed"])
        self.assertGreater(r3c["invariants"]["invariant_3"]["non_ccw_face_count"], 0)

        # 4. Invariant 4 violation: mismatched delta_vis and non-monotonic layer_heights.
        r4a = evaluate_five_invariants(
            ref, cur, mode="free", k_ref=k_ref, delta_vis=delta_vis * 1.4, vert_fixed_instances=vert_fixed,
        )
        self.assertFalse(r4a["passed"])
        self.assertFalse(r4a["invariants"]["invariant_4"]["passed"])

        r4b = evaluate_five_invariants(
            ref, cur, mode="free", k_ref=k_ref, delta_vis=delta_vis,
            layer_heights=[0.0, -0.5], vert_fixed_instances=vert_fixed,
        )
        self.assertFalse(r4b["passed"])
        self.assertFalse(r4b["invariants"]["invariant_4"]["passed"])

        # 5a. Invariant 5 violation: tilt angle exceeds alpha_cap=35 deg (0.08 / 0.055 -> ~55.5 deg).
        bad5a = copy.deepcopy(cur)
        fx = bad5a["nodes"][nidx["sh_free"]]["x"]
        fy = bad5a["nodes"][nidx["sh_free"]]["y"]
        bad5a["layer_node_coords"]["1"]["sh_free"] = [fx + 0.08, fy]
        r5a = evaluate_five_invariants(
            ref, bad5a, mode="free", k_ref=k_ref, delta_vis=delta_vis,
            alpha_cap_deg=35.0, tau_layer=0.22, vert_fixed_instances=vert_fixed,
        )
        self.assertFalse(r5a["passed"])
        self.assertFalse(r5a["invariants"]["invariant_5"]["passed"])
        self.assertGreater(r5a["invariants"]["invariant_5"]["tilt_violation_count"], 0)

        # 5b. Invariant 5 violation: shift exceeds tau_layer=0.01 (even though tilt <= 35 deg).
        r5b = evaluate_five_invariants(
            ref, cur, mode="free", k_ref=k_ref, delta_vis=delta_vis,
            alpha_cap_deg=35.0, tau_layer=0.01, vert_fixed_instances=vert_fixed,
        )
        self.assertFalse(r5b["passed"])
        self.assertFalse(r5b["invariants"]["invariant_5"]["passed"])
        self.assertGreater(r5b["invariants"]["invariant_5"]["shift_violation_count"], 0)

        # 5c. Invariant 5 violation: I_vert fixed instance moved from P^base.
        bad5c = copy.deepcopy(cur)
        bad5c["layer_node_coords"]["1"]["sh_vert"] = [
            bad5c["nodes"][nidx["sh_vert"]]["x"] + 0.005,
            bad5c["nodes"][nidx["sh_vert"]]["y"],
        ]
        r5c = evaluate_five_invariants(
            ref, bad5c, mode="free", k_ref=k_ref, delta_vis=delta_vis,
            alpha_cap_deg=35.0, tau_layer=0.22, vert_fixed_instances=vert_fixed,
        )
        self.assertFalse(r5c["passed"])
        self.assertFalse(r5c["invariants"]["invariant_5"]["passed"])
        self.assertGreater(r5c["invariants"]["invariant_5"]["vert_fixed_violation_count"], 0)


if __name__ == "__main__":
    unittest.main()
