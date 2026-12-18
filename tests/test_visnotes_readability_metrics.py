"""Unit tests for Phase 1A readability metrics, two-tier fairness, triple bounds,
and exact SearchInputV4 (proj_mode=0) 4-azimuth window contour-crossing integration.
"""

from __future__ import annotations

import copy
import json
import math
from pathlib import Path
import unittest

import numpy as np

from experiments.visnotes_readability_metrics import (
    compute_canvas_coverage_metrics,
    compute_same_layer_clearance_and_ink,
    compute_shape_quality_metrics,
    compute_target_face_scales,
    compute_triple_geometric_bounds,
    compute_window_crossing_table,
    count_25d_contour_crossings,
    count_2d_contour_crossings,
    evaluate_goldilocks_fairness,
    evaluate_readability_metrics,
    evaluate_window_crossing_penalty,
    normalize_to_unit_canvas,
    solve_adaptive_z_spacing_with_crossings,
    solve_z_with_canopy_and_crossings,
)
from experiments.visnotes_visibility import (
    PROJ_ELEVATION,
    canonical_z_step,
    compute_gap_pillars,
    compute_physical_pillar_length,
)
from solve_layers_compact import DEFAULT_LIBRARY, _supports_v4_native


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


def _regular_polygon_coords(cx: float, cy: float, radius: float, k: int, angle0: float = 0.0) -> list[tuple[float, float]]:
    return [
        (
            cx + radius * math.cos(angle0 + 2.0 * math.pi * i / k),
            cy + radius * math.sin(angle0 + 2.0 * math.pi * i / k),
        )
        for i in range(k)
    ]


def _make_poly_graph(
    polys: list[tuple[list[tuple[float, float]], int]],
    *,
    anchors: bool = True,
) -> dict:
    """Create a hypergraph from lists of (CCW_coords, layer) with optional [0, 1]^2 anchors."""
    nodes = []
    if anchors:
        nodes.append({"id": "anc0", "x": 0.0, "y": 0.0})
        nodes.append({"id": "anc1", "x": 1.0, "y": 1.0})
    hyperedges = []
    nid_counter = 0
    for idx, (coords, layer) in enumerate(polys):
        nids = []
        for x, y in coords:
            nid = f"v{nid_counter}"
            nid_counter += 1
            nodes.append({"id": nid, "x": float(x), "y": float(y)})
            nids.append(nid)
        hyperedges.append({"id": f"e{idx}", "nodes": nids, "layer": int(layer)})
    return {"nodes": nodes, "hyperedges": hyperedges}


class TestCanvasAndTargetScales(unittest.TestCase):
    def test_unit_canvas_normalization_and_target_scales(self):
        raw = {
            "nodes": [
                {"id": 0, "x": -200.0, "y": 10.0},
                {"id": 1, "x": 600.0, "y": 10.0},
                {"id": 2, "x": 600.0, "y": 210.0},
                {"id": 3, "x": -200.0, "y": 210.0},
            ],
            "hyperedges": [
                {"id": "e0", "nodes": [0, 1, 2, 3]},
                {"id": "e1", "nodes": [0, 1]},  # non-face 2-edge
            ],
        }
        snapshot = copy.deepcopy(raw)
        norm = normalize_to_unit_canvas(raw, margin=0.0)
        self.assertEqual(raw, snapshot)

        xs = [n["x"] for n in norm["nodes"]]
        ys = [n["y"] for n in norm["nodes"]]
        self.assertAlmostEqual(min(xs), 0.0, places=14)
        self.assertAlmostEqual(max(xs), 1.0, places=14)
        # Aspect ratio 800 x 200 -> 1.0 x 0.25 centered at y = 0.5.
        self.assertAlmostEqual(max(ys) - min(ys), 0.25, places=14)
        self.assertAlmostEqual(0.5 * (min(ys) + max(ys)), 0.5, places=14)

        norm_m = normalize_to_unit_canvas(raw, margin=0.03)
        xs_m = [n["x"] for n in norm_m["nodes"]]
        self.assertAlmostEqual(min(xs_m), 0.03, places=14)
        self.assertAlmostEqual(max(xs_m), 0.97, places=14)

        # Target scales are strictly coordinate-independent.
        s_raw = compute_target_face_scales(raw)
        s_norm = compute_target_face_scales(norm)
        self.assertEqual(s_raw["n_faces"], 1)
        np.testing.assert_allclose(s_raw["r_star"], s_norm["r_star"], atol=1e-15)
        np.testing.assert_allclose(s_raw["area_star"], s_norm["area_star"], atol=1e-15)
        self.assertEqual(s_raw["r_star"][1], 0.0)

        # Verify §2.2 analytical examples: |F|=126 (Marseilles, ~0.0463) and |F|=1228 (Vispubdata, ~0.0203).
        for n_f, expected_eta, expected_r_4dp in ((126, 0.85, 0.0463), (1228, 0.0013 * 1228, 0.0203)):
            dummy = {
                "nodes": [{"id": i, "x": float(i), "y": 0.0} for i in range(4)],
                "hyperedges": [{"id": f"f{i}", "nodes": [0, 1, 2, 3]} for i in range(n_f)],
            }
            sc = compute_target_face_scales(dummy)
            expected_r_base = math.sqrt(expected_eta / (math.pi * n_f))
            self.assertAlmostEqual(sc["eta_fill"], expected_eta, places=14)
            self.assertAlmostEqual(sc["r_base"], expected_r_base, places=14)
            self.assertAlmostEqual(sc["r_base"], expected_r_4dp, places=4)
            # Circumradius formula satisfies 0.5 * k * R*^2 * sin(2*pi/k) == A*.
            k = 4
            area_from_R = 0.5 * k * (sc["R_star"][0] ** 2) * math.sin(2.0 * math.pi / k)
            self.assertAlmostEqual(area_from_R, sc["area_star"][0], places=14)


class TestTwoTierGoldilocksFairness(unittest.TestCase):
    def _build_vispubdata_like_collapsed_input(self) -> tuple[dict, int]:
        """Build a graph with 2.8x whisker BBox inflation and tiny collapsed core faces."""
        nodes = [
            # Distant whiskers inflating BBox to [0, 2.8] x [0, 2.8]
            {"id": "w0", "x": 0.0, "y": 0.0},
            {"id": "w1", "x": 2.8, "y": 2.8},
        ]
        hyperedges = []
        nid = 0
        # 8 tiny core faces clustered around (1.4, 1.4) with radius ~0.004 in unit canvas
        for idx in range(8):
            cx = 1.35 + 0.03 * (idx % 4)
            cy = 1.35 + 0.03 * (idx // 4)
            pts = _regular_polygon_coords(cx, cy, radius=0.011, k=4)
            e_nids = []
            for x, y in pts:
                vid = f"c{nid}"
                nid += 1
                nodes.append({"id": vid, "x": x, "y": y})
                e_nids.append(vid)
            hyperedges.append({"id": f"f{idx}", "nodes": e_nids, "layer": 0})
        return {"nodes": nodes, "hyperedges": hyperedges}, 4

    def test_fixed_anchored_pass_tiny_input_while_free_blocks_shrink_cheating(self):
        ref_raw, k_ref = self._build_vispubdata_like_collapsed_input()
        ref_norm = normalize_to_unit_canvas(ref_raw, margin=0.0)
        delta_vis = canonical_z_step(k_ref)

        # 1. Fixed-XY on collapsed Vispubdata-like input MUST PASS (no 0% freeze bug!).
        res_fixed = evaluate_goldilocks_fairness(
            ref_raw, ref_norm, mode="fixed", k_ref=k_ref, delta_vis=delta_vis,
        )
        self.assertTrue(res_fixed["passed"], msg=f"Fixed failed: {res_fixed['violations']}")

        # 2. Anchored-2.5D within tau=0.05 with slight valid nudge MUST PASS.
        anchored_ok = copy.deepcopy(ref_norm)
        for node in anchored_ok["nodes"]:
            if str(node["id"]).startswith("c"):
                node["x"] += 0.01
        res_anc = evaluate_goldilocks_fairness(
            ref_raw, anchored_ok, mode="anchored", tau=0.05, k_ref=k_ref, delta_vis=delta_vis,
        )
        self.assertTrue(res_anc["passed"], msg=f"Anchored failed: {res_anc['violations']}")

        # 3. Anchored-2.5D exceeding tau MUST FAIL Invariant 1.
        res_anc_fail = evaluate_goldilocks_fairness(
            ref_raw, anchored_ok, mode="anchored", tau=0.005, k_ref=k_ref, delta_vis=delta_vis,
        )
        self.assertFalse(res_anc_fail["passed"])
        self.assertFalse(res_anc_fail["invariants"]["invariant_1"]["passed"])

        # 4. Free-2.5D MUST REJECT collapsed input (prevents shrink-cheating!).
        res_free_collapsed = evaluate_goldilocks_fairness(
            ref_raw, ref_norm, mode="free", k_ref=k_ref, delta_vis=delta_vis,
        )
        self.assertFalse(res_free_collapsed["passed"])
        self.assertFalse(res_free_collapsed["invariants"]["invariant_2"]["passed"])

        # 5. Free-2.5D with unfolded target-size regular polygons MUST PASS all 4 invariants.
        scales = compute_target_face_scales(ref_norm)
        unfolded = copy.deepcopy(ref_norm)
        node_idx = {n["id"]: i for i, n in enumerate(unfolded["nodes"])}
        unfolded["nodes"][node_idx["w0"]]["x"] = 0.05
        unfolded["nodes"][node_idx["w0"]]["y"] = 0.05
        unfolded["nodes"][node_idx["w1"]]["x"] = 0.95
        unfolded["nodes"][node_idx["w1"]]["y"] = 0.95
        for fidx, edge in enumerate(unfolded["hyperedges"]):
            cx = 0.18 + 0.21 * (fidx % 4)
            cy = 0.30 + 0.40 * (fidx // 4)
            R_target = float(scales["R_star"][fidx])
            pts = _regular_polygon_coords(cx, cy, radius=R_target, k=len(edge["nodes"]))
            for vid, (x, y) in zip(edge["nodes"], pts, strict=True):
                unfolded["nodes"][node_idx[vid]]["x"] = x
                unfolded["nodes"][node_idx[vid]]["y"] = y
        res_free_ok = evaluate_goldilocks_fairness(
            ref_raw, unfolded, mode="free", k_ref=k_ref, delta_vis=delta_vis,
        )
        self.assertTrue(res_free_ok["passed"], msg=f"Free unfolded failed: {res_free_ok['violations']}")

        # 6. Free-2.5D shrinking a single face below 0.45 * r_f* MUST FAIL.
        shrunk_one = copy.deepcopy(unfolded)
        e0 = shrunk_one["hyperedges"][0]
        pts_tiny = _regular_polygon_coords(0.18, 0.30, radius=0.20 * float(scales["R_star"][0]), k=4)
        for vid, (x, y) in zip(e0["nodes"], pts_tiny, strict=True):
            shrunk_one["nodes"][node_idx[vid]]["x"] = x
            shrunk_one["nodes"][node_idx[vid]]["y"] = y
        res_shrunk = evaluate_goldilocks_fairness(
            ref_raw, shrunk_one, mode="free", k_ref=k_ref, delta_vis=delta_vis,
        )
        self.assertFalse(res_shrunk["passed"])
        self.assertGreater(res_shrunk["invariants"]["invariant_2"]["indiv_min_violations"], 0)

        # 7. Invariant 3 rejects self-intersection (bowtie), CW winding, and altered membership.
        bowtie = copy.deepcopy(unfolded)
        n0, n1, n2, n3 = bowtie["hyperedges"][0]["nodes"]
        bowtie["hyperedges"][0]["nodes"] = [n0, n2, n1, n3]
        res_bowtie = evaluate_goldilocks_fairness(
            ref_raw, bowtie, mode="free", k_ref=k_ref, delta_vis=delta_vis,
        )
        self.assertFalse(res_bowtie["passed"])
        self.assertFalse(res_bowtie["invariants"]["invariant_3"]["passed"])
        self.assertGreater(res_bowtie["invariants"]["invariant_3"]["self_intersection_count"], 0)

        cw_flip = copy.deepcopy(unfolded)
        cw_flip["hyperedges"][0]["nodes"] = list(reversed(cw_flip["hyperedges"][0]["nodes"]))
        res_cw = evaluate_goldilocks_fairness(
            ref_raw, cw_flip, mode="free", k_ref=k_ref, delta_vis=delta_vis,
        )
        self.assertFalse(res_cw["passed"])
        self.assertGreater(res_cw["invariants"]["invariant_3"]["non_ccw_face_count"], 0)

        # 8. Invariant 4 rejects mismatched delta_vis.
        res_bad_z = evaluate_goldilocks_fairness(
            ref_raw, unfolded, mode="free", k_ref=k_ref, delta_vis=delta_vis * 1.5,
        )
        self.assertFalse(res_bad_z["passed"])
        self.assertFalse(res_bad_z["invariants"]["invariant_4"]["passed"])


class TestTripleGeometricBounds(unittest.TestCase):
    def test_12_petal_hub_angular_bound_and_regime_classification(self):
        # 12 quadrilaterals sharing one hub vertex, initially stacked in one quadrant (omega_0 = 12).
        nodes = [
            {"id": "anc0", "x": 0.0, "y": 0.0},
            {"id": "anc1", "x": 1.0, "y": 1.0},
            {"id": "hub", "x": 0.5, "y": 0.5},
        ]
        hyperedges = []
        vid = 0
        for i in range(12):
            # Slight angular jitter so all 12 overlap each other -> omega_0 == 12.
            ang = 0.02 * i
            p1 = (0.5 + 0.20 * math.cos(ang), 0.5 + 0.20 * math.sin(ang))
            p2 = (0.5 + 0.28 * math.cos(ang + 0.45), 0.5 + 0.28 * math.sin(ang + 0.45))
            p3 = (0.5 + 0.20 * math.cos(ang + 0.90), 0.5 + 0.20 * math.sin(ang + 0.90))
            nids = ["hub"]
            for x, y in (p1, p2, p3):
                name = f"p{vid}"
                vid += 1
                nodes.append({"id": name, "x": x, "y": y})
                nids.append(name)
            hyperedges.append({"id": f"petal{i}", "nodes": nids})

        data = {"nodes": nodes, "hyperedges": hyperedges}
        bounds = compute_triple_geometric_bounds(data, rho_theta=0.70)
        # 12 quads: regular angle sum = 12 * 90 deg = 1080 deg -> 3 layers.
        # rho_theta=0.70: 12 * 63 deg = 756 deg -> ceil(756/360) = 3 layers.
        self.assertEqual(bounds["k_ang_regular"], 3)
        self.assertEqual(bounds["k_ang"], 3)
        self.assertEqual(bounds["bottleneck_vertex_id"], "hub")
        self.assertEqual(bounds["max_face_degree"], 12)
        self.assertEqual(bounds["omega_sh_conv"], 1)
        self.assertEqual(bounds["omega_0"], 12)
        self.assertEqual(bounds["regime"], "Regime I")

    def test_convex_3shared_clique_lower_bound(self):
        # 4 convex quadrilaterals all sharing the same 3 vertices {a, b, c} -> C_sh = K_4.
        nodes = [
            {"id": "a", "x": 0.2, "y": 0.2},
            {"id": "b", "x": 0.6, "y": 0.2},
            {"id": "c", "x": 0.4, "y": 0.5},
            {"id": "d0", "x": 0.40, "y": 0.70},
            {"id": "d1", "x": 0.45, "y": 0.75},
            {"id": "d2", "x": 0.35, "y": 0.80},
            {"id": "d3", "x": 0.50, "y": 0.85},
        ]
        hyperedges = [
            {"id": f"q{i}", "nodes": ["a", "b", f"d{i}", "c"]} for i in range(4)
        ]
        bounds = compute_triple_geometric_bounds({"nodes": nodes, "hyperedges": hyperedges})
        self.assertEqual(bounds["omega_sh_conv"], 4)
        self.assertTrue(bounds["omega_sh_is_exact"])
        self.assertEqual(len(bounds["omega_sh_witness"]), 4)
        self.assertEqual(bounds["convex_lower_bound"], 4)

    def test_regime_ii_high_degree_hub_and_regime_iii_sparse(self):
        # Regime II: 40 quads on one hub -> k_ang_regular = 10 >= 8.
        nodes = [{"id": "hub", "x": 0.5, "y": 0.5}]
        hyperedges = []
        vid = 0
        for i in range(40):
            ang = 2.0 * math.pi * i / 40.0
            nids = ["hub"]
            for da, rad in ((0.0, 0.1), (0.3, 0.14), (0.6, 0.1)):
                name = f"u{vid}"
                vid += 1
                nodes.append({"id": name, "x": 0.5 + rad * math.cos(ang + da), "y": 0.5 + rad * math.sin(ang + da)})
                nids.append(name)
            hyperedges.append({"id": f"h{i}", "nodes": nids})
        b_ii = compute_triple_geometric_bounds({"nodes": nodes, "hyperedges": hyperedges})
        self.assertEqual(b_ii["k_ang_regular"], 10)
        self.assertEqual(b_ii["regime"], "Regime II")

        # Regime III: 2 disjoint squares -> omega_0 = 1, k_ang = 1.
        sparse = _make_poly_graph([
            ([(0.1, 0.1), (0.3, 0.1), (0.3, 0.3), (0.1, 0.3)], 0),
            ([(0.6, 0.6), (0.8, 0.6), (0.8, 0.8), (0.6, 0.8)], 0),
        ])
        b_iii = compute_triple_geometric_bounds(sparse)
        self.assertEqual(b_iii["omega_0"], 1)
        self.assertEqual(b_iii["regime"], "Regime III")


class TestSixReadabilityMetrics(unittest.TestCase):
    def test_2d_crossings_exclude_shared_endpoints_and_count_exact_intersections(self):
        # 1. Two overlapping squares -> exactly 2 contour crossings.
        ov_sq = _make_poly_graph([
            ([(0.1, 0.1), (0.5, 0.1), (0.5, 0.5), (0.1, 0.5)], 0),
            ([(0.3, 0.3), (0.7, 0.3), (0.7, 0.7), (0.3, 0.7)], 1),
        ])
        self.assertEqual(count_2d_contour_crossings(ov_sq)["contour_crossings_2d"], 2)

        # 2. Two edge-adjacent squares sharing an edge -> 0 crossings.
        adj_sq = {
            "nodes": [
                {"id": 0, "x": 0.0, "y": 0.0}, {"id": 1, "x": 1.0, "y": 1.0},
                {"id": 2, "x": 0.1, "y": 0.1}, {"id": 3, "x": 0.3, "y": 0.1},
                {"id": 4, "x": 0.3, "y": 0.3}, {"id": 5, "x": 0.1, "y": 0.3},
                {"id": 6, "x": 0.5, "y": 0.1}, {"id": 7, "x": 0.5, "y": 0.3},
            ],
            "hyperedges": [
                {"id": "e0", "nodes": [2, 3, 4, 5], "layer": 0},
                {"id": "e1", "nodes": [3, 6, 7, 4], "layer": 0},
            ],
        }
        self.assertEqual(count_2d_contour_crossings(adj_sq)["contour_crossings_2d"], 0)

        # 3. Two fan triangles sharing 1 vertex -> 0 crossings.
        fan = {
            "nodes": [
                {"id": 0, "x": 0.0, "y": 0.0}, {"id": 1, "x": 1.0, "y": 1.0},
                {"id": "h", "x": 0.5, "y": 0.5},
                {"id": "a", "x": 0.7, "y": 0.5}, {"id": "b", "x": 0.5, "y": 0.7},
                {"id": "c", "x": 0.3, "y": 0.5}, {"id": "d", "x": 0.5, "y": 0.3},
            ],
            "hyperedges": [
                {"id": "t0", "nodes": ["h", "a", "b"], "layer": 0},
                {"id": "t1", "nodes": ["h", "c", "d"], "layer": 0},
            ],
        }
        self.assertEqual(count_2d_contour_crossings(fan)["contour_crossings_2d"], 0)

    def test_canvas_coverage_shape_quality_clearance_and_ink_analytical(self):
        # Exact quadrant square [0, 0.5]^2 inside [0, 1]^2 -> coverage == 0.25 exactly at res=256.
        quad = _make_poly_graph([([(0.0, 0.0), (0.5, 0.0), (0.5, 0.5), (0.0, 0.5)], 0)])
        cov = compute_canvas_coverage_metrics(quad, grid_n=16, raster_res=256)
        self.assertAlmostEqual(cov["canvas_coverage_ratio"], 0.25, places=12)
        self.assertAlmostEqual(cov["empty_cell_ratio_16x16"], 255.0 / 256.0, places=12)
        self.assertAlmostEqual(cov["top15_area_face_concentration"], 1.0, places=12)

        # Shape quality on regular square (side 0.2 -> area 0.04).
        sq = _make_poly_graph([([(0.1, 0.1), (0.3, 0.1), (0.3, 0.3), (0.1, 0.3)], 0)])
        sh_sq = compute_shape_quality_metrics(sq, figure_width_pt=113.0, stroke_width_pt=0.50)
        expected_r_pt = 113.0 * math.sqrt(0.04 / math.pi)
        self.assertAlmostEqual(sh_sq["median_radius_pt"], expected_r_pt, places=12)
        self.assertAlmostEqual(sh_sq["stroke_coalescence_ratio"], expected_r_pt / 0.50, places=12)
        self.assertAlmostEqual(sh_sq["min_angle_p10_deg"], 90.0, places=11)
        self.assertAlmostEqual(sh_sq["mean_solidity"], 1.0, places=12)
        self.assertAlmostEqual(sh_sq["iso_mean"], 1.0, places=12)
        self.assertAlmostEqual(sh_sq["non_convex_ratio"], 0.0, places=12)
        self.assertEqual(sh_sq["self_intersection_count"], 0)

        # Non-convex L-shape and 30-60-90 triangle.
        l_shape = [(0.1, 0.1), (0.5, 0.1), (0.5, 0.3), (0.3, 0.3), (0.3, 0.5), (0.1, 0.5)]
        sh_l = compute_shape_quality_metrics(_make_poly_graph([(l_shape, 0)]))
        self.assertAlmostEqual(sh_l["non_convex_ratio"], 1.0, places=12)
        self.assertAlmostEqual(sh_l["mean_solidity"], 0.12 / 0.14, places=12)
        self.assertAlmostEqual(sh_l["min_angle_p10_deg"], 90.0, places=11)

        tri30 = [(0.1, 0.1), (0.1 + math.sqrt(3.0) * 0.2, 0.1), (0.1, 0.3)]
        sh_t = compute_shape_quality_metrics(_make_poly_graph([(tri30, 0)]))
        self.assertAlmostEqual(sh_t["min_angle_p10_deg"], 30.0, places=10)

        # Same-layer non-sharing clearance == 0.20 exactly, plus exact pillar ink length.
        two_same_plus_pillar = {
            "nodes": [
                {"id": "anc0", "x": 0.0, "y": 0.0}, {"id": "anc1", "x": 1.0, "y": 1.0},
                {"id": 0, "x": 0.1, "y": 0.1}, {"id": 1, "x": 0.3, "y": 0.1},
                {"id": 2, "x": 0.3, "y": 0.3}, {"id": 3, "x": 0.1, "y": 0.3},
                {"id": 4, "x": 0.5, "y": 0.1}, {"id": 5, "x": 0.7, "y": 0.1},
                {"id": 6, "x": 0.7, "y": 0.3}, {"id": 7, "x": 0.5, "y": 0.3},
                {"id": 8, "x": 0.1, "y": 0.5}, {"id": 9, "x": 0.3, "y": 0.5},
            ],
            "hyperedges": [
                {"id": "e0", "nodes": [0, 1, 2, 3], "layer": 0},
                {"id": "e1", "nodes": [4, 5, 6, 7], "layer": 0},
                {"id": "e2", "nodes": [3, 2, 9, 8], "layer": 2},  # shares nodes 2, 3 -> B_phys = 2 + 2 = 4
            ],
        }
        delta_vis = 0.04
        clr = compute_same_layer_clearance_and_ink(
            two_same_plus_pillar, [0, 0, 2], delta_vis=delta_vis,
        )
        self.assertAlmostEqual(clr["same_layer_min_clearance_median"], 0.20, places=12)
        expected_pillar_ink = 4.0 * math.cos(math.radians(PROJ_ELEVATION)) * delta_vis
        self.assertAlmostEqual(clr["pillar_ink_length"], expected_pillar_ink, places=12)
        self.assertAlmostEqual(
            clr["pillar_to_contour_ink_ratio"],
            clr["pillar_ink_length"] / clr["contour_ink_length"],
            places=12,
        )

        # Full evaluate_readability_metrics wrapper consistency check.
        full = evaluate_readability_metrics(
            two_same_plus_pillar, [0, 0, 2], delta_vis=delta_vis, ref_data=two_same_plus_pillar,
        )
        self.assertEqual(full["contour_crossings_2d"], 0)
        self.assertAlmostEqual(full["same_layer_min_clearance_median"], 0.20, places=12)
        self.assertAlmostEqual(full["contour_crossings_2d_reduction_pct"], 0.0, places=12)


class TestSearchInputV4WindowCrossingsParity(unittest.TestCase):
    def _build_multi_layer_test_graph(self) -> dict:
        """Build an 8-face multi-layer hypergraph with overlaps, shared hubs, and free faces."""
        nodes = [
            {"id": "anc0", "x": 0.0, "y": 0.0},
            {"id": "anc1", "x": 1.0, "y": 1.0},
            {"id": "h0", "x": 0.45, "y": 0.45},
            {"id": "h1", "x": 0.55, "y": 0.50},
        ]
        hyperedges = []
        vid = 0

        # 6 overlapping faces around center (forms a dense stack K >= 6) + 2 partially overlapping faces.
        centers = [
            (0.42, 0.42, 0.16, 4, ["h0"]),
            (0.46, 0.44, 0.18, 4, ["h0"]),
            (0.50, 0.46, 0.15, 4, ["h1"]),
            (0.48, 0.50, 0.17, 4, ["h0", "h1"]),
            (0.44, 0.48, 0.14, 3, ["h1"]),
            (0.52, 0.44, 0.16, 4, []),
            (0.58, 0.54, 0.15, 4, ["h1"]),
            (0.35, 0.38, 0.15, 4, []),
        ]
        for idx, (cx, cy, rad, n_pts, shared_ids) in enumerate(centers):
            ring_pts = _regular_polygon_coords(cx, cy, rad, n_pts, angle0=0.25 * idx)
            e_nids = list(shared_ids)
            for x, y in ring_pts[len(shared_ids):]:
                name = f"u{vid}"
                vid += 1
                nodes.append({"id": name, "x": x, "y": y})
                e_nids.append(name)
            # Order CCW around centroid so all faces are simple CCW polygons.
            pts_arr = np.array(
                [
                    next((n["x"], n["y"]) for n in nodes if n["id"] == nid)
                    for nid in e_nids
                ],
                dtype=np.float64,
            )
            cxy = pts_arr.mean(axis=0)
            angs = np.arctan2(pts_arr[:, 1] - cxy[1], pts_arr[:, 0] - cxy[0])
            order = np.argsort(angs)
            ordered_nids = [e_nids[int(o)] for o in order]
            hyperedges.append({"id": f"e{idx}", "nodes": ordered_nids})
        return {"nodes": nodes, "hyperedges": hyperedges}

    def test_window_crossing_table_symmetry_and_matches_25d_metrics(self):
        data = self._build_multi_layer_test_graph()
        layers = np.array([0, 1, 2, 3, 4, 5, 6, 7], dtype=np.int64)
        cap = 8
        delta_vis = canonical_z_step(cap)
        w_vis = 3

        tbl = compute_window_crossing_table(data, cap, delta_vis, w_vis=w_vis)
        self.assertGreater(len(tbl["pair_a"]), 0)
        # Strict contract: d == 0 and d > w_vis columns must be identically zero.
        self.assertTrue(np.all(tbl["table"][:, 0] == 0))
        self.assertTrue(np.all(tbl["table"][:, w_vis + 1:] == 0))

        raw_sum, mean_xing = evaluate_window_crossing_penalty(tbl, layers, lambda_xing=1.0)
        self.assertGreater(raw_sum, 0)

        # 180-deg reflection symmetry: reversing Z order produces the exact same 4-az crossing sum.
        rev_layers = (cap - 1) - layers
        raw_sum_rev, mean_xing_rev = evaluate_window_crossing_penalty(tbl, rev_layers, lambda_xing=1.0)
        self.assertEqual(raw_sum, raw_sum_rev)
        self.assertAlmostEqual(mean_xing, mean_xing_rev, places=15)

        # Exact match with independent 2.5D readability evaluator on uniform heights.
        m25 = count_25d_contour_crossings(data, layers, None, delta_vis=delta_vis, w_vis=w_vis)
        self.assertAlmostEqual(mean_xing, m25["contour_crossings_25d_window"], places=12)

        # Pairs separated by > w_vis contribute 0 window crossings.
        far_layers = np.array([0, 6], dtype=np.int64)
        two_sq = _make_poly_graph([
            ([(0.2, 0.2), (0.6, 0.2), (0.6, 0.6), (0.2, 0.6)], 0),
            ([(0.3, 0.3), (0.7, 0.3), (0.7, 0.7), (0.3, 0.7)], 6),
        ])
        tbl_far = compute_window_crossing_table(two_sq, cap=7, delta_vis=0.03, w_vis=5)
        self.assertEqual(evaluate_window_crossing_penalty(tbl_far, far_layers, lambda_xing=1.0)[0], 0)
        m25_far = count_25d_contour_crossings(two_sq, far_layers, None, delta_vis=0.03, w_vis=5)
        self.assertAlmostEqual(m25_far["contour_crossings_25d_window"], 0.0, places=12)

    def test_search_input_v4_proj_mode0_cpp_python_parity_under_1e12(self):
        if not (DEFAULT_LIBRARY.is_file() and _supports_v4_native(DEFAULT_LIBRARY)):
            self.skipTest(f"Native compact_search_v4 library not built: {DEFAULT_LIBRARY}")

        data = self._build_multi_layer_test_graph()
        init_layers = np.array([0, 1, 2, 3, 4, 5, 6, 7], dtype=np.int64)
        cap = 8
        delta_vis = canonical_z_step(cap)
        w_vis = 3
        lambda_xing = 0.25

        # (A) Isolate pure proj_mode=0 delta at budget=0 (direct C++ compute_state check).
        _, rep_zero = solve_z_with_canopy_and_crossings(
            data,
            delta_vis=delta_vis,
            budget=0,
            lambda_xing=0.0,
            lambda_canopy=1.0,
            w_vis=w_vis,
            initial_layers=init_layers,
            layer_cap=cap,
            optimize_free_edges=False,
            backend="native",
            adaptive_z=False,
        )
        _, rep_xing0 = solve_z_with_canopy_and_crossings(
            data,
            delta_vis=delta_vis,
            budget=0,
            lambda_xing=lambda_xing,
            lambda_canopy=1.0,
            w_vis=w_vis,
            initial_layers=init_layers,
            layer_cap=cap,
            optimize_free_edges=False,
            backend="native",
            adaptive_z=False,
        )
        self.assertEqual(rep_zero["raw_best_layers"], init_layers.tolist())
        self.assertEqual(rep_xing0["raw_best_layers"], init_layers.tolist())
        self.assertEqual(rep_xing0["backend"], "native_v4")
        self.assertGreater(rep_xing0["raw_window_crossing_sum_4az"], 0)
        # C++ value difference between lambda_xing>0 and lambda_xing=0 must match 0.25*lambda*sum T_ij(|dz|) < 1e-12.
        cpp_xing_contrib = rep_xing0["raw_native_value"] - rep_zero["raw_native_value"]
        self.assertLess(
            abs(cpp_xing_contrib - rep_xing0["independent_xing_penalty"]),
            1e-12,
        )
        self.assertLess(rep_xing0["cpp_python_parity_diff"], 1e-12)
        self.assertLess(rep_xing0["xing_parity_diff"], 1e-12)

        # (B) Full Guided SA + CCS + Canopy + proj_mode=0 + Crossing-Aware Water-Filling.
        out_layout, rep_full = solve_z_with_canopy_and_crossings(
            data,
            delta_vis=delta_vis,
            budget=400,
            lambda_xing=lambda_xing,
            lambda_canopy=1.0,
            w_vis=w_vis,
            seed=7,
            use_ccs=True,
            backend="native",
            adaptive_z=True,
            k_ref=cap,
        )
        self.assertEqual(rep_full["backend"], "native_v4")
        self.assertEqual(rep_full["overlap_violation_count"], 0)
        self.assertLess(rep_full["cpp_python_parity_diff"], 1e-12)
        self.assertLess(rep_full["xing_parity_diff"], 1e-12)

        # Verify independent Python recomputation of 0.25 * lambda_xing * sum T_{ij}(|dz|) on final layers.
        tbl = compute_window_crossing_table(data, rep_full["cap"], delta_vis, w_vis=w_vis)
        ind_sum, ind_pen = evaluate_window_crossing_penalty(
            tbl, rep_full["layers"], lambda_xing=lambda_xing,
        )
        self.assertEqual(ind_sum, rep_full["final_window_crossing_sum_4az"])
        self.assertLess(abs(ind_pen - rep_full["final_xing_penalty"]), 1e-12)

        # Verify crossing-aware Water-Filling adaptive Z-spacing output and KKT residual.
        spacing = rep_full["spacing"]
        self.assertIsNotNone(spacing)
        k_used = spacing["num_layers"]
        self.assertAlmostEqual(spacing["total_height"], float(max(0, k_used - 1)), places=11)
        self.assertLess(spacing["kkt_residual"]["max_residual"], 1e-10)
        self.assertIn("layer_heights", out_layout)
        self.assertIn("z_spacing", out_layout)
        self.assertIn("crossing_density", out_layout["z_spacing"])
        t_k = compute_gap_pillars(out_layout, rep_full["layers"], num_layers=k_used)
        b_phys = compute_physical_pillar_length(out_layout, rep_full["layers"], out_layout["layer_heights"])
        self.assertAlmostEqual(b_phys, float(np.dot(t_k, spacing["delta_h"])), places=11)

        # Direct standalone call to crossing-aware adaptive Z-spacing.
        sp_direct = solve_adaptive_z_spacing_with_crossings(
            data, rep_full["layers"], delta_vis=delta_vis, w_vis=w_vis,
        )
        self.assertLess(sp_direct["kkt_residual"]["max_residual"], 1e-10)
        np.testing.assert_allclose(sp_direct["delta_h"], spacing["delta_h"], atol=1e-12)

    def test_public_dblp_tvcg_bounds_readability_and_table_consistency(self):
        if not DBLP_TVCG_LEGACY_LAYOUT.is_file():
            self.skipTest(f"Public fixture not found: {DBLP_TVCG_LEGACY_LAYOUT}")

        layout = json.loads(DBLP_TVCG_LEGACY_LAYOUT.read_text(encoding="utf-8-sig"))
        bounds = compute_triple_geometric_bounds(layout)
        self.assertEqual(bounds["regime"], "Regime I")
        self.assertGreaterEqual(bounds["omega_0"], 10)
        self.assertLessEqual(bounds["k_ang_regular"], bounds["omega_0"])

        layers = [int(e["layer"]) for e in layout["hyperedges"]]
        cap = max(layers) + 1
        delta_vis = canonical_z_step(cap)

        metrics = evaluate_readability_metrics(
            layout, layers, delta_vis=delta_vis, w_vis=5, raster_res=128,
        )
        self.assertGreater(metrics["contour_crossings_2d"], 0)
        self.assertGreater(metrics["canvas_coverage_ratio"], 0.0)
        self.assertLessEqual(metrics["canvas_coverage_ratio"], 1.0)
        self.assertGreater(metrics["median_radius_pt"], 0.0)

        tbl = compute_window_crossing_table(layout, cap, delta_vis, w_vis=5)
        _, mean_from_tbl = evaluate_window_crossing_penalty(tbl, layers, lambda_xing=1.0)
        self.assertAlmostEqual(mean_from_tbl, metrics["contour_crossings_25d_window"], places=10)


if __name__ == "__main__":
    unittest.main()
