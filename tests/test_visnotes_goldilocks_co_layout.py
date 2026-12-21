#!/usr/bin/env python3
"""Unit & real-data tests for Layer-Conditioned Goldilocks 2.5D Co-Layout (Rev. 4, Phase 1B)."""

from __future__ import annotations

import json
import math
from pathlib import Path
import unittest

import numpy as np

from experiments.visnotes_goldilocks_co_layout import (
    GoldilocksCoLayoutConfig,
    passes_goldilocks_co_layout_gate,
    selective_per_layer_starrized_repair,
    solve_blind_goldilocks_2d,
    solve_goldilocks_co_layout,
)
from experiments.visnotes_readability_metrics import (
    compute_target_face_scales,
    evaluate_goldilocks_fairness,
    normalize_to_unit_canvas,
)
from experiments.visnotes_visibility import canonical_z_step, count_overlap_violations

ROOT = Path(__file__).resolve().parents[1]
MARSEILLE_PATH = ROOT / "experiments" / "visnotes_revision_01" / "data" / "marseille_fixed.json"
TVCG_PATH = ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tvcg.json"


def _make_stacked_petal_hub(n_petals: int = 10) -> dict:
    """Synthetic hub where all n_petals triangles overlap in a narrow cone, framed by 2 corner anchors."""
    nodes = [
        {"id": "hub", "x": 0.50, "y": 0.50},
        # Corner anchor triangles keep the bounding box near [0, 1]^2 so unit normalization
        # does not artificially inflate petal areas past 4.0 * A_f*.
        {"id": "c_bl0", "x": 0.04, "y": 0.04},
        {"id": "c_bl1", "x": 0.14, "y": 0.05},
        {"id": "c_bl2", "x": 0.05, "y": 0.14},
        {"id": "c_tr0", "x": 0.96, "y": 0.96},
        {"id": "c_tr1", "x": 0.86, "y": 0.95},
        {"id": "c_tr2", "x": 0.95, "y": 0.86},
    ]
    edges = [
        {"id": "anchor_bl", "nodes": ["c_bl0", "c_bl1", "c_bl2"]},
        {"id": "anchor_tr", "nodes": ["c_tr0", "c_tr1", "c_tr2"]},
    ]
    for i in range(n_petals):
        a1 = 0.08 + 0.015 * i
        a2 = a1 + 0.24
        r1 = 0.15 + 0.006 * (i % 3)
        r2 = 0.17 + 0.006 * ((i + 1) % 3)
        u = f"u{i}"
        v = f"v{i}"
        nodes.append({"id": u, "x": 0.50 + r1 * math.cos(a1), "y": 0.50 + r1 * math.sin(a1)})
        nodes.append({"id": v, "x": 0.50 + r2 * math.cos(a2), "y": 0.50 + r2 * math.sin(a2)})
        edges.append({"id": f"e{i}", "nodes": ["hub", u, v]})
    return {"nodes": nodes, "hyperedges": edges}


def _make_two_cluster_shared_bridge() -> dict:
    """Compact synthetic hypergraph exercising core, shared vertices/edges, and whisker petals."""
    nodes = [
        {"id": "c0", "x": 0.48, "y": 0.50},
        {"id": "c1", "x": 0.52, "y": 0.50},
        {"id": "c2", "x": 0.50, "y": 0.54},
        {"id": "c3", "x": 0.50, "y": 0.46},
        {"id": "a0", "x": 0.46, "y": 0.53},
        {"id": "a1", "x": 0.45, "y": 0.49},
        {"id": "a2", "x": 0.47, "y": 0.47},
        {"id": "b0", "x": 0.54, "y": 0.53},
        {"id": "b1", "x": 0.55, "y": 0.49},
        {"id": "b2", "x": 0.53, "y": 0.47},
        {"id": "p0", "x": 0.49, "y": 0.57},
        {"id": "p1", "x": 0.51, "y": 0.57},
        {"id": "q0", "x": 0.49, "y": 0.43},
        {"id": "q1", "x": 0.51, "y": 0.43},
    ]
    edges = [
        {"id": "e0", "nodes": ["c0", "c1", "c2"]},
        {"id": "e1", "nodes": ["c0", "c1", "c3"]},
        {"id": "e2", "nodes": ["c0", "a0", "a1"]},
        {"id": "e3", "nodes": ["c0", "a1", "a2"]},
        {"id": "e4", "nodes": ["c0", "a0", "c2"]},
        {"id": "e5", "nodes": ["c1", "b0", "b1"]},
        {"id": "e6", "nodes": ["c1", "b1", "b2"]},
        {"id": "e7", "nodes": ["c1", "b0", "c2"]},
        {"id": "e8", "nodes": ["c2", "p0", "p1"]},
        {"id": "e9", "nodes": ["c3", "q0", "q1"]},
    ]
    return {"nodes": nodes, "hyperedges": edges}


class TestGoldilocksCoLayout(unittest.TestCase):
    def test_acceptance_gate_boundaries(self) -> None:
        base = {
            "used_layer_count": 10,
            "overlap_violation_count": 0,
            "self_intersection_count": 0,
            "fairness": {"passed": True, "violations": []},
            "uniform_visibility": {
                "mvar": 0.85,
                "penetration_count": 10,
                "b_uniform": 20.0,
            },
            "readability": {"contour_crossings_25d_window": 100.0},
            "q_read": 0.70,
        }

        # Hard failures rejected
        bad_ov = {**base, "used_layer_count": 5, "overlap_violation_count": 1}
        ok, _ = passes_goldilocks_co_layout_gate(base, bad_ov)
        self.assertFalse(ok)

        bad_fair = {**base, "used_layer_count": 5, "fairness": {"passed": False, "violations": ["area"]}}
        ok, _ = passes_goldilocks_co_layout_gate(base, bad_fair)
        self.assertFalse(ok)

        # Layer drop accepted when MVAR and X_2.5D stay within tolerance
        good_drop = {
            **base,
            "used_layer_count": 8,
            "uniform_visibility": {**base["uniform_visibility"], "mvar": 0.84},
            "readability": {"contour_crossings_25d_window": 110.0},
        }
        ok, _ = passes_goldilocks_co_layout_gate(base, good_drop)
        self.assertTrue(ok)

        # Layer drop rejected when MVAR drops > 0.015
        bad_drop_mvar = {
            **good_drop,
            "uniform_visibility": {**base["uniform_visibility"], "mvar": 0.82},
        }
        ok, _ = passes_goldilocks_co_layout_gate(base, bad_drop_mvar)
        self.assertFalse(ok)

        # Same layer accepted on Q_read gain without > 10% penetration/pillar regression
        good_same = {**base, "q_read": 0.72}
        ok, _ = passes_goldilocks_co_layout_gate(base, good_same)
        self.assertTrue(ok)

        bad_same_pil = {
            **good_same,
            "uniform_visibility": {**base["uniform_visibility"], "b_uniform": 25.0},
        }
        ok, _ = passes_goldilocks_co_layout_gate(base, bad_same_pil)
        self.assertFalse(ok)

        # Layer increase rejected
        inc_k = {**base, "used_layer_count": 11, "q_read": 0.99}
        ok, _ = passes_goldilocks_co_layout_gate(base, inc_k)
        self.assertFalse(ok)

    def test_synthetic_hub_layer_compression_and_determinism(self) -> None:
        hub = _make_stacked_petal_hub(10)
        cfg = GoldilocksCoLayoutConfig(
            mode="free",
            t_outer=2,
            z_budget_init=1000,
            z_budget_mid=1000,
            z_budget_final=2000,
            seed=7,
        )
        layout1, rep1 = solve_goldilocks_co_layout(hub, cfg, k_ref=10)
        layout2, rep2 = solve_goldilocks_co_layout(hub, cfg, k_ref=10)

        ev1 = rep1["final_evaluation"]
        self.assertEqual(ev1["overlap_violation_count"], 0)
        self.assertEqual(ev1["self_intersection_count"], 0)
        self.assertTrue(ev1["fairness"]["passed"], ev1["fairness"]["violations"])
        # Stacked 10-petal hub should unfold dramatically to <= 3 layers
        self.assertLessEqual(ev1["used_layer_count"], 3)

        # Viewer-ready metadata & JSON serializability
        self.assertIn("initial_nodes", layout1)
        self.assertIn("layer_heights", layout1)
        self.assertIn("z_spacing", layout1)
        self.assertEqual(len(layout1["initial_nodes"]), len(hub["nodes"]))
        json.dumps(layout1)
        json.dumps(rep1)

        # Exact deterministic reproducibility for same seed
        xy1 = np.array([[n["x"], n["y"]] for n in layout1["nodes"]], dtype=np.float64)
        xy2 = np.array([[n["x"], n["y"]] for n in layout2["nodes"]], dtype=np.float64)
        layers1 = [e["layer"] for e in layout1["hyperedges"]]
        layers2 = [e["layer"] for e in layout2["hyperedges"]]
        self.assertEqual(layers1, layers2)
        self.assertTrue(np.allclose(xy1, xy2, atol=1e-10))

        # Fixed-XY mode must not move any vertex
        fixed_cfg = GoldilocksCoLayoutConfig(mode="fixed", z_budget_final=1500, seed=7)
        fixed_layout, fixed_rep = solve_goldilocks_co_layout(hub, fixed_cfg, k_ref=10)
        ref_norm = normalize_to_unit_canvas(hub, margin=0.0)
        xy_ref = np.array([[n["x"], n["y"]] for n in ref_norm["nodes"]], dtype=np.float64)
        xy_fix = np.array([[n["x"], n["y"]] for n in fixed_layout["nodes"]], dtype=np.float64)
        self.assertTrue(np.allclose(xy_ref, xy_fix, atol=1e-12))
        self.assertEqual(fixed_rep["final_evaluation"]["overlap_violation_count"], 0)
        self.assertTrue(fixed_rep["final_evaluation"]["fairness"]["passed"])

    def test_all_six_ablation_switches_valid_and_fair(self) -> None:
        graph = _make_two_cluster_shared_bridge()
        ablation_fields = (
            "enable_preconditioner",
            "enable_starrize",
            "enable_hinge_unfolder",
            "enable_layer_masking",
            "enable_z_fixed_polish",
            "enable_crossing_z",
        )
        for field_name in ablation_fields:
            with self.subTest(disabled=field_name):
                kw = {
                    "mode": "free",
                    "t_outer": 1,
                    "z_budget_init": 800,
                    "z_budget_mid": 800,
                    "z_budget_final": 1200,
                    "c1_iters": 20,
                    "c2_iters": 20,
                    "c3_iters": 25,
                    "seed": 3,
                    field_name: False,
                }
                cfg = GoldilocksCoLayoutConfig(**kw)
                layout, rep = solve_goldilocks_co_layout(graph, cfg, k_ref=6)
                ev = rep["final_evaluation"]
                self.assertEqual(ev["overlap_violation_count"], 0)
                self.assertEqual(ev["self_intersection_count"], 0)
                self.assertTrue(ev["fairness"]["passed"], f"{field_name}: {ev['fairness']['violations']}")
                self.assertEqual(count_overlap_violations(layout), 0)

    def test_marseille_real_data_free_vs_blind2d_vs_anchored(self) -> None:
        if not MARSEILLE_PATH.is_file():
            self.skipTest(f"Missing dataset: {MARSEILLE_PATH}")
        data = json.loads(MARSEILLE_PATH.read_text(encoding="utf-8-sig"))
        k_ref = 20
        dv = canonical_z_step(k_ref)

        cfg_free = GoldilocksCoLayoutConfig(mode="free", t_outer=3, seed=0)
        free_layout, free_rep = solve_goldilocks_co_layout(data, cfg_free, k_ref=k_ref, delta_vis=dv)
        free_ev = free_rep["final_evaluation"]

        self.assertEqual(free_ev["overlap_violation_count"], 0)
        self.assertEqual(free_ev["self_intersection_count"], 0)
        self.assertTrue(free_ev["fairness"]["passed"], free_ev["fairness"]["violations"])
        self.assertLessEqual(free_ev["used_layer_count"], 15)
        self.assertLess(free_rep["elapsed_seconds"], 45.0)
        self.assertIn("initial_nodes", free_layout)
        self.assertIn("z_spacing", free_layout)
        self.assertIn("layer_heights", free_layout)
        # Significant 2D crossing reduction vs reference baseline
        ref_x2d = free_rep["reference_baseline"]["x2d"]
        self.assertLess(free_ev["readability"]["contour_crossings_2d"], int(0.45 * ref_x2d))
        self.assertGreater(
            free_ev["readability"]["canvas_coverage_ratio"],
            free_rep["reference_baseline"]["cov"],
        )

        # Independent fairness re-verification directly against raw input data
        indep_fair = evaluate_goldilocks_fairness(
            data, free_layout, mode="free", k_ref=k_ref, delta_vis=dv,
        )
        self.assertTrue(indep_fair["passed"], indep_fair["violations"])

        # Non-strawman 2D-first control
        blind_layout, blind_rep = solve_blind_goldilocks_2d(data, cfg_free, k_ref=k_ref, delta_vis=dv)
        blind_ev = blind_rep["final_evaluation"]
        self.assertEqual(blind_ev["overlap_violation_count"], 0)
        self.assertEqual(blind_ev["self_intersection_count"], 0)
        self.assertTrue(blind_ev["fairness"]["passed"], blind_ev["fairness"]["violations"])
        self.assertEqual(count_overlap_violations(blind_layout), 0)

        # Anchored-2.5D(tau=0.25) strict bounded displacement & fairness check
        cfg_anc = GoldilocksCoLayoutConfig(mode="anchored", tau=0.25, t_outer=2, seed=0)
        anc_layout, anc_rep = solve_goldilocks_co_layout(data, cfg_anc, k_ref=k_ref, delta_vis=dv)
        anc_ev = anc_rep["final_evaluation"]
        self.assertEqual(anc_ev["overlap_violation_count"], 0)
        self.assertEqual(anc_ev["self_intersection_count"], 0)
        self.assertTrue(anc_ev["fairness"]["passed"], anc_ev["fairness"]["violations"])
        self.assertLessEqual(anc_rep["displacement"]["max"], 0.25 + 1e-6)
        indep_anc_fair = evaluate_goldilocks_fairness(
            data, anc_layout, mode="anchored", tau=0.25, k_ref=k_ref, delta_vis=dv,
        )
        self.assertTrue(indep_anc_fair["passed"], indep_anc_fair["violations"])

    def test_dblp_tvcg_real_data_free_vs_blind2d(self) -> None:
        if not TVCG_PATH.is_file():
            self.skipTest(f"Missing dataset: {TVCG_PATH}")
        data = json.loads(TVCG_PATH.read_text(encoding="utf-8-sig"))
        k_ref = 10
        dv = canonical_z_step(k_ref)

        cfg_free = GoldilocksCoLayoutConfig(mode="free", t_outer=3, seed=0)
        free_layout, free_rep = solve_goldilocks_co_layout(data, cfg_free, k_ref=k_ref, delta_vis=dv)
        free_ev = free_rep["final_evaluation"]
        free_rd = free_ev["readability"]

        self.assertEqual(free_ev["overlap_violation_count"], 0)
        self.assertEqual(free_ev["self_intersection_count"], 0)
        self.assertTrue(free_ev["fairness"]["passed"], free_ev["fairness"]["violations"])
        self.assertLessEqual(free_ev["used_layer_count"], 9)
        self.assertGreaterEqual(free_rd["median_radius_pt"], 2.0)
        self.assertGreaterEqual(free_rd["min_angle_p10_deg"], 18.0)
        self.assertGreater(free_rd["canvas_coverage_ratio"], free_rep["reference_baseline"]["cov"])
        self.assertEqual(count_overlap_violations(free_layout), 0)

        blind_layout, blind_rep = solve_blind_goldilocks_2d(data, cfg_free, k_ref=k_ref, delta_vis=dv)
        blind_ev = blind_rep["final_evaluation"]
        blind_rd = blind_ev["readability"]
        self.assertEqual(blind_ev["overlap_violation_count"], 0)
        self.assertEqual(blind_ev["self_intersection_count"], 0)
        self.assertTrue(blind_ev["fairness"]["passed"], blind_ev["fairness"]["violations"])
        self.assertEqual(count_overlap_violations(blind_layout), 0)
        # Non-strawman 2D-first superiority check under strict 2-tier fairness
        self.assertLess(free_ev["used_layer_count"], blind_ev["used_layer_count"])
        self.assertLess(free_rd["contour_crossings_2d"], blind_rd["contour_crossings_2d"])
        self.assertGreater(free_rd["min_angle_p10_deg"], blind_rd["min_angle_p10_deg"])

    def test_marseille_hinge_monotonic_non_degradation(self) -> None:
        """Full (Z-Hinge ON) must not degrade vs w/o Z-Hinge on Marseilles '13 (seed=0)."""
        if not MARSEILLE_PATH.is_file():
            self.skipTest(f"Missing dataset: {MARSEILLE_PATH}")
        data = json.loads(MARSEILLE_PATH.read_text(encoding="utf-8-sig"))
        k_ref = 34
        dv = canonical_z_step(k_ref)

        cfg_full = GoldilocksCoLayoutConfig(mode="free", t_outer=3, seed=0, enable_hinge_unfolder=True)
        cfg_noh = GoldilocksCoLayoutConfig(mode="free", t_outer=3, seed=0, enable_hinge_unfolder=False)
        _, rep_full = solve_goldilocks_co_layout(data, cfg_full, k_ref=k_ref, delta_vis=dv)
        _, rep_noh = solve_goldilocks_co_layout(data, cfg_noh, k_ref=k_ref, delta_vis=dv)

        ev_full = rep_full["final_evaluation"]
        ev_noh = rep_noh["final_evaluation"]
        self.assertEqual(ev_full["overlap_violation_count"], 0)
        self.assertEqual(ev_full["self_intersection_count"], 0)
        self.assertTrue(ev_full["fairness"]["passed"], ev_full["fairness"]["violations"])
        # Monotonic non-degradation: Full must achieve K <= w/o Z-Hinge and non-degraded X2D!
        self.assertLessEqual(ev_full["used_layer_count"], ev_noh["used_layer_count"])
        self.assertLessEqual(
            ev_full["readability"]["contour_crossings_2d"],
            int(1.02 * ev_noh["readability"]["contour_crossings_2d"]) + 5,
        )

    def test_selective_repair_preserves_valid_z_fixed_displacement(self) -> None:
        """Local backoff in Z-fixed repair must keep non-violating vertices moved (no spurious global zero rollback)."""
        # Three disjoint well-formed triangles on layer 0 (plus two far corner triangles)
        data = {
            "nodes": [
                {"id": "a0", "x": 0.08, "y": 0.08},
                {"id": "a1", "x": 0.24, "y": 0.08},
                {"id": "a2", "x": 0.16, "y": 0.22},
                {"id": "b0", "x": 0.30, "y": 0.08},
                {"id": "b1", "x": 0.46, "y": 0.08},
                {"id": "b2", "x": 0.38, "y": 0.22},
                {"id": "c0", "x": 0.70, "y": 0.70},
                {"id": "c1", "x": 0.88, "y": 0.70},
                {"id": "c2", "x": 0.79, "y": 0.86},
            ],
            "hyperedges": [
                {"id": "fa", "nodes": ["a0", "a1", "a2"]},
                {"id": "fb", "nodes": ["b0", "b1", "b2"]},
                {"id": "fc", "nodes": ["c0", "c1", "c2"]},
            ],
        }
        ref_clean = normalize_to_unit_canvas(data, margin=0.0)
        ref_xy = np.array([[n["x"], n["y"]] for n in ref_clean["nodes"]], dtype=np.float64)
        rings = [[0, 1, 2], [3, 4, 5], [6, 7, 8]]
        layers = np.array([0, 0, 0], dtype=np.int64)
        scales = compute_target_face_scales(ref_clean)
        dv = canonical_z_step(1)

        # Construct candidate where fa & fb collide on layer 0, while fc moves cleanly by (+0.04, -0.04)
        cand_xy = ref_xy.copy()
        cand_xy[3:6, 0] -= 0.18  # push fb onto fa -> same-layer violation!
        cand_xy[6:9, 0] += 0.04  # valid improvement on disjoint triangle fc
        cand_xy[6:9, 1] -= 0.04

        rep_xy, _, _, stats = selective_per_layer_starrized_repair(
            ref_clean, cand_xy, rings, layers, scales,
            mode="anchored", tau=0.25, k_ref=1, delta_vis=dv,
            enable_starrize=True, enforce_same_layer=True,
            allow_local_recolor=False, fallback_xy=ref_xy, fallback_rings=rings,
        )
        self.assertEqual(stats["remaining_same_layer_violations"], 0)
        self.assertTrue(stats["fairness_passed"], stats["fairness_violations"])
        # Disjoint triangle fc must preserve its clean non-zero displacement!
        fc_disp = float(np.linalg.norm(rep_xy[6:9] - ref_xy[6:9], axis=1).min())
        self.assertGreater(fc_disp, 0.03)


if __name__ == "__main__":
    unittest.main()
