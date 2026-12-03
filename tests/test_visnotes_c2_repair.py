"""Unit tests for C2 collision separation, deterministic XY freezing, and 3-constraint safe repair."""

from __future__ import annotations

import copy
from pathlib import Path
import unittest

from experiments.tree_optimization_comparison_01.review_results import overlap_pairs, read_json
from experiments.visnotes_c2_repair_01.local_repair import (
    RepairConfig,
    nonmember_containment_pairs,
    repair_local_shapes,
    verify_repair_invariants,
)
from experiments.visnotes_revision_01.data.clean_masuta import separate_coordinate_collisions
from experiments.visnotes_revision_01.data.prepare_hgpolyvis_benchmarks import (
    benchmark_strtree_vs_bruteforce,
    freeze_deterministic_xy,
)
from solve_polygon_layout import PolygonProblem, measure

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = REPO_ROOT / "experiments" / "visnotes_revision_01" / "data"


class VisNotesC2RepairTests(unittest.TestCase):
    def test_collision_separation_preserves_c_and_makes_distance_positive(self) -> None:
        fixture = {
            "nodes": [
                {"id": 0, "label": "A", "x": 0.0, "y": 0.0},
                {"id": 1, "label": "B", "x": 2.0, "y": 0.0},
                {"id": 2, "label": "C1", "x": 1.0, "y": 2.0},
                {"id": 3, "label": "C2", "x": 1.0, "y": 2.0},
                {"id": 4, "label": "D", "x": 3.0, "y": 2.0},
            ],
            "hyperedges": [
                {"id": 0, "label": "E0", "nodes": [0, 1, 2, 3]},
                {"id": 1, "label": "E1", "nodes": [1, 4, 3, 2]},
            ],
        }
        separated, log = separate_coordinate_collisions(fixture, target_separation=1e-3)
        self.assertEqual(log["clusters_separated"], 1)
        self.assertEqual(log["before_minimum_node_distance"], 0.0)
        self.assertGreater(log["after_minimum_node_distance"], 0.0)
        self.assertTrue(log["overlap_graph_c_invariant"])
        self.assertEqual(log["added_nonmember_containments"], 0)
        self.assertEqual(
            overlap_pairs(fixture["nodes"], [e["nodes"] for e in fixture["hyperedges"]]),
            overlap_pairs(separated["nodes"], [e["nodes"] for e in separated["hyperedges"]]),
        )

    def test_freeze_deterministic_xy_is_repeatable_and_valid(self) -> None:
        raw_without_xy = {
            "nodes": [{"id": i, "label": f"V{i}"} for i in range(6)],
            "hyperedges": [
                {"id": 0, "label": "E0", "nodes": [0, 1, 2, 3]},
                {"id": 1, "label": "E1", "nodes": [2, 3, 4, 5]},
                {"id": 2, "label": "E2", "nodes": [0, 4, 5]},
            ],
        }
        frozen_a = freeze_deterministic_xy(raw_without_xy)
        frozen_b = freeze_deterministic_xy(raw_without_xy)
        self.assertEqual(frozen_a, frozen_b)
        prob = PolygonProblem(frozen_a)
        shape = measure(prob, prob.initial, reorder=False)
        self.assertEqual(shape["invalid_faces"], 0)
        self.assertEqual(shape["degenerate_faces"], 0)
        self.assertGreater(shape["minimum_node_distance"], 0.0)

    def test_strtree_matches_bruteforce_on_tor_benchmark(self) -> None:
        tor = read_json(DATA_DIR / "dblp_tor_2020.json")
        res = benchmark_strtree_vs_bruteforce(tor)
        self.assertEqual(res["polygon_face_count"], 174)
        self.assertEqual(res["overlap_count"], 28)

    def test_local_repair_enforces_three_constraints_on_synthetic_and_organ(self) -> None:
        # Skewed pentagon with nearby non-member vertex and non-overlapping triangle.
        fixture = {
            "nodes": [
                {"id": 0, "label": "V0", "x": 0.0, "y": 0.0},
                {"id": 1, "label": "V1", "x": 3.0, "y": 0.0},
                {"id": 2, "label": "V2", "x": 3.4, "y": 1.2},
                {"id": 3, "label": "V3", "x": 1.5, "y": 3.5},
                {"id": 4, "label": "V4", "x": -0.2, "y": 1.0},
                {"id": 5, "label": "NonMember", "x": 1.5, "y": 3.9},
                {"id": 6, "label": "TriA", "x": 4.2, "y": 0.0},
                {"id": 7, "label": "TriB", "x": 5.2, "y": 0.0},
                {"id": 8, "label": "TriC", "x": 4.7, "y": 1.0},
            ],
            "hyperedges": [
                {"id": 0, "label": "Poly", "nodes": [0, 1, 2, 3, 4]},
                {"id": 1, "label": "Tri", "nodes": [6, 7, 8]},
            ],
        }
        repaired, report = repair_local_shapes(
            fixture, RepairConfig(max_sweeps=6, time_budget=5.0, shape_tolerance=0.0)
        )
        verif = report["verification"]
        self.assertTrue(verif["passed"])
        self.assertEqual(verif["overlap_changes"]["added_count"], 0)
        self.assertEqual(verif["overlap_changes"]["removed_count"], 0)
        self.assertEqual(verif["nonmember_containment"]["added_count"], 0)
        self.assertEqual(verif["face_judgment_summary"]["regression_count"], 0)
        self.assertLessEqual(
            verif["after_summary"]["regularity_ratio"]["mean"],
            verif["before_summary"]["regularity_ratio"]["mean"],
        )

        with self.assertRaises(ValueError):
            repair_local_shapes(fixture, RepairConfig(shape_tolerance=0.05))

        # Smoke test on real organ_hematolymphoid (E=24).
        organ = read_json(DATA_DIR / "organ_hematolymphoid.json")
        rep_org, rep_info = repair_local_shapes(
            organ, RepairConfig(max_sweeps=4, time_budget=8.0, shape_tolerance=0.0)
        )
        org_v = rep_info["verification"]
        self.assertTrue(org_v["passed"])
        self.assertGreater(rep_info["accepted_moves"], 0)
        self.assertEqual(org_v["overlap_changes"]["added_count"], 0)
        self.assertEqual(org_v["overlap_changes"]["removed_count"], 0)
        self.assertEqual(org_v["coloring"]["dsatur_k_before"], org_v["coloring"]["dsatur_k_after"])
        self.assertEqual(org_v["coloring"]["existing_coloring_conflicts_after"], 0)
        self.assertEqual(org_v["nonmember_containment"]["added_count"], 0)
        self.assertEqual(org_v["face_judgment_summary"]["regression_count"], 0)
        self.assertLess(
            org_v["after_summary"]["regularity_ratio"]["mean"],
            org_v["before_summary"]["regularity_ratio"]["mean"],
        )
        self.assertEqual(
            nonmember_containment_pairs(rep_org) - nonmember_containment_pairs(organ),
            set(),
        )
        self.assertTrue(verify_repair_invariants(organ, rep_org, shape_tolerance=0.0)["passed"])
        # Negative check: deliberately collapsing two nodes must fail verification.
        broken = copy.deepcopy(rep_org)
        broken["nodes"][0]["x"] = broken["nodes"][1]["x"]
        broken["nodes"][0]["y"] = broken["nodes"][1]["y"]
        self.assertFalse(verify_repair_invariants(organ, broken, shape_tolerance=0.0)["passed"])


if __name__ == "__main__":
    unittest.main()
