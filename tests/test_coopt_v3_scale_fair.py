"""Unit tests for Stage 2 Phase 1 (`coopt_v3_01`) scale-fair metrics and `B0_fair` baseline."""

from __future__ import annotations

import copy
import math
import unittest

from experiments.coopt_v3_01.scale_fair_metrics import (
    build_b0_fair_layout,
    compute_scale_fair_metrics,
)
from experiments.visnotes_ab_comparison_01.run_experiment import (
    independent_strtree_verify,
    strip_to_clean_input,
)
from solve_polygon_layout import assert_preserved


def _make_reference_hypergraph() -> dict:
    """Create a well-proportioned 8-face, 2-component valid hypergraph for unit tests."""
    nodes = [
        # Cluster A: 4 overlapping / shared-vertex quads + 2 triangles
        {"id": "v0", "x": 0.0, "y": 0.0},
        {"id": "v1", "x": 2.0, "y": 0.0},
        {"id": "v2", "x": 2.0, "y": 2.0},
        {"id": "v3", "x": 0.0, "y": 2.0},
        {"id": "v4", "x": 4.0, "y": 0.2},
        {"id": "v5", "x": 4.0, "y": 2.2},
        {"id": "v6", "x": 1.0, "y": 3.8},
        {"id": "v7", "x": 3.1, "y": 3.8},
        {"id": "v8", "x": 1.1, "y": 1.0},
        {"id": "v9", "x": 3.0, "y": 1.1},
        # Cluster B: 2 adjacent faces nearby
        {"id": "v10", "x": 5.2, "y": 0.1},
        {"id": "v11", "x": 7.2, "y": 0.1},
        {"id": "v12", "x": 7.2, "y": 2.1},
        {"id": "v13", "x": 5.2, "y": 2.1},
        {"id": "v14", "x": 6.2, "y": 3.8},
    ]
    hyperedges = [
        {"id": "e0", "nodes": ["v0", "v1", "v2", "v3"]},
        {"id": "e1", "nodes": ["v1", "v4", "v5", "v2"]},
        {"id": "e2", "nodes": ["v3", "v2", "v7", "v6"]},
        {"id": "e3", "nodes": ["v8", "v9", "v2", "v3"]},
        {"id": "e4", "nodes": ["v0", "v1", "v8"]},
        {"id": "e5", "nodes": ["v1", "v4", "v9"]},
        {"id": "e6", "nodes": ["v10", "v11", "v12", "v13"]},
        {"id": "e7", "nodes": ["v13", "v12", "v14"]},
        {"id": "e8", "nodes": ["v4", "v5"]},  # binary edge
    ]
    return {"nodes": nodes, "hyperedges": hyperedges}


def _transform_layout(layout: dict, *, scale: float, tx: float = 0.0, ty: float = 0.0) -> dict:
    out = copy.deepcopy(layout)
    for node in out["nodes"]:
        node["x"] = float(node["x"]) * scale + tx
        node["y"] = float(node["y"]) * scale + ty
    return out


def _make_shrunk_b0_layout(ref_layout: dict, *, poly_shrink: float = 0.25, far_offset: float = 40.0) -> dict:
    """Create a valid layout that mimics B0 bean-shrinking (tiny faces + wide separation)."""
    out = copy.deepcopy(ref_layout)
    cluster_a = {f"v{i}" for i in range(10)}
    for node in out["nodes"]:
        if node["id"] in cluster_a:
            node["x"] = float(node["x"]) * poly_shrink
            node["y"] = float(node["y"]) * poly_shrink
        else:
            node["x"] = (float(node["x"]) - 6.0) * poly_shrink + far_offset
            node["y"] = (float(node["y"]) - 1.5) * poly_shrink + far_offset * 0.6
    return out


class TestScaleFairMetrics(unittest.TestCase):
    def test_similarity_invariance_uniform_scale_10x_and_translation(self) -> None:
        base = _make_reference_hypergraph()
        scaled_10x = _transform_layout(base, scale=10.0, tx=0.0, ty=0.0)
        scaled_shifted = _transform_layout(base, scale=0.05, tx=-123.45, ty=678.9)

        m_base = compute_scale_fair_metrics(base, ref_layout_dict=base)
        m_10x = compute_scale_fair_metrics(scaled_10x, ref_layout_dict=base)
        m_small = compute_scale_fair_metrics(scaled_shifted, ref_layout_dict=base)

        invariant_keys = (
            "fill",
            "med_area_norm",
            "p10_area_norm",
            "min_area_norm",
            "med_len_norm",
            "outlier_expansion_ratio",
            "med_area_ratio_vs_ref",
            "p10_area_ratio_vs_ref",
            "fill_ratio_vs_ref",
            "med_len_ratio_vs_ref",
        )
        for key in invariant_keys:
            with self.subTest(key=key):
                self.assertTrue(
                    math.isclose(m_base[key], m_10x[key], rel_tol=1e-9, abs_tol=1e-12),
                    f"{key}: base={m_base[key]} vs 10x={m_10x[key]}",
                )
                self.assertTrue(
                    math.isclose(m_base[key], m_small[key], rel_tol=1e-9, abs_tol=1e-12),
                    f"{key}: base={m_base[key]} vs small_shifted={m_small[key]}",
                )

        # Raw dimensions must scale by 10x / 100x
        self.assertAlmostEqual(m_10x["bbox_w"], 10.0 * m_base["bbox_w"], places=9)
        self.assertAlmostEqual(m_10x["bbox_h"], 10.0 * m_base["bbox_h"], places=9)
        self.assertAlmostEqual(m_10x["diag"], 10.0 * m_base["diag"], places=9)
        self.assertAlmostEqual(m_10x["bbox_area"], 100.0 * m_base["bbox_area"], places=9)
        self.assertAlmostEqual(m_10x["sum_poly_area"], 100.0 * m_base["sum_poly_area"], places=9)
        self.assertEqual(m_base["min_visible_area_violations"], m_10x["min_visible_area_violations"])
        self.assertEqual(m_base["min_visible_area_violations"], m_small["min_visible_area_violations"])

    def test_shrinkage_detection_and_visible_area_violations(self) -> None:
        ref = _make_reference_hypergraph()
        shrunk = _make_shrunk_b0_layout(ref, poly_shrink=0.20, far_offset=45.0)

        m_ref = compute_scale_fair_metrics(ref, ref_layout_dict=ref)
        m_shrunk = compute_scale_fair_metrics(shrunk, ref_layout_dict=ref)

        self.assertAlmostEqual(m_ref["med_area_ratio_vs_ref"], 1.0, places=9)
        self.assertAlmostEqual(m_ref["p10_area_ratio_vs_ref"], 1.0, places=9)
        self.assertEqual(m_ref["min_visible_area_violations"], 0)
        self.assertFalse(m_ref["area_shrinkage_detected"])

        self.assertLess(m_shrunk["med_area_ratio_vs_ref"], 0.10)
        self.assertLess(m_shrunk["p10_area_ratio_vs_ref"], 0.10)
        self.assertGreater(m_shrunk["min_visible_area_violations"], 0)
        self.assertTrue(m_shrunk["area_shrinkage_detected"])

        # Custom threshold override works deterministically
        m_custom = compute_scale_fair_metrics(ref, ref_layout_dict=None, min_visible_area_norm=0.5)
        self.assertEqual(m_custom["min_visible_area_violations"], m_custom["face_count"])
        self.assertIsNone(m_custom["med_area_ratio_vs_ref"])
        self.assertIsNone(m_custom["p10_area_ratio_vs_ref"])

    def test_empty_layout_safe(self) -> None:
        m = compute_scale_fair_metrics({"nodes": [], "hyperedges": []})
        self.assertEqual(m["face_count"], 0)
        self.assertEqual(m["fill"], 0.0)
        self.assertEqual(m["min_visible_area_violations"], 0)


class TestBuildB0FairLayout(unittest.TestCase):
    def test_b0_fair_preserves_membership_zero_violations_and_restores_area(self) -> None:
        ref = _make_reference_hypergraph()
        shrunk_b0 = _make_shrunk_b0_layout(ref, poly_shrink=0.22, far_offset=35.0)

        before = compute_scale_fair_metrics(shrunk_b0, ref_layout_dict=ref)
        self.assertLess(before["med_area_ratio_vs_ref"], 0.10)
        self.assertGreater(before["min_visible_area_violations"], 0)

        fair_layout, diag = build_b0_fair_layout(
            ref,
            shrunk_b0,
            seed=0,
            ref_layout=ref,
            z_max_iterations=500,
            search_time_budget=10.0,
            return_diagnostics=True,
        )

        # 100% node/edge ID & membership preservation
        assert_preserved(strip_to_clean_input(ref), strip_to_clean_input(fair_layout))
        for edge in fair_layout["hyperedges"]:
            self.assertIn("layer", edge)
            self.assertIsInstance(edge["layer"], int)

        # Independent Shapely STRtree zero overlap violations & zero invalid faces
        ver = independent_strtree_verify(fair_layout, strip_to_clean_input(ref))
        self.assertTrue(ver["passed"], f"Independent STRtree verify failed: {ver}")
        self.assertEqual(ver["same_layer_overlap_violations"], 0)
        self.assertEqual(ver["invalid_faces"], 0)
        self.assertEqual(ver["pinched_faces"], 0)

        # Area restored to fair reference level with zero visible-area violations
        after = compute_scale_fair_metrics(fair_layout, ref_layout_dict=ref)
        self.assertGreater(after["med_area_ratio_vs_ref"], 0.80)
        self.assertGreater(after["p10_area_ratio_vs_ref"], 0.70)
        self.assertEqual(after["min_visible_area_violations"], 0)
        self.assertEqual(diag["independent_verification"]["same_layer_overlap_violations"], 0)

    def test_b0_fair_single_component_area_restoration(self) -> None:
        """Even a single connected component with outlier branch expansion is restored fairly."""
        base = _make_reference_hypergraph()
        # Connect cluster B to cluster A via a long bridge edge to make a single connected component
        base["hyperedges"].append({"id": "e_bridge", "nodes": ["v5", "v10"]})
        shrunk = _make_shrunk_b0_layout(base, poly_shrink=0.25, far_offset=20.0)

        fair_layout = build_b0_fair_layout(
            base,
            shrunk,
            seed=0,
            ref_layout=base,
            z_max_iterations=400,
            search_time_budget=10.0,
        )
        assert_preserved(strip_to_clean_input(base), strip_to_clean_input(fair_layout))
        ver = independent_strtree_verify(fair_layout, strip_to_clean_input(base))
        self.assertTrue(ver["passed"])
        self.assertEqual(ver["same_layer_overlap_violations"], 0)

        before = compute_scale_fair_metrics(shrunk, ref_layout_dict=base)
        after = compute_scale_fair_metrics(fair_layout, ref_layout_dict=base)
        self.assertGreater(after["med_area_ratio_vs_ref"], before["med_area_ratio_vs_ref"] * 5.0)
        self.assertGreater(after["med_area_ratio_vs_ref"], 0.75)
        self.assertLessEqual(after["min_visible_area_violations"], before["min_visible_area_violations"])


class TestAuditRunnerHelpers(unittest.TestCase):
    def test_audit_datasets_and_repo_relative_paths(self) -> None:
        from experiments.coopt_v3_01 import run_scale_fair_audit as audit_mod
        from experiments.free_xy_coopt_01.run_experiment import to_repo_rel_posix

        self.assertEqual(len(audit_mod.AUDIT_DATASETS), 9)
        self.assertIn("cleaned_masuta_separated", audit_mod.AUDIT_DATASETS)
        self.assertIn("marseille_fixed", audit_mod.AUDIT_DATASETS)
        self.assertIn("dblp_tpami_2020", audit_mod.AUDIT_DATASETS)

        for ds in audit_mod.AUDIT_DATASETS:
            p = audit_mod.resolve_input_path(ds)
            self.assertTrue(p.is_file(), f"Missing dataset input: {p}")
            rel = to_repo_rel_posix(p, base=audit_mod.ROOT)
            self.assertIsNotNone(rel)
            assert rel is not None
            self.assertNotIn(":\\", rel)
            self.assertNotIn("worktrees", rel)
            self.assertTrue(rel.endswith(".json"))


if __name__ == "__main__":
    unittest.main()
