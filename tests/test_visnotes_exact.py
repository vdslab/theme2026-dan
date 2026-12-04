"""Unit tests for the enhanced exact MILP solver in experiments.visnotes_exact."""

from pathlib import Path
import unittest

from experiments.tree_optimization_comparison_01.review_results import make_geometry
from experiments.visnotes_common import FIXTURES, REG
from experiments.visnotes_exact import (
    evaluate_exact_objective,
    exhaustive_optimum,
    extract_nonmember_faces,
    milp_optimum,
    penetration_breakdown,
    precompute_proj4_table,
    verify_optimum,
)
from experiments.visnotes_options_study_01.option2_objective_prototype import precompute_dataset_penalties
from experiments.visnotes_revision_bench_01.run_experiment import prepare_projection_context
from solve_layers_compact import Config, Objective
from solve_layers_tree import prepare_problem


def make_boundary_vs_strict_fixture():
    """4-edge fixture where 2-edge pillars expose strict vs boundary penetration."""
    # E0 = [0,1,2,3] big square [0,4]^2
    # v4 = (2,2) strictly inside E0; v5 = (2,5), v6 = (3,5), v7 = (2,-1)
    # E1 = [4, 5] (2-edge, zero area, no overlap with E0)
    # E2 = [4, 7] (2-edge, zero area, no overlap with E0)
    # E3 = [5, 6, 7] (triangle overlapping E1/E2? No, overlaps nothing with area if disjoint, let's overlap E0!)
    # Actually let E3 = [4, 5, 6] (shares v4 with E1,E2 and overlaps E0!)
    # Wait: if E1=[4,5], E2=[4,6], E3=[5,6,7], none of E1,E2 overlap E0, so z_E0 can equal z_E1 or z_E2!
    nodes = [
        {"id": 0, "x": 0.0, "y": 0.0},
        {"id": 1, "x": 4.0, "y": 0.0},
        {"id": 2, "x": 4.0, "y": 4.0},
        {"id": 3, "x": 0.0, "y": 4.0},
        {"id": 4, "x": 2.0, "y": 2.0},
        {"id": 5, "x": 2.0, "y": 5.0},
        {"id": 6, "x": 3.0, "y": 5.0},
        {"id": 7, "x": 2.0, "y": 0.0},  # on boundary of E0
    ]
    hyperedges = [
        {"id": 0, "nodes": [0, 1, 2, 3]},
        {"id": 1, "nodes": [4, 5]},
        {"id": 2, "nodes": [4, 6]},
        {"id": 3, "nodes": [5, 6, 7]},
    ]
    return {"nodes": nodes, "hyperedges": hyperedges}


def make_nonshare_oblique_fixture():
    """4-edge fixture with non-sharing polygons that cross under 35-deg oblique projection."""
    nodes = [
        {"id": 0, "x": 0.0, "y": 0.0},
        {"id": 1, "x": 1.0, "y": 0.0},
        {"id": 2, "x": 0.5, "y": 0.8},
        {"id": 3, "x": 0.0, "y": 1.0},
        {"id": 4, "x": 1.0, "y": 1.0},
        {"id": 5, "x": 0.5, "y": 1.8},
        {"id": 6, "x": 3.0, "y": 0.0},
        {"id": 7, "x": 4.0, "y": 0.0},
        {"id": 8, "x": 3.5, "y": 0.8},
        {"id": 9, "x": 3.0, "y": 1.0},
        {"id": 10, "x": 4.0, "y": 1.0},
        {"id": 11, "x": 3.5, "y": 1.8},
    ]
    # Add two disjoint pairs separated slightly in y so oblique z shift creates/avoids FP.
    hyperedges = [
        {"id": 0, "nodes": [0, 1, 2]},
        {"id": 1, "nodes": [3, 4, 5]},
        {"id": 2, "nodes": [6, 7, 8]},
        {"id": 3, "nodes": [9, 10, 11]},
    ]
    return {"nodes": nodes, "hyperedges": hyperedges}


def geometry_from_dict(data, reg=REG):
    import json
    from tempfile import TemporaryDirectory
    with TemporaryDirectory() as tmp:
        p = Path(tmp) / "geom.json"
        p.write_text(json.dumps(data), encoding="utf-8")
        return make_geometry(p, reg)


class VisnotesExactTests(unittest.TestCase):
    def test_exhaustive_matches_enhanced_and_legacy_on_small_fixtures(self):
        for name in ("four-path", "five-cycle", "six-mixed"):
            geom = make_geometry(FIXTURES[name], REG)
            cap = 4 if name != "six-mixed" else 5
            for obj in ("pillar", "squared", "hybrid", "degree-span"):
                res_enh = verify_optimum(geom, cap, obj, 0.25, 0.005, 10.0, formulation="enhanced")
                self.assertEqual(res_enh["milp"]["status"], 0)
                if name == "four-path" and obj in ("pillar", "hybrid"):
                    res_leg = verify_optimum(geom, cap, obj, 0.25, 0.005, 10.0, formulation="legacy")
                    self.assertEqual(res_leg["milp"]["status"], 0)
                    self.assertAlmostEqual(res_enh["milp"]["value"], res_leg["milp"]["value"], places=8)

    def test_penetration_strict_vs_boundary_matches_compact_and_exhaustive(self):
        data = make_boundary_vs_strict_fixture()
        geom = geometry_from_dict(data)
        prob = prepare_problem(data, reg=REG)
        comp_obj = Objective(prob, Config(gamma=1.0))
        nm = extract_nonmember_faces(geom)
        self.assertEqual(nm, comp_obj.nonmember_faces)

        # Boundary-only coincidence: E0=0, E1=0, E2=2, E3=1 (v4 pillar is [0,2], E0 at lo=0)
        b_levels = (0, 0, 2, 1)
        bd = penetration_breakdown(geom, b_levels, nm)
        self.assertEqual(bd, {"strict": 0, "boundary": 1, "inclusive": 1})
        self.assertEqual(comp_obj.penetration_count(
            __import__("numpy").array(b_levels, dtype=__import__("numpy").int64)
        ), 1)

        # Strict interior: E0=1, E1=0, E2=2, E3=0
        s_levels = (1, 0, 2, 0)
        sd = penetration_breakdown(geom, s_levels, nm)
        self.assertEqual(sd, {"strict": 1, "boundary": 0, "inclusive": 1})

        # Zero-length pillar: E0=0, E1=0, E2=0, E3=1 -> 0 in all modes
        z_levels = (0, 0, 0, 1)
        zd = penetration_breakdown(geom, z_levels, nm)
        self.assertEqual(zd, {"strict": 0, "boundary": 0, "inclusive": 0})

        # Verify MILP matches exhaustive oracle under both strict and inclusive modes
        for mode in ("inclusive", "strict"):
            for ordering in ("cgl", "ext"):
                res = verify_optimum(
                    geom, 3, "hybrid", 0.25, 0.005, 10.0,
                    gamma=2.0, penetration_mode=mode, ordering=ordering,
                )
                self.assertEqual(res["milp"]["status"], 0)
                self.assertAlmostEqual(res["milp"]["value"], res["enumeration"]["value"], places=8)

    def test_proj35_4dir_table_and_delta_linearization_match_prototype_and_oracle(self):
        # Verify table matches option2_objective_prototype on organ_hematolymphoid
        h_path = Path(__file__).resolve().parents[1] / "experiments" / "visnotes_revision_01" / "data" / "organ_hematolymphoid.json"
        h_geom = make_geometry(h_path, REG)
        ctx = prepare_projection_context(h_geom)
        proto_pre = precompute_dataset_penalties(h_geom, ctx, 10, include_4dir=True)
        exact_pre = precompute_proj4_table(h_geom, 10)
        self.assertEqual(len(exact_pre["pairs"]), len(proto_pre["proj4_a"]))
        for row_idx, (a, b) in enumerate(exact_pre["pairs"]):
            self.assertEqual(int(a), int(proto_pre["proj4_a"][row_idx]))
            self.assertEqual(int(b), int(proto_pre["proj4_b"][row_idx]))
            for d in range(10):
                self.assertEqual(
                    int(exact_pre["counts"][row_idx, d]),
                    int(proto_pre["proj4_table"][row_idx, proto_pre["proj_offset"] + d]),
                )

        # Verify MILP with proj4_weight > 0 matches exhaustive enumeration on small fixture
        geom = geometry_from_dict(make_nonshare_oblique_fixture())
        res = verify_optimum(
            geom, 4, "hybrid", 0.25, 0.005, 10.0,
            gamma=0.25, proj4_weight=1.0,
        )
        self.assertEqual(res["milp"]["status"], 0)
        self.assertAlmostEqual(res["milp"]["value"], res["enumeration"]["value"], places=8)

    def test_root_lp_nonzero_and_edge_cases(self):
        h_path = Path(__file__).resolve().parents[1] / "experiments" / "visnotes_revision_01" / "data" / "organ_hematolymphoid.json"
        h_geom = make_geometry(h_path, REG)
        lp_legacy = milp_optimum(h_geom, 10, "hybrid", 0.25, 0.005, 10.0, formulation="legacy", lp_only=True)
        lp_enh = milp_optimum(h_geom, 10, "hybrid", 0.25, 0.005, 10.0, gamma=0.25, formulation="enhanced", lp_only=True)
        self.assertEqual(lp_legacy["status"], 0)
        self.assertEqual(lp_enh["status"], 0)
        self.assertLess(lp_legacy["root_lp_bound"], 0.01)
        self.assertGreater(lp_enh["root_lp_bound"], 75.0)
        self.assertEqual(lp_enh["vertex_clique_span_lb"], 68)
        self.assertEqual(lp_enh["max_clique_size"], 10)

        # Infeasible cap < clique_size
        infeasible = milp_optimum(h_geom, 9, "hybrid", 0.25, 0.005, 5.0, lp_only=True)
        self.assertEqual(infeasible["status"], 2)

        # Trivial cap=1 single triangle edge
        single = geometry_from_dict({
            "nodes": [
                {"id": 0, "x": 0.0, "y": 0.0},
                {"id": 1, "x": 1.0, "y": 0.0},
                {"id": 2, "x": 0.0, "y": 1.0},
            ],
            "hyperedges": [{"id": 0, "nodes": [0, 1, 2]}],
        })
        res_1 = milp_optimum(single, 1, "hybrid", 0.25, 0.005, 5.0)
        self.assertEqual(res_1["status"], 0)
        self.assertEqual(res_1["layers"], (0,))
        self.assertEqual(res_1["value"], 0.0)


if __name__ == "__main__":
    unittest.main()
