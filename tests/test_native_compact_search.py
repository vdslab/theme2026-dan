import unittest
from unittest.mock import patch

from native.compact_search import DEFAULT_LIBRARY
from solve_layers_compact import Config, OBJECTIVES, solve
from tests.test_solve_layers_compact import shared_vertex_path


@unittest.skipUnless(DEFAULT_LIBRARY.is_file(), "Build the native compact search library first.")
class NativeCompactSearchTests(unittest.TestCase):
    def test_warm_start_and_all_objectives_match_reference_on_small_input(self):
        data = shared_vertex_path()
        for objective in OBJECTIVES:
            with self.subTest(objective=objective):
                config = Config(
                    objective=objective, reg=0, max_iterations=360, seed=37,
                    warm_start_extra_layers=2, moves=("shift", "move", "swap", "kempe"),
                )
                layout, native = solve(data, config, backend="native")
                reference_layout, reference = solve(data, config, backend="python")
                self.assertEqual(layout, reference_layout)
                self.assertEqual(native["backend"], "native")
                for actual, expected in zip(native["stages"], reference["stages"], strict=True):
                    for field in (
                        "cap", "layers", "metrics", "moves", "optimized_value",
                        "iterations", "free_coordinate_updates",
                    ):
                        self.assertEqual(actual[field], expected[field], field)

    def test_deadline_at_first_stage_returns_feasible_initial_layout(self):
        _, report = solve(shared_vertex_path(), Config(time_budget=1e-9), backend="native")
        self.assertEqual(report["termination_reason"], "time_budget")
        self.assertEqual(report["iterations"], 0)
        self.assertEqual(report["metrics"]["overlap_violation_count"], 0)
        self.assertEqual(report["stages"][0]["layers"], report["initial_layers"])

    def test_zero_proposals_still_refines_free_coordinates(self):
        config = Config(max_iterations=0, optimize_free_edges=True)
        data = shared_vertex_path()
        native_layout, native = solve(data, config, backend="native")
        python_layout, reference = solve(data, config, backend="python")
        self.assertEqual(native_layout, python_layout)
        self.assertEqual(native["metrics"], reference["metrics"])
        self.assertEqual(native["stages"][0]["free_coordinate_updates"],
                         reference["stages"][0]["free_coordinate_updates"])

    def test_rng_cancellation_propagates_out_of_native_search(self):
        with patch("solve_layers_compact.random.Random") as factory:
            factory.return_value.randrange.side_effect = KeyboardInterrupt
            with self.assertRaises(KeyboardInterrupt):
                solve(shared_vertex_path(), Config(max_iterations=10), backend="native")

    def test_proj35_4dir_and_single_match_reference_python_and_native(self):
        data = shared_vertex_path()
        for proj_mode, z_align in (("4dir", True), ("single", False)):
            for pw in (0.5, 1.0):
                with self.subTest(proj_mode=proj_mode, proj_weight=pw):
                    cfg = Config(
                        gamma=0.25,
                        proj_weight=pw,
                        proj_mode=proj_mode,
                        max_iterations=300,
                        seed=11,
                        warm_start_extra_layers=1,
                        z_align=z_align,
                    )
                    layout_n, rep_n = solve(data, cfg, backend="native")
                    layout_p, rep_p = solve(data, cfg, backend="python")
                    self.assertEqual(layout_n, layout_p)
                    self.assertEqual(rep_n["metrics"], rep_p["metrics"])
                    self.assertAlmostEqual(rep_n["optimized_value"], rep_p["optimized_value"], places=10)
                    self.assertEqual(rep_n["metrics"]["overlap_violation_count"], 0)

    def test_penetration_mode_strict_matches_native_and_python(self):
        data = {
            "nodes": [
                {"id": 0, "x": 0.0, "y": 0.0},
                {"id": 1, "x": 4.0, "y": 0.0},
                {"id": 2, "x": 4.0, "y": 4.0},
                {"id": 3, "x": 0.0, "y": 4.0},
                {"id": 4, "x": 2.0, "y": 2.0},
                {"id": 5, "x": 1.5, "y": 5.0},
                {"id": 6, "x": 2.5, "y": 5.0},
                {"id": 7, "x": 1.0, "y": 1.0},
            ],
            "hyperedges": [
                {"id": 0, "nodes": [0, 1, 2, 3]},
                {"id": 1, "nodes": [4, 5, 6]},
                {"id": 2, "nodes": [4, 7]},
            ],
        }
        for mode in ("inclusive", "strict"):
            cfg = Config(
                gamma=1.5,
                penetration_mode=mode,
                proj_weight=0.5,
                proj_mode="4dir",
                max_iterations=250,
                seed=5,
            )
            out_n, rep_n = solve(data, cfg, backend="native")
            out_p, rep_p = solve(data, cfg, backend="python")
            self.assertEqual(out_n, out_p)
            self.assertEqual(rep_n["metrics"], rep_p["metrics"])
            self.assertAlmostEqual(rep_n["optimized_value"], rep_p["optimized_value"], places=10)
            m = rep_n["metrics"]
            self.assertEqual(
                m["pillar_penetration_count"],
                m["strict_interior_penetration_count"] + m["boundary_layer_coincidence_count"],
            )
