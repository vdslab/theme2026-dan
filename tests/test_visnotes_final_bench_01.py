"""Unit tests for visnotes_final_bench_01 benchmark runner and independent verifier."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from experiments.tree_optimization_comparison_01.review_results import make_geometry, read_json
from experiments.visnotes_final_bench_01.run_experiment import (
    ALL_CONDITIONS,
    DATASETS,
    DEFAULT_LIBRARY,
    REG,
    build_case_plan,
    compute_35_4dir_crossings,
    independent_penetration_and_spans,
    independent_strtree_overlaps,
    main as bench_main,
    prepare_projection_context,
    projected_crossing_counts,
)


class VisNotesFinalBenchTests(unittest.TestCase):
    def test_datasets_and_full_case_plan_match_specification(self):
        self.assertEqual(len(DATASETS), 13)
        for name, (_, path) in DATASETS.items():
            self.assertTrue(path.is_file(), f"Missing dataset {name}: {path}")
        cases = build_case_plan(list(DATASETS), list(ALL_CONDITIONS), [0, 1, 2, 3, 4])
        # 5 deterministic*13 + 3 proposed*13*5 + single*7*5 + 2 ablations*4*5 + tree_sa*3*3 = 344
        self.assertEqual(len(cases), 344)

    def test_independent_penetration_strict_and_boundary_separation(self):
        data = {
            "nodes": [
                {"id": 0, "x": 0.0, "y": 0.0},
                {"id": 1, "x": 4.0, "y": 0.0},
                {"id": 2, "x": 4.0, "y": 4.0},
                {"id": 3, "x": 0.0, "y": 4.0},
                {"id": 4, "x": 2.0, "y": 2.0},  # strictly inside E0
                {"id": 5, "x": 5.0, "y": 2.0},
                {"id": 6, "x": 5.0, "y": 3.0},
                {"id": 7, "x": 6.0, "y": 2.0},
                {"id": 8, "x": 6.0, "y": 3.0},
            ],
            "hyperedges": [
                {"id": 0, "nodes": [0, 1, 2, 3]},
                {"id": 1, "nodes": [4, 5, 6]},
                {"id": 2, "nodes": [4, 7, 8]},
            ],
        }
        # v4 is incident to E1, E2; E0 is non-member containing v4.
        # Case 1: E1=0, E2=2, E0=1 -> strict interior penetration
        res_strict = independent_penetration_and_spans(data, [1, 0, 2])
        self.assertEqual(res_strict["pillar_penetration_count"], 1)
        self.assertEqual(res_strict["strict_interior_penetration_count"], 1)
        self.assertEqual(res_strict["boundary_layer_coincidence_count"], 0)
        self.assertEqual(res_strict["worst_vertex_span"], 2)

        # Case 2: E1=0, E2=2, E0=0 -> boundary layer coincidence
        res_bnd = independent_penetration_and_spans(data, [0, 0, 2])
        self.assertEqual(res_bnd["pillar_penetration_count"], 1)
        self.assertEqual(res_bnd["strict_interior_penetration_count"], 0)
        self.assertEqual(res_bnd["boundary_layer_coincidence_count"], 1)

    def test_4dir_crossings_consistency_on_organ_hematolymphoid(self):
        _, path = DATASETS["organ_hematolymphoid"]
        geom = make_geometry(path, REG)
        self.assertEqual(independent_strtree_overlaps(geom.data), geom.overlaps)
        proj_ctx = prepare_projection_context(geom)
        levels = [i % 10 for i in range(geom.size)]
        p4 = compute_35_4dir_crossings(proj_ctx, levels)
        p45 = projected_crossing_counts(proj_ctx, levels, 35, azimuth=45.0)
        self.assertEqual(p4["az45_fp"], p45["projected_crossing_fp"])
        self.assertEqual(p4["az45_tp"], p45["projected_crossing_tp"])
        fps = [p4[f"az{az}_fp"] for az in (45, 135, 225, 315)]
        self.assertAlmostEqual(p4["mean_fp"], sum(fps) / 4.0)
        self.assertEqual(p4["max_fp"], max(fps))
        self.assertEqual(p4["min_fp"], min(fps))

    @unittest.skipUnless(DEFAULT_LIBRARY.is_file(), "Build the native compact search library first.")
    def test_end_to_end_mini_benchmark_and_resume(self):
        with TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "bench_out"
            argv = [
                "--output", str(out_dir),
                "--inputs", "organ_urologic",
                "--conditions", "dsatur", "dsatur+free", "base_3d", "proj35_4dir_w10", "proj35_single_w05", "no_shift", "warm_plus1_per_stage", "tree_sa",
                "--seeds", "0",
                "--max-iterations", "50",
                "--case-budget", "30",
                "--total-budget", "120",
            ]
            rc = bench_main(argv)
            self.assertEqual(rc, 0)
            summary = read_json(out_dir / "summary.json")
            self.assertTrue(summary["complete"])
            self.assertTrue(summary["sources_unchanged"])
            self.assertEqual(summary["total_cases"], 10)
            self.assertEqual(summary["case_counts"].get("verified"), 10)
            for c in summary["cases"]:
                self.assertEqual(c["overlap_violation_count"], 0)
                self.assertEqual(c["order_violation_count"], 0)
                self.assertIn("strict_interior_penetration_count", c)
                self.assertIn("boundary_layer_coincidence_count", c)
                self.assertIn("preprocessing_seconds", c)
                self.assertIn("search_elapsed_seconds", c)
                self.assertIn("proj35_4dir", c)
                for deg in ("35", "75", "90"):
                    p = c["projections"][deg]
                    self.assertEqual(p["projected_crossing_pairs"], p["projected_crossing_tp"] + p["projected_crossing_fp"])

            self.assertTrue((out_dir / "report.md").is_file())
            with (out_dir / "summary.csv").open("r", encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(len(rows), 10)

            # Verify --resume succeeds cleanly without re-running verified cases.
            rc_resume = bench_main([*argv, "--resume"])
            self.assertEqual(rc_resume, 0)
            summary2 = read_json(out_dir / "summary.json")
            self.assertTrue(summary2["complete"])
            self.assertEqual(summary2["case_counts"].get("verified"), 10)


if __name__ == "__main__":
    unittest.main()
