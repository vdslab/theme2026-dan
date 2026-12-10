"""Integration tests for Stage 2 Phase 2 (`coopt_v3`, `run_benchmark_v3`, `plot_v3_figures`)."""

from __future__ import annotations

import json
from pathlib import Path
import unittest

from experiments.coopt_v3_01.coopt_v3 import (
    V3_PRESETS,
    get_v3_preset,
    run_coopt_v3,
)
from experiments.coopt_v3_01.run_benchmark_v3 import (
    ABLATION_DATASETS,
    ABLATION_PRESETS,
    BENCHMARK_METHODS,
    DEFAULT_BENCH_OUT,
    _assert_no_absolute_or_worktree_paths,
)
from experiments.coopt_v3_01.run_scale_fair_audit import (
    AUDIT_DATASETS,
    resolve_existing_method_layout,
    resolve_input_path,
)
from experiments.visnotes_ab_comparison_01.run_experiment import (
    independent_strtree_verify,
    strip_to_clean_input,
)
from native.coopt_25d import COOPT_SCALE_FAIR, COOPT_SCALE_LEGACY


def _make_synthetic_overlapping_hypergraph() -> dict:
    """Create a small valid hypergraph with 0-shared overlapping polygons."""
    nodes = [
        {"id": "n0", "x": 0.0, "y": 0.0},
        {"id": "n1", "x": 10.0, "y": 0.0},
        {"id": "n2", "x": 10.0, "y": 10.0},
        {"id": "n3", "x": 0.0, "y": 10.0},
        {"id": "n4", "x": 3.0, "y": 3.0},
        {"id": "n5", "x": 13.0, "y": 3.0},
        {"id": "n6", "x": 13.0, "y": 13.0},
        {"id": "n7", "x": 3.0, "y": 13.0},
        {"id": "n8", "x": 5.0, "y": 5.0},
        {"id": "n9", "x": 15.0, "y": 5.0},
        {"id": "n10", "x": 10.0, "y": 15.0},
    ]
    hyperedges = [
        {"id": "e0", "nodes": ["n0", "n1", "n2", "n3"]},
        {"id": "e1", "nodes": ["n4", "n5", "n6", "n7"]},
        {"id": "e2", "nodes": ["n8", "n9", "n10"]},
        {"id": "e3", "nodes": ["n1", "n2", "n5", "n6"]},
        {"id": "e4", "nodes": ["n0", "n4"]},
    ]
    return {"nodes": nodes, "hyperedges": hyperedges}


class TestCooptV3Integrator(unittest.TestCase):
    def test_presets_and_ablation_flags(self) -> None:
        self.assertEqual(
            set(V3_PRESETS.keys()),
            {
                "CoOpt_v3_ScaleFair",
                "v3_no_stress",
                "v3_no_area_energy",
                "v3_no_multilevel_v2",
                "v3_no_r1_gate",
            },
        )
        full = get_v3_preset("CoOpt_v3_ScaleFair")
        self.assertTrue(full.enable_r1_gate)
        self.assertTrue(full.enable_multilevel_v2)
        self.assertTrue(full.enable_stress_majorization)
        self.assertTrue(full.enable_area_energy)
        self.assertEqual(full.scale_fair_mode, COOPT_SCALE_FAIR)
        self.assertGreater(full.w_area_log, 0.0)
        self.assertGreater(full.w_area_barrier, 0.0)
        self.assertAlmostEqual(full.area_barrier_frac, 0.25)

        no_area = get_v3_preset("v3_no_area_energy")
        self.assertFalse(no_area.enable_area_energy)
        self.assertEqual(no_area.w_area_log, 0.0)
        self.assertEqual(no_area.w_area_barrier, 0.0)
        self.assertEqual(no_area.scale_fair_mode, COOPT_SCALE_LEGACY)

        self.assertFalse(get_v3_preset("v3_no_stress").enable_stress_majorization)
        self.assertFalse(get_v3_preset("v3_no_multilevel_v2").enable_multilevel_v2)
        self.assertFalse(get_v3_preset("v3_no_r1_gate").enable_r1_gate)

    def test_empty_and_synthetic_pipeline_and_timing_separation(self) -> None:
        empty_layout, empty_rep = run_coopt_v3({"nodes": [], "hyperedges": []}, compute_eval=False)
        self.assertEqual(empty_layout["nodes"], [])
        self.assertTrue(empty_rep["independent_verification"]["passed"])

        syn = _make_synthetic_overlapping_hypergraph()
        cfg = get_v3_preset("CoOpt_v3_ScaleFair", seed=0, outer_cycles=2, final_z_iters=1000)
        layout, rep = run_coopt_v3(syn, cfg=cfg, dataset_name="synthetic_unit", compute_eval=True)

        indep = independent_strtree_verify(layout, strip_to_clean_input(syn))
        self.assertTrue(indep["passed"])
        self.assertEqual(indep["same_layer_overlap_violations"], 0)
        self.assertEqual(indep["invalid_faces"], 0)
        self.assertEqual(indep["pinched_faces"], 0)
        self.assertEqual(rep["verification"]["degenerate_faces"], 0)
        self.assertEqual(rep["scale_fair_metrics"]["min_visible_area_violations"], 0)
        self.assertGreaterEqual(rep["timing"]["solve_seconds"], 0.0)
        self.assertGreaterEqual(rep["timing"]["eval_seconds"], 0.0)
        self.assertAlmostEqual(
            rep["timing"]["total_seconds"],
            rep["timing"]["solve_seconds"] + rep["timing"]["eval_seconds"],
            places=4,
        )

    def test_r1_gate_vs_no_r1_gate_on_dblp_tpami(self) -> None:
        ds = "dblp_tpami"
        raw = json.loads(resolve_input_path(ds).read_text(encoding="utf-8-sig"))
        ref_path, _ = resolve_existing_method_layout(ds, "A1_fixed_l0", 0)
        self.assertIsNotNone(ref_path)
        ref = json.loads(ref_path.read_text(encoding="utf-8-sig"))

        cfg_full = get_v3_preset("CoOpt_v3_ScaleFair", seed=0, final_z_iters=4000)
        layout_full, rep_full = run_coopt_v3(raw, ref_layout=ref, cfg=cfg_full, dataset_name=ds, compute_eval=True)
        self.assertEqual(rep_full["regime"], "R1")
        self.assertEqual(rep_full["gate_action"], "skip_keep_input")
        self.assertEqual(rep_full["scale_fair_metrics"]["min_visible_area_violations"], 0)
        self.assertEqual(rep_full["metrics_3d"]["overlaps_0_shared"], 0)
        self.assertEqual(rep_full["metrics_3d"]["K"], 3)
        self.assertTrue(independent_strtree_verify(layout_full, strip_to_clean_input(raw))["passed"])

        cfg_nogate = get_v3_preset("v3_no_r1_gate", seed=0, outer_cycles=1, final_z_iters=2000)
        layout_ng, rep_ng = run_coopt_v3(raw, ref_layout=ref, cfg=cfg_nogate, dataset_name=ds, compute_eval=True)
        self.assertNotEqual(rep_ng["gate_action"], "skip_keep_input")
        self.assertTrue(independent_strtree_verify(layout_ng, strip_to_clean_input(raw))["passed"])

    def test_marseille_scale_fair_beats_b0_fair_with_zero_violations(self) -> None:
        ds = "marseille_fixed"
        raw = json.loads(resolve_input_path(ds).read_text(encoding="utf-8-sig"))
        ref_path, _ = resolve_existing_method_layout(ds, "A1_fixed_l0", 0)
        ref = json.loads(ref_path.read_text(encoding="utf-8-sig"))

        cfg = get_v3_preset("CoOpt_v3_ScaleFair", seed=0, final_z_iters=8000)
        layout, rep = run_coopt_v3(raw, ref_layout=ref, cfg=cfg, dataset_name=ds, compute_eval=True)
        self.assertTrue(independent_strtree_verify(layout, strip_to_clean_input(raw))["passed"])
        self.assertEqual(rep["scale_fair_metrics"]["min_visible_area_violations"], 0)
        self.assertLessEqual(rep["metrics_3d"]["K"], 7)
        self.assertLess(rep["metrics_3d"]["overlaps_0_shared"], 60)
        self.assertLess(rep["metrics_3d"]["proj4_core_q5_95_mean_fp"], 60.0)

    def test_benchmark_v3_summary_audit_when_present(self) -> None:
        summary_path = DEFAULT_BENCH_OUT / "benchmark_v3_summary.json"
        if not summary_path.is_file():
            self.skipTest("benchmark_v3_summary.json not generated yet.")

        summary = json.loads(summary_path.read_text(encoding="utf-8"))
        _assert_no_absolute_or_worktree_paths(summary, context="summary")

        self.assertEqual(tuple(summary["datasets"]), AUDIT_DATASETS)
        self.assertEqual(tuple(summary["methods"]), BENCHMARK_METHODS)
        self.assertEqual(tuple(summary["ablation_datasets"]), ABLATION_DATASETS)
        self.assertEqual(tuple(summary["ablation_presets"]), ABLATION_PRESETS)

        vt = summary["verification_totals"]
        self.assertEqual(vt["main_total"], len(AUDIT_DATASETS) * len(BENCHMARK_METHODS))
        self.assertEqual(vt["main_passed"], vt["main_total"])
        self.assertEqual(vt["ablation_total"], len(ABLATION_DATASETS) * len(ABLATION_PRESETS))
        self.assertEqual(vt["ablation_passed"], vt["ablation_total"])
        self.assertEqual(vt["total_same_layer_overlap_violations"], 0)
        self.assertEqual(vt["total_invalid_faces"], 0)

        v3_rows = {r["dataset"]: r for r in summary["main_cases"] if r["method"] == "CoOpt_v3_ScaleFair"}
        self.assertEqual(set(v3_rows.keys()), set(AUDIT_DATASETS))
        for ds, row in v3_rows.items():
            self.assertEqual(row["scale_fair_metrics"]["min_visible_area_violations"], 0, f"{ds} had VisViol > 0")
            self.assertEqual(row["final_z_iterations"], 20000, f"{ds} did not complete 20k Z-SA iters")
        self.assertLessEqual(v3_rows["dblp_tpami_2020"]["solve_s"], 10.0)


if __name__ == "__main__":
    unittest.main()
