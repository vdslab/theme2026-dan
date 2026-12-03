"""Unit tests for visnotes_options_study_01 (Options 1, 2, 3)."""

from __future__ import annotations

import json
import math
from pathlib import Path
import random
import tempfile
import unittest

import numpy as np

from experiments.tree_optimization_comparison_01.review_results import make_geometry
from experiments.visnotes_metrics import projection_metrics, read_layout_metrics
from experiments.visnotes_options_study_01.option1_focus_context import (
    _rasterize_groups,
    measure_1hop_projection,
    select_1hop_viewer_style,
)
from experiments.visnotes_options_study_01.option2_objective_prototype import (
    Option2Condition,
    ProjectionAwareObjective,
    precompute_dataset_penalties,
    projected_fp_by_azimuth,
    solve_option2_case,
)
from experiments.visnotes_options_study_01.option3_angle_spacing_sweep import (
    compute_critical_thresholds,
    projected_crossing_counts_with_spacing,
    projection_metrics_with_spacing,
)
from experiments.visnotes_options_study_01.run_experiment import (
    BENCH_SUMMARY,
    build_report,
    generate_figures,
)
from experiments.visnotes_revision_bench_01.run_experiment import (
    DATASETS,
    REG,
    prepare_projection_context,
    projected_crossing_counts,
)
from solve_layers_compact import Config, ShiftCosts, initial_coloring, search_stage
from solve_layers_tree import prepare_problem


def _synthetic_fixture() -> dict:
    """Create a small hypergraph with shared faces, free edges, and non-sharing overlapping/nearby faces."""
    return {
        "nodes": [
            {"id": 0, "x": 0.0, "y": 0.0},
            {"id": 1, "x": 2.0, "y": 0.0},
            {"id": 2, "x": 1.0, "y": 2.0},
            {"id": 3, "x": 0.2, "y": 0.2},
            {"id": 4, "x": 2.2, "y": 0.2},
            {"id": 5, "x": 1.2, "y": 2.2},
            {"id": 6, "x": 5.0, "y": 5.0},
            {"id": 7, "x": 7.0, "y": 5.0},
            {"id": 8, "x": 6.0, "y": 7.0},
            {"id": 9, "x": 0.0, "y": 3.0},
        ],
        "hyperedges": [
            {"id": 10, "nodes": [0, 1, 2]},   # overlaps edge 11 without sharing vertices
            {"id": 11, "nodes": [3, 4, 5]},
            {"id": 12, "nodes": [0, 2, 9]},   # shares 0, 2 with edge 10 (no overlap or small)
            {"id": 13, "nodes": [6, 7, 8]},   # disjoint in 2D, lies along oblique camera ray
            {"id": 14, "nodes": [0, 6]},      # binary free edge connecting hub 0 and 6
        ],
    }


class OptionsStudyTests(unittest.TestCase):
    def test_select_1hop_viewer_style_scales_padding_with_span(self):
        data = _synthetic_fixture()
        nodes_by_id = {n["id"]: n for n in data["nodes"]}
        edges = data["hyperedges"]
        focus, ctx, nbrs, box = select_1hop_viewer_style(nodes_by_id, edges, hub_id=0, xy_span=10.0, pad_norm=0.02)
        self.assertEqual(focus, [0, 2, 4])
        self.assertEqual(nbrs, {0, 1, 2, 6, 9})
        # Edge 1 (3,4,5) bbox overlaps focus bbox; edge 3 (6,7,8) shares vertex 6
        self.assertEqual(sorted(ctx), [1, 3])
        self.assertAlmostEqual(box[0], -0.2)
        with self.assertRaises(ValueError):
            select_1hop_viewer_style(nodes_by_id, edges, hub_id=999, xy_span=10.0)

    def test_measure_1hop_projection_returns_consistent_counts(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "fixture.json"
            p.write_text(json.dumps(_synthetic_fixture()), encoding="utf-8")
            geom = make_geometry(p, REG)
        proj_ctx = prepare_projection_context(geom)
        res = measure_1hop_projection(geom, proj_ctx, [0, 1, 2, 3, 2], hub_id=0)
        self.assertEqual(res["focus_edge_count"], 3)
        self.assertEqual(res["context_edge_count"], 2)
        self.assertEqual(res["hub_span"], 2)
        self.assertEqual(
            res["union_crossing_pairs"],
            res["focus_crossing_pairs"] + res["fc_cross_crossing_pairs"] + res["context_crossing_pairs"],
        )
        self.assertGreaterEqual(res["zoomed_union_overdraw_px"], res["zoomed_focus_overdraw_px"])

    def test_option1_rasterize_90deg_zero_pillar_height(self):
        from shapely.geometry import Polygon
        poly = Polygon([(0.0, 0.0), (1.0, 0.0), (0.5, 1.0)])
        res90 = _rasterize_groups([(poly, True)], (0.5, 0.5), 1.0, 1.0, [0], [0], 45.0, 90.0, 1.0)
        self.assertEqual(res90["height_in_pixels"], 0.0)

    def test_option2_coordinate_and_component_deltas_match_exact_value(self):
        _, source_path = DATASETS["organ_hematolymphoid"]
        geom = make_geometry(source_path, REG)
        proj_ctx = prepare_projection_context(geom)
        prob = prepare_problem(geom.data, reg=REG)
        init = initial_coloring(prob, "anneal")
        cap = int(init.max()) + 1
        precomp = precompute_dataset_penalties(geom, proj_ctx, cap, include_4dir=True)

        for cond in (
            Option2Condition("sep", mode="sep_ov2d", weight=1.0, sep_target=2),
            Option2Condition("prox", mode="sep_prox03", weight=0.5, sep_target=3),
            Option2Condition("proj", mode="proj35_fp", weight=1.0, z_align=False),
            Option2Condition("proj4", mode="proj35_4dir_fp", weight=1.0, z_align=True),
        ):
            cfg = Config(method="anneal", objective="hybrid", alpha=0.25, gamma=0.25, reg=REG, z_align=cond.z_align)
            obj = ProjectionAwareObjective(prob, cfg, cond, precomp)
            targets = np.arange(cap, dtype=np.int64)
            base_val = obj.value(init)
            # Test coordinate_deltas on all free edges
            for edge in range(prob.n):
                if prob.adjacency[edge]:
                    continue
                deltas = obj.coordinate_deltas(init, edge, targets)
                for idx, t in enumerate(targets):
                    cand = init.copy()
                    cand[edge] = t
                    expected_delta = obj.value(cand) - base_val
                    self.assertAlmostEqual(deltas[idx], expected_delta, places=8)
            # Test component_shift_deltas
            total_sum = int(init.sum())
            for record in obj._component_records:
                deltas = obj.component_shift_deltas(init, record, targets, total_sum)
                for idx, t in enumerate(targets):
                    cand = init.copy()
                    cand[record["comp"]] = t
                    expected_delta = obj.value(cand) - base_val
                    self.assertAlmostEqual(deltas[idx], expected_delta, places=8)

        # Verify proj35_4dir_fp matches 4-azimuth mean FP and is Z-inversion invariant
        cfg4 = Config(method="anneal", objective="hybrid", alpha=0.25, gamma=0.25, reg=REG, z_align=True)
        cond4 = Option2Condition("proj4", mode="proj35_4dir_fp", weight=1.0, z_align=True)
        obj4 = ProjectionAwareObjective(prob, cfg4, cond4, precomp)
        az_fps = projected_fp_by_azimuth(proj_ctx, init)
        self.assertAlmostEqual(obj4.extra_penalty(init), sum(az_fps.values()) / 4.0, places=8)
        inverted = (cap - 1) - init
        self.assertAlmostEqual(obj4.value(init), obj4.value(inverted), places=8)

    def test_option2_gamma0_disables_shift_cache_safely(self):
        import time
        _, source_path = DATASETS["organ_hematolymphoid"]
        geom = make_geometry(source_path, REG)
        proj_ctx = prepare_projection_context(geom)
        prob = prepare_problem(geom.data, reg=REG)
        init = initial_coloring(prob, "anneal")
        cap = int(init.max()) + 1
        precomp = precompute_dataset_penalties(geom, proj_ctx, cap, include_4dir=False)
        cond = Option2Condition("proj35_gamma0", mode="proj35_fp", weight=1.0, z_align=False, gamma=0.0)
        cfg = Config(method="anneal", objective="hybrid", alpha=0.25, gamma=0.0, reg=REG, z_align=False, max_iterations=300)
        obj = ProjectionAwareObjective(prob, cfg, cond, precomp)
        self.assertFalse(ShiftCosts.supported(obj, cap))
        layers, stage = search_stage(obj, init, cap, 300, 0, random.Random(0), time.perf_counter(), None)
        self.assertEqual(len(layers), prob.n)
        self.assertAlmostEqual(stage["optimized_value"], obj.value(layers), places=8)

    def test_solve_option2_case_zero_violations_and_reproducible(self):
        _, source_path = DATASETS["organ_hematolymphoid"]
        geom = make_geometry(source_path, REG)
        proj_ctx = prepare_projection_context(geom)
        prob = prepare_problem(geom.data, reg=REG)
        cap = int(initial_coloring(prob, "anneal").max()) + 1
        precomp = precompute_dataset_penalties(geom, proj_ctx, cap)
        cond = Option2Condition("proj35_w10", mode="proj35_fp", weight=1.0, z_align=False)

        l1, r1, _ = solve_option2_case(geom, prob, precomp, cond, seed=0, max_iterations=200, time_budget=10.0)
        l2, r2, _ = solve_option2_case(geom, prob, precomp, cond, seed=0, max_iterations=200, time_budget=10.0)
        self.assertEqual(l1, l2)
        self.assertAlmostEqual(r1["optimized_value"], r2["optimized_value"], places=10)
        levels, metrics = read_layout_metrics(l1, geom, "test_opt2")
        self.assertEqual(metrics["overlap_violation_count"], 0)
        self.assertEqual(metrics["order_violation_count"], 0)
        self.assertEqual(len(levels), prob.n)

    def test_option3_spacing_1_matches_reference_and_90_is_invariant(self):
        _, source_path = DATASETS["organ_hematolymphoid"]
        geom = make_geometry(source_path, REG)
        proj_ctx = prepare_projection_context(geom)
        levels = [i % 10 for i in range(geom.size)]

        for el in (35, 75, 90):
            r_ref = projection_metrics(geom, levels, azimuth=45.0, elevation=float(el))
            r_new = projection_metrics_with_spacing(geom, levels, azimuth=45.0, elevation=float(el), spacing_mult=1.0)
            self.assertEqual(r_new["overdraw_pixel_count"], r_ref["overdraw_pixel_count"])
            self.assertEqual(r_new["covered_pixel_count"], r_ref["covered_pixel_count"])
            expected_pil = 0.0 if el == 90 else r_ref["projected_pillar_length_px"]
            self.assertAlmostEqual(r_new["projected_pillar_length_px"], expected_pil, places=8)

            c_ref = projected_crossing_counts(proj_ctx, levels, el)
            c_new = projected_crossing_counts_with_spacing(proj_ctx, levels, el, spacing_mult=1.0)
            self.assertEqual(c_new["projected_crossing_pairs"], c_ref["projected_crossing_pairs"])
            self.assertEqual(c_new["projected_crossing_fp"], c_ref["projected_crossing_fp"])

        # 90 deg must be identical across spacing_mult=0.5 and 3.0
        r90_a = projection_metrics_with_spacing(geom, levels, elevation=90.0, spacing_mult=0.5)
        r90_b = projection_metrics_with_spacing(geom, levels, elevation=90.0, spacing_mult=3.0)
        self.assertEqual(r90_a, r90_b)
        c90_a = projected_crossing_counts_with_spacing(proj_ctx, levels, elevation=90, spacing_mult=0.5)
        c90_b = projected_crossing_counts_with_spacing(proj_ctx, levels, elevation=90, spacing_mult=3.0)
        self.assertEqual(c90_a, c90_b)

    def test_option3_compute_critical_thresholds_detects_non_monotonic(self):
        els = (35, 45, 55, 60, 75, 90)
        # Proposed beats greedy-input at 35, 45 then loses at 55, 60, 75
        prop_ov = {35: 90, 45: 95, 55: 110, 60: 115, 75: 120, 90: 100}
        prop_fp = {35: 10, 45: 12, 55: 18, 60: 20, 75: 22, 90: 25}
        base_ov = {35: 100, 45: 100, 55: 100, 60: 100, 75: 100, 90: 100}
        base_fp = {35: 15, 45: 15, 55: 15, 60: 15, 75: 15, 90: 25}
        agg = []
        for el in els:
            for cond, ov, fp in (
                ("greedy-input", base_ov[el], base_fp[el]),
                ("dsatur", base_ov[el], base_fp[el]),
                ("proposed_gamma025", prop_ov[el], prop_fp[el]),
            ):
                agg.append({
                    "dataset": "syn",
                    "spacing_mult": 1.0,
                    "elevation_deg": el,
                    "condition": cond,
                    "overdraw_pixel_count": {"median": float(ov)},
                    "projected_crossing_pairs": {"median": float(fp)},
                    "projected_crossing_fp": {"median": float(fp)},
                    "projected_pillar_length_px": {"median": float(0 if el == 90 else 10)},
                })
        crits = compute_critical_thresholds(agg, elevations=els, datasets=("syn",), spacing_mults=(1.0,))
        c = crits[0]
        self.assertEqual(c["both_overdraw_and_fp_first_lt90"], 35)
        self.assertEqual(c["both_overdraw_and_fp_winning_angles_lt90"], [35, 45])
        self.assertFalse(c["both_overdraw_and_fp_is_monotonic_lt90"])


if __name__ == "__main__":
    unittest.main()
