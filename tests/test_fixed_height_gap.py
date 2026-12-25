#!/usr/bin/env python3
"""Unit tests for visnotes_fixed_height_gap_01 core math, wrappers, Invariant 4', and Exp B1 strict fixed-K SA."""

from __future__ import annotations

import json
import math
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_fixed_height_gap_01.fixed_height_core import (
    BENCH_DIR,
    audit_invariant_4_prime,
    build_layout_context,
    compute_congestion_at_delta_eff,
    compute_height_references,
    compute_physical_height_band_metrics,
    compute_s_factor,
    evaluate_gap_layout_metrics,
    solve_normalized_water_filling,
)
from experiments.visnotes_fixed_height_gap_01.run_exp_b1 import (
    ScaledPillarObjective,
    _EdgeDeltaEvaluator,
    solve_strict_fixed_k_sa,
)
from experiments.visnotes_readability_metrics import (
    compute_window_crossing_table,
    inject_crossing_table_into_objective,
)
from experiments.visnotes_visibility import (
    canonical_z_step,
    evaluate_visibility,
    extract_layers,
    solve_water_filling,
)
from solve_layers_compact import Config, extract_overlaps_strtree
from solve_layers_tree import prepare_problem


def _make_synthetic_layout() -> dict:
    """Small 4-polygon layout with overlaps, shared vertices, and a non-member interior vertex."""
    nodes = [
        {"id": 0, "x": 0.0, "y": 0.0},
        {"id": 1, "x": 0.4, "y": 0.0},
        {"id": 2, "x": 0.4, "y": 0.4},
        {"id": 3, "x": 0.0, "y": 0.4},
        {"id": 4, "x": 0.2, "y": 0.2},  # Inside face 0
        {"id": 5, "x": 0.6, "y": 0.2},
        {"id": 6, "x": 0.6, "y": 0.6},
        {"id": 7, "x": 0.2, "y": 0.6},
        {"id": 8, "x": 0.1, "y": 0.1},
        {"id": 9, "x": 0.5, "y": 0.1},
        {"id": 10, "x": 0.5, "y": 0.5},
        {"id": 11, "x": 0.1, "y": 0.5},
        {"id": 12, "x": 0.7, "y": 0.7},
        {"id": 13, "x": 0.9, "y": 0.7},
        {"id": 14, "x": 0.9, "y": 0.9},
        {"id": 15, "x": 0.7, "y": 0.9},
    ]
    hyperedges = [
        {"id": 0, "nodes": [0, 1, 2, 3], "layer": 0},
        {"id": 1, "nodes": [4, 5, 6, 7], "layer": 1},
        {"id": 2, "nodes": [8, 9, 10, 11], "layer": 2},
        {"id": 3, "nodes": [4, 12, 13, 14, 15], "layer": 3},  # Shares vertex 4 with face 1
        {"id": 4, "nodes": [0, 12, 15], "layer": 0},  # Shares 0, 12, 15 (creates pillars spanning 0..3)
    ]
    return {"nodes": nodes, "hyperedges": hyperedges}


class TestFixedHeightGap(unittest.TestCase):
    def test_normalized_wf_scale_invariance(self) -> None:
        """Normalized WF eliminates s^2 / s^3 distortion for beta_pil > 0 and beta_reg > 0."""
        congestion = [0.4, 1.1, 1.7, 2.2, 1.9, 1.0, 0.3]
        pillars = [4, 18, 30, 38, 25, 11, 2]
        base = solve_normalized_water_filling(
            congestion, pillars, s_factor=1.0, beta_pil=0.25, beta_reg=0.5,
        )
        u_base = np.asarray(base["u"], dtype=np.float64)
        for s in (1.25, 2.0, 5.0, 100.0):
            scaled = solve_normalized_water_filling(
                congestion, pillars, s_factor=s, beta_pil=0.25, beta_reg=0.5,
            )
            u_scaled = np.asarray(scaled["u"], dtype=np.float64)
            dh_scaled = np.asarray(scaled["delta_h"], dtype=np.float64)
            self.assertLess(float(np.max(np.abs(u_scaled - u_base))), 1e-13)
            self.assertLess(float(np.max(np.abs(dh_scaled / s - u_base))), 1e-13)
            self.assertAlmostEqual(scaled["objective_u"], scaled["objective_dh"], places=12)
            self.assertLessEqual(scaled["kkt_u"]["max_residual"], 1e-12)
            self.assertLessEqual(scaled["kkt_dh"]["max_residual"], 1e-12)

    def test_k_le_1_zero_division_guard(self) -> None:
        """K=1 and K=0 must not divide by zero."""
        sc1 = compute_s_factor(1, 0.75, 0.032)
        self.assertTrue(sc1["trivial_k_le_1"])
        self.assertEqual(sc1["s_factor"], 1.0)
        sc0 = compute_s_factor(0, 0.0, 0.032)
        self.assertTrue(sc0["trivial_k_le_1"])
        wf1 = solve_normalized_water_filling([], [], s_factor=5.0)
        self.assertTrue(wf1["trivial_k_le_1"])
        self.assertEqual(wf1["layer_heights"], [0.0])
        self.assertEqual(wf1["kkt_u"]["max_residual"], 0.0)
        self.assertEqual(wf1["kkt_dh"]["max_residual"], 0.0)
        audit = audit_invariant_4_prime(
            height_mode="normalized_fh_wf_deff",
            layers=[0, 0],
            layer_heights=[0.0],
            delta_ref=0.032,
            expected_total_height_phys=0.0,
            s_factor=1.0,
            overlap_violation_count=0,
            penetration_inclusive=0,
            reference_penetration_inclusive=0,
            b_int=0.0,
            b_unit_h=0.0,
            b_phys=0.0,
            wf_result=wf1,
        )
        self.assertTrue(audit["passed"], msg=str(audit["violations"]))

    def test_marseille_5x_feasible_and_kkt(self) -> None:
        """Unnormalized WF crashes at total_height=35; normalized WF succeeds with KKT <= 1e-12."""
        p = BENCH_DIR / "layouts" / "marseille_fixed" / "proposed_free_seed0.json"
        if not p.is_file():
            self.skipTest(f"Missing fixture: {p}")
        data = json.loads(p.read_text(encoding="utf-8-sig"))
        z = extract_layers(data)
        k_val = int(z.max()) + 1
        self.assertEqual(k_val, 8)
        zsp = data["z_spacing"]
        k_ref = int(zsp["k_ref"])
        delta_ref = canonical_z_step(k_ref)

        # Confirm old unnormalized call raises ValueError on total_height=35.0.
        with self.assertRaises(ValueError):
            solve_water_filling(zsp["congestion"], zsp["pillars"], total_height=35.0)

        refs = compute_height_references(k_ref, {"greedy_firstfit": 36, "proposed_free": k_val})
        sc_5x = compute_s_factor(k_val, refs["H_greedy"], delta_ref)
        self.assertAlmostEqual(sc_5x["s_factor"], 5.0, places=12)

        cong_deff = compute_congestion_at_delta_eff(
            data, z, delta_eff=sc_5x["delta_eff"], num_layers=k_val,
        )
        wf_5x = solve_normalized_water_filling(
            cong_deff["congestion"],
            cong_deff["pillars"],
            s_factor=sc_5x["s_factor"],
            beta_pil=0.25,
            beta_reg=0.0,
        )
        self.assertGreaterEqual(wf_5x["u_min"], 0.45 - 1e-12)
        self.assertLessEqual(wf_5x["u_max"], 2.25 + 1e-12)
        self.assertLessEqual(wf_5x["kkt_u"]["max_residual"], 1e-12)
        self.assertLessEqual(wf_5x["kkt_dh"]["max_residual"], 1e-12)

        # Compare against 1x solve using the exact same congestion vector to ensure no inversion.
        wf_1x_same_c = solve_normalized_water_filling(
            cong_deff["congestion"], cong_deff["pillars"], s_factor=1.0, beta_pil=0.25, beta_reg=0.0,
        )
        corr = float(np.corrcoef(wf_1x_same_c["u"], np.asarray(wf_5x["delta_h"]) / 5.0)[0, 1])
        self.assertGreater(corr, 0.999999999999)

        # Check Invariant 4' and strict B_int / B_phys separation.
        ctx = build_layout_context(data, z, delta_ref=delta_ref)
        m1 = evaluate_gap_layout_metrics(
            data, z, np.arange(k_val, dtype=np.float64), delta_ref=delta_ref, h_ref=refs["H_ref"], ctx=ctx,
        )
        m5 = evaluate_gap_layout_metrics(
            data, z, wf_5x["layer_heights"], delta_ref=delta_ref, h_ref=refs["H_ref"], ctx=ctx,
        )
        self.assertEqual(m1["b_int"], m5["b_int"])
        self.assertAlmostEqual(m5["b_phys"], m5["b_unit_h"] * delta_ref, places=12)
        self.assertEqual(m1["penetration_inclusive"], m5["penetration_inclusive"])

        audit = audit_invariant_4_prime(
            height_mode="normalized_fh_wf_deff",
            layers=z,
            layer_heights=wf_5x["layer_heights"],
            delta_ref=delta_ref,
            expected_total_height_phys=refs["H_greedy"],
            s_factor=5.0,
            overlap_violation_count=m5["overlap_violation_count"],
            penetration_inclusive=m5["penetration_inclusive"],
            reference_penetration_inclusive=m1["penetration_inclusive"],
            b_int=m5["b_int"],
            b_unit_h=m5["b_unit_h"],
            b_phys=m5["b_phys"],
            wf_result=wf_5x,
        )
        self.assertTrue(audit["passed"], msg=str(audit["violations"]))

    def test_b_int_vs_b_phys_separation_and_pz_invariance(self) -> None:
        """B_int stays constant across s, B_phys scales linearly with s*delta_ref, P(z) stays invariant."""
        data = _make_synthetic_layout()
        z = extract_layers(data)
        k_val = int(z.max()) + 1
        delta_ref = 0.03
        h_ref = (k_val - 1) * delta_ref
        ctx = build_layout_context(data, z, delta_ref=delta_ref)

        m1 = evaluate_gap_layout_metrics(
            data, z, np.arange(k_val, dtype=np.float64), delta_ref=delta_ref, h_ref=h_ref, ctx=ctx,
        )
        m4 = evaluate_gap_layout_metrics(
            data, z, 4.0 * np.arange(k_val, dtype=np.float64), delta_ref=delta_ref, h_ref=h_ref, ctx=ctx,
        )
        self.assertEqual(m1["b_int"], m4["b_int"])
        self.assertAlmostEqual(m4["b_unit_h"], 4.0 * m1["b_unit_h"], places=12)
        self.assertAlmostEqual(m4["b_phys"], 4.0 * m1["b_phys"], places=12)
        self.assertAlmostEqual(m4["ink_ratio_35"], 4.0 * m1["ink_ratio_35"], places=12)
        self.assertEqual(m1["penetration_inclusive"], m4["penetration_inclusive"])
        self.assertEqual(m1["penetration_strict"], m4["penetration_strict"])
        self.assertEqual(m1["penetration_boundary"], m4["penetration_boundary"])

        # Parity check vs visnotes_visibility.evaluate_visibility.
        ref_vis = evaluate_visibility(
            data, z, 4.0 * np.arange(k_val, dtype=np.float64), z_step_ratio=delta_ref,
        )
        self.assertAlmostEqual(m4["mvar_35"], ref_vis["mvar"], places=12)
        self.assertAlmostEqual(m4["cvr80_35"], ref_vis["cvr80"], places=12)
        self.assertEqual(m4["sop50_35"], ref_vis["sop50"])

        # Band window full-span parity check.
        band_all = compute_physical_height_band_metrics(
            data, z, np.arange(k_val, dtype=np.float64), delta_ref=delta_ref, band_delta_h=10.0,
        )
        self.assertAlmostEqual(band_all["mvar_mean"], m1["mvar_35"], places=12)
        self.assertAlmostEqual(band_all["x25d_band"], m1["x25d"], places=12)
        self.assertLessEqual(m4["x25d_band_5dv"], m4["x25d"] + 1e-12)

    def test_delta_eff_wrapper_and_scaled_pillar_objective(self) -> None:
        """delta_eff wrapper propagates scale; ScaledPillarObjective matches s*B_idx hand formula."""
        data = _make_synthetic_layout()
        z = extract_layers(data)
        k_val = int(z.max()) + 1
        c1 = compute_congestion_at_delta_eff(data, z, delta_eff=0.02, num_layers=k_val)
        c2 = compute_congestion_at_delta_eff(data, z, delta_eff=0.20, num_layers=k_val)
        self.assertEqual(c1["delta_eff"], 0.02)
        self.assertEqual(c2["delta_eff"], 0.20)
        self.assertGreaterEqual(c1["omega_asym_total"], c2["omega_asym_total"])

        overlaps = extract_overlaps_strtree(data)
        problem = prepare_problem(data, reg=1e-5, overlaps=overlaps)
        cfg1 = Config(
            method="anneal", objective="hybrid", alpha=0.25, gamma=0.25,
            proj_weight=0.0, canopy_weight=1.0, z_step_ratio=0.05, guided_prob=0.5,
        )
        obj1 = ScaledPillarObjective(problem, cfg1, pillar_scale=1.0, proj_cap=k_val, canopy_cap=k_val)
        objs = ScaledPillarObjective(problem, cfg1, pillar_scale=3.5, proj_cap=k_val, canopy_cap=k_val)
        tbl = compute_window_crossing_table(data, k_val, 0.05, w_vis=5, normalize_canvas="never")
        inject_crossing_table_into_objective(obj1, tbl, 0.05)
        inject_crossing_table_into_objective(objs, tbl, 0.05)

        m_z = obj1.metrics(z)
        diff = objs.value(z) - obj1.value(z)
        self.assertAlmostEqual(diff, (3.5 - 1.0) * float(m_z["pillar_length"]), places=12)
        self.assertAlmostEqual(objs.value(z), objs.reported_value(objs.metrics(z)), places=12)

        # Verify ScaledPillarObjective.coordinate_deltas matches exact value() diffs
        # on an unconstrained (free) edge when present.
        free_edge_data = _make_synthetic_layout()
        free_edge_data["nodes"].extend([
            {"id": 16, "x": 0.92, "y": 0.05},
            {"id": 17, "x": 0.99, "y": 0.05},
            {"id": 18, "x": 0.95, "y": 0.15},
        ])
        free_edge_data["hyperedges"].append({"id": 5, "nodes": [16, 17, 18], "layer": 2})
        free_edge_data["hyperedges"][3]["nodes"].append(16)
        zf = extract_layers(free_edge_data)
        pf = prepare_problem(free_edge_data, reg=1e-5, overlaps=extract_overlaps_strtree(free_edge_data))
        objf = ScaledPillarObjective(pf, cfg1, pillar_scale=3.5, proj_cap=k_val, canopy_cap=k_val)
        tblf = compute_window_crossing_table(free_edge_data, k_val, 0.05, w_vis=5, normalize_canvas="never")
        inject_crossing_table_into_objective(objf, tblf, 0.05)
        targets = np.arange(k_val, dtype=np.int64)
        deltas = objf.coordinate_deltas(zf, 5, targets)
        v0 = objf.value(zf)
        for t in targets.tolist():
            zc = zf.copy()
            zc[5] = t
            self.assertAlmostEqual(float(deltas[t]), float(objf.value(zc) - v0), places=11)

        # Verify _EdgeDeltaEvaluator matches exact objective.value() diff on ALL edges (constrained + free).
        edge_eval = _EdgeDeltaEvaluator(objf)
        for e_idx in range(pf.n):
            for t in targets.tolist():
                zc = zf.copy()
                zc[e_idx] = t
                d_fast = edge_eval.delta_single(zf, e_idx, t)
                d_exact = float(objf.value(zc) - v0)
                self.assertAlmostEqual(d_fast, d_exact, places=10)

    def test_strict_fixed_k_no_empty_layers(self) -> None:
        """Strict fixed-K SA forbids empty layers across all iterations even with spare K."""
        data = _make_synthetic_layout()
        # Assign 5 distinct layers (clearly redundant vs overlap chromatic number) so
        # naive SA would aggressively collapse layers if empty layers were permitted.
        z_init = np.array([0, 1, 2, 3, 4], dtype=np.int64)
        k_val = int(z_init.max()) + 1
        overlaps = extract_overlaps_strtree(data)
        problem = prepare_problem(data, reg=1e-5, overlaps=overlaps)
        cfg = Config(
            method="anneal", objective="hybrid", alpha=0.25, gamma=0.25,
            layer_cap=k_val, proj_weight=0.0, canopy_weight=1.0, z_step_ratio=0.05, guided_prob=0.5,
        )
        obj = ScaledPillarObjective(problem, cfg, pillar_scale=5.0, proj_cap=k_val, canopy_cap=k_val)
        tbl = compute_window_crossing_table(data, k_val, 0.05, w_vis=5, normalize_canvas="never")
        inject_crossing_table_into_objective(obj, tbl, 0.05)

        z_opt, stats = solve_strict_fixed_k_sa(obj, z_init, budget=200, seed=0, verify_every=25)
        self.assertEqual(stats["fixed_k"], k_val)
        self.assertEqual(stats["used_layers"], k_val)
        self.assertEqual(stats["empty_layer_count"], 0)
        self.assertEqual(int(len(np.unique(z_opt))), k_val)
        self.assertTrue(np.all(np.bincount(z_opt, minlength=k_val) >= 1))
        for a, b in overlaps:
            self.assertNotEqual(int(z_opt[a]), int(z_opt[b]))
        self.assertLessEqual(stats["final_value"], stats["init_value"] + 1e-12)

    def test_invariant_4_prime_detects_violations(self) -> None:
        """Invariant 4' auditor must flag height, empty-layer, P(z), overlap, and order violations."""
        bad = audit_invariant_4_prime(
            height_mode="normalized_fh_wf_deff",
            layers=[0, 2],
            layer_heights=[0.0, 2.0, 1.0],
            delta_ref=0.05,
            expected_total_height_phys=0.20,
            s_factor=2.0,
            overlap_violation_count=1,
            penetration_inclusive=3,
            reference_penetration_inclusive=1,
            b_int=2.0,
            b_unit_h=4.0,
            b_phys=0.10,
        )
        self.assertFalse(bad["passed"])
        self.assertFalse(bad["height_ok"])
        self.assertFalse(bad["pz_vertical_invariance_ok"])
        self.assertFalse(bad["b_phys_separation_ok"])
        self.assertEqual(bad["empty_layer_count"], 1)
        self.assertEqual(bad["height_order_violation_count"], 1)
        self.assertEqual(bad["overlap_violation_count"], 1)


if __name__ == "__main__":
    unittest.main()
