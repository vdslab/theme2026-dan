#!/usr/bin/env python3
"""Unit & real-data smoke tests for Phase 1B: Layer-Pressure-Driven Global XY-Z Co-Unfolding,
non-strawman Blind-XY-Unfold, Qu2022-Style-Reg contrast, and staged-tau monotonic Pareto."""

from __future__ import annotations

import json
import math
from pathlib import Path
import unittest

from experiments.visnotes_co_unfolding import (
    CoUnfoldConfig,
    passes_co_unfolding_gate,
    run_staged_co_unfolding_sweep,
    solve_blind_xy_unfold,
    solve_co_unfolding,
    solve_qu2022_style_reg,
)

ROOT = Path(__file__).resolve().parents[1]
MARSEILLE_PATH = ROOT / "experiments" / "visnotes_revision_01" / "data" / "marseille_fixed.json"
TVCG_PATH = ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tvcg.json"


def _rect_nodes(prefix: str, x0: float, y0: float, x1: float, y1: float) -> tuple[list[dict], list[str]]:
    ids = [f"{prefix}_0", f"{prefix}_1", f"{prefix}_2", f"{prefix}_3"]
    pts = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
    return [{"id": nid, "x": float(x), "y": float(y)} for nid, (x, y) in zip(ids, pts)], ids


def _make_synthetic_tower(n_blocks: int = 5) -> dict:
    nodes: list[dict] = []
    edges: list[dict] = []
    for k in range(n_blocks):
        off = 0.08 * k
        rn, rids = _rect_nodes(f"b{k}", 0.5 + off, 0.5 + off, 2.0 + off, 2.0 + off)
        nodes.extend(rn)
        edges.append({"id": f"e{k}", "nodes": rids})
    nodes.extend([
        {"id": "anc_0", "x": 8.5, "y": 4.5},
        {"id": "anc_1", "x": 9.5, "y": 4.5},
        {"id": "anc_2", "x": 9.0, "y": 5.5},
    ])
    edges.append({"id": "e_anchor", "nodes": ["anc_0", "anc_1", "anc_2"]})
    return {"nodes": nodes, "hyperedges": edges}


class TestPhase1BCoUnfoldingUnit(unittest.TestCase):
    def test_tau_zero_strictly_subsumes_fixed_xy(self) -> None:
        data = _make_synthetic_tower(4)
        cfg = CoUnfoldConfig(tau=0.0, t_alt=2, z_budget_mid=100, z_budget_final=200, seed=0)
        lay, rep = solve_co_unfolding(data, cfg)
        self.assertTrue(rep["verified"])
        self.assertTrue(rep["triple_fairness"]["triple_fairness_passed"])
        self.assertEqual(rep["triple_fairness"]["max_disp_norm"], 0.0)
        self.assertEqual(rep["triple_fairness"]["moved_node_count"], 0)
        self.assertEqual(rep["adaptive"]["overlap_violation_count"], 0)
        self.assertEqual(len(rep["rounds"]), 1)
        self.assertIn("initial_nodes", lay)
        self.assertIn("layer_heights", lay)
        self.assertIn("z_spacing", lay)

    def test_deterministic_co_unfolding_acceptance_gate(self) -> None:
        base = {
            "used_layer_count": 34,
            "mvar": 0.620,
            "sop50": 40,
            "b_phys": 360.0,
            "penetration_count": 5,
            "overlap_violation_count": 0,
        }
        # Triple fairness failure always rejected.
        ok, reason = passes_co_unfolding_gate(base, {**base, "used_layer_count": 20}, mode="free", triple_fairness_passed=False)
        self.assertFalse(ok)
        self.assertEqual(reason, "triple_fairness_failed")

        # Bounded: dk=2 allows MVAR drop up to 0.010 and B_phys up to +8%.
        cand_b_ok = {**base, "used_layer_count": 32, "mvar": 0.612, "b_phys": 385.0}
        self.assertTrue(passes_co_unfolding_gate(base, cand_b_ok, mode="bounded", triple_fairness_passed=True)[0])
        cand_b_bad = {**base, "used_layer_count": 32, "mvar": 0.605, "b_phys": 360.0}
        self.assertFalse(passes_co_unfolding_gate(base, cand_b_bad, mode="bounded", triple_fairness_passed=True)[0])

        # Free: dk=1 requires MVAR >= best; dk>=2 allows MVAR >= best - 0.010.
        cand_f_dk1_bad = {**base, "used_layer_count": 33, "mvar": 0.615, "b_phys": 360.0}
        self.assertFalse(passes_co_unfolding_gate(base, cand_f_dk1_bad, mode="free", triple_fairness_passed=True)[0])
        cand_f_dk2_ok = {**base, "used_layer_count": 32, "mvar": 0.615, "b_phys": 400.0}
        self.assertTrue(passes_co_unfolding_gate(base, cand_f_dk2_ok, mode="free", triple_fairness_passed=True)[0])

        # Same K: strict MVAR improvement without SOP50 / P / B_phys regression.
        cand_same_ok = {**base, "mvar": 0.625, "b_phys": 365.0}
        self.assertTrue(passes_co_unfolding_gate(base, cand_same_ok, mode="bounded", triple_fairness_passed=True)[0])
        cand_same_p_ok = {**base, "penetration_count": 2}
        self.assertTrue(passes_co_unfolding_gate(base, cand_same_p_ok, mode="bounded", triple_fairness_passed=True)[0])

    def test_ablation_flags_and_qu2022_wrapper(self) -> None:
        data = _make_synthetic_tower(4)
        base_kwargs = dict(
            tau=math.inf,
            t_alt=1,
            z_budget_mid=80,
            z_budget_final=120,
            phase_e_iters=20,
            phase_r_iters=20,
            detangler_time_budget=3.0,
            seed=0,
        )
        for flag_name in (
            "enable_cluster_detangler",
            "enable_layer_pressure",
            "enable_void_potential",
            "enable_elastic_to_rigid",
            "enable_canopy_sep",
            "enable_local_polish",
        ):
            cfg = CoUnfoldConfig(**{**base_kwargs, flag_name: False})
            _, rep = solve_co_unfolding(data, cfg)
            self.assertTrue(rep["verified"], msg=f"ablation {flag_name}=False failed verification")
            self.assertTrue(rep["triple_fairness"]["triple_fairness_passed"])
            short_key = flag_name.replace("enable_", "")
            self.assertFalse(rep["ablation_flags"][short_key])

        # Qu2022-Style-Reg contrast wrapper completes with zero Z overlap violations.
        _, rep_qu = solve_qu2022_style_reg(
            data,
            CoUnfoldConfig(z_budget_final=120, qu2022_iterations=40, qu2022_max_cycles=1, seed=0),
        )
        self.assertTrue(rep_qu["z_verified"])
        self.assertEqual(rep_qu["adaptive"]["overlap_violation_count"], 0)
        self.assertIn("triple_fairness", rep_qu)


class TestPhase1BRealDataSmoke(unittest.TestCase):
    def test_marseille_real_data_bounded_free_and_non_strawman_blind(self) -> None:
        self.assertTrue(MARSEILLE_PATH.exists())
        data = json.loads(MARSEILLE_PATH.read_text(encoding="utf-8-sig"))

        common = dict(
            t_alt=2,
            z_budget_mid=1500,
            z_budget_final=3000,
            phase_e_iters=45,
            phase_r_iters=35,
            detangler_time_budget=10.0,
            seed=0,
        )

        # 1) Proposed Fixed-XY baseline (tau=0.0)
        _, rep_fixed = solve_co_unfolding(data, CoUnfoldConfig(tau=0.0, **common))
        self.assertTrue(rep_fixed["verified"])
        self.assertEqual(rep_fixed["adaptive"]["used_layer_count"], 34)

        # 2) Non-strawman Blind-XY-Unfold (Bounded tau=0.25 & Free tau=inf)
        _, rep_blind_b = solve_blind_xy_unfold(data, CoUnfoldConfig(tau=0.25, **common))
        self.assertTrue(rep_blind_b["verified"], msg=f"blind bounded failed: {rep_blind_b['triple_fairness']['failure_reasons']}")
        self.assertTrue(rep_blind_b["triple_fairness"]["triple_fairness_passed"])
        self.assertGreaterEqual(rep_blind_b["triple_fairness"]["max_disp_norm"], 0.05)

        _, rep_blind_f = solve_blind_xy_unfold(data, CoUnfoldConfig(tau=math.inf, **common))
        self.assertTrue(rep_blind_f["verified"], msg=f"blind free failed: {rep_blind_f['triple_fairness']['failure_reasons']}")
        self.assertTrue(rep_blind_f["triple_fairness"]["triple_fairness_passed"])
        self.assertGreaterEqual(rep_blind_f["triple_fairness"]["max_disp_norm"], 0.05)

        # 3) Proposed Co-Unfolding Bounded (tau=0.25)
        lay_prop_b, rep_prop_b = solve_co_unfolding(data, CoUnfoldConfig(tau=0.25, **common))
        self.assertTrue(rep_prop_b["verified"], msg=f"prop bounded failed: {rep_prop_b['triple_fairness']['failure_reasons']}")
        self.assertTrue(rep_prop_b["triple_fairness"]["triple_fairness_passed"])
        self.assertLessEqual(rep_prop_b["triple_fairness"]["max_disp_norm"], 0.25 + 1e-9)
        self.assertLess(rep_prop_b["adaptive"]["used_layer_count"], 34)
        self.assertIn("initial_nodes", lay_prop_b)

        # 4) Proposed Co-Unfolding Free (tau=inf): substantial layer compression (target <= 20) & beats Blind-XY-Unfold.
        lay_prop_f, rep_prop_f = solve_co_unfolding(data, CoUnfoldConfig(tau=math.inf, **common))
        self.assertTrue(rep_prop_f["verified"], msg=f"prop free failed: {rep_prop_f['triple_fairness']['failure_reasons']}")
        self.assertTrue(rep_prop_f["triple_fairness"]["triple_fairness_passed"])
        self.assertLessEqual(
            rep_prop_f["adaptive"]["used_layer_count"],
            20,
            msg=f"Expected Marseilles Free K <= 20, got K={rep_prop_f['adaptive']['used_layer_count']}",
        )
        self.assertLess(
            rep_prop_f["adaptive"]["used_layer_count"],
            rep_blind_f["adaptive"]["used_layer_count"],
            msg=(
                f"Expected Proposed Free K ({rep_prop_f['adaptive']['used_layer_count']}) < "
                f"Blind Free K ({rep_blind_f['adaptive']['used_layer_count']})"
            ),
        )
        self.assertIn("initial_nodes", lay_prop_f)

    def test_dblp_tvcg_staged_tau_monotonic_pareto_smoke(self) -> None:
        self.assertTrue(TVCG_PATH.exists())
        data = json.loads(TVCG_PATH.read_text(encoding="utf-8-sig"))
        cfg = CoUnfoldConfig(
            t_alt=1,
            z_budget_mid=1200,
            z_budget_final=2500,
            phase_e_iters=35,
            phase_r_iters=30,
            detangler_time_budget=8.0,
            seed=0,
        )
        taus = (0.0, 0.06, 0.25, math.inf)
        sweep = run_staged_co_unfolding_sweep(data, taus=taus, cfg=cfg)
        self.assertEqual(len(sweep), len(taus))

        prev_k = 10**9
        for tau_val, lay, rep in sweep:
            self.assertTrue(rep["verified"], msg=f"tvcg tau={tau_val} failed: {rep['triple_fairness']['failure_reasons']}")
            self.assertTrue(rep["triple_fairness"]["triple_fairness_passed"])
            self.assertEqual(rep["adaptive"]["overlap_violation_count"], 0)
            self.assertIn("initial_nodes", lay)
            cur_k = rep["adaptive"]["used_layer_count"]
            self.assertLessEqual(cur_k, prev_k, msg=f"Non-monotonic K at tau={tau_val}: {cur_k} > {prev_k}")
            prev_k = cur_k
            if not math.isinf(tau_val):
                self.assertLessEqual(rep["triple_fairness"]["max_disp_norm"], tau_val + 1e-9)

        # Free stage strictly compresses DBLP-TVCG below K0=10.
        self.assertLess(sweep[-1][2]["adaptive"]["used_layer_count"], 10)


if __name__ == "__main__":
    unittest.main()
