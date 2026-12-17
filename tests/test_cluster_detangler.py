#!/usr/bin/env python3
"""Unit tests for Phase 1A: Triple Fairness Auditor, Layer-Pressure Diagnostics,
All-8 Dataset Initial K_pack Diagnostics, and Cluster Detangler v2."""

from __future__ import annotations

import copy
import json
import math
from pathlib import Path
import unittest

import numpy as np

from experiments.cluster_detangler import (
    ClusterDetanglerConfig,
    run_cluster_detangler,
)
from experiments.visnotes_co_unfolding_diag import (
    PUBLIC_DATASETS,
    compute_layer_pressure_diagnostics,
    diagnose_all_datasets,
    evaluate_triple_fairness,
    format_diagnostics_markdown,
)
from experiments.visnotes_visibility import canonical_z_step

ROOT = Path(__file__).resolve().parents[1]
MARSEILLE_PATH = ROOT / "experiments" / "visnotes_revision_01" / "data" / "marseille_fixed.json"


def _rect_nodes(prefix: str, x0: float, y0: float, x1: float, y1: float) -> tuple[list[dict], list[str]]:
    ids = [f"{prefix}_0", f"{prefix}_1", f"{prefix}_2", f"{prefix}_3"]
    pts = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
    return [{"id": nid, "x": float(x), "y": float(y)} for nid, (x, y) in zip(ids, pts)], ids


def _make_multi_component_tower(n_blocks: int = 6) -> dict:
    """n_blocks independent squares piled at the left of a wide canvas (omega = n_blocks)."""
    nodes: list[dict] = []
    edges: list[dict] = []
    for k in range(n_blocks):
        off = 0.08 * k
        rn, rids = _rect_nodes(f"b{k}", 0.5 + off, 0.5 + off, 2.0 + off, 2.0 + off)
        nodes.extend(rn)
        edges.append({"id": f"e{k}", "nodes": rids})
    # Distant isolated small triangle anchors a wide 10 x 6 canvas with ample dead space.
    nodes.extend([
        {"id": "anc_0", "x": 9.0, "y": 5.0},
        {"id": "anc_1", "x": 10.0, "y": 5.0},
        {"id": "anc_2", "x": 9.5, "y": 6.0},
    ])
    edges.append({"id": "e_anchor", "nodes": ["anc_0", "anc_1", "anc_2"]})
    return {"nodes": nodes, "hyperedges": edges}


def _make_single_component_circular_chord_tower() -> dict:
    """Single connected component of chord triangles on the unit circle inside a wide 10 x 6 canvas.

    Mimics the Marseilles '13 topology: 4 disjoint tightly shared triangle communities whose
    vertices sit on opposite arcs of the unit circle (creating a dense central overlap clique
    around the origin), linked by light bridge triangles into a single connected component,
    with wide unused canvas on the right.
    """
    nodes: list[dict] = []
    edges: list[dict] = []
    n_circle = 32
    for i in range(n_circle):
        ang = 2.0 * math.pi * i / n_circle
        nodes.append({"id": f"c{i}", "x": math.cos(ang), "y": math.sin(ang)})

    e_id = 0
    for c_idx in range(4):
        a0 = c_idx * 4
        b0 = 16 + c_idx * 4
        verts = [a0, a0 + 1, a0 + 2, b0, b0 + 1, b0 + 2]
        tri_specs = [
            (verts[0], verts[1], verts[3]),
            (verts[1], verts[2], verts[4]),
            (verts[0], verts[2], verts[5]),
        ]
        for u, v, w in tri_specs:
            tri = sorted((u, v, w))
            edges.append({"id": f"chord_{e_id}", "nodes": [f"c{tri[0]}", f"c{tri[1]}", f"c{tri[2]}"]})
            e_id += 1

    # Light bridge triangles along the perimeter linking all 4 communities into 1 connected component.
    for c_idx in range(4):
        u = c_idx * 4 + 2
        v = c_idx * 4 + 3
        w = (c_idx * 4 + 4) % n_circle
        tri = sorted((u, v, w))
        edges.append({"id": f"bridge_{c_idx}", "nodes": [f"c{tri[0]}", f"c{tri[1]}", f"c{tri[2]}"]})

    # Far small disconnected triangle defines a wide empty canvas on the right/bottom.
    nodes.extend([
        {"id": "pad0", "x": 8.2, "y": -2.5},
        {"id": "pad1", "x": 9.0, "y": -2.5},
        {"id": "pad2", "x": 8.6, "y": -1.7},
    ])
    edges.append({"id": "pad_face", "nodes": ["pad0", "pad1", "pad2"]})
    return {"nodes": nodes, "hyperedges": edges}


class TestTripleFairnessAndDiagnostics(unittest.TestCase):
    def test_triple_fairness_bounded_and_free_identity_and_violations(self) -> None:
        ref = _make_multi_component_tower(n_blocks=4)
        k_ref = 4
        d_vis = canonical_z_step(k_ref)

        # 1) Identity passes both Bounded and Free modes.
        id_with_z = copy.deepcopy(ref)
        id_with_z["z_spacing"] = {"mode": "adaptive", "z_step_ratio": d_vis, "k_ref": k_ref}
        tf_b = evaluate_triple_fairness(
            ref, id_with_z, mode="bounded", tau=0.25, k_ref=k_ref, delta_vis=d_vis, require_z_spacing=True,
        )
        tf_f = evaluate_triple_fairness(
            ref, id_with_z, mode="free", tau=float("inf"), k_ref=k_ref, delta_vis=d_vis, require_z_spacing=True,
        )
        self.assertTrue(tf_b["triple_fairness_passed"])
        self.assertTrue(tf_f["triple_fairness_passed"])
        self.assertEqual(tf_b["failure_reasons"], [])
        self.assertEqual(tf_f["failure_reasons"], [])
        self.assertEqual(tf_b["k_pack_before"], tf_b["k_pack_after"])
        self.assertGreaterEqual(tf_b["k_pack_before"], 1)

        # 2) Canvas out-of-bounds violation (Invariant 1).
        out_box = copy.deepcopy(ref)
        out_box["nodes"][0]["x"] -= 3.0  # well outside 5% padded canvas
        tf_box = evaluate_triple_fairness(ref, out_box, mode="free", k_ref=k_ref, delta_vis=d_vis)
        self.assertFalse(tf_box["invariant1_passed"])
        self.assertGreater(tf_box["canvas_violation_count"], 0)
        self.assertFalse(tf_box["triple_fairness_passed"])

        # 3) Bounded tau exceeded inside canvas (Invariant 1).
        over_tau = copy.deepcopy(ref)
        for i in range(4):
            over_tau["nodes"][i]["x"] += 2.0  # inside canvas, but ~0.21 * S_ref > tau=0.10
        tf_tau = evaluate_triple_fairness(ref, over_tau, mode="bounded", tau=0.10, k_ref=k_ref, delta_vis=d_vis)
        self.assertFalse(tf_tau["tau_satisfied"])
        self.assertFalse(tf_tau["invariant1_passed"])

        # 4) Area shrinking violation (Invariant 2) in both Bounded and Free modes.
        shrunk = copy.deepcopy(ref)
        # Shrink all squares to 25% area (0.5x linear scale -> violates Bounded [0.55,1.55] and Free median>=0.75).
        for e in shrunk["hyperedges"]:
            if not str(e["id"]).startswith("e"):
                continue
            ids = set(e["nodes"])
            pts = [n for n in shrunk["nodes"] if n["id"] in ids]
            cx = sum(n["x"] for n in pts) / len(pts)
            cy = sum(n["y"] for n in pts) / len(pts)
            for n in pts:
                n["x"] = cx + 0.5 * (n["x"] - cx)
                n["y"] = cy + 0.5 * (n["y"] - cy)
        tf_sh_b = evaluate_triple_fairness(ref, shrunk, mode="bounded", tau=0.5, k_ref=k_ref, delta_vis=d_vis)
        tf_sh_f = evaluate_triple_fairness(ref, shrunk, mode="free", k_ref=k_ref, delta_vis=d_vis)
        self.assertFalse(tf_sh_b["invariant2_passed"])
        self.assertFalse(tf_sh_f["invariant2_passed"])
        self.assertLess(tf_sh_f["median_area_ratio"], 0.75)

        # 5) Self-intersection (bowtie) violation (Invariant 2).
        bow = copy.deepcopy(ref)
        bow["nodes"][1]["x"], bow["nodes"][2]["x"] = bow["nodes"][2]["x"], bow["nodes"][1]["x"]
        bow["nodes"][1]["y"], bow["nodes"][2]["y"] = bow["nodes"][2]["y"], bow["nodes"][1]["y"]
        tf_bow = evaluate_triple_fairness(ref, bow, mode="free", k_ref=k_ref, delta_vis=d_vis)
        self.assertGreater(tf_bow["self_intersection_count"], 0)
        self.assertFalse(tf_bow["invariant2_passed"])

        # 6) Orientation flip violation (Invariant 2): reflect b0 horizontally.
        flip = copy.deepcopy(ref)
        cx0 = sum(flip["nodes"][i]["x"] for i in range(4)) / 4.0
        for i in range(4):
            flip["nodes"][i]["x"] = 2.0 * cx0 - flip["nodes"][i]["x"]
        tf_flip = evaluate_triple_fairness(ref, flip, mode="free", k_ref=k_ref, delta_vis=d_vis)
        self.assertGreater(tf_flip["orientation_flip_count"], 0)
        self.assertFalse(tf_flip["invariant2_passed"])

        # 7) Frozen initially invalid face moved violation (Invariant 2).
        ref_bw = copy.deepcopy(ref)
        ref_bw["nodes"].extend([
            {"id": "bw0", "x": 5.0, "y": 1.0},
            {"id": "bw1", "x": 6.0, "y": 2.0},
            {"id": "bw2", "x": 6.0, "y": 1.0},
            {"id": "bw3", "x": 5.0, "y": 2.0},
        ])
        ref_bw["hyperedges"].append({"id": "e_bw", "nodes": ["bw0", "bw1", "bw2", "bw3"]})
        moved_bw = copy.deepcopy(ref_bw)
        moved_bw["nodes"][-1]["x"] += 0.1
        tf_bw = evaluate_triple_fairness(ref_bw, moved_bw, mode="free", k_ref=k_ref, delta_vis=d_vis)
        self.assertEqual(tf_bw["initial_invalid_or_degenerate_face_count"], 1)
        self.assertEqual(tf_bw["frozen_invalid_face_moved_count"], 1)
        self.assertFalse(tf_bw["invariant2_passed"])

        # 8) Z-step mismatch violation (Invariant 3).
        bad_z = copy.deepcopy(ref)
        bad_z["z_spacing"] = {"mode": "adaptive", "z_step_ratio": d_vis * 1.5, "k_ref": k_ref}
        tf_z = evaluate_triple_fairness(ref, bad_z, mode="free", k_ref=k_ref, delta_vis=d_vis, require_z_spacing=True)
        self.assertFalse(tf_z["invariant3_passed"])
        self.assertFalse(tf_z["triple_fairness_passed"])

    def test_layer_pressure_diagnostics_outputs_valid_arrays_and_grid(self) -> None:
        data = _make_multi_component_tower(n_blocks=5)
        diag = compute_layer_pressure_diagnostics(data, grid_size=16, seed=0)
        self.assertEqual(diag["omega"], 5)
        pi = diag["face_pressure"]
        self.assertEqual(len(pi), len(data["hyperedges"]))
        self.assertTrue(np.all(pi >= 0.0) and np.all(pi <= 1.0))
        # High-pressure piled squares must have strictly higher pressure than the isolated anchor triangle.
        self.assertGreater(float(pi[0]), float(pi[-1]) + 0.3)
        self.assertEqual(len(diag["pair_a"]), len(diag["pair_b"]))
        self.assertEqual(len(diag["pair_a"]), len(diag["pair_weight"]))
        self.assertEqual(len(diag["pair_a"]), len(diag["pair_margin"]))
        self.assertGreater(len(diag["pair_a"]), 0)
        self.assertTrue(np.all(diag["pair_a"] < diag["pair_b"]))
        self.assertTrue(np.all(diag["pair_weight"] > 0.0))
        self.assertEqual(diag["rho_grid"].shape, (16, 16))
        self.assertEqual(diag["rho_smooth"].shape, (16, 16))
        self.assertGreater(len(diag["void_cells"]), 0)
        self.assertGreater(diag["empty_cell_ratio"], 0.4)

    def test_diagnose_all_8_public_datasets_k_pack_and_regimes(self) -> None:
        rows = diagnose_all_datasets(PUBLIC_DATASETS)
        self.assertEqual(len(rows), 8)
        by_key = {r["key"]: r for r in rows}
        for ds in PUBLIC_DATASETS:
            self.assertIn(ds.key, by_key)
            r = by_key[ds.key]
            self.assertGreaterEqual(r["k0_dsatur"], 1)
            self.assertGreaterEqual(r["omega0"], 1)
            self.assertGreaterEqual(r["k_pack"], 1)
            self.assertAlmostEqual(r["delta_vis"], canonical_z_step(r["k0_dsatur"]), places=12)
            self.assertIn(r["regime"], ("Regime A", "Regime B", "Regime C"))

        # Known Marseilles '13 baseline invariants.
        m = by_key["marseille_fixed"]
        self.assertEqual(m["k0_dsatur"], 34)
        self.assertEqual(m["omega0"], 34)
        self.assertGreater(m["w0_ratio"], 0.80)
        self.assertGreater(m["empty_cell_ratio"], 0.50)

        md = format_diagnostics_markdown(rows)
        for ds in PUBLIC_DATASETS:
            self.assertIn(ds.display_name, md)


class TestClusterDetanglerV2(unittest.TestCase):
    def test_tau_zero_is_strict_identity(self) -> None:
        data = _make_multi_component_tower(n_blocks=4)
        out, rep = run_cluster_detangler(
            data, cfg=ClusterDetanglerConfig(mode="bounded", tau=0.0, seed=0),
        )
        self.assertFalse(rep["accepted"])
        self.assertTrue(rep["triple_fairness"]["triple_fairness_passed"])
        self.assertEqual(rep["triple_fairness"]["max_disp_norm"], 0.0)
        self.assertEqual(rep["omega_after"], rep["omega_before"])
        self.assertEqual(out["nodes"], data["nodes"])

    def test_multi_component_tower_unfolds_dramatically_with_zero_violations(self) -> None:
        data = _make_multi_component_tower(n_blocks=6)

        # Bounded mode (tau=0.35)
        _, rep_b = run_cluster_detangler(
            data, cfg=ClusterDetanglerConfig(mode="bounded", tau=0.35, seed=0),
        )
        self.assertTrue(rep_b["triple_fairness"]["triple_fairness_passed"])
        self.assertTrue(rep_b["accepted"])
        self.assertLess(rep_b["omega_after"], rep_b["omega_before"])
        self.assertLessEqual(rep_b["triple_fairness"]["max_disp_norm"], 0.35 + 1e-9)
        self.assertGreater(rep_b["triple_fairness"]["max_disp_norm"], 0.05)

        # Free mode (tau=inf) should break the 6-layer pile substantially inside the fixed canvas.
        _, rep_f = run_cluster_detangler(
            data, cfg=ClusterDetanglerConfig(mode="free", tau=float("inf"), seed=0),
        )
        self.assertTrue(rep_f["triple_fairness"]["triple_fairness_passed"])
        self.assertTrue(rep_f["accepted"])
        self.assertEqual(rep_f["omega_before"], 6)
        self.assertLessEqual(rep_f["omega_after"], 2)
        self.assertEqual(rep_f["face_targets"].shape, (len(data["hyperedges"]), 2))
        self.assertGreater(int(rep_f["has_target"].sum()), 0)

    def test_single_component_circular_chord_tower_unfolds_with_zero_violations(self) -> None:
        data = _make_single_component_circular_chord_tower()

        for mode, tau in (("bounded", 0.25), ("free", float("inf"))):
            _, rep = run_cluster_detangler(
                data, cfg=ClusterDetanglerConfig(mode=mode, tau=tau, seed=0),
            )
            tf = rep["triple_fairness"]
            self.assertTrue(tf["triple_fairness_passed"], msg=f"mode={mode} failed: {tf['failure_reasons']}")
            self.assertEqual(tf["self_intersection_count"], 0)
            self.assertEqual(tf["orientation_flip_count"], 0)
            self.assertGreaterEqual(rep["community_count"], 2)
            self.assertGreaterEqual(rep["bridge_node_count"], 1)
            self.assertTrue(rep["accepted"], msg=f"mode={mode} did not improve objective")
            self.assertTrue(
                rep["omega_after"] < rep["omega_before"]
                or rep["weighted_overlap_after"] < rep["weighted_overlap_before"] * 0.90,
                msg=f"mode={mode}: omega {rep['omega_before']}->{rep['omega_after']}, w_ov {rep['weighted_overlap_before']:.4f}->{rep['weighted_overlap_after']:.4f}",
            )
            self.assertGreater(tf["max_disp_norm"], 0.02)
            self.assertGreater(int(rep["has_target"].sum()), 0)

    def test_marseille_real_data_bounded_and_free_smoke(self) -> None:
        self.assertTrue(MARSEILLE_PATH.exists())
        data = json.loads(MARSEILLE_PATH.read_text(encoding="utf-8-sig"))

        for mode, tau in (("bounded", 0.25), ("free", float("inf"))):
            _, rep = run_cluster_detangler(
                data, cfg=ClusterDetanglerConfig(mode=mode, tau=tau, seed=0),
            )
            tf = rep["triple_fairness"]
            self.assertTrue(tf["triple_fairness_passed"], msg=f"marseille {mode} failed: {tf['failure_reasons']}")
            self.assertEqual(tf["self_intersection_count"], 0)
            self.assertEqual(tf["orientation_flip_count"], 0)
            self.assertTrue(rep["accepted"], msg=f"marseille {mode} did not improve")
            # Must move substantially beyond the old ~1.5% micro-relaxation regime and reduce pressure/omega.
            self.assertGreater(tf["max_disp_norm"], 0.02)
            self.assertTrue(
                rep["omega_after"] < rep["omega_before"]
                or rep["weighted_overlap_after"] < rep["weighted_overlap_before"] * 0.92,
                msg=(
                    f"marseille {mode}: omega {rep['omega_before']}->{rep['omega_after']}, "
                    f"w_ov {rep['weighted_overlap_before']:.4f}->{rep['weighted_overlap_after']:.4f}"
                ),
            )
            self.assertEqual(rep["face_targets"].shape, (len(data["hyperedges"]), 2))
            self.assertGreater(int(rep["has_target"].sum()), 0)


if __name__ == "__main__":
    unittest.main()
