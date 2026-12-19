#!/usr/bin/env python3
"""Unit & E2E tests for Rev. 5 Stage 2 Selective Oblique-Pillar Detangling Solver."""

from __future__ import annotations

import copy
import json
import math
from pathlib import Path
import time
import unittest

import numpy as np

from experiments.selective_oblique_detangler import (
    SelectiveObliqueConfig,
    _LayeredInstanceSpace,
    _compute_fairness_limits,
    _deterministic_louvain_split,
    _repair_and_project_h8,
    project_vertex_chains_exact,
    solve_selective_oblique_detangling,
    solve_unconstrained_oblique,
)
from experiments.visnotes_oblique_metrics import (
    DEFAULT_ALPHA_CAP_DEG,
    DEFAULT_TAU_LAYER,
    evaluate_five_invariants,
    extract_layer_node_coords,
)
from experiments.visnotes_readability_metrics import (
    compute_target_face_scales,
    normalize_to_unit_canvas,
)
from experiments.visnotes_visibility import canonical_z_step, extract_layers


ROOT = Path(__file__).resolve().parent.parent
MARSEILLE_STAGE1 = (
    ROOT
    / "results"
    / "experiments"
    / "visnotes_goldilocks_bench_01"
    / "layouts"
    / "marseille_fixed"
    / "proposed_free_seed0.json"
)
MARSEILLE_ORIG = ROOT / "experiments" / "visnotes_revision_01" / "data" / "marseille_fixed.json"


def _reg_poly_coords(cx: float, cy: float, r: float, k: int, phase: float = 0.0) -> list[tuple[float, float]]:
    return [
        (cx + r * math.cos(phase + 2.0 * math.pi * i / k), cy + r * math.sin(phase + 2.0 * math.pi * i / k))
        for i in range(k)
    ]


def _make_sparse_layout() -> dict:
    """Create a sparse 3-layer hypergraph (overlap depth <= 2, 0 penetrations) spanning [0, 1]^2."""
    nodes: list[dict] = []
    edges: list[dict] = []
    centers = [
        (0.14, 0.14, 0),
        (0.50, 0.14, 1),
        (0.86, 0.14, 2),
        (0.14, 0.50, 1),
        (0.50, 0.50, 2),
        (0.86, 0.50, 0),
        (0.14, 0.86, 2),
        (0.50, 0.86, 0),
        (0.86, 0.86, 1),
    ]
    r = 0.09
    nid_counter = 0
    # Add two vertical shared pillars (adjacent layers only, no piercing)
    for idx, (cx, cy, lv) in enumerate(centers):
        pts = _reg_poly_coords(cx, cy, r, 4, phase=0.25 * math.pi)
        mem = []
        for x, y in pts:
            nid = f"n{nid_counter}"
            nid_counter += 1
            nodes.append({"id": nid, "x": x, "y": y})
            mem.append(nid)
        edges.append({"id": f"e{idx}", "nodes": mem, "layer": lv})

    # Add two extra non-overlapping faces sharing 1 vertex on adjacent layers (depth <= 2)
    extra_v = nodes[0]["id"]
    extra_pts = [(0.26, 0.24), (0.31, 0.31), (0.20, 0.30)]
    mem_extra = [extra_v]
    for x, y in extra_pts:
        nid = f"n{nid_counter}"
        nid_counter += 1
        nodes.append({"id": nid, "x": x, "y": y})
        mem_extra.append(nid)
    edges.append({"id": "e_adj", "nodes": mem_extra, "layer": 1})

    return normalize_to_unit_canvas({"nodes": nodes, "hyperedges": edges}, margin=0.0)


def _make_congested_10layer_chimney() -> tuple[dict, int, float]:
    """Create a 10-layer congested central chimney with 3D penetrations + sparse peripheral faces."""
    k_layers = 10
    nodes: list[dict] = []
    edges: list[dict] = []
    nid_counter = 0

    def add_node(x: float, y: float) -> str:
        nonlocal nid_counter
        nid = f"n{nid_counter}"
        nid_counter += 1
        nodes.append({"id": nid, "x": float(x), "y": float(y)})
        return nid

    # Build cleanly with explicit convex geometry where:
    # - p_even = (0.485, 0.525) is a vertex of even layers (0,2,4,6,8) AND strictly interior to odd layers (1,3,5,7,9)!
    # - p_odd  = (0.515, 0.475) is a vertex of odd layers (1,3,5,7,9) AND strictly interior to even layers (0,2,4,6,8)!
    p_even = add_node(0.485, 0.525)
    p_odd = add_node(0.515, 0.475)
    shared_north = add_node(0.505, 0.605)
    shared_south = add_node(0.495, 0.395)
    shared_east = add_node(0.605, 0.505)
    shared_west = add_node(0.395, 0.495)

    for lv in range(k_layers):
        jit = 0.006 * (lv - 4.5) / 4.5
        if lv % 2 == 0:
            # Convex pentagon/quad with p_even on the upper-left side, strictly enclosing p_odd=(0.515, 0.475)
            # Vertices in strict CCW order around (0.52, 0.47):
            # p_even(0.485, 0.525), bottom-left(0.45+jit, 0.41), bottom-right(0.59, 0.415+jit),
            # shared_east(0.605, 0.505), top-right(0.555+jit, 0.565)
            v_bl = add_node(0.445 + jit, 0.410)
            v_br = add_node(0.590, 0.415 + jit)
            v_tr = add_node(0.555 + jit, 0.565)
            ring = [v_bl, v_br, shared_east, v_tr, p_even]
            edges.append({"id": f"chimney_{lv}", "nodes": ring, "layer": lv})
        else:
            # Convex pentagon with p_odd on the lower-right side, strictly enclosing p_even=(0.485, 0.525)
            # Vertices in strict CCW order around (0.48, 0.53):
            # shared_west(0.395, 0.495), p_odd(0.515, 0.475), top-right(0.555-jit, 0.585),
            # shared_north(0.505, 0.605), top-left(0.415, 0.580-jit)
            v_tr = add_node(0.555 - jit, 0.585)
            v_tl = add_node(0.415, 0.580 - jit)
            ring = [shared_west, p_odd, v_tr, shared_north, v_tl]
            edges.append({"id": f"chimney_{lv}", "nodes": ring, "layer": lv})

    # Add 16 sparse peripheral faces (4 clusters of 2-layer pairs near corners/edges, 0 overlap with chimney)
    # These have plenty of vertical pillars so VPR stays high (selective verticality!) and unit canvas is [0,1]^2.
    periph_specs = [
        (0.11, 0.11, 0), (0.11, 0.11, 1),
        (0.89, 0.11, 2), (0.89, 0.11, 3),
        (0.11, 0.89, 4), (0.11, 0.89, 5),
        (0.89, 0.89, 6), (0.89, 0.89, 7),
        (0.11, 0.38, 8), (0.11, 0.62, 9),
        (0.89, 0.38, 0), (0.89, 0.62, 1),
        (0.35, 0.11, 2), (0.65, 0.11, 3),
        (0.35, 0.89, 4), (0.65, 0.89, 5),
        (0.24, 0.24, 6), (0.76, 0.24, 7),
        (0.24, 0.76, 8), (0.76, 0.76, 9),
    ]
    # First 4 corner pairs share 2 vertices vertically (forming clean vertical peripheral pillars)
    for pair_idx in range(4):
        cx, cy, lv0 = periph_specs[2 * pair_idx]
        _, _, lv1 = periph_specs[2 * pair_idx + 1]
        r = 0.075
        pts = _reg_poly_coords(cx, cy, r, 4, phase=0.25 * math.pi)
        v_shared_a = add_node(pts[0][0], pts[0][1])
        v_shared_b = add_node(pts[1][0], pts[1][1])
        v0c = add_node(pts[2][0], pts[2][1])
        v0d = add_node(pts[3][0], pts[3][1])
        v1c = add_node(pts[2][0] + 0.008, pts[2][1] + 0.004)
        v1d = add_node(pts[3][0] + 0.008, pts[3][1] + 0.004)
        edges.append({"id": f"periph_c{pair_idx}_a", "nodes": [v_shared_a, v_shared_b, v0c, v0d], "layer": lv0})
        edges.append({"id": f"periph_c{pair_idx}_b", "nodes": [v_shared_a, v_shared_b, v1c, v1d], "layer": lv1})

    for idx, (cx, cy, lv) in enumerate(periph_specs[8:]):
        r = 0.068
        pts = _reg_poly_coords(cx, cy, r, 4, phase=0.25 * math.pi)
        mem = [add_node(x, y) for x, y in pts]
        edges.append({"id": f"periph_s{idx}", "nodes": mem, "layer": lv})

    # Add 4 more isolated vertical 2-layer pillars along edges to ensure realistic pillar count
    for idx, (cx, cy, lv0, lv1) in enumerate([
        (0.11, 0.50, 2, 3),
        (0.89, 0.50, 4, 5),
        (0.50, 0.11, 6, 7),
        (0.50, 0.89, 8, 9),
    ]):
        r = 0.062
        pts = _reg_poly_coords(cx, cy, r, 4, phase=0.25 * math.pi)
        shared_vs = [add_node(x, y) for x, y in pts]
        edges.append({"id": f"periph_e{idx}_a", "nodes": list(shared_vs), "layer": lv0})
        edges.append({"id": f"periph_e{idx}_b", "nodes": list(shared_vs), "layer": lv1})

    data = normalize_to_unit_canvas({"nodes": nodes, "hyperedges": edges}, margin=0.0)
    dv = canonical_z_step(k_layers)
    return data, k_layers, dv


def _make_35layer_hub_graph() -> tuple[dict, int, float]:
    """Create a 35-layer hypergraph containing a 35-layer high-degree hub vertex chain."""
    k_layers = 35
    nodes: list[dict] = []
    edges: list[dict] = []
    nid_counter = 0

    def add_node(x: float, y: float) -> str:
        nonlocal nid_counter
        nid = f"h{nid_counter}"
        nid_counter += 1
        nodes.append({"id": nid, "x": float(x), "y": float(y)})
        return nid

    hub = add_node(0.50, 0.50)
    for lv in range(k_layers):
        ang = 2.0 * math.pi * (lv % 12) / 12.0
        r = 0.09
        v1 = add_node(0.50 + r * math.cos(ang), 0.50 + r * math.sin(ang))
        v2 = add_node(0.50 + r * math.cos(ang + 0.8), 0.50 + r * math.sin(ang + 0.8))
        edges.append({"id": f"hub_f{lv}", "nodes": [hub, v1, v2], "layer": lv})

    # Corner faces so unit canvas spans [0, 1]^2 cleanly
    for idx, (cx, cy, lv) in enumerate([
        (0.08, 0.08, 0),
        (0.92, 0.08, 1),
        (0.08, 0.92, 2),
        (0.92, 0.92, 3),
    ]):
        pts = _reg_poly_coords(cx, cy, 0.06, 4, phase=0.25 * math.pi)
        mem = [add_node(x, y) for x, y in pts]
        edges.append({"id": f"corner_{idx}", "nodes": mem, "layer": lv})

    data = normalize_to_unit_canvas({"nodes": nodes, "hyperedges": edges}, margin=0.0)
    dv = canonical_z_step(k_layers)
    return data, k_layers, dv


def _make_two_component_collision_fixture() -> tuple[dict, int, float]:
    """Create a 4-layer graph with two independent multi-layer components for Theorem 1 bisection test."""
    k_layers = 4
    nodes: list[dict] = []
    edges: list[dict] = []
    nid_counter = 0

    def add_node(x: float, y: float) -> str:
        nonlocal nid_counter
        nid = f"c{nid_counter}"
        nid_counter += 1
        nodes.append({"id": nid, "x": float(x), "y": float(y)})
        return nid

    # Component A (left, x ~ 0.25): two faces on layer 0 separated by small gap + vertical chain to layer 1
    a0_p1 = add_node(0.14, 0.42)
    a0_p2 = add_node(0.24, 0.42)
    a0_p3 = add_node(0.24, 0.58)
    a0_p4 = add_node(0.14, 0.58)
    edges.append({"id": "compA_l0_left", "nodes": [a0_p1, a0_p2, a0_p3, a0_p4], "layer": 0})

    a0_r1 = add_node(0.27, 0.42)
    a0_r2 = add_node(0.37, 0.42)
    a0_r3 = add_node(0.37, 0.58)
    a0_r4 = add_node(0.27, 0.58)
    edges.append({"id": "compA_l0_right", "nodes": [a0_r1, a0_r2, a0_r3, a0_r4], "layer": 0})

    # Connect layer 0 left to layer 1 via vertical chain on a0_p2
    a1_q1 = add_node(0.12, 0.43)
    a1_q2 = add_node(0.24, 0.58)
    a1_q3 = add_node(0.12, 0.58)
    edges.append({"id": "compA_l1", "nodes": [a0_p2, a1_q2, a1_q3, a1_q1], "layer": 1})

    # Component B (right, x ~ 0.78): isolated 2-layer chimney cleanly far from Component A
    b_sh = add_node(0.71, 0.57)
    b0_1 = add_node(0.71, 0.42)
    b0_2 = add_node(0.85, 0.42)
    b0_3 = add_node(0.85, 0.57)
    edges.append({"id": "compB_l0", "nodes": [b0_1, b0_2, b0_3, b_sh], "layer": 0})
    b1_1 = add_node(0.71, 0.43)
    b1_2 = add_node(0.85, 0.43)
    b1_3 = add_node(0.85, 0.58)
    edges.append({"id": "compB_l1", "nodes": [b1_1, b1_2, b1_3, b_sh], "layer": 1})

    # Pin canvas corners on layers 2 and 3 (generous readable squares)
    for idx, (cx, cy, lv) in enumerate([
        (0.10, 0.10, 2),
        (0.90, 0.10, 2),
        (0.10, 0.90, 3),
        (0.90, 0.90, 3),
    ]):
        pts = _reg_poly_coords(cx, cy, 0.10, 4, phase=0.25 * math.pi)
        mem = [add_node(x, y) for x, y in pts]
        edges.append({"id": f"pin_{idx}", "nodes": mem, "layer": lv})

    data = normalize_to_unit_canvas({"nodes": nodes, "hyperedges": edges}, margin=0.0)
    dv = canonical_z_step(k_layers)
    return data, k_layers, dv


class TestSelectiveObliqueDetangler(unittest.TestCase):
    """Comprehensive verification of H5-H8, Unconstrained control, 6 ablations, and Marseilles E2E."""

    def test_1_sparse_graph_auto_100pct_vertical_preserved(self) -> None:
        sparse_data = _make_sparse_layout()
        k_ref = 3
        dv = canonical_z_step(k_ref)
        cfg = SelectiveObliqueConfig(mode="free", seed=0)
        out_layout, rep = solve_selective_oblique_detangling(
            sparse_data, sparse_data, cfg, k_ref=k_ref, delta_vis=dv,
        )

        self.assertTrue(rep["skipped_sparse"], f"Expected sparse skip, got h5={rep['h5_clustering']}")
        self.assertEqual(rep["h5_clustering"]["hot_face_count"], 0)
        self.assertEqual(rep["h5_clustering"]["cluster_count"], 0)
        self.assertNotIn("layer_node_coords", out_layout)
        self.assertEqual(extract_layer_node_coords(out_layout), {})
        fin = rep["final_audit"]["summary"]
        self.assertAlmostEqual(fin["vpr"], 1.0, places=9)
        self.assertAlmostEqual(fin["alpha_max_deg"], 0.0, places=9)
        self.assertTrue(rep["final_audit"]["five_invariants"]["passed"])

        # Independent five-invariant audit
        ind_inv = evaluate_five_invariants(
            sparse_data, out_layout, mode="free", k_ref=k_ref, delta_vis=dv,
        )
        self.assertTrue(ind_inv["passed"], f"Independent audit failed: {ind_inv}")

    def test_2_synthetic_10layer_congested_chimney_mvar_and_3d_piercing(self) -> None:
        chimney_data, k_ref, dv = _make_congested_10layer_chimney()

        # Verify Stage 1 fixture itself passes all 5 invariants cleanly
        s1_inv = evaluate_five_invariants(
            chimney_data, chimney_data, mode="free", k_ref=k_ref, delta_vis=dv,
        )
        self.assertTrue(s1_inv["passed"], f"Stage 1 synthetic fixture failed invariants: {s1_inv}")

        cfg = SelectiveObliqueConfig(mode="free", seed=0)
        out_layout, rep = solve_selective_oblique_detangling(
            chimney_data, chimney_data, cfg, k_ref=k_ref, delta_vis=dv,
        )

        self.assertFalse(rep["skipped_sparse"], "10-layer congested chimney must trigger H5!")
        self.assertGreaterEqual(rep["h5_clustering"]["hot_face_count"], 4)
        self.assertGreaterEqual(rep["h5_clustering"]["cluster_count"], 1)
        self.assertIn("layer_node_coords", out_layout)
        self.assertGreater(len(extract_layer_node_coords(out_layout)), 0)

        # Backwards compatibility: Stage 1 `nodes` array must remain unchanged
        self.assertEqual(out_layout["nodes"], chimney_data["nodes"])
        # JSON round-trip check
        roundtrip = json.loads(json.dumps(out_layout))
        self.assertIn("oblique_meta", roundtrip)

        s1 = rep["stage1_audit"]
        fin = rep["final_audit"]["summary"]
        fi = rep["final_audit"]["five_invariants"]
        self.assertTrue(fi["passed"], f"Five invariants failed: {fi}")
        self.assertGreater(
            fin["mvar"],
            s1["mvar"] + 0.03,
            f"Expected clear MVAR improvement on 10-layer chimney: {s1['mvar']:.4f} -> {fin['mvar']:.4f}",
        )
        self.assertGreater(s1["pen_3d_inclusive"], 0, "Fixture must have 3D penetrations before detangling")
        self.assertLess(
            fin["pen_3d_inclusive"],
            s1["pen_3d_inclusive"],
            f"Expected 3D piercing reduction: {s1['pen_3d_inclusive']} -> {fin['pen_3d_inclusive']}",
        )
        self.assertLessEqual(fin["alpha_max_deg"], DEFAULT_ALPHA_CAP_DEG + 1e-6)
        self.assertGreaterEqual(fin["vpr"], 0.40, f"Expected peripheral verticality preserved, got VPR={fin['vpr']}")
        self.assertEqual(fi["invariants"]["invariant_3"]["same_layer_overlap_violations"], 0)
        self.assertEqual(fi["invariants"]["invariant_3"]["self_intersection_count"], 0)

        # Independent audit from scratch
        ind_inv = evaluate_five_invariants(
            chimney_data, roundtrip, mode="free", k_ref=k_ref, delta_vis=dv,
        )
        self.assertTrue(ind_inv["passed"], f"Independent five_invariants failed: {ind_inv}")

    def test_3_35layer_hub_chain_projection_and_theorem1_bisection(self) -> None:
        # (a) 35-layer hub chain exact convex projection (residual < 1e-12)
        hub_data, k_ref, dv = _make_35layer_hub_graph()
        z = extract_layers(hub_data, None)
        heights = np.arange(k_ref, dtype=np.float64)
        space = _LayeredInstanceSpace(hub_data, hub_data, z, heights, dv)

        rng = np.random.default_rng(42)
        noisy_xy = space.ref_inst_xy.copy()
        # Fix first and last 3 layers of hub chain in i_vert, wildly perturb the middle 29 layers
        hub_chain = space.vertex_chains[0]
        self.assertEqual(len(hub_chain), 35)
        i_vert = set(hub_chain[:3] + hub_chain[-3:])
        for iid in range(space.n_inst):
            if iid not in i_vert:
                noisy_xy[iid] += rng.uniform(-0.85, 0.85, size=2)
        # Also test that i_vert perturbation gets strictly snapped back to P_base
        for iid in i_vert:
            noisy_xy[iid] += np.array([0.25, -0.30])

        proj_xy, max_res = project_vertex_chains_exact(
            noisy_xy,
            space,
            i_vert,
            alpha_cap_deg=DEFAULT_ALPHA_CAP_DEG,
            tau_layer=DEFAULT_TAU_LAYER,
            mode="free",
            max_sweeps=40,
        )
        self.assertLess(max_res, 1e-12, f"Expected exact chain projection residual < 1e-12, got {max_res}")
        # Verify every segment angle <= 35 deg, every shift <= tau_layer, box in [0,1]^2, i_vert shift == 0
        for iid in i_vert:
            self.assertLess(float(np.linalg.norm(proj_xy[iid] - space.ref_inst_xy[iid])), 1e-15)
        self.assertTrue(np.all(proj_xy >= -1e-15) and np.all(proj_xy <= 1.0 + 1e-15))
        for iid in range(space.n_inst):
            sh = float(np.linalg.norm(proj_xy[iid] - space.ref_inst_xy[iid]))
            self.assertLessEqual(sh, DEFAULT_TAU_LAYER + 1e-9)
        for seg in space.segments:
            d = float(np.linalg.norm(proj_xy[seg["inst_b"]] - proj_xy[seg["inst_a"]]))
            ang = math.degrees(math.atan2(d, seg["dz_phys"]))
            self.assertLessEqual(ang, DEFAULT_ALPHA_CAP_DEG + 1e-6)

        # (b) Theorem 1 Vertex-Chain-Closed Component Bisection preserves clean Component B while repairing Component A
        two_data, k2, dv2 = _make_two_component_collision_fixture()
        z2 = extract_layers(two_data, None)
        h2 = np.arange(k2, dtype=np.float64)
        space2 = _LayeredInstanceSpace(two_data, two_data, z2, h2, dv2)
        t_scales2 = compute_target_face_scales(two_data)
        fair2 = _compute_fairness_limits(two_data, t_scales2, "free")

        # Identify instances of Component A (left face on layer 0 + its layer-1 chain) and Component B (x > 0.65)
        comp_a_insts = {
            iid for iid in range(space2.n_inst)
            if space2.ref_inst_xy[iid, 0] < 0.40 and 0.35 < space2.ref_inst_xy[iid, 1] < 0.65
        }
        comp_b_insts = {
            iid for iid in range(space2.n_inst)
            if space2.ref_inst_xy[iid, 0] > 0.65 and 0.35 < space2.ref_inst_xy[iid, 1] < 0.65
        }
        i_free2 = comp_a_insts | comp_b_insts
        i_vert2 = set(range(space2.n_inst)) - i_free2

        bad_xy = space2.ref_inst_xy.copy()
        # Move Component A left-face on layer 0 strongly right (+0.07) so it overlaps compA_l0_right on layer 0
        for iid in space2.face_inst_rings[0]:
            bad_xy[iid, 0] += 0.07
        # Give Component B a clean valid oblique shift on layer 1 (within tilt cap)
        b_l1_ring = space2.face_inst_rings[4]
        for iid in b_l1_ring:
            bad_xy[iid, 0] += 0.025
            bad_xy[iid, 1] += 0.015

        cfg2 = SelectiveObliqueConfig(mode="free", h8_max_passes=0, h8_bisect_steps=12, seed=0)
        repaired_xy, repaired_rings, h8_rep = _repair_and_project_h8(
            bad_xy,
            [list(r) for r in space2.face_inst_rings],
            space2,
            i_vert2,
            i_free2,
            t_scales2,
            fair2,
            cfg2,
        )
        self.assertTrue(h8_rep["scan_ok"], f"Theorem 1 bisection did not reach clean state: {h8_rep}")
        self.assertGreaterEqual(h8_rep["bisection_rounds"], 1)
        self.assertLess(h8_rep["chain_proj_max_res"], 1e-12)

        # Component B's clean oblique shift must remain untouched (> 0.01) while Component A was cleanly bisected!
        b_shift = max(float(np.linalg.norm(repaired_xy[iid] - space2.ref_inst_xy[iid])) for iid in b_l1_ring)
        self.assertGreater(b_shift, 0.01, f"Component B shift was unnecessarily collapsed: {b_shift}")

        out_two = space2.build_output_layout(two_data, repaired_xy, repaired_rings)
        inv_two = evaluate_five_invariants(
            two_data, out_two, mode="free", k_ref=k2, delta_vis=dv2,
        )
        self.assertTrue(inv_two["passed"], f"Repaired two-component layout failed 5 invariants: {inv_two}")

    def test_4_unconstrained_oblique_and_all_six_ablation_switches(self) -> None:
        chimney_data, k_ref, dv = _make_congested_10layer_chimney()

        # (a) Unconstrained-Oblique control
        base_cfg = SelectiveObliqueConfig(mode="free", o1_iters=25, o2_iters=25, seed=0)
        unc_layout, unc_rep = solve_unconstrained_oblique(
            chimney_data, chimney_data, base_cfg, k_ref=k_ref, delta_vis=dv,
        )
        self.assertEqual(unc_rep["solver"], "unconstrained_oblique")
        self.assertFalse(unc_rep["skipped_sparse"])
        self.assertEqual(unc_rep["h5_clustering"]["vert_fixed_count"], 0)
        unc_inv = unc_rep["final_audit"]["five_invariants"]["invariants"]
        self.assertTrue(unc_inv["invariant_1"]["passed"])
        self.assertTrue(unc_inv["invariant_2"]["passed"])
        self.assertTrue(unc_inv["invariant_3"]["passed"])
        self.assertTrue(unc_inv["invariant_4"]["passed"])
        self.assertIn("strict_35deg_audit", unc_rep)
        self.assertGreater(len(extract_layer_node_coords(unc_layout)), 0)

        # (b) All 6 single-removal ablation switches
        ablation_flags = (
            "enable_chimney_clustering",
            "enable_terraced_init",
            "enable_parallel_coherence",
            "enable_polyline_smoothness",
            "enable_3d_piercing",
            "enable_vertical_sparsity",
        )
        for flag in ablation_flags:
            with self.subTest(ablation=flag):
                kw = {flag: False}
                ab_cfg = SelectiveObliqueConfig(mode="free", o1_iters=20, o2_iters=20, seed=0, **kw)
                ab_layout, ab_rep = solve_selective_oblique_detangling(
                    chimney_data, chimney_data, ab_cfg, k_ref=k_ref, delta_vis=dv,
                )
                self.assertFalse(ab_rep["config"][flag])
                fi = ab_rep["final_audit"]["five_invariants"]
                self.assertTrue(fi["passed"], f"Ablation {flag}=False failed 5 invariants: {fi}")
                self.assertLessEqual(ab_rep["final_audit"]["summary"]["alpha_max_deg"], DEFAULT_ALPHA_CAP_DEG + 1e-6)
                self.assertEqual(fi["invariants"]["invariant_3"]["same_layer_overlap_violations"], 0)
                self.assertEqual(fi["invariants"]["invariant_3"]["self_intersection_count"], 0)
                ind = evaluate_five_invariants(
                    chimney_data, ab_layout, mode="free", k_ref=k_ref, delta_vis=dv,
                )
                self.assertTrue(ind["passed"], f"Independent audit failed for {flag}=False: {ind}")

    def test_5_marseilles_13_real_data_e2e_fast_and_five_invariants(self) -> None:
        if not (MARSEILLE_STAGE1.exists() and MARSEILLE_ORIG.exists()):
            self.skipTest("Marseilles Stage 1 or original fixture not found")

        s1_data = json.loads(MARSEILLE_STAGE1.read_text(encoding="utf-8-sig"))
        orig_data = json.loads(MARSEILLE_ORIG.read_text(encoding="utf-8-sig"))
        k_ref = 34
        dv = canonical_z_step(k_ref)

        t0 = time.perf_counter()
        cfg = SelectiveObliqueConfig(mode="free", seed=0)
        out_layout, rep = solve_selective_oblique_detangling(
            s1_data, orig_data, cfg, k_ref=k_ref, delta_vis=dv,
        )
        elapsed = time.perf_counter() - t0

        self.assertLess(elapsed, 15.0, f"Marseilles E2E exceeded 15s budget: {elapsed:.2f}s")
        self.assertEqual(out_layout["nodes"], s1_data["nodes"])
        # JSON round-trip verification
        rt = json.loads(json.dumps(out_layout))
        self.assertIn("oblique_meta", rt)

        fi = rep["final_audit"]["five_invariants"]
        self.assertTrue(fi["passed"], f"Marseilles five invariants failed: {fi}")

        ind_inv = evaluate_five_invariants(
            orig_data, rt, mode="free", k_ref=k_ref, delta_vis=dv,
        )
        self.assertTrue(ind_inv["passed"], f"Marseilles independent audit failed: {ind_inv}")

        fin = rep["final_audit"]["summary"]
        self.assertLessEqual(fin["alpha_max_deg"], DEFAULT_ALPHA_CAP_DEG + 1e-6)
        self.assertEqual(fi["invariants"]["invariant_3"]["same_layer_overlap_violations"], 0)
        self.assertEqual(fi["invariants"]["invariant_3"]["self_intersection_count"], 0)

    def test_6_anchored_fixed_modes_and_deterministic_louvain_split(self) -> None:
        chimney_data, k_ref, dv = _make_congested_10layer_chimney()

        # (a) Fixed mode strictly preserves 100% vertical Stage 1 layout
        fixed_cfg = SelectiveObliqueConfig(mode="fixed", seed=0)
        fixed_out, fixed_rep = solve_selective_oblique_detangling(
            chimney_data, chimney_data, fixed_cfg, k_ref=k_ref, delta_vis=dv,
        )
        self.assertTrue(fixed_rep["skipped_sparse"])
        self.assertNotIn("layer_node_coords", fixed_out)
        self.assertTrue(fixed_rep["final_audit"]["five_invariants"]["passed"])

        # (b) Anchored mode enforces both ||p_{v,k} - p_v^(0)|| <= tau and oblique caps simultaneously
        tau_val = 0.05
        anc_cfg = SelectiveObliqueConfig(mode="anchored", tau=tau_val, o1_iters=20, o2_iters=20, seed=0)
        anc_out, anc_rep = solve_selective_oblique_detangling(
            chimney_data, chimney_data, anc_cfg, k_ref=k_ref, delta_vis=dv,
        )
        anc_fi = anc_rep["final_audit"]["five_invariants"]
        self.assertTrue(anc_fi["passed"], f"Anchored mode failed 5 invariants: {anc_fi}")
        self.assertLessEqual(
            anc_fi["invariants"]["invariant_1"]["max_displacement_from_ref"],
            tau_val + 1e-6,
        )
        self.assertLessEqual(
            anc_rep["final_audit"]["summary"]["alpha_max_deg"],
            DEFAULT_ALPHA_CAP_DEG + 1e-6,
        )
        ind_anc = evaluate_five_invariants(
            chimney_data, anc_out, mode="anchored", tau=tau_val, k_ref=k_ref, delta_vis=dv,
        )
        self.assertTrue(ind_anc["passed"], f"Independent anchored audit failed: {ind_anc}")

        # (c) Deterministic Louvain split for giant >70-face component (two dense 45-node cliques weakly linked)
        nodes_sub = list(range(90))
        adj: dict[int, dict[int, float]] = {u: {} for u in nodes_sub}
        for grp_off in (0, 45):
            for i in range(grp_off, grp_off + 45):
                for j in range(i + 1, grp_off + 45):
                    adj[i][j] = 1.0
                    adj[j][i] = 1.0
        # Weak bridge between the two 45-face clusters
        adj[0][45] = 0.05
        adj[45][0] = 0.05

        split_a = _deterministic_louvain_split(nodes_sub, adj, max_cluster_size=70)
        split_b = _deterministic_louvain_split(list(reversed(nodes_sub)), adj, max_cluster_size=70)
        self.assertEqual(split_a, split_b, "Louvain split must be strictly deterministic regardless of input order")
        self.assertGreaterEqual(len(split_a), 2)
        self.assertTrue(all(len(c) <= 70 for c in split_a))
        self.assertEqual(sorted(u for c in split_a for u in c), nodes_sub)


if __name__ == "__main__":
    unittest.main(verbosity=2)
