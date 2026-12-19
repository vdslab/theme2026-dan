#!/usr/bin/env python3
"""Unit tests for Rev. 6 Phase 6A Selective Oblique-Pillar fixes."""

from __future__ import annotations

import json
import math
from pathlib import Path
import unittest

import numpy as np

from experiments.selective_oblique_detangler import (
    SelectiveObliqueConfig,
    _LayeredInstanceSpace,
    _build_v3_stage_inputs,
    _compute_fairness_limits,
    _repair_and_project_h8,
    classify_regime_iii_sparse,
    detect_and_cluster_25d_congestion,
    initialize_terraced_cascade,
    solve_selective_oblique_detangling,
    solve_unconstrained_oblique,
)
from experiments.visnotes_oblique_metrics import (
    DEFAULT_ALPHA_CAP_DEG,
    DEFAULT_VERTICAL_ANGLE_DEG,
    VERTICAL_ANGLE_THRESHOLD_DEG,
    compute_shape_retention_diagnostics,
    evaluate_five_invariants,
    extract_layer_node_coords,
)
from experiments.visnotes_readability_metrics import (
    compute_target_face_scales,
    normalize_to_unit_canvas,
)
from experiments.visnotes_visibility import canonical_z_step, extract_layers
from tests.test_selective_oblique_detangler import (
    _make_congested_10layer_chimney,
    _reg_poly_coords,
)


ROOT = Path(__file__).resolve().parent.parent
DATA_REV1 = ROOT / "experiments" / "visnotes_revision_01" / "data"
MARSEILLE_STAGE1 = (
    ROOT
    / "results"
    / "experiments"
    / "visnotes_goldilocks_bench_01"
    / "layouts"
    / "marseille_fixed"
    / "proposed_free_seed0.json"
)
MARSEILLE_ORIG = DATA_REV1 / "marseille_fixed.json"
DBLP_TPAMI_13_15_FIXEDXY = (
    ROOT
    / "results"
    / "experiments"
    / "visnotes_goldilocks_bench_01"
    / "layouts"
    / "dblp_tpami"
    / "proposed_fixedxy_seed0.json"
)
DBLP_TOR_2020_FIXEDXY = (
    ROOT
    / "results"
    / "experiments"
    / "visnotes_goldilocks_bench_01"
    / "layouts"
    / "dblp_tor_2020"
    / "proposed_fixedxy_seed0.json"
)


def _make_isolated_single_pierce_4layer_graph() -> tuple[dict, int, float]:
    """Sparse 4-layer graph with 1 isolated penetration (pierce_f == 1, depth < 2) on a non-congested face."""
    nodes: list[dict] = []
    edges: list[dict] = []
    nid_c = 0

    def add_node(x: float, y: float) -> str:
        nonlocal nid_c
        nid = f"s{nid_c}"
        nid_c += 1
        nodes.append({"id": nid, "x": float(x), "y": float(y)})
        return nid

    # Shared vertex p spans layer 0 and layer 2; passes strictly through 1 quad on layer 1 (depth=0 between faces)
    p = add_node(0.50, 0.50)
    a1, a2 = add_node(0.46, 0.44), add_node(0.54, 0.44)
    edges.append({"id": "tri_l0", "nodes": [p, a1, a2], "layer": 0})
    b1, b2 = add_node(0.46, 0.56), add_node(0.54, 0.56)
    edges.append({"id": "tri_l2", "nodes": [p, b2, b1], "layer": 2})

    # Single non-member quad on layer 1 enclosing (0.50, 0.50)
    q = [add_node(x, y) for x, y in [(0.42, 0.42), (0.58, 0.42), (0.58, 0.58), (0.42, 0.58)]]
    edges.append({"id": "pierced_l1", "nodes": q, "layer": 1})

    # Plenty of disjoint sparse faces on layers 0..3 so mean_depth << 2.2
    centers = [
        (0.10, 0.10, 0), (0.90, 0.10, 1), (0.10, 0.90, 2), (0.90, 0.90, 3),
        (0.10, 0.40, 0), (0.90, 0.40, 1), (0.10, 0.65, 2), (0.90, 0.65, 3),
        (0.32, 0.10, 1), (0.68, 0.10, 2), (0.32, 0.90, 3), (0.68, 0.90, 0),
    ]
    for idx, (cx, cy, lv) in enumerate(centers):
        pts = _reg_poly_coords(cx, cy, 0.06, 4, phase=0.25 * math.pi)
        mem = [add_node(x, y) for x, y in pts]
        edges.append({"id": f"sp_{idx}", "nodes": mem, "layer": lv})

    data = normalize_to_unit_canvas({"nodes": nodes, "hyperedges": edges}, margin=0.0)
    return data, 4, canonical_z_step(4)


def _make_two_adjacent_clusters_fixture() -> tuple[dict, int, float]:
    """Create two spatially adjacent (d_xy <= 3*r_base) Z-overlapping chimneys (no shared faces)."""
    k_layers = 8
    nodes: list[dict] = []
    edges: list[dict] = []
    nid_c = 0

    def add_node(x: float, y: float) -> str:
        nonlocal nid_c
        nid = f"t{nid_c}"
        nid_c += 1
        nodes.append({"id": nid, "x": float(x), "y": float(y)})
        return nid

    # Left chimney around x=0.41, Right chimney around x=0.59 (gap ~0.04, well within 3*r_base)
    clusters_def: list[list[int]] = [[], []]
    for cid, cx in enumerate((0.41, 0.59)):
        sh_a = add_node(cx - 0.02, 0.50)
        sh_b = add_node(cx + 0.02, 0.50)
        for lv in range(k_layers):
            jit = 0.004 * (lv - 3.5) / 3.5
            pts = [
                (cx - 0.06 + jit, 0.44),
                (cx + 0.06 + jit, 0.44),
                (cx + 0.06 - jit, 0.56),
                (cx - 0.06 - jit, 0.56),
            ]
            # Keep clean convex quads sharing vertices across even/odd layers
            if lv % 2 == 0:
                mem = [add_node(pts[0][0], pts[0][1]), add_node(pts[1][0], pts[1][1]), sh_b, sh_a]
            else:
                mem = [sh_a, sh_b, add_node(pts[2][0], pts[2][1]), add_node(pts[3][0], pts[3][1])]
            eid = len(edges)
            edges.append({"id": f"c{cid}_l{lv}", "nodes": mem, "layer": lv})
            clusters_def[cid].append(eid)

    # Corner anchors for [0,1]^2 unit canvas
    for idx, (cx, cy, lv) in enumerate([(0.08, 0.08, 0), (0.92, 0.08, 1), (0.08, 0.92, 2), (0.92, 0.92, 3)]):
        pts = _reg_poly_coords(cx, cy, 0.055, 4, phase=0.25 * math.pi)
        edges.append({"id": f"anc_{idx}", "nodes": [add_node(x, y) for x, y in pts], "layer": lv})

    data = normalize_to_unit_canvas({"nodes": nodes, "hyperedges": edges}, margin=0.0)
    return data, k_layers, canonical_z_step(k_layers)


class TestRev6ObliqueFixes(unittest.TestCase):
    def test_defaults_and_single_source_of_truth_05deg(self) -> None:
        cfg = SelectiveObliqueConfig()
        self.assertEqual(DEFAULT_VERTICAL_ANGLE_DEG, 0.5)
        self.assertEqual(VERTICAL_ANGLE_THRESHOLD_DEG, 0.5)
        self.assertAlmostEqual(cfg.q_max, 0.32)
        self.assertAlmostEqual(cfg.q_seg_max, 0.35)
        self.assertAlmostEqual(cfg.collar_seg_max, 0.39)
        self.assertAlmostEqual(cfg.w_reg_o1, 24.0)
        self.assertAlmostEqual(cfg.w_reg_o2, 32.0)
        self.assertAlmostEqual(cfg.w_goldi_o1, 5.0)
        self.assertAlmostEqual(cfg.w_goldi_o2, 6.0)
        self.assertAlmostEqual(cfg.w_sep_o1, 24.0)
        self.assertAlmostEqual(cfg.w_sep_o2, 36.0)
        self.assertAlmostEqual(cfg.w_guard_o1, 80.0)
        self.assertAlmostEqual(cfg.w_guard_o2, 120.0)
        self.assertAlmostEqual(cfg.w_guard_o3, 180.0)
        self.assertAlmostEqual(cfg.w_vert_o1, 0.20)
        self.assertAlmostEqual(cfg.w_vert_o2, 0.40)
        self.assertAlmostEqual(cfg.alpha_soft_deg, 28.0)
        self.assertAlmostEqual(cfg.reg_blend, 0.15)
        self.assertAlmostEqual(cfg.lambda_area_o1, 0.35)
        self.assertAlmostEqual(cfg.lambda_area_o2, 0.70)
        self.assertAlmostEqual(cfg.lambda_area_o3, 1.00)
        self.assertAlmostEqual(cfg.base_area_floor_ratio, 0.90)
        self.assertAlmostEqual(cfg.h6_perp_bend_scale, 0.0)
        self.assertAlmostEqual(cfg.h6_fan_max_deg, 25.0)
        self.assertAlmostEqual(cfg.h6_amp_scale, 0.18)
        self.assertAlmostEqual(cfg.h6_amp_rbase_mult, 0.80)
        self.assertAlmostEqual(cfg.cross_cluster_coh_weight, 0.65)
        self.assertAlmostEqual(cfg.cross_cluster_coh_radius_mult, 3.0)

    def test_reg_blend_and_continuous_o1_o2_o3_stage_inputs(self) -> None:
        chimney_data, k_ref, dv = _make_congested_10layer_chimney()
        z = extract_layers(chimney_data, None)
        heights = np.arange(k_ref, dtype=np.float64)
        space = _LayeredInstanceSpace(chimney_data, chimney_data, z, heights, dv)
        scales = compute_target_face_scales(chimney_data)
        fair = _compute_fairness_limits(chimney_data, scales, "free")

        for rb in (0.0, 0.15, 0.30):
            cfg = SelectiveObliqueConfig(reg_blend=rb)
            h5 = detect_and_cluster_25d_congestion(chimney_data, space, scales, cfg, s1_mvar=0.50)
            kw_o1 = _build_v3_stage_inputs(space, space.ref_inst_xy, space.face_inst_rings, h5, scales, fair, cfg, "o1")
            kw_o2 = _build_v3_stage_inputs(space, space.ref_inst_xy, space.face_inst_rings, h5, scales, fair, cfg, "o2")
            kw_o3 = _build_v3_stage_inputs(space, space.ref_inst_xy, space.face_inst_rings, h5, scales, fair, cfg, "o3")

            self.assertAlmostEqual(float(kw_o1["reg_blend"][space.valid_faces[0]]), rb)
            self.assertAlmostEqual(kw_o1["w_guard"], 80.0)
            self.assertAlmostEqual(kw_o2["w_guard"], 120.0)
            self.assertAlmostEqual(kw_o3["w_guard"], 180.0)
            self.assertLess(kw_o3["w_guard"], 500.0)  # No 1500 jump!
            self.assertAlmostEqual(kw_o3["w_rigid"], 32.0)  # No drop to 10!
            self.assertTrue(np.all(kw_o1["face_area_min"] <= kw_o1["face_area_max"]))
            self.assertTrue(np.all(kw_o2["face_area_min"] <= kw_o2["face_area_max"]))
            self.assertTrue(np.all(kw_o3["face_area_min"] <= kw_o3["face_area_max"]))

    def test_shape_retention_diagnostics_detects_degradation_and_pass(self) -> None:
        s1 = {"median_radius_pt": 2.88, "min_angle_p10_deg": 24.7, "x_2d": 3241}
        bad = {"median_radius_pt": 2.46, "min_angle_p10_deg": 13.6, "x_2d": 3266}
        good = {"median_radius_pt": 2.82, "min_angle_p10_deg": 23.5, "x_2d": 3100}

        d_bad = compute_shape_retention_diagnostics(s1, bad)
        self.assertFalse(d_bad["r_med_pt_ge_required"])
        self.assertFalse(d_bad["theta_p10_drop_within_limit"])
        self.assertFalse(d_bad["shape_non_degraded"])

        d_good = compute_shape_retention_diagnostics(s1, good)
        self.assertTrue(d_good["r_med_pt_ge_required"])
        self.assertTrue(d_good["theta_p10_drop_within_limit"])
        self.assertTrue(d_good["shape_non_degraded"])
        self.assertAlmostEqual(d_good["r_med_pt_ratio"], 2.82 / 2.88, places=9)

    def test_h6_fan_alignment_zero_perp_bend_and_cross_cluster_pcoh(self) -> None:
        data, k_ref, dv = _make_two_adjacent_clusters_fixture()
        z = extract_layers(data, None)
        heights = np.arange(k_ref, dtype=np.float64)
        space = _LayeredInstanceSpace(data, data, z, heights, dv)
        scales = compute_target_face_scales(data)
        cfg = SelectiveObliqueConfig(q_max=0.90, q_seg_max=0.95, collar_seg_max=0.98)

        # Explicitly inject two adjacent clusters to deterministically test H6 & cross-cluster P_coh
        c0 = [f for f in space.valid_faces if data["hyperedges"][f]["id"].startswith("c0_")]
        c1 = [f for f in space.valid_faces if data["hyperedges"][f]["id"].startswith("c1_")]
        i_core: set[int] = set()
        inst_clusters: dict[int, list[int]] = {}
        for cid, cl in enumerate((c0, c1)):
            for f in cl:
                for iid in space.face_inst_rings[f]:
                    i_core.add(iid)
                    inst_clusters.setdefault(iid, []).append(cid)
        i_vert = set(range(space.n_inst)) - i_core

        # Check H6 fan alignment and zero lateral bend
        h5_mock = {
            "clusters": [c0, c1],
            "i_core": i_core,
            "i_collar": set(),
            "i_free": i_core,
            "i_vert": i_vert,
            "inst_clusters": inst_clusters,
            "lambda_map": {iid: 1.0 for iid in i_core},
            "w_vert_mult": np.ones(len(space.segments), dtype=np.float64),
            "coh_pairs": [],
        }
        init_xy, _, h6_rep = initialize_terraced_cascade(
            space, h5_mock, cfg, r_star=scales["r_star"], r_base=scales["r_base"],
        )
        self.assertTrue(h6_rep["enabled"])
        self.assertEqual(h6_rep["antiparallel_adjacent_pairs"], 0)
        self.assertLessEqual(h6_rep["max_adjacent_cluster_fan_deg"], 25.0 + 1e-6)
        self.assertGreaterEqual(h6_rep["min_adjacent_cluster_dot"], math.cos(math.radians(25.0)) - 1e-6)

        # Check straightness (zero perpendicular bend) for cluster 0 segments before clamping distortion
        d0 = np.asarray(h6_rep["cluster_directions"][0], dtype=np.float64)
        perp0 = np.array([-d0[1], d0[0]], dtype=np.float64)
        for iid in i_core:
            if inst_clusters.get(iid) == [0]:
                disp = init_xy[iid] - space.ref_inst_xy[iid]
                if float(np.linalg.norm(disp)) > 1e-6:
                    self.assertLess(abs(float(np.dot(disp, perp0))), 1e-4)

        # Verify H5 cross-cluster boundary P_coh activates when two clusters are separated within 3*r_base
        h5_real = detect_and_cluster_25d_congestion(data, space, scales, cfg, s1_mvar=0.40)
        if len(h5_real["clusters"]) >= 2:
            self.assertGreater(h5_real["cross_coh_pair_count"], 0)

    def test_sparse_gate_blocks_single_isolated_penetration_and_stage1_regime_iii(self) -> None:
        # (a) Stage 2 synthetic isolated single penetration (pierce_f == 1, depth < 2) MUST bypass
        sp_data, k_ref, dv = _make_isolated_single_pierce_4layer_graph()
        out_sp, rep_sp = solve_selective_oblique_detangling(
            sp_data, sp_data, SelectiveObliqueConfig(mode="free"), k_ref=k_ref, delta_vis=dv,
        )
        self.assertTrue(rep_sp["skipped_sparse"])
        self.assertNotIn("layer_node_coords", out_sp)
        self.assertAlmostEqual(rep_sp["final_audit"]["summary"]["vpr"], 1.0, places=9)
        self.assertEqual(rep_sp["vertical_tol_deg"], 0.5)
        self.assertFalse(rep_sp["h8_projection"]["h8_global_fallback_triggered"])
        self.assertFalse(rep_sp["h8_projection"]["h8_global_audit_triggered"])

        # (b) Stage 1 Regime III auto-FixedXY gate on real datasets (fire on sparse, NEVER on THMS+/TVCG/Marseilles)
        expected_flags = {
            "dblp_tpami.json": True,
            "dblp_tor_2020.json": True,
            "dblp_thms_2023.json": False,
            "dblp_tvcg.json": False,
            "marseille_fixed.json": False,
        }
        for fname, want_sparse in expected_flags.items():
            fpath = DATA_REV1 / fname
            if not fpath.is_file():
                continue
            raw = json.loads(fpath.read_text(encoding="utf-8-sig"))
            cls_res = classify_regime_iii_sparse(raw)
            with self.subTest(dataset=fname):
                self.assertEqual(
                    cls_res["is_regime_iii_sparse"],
                    want_sparse,
                    f"{fname}: expected {want_sparse}, got {cls_res}",
                )
                self.assertEqual(cls_res["recommended_mode"], "fixed" if want_sparse else "free")
                self.assertEqual(cls_res["skip_stage2"], want_sparse)

        # (c) Stage 2 on Regime III FixedXY Stage 1 layouts (dblp_tpami & dblp_tor_2020: K=3, MVAR >= 0.99)
        for s1_path, orig_name in (
            (DBLP_TPAMI_13_15_FIXEDXY, "dblp_tpami.json"),
            (DBLP_TOR_2020_FIXEDXY, "dblp_tor_2020.json"),
        ):
            orig_path = DATA_REV1 / orig_name
            if not (s1_path.is_file() and orig_path.is_file()):
                continue
            s1_sp = json.loads(s1_path.read_text(encoding="utf-8-sig"))
            orig_sp = json.loads(orig_path.read_text(encoding="utf-8-sig"))
            out_sp_r, rep_sp_r = solve_selective_oblique_detangling(
                s1_sp, orig_sp, SelectiveObliqueConfig(mode="free"), k_ref=3, delta_vis=canonical_z_step(3),
            )
            with self.subTest(sparse_stage2=orig_name):
                self.assertTrue(
                    rep_sp_r["skipped_sparse"],
                    f"Expected sparse bypass on {orig_name} FixedXY, got h5={rep_sp_r['h5_clustering']}",
                )
                self.assertEqual(rep_sp_r["sparse_gate_reason"], "graph_level_k_mvar")
                self.assertNotIn("layer_node_coords", out_sp_r)
                self.assertAlmostEqual(rep_sp_r["final_audit"]["summary"]["vpr"], 1.0, places=9)
                self.assertGreaterEqual(rep_sp_r["final_audit"]["summary"]["mvar"], 0.99)

    def test_fair_unconstrained_and_h8_isolated_rollback_fields(self) -> None:
        chimney_data, k_ref, dv = _make_congested_10layer_chimney()

        # Selective with reg_blend=0.0
        sel_cfg = SelectiveObliqueConfig(mode="free", reg_blend=0.0, o1_iters=35, o2_iters=35, seed=0)
        sel_out, sel_rep = solve_selective_oblique_detangling(
            chimney_data, chimney_data, sel_cfg, k_ref=k_ref, delta_vis=dv,
        )
        self.assertTrue(sel_rep["final_audit"]["five_invariants"]["passed"])
        self.assertEqual(sel_out["oblique_meta"]["vertical_tol_deg"], 0.5)
        self.assertIn("o3", sel_rep["h7_opt"])
        self.assertIn("h8_terms_final", sel_rep["h7_opt"])
        self.assertIn("guard_soft_audit", sel_rep["h7_opt"])
        self.assertIn("shape_retention", sel_rep)
        h8 = sel_rep["h8_projection"]
        self.assertFalse(h8["h8_global_fallback_triggered"])
        self.assertFalse(h8["h8_global_audit_triggered"])
        self.assertIn("h8_local_damp_count", h8)
        self.assertIn("h8_bisect_components", h8)
        self.assertIn("h8_global_audit_gamma", h8)

        # Fair Unconstrained inherits exact same shape/barrier weights and localized H8
        unc_out, unc_rep = solve_unconstrained_oblique(
            chimney_data, chimney_data, sel_cfg, k_ref=k_ref, delta_vis=dv,
        )
        self.assertEqual(unc_rep["config"]["w_reg_o1"], sel_cfg.w_reg_o1)
        self.assertEqual(unc_rep["config"]["w_reg_o2"], sel_cfg.w_reg_o2)
        self.assertEqual(unc_rep["config"]["w_guard_o1"], sel_cfg.w_guard_o1)
        self.assertEqual(unc_rep["config"]["w_guard_o2"], sel_cfg.w_guard_o2)
        self.assertEqual(unc_rep["config"]["w_guard_o3"], sel_cfg.w_guard_o3)
        self.assertEqual(unc_rep["config"]["reg_blend"], sel_cfg.reg_blend)
        self.assertFalse(unc_rep["h8_projection"]["h8_global_fallback_triggered"])
        self.assertFalse(unc_rep["h8_projection"]["h8_global_audit_triggered"])
        self.assertTrue(unc_rep["final_audit"]["five_invariants"]["passed"])
        self.assertGreater(len(extract_layer_node_coords(unc_out)), 0)

    def test_h8_step24a_rejects_med_ok_regression(self) -> None:
        # 5 squares spanning [0,1]^2; shrink 3 faces slightly below med_lb? Actually start clean and make 1 overlap
        # where beta=0 restores base (med_ok True) while also verifying returned audit fields.
        chimney_data, k_ref, dv = _make_congested_10layer_chimney()
        z = extract_layers(chimney_data, None)
        heights = np.arange(k_ref, dtype=np.float64)
        space = _LayeredInstanceSpace(chimney_data, chimney_data, z, heights, dv)
        scales = compute_target_face_scales(chimney_data)
        fair = _compute_fairness_limits(chimney_data, scales, "free")

        i_free = set(range(space.n_inst))
        i_vert: set[int] = set()
        bad_xy = space.ref_inst_xy.copy()
        # Slightly shift face 0 into face 2? Better: shrink faces 0..15 uniformly below med_lb
        for f in space.valid_faces[:16]:
            ring = space.face_inst_rings[f]
            ctr = bad_xy[np.asarray(ring, dtype=np.int64)].mean(axis=0)
            for iid in ring:
                bad_xy[iid] = ctr + 0.50 * (bad_xy[iid] - ctr)

        cfg = SelectiveObliqueConfig(mode="free", h8_max_passes=0, h8_bisect_steps=10, seed=0)
        rep_xy, rep_rings, h8_rep = _repair_and_project_h8(
            bad_xy, [list(r) for r in space.face_inst_rings], space, i_vert, i_free, scales, fair, cfg,
        )
        self.assertTrue(h8_rep["scan_ok"], f"H8 failed to recover median/area violation: {h8_rep}")
        out = space.build_output_layout(chimney_data, rep_xy, rep_rings)
        ind = evaluate_five_invariants(chimney_data, out, mode="free", k_ref=k_ref, delta_vis=dv)
        self.assertTrue(ind["passed"], f"Independent 5 invariants failed: {ind}")

    def test_marseilles_rev6_default_smoke(self) -> None:
        if not (MARSEILLE_STAGE1.is_file() and MARSEILLE_ORIG.is_file()):
            self.skipTest("Marseilles Stage 1 or original fixture missing")
        s1 = json.loads(MARSEILLE_STAGE1.read_text(encoding="utf-8-sig"))
        orig = json.loads(MARSEILLE_ORIG.read_text(encoding="utf-8-sig"))
        k_ref = 34
        dv = canonical_z_step(k_ref)

        out, rep = solve_selective_oblique_detangling(
            s1, orig, SelectiveObliqueConfig(mode="free", seed=0), k_ref=k_ref, delta_vis=dv,
        )
        fin = rep["final_audit"]["summary"]
        fi = rep["final_audit"]["five_invariants"]
        sr = rep["shape_retention"]
        gs = rep["h7_opt"]["guard_soft_audit"]
        h8 = rep["h8_projection"]

        self.assertTrue(fi["passed"], f"Marseilles 5 invariants failed: {fi}")
        self.assertLessEqual(fin["alpha_max_deg"], DEFAULT_ALPHA_CAP_DEG + 1e-6)
        self.assertGreaterEqual(fin["vpr"], 0.60, f"Expected VPR >= 0.60, got {fin['vpr']:.4f}")
        self.assertFalse(h8["h8_global_fallback_triggered"], f"Fallback fired: {h8}")
        self.assertFalse(h8["h8_global_audit_triggered"], f"Audit fallback fired: {h8}")
        self.assertTrue(
            sr["shape_non_degraded"],
            f"Shape degraded on Marseilles: r_ratio={sr['r_med_pt_ratio']:.4f}, theta_delta={sr['theta_p10_deg_delta']:.2f}",
        )
        self.assertLessEqual(
            gs["max_spike_ratio"],
            5.0,
            f"guard_soft spiked on Marseilles: {gs}",
        )


if __name__ == "__main__":
    unittest.main(verbosity=2)
