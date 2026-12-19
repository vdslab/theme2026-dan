#!/usr/bin/env python3
"""Unit & real-data smoke tests for Phase 1A-3:
  - SP2 Theorem 2 Dynamic Starrization + 2-opt (`dynamic_starrize_and_2opt`)
  - Algorithm 1 Core-Whisker-Island Preconditioner (`run_core_whisker_island_preconditioner`)
  - Sparse Goldilocks edge sets (`build_goldilocks_edge_sets`)
  - Algorithm 2 Z-Aware Shared-Vertex Hinge Unfolder (`run_hinge_unfolder`: Moves H2-A/B/C)
"""

from __future__ import annotations

import json
import math
from pathlib import Path
import time
import unittest

import numpy as np
from shapely.geometry import Polygon

from experiments.hinge_unfolder import OVERLAP_AREA_EPS, classify_face_anchors, run_hinge_unfolder
from experiments.topology_preconditioner import (
    _convex_hull_area_fast,
    _estimate_raster_coverage,
    _perimeter_pts,
    _signed_area_pts,
    build_goldilocks_edge_sets,
    compute_target_scales,
    dynamic_starrize_and_2opt,
    is_simple_ccw_ring,
    peel_component_whiskers_block_cut,
    run_core_whisker_island_preconditioner,
)
from solve_layers_compact import extract_overlaps_strtree


ROOT = Path(__file__).resolve().parents[1]
MARSEILLE_PATH = ROOT / "experiments" / "visnotes_revision_01" / "data" / "marseille_fixed.json"
TVCG_PATH = ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tvcg.json"
VISPUB_PATH = ROOT / "experiments" / "visnotes_scale_1k_bench_01" / "data" / "vispubdata_2010_2021_lcc.json"
MASUTA_CLEANED_PATH = ROOT / "experiments" / "visnotes_revision_01" / "data" / "cleaned_masuta_separated.json"


def _verify_zero_same_layer_overlaps(data: dict, layers: np.ndarray) -> int:
    """Independent STRtree audit of same-layer overlap violations."""
    overlaps = extract_overlaps_strtree(data)
    violations = 0
    for a, b in overlaps:
        if int(layers[a]) == int(layers[b]):
            violations += 1
    return violations


def _verify_all_faces_simple_ccw(data: dict) -> tuple[int, int]:
    """Return (valid_ccw_count, invalid_count) across all hyperedges with >= 3 unique nodes."""
    node_map = {n["id"]: (float(n["x"]), float(n["y"])) for n in data.get("nodes", ())}
    ok_cnt = 0
    bad_cnt = 0
    for edge in data.get("hyperedges", ()):
        nids = list(dict.fromkeys(edge.get("nodes", ())))
        if len(nids) < 3:
            continue
        pts = np.asarray([node_map[nid] for nid in nids], dtype=np.float64)
        poly = Polygon(pts)
        if poly.is_valid and not poly.is_empty and _signed_area_pts(pts) > 1e-13 and is_simple_ccw_ring(pts):
            ok_cnt += 1
        else:
            bad_cnt += 1
    return ok_cnt, bad_cnt


def _initial_normalized_coverage(data: dict, margin: float = 0.03) -> float:
    """Compute initial raster canvas coverage after isotropic normalization to U_in."""
    nodes = data.get("nodes", ())
    node_idx = {n["id"]: i for i, n in enumerate(nodes)}
    raw = np.asarray([(float(n["x"]), float(n["y"])) for n in nodes], dtype=np.float64)
    lo = raw.min(axis=0)
    sp = np.ptp(raw, axis=0)
    s = max(float(sp[0]), float(sp[1]), 1e-12)
    avail = 1.0 - 2.0 * margin
    norm = (raw - lo) * (avail / s)
    nsp = np.ptp(norm, axis=0)
    xy = norm + np.array([margin + 0.5 * (avail - float(nsp[0])), margin + 0.5 * (avail - float(nsp[1]))])
    polys = []
    for edge in data.get("hyperedges", ()):
        vs = list(dict.fromkeys(node_idx[nid] for nid in edge.get("nodes", ()) if nid in node_idx))
        if len(vs) < 3:
            continue
        p = Polygon(xy[vs])
        if p.is_valid and not p.is_empty:
            polys.append(p)
        else:
            polys.append(p.buffer(0))
    return _estimate_raster_coverage(polys, grid_res=64)


class TestPreconditionerAndStarrize(unittest.TestCase):
    def test_dynamic_starrize_and_2opt_theorem2(self) -> None:
        rng = np.random.default_rng(42)
        # 1) 40 random point clouds across k in {4, 6, 8, 12, 16}: guaranteed 0 self-intersections & CCW.
        for trial in range(40):
            k = (4, 6, 8, 12, 16)[trial % 5]
            pts = rng.uniform(0.1, 0.9, size=(k, 2))
            order = dynamic_starrize_and_2opt(pts, list(range(k)), r_star=0.05)
            self.assertEqual(set(order), set(range(k)))
            ord_pts = pts[order]
            poly = Polygon(ord_pts)
            self.assertTrue(poly.is_valid, msg=f"trial={trial}, k={k} produced invalid polygon")
            self.assertGreater(_signed_area_pts(ord_pts), 0.0)
            self.assertTrue(is_simple_ccw_ring(ord_pts))

        # 2) Equal-angle ray tie (two vertices on exact same ray from centroid).
        tie_pts = np.array([
            [0.50, 0.50],  # will sit near centroid
            [0.70, 0.50],
            [0.90, 0.50],  # exact same angle (0 rad) from (0.5, 0.5)
            [0.50, 0.80],
            [0.20, 0.50],
            [0.50, 0.20],
        ], dtype=np.float64)
        ord_tie = dynamic_starrize_and_2opt(tie_pts.copy(), list(range(len(tie_pts))), r_star=0.05)
        self.assertEqual(set(ord_tie), set(range(len(tie_pts))))
        poly_tie = Polygon(tie_pts[ord_tie])
        self.assertTrue(poly_tie.is_valid)
        self.assertGreater(_signed_area_pts(tie_pts[ord_tie]), 0.0)

        # 3) Strictly collinear degenerate face (area 0): degeneracy guard nudges 1 vertex -> valid CCW!
        col_pts = np.array([[0.2, 0.5], [0.4, 0.5], [0.6, 0.5], [0.8, 0.5]], dtype=np.float64)
        ord_col = dynamic_starrize_and_2opt(col_pts, [0, 1, 2, 3], r_star=0.05, inplace_nudge=True)
        self.assertEqual(set(ord_col), {0, 1, 2, 3})
        poly_col = Polygon(col_pts[ord_col])
        self.assertTrue(poly_col.is_valid)
        self.assertGreater(_signed_area_pts(col_pts[ord_col]), 0.0)

        # 4) Convex-position vertices scrambled randomly: 2-opt converges to exact convex polygon (Solidity ~ 1.0).
        angles = np.linspace(0.0, 2.0 * math.pi, 10, endpoint=False)
        conv_pts = np.column_stack([0.5 + 0.2 * np.cos(angles), 0.5 + 0.2 * np.sin(angles)])
        perm = rng.permutation(10).tolist()
        ord_conv = dynamic_starrize_and_2opt(conv_pts.copy(), perm, r_star=0.05)
        area_conv = _signed_area_pts(conv_pts[ord_conv])
        hull_a = _convex_hull_area_fast(conv_pts)
        self.assertGreater(area_conv / hull_a, 0.999)

    def test_dynamic_starrize_2opt_bit_equivalence_and_masuta_speed(self) -> None:
        """Optimized 2-opt must match naive O(k^4) reference bit-for-bit and run masuta_cleaned (<2.0s/pass)."""
        def _naive_2opt_ref(pts: np.ndarray, init_order: list[int], mu_sol: float = 0.25, max_passes: int = 4) -> list[int]:
            k = len(init_order)
            hull_area = _convex_hull_area_fast(pts)
            order = list(init_order)
            ord_pts = pts[order]
            if not (4 <= k <= 64 and hull_area > 1e-13 and is_simple_ccw_ring(ord_pts)):
                return order
            inv_hull = 1.0 / hull_area
            best_obj = _perimeter_pts(ord_pts) - float(mu_sol) * (_signed_area_pts(ord_pts) * inv_hull)
            for _ in range(max_passes):
                improved = False
                best_swap = None
                best_swap_obj = best_obj - 1e-11
                for i in range(k - 1):
                    for j in range(i + 2, k):
                        if i == 0 and j == k - 1:
                            continue
                        cand = order[: i + 1] + list(reversed(order[i + 1 : j + 1])) + order[j + 1 :]
                        cand_pts = pts[cand]
                        if not is_simple_ccw_ring(cand_pts):
                            continue
                        cand_obj = _perimeter_pts(cand_pts) - float(mu_sol) * (_signed_area_pts(cand_pts) * inv_hull)
                        if cand_obj < best_swap_obj:
                            best_swap_obj = cand_obj
                            best_swap = (i, j)
                if best_swap is not None:
                    si, sj = best_swap
                    order = order[: si + 1] + list(reversed(order[si + 1 : sj + 1])) + order[sj + 1 :]
                    best_obj = best_swap_obj
                    improved = True
                if not improved:
                    break
            return order

        # 1) Exact bit-equivalence on synthetic random point clouds up to k=64
        rng = np.random.default_rng(2026)
        for k in (6, 12, 24, 48, 64):
            pts = rng.uniform(0.05, 0.95, size=(k, 2))
            nodes = list(range(k))
            init_ring = dynamic_starrize_and_2opt(pts.copy(), nodes, r_star=0.05, max_2opt_passes=0)
            ref_ring = _naive_2opt_ref(pts, init_ring, mu_sol=0.25, max_passes=4)
            fast_ring = dynamic_starrize_and_2opt(pts.copy(), nodes, r_star=0.05, max_2opt_passes=4)
            self.assertEqual(fast_ring, ref_ring, msg=f"2-opt mismatch vs naive O(k^4) on synthetic k={k}")

        # 2) Speed & exact equivalence on real masuta_cleaned (159 faces, high-arity up to k=64)
        if MASUTA_CLEANED_PATH.is_file():
            mdata = json.loads(MASUTA_CLEANED_PATH.read_text(encoding="utf-8-sig"))
            nodes_m = mdata["nodes"]
            id_to_i = {n["id"]: idx for idx, n in enumerate(nodes_m)}
            xy_m = np.asarray([(float(n["x"]), float(n["y"])) for n in nodes_m], dtype=np.float64)
            rings_m = [
                list(dict.fromkeys(id_to_i[nid] for nid in e["nodes"] if nid in id_to_i))
                for e in mdata["hyperedges"]
            ]
            t0 = time.perf_counter()
            xy_work = xy_m.copy()
            out_rings = [
                dynamic_starrize_and_2opt(xy_work, r, r_star=0.03, inplace_nudge=True) if len(r) >= 3 else list(r)
                for r in rings_m
            ]
            elapsed = time.perf_counter() - t0
            self.assertLess(
                elapsed,
                2.0,
                msg=f"masuta_cleaned 159-face dynamic_starrize_and_2opt pass took {elapsed:.3f}s >= 2.0s",
            )
            # Spot-check exact bit-equivalence on representative high-arity faces (including max k <= 64)
            hi_faces = sorted(
                [(len(r), idx) for idx, r in enumerate(rings_m) if 12 <= len(r) <= 64],
                reverse=True,
            )[:3]
            for arity, fidx in hi_faces:
                r = rings_m[fidx]
                pts_f = xy_m[r].copy()
                local_nodes = list(range(len(r)))
                init_loc = dynamic_starrize_and_2opt(pts_f.copy(), local_nodes, r_star=0.03, max_2opt_passes=0)
                ref_loc = _naive_2opt_ref(pts_f, init_loc, mu_sol=0.25, max_passes=4)
                fast_loc = dynamic_starrize_and_2opt(pts_f.copy(), local_nodes, r_star=0.03, max_2opt_passes=4)
                self.assertEqual(
                    fast_loc,
                    ref_loc,
                    msg=f"masuta_cleaned face {fidx} (k={arity}) mismatch vs naive O(k^4)",
                )
                self.assertEqual([r[i] for i in fast_loc], out_rings[fidx])

    def test_block_cut_peeling_preserves_core_bridge_degree2(self) -> None:
        # Core A: 7 vertices (0..6) in a dense biconnected cycle of 4-hyperedges.
        # Core B: 7 vertices (7..13) in a dense biconnected cycle of 4-hyperedges.
        # Bridge vertex 14 (degree 2!) links Core A (via edge with 0,1) and Core B (via edge with 7,8).
        # True Type-W1 pendant whisker: 15, 16 hanging off vertex 2 via two 3-hyperedges (with private leaves).
        # True Type-W2 private leaves: 17 (on Core A edge), 18 (on whisker tip).
        edges = [
            # Core A dense biconnected block (verts 0..6)
            [0, 1, 2, 3],
            [1, 2, 3, 4],
            [2, 3, 4, 5],
            [3, 4, 5, 6],
            [4, 5, 6, 0],
            [5, 6, 0, 1],
            # Core B dense biconnected block (verts 7..13)
            [7, 8, 9, 10],
            [8, 9, 10, 11],
            [9, 10, 11, 12],
            [10, 11, 12, 13],
            [11, 12, 13, 7],
            [12, 13, 7, 8],
            # Degree-2 bridge vertex 14 connecting Core A and Core B!
            [0, 1, 14],
            [7, 8, 14],
            # True Type-W1 pendant whisker attached to vertex 2: 2 -> 15 -> 16 (and private leaf 18)
            [2, 15, 19],
            [15, 16, 20],
            [16, 18, 21],
            # Private Type-W2 leaf 17 on Core A
            [4, 5, 17],
        ]
        all_nodes = list(range(22))
        peel = peel_component_whiskers_block_cut(all_nodes, list(range(len(edges))), edges)

        # CRITICAL: degree-2 bridge vertex 14 MUST remain in core_nodes and NEVER be peeled as a whisker!
        self.assertIn(14, peel["core_nodes"], msg="Degree-2 bridge vertex linking two core blocks was wrongly peeled!")
        self.assertNotIn(14, peel["whisker_nodes"])
        self.assertNotIn(14, peel["leaf_nodes"])
        # Core A & Core B vertices remain in core.
        for v in range(14):
            self.assertIn(v, peel["core_nodes"])
        # True Type-W1 whisker interior vertices (15, 16) are peeled as whiskers.
        self.assertIn(15, peel["whisker_nodes"])
        self.assertIn(16, peel["whisker_nodes"])
        # True Type-W2 single-hyperedge leaves (17, 18, 19, 20, 21) are folded as private leaves.
        for lv in (17, 18, 19, 20, 21):
            self.assertIn(lv, peel["leaf_nodes"])

    def test_goldilocks_edge_sets_sparsity_and_properties(self) -> None:
        # Build synthetic two-triangle + neighbor graph.
        data = {
            "nodes": [
                {"id": f"n{i}", "x": 0.2 + 0.1 * (i % 4), "y": 0.2 + 0.15 * (i // 4)}
                for i in range(8)
            ],
            "hyperedges": [
                {"id": "e0", "nodes": ["n0", "n1", "n4"]},
                {"id": "e1", "nodes": ["n1", "n2", "n5", "n4"]},
                {"id": "e2", "nodes": ["n2", "n3", "n7", "n6"]},
                {"id": "e3", "nodes": ["n0", "n4", "n5"]},
            ],
        }
        pre_data, rep = run_core_whisker_island_preconditioner(data, mode="free", seed=0)
        layers = np.array([0, 1, 0, 2], dtype=np.int64)
        gsets = build_goldilocks_edge_sets(
            pre_data,
            rep["xy"],
            rep["rings"],
            layers=layers,
            target_scales=rep["target_scales"],
            community_ids=rep["whisker_meta"]["community_ids"],
            whisker_edges=rep["whisker_meta"]["whisker_edges"],
        )
        n_total = len(gsets["goldi_u"])
        self.assertEqual(n_total, gsets["e_int_count"] + gsets["e_skel_count"] + gsets["e_prox_count"])
        self.assertGreater(gsets["e_int_count"], 0)
        self.assertTrue(np.all(gsets["goldi_dlo"] <= gsets["goldi_dhi"]))
        self.assertTrue(np.all(np.isfinite(gsets["goldi_w"])))

        # Verify E_prox strictly excludes all co-member pairs!
        co_member = set()
        for ring in rep["rings"]:
            for i in range(len(ring)):
                for j in range(i + 1, len(ring)):
                    a, b = (ring[i], ring[j]) if ring[i] < ring[j] else (ring[j], ring[i])
                    co_member.add((a, b))
        for a, b, *_ in gsets["e_prox_pairs"]:
            pair = (a, b) if a < b else (b, a)
            self.assertNotIn(pair, co_member, msg=f"Co-member pair {pair} leaked into E_prox!")


class TestHingeUnfolder(unittest.TestCase):
    def test_hinge_12_petal_hub_lossless_compression(self) -> None:
        """12-petal hub (initial K=12, all 12 triangles stacked in Q1) compresses losslessly to K <= 3 (target K=2)."""
        n_petals = 12
        nodes = [{"id": "hub", "x": 0.50, "y": 0.50}]
        edges = []
        for i in range(n_petals):
            # All 12 petals initially stacked inside the same narrow Q1 sector -> complete K_12 overlap!
            ang1 = math.radians(15.0 + 0.8 * i)
            ang2 = math.radians(55.0 + 0.8 * i)
            rad = 0.14
            nodes.append({"id": f"p{i}_a", "x": 0.50 + rad * math.cos(ang1), "y": 0.50 + rad * math.sin(ang1)})
            nodes.append({"id": f"p{i}_b", "x": 0.50 + rad * math.cos(ang2), "y": 0.50 + rad * math.sin(ang2)})
            edges.append({"id": f"f{i}", "nodes": ["hub", f"p{i}_a", f"p{i}_b"]})

        data = {"nodes": nodes, "hyperedges": edges}
        init_layers = np.arange(n_petals, dtype=np.int64)
        self.assertEqual(_verify_zero_same_layer_overlaps(data, init_layers), 0)

        out_data, out_layers, rep = run_hinge_unfolder(data, init_layers, mode="free", time_budget=5.0, seed=0)

        # Lossless check: exact same vertices & edge incidences, hub vertex unmoved & single-point!
        self.assertEqual(len(out_data["nodes"]), len(nodes))
        self.assertEqual(out_data["nodes"][0]["id"], "hub")
        self.assertAlmostEqual(out_data["nodes"][0]["x"], 0.50, places=9)
        self.assertAlmostEqual(out_data["nodes"][0]["y"], 0.50, places=9)
        for orig_e, new_e in zip(edges, out_data["hyperedges"], strict=True):
            self.assertEqual(set(orig_e["nodes"]), set(new_e["nodes"]))

        # Dramatic lossless layer compression: K: 12 -> <= 3 (theoretically K_ang = 2!).
        self.assertEqual(rep["k_before"], 12)
        self.assertLessEqual(rep["k_after"], 3, msg=f"Expected K <= 3 on 12-petal hub, got K={rep['k_after']} (rep={rep})")
        self.assertEqual(_verify_zero_same_layer_overlaps(out_data, out_layers), 0)
        ok_cnt, bad_cnt = _verify_all_faces_simple_ccw(out_data)
        self.assertEqual(ok_cnt, n_petals)
        self.assertEqual(bad_cnt, 0)

    def test_hinge_dihedral_reflection_shared_edge(self) -> None:
        """Two triangles overlapping on the SAME side of shared edge (u, w) compress K: 2 -> 1 via Case 2 dihedral flip."""
        nodes = [
            {"id": "u", "x": 0.38, "y": 0.50},
            {"id": "w", "x": 0.62, "y": 0.50},
            {"id": "a", "x": 0.50, "y": 0.68},
            {"id": "b", "x": 0.52, "y": 0.67},
        ]
        edges = [
            {"id": "f0", "nodes": ["u", "w", "a"]},
            {"id": "f1", "nodes": ["u", "w", "b"]},
        ]
        data = {"nodes": nodes, "hyperedges": edges}
        init_layers = np.array([0, 1], dtype=np.int64)
        self.assertEqual(_verify_zero_same_layer_overlaps(data, init_layers), 0)

        out_data, out_layers, rep = run_hinge_unfolder(
            data, init_layers, mode="free", enable_h2a=False, time_budget=3.0, seed=0,
        )
        self.assertEqual(rep["k_after"], 1, msg=f"Expected K: 2 -> 1 via dihedral reflection, got rep={rep}")
        self.assertEqual(_verify_zero_same_layer_overlaps(out_data, out_layers), 0)
        ok_cnt, bad_cnt = _verify_all_faces_simple_ccw(out_data)
        self.assertEqual((ok_cnt, bad_cnt), (2, 0))
        # Verify shared edge vertices u, w stayed pinned and b reflected to opposite half-plane (y < 0.50).
        out_map = {n["id"]: (n["x"], n["y"]) for n in out_data["nodes"]}
        self.assertAlmostEqual(out_map["u"][1], 0.50, places=9)
        self.assertAlmostEqual(out_map["w"][1], 0.50, places=9)
        self.assertLess(out_map["b"][1], 0.50)

    def test_hinge_type1_coupled_cross_layer_move(self) -> None:
        """A face with ZERO private free vertices (|F_f| == 0) moves via Type-1 cross-layer coupled shared vertices."""
        # f0 (layer 0): (hub, a0, b0) in Q1
        # f1 (layer 1): (c1, s1, s2) on layer 1 (shares s1, s2 with f2; disjoint from layer 0!)
        # f2 (layer 2): (hub, s1, s2) stacked directly over f0 in Q1 -> EVERY vertex of f2 is shared (|F_{f2}| == 0)!
        #   - hub is Type-2 (connected to f0 on layer 0)
        #   - s1, s2 are Type-1 when targeting k_tgt=0 (only other incident face f1 is on layer 1 != 0!)
        nodes = [
            {"id": "hub", "x": 0.50, "y": 0.50},
            {"id": "a0", "x": 0.64, "y": 0.52},
            {"id": "b0", "x": 0.54, "y": 0.65},
            {"id": "s1", "x": 0.62, "y": 0.53},
            {"id": "s2", "x": 0.53, "y": 0.63},
            {"id": "c1", "x": 0.66, "y": 0.66},
        ]
        edges = [
            {"id": "f0", "nodes": ["hub", "a0", "b0"]},
            {"id": "f1", "nodes": ["s1", "s2", "c1"]},
            {"id": "f2", "nodes": ["hub", "s1", "s2"]},
        ]
        data = {"nodes": nodes, "hyperedges": edges}
        init_layers = np.array([0, 1, 2], dtype=np.int64)

        # Confirm classification: f2 targeting k_tgt=0 has |F|=0, |M|=2 (s1, s2), |A|=1 (hub).
        rings_chk = [[0, 1, 2], [3, 4, 5], [0, 3, 4]]
        n2f = [[0, 2], [0], [0], [1, 2], [1, 2], [1]]
        f_free, m_coup, a_fix = classify_face_anchors(2, 0, rings_chk, n2f, init_layers, d_move=4)
        self.assertEqual(f_free, [])
        self.assertEqual(set(m_coup), {3, 4})
        self.assertEqual(a_fix, [0])

        out_data, out_layers, rep = run_hinge_unfolder(
            data, init_layers, mode="free", enable_h2a=False, time_budget=3.0, seed=0,
        )
        self.assertLessEqual(rep["k_after"], 2, msg=f"Expected K: 3 -> <=2 via Type-1 coupled move, got rep={rep}")
        self.assertEqual(_verify_zero_same_layer_overlaps(out_data, out_layers), 0)
        ok_cnt, bad_cnt = _verify_all_faces_simple_ccw(out_data)
        self.assertEqual((ok_cnt, bad_cnt), (3, 0))

    def test_hinge_h2c_transactional_collision_prevention(self) -> None:
        """Move H2-C pending_added buffer prevents intra-transaction collisions when peeling a 2-face layer."""
        # Layer 0 has a large triangle covering the upper half around (0.5, 0.5) and another on the left.
        # Layer 1 (to be peeled) has TWO faces sharing hub (0.5, 0.5) both stacked over the upper face.
        # Both must land on layer 0 without colliding with layer 0 faces OR with EACH OTHER!
        nodes = [
            {"id": "hub", "x": 0.50, "y": 0.50},
            {"id": "l0_a", "x": 0.35, "y": 0.65},
            {"id": "l0_b", "x": 0.65, "y": 0.65},
            {"id": "l0_c", "x": 0.32, "y": 0.42},
            {"id": "l0_d", "x": 0.42, "y": 0.32},
            # Two faces on layer 1 (same layer to peel)
            {"id": "p1_a", "x": 0.42, "y": 0.64},
            {"id": "p1_b", "x": 0.58, "y": 0.64},
            {"id": "p2_a", "x": 0.44, "y": 0.63},
            {"id": "p2_b", "x": 0.60, "y": 0.63},
        ]
        edges = [
            {"id": "f_l0_top", "nodes": ["hub", "l0_a", "l0_b"]},
            {"id": "f_l0_bl", "nodes": ["hub", "l0_c", "l0_d"]},
            {"id": "f_l1_1", "nodes": ["hub", "p1_a", "p1_b"]},
            {"id": "f_l1_2", "nodes": ["hub", "p2_a", "p2_b"]},
        ]
        data = {"nodes": nodes, "hyperedges": edges}
        # Note: f_l1_1 and f_l1_2 initially overlap on layer 1 if put together, so give them distinct valid layers 1 and 2,
        # OR separate them cleanly on layer 1 (one at top-left, one at top-right) both colliding with f_l0_top on layer 0!
        nodes[5]["x"], nodes[5]["y"] = 0.38, 0.63
        nodes[6]["x"], nodes[6]["y"] = 0.48, 0.64
        nodes[7]["x"], nodes[7]["y"] = 0.52, 0.64
        nodes[8]["x"], nodes[8]["y"] = 0.62, 0.63
        init_layers = np.array([0, 0, 1, 1], dtype=np.int64)
        self.assertEqual(_verify_zero_same_layer_overlaps(data, init_layers), 0)

        out_data, out_layers, rep = run_hinge_unfolder(
            data, init_layers, mode="free", enable_h2a=False, time_budget=3.0, seed=0,
        )
        # Strict zero same-layer violations verified independently (no intra-transaction collision!).
        self.assertEqual(_verify_zero_same_layer_overlaps(out_data, out_layers), 0)
        self.assertEqual(rep["k_after"], 1, msg=f"Expected both peeled faces safely packed on layer 0 without mutual clash: {rep}")
        ok_cnt, bad_cnt = _verify_all_faces_simple_ccw(out_data)
        self.assertEqual((ok_cnt, bad_cnt), (4, 0))
        self.assertGreater(rep["moved_total"], 0)

    def test_hinge_zero_move_preserves_geometry_and_reports_moved_total(self) -> None:
        """When K == 1 (no excess layers), Hinge Unfolder makes 0 moves and leaves geometry bit-exact."""
        nodes = [
            {"id": "a", "x": 0.20, "y": 0.20},
            {"id": "b", "x": 0.45, "y": 0.20},
            {"id": "c", "x": 0.32, "y": 0.42},
            {"id": "d", "x": 0.60, "y": 0.60},
            {"id": "e", "x": 0.85, "y": 0.60},
            {"id": "f", "x": 0.72, "y": 0.82},
        ]
        edges = [
            {"id": "f0", "nodes": ["a", "b", "c"]},
            {"id": "f1", "nodes": ["d", "e", "f"]},
        ]
        data = {"nodes": nodes, "hyperedges": edges}
        init_layers = np.array([0, 0], dtype=np.int64)
        out_data, out_layers, rep = run_hinge_unfolder(data, init_layers, mode="free", time_budget=2.0, seed=0)
        self.assertEqual(rep["k_before"], 1)
        self.assertEqual(rep["k_after"], 1)
        self.assertEqual(rep["moved_total"], 0)
        self.assertEqual(_verify_zero_same_layer_overlaps(out_data, out_layers), 0)
        orig_xy = np.array([[n["x"], n["y"]] for n in nodes], dtype=np.float64)
        out_xy = np.array([[n["x"], n["y"]] for n in out_data["nodes"]], dtype=np.float64)
        self.assertTrue(np.allclose(orig_xy, out_xy, atol=1e-12))


class TestRealDatasetsPreconditionerSmoke(unittest.TestCase):
    def test_preconditioner_real_datasets_smoke(self) -> None:
        targets = [
            ("marseille_fixed", MARSEILLE_PATH, 10.0),
            ("dblp_tvcg", TVCG_PATH, 10.0),
            ("vispubdata_2010_2021_lcc", VISPUB_PATH, 10.0),
        ]
        for name, path, max_sec in targets:
            self.assertTrue(path.exists(), msg=f"Missing dataset {path}")
            data = json.loads(path.read_text(encoding="utf-8-sig"))
            cov_before = _initial_normalized_coverage(data)

            t0 = time.perf_counter()
            pre_data, rep = run_core_whisker_island_preconditioner(data, mode="free", seed=0)
            elapsed = time.perf_counter() - t0

            # 1) Speed: even Vispubdata (|V|=2988, |E|=1419) must complete well under 10s!
            self.assertLess(elapsed, max_sec, msg=f"{name} Preconditioner took {elapsed:.2f}s >= {max_sec}s")

            # 2) Lossless incidence preservation & strict U = [0, 1]^2 containment.
            self.assertEqual(len(pre_data["nodes"]), len(data["nodes"]))
            self.assertEqual(len(pre_data["hyperedges"]), len(data["hyperedges"]))
            for orig_e, new_e in zip(data["hyperedges"], pre_data["hyperedges"], strict=True):
                self.assertEqual(set(orig_e["nodes"]), set(new_e["nodes"]))
            xy = rep["xy"]
            self.assertTrue(np.all(np.isfinite(xy)))
            self.assertGreaterEqual(float(xy.min()), 0.0)
            self.assertLessEqual(float(xy.max()), 1.0)

            # 3) Zero self-intersections & all valid faces strictly positive CCW!
            self.assertEqual(rep["self_intersection_count"], 0, msg=f"{name} had self-intersections!")
            ok_cnt, bad_cnt = _verify_all_faces_simple_ccw(pre_data)
            self.assertEqual(bad_cnt, 0, msg=f"{name} had {bad_cnt} invalid/CW faces after starrize!")
            self.assertEqual(ok_cnt, rep["total_valid_faces"])

            # 4) Substantial canvas coverage expansion (eliminates collapsed corner clumping).
            cov_after = float(rep["canvas_coverage_approx"])
            self.assertGreater(
                cov_after,
                max(cov_before * 1.10, 0.25),
                msg=f"{name}: expected coverage expansion (before={cov_before:.3f}, after={cov_after:.3f})",
            )

        # Also verify Anchored-2.5D mode strictly obeys L2 tau ball & 0 self-intersections on marseille_fixed.
        m_data = json.loads(MARSEILLE_PATH.read_text(encoding="utf-8-sig"))
        anc_data, anc_rep = run_core_whisker_island_preconditioner(m_data, mode="anchored", tau=0.25, seed=0)
        self.assertEqual(anc_rep["self_intersection_count"], 0)
        disp = np.linalg.norm(anc_rep["xy"] - anc_rep["init_xy_unit"], axis=1)
        self.assertLessEqual(float(disp.max()), 0.25 + 1e-6)
        _, anc_bad = _verify_all_faces_simple_ccw(anc_data)
        self.assertEqual(anc_bad, 0)


if __name__ == "__main__":
    unittest.main()
