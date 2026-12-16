"""Unit tests for Phase 1C-Construct: Clique-Core & Shell Layering."""

from __future__ import annotations

import math
import unittest

import numpy as np
from shapely.affinity import affine_transform, translate

from experiments.clique_core_shell import (
    CanopyTable,
    CliqueCoreShellConfig,
    JVisEvaluator,
    _PartialLayoutState,
    build_canopy_table,
    build_concentric_shells,
    clique_core_shell_layering,
    evaluate_j_vis,
    extract_clique_core,
)
from solve_layers import dsatur_coloring
from solve_layers_compact import (
    PROJ_ELEVATION,
    _extract_normalized_faces,
    compact,
    extract_overlaps_strtree,
)
from solve_layers_tree import prepare_problem


def _make_graph(edge_polys: list[list[tuple[float, float]]]) -> dict:
    """Build hypergraph JSON dict merging identical (x, y) coordinates into shared nodes."""
    coord_to_id: dict[tuple[float, float], int] = {}
    hyperedges = []
    for edge_idx, pts in enumerate(edge_polys):
        node_ids = []
        for pt in pts:
            key = (float(pt[0]), float(pt[1]))
            nid = coord_to_id.setdefault(key, len(coord_to_id))
            node_ids.append(nid)
        hyperedges.append({"id": edge_idx, "nodes": node_ids, "name": f"E{edge_idx}"})
    nodes = [{"id": nid, "x": x, "y": y} for (x, y), nid in coord_to_id.items()]
    return {"nodes": nodes, "hyperedges": hyperedges}


def _rect(x0: float, y0: float, x1: float, y1: float) -> list[tuple[float, float]]:
    return [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]


def _direct_4dir_omega_asym(
    problem,
    layers: np.ndarray,
    *,
    mu: float = 0.5,
    eta: float = 0.0,
    kappa_prune_eps: float = 0.05,
) -> float:
    """Independent reference evaluator computing all 4 azimuths {45, 135, 225, 315} directly."""
    faces = _extract_normalized_faces(problem.data)
    face_map = {eid: poly for eid, poly in faces}
    pitch = math.radians(PROJ_ELEVATION)
    sin_p = math.sin(pitch)
    z_step = math.cos(pitch) / 100.0
    azimuths = (45.0, 135.0, 225.0, 315.0)

    projected: dict[float, dict[int, object]] = {}
    for az in azimuths:
        yaw = math.radians(az)
        a, b = -math.sin(yaw), math.cos(yaw)
        d, e = -math.cos(yaw) * sin_p, -math.sin(yaw) * sin_p
        projected[az] = {
            eid: affine_transform(poly, [a, b, d, e, 0.0, 0.0])
            for eid, poly in faces
        }

    total = 0.0
    eids = sorted(face_map.keys())
    for idx_i, i in enumerate(eids):
        for j in eids[idx_i + 1 :]:
            zi, zj = int(layers[i]), int(layers[j])
            if zi == zj:
                continue
            upper, lower = (i, j) if zi > zj else (j, i)
            dz = abs(zi - zj)
            area_u = float(face_map[upper].area)
            area_l = float(face_map[lower].area)
            if problem.weights[upper, lower] == 0.0:
                coef = 1.0
            else:
                k_ul = max(0.0, 1.0 - area_l / area_u)
                k_lu = max(0.0, 1.0 - area_u / area_l)
                if max(k_ul, k_lu) < kappa_prune_eps:
                    continue
                coef = mu * k_ul
            if coef <= 0.0:
                continue
            inter_sum = 0.0
            for az in azimuths:
                pu = translate(projected[az][upper], yoff=dz * z_step)
                pl = projected[az][lower]
                inter_sum += float(pu.intersection(pl).area)
            bar_i = 0.25 * inter_sum
            if bar_i <= 1e-12:
                continue
            rho = bar_i / (area_l * sin_p)
            total += coef * (rho + eta * rho * rho)
    return total


class CliqueCoreShellTests(unittest.TestCase):
    def test_canopy_table_2axis_symmetry_and_jacobian_normalization(self):
        # E0: large square [-10, 10]^2 (area 400)
        # E1: small centered square [-1, 1]^2 (area 4, no shared vertices with E0)
        # E2: small corner square [-10, -10]..[-8, -8] (area 4, shares (-10, -10) with E0)
        data = _make_graph([
            _rect(-10, -10, 10, 10),
            _rect(-1, -1, 1, 1),
            _rect(-10, -10, -8, -8),
        ])
        problem = prepare_problem(data, overlaps=extract_overlaps_strtree(data))

        for eta in (0.0, 1.0):
            cfg = CliqueCoreShellConfig(lam=1.0, mu=0.5, eta=eta)
            ev = JVisEvaluator(problem, cfg, table_cap=4)
            for layers_list in ([2, 0, 1], [0, 2, 1], [1, 2, 0], [0, 1, 2]):
                lv = np.array(layers_list, dtype=np.int64)
                got = ev.omega_asym(lv)
                ref = _direct_4dir_omega_asym(problem, lv, mu=0.5, eta=eta)
                self.assertAlmostEqual(got, ref, places=10)

        # Jacobian normalization check on E0 (large) vs E1 (small, non-sharing):
        data_pair = _make_graph([
            _rect(-10, -10, 10, 10),
            _rect(-1, -1, 1, 1),
        ])
        prob_pair = prepare_problem(data_pair, overlaps=extract_overlaps_strtree(data_pair))
        ev_pair = JVisEvaluator(prob_pair, CliqueCoreShellConfig(lam=1.0, mu=0.5, eta=0.0), table_cap=3)
        # Large on top (z_0=1, z_1=0): complete occlusion -> rho == 1.0.
        self.assertAlmostEqual(ev_pair.omega_asym(np.array([1, 0], dtype=np.int64)), 1.0, places=9)
        # Small on top (z_0=0, z_1=1): covers 4/400 = 0.01 of large face.
        self.assertAlmostEqual(ev_pair.omega_asym(np.array([0, 1], dtype=np.int64)), 0.01, places=9)

        # Shared pair check: small on top has zero canopy penalty; large on top has positive penalty.
        data_shared = _make_graph([
            _rect(-10, -10, 10, 10),
            _rect(-10, -10, -8, -8),
        ])
        prob_shared = prepare_problem(data_shared, overlaps=extract_overlaps_strtree(data_shared))
        ev_shared = JVisEvaluator(prob_shared, CliqueCoreShellConfig(lam=1.0, mu=0.5, eta=0.0), table_cap=3)
        self.assertAlmostEqual(ev_shared.omega_asym(np.array([0, 1], dtype=np.int64)), 0.0, places=12)
        self.assertGreater(ev_shared.omega_asym(np.array([1, 0], dtype=np.int64)), 0.35)

    def test_external_canopy_table_injection_matches_fallback(self):
        data = _make_graph([
            _rect(-5, -5, 5, 5),
            _rect(-3, -3, 3, 3),
            _rect(-1, -1, 1, 1),
            _rect(2, 2, 6, 6),
        ])
        problem = prepare_problem(data, overlaps=extract_overlaps_strtree(data))
        cfg = CliqueCoreShellConfig(alpha=0.25, gamma=0.25, lam=1.0, mu=0.5, eta=0.5)

        layers_fb, stats_fb = clique_core_shell_layering(problem, cfg)
        self.assertEqual(stats_fb["canopy_table_source"], "python_fallback")

        table = build_canopy_table(problem, cap=4, mu=cfg.mu, eta=cfg.eta)
        layers_obj, stats_obj = clique_core_shell_layering(problem, cfg, canopy_table=table)
        self.assertEqual(stats_obj["canopy_table_source"], "injected")
        self.assertTrue(np.array_equal(layers_fb, layers_obj))
        self.assertAlmostEqual(stats_fb["initial_j_vis"], stats_obj["initial_j_vis"], places=12)

        # Dict injection matching core-solver naming convention.
        table_dict = {
            "canopy_a": table.pair_a,
            "canopy_b": table.pair_b,
            "canopy_table": table.area_table,
            "canopy_w_pos": table.w_pos,
            "canopy_w_neg": table.w_neg,
            "canopy_c_pos": table.c_pos,
            "canopy_c_neg": table.c_neg,
            "canopy_inv_area_a": table.inv_area_a,
            "canopy_inv_area_b": table.inv_area_b,
        }
        layers_dict, stats_dict = clique_core_shell_layering(problem, cfg, canopy_table=table_dict)
        self.assertEqual(stats_dict["canopy_table_source"], "injected")
        self.assertTrue(np.array_equal(layers_fb, layers_dict))
        self.assertAlmostEqual(stats_fb["initial_j_vis"], stats_dict["initial_j_vis"], places=12)

    def test_triangle_pyramid_and_exact_vs_witness_clique(self):
        # Three nested triangles given in reverse (small -> medium -> large) input order.
        data = _make_graph([
            [(0.0, 0.0), (1.0, 0.0), (0.5, 1.0)],
            [(-1.0, -0.5), (2.0, -0.5), (0.5, 2.5)],
            [(-3.0, -2.0), (4.0, -2.0), (0.5, 5.0)],
        ])
        cfg_auto = CliqueCoreShellConfig(clique_mode="auto")
        layers_auto, stats_auto = clique_core_shell_layering(data, cfg_auto)
        self.assertEqual(stats_auto["core_extraction_method"], "exact")
        self.assertEqual(stats_auto["q_star"], 3)
        self.assertEqual(stats_auto["overlap_violations"], 0)
        self.assertEqual(stats_auto["used_layer_count"], 3)
        # Largest triangle at bottom (layer 0), smallest on top (layer 2).
        self.assertEqual(layers_auto.tolist(), [2, 1, 0])

        cfg_wit = CliqueCoreShellConfig(clique_mode="witness")
        layers_wit, stats_wit = clique_core_shell_layering(data, cfg_wit)
        self.assertEqual(stats_wit["core_extraction_method"], "witness")
        self.assertEqual(stats_wit["q_star"], 3)
        self.assertEqual(layers_wit.tolist(), [2, 1, 0])

    def test_clique_core_local_search_nonincreasing_and_improves(self):
        # 6 nested polygons of decreasing area (E0 largest .. E5 smallest),
        # where E0 (largest) and E5 (smallest) share 6 vertices along y=0 so the
        # pure area-descending pyramid pulls E0 and E5 5 layers apart.
        shared_bottom = [(float(k), 0.0) for k in range(6)]
        polys = [
            # E0: largest, includes all 6 shared vertices.
            [*shared_bottom, (15.0, 0.0), (15.0, 18.0), (-5.0, 18.0), (-5.0, 0.0)],
            # E1..E4: nested squares overlapping E0 and E5, without shared vertices.
            _rect(-4.0, -0.5, 14.0, 16.0),
            _rect(-3.0, -0.4, 13.0, 14.0),
            _rect(-2.0, -0.3, 12.0, 12.0),
            _rect(-1.0, -0.2, 11.0, 10.0),
            # E5: smallest, includes all 6 shared vertices with E0.
            [*shared_bottom, (5.0, 1.5), (0.0, 1.5)],
        ]
        data = _make_graph(polys)
        problem = prepare_problem(data, overlaps=extract_overlaps_strtree(data))

        cfg_no_ls = CliqueCoreShellConfig(
            alpha=0.25, gamma=0.25, lam=0.2, enable_core_local_search=False,
        )
        cfg_ls = CliqueCoreShellConfig(
            alpha=0.25, gamma=0.25, lam=0.2, enable_core_local_search=True,
            core_max_passes=5, core_2opt_window=8,
        )
        layers_no_ls, stats_no_ls = clique_core_shell_layering(problem, cfg_no_ls)
        layers_ls, stats_ls = clique_core_shell_layering(problem, cfg_ls)

        self.assertEqual(stats_ls["q_star"], 6)
        self.assertEqual(stats_ls["overlap_violations"], 0)
        self.assertLessEqual(stats_ls["core_cost_after"], stats_ls["core_cost_before"] + 1e-12)
        self.assertLess(stats_ls["core_cost_after"], stats_ls["core_cost_before"] - 1e-6)
        self.assertLess(stats_ls["initial_j_vis"], stats_no_ls["initial_j_vis"] - 1e-6)
        self.assertGreaterEqual(stats_ls["core_swap_moves"] + stats_ls["core_two_opt_moves"], 1)
        self.assertLessEqual(stats_ls["core_passes"], 5)
        self.assertTrue(np.array_equal(layers_no_ls, compact(layers_no_ls)))
        self.assertTrue(np.array_equal(layers_ls, compact(layers_ls)))

    def test_incremental_deltas_match_full_evaluator(self):
        # Graph with: overlapping clique (0,1,2), non-member piercing vertex (2,0) pierced by 3,
        # free single edge (4), and a 2-edge free component (5,6) sharing vertices.
        polys = [
            [(0.0, 0.0), (6.0, 0.0), (6.0, 6.0), (0.0, 6.0)],          # E0 (constrained)
            [(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0)],          # E1 (constrained, shares (0,0) with E0)
            [(-1.0, -1.0), (3.0, -1.0), (3.0, 3.0), (-1.0, 3.0)],      # E2 (constrained, contains (0,0) strictly -> piercer!)
            [(0.0, 0.0), (0.0, -3.0), (-3.0, -3.0), (-3.0, 0.0)],      # E3 (overlaps E2, shares (0,0) with E0,E1)
            [(6.0, 6.0), (9.0, 6.0), (9.0, 9.0), (6.0, 9.0)],          # E4 (free edge, shares (6,6) with E0)
            [(9.0, 6.0), (12.0, 6.0), (12.0, 9.0), (9.0, 9.0)],        # E5 (free, shares with E4)
            [(12.0, 6.0), (15.0, 6.0), (15.0, 9.0), (12.0, 9.0)],      # E6 (free, shares with E5)
        ]
        data = _make_graph(polys)
        problem = prepare_problem(data, overlaps=extract_overlaps_strtree(data))

        for pen_mode in ("inclusive", "strict"):
            for eta in (0.0, 1.0):
                with self.subTest(pen_mode=pen_mode, eta=eta):
                    cfg = CliqueCoreShellConfig(
                        alpha=0.25, gamma=0.4, lam=1.0, mu=0.5, eta=eta,
                        penetration_mode=pen_mode,
                    )
                    ev = JVisEvaluator(problem, cfg, table_cap=6)
                    base_layers = np.array([0, 2, 1, 3, 1, 3, 0], dtype=np.int64)
                    base_val = ev.value(base_layers)
                    targets = np.arange(5, dtype=np.int64)

                    # 1. Single-edge delta consistency for every edge.
                    for e in range(problem.n):
                        deltas = ev.edge_move_deltas(base_layers, e, targets)
                        for idx, t in enumerate(targets.tolist()):
                            cand = base_layers.copy()
                            cand[e] = t
                            self.assertAlmostEqual(
                                deltas[idx], ev.value(cand) - base_val, places=9,
                            )

                    # 2. Free-component block shift delta consistency.
                    total_sum = int(base_layers.sum())
                    self.assertGreaterEqual(len(ev._component_records), 1)
                    for rec in ev._component_records:
                        deltas = ev.component_shift_deltas(base_layers, rec, targets, total_sum)
                        for idx, t in enumerate(targets.tolist()):
                            cand = base_layers.copy()
                            cand[rec["comp"]] = t
                            self.assertAlmostEqual(
                                deltas[idx], ev.value(cand) - base_val, places=9,
                            )

                    # 3. Telescoping sum of _PartialLayoutState.placement_deltas == full J_vis.
                    state = _PartialLayoutState(ev)
                    running = 0.0
                    for e in (2, 0, 1, 3, 5, 4, 6):
                        t = int(base_layers[e])
                        d = float(state.placement_deltas(e, np.array([t], dtype=np.int64))[0])
                        running += d
                        state.place(e, t)
                    self.assertAlmostEqual(running, base_val, places=9)

    def test_disconnected_components_with_free_edges(self):
        # Component A (x in [0, 10]): 4-clique + 2 shell-1 edges + 2 free edges
        # Component B (x in [30, 40]): 3-clique + 1 free edge
        # Component C (y in [30, 36]): isolated 2-edge free component
        polys = [
            # Component A: 4-clique (E0..E3)
            _rect(0.0, 0.0, 8.0, 8.0),
            _rect(1.0, 1.0, 7.0, 7.0),
            _rect(2.0, 2.0, 6.0, 6.0),
            _rect(3.0, 3.0, 5.0, 5.0),
            # Component A shell-1 (E4 overlaps E0 only; E5 shares (8,8) with E0)
            _rect(7.0, 7.0, 10.0, 10.0),
            _rect(8.0, 8.0, 11.0, 11.0),  # overlaps E4, shares vertex with E0
            # Component A free edges (E6, E7 share vertex with E5/each other, no overlaps)
            _rect(11.0, 8.0, 13.0, 10.0),
            _rect(13.0, 8.0, 15.0, 10.0),
            # Component B: 3-clique (E8..E10) + free edge E11
            _rect(30.0, 0.0, 38.0, 8.0),
            _rect(31.0, 1.0, 37.0, 7.0),
            _rect(32.0, 2.0, 36.0, 6.0),
            _rect(38.0, 0.0, 40.0, 2.0),
            # Component C: isolated 2-edge free pair (E12, E13)
            _rect(0.0, 30.0, 3.0, 33.0),
            _rect(3.0, 30.0, 6.0, 33.0),
        ]
        data = _make_graph(polys)
        problem = prepare_problem(data, overlaps=extract_overlaps_strtree(data))
        cfg = CliqueCoreShellConfig(alpha=0.25, gamma=0.25, lam=1.0, mu=0.5)

        layers, stats = clique_core_shell_layering(problem, cfg)
        self.assertEqual(stats["overlap_violations"], 0)
        self.assertEqual(stats["q_star"], 4)
        self.assertGreaterEqual(stats["component_count"], 3)
        self.assertEqual(stats["used_layer_count"], 4)
        self.assertGreaterEqual(stats["free_edge_count"], 4)
        self.assertLessEqual(stats["initial_j_vis"], stats["initial_j_vis_before_free"] + 1e-12)
        self.assertTrue(np.array_equal(layers, compact(layers)))

        # Verify shell decomposition structure directly.
        core, _ = extract_clique_core(problem.adjacency)
        shells = build_concentric_shells(problem.n, problem.adjacency, problem.weights, core)
        self.assertEqual(len(shells), stats["component_count"])
        total_covered = sum(len(c["nodes"]) for c in shells)
        self.assertEqual(total_covered, problem.n)

    def test_large_clique_q25_and_q30_feasibility_and_dsatur_improvement(self):
        for q_size in (25, 30):
            with self.subTest(q_size=q_size):
                # Nested q_size-clique given in ascending (small -> large) order so DSATUR
                # assigns an inverted canopy stack, plus surrounding shell edges and free edges.
                polys = []
                for k in range(1, q_size + 1):
                    r = float(k)
                    polys.append(_rect(-r, -r, r, r))
                outer = float(q_size)
                # Shell-1 constrained edges overlapping only the largest rings near the corners.
                for idx in range(6):
                    off = float(idx) * 1.5
                    polys.append(_rect(outer - 2.0, -outer + off, outer + 3.0, -outer + off + 2.5))
                # Free edges sharing vertices along the outer boundary (no overlaps).
                polys.append(_rect(-outer - 4.0, -outer, -outer, -outer + 3.0))
                polys.append(_rect(-outer - 8.0, -outer, -outer - 4.0, -outer + 3.0))
                polys.append(_rect(-outer, outer, -outer + 3.0, outer + 4.0))

                data = _make_graph(polys)
                problem = prepare_problem(data, overlaps=extract_overlaps_strtree(data))
                cfg = CliqueCoreShellConfig(
                    alpha=0.25, gamma=0.25, lam=1.0, mu=0.5,
                    clique_mode="witness", core_max_passes=5, core_2opt_window=8,
                )

                ccs_layers, stats = clique_core_shell_layering(problem, cfg)
                self.assertEqual(stats["overlap_violations"], 0)
                self.assertEqual(stats["q_star"], q_size)
                self.assertEqual(stats["used_layer_count"], q_size)
                self.assertLessEqual(stats["core_cost_after"], stats["core_cost_before"] + 1e-12)
                self.assertLessEqual(stats["core_passes"], 5)
                self.assertTrue(np.array_equal(ccs_layers, compact(ccs_layers)))

                # Compare initial J_vis against DSATUR.
                ds_map = dsatur_coloring(problem.n, problem.overlaps)
                ds_layers = compact(np.array([ds_map[i] for i in range(problem.n)], dtype=np.int64))
                ccs_eval = evaluate_j_vis(problem, ccs_layers, cfg)
                ds_eval = evaluate_j_vis(problem, ds_layers, cfg)
                self.assertEqual(ds_eval["overlap_violations"], 0)
                self.assertLess(ccs_eval["total"], ds_eval["total"])
                self.assertLess(ccs_eval["omega_asym"], ds_eval["omega_asym"])

    def test_edge_cases_single_edge_and_no_overlaps(self):
        # Single edge.
        single = _make_graph([_rect(0, 0, 2, 2)])
        layers_1, stats_1 = clique_core_shell_layering(single)
        self.assertEqual(layers_1.tolist(), [0])
        self.assertEqual(stats_1["q_star"], 1)
        self.assertEqual(stats_1["overlap_violations"], 0)

        # Disjoint polygons sharing vertices only (|C| == 0, all edges free).
        no_ov = _make_graph([
            _rect(0, 0, 2, 2),
            _rect(2, 0, 4, 2),
            _rect(4, 0, 6, 2),
        ])
        layers_0, stats_0 = clique_core_shell_layering(no_ov)
        self.assertEqual(layers_0.tolist(), [0, 0, 0])
        self.assertEqual(stats_0["used_layer_count"], 1)
        self.assertEqual(stats_0["overlap_violations"], 0)
        self.assertEqual(stats_0["free_edge_count"], 3)

        # Disabled canopy (lam == 0).
        layers_nolam, stats_nolam = clique_core_shell_layering(no_ov, lam=0.0)
        self.assertEqual(stats_nolam["canopy_table_source"], "disabled")
        self.assertEqual(layers_nolam.tolist(), [0, 0, 0])


if __name__ == "__main__":
    unittest.main()
