"""Tests for adaptive T0, warm-start, free-edge updates, P(z), and Z-inversion."""

from contextlib import redirect_stderr, redirect_stdout
import io
from itertools import groupby
import json
import math
from pathlib import Path
import random
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from shapely import STRtree
from shapely.geometry import Point, Polygon

import solve_layers_compact as solver
from solve_layers_tree import prepare_problem


def independent_strtree_overlaps(data):
    xy = {node["id"]: (float(node["x"]), float(node["y"])) for node in data["nodes"]}
    polys = []
    indices = []
    for i, edge in enumerate(data["hyperedges"]):
        ring = [pt for pt, _ in groupby(xy[nid] for nid in edge["nodes"])]
        if ring and ring[-1] == ring[0]:
            ring.pop()
        if len(ring) < 3:
            continue
        poly = Polygon(ring)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly is not None and not poly.is_empty and poly.area > 1e-9:
            polys.append(poly)
            indices.append(i)
    if not polys:
        return ()
    tree = STRtree(polys)
    overlaps = set()
    for a, b in tree.query(polys, predicate="intersects").T:
        if a < b and polys[a].intersection(polys[b]).area > 1e-9:
            overlaps.add((indices[a], indices[b]))
    return tuple(sorted(overlaps))


def independent_penetration_count(data, layers):
    xy = {node["id"]: (float(node["x"]), float(node["y"])) for node in data["nodes"]}
    polys = []
    poly_edges = []
    incident = {node["id"]: set() for node in data["nodes"]}
    for i, edge in enumerate(data["hyperedges"]):
        for nid in set(edge["nodes"]):
            incident[nid].add(i)
        ring = [pt for pt, _ in groupby(xy[nid] for nid in edge["nodes"])]
        if ring and ring[-1] == ring[0]:
            ring.pop()
        if len(ring) < 3:
            continue
        poly = Polygon(ring)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly is not None and not poly.is_empty and poly.area > 1e-9:
            polys.append(poly)
            poly_edges.append(i)
    tree = STRtree(polys) if polys else None
    total = 0
    for node in data["nodes"]:
        nid = node["id"]
        inc = incident[nid]
        if len(inc) < 2 or tree is None:
            continue
        z_vals = [int(layers[e]) for e in inc]
        lo, hi = min(z_vals), max(z_vals)
        if lo >= hi:
            continue
        for pos in tree.query(Point(float(node["x"]), float(node["y"])), predicate="within"):
            eid = poly_edges[pos]
            if eid not in inc and lo <= int(layers[eid]) <= hi:
                total += 1
    return total


def make_penetration_fixture():
    """Construct a fixture where shared vertices lie strictly inside vs on boundary of non-members."""
    # Nodes:
    # 0=(0,0), 1=(4,0), 2=(4,4), 3=(0,4) -> big outer face E0 (area 16)
    # 4=(2,2) -> strictly inside E0
    # 5=(2,5), 6=(3,5) -> triangle E1=(4,5,6) shares v4=(2,2) strictly inside E0
    # 7=(1,1), 8=(3,1) -> triangle E2=(4,7,8) shares v4=(2,2) with E1, overlaps E0!
    # 9=(2,0) -> ON BOUNDARY of E0 (y=0); E3=(9,10,11) and E4=(9,12,13) share v9 on boundary of E0
    # 14=(5,2), 15=(6,2), 16=(6,3) -> disjoint face
    nodes = [
        {"id": 0, "x": 0.0, "y": 0.0},
        {"id": 1, "x": 4.0, "y": 0.0},
        {"id": 2, "x": 4.0, "y": 4.0},
        {"id": 3, "x": 0.0, "y": 4.0},
        {"id": 4, "x": 2.0, "y": 2.0},
        {"id": 5, "x": 1.5, "y": 5.0},
        {"id": 6, "x": 2.5, "y": 5.0},
        {"id": 7, "x": 1.0, "y": 1.0},
        {"id": 8, "x": 3.0, "y": 1.0},
        {"id": 9, "x": 2.0, "y": 0.0},
        {"id": 10, "x": 1.5, "y": -1.5},
        {"id": 11, "x": 2.5, "y": -1.5},
        {"id": 12, "x": 1.8, "y": -2.0},
        {"id": 13, "x": 2.2, "y": -2.0},
        {"id": 14, "x": 5.0, "y": 2.0},
        {"id": 15, "x": 6.0, "y": 2.0},
        {"id": 16, "x": 6.0, "y": 3.0},
    ]
    hyperedges = [
        {"id": 0, "nodes": [0, 1, 2, 3]},   # big square [0,4]^2
        {"id": 1, "nodes": [4, 5, 6]},      # overlaps E0 (triangle partially inside E0)
        {"id": 2, "nodes": [4, 7]},         # 2-edge (no area overlap) sharing v4!
        {"id": 3, "nodes": [9, 10, 11]},    # touches boundary of E0 at v9=(2,0)
        {"id": 4, "nodes": [9, 12, 13]},    # touches boundary of E0 at v9=(2,0)
        {"id": 5, "nodes": [14, 15, 16]},   # free disjoint face
    ]
    return {"nodes": nodes, "hyperedges": hyperedges}


class CompactRevisionTests(unittest.TestCase):
    def test_adaptive_t0_avoids_overheating_on_original_and_respects_explicit(self):
        original_path = Path(__file__).resolve().parents[1] / "original.json"
        data = json.loads(original_path.read_text(encoding="utf-8"))
        _, report = solver.solve(
            data, solver.Config(max_iterations=200, seed=0), backend="native",
        )
        t0 = report["stages"][0]["start_temperature"]
        # Old formula gave best_value / sqrt(383) ~ 520-555; adaptive T0 must stay well below 100.
        self.assertGreater(t0, 1.0)
        self.assertLess(t0, 100.0)

        _, py_rep = solver.solve(
            data, solver.Config(max_iterations=200, seed=0), backend="python",
        )
        self.assertAlmostEqual(t0, py_rep["stages"][0]["start_temperature"], places=9)

        # Explicit --initial-temperature and warm-start reheat ratio must match across backends.
        for backend in ("python", "native"):
            _, explicit = solver.solve(
                data,
                solver.Config(
                    max_iterations=40, warm_start_extra_layers=1,
                    initial_temperature=12.5, warm_start_reheat_ratio=0.4, seed=0,
                ),
                backend=backend,
            )
            self.assertAlmostEqual(explicit["stages"][0]["start_temperature"], 12.5)
            self.assertAlmostEqual(explicit["stages"][1]["start_temperature"], 5.0)

    def test_warm_start_budget_modes_and_delayed_compaction(self):
        data = make_penetration_fixture()
        for mode, expected in (
            ("even", [10, 10, 10]),
            ("frontloaded", [18, 6, 6]),
            ("per-stage", [30, 30, 30]),
        ):
            _, rep = solver.solve(
                data,
                solver.Config(
                    max_iterations=30, warm_start_extra_layers=2,
                    warm_start_budget_mode=mode, seed=1,
                ),
                backend="native",
            )
            self.assertEqual([s["iteration_budget"] for s in rep["stages"]], expected)

        _, extra_rep = solver.solve(
            data,
            solver.Config(
                max_iterations=30, warm_start_extra_layers=2,
                warm_start_extra_iterations=12, seed=1,
            ),
            backend="native",
        )
        self.assertEqual([s["iteration_budget"] for s in extra_rep["stages"]], [30, 12, 12])

        # Verify delayed compaction allows swap with an empty extra layer to succeed during SA.
        problem = prepare_problem(data)
        objective = solver.Objective(problem, solver.Config())
        layers = np.array([0, 1, 0, 0, 1, 0], dtype=np.int64)  # uses 0, 1; cap=3 has empty layer 2
        moved_into_spare = False
        rng = random.Random(3)
        for _ in range(40):
            cand = solver.propose(objective, layers, 3, "swap", rng, compact_result=False)
            if cand is not None and int(cand.max()) == 2:
                moved_into_spare = True
                break
        self.assertTrue(moved_into_spare)

    def test_penetration_precomputation_excludes_boundary_and_matches_strtree(self):
        data = make_penetration_fixture()
        problem = prepare_problem(data)
        objective = solver.Objective(problem, solver.Config(gamma=1.5))

        # Vertex 4=(2,2) is strictly inside E0; E0 is NOT in I(4)={1,2}, so N(4)={0}.
        self.assertEqual(objective.nonmember_faces.get(4), (0,))
        # Vertex 9=(2,0) lies ON BOUNDARY of E0; must NOT be included in N(9).
        self.assertNotIn(9, objective.nonmember_faces)

        # Case A: E1=0, E2=2 (pillar [0,2] for v4), E0=1 (inside [0,2]) -> P(z)=1.
        layers_pierced = np.array([1, 0, 2, 0, 1, 0], dtype=np.int64)
        self.assertEqual(objective.penetration_count(layers_pierced), 1)
        self.assertEqual(independent_penetration_count(data, layers_pierced), 1)

        # Case B: E1=1, E2=1 (zero-length pillar at 1), E0=1 -> no pillar, P(z)=0.
        layers_zero_pillar = np.array([1, 1, 1, 0, 2, 0], dtype=np.int64)
        self.assertEqual(objective.penetration_count(layers_zero_pillar), 0)
        self.assertEqual(independent_penetration_count(data, layers_zero_pillar), 0)

        # Case C: E1=1, E2=2 (pillar [1,2]), E0=0 (outside [1,2]) -> P(z)=0.
        layers_clear = np.array([0, 1, 2, 0, 1, 0], dtype=np.int64)
        self.assertEqual(objective.penetration_count(layers_clear), 0)
        self.assertEqual(independent_penetration_count(data, layers_clear), 0)

        # Verify coordinate_deltas and component_shift_deltas match full objective.value with gamma > 0.
        base_val = objective.value(layers_pierced)
        targets = np.arange(4, dtype=np.int64)
        for free_edge in (2, 5):
            deltas = objective.coordinate_deltas(layers_pierced, free_edge, targets)
            expected = []
            for t in targets:
                cand = layers_pierced.copy()
                cand[free_edge] = t
                expected.append(objective.value(cand) - base_val)
            np.testing.assert_allclose(deltas, expected)

    def test_gamma_penalizes_pillar_penetration_and_matches_native_python(self):
        data = make_penetration_fixture()
        overlaps = independent_strtree_overlaps(data)
        self.assertEqual(set(prepare_problem(data).overlaps), set(overlaps))

        for gamma in (0.0, 5.0):
            cfg = solver.Config(
                gamma=gamma, max_iterations=400, seed=7, z_align=True,
                warm_start_extra_layers=1,
            )
            out_n, rep_n = solver.solve(data, cfg, backend="native")
            out_p, rep_p = solver.solve(data, cfg, backend="python")
            self.assertEqual(out_n, out_p)
            self.assertEqual(rep_n["metrics"], rep_p["metrics"])
            levels = [e["layer"] for e in out_n["hyperedges"]]
            self.assertEqual(
                rep_n["metrics"]["pillar_penetration_count"],
                independent_penetration_count(data, levels),
            )
            self.assertTrue(all(levels[i] != levels[j] for i, j in overlaps))
        # High gamma=5.0 must achieve 0 penetration on this fixture.
        out_hi, rep_hi = solver.solve(
            data, solver.Config(gamma=5.0, max_iterations=400, seed=7), backend="native",
        )
        self.assertEqual(rep_hi["metrics"]["pillar_penetration_count"], 0)
        self.assertEqual(
            independent_penetration_count(data, [e["layer"] for e in out_hi["hyperedges"]]), 0,
        )

    def test_z_inversion_preserves_invariants_and_places_large_faces_lower(self):
        data = make_penetration_fixture()
        overlaps = independent_strtree_overlaps(data)
        problem = prepare_problem(data)
        objective = solver.Objective(problem, solver.Config(gamma=2.0))

        # Place big E0 (area 16) at highest layer 2, tiny E1, E2 at 0, 1.
        bad_layers = np.array([2, 0, 1, 0, 1, 2], dtype=np.int64)
        aligned, inverted = solver.align_layers_z(problem, bad_layers, face_areas=objective.face_areas)
        self.assertTrue(inverted)
        self.assertEqual(aligned.tolist(), [0, 2, 1, 2, 1, 0])
        # Second alignment must be idempotent.
        aligned2, inverted2 = solver.align_layers_z(problem, aligned, face_areas=objective.face_areas)
        self.assertFalse(inverted2)
        self.assertTrue(np.array_equal(aligned, aligned2))

        # Verify strict invariance of K, B, F_scaled, P(z), and 0 STRtree violations.
        m_before = objective.metrics(bad_layers)
        m_after = objective.metrics(aligned)
        self.assertEqual(m_before["used_layer_count"], m_after["used_layer_count"])
        self.assertEqual(m_before["pillar_length"], m_after["pillar_length"])
        self.assertAlmostEqual(m_before["l2_scaled_qp"], m_after["l2_scaled_qp"], places=10)
        self.assertEqual(m_before["pillar_penetration_count"], m_after["pillar_penetration_count"])
        self.assertTrue(all(aligned[i] != aligned[j] for i, j in overlaps))

        # Also check on original.json layout!
        original_path = Path(__file__).resolve().parents[1] / "original.json"
        orig_data = json.loads(original_path.read_text(encoding="utf-8"))
        orig_overlaps = independent_strtree_overlaps(orig_data)
        orig_prob = prepare_problem(orig_data)
        orig_obj = solver.Objective(orig_prob, solver.Config(gamma=0.5))
        out, rep = solver.solve(
            orig_data, solver.Config(max_iterations=300, gamma=0.5, seed=0, z_align=True),
            backend="native",
        )
        z = np.array([e["layer"] for e in out["hyperedges"]], dtype=np.int64)
        K = int(z.max()) + 1
        z_inv = (K - 1) - z
        m1 = orig_obj.metrics(z)
        m2 = orig_obj.metrics(z_inv)
        self.assertEqual(m1["used_layer_count"], m2["used_layer_count"])
        self.assertEqual(m1["pillar_length"], m2["pillar_length"])
        self.assertAlmostEqual(m1["l2_scaled_qp"], m2["l2_scaled_qp"], places=9)
        self.assertEqual(m1["pillar_penetration_count"], m2["pillar_penetration_count"])
        self.assertEqual(m1["pillar_penetration_count"], independent_penetration_count(orig_data, z))
        self.assertTrue(all(z[i] != z[j] for i, j in orig_overlaps))
        self.assertTrue(all(z_inv[i] != z_inv[j] for i, j in orig_overlaps))

    def test_free_component_block_shift_breaks_coordinate_lock_and_cli_flags(self):
        # Component of 3 mutually sharing free edges locked together at layer 0 while
        # connected to constrained edge at layer 1 -> single-coordinate move increases cost (+1),
        # while block shift aligns all 3 to layer 1 (-3)!
        data = {
            "nodes": [{"id": i, "x": float(i), "y": 0.0} for i in range(5)],
            "hyperedges": [
                {"id": 0, "nodes": [0, 1, 2]},      # constrained pair (0,1)
                {"id": 1, "nodes": [4]},
                {"id": 2, "nodes": [0, 1, 2, 3]},   # free component {2,3,4} sharing vertices
                {"id": 3, "nodes": [0, 1, 2, 3]},
                {"id": 4, "nodes": [0, 1, 2, 3]},
            ],
        }
        problem = prepare_problem(data, overlaps=[(0, 1)])
        for obj_name in solver.OBJECTIVES:
            for reg in (0.0, 0.125):
                cfg = solver.Config(objective=obj_name, reg=reg, gamma=0.0)
                obj = solver.Objective(problem, cfg)
                locked = np.array([1, 0, 0, 0, 0], dtype=np.int64)
                comp_rec = obj._component_records[0]
                comp_deltas = obj.component_shift_deltas(locked, comp_rec, np.arange(3), int(locked.sum()))
                for t in range(3):
                    cand = locked.copy()
                    cand[2:] = t
                    self.assertAlmostEqual(comp_deltas[t], obj.value(cand) - obj.value(locked))

        cfg = solver.Config(objective="pillar", reg=0.0, gamma=0.0)
        obj = solver.Objective(problem, cfg)
        locked = np.array([1, 0, 0, 0, 0], dtype=np.int64)
        deltas_single = obj.coordinate_deltas(locked, 2, np.arange(2))
        self.assertGreater(deltas_single[1], 0.0)  # single move cannot escape!
        refined, upd = solver.place_free_edges(obj, locked, 2)
        self.assertGreater(upd, 0)
        self.assertEqual(refined[2:].tolist(), [1, 1, 1])

        # CLI end-to-end check with new options
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            inp, out_p, rep_p = (folder / n for n in ("in.json", "out.json", "rep.json"))
            inp.write_text(json.dumps(make_penetration_fixture()), encoding="utf-8")
            argv = [
                str(inp), str(out_p), "--report", str(rep_p),
                "--gamma", "0.5", "--z-align",
                "--target-acceptance", "0.25", "--temperature-samples", "32",
                "--warm-start-extra-layers", "1", "--warm-start-budget-mode", "frontloaded",
                "--free-update-interval", "25", "--move-weights", "4", "4", "1", "1",
                "--max-iterations", "100", "--seed", "0",
            ]
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                rc = solver.main(argv)
            self.assertEqual(rc, 0)
            rep = json.loads(rep_p.read_text(encoding="utf-8"))
            self.assertEqual(rep["settings"]["gamma"], 0.5)
            self.assertEqual(rep["metrics"]["overlap_violation_count"], 0)

    def test_component_shift_deltas_with_gamma_and_single_edge_inputs(self):
        data = make_penetration_fixture()
        # Add another free edge sharing v4=(2,2) with E2 so {2, 6} form a 2-edge free component!
        data["hyperedges"].append({"id": 6, "nodes": [4, 7]})
        problem = prepare_problem(data)
        obj = solver.Objective(problem, solver.Config(gamma=2.0, reg=0.125))
        layers = np.array([1, 0, 2, 0, 1, 0, 2], dtype=np.int64)
        for rec in obj._component_records:
            deltas = obj.component_shift_deltas(layers, rec, np.arange(4), int(layers.sum()))
            for t in range(4):
                cand = layers.copy()
                cand[rec["comp"]] = t
                self.assertAlmostEqual(deltas[t], obj.value(cand) - obj.value(layers))

        # Verify n=1 edge case in both python and native backends
        single = {"nodes": [{"id": 0, "x": 0.0, "y": 0.0}], "hyperedges": [{"id": 0, "nodes": [0]}]}
        for backend in ("python", "native"):
            out, rep = solver.solve(single, solver.Config(max_iterations=20, gamma=1.0), backend=backend)
            self.assertEqual(rep["metrics"]["used_layer_count"], 1)
            self.assertEqual(rep["metrics"]["pillar_penetration_count"], 0)
            self.assertEqual([e["layer"] for e in out["hyperedges"]], [0])


if __name__ == "__main__":
    unittest.main()
