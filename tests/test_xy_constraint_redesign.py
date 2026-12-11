"""Independent unit & artifact verification tests for the XY constraint redesign spectrum.

Covers:
  - Level 0   (`L0_c2_fixed`): strict C2 bug fixes (min_interior_angle, convex_hull_deficit,
    both `covers` and `contains`, min_dist_floor, bounded displacement, Delta C = 0).
  - Level 0.5 (`L05_packed`): deterministic rigid-translation component packing
    (intra-component distance/angle drift < 1e-13, Delta C = 0, zero new containments).
  - Level 1   (`L1_mono_r{03,06,10}`): monotonic relaxation C2+
    (C_after <= C_before, zero new covers/contains, bounded displacement <= r_max * span_core,
    all polygons valid/simple, zero same-layer overlaps).
  - Level 2/3 (`L2_coopt_mu_*`, `L3_free_25d`): 2.5D-aware alternating XY-Z co-optimization
    (100% vertex/edge/membership preservation, all polygons valid/simple,
    independent STRtree same-layer area overlaps == 0).
"""

from __future__ import annotations

import copy
import json
import math
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.spatial import cKDTree
from shapely.geometry import Point, Polygon
from shapely.strtree import STRtree

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.tree_optimization_comparison_01.review_results import overlap_pairs
from experiments.visnotes_c2_repair_01.local_repair import (
    RepairConfig,
    face_hull_deficit,
    interior_min_angle_degrees,
    repair_local_shapes,
    simple_ring_non_crossing,
)
from experiments.visnotes_xy_constraint_study_01.coopt_25d_prototype import (
    CooptConfig,
    run_coopt_25d,
)
from experiments.visnotes_xy_constraint_study_01.local_repair_monotonic import (
    MonotonicRepairConfig,
    compute_span_stats,
    repair_monotonic_xy,
)
from experiments.visnotes_xy_constraint_study_01.pack_components import (
    hypergraph_connected_components,
    pack_components,
    resolve_benchmark_input,
)
from solve_polygon_layout import signed_area

AREA_EPS = 1e-9
LEVELS_ROOT = REPO_ROOT / "results" / "experiments" / "visnotes_xy_constraint_study_01" / "levels"
BENCHMARK_DATASETS = (
    "cleaned_masuta_separated",
    "marseille_fixed",
    "dblp_tvcg",
    "dblp_tpami_2020",
)


def _indep_polygons_and_validity(data: dict) -> tuple[list[tuple[int, int, set[int], Polygon]], list[int]]:
    """Independently construct Shapely polygons and collect any invalid/degenerate face IDs."""
    xy = {n["id"]: (float(n["x"]), float(n["y"])) for n in data["nodes"]}
    invalid_ids: list[int] = []
    polys: list[tuple[int, int, set[int], Polygon]] = []
    for ei, edge in enumerate(data["hyperedges"]):
        uniq = list(dict.fromkeys(edge["nodes"]))
        if len(uniq) < 3:
            continue
        pts = [xy[u] for u in uniq]
        poly = Polygon(pts)
        if not poly.is_valid or poly.is_empty or poly.area <= AREA_EPS:
            invalid_ids.append(edge["id"])
        else:
            polys.append((ei, int(edge.get("layer", 0)), set(uniq), poly))
    return polys, invalid_ids


def _indep_same_layer_overlap_count(layout: dict) -> int:
    """Independently check same-layer polygon area overlaps (> 1e-9) via Shapely STRtree."""
    polys, _ = _indep_polygons_and_validity(layout)
    by_layer: dict[int, list[tuple[int, Polygon]]] = {}
    for ei, layer, _, poly in polys:
        by_layer.setdefault(layer, []).append((ei, poly))
    violations = 0
    for layer_items in by_layer.values():
        if len(layer_items) < 2:
            continue
        geoms = [p for _, p in layer_items]
        tree = STRtree(geoms)
        for i, j in tree.query(geoms, predicate="intersects").T:
            ii, jj = int(i), int(j)
            if ii >= jj:
                continue
            inter = geoms[ii].intersection(geoms[jj])
            if inter.area > AREA_EPS:
                violations += 1
    return violations


def _indep_containment_sets(data: dict) -> tuple[set[tuple[int, int]], set[tuple[int, int]]]:
    """Independently compute non-member (edge_idx, node_id) pairs for `covers` and `contains`."""
    nodes = data["nodes"]
    xy = {n["id"]: (float(n["x"]), float(n["y"])) for n in nodes}
    node_ids = [n["id"] for n in nodes]
    pts = [Point(xy[u]) for u in node_ids]
    polys = []
    e_indices = []
    members = []
    for ei, edge in enumerate(data["hyperedges"]):
        uniq = list(dict.fromkeys(edge["nodes"]))
        if len(uniq) < 3:
            continue
        g = Polygon([xy[u] for u in uniq])
        if not g.is_valid:
            g = g.buffer(0)
        if not g.is_empty:
            polys.append(g)
            e_indices.append(ei)
            members.append(set(uniq))
    if not polys or not pts:
        return set(), set()
    tree = STRtree(pts)
    cov: set[tuple[int, int]] = set()
    con: set[tuple[int, int]] = set()
    for pi, ni in tree.query(polys, predicate="covers").T:
        nid = node_ids[int(ni)]
        if nid not in members[int(pi)]:
            cov.add((e_indices[int(pi)], nid))
    for pi, ni in tree.query(polys, predicate="contains").T:
        nid = node_ids[int(ni)]
        if nid not in members[int(pi)]:
            con.add((e_indices[int(pi)], nid))
    return cov, con


def _indep_membership_preserved(before: dict, after: dict, *, allow_order_change: bool = False) -> None:
    """Assert 100% preservation of vertex IDs, edge IDs, finite XY, and hyperedge membership."""
    b_nodes = [n["id"] for n in before["nodes"]]
    a_nodes = [n["id"] for n in after["nodes"]]
    assert b_nodes == a_nodes, "Vertex ID list mismatch"
    for n in after["nodes"]:
        assert math.isfinite(float(n["x"])) and math.isfinite(float(n["y"])), f"Non-finite coordinate on node {n['id']}"
    assert len(before["hyperedges"]) == len(after["hyperedges"]), "Hyperedge count mismatch"
    for eb, ea in zip(before["hyperedges"], after["hyperedges"]):
        assert eb["id"] == ea["id"], f"Hyperedge ID mismatch: {eb['id']} vs {ea['id']}"
        if allow_order_change:
            assert set(eb["nodes"]) == set(ea["nodes"]), f"Membership set changed on edge {eb['id']}"
            assert len(list(dict.fromkeys(eb["nodes"]))) == len(list(dict.fromkeys(ea["nodes"])))
        else:
            assert eb["nodes"] == ea["nodes"], f"Boundary sequence changed on edge {eb['id']}"


def _indep_interior_angles(pts: np.ndarray) -> np.ndarray:
    ring = pts[::-1] if signed_area(pts) < 0 else pts
    v_prev = np.roll(ring, 1, axis=0) - ring
    v_next = np.roll(ring, -1, axis=0) - ring
    ang_prev = np.arctan2(v_prev[:, 1], v_prev[:, 0])
    ang_next = np.arctan2(v_next[:, 1], v_next[:, 0])
    interior = np.mod(ang_prev - ang_next, 2.0 * math.pi)
    interior = np.where(interior <= 1e-12, 2.0 * math.pi, interior)
    return np.degrees(interior)


def _make_synthetic_dense_hypergraph() -> dict:
    """Small synthetic hypergraph with skewed faces, 0-shared overlap, non-member containment, and distant outlier."""
    return {
        "nodes": [
            # Skewed concave-ish quad E0
            {"id": 0, "x": 0.0, "y": 0.0},
            {"id": 1, "x": 4.0, "y": 0.0},
            {"id": 2, "x": 1.6, "y": 0.45},
            {"id": 3, "x": 0.2, "y": 2.2},
            # 0-shared overlapping triangle E1 (overlaps E0 slightly)
            {"id": 4, "x": 2.5, "y": -0.3},
            {"id": 5, "x": 4.6, "y": 0.4},
            {"id": 6, "x": 3.4, "y": 1.8},
            # Shared triangle E2 sharing vertex 3 with E0
            {"id": 7, "x": -1.5, "y": 2.4},
            {"id": 8, "x": 0.3, "y": 3.8},
            # Non-member vertex sitting strictly inside E0
            {"id": 9, "x": 0.8, "y": 0.6},
            # Non-member vertex sitting right on E0 boundary (adversarial covers vs contains test)
            {"id": 10, "x": 2.0, "y": 0.0},
            # Binary edge linking non-members 9 and 10 to main component
            # Distant disconnected triangle component (for L0.5 packing)
            {"id": 11, "x": 20.0, "y": 15.0},
            {"id": 12, "x": 22.0, "y": 15.0},
            {"id": 13, "x": 21.0, "y": 16.8},
            # Distant isolated binary outlier
            {"id": 14, "x": -18.0, "y": -14.0},
            {"id": 15, "x": -16.5, "y": -13.5},
        ],
        "hyperedges": [
            {"id": 0, "nodes": [0, 1, 2, 3]},
            {"id": 1, "nodes": [4, 5, 6]},
            {"id": 2, "nodes": [3, 7, 8]},
            {"id": 3, "nodes": [9, 10]},
            {"id": 4, "nodes": [11, 12, 13]},
            {"id": 5, "nodes": [14, 15]},
        ],
    }


class TestXYConstraintRedesign(unittest.TestCase):
    # ------------------------------------------------------------------
    # 1. Level 0: Strict C2 Bug Fixes
    # ------------------------------------------------------------------
    def test_l0_c2_fixed_invariants_and_bounded_displacement(self) -> None:
        raw = _make_synthetic_dense_hypergraph()
        cfg = RepairConfig(
            max_sweeps=6,
            time_budget=5.0,
            shape_tolerance=0.0,
            legacy_reg_only=False,
            max_displacement_frac=0.05,
        )
        repaired, report = repair_local_shapes(raw, cfg)
        _indep_membership_preserved(raw, repaired, allow_order_change=False)

        # Delta C == 0
        ov_b = set(overlap_pairs(raw["nodes"], [e["nodes"] for e in raw["hyperedges"]]))
        ov_a = set(overlap_pairs(repaired["nodes"], [e["nodes"] for e in repaired["hyperedges"]]))
        self.assertEqual(ov_b, ov_a, "L0 C2 must keep overlap graph C strictly invariant")

        # Both covers AND contains have 0 newly added non-member containments
        cov_b, con_b = _indep_containment_sets(raw)
        cov_a, con_a = _indep_containment_sets(repaired)
        self.assertEqual(len(cov_a - cov_b), 0, "L0 C2 must add 0 new covers containments")
        self.assertEqual(len(con_a - con_b), 0, "L0 C2 must add 0 new strict contains containments")

        # Zero min_interior_angle & convex_hull_deficit regressions on every face
        xy_b = {n["id"]: np.array([n["x"], n["y"]], dtype=float) for n in raw["nodes"]}
        xy_a = {n["id"]: np.array([n["x"], n["y"]], dtype=float) for n in repaired["nodes"]}
        for edge in raw["hyperedges"]:
            uniq = list(dict.fromkeys(edge["nodes"]))
            if len(uniq) < 3:
                continue
            pts_b = np.stack([xy_b[u] for u in uniq])
            pts_a = np.stack([xy_a[u] for u in uniq])
            self.assertTrue(simple_ring_non_crossing(pts_a))
            self.assertGreaterEqual(interior_min_angle_degrees(pts_a), interior_min_angle_degrees(pts_b) - 1e-9)
            self.assertLessEqual(face_hull_deficit(pts_a), face_hull_deficit(pts_b) + 1e-9)

        # Displacement bound & min_dist_floor
        arr_b = np.array([[n["x"], n["y"]] for n in raw["nodes"]], dtype=float)
        arr_a = np.array([[n["x"], n["y"]] for n in repaired["nodes"]], dtype=float)
        span = float(max(np.ptp(arr_b[:, 0]), np.ptp(arr_b[:, 1])))
        disps = np.linalg.norm(arr_a - arr_b, axis=1)
        self.assertLessEqual(float(disps.max()) / span, 0.05 + 1e-9)

        d_min_0 = float(cKDTree(arr_b).query(arr_b, k=2)[0][:, 1].min())
        floor = max(1e-3 * span, 0.25 * d_min_0)
        moved = np.flatnonzero(disps > 1e-12)
        if len(moved) > 0:
            nn_a = cKDTree(arr_a).query(arr_a, k=2)[0][:, 1]
            self.assertGreaterEqual(float(nn_a[moved].min()), floor - 1e-9)

        # Displacement stats & kNN recorded in report
        self.assertIn("displacement_metrics", report)
        self.assertIn("knn_preservation_k5", report["displacement_metrics"])
        self.assertIn("knn_preservation_k10", report["displacement_metrics"])

        # Backward-compatible legacy_reg_only mode still runs cleanly
        repaired_legacy, _ = repair_local_shapes(raw, RepairConfig(max_sweeps=3, time_budget=3.0, legacy_reg_only=True))
        _indep_membership_preserved(raw, repaired_legacy, allow_order_change=False)

    # ------------------------------------------------------------------
    # 2. Level 0.5: Deterministic Rigid Component Packing
    # ------------------------------------------------------------------
    def test_l05_rigid_packing_exact_invariance(self) -> None:
        raw = _make_synthetic_dense_hypergraph()
        packed, info = pack_components(raw)
        _indep_membership_preserved(raw, packed, allow_order_change=False)

        self.assertTrue(info["packed"])
        self.assertLess(info["xy_span_after"], info["xy_span_before"])

        # Independent component distance & interior-angle invariance (< 1e-13)
        comps = hypergraph_connected_components(raw)
        xy_b = {n["id"]: np.array([n["x"], n["y"]], dtype=float) for n in raw["nodes"]}
        xy_a = {n["id"]: np.array([n["x"], n["y"]], dtype=float) for n in packed["nodes"]}
        for comp in comps:
            if len(comp) >= 2:
                cb = np.stack([xy_b[u] for u in comp])
                ca = np.stack([xy_a[u] for u in comp])
                db = np.linalg.norm(cb[:, None, :] - cb[None, :, :], axis=2)
                da = np.linalg.norm(ca[:, None, :] - ca[None, :, :], axis=2)
                self.assertLess(float(np.max(np.abs(db - da))), 1e-13)

        for edge in raw["hyperedges"]:
            uniq = list(dict.fromkeys(edge["nodes"]))
            if len(uniq) < 3:
                continue
            ab = _indep_interior_angles(np.stack([xy_b[u] for u in uniq]))
            aa = _indep_interior_angles(np.stack([xy_a[u] for u in uniq]))
            self.assertLess(float(np.max(np.abs(ab - aa))), 1e-13)

        # Exact overlap graph C invariance and 0 new covers/contains
        ov_b = set(overlap_pairs(raw["nodes"], [e["nodes"] for e in raw["hyperedges"]]))
        ov_a = set(overlap_pairs(packed["nodes"], [e["nodes"] for e in packed["hyperedges"]]))
        self.assertEqual(ov_b, ov_a)
        cov_b, con_b = _indep_containment_sets(raw)
        cov_a, con_a = _indep_containment_sets(packed)
        self.assertEqual(len(cov_a - cov_b), 0)
        self.assertEqual(len(con_a - con_b), 0)

        # Single-component graph stays exact identity
        single = {
            "nodes": copy.deepcopy(raw["nodes"][:4]),
            "hyperedges": [{"id": 0, "nodes": [0, 1, 2, 3]}],
        }
        packed_single, info_single = pack_components(single)
        self.assertFalse(info_single["packed"])
        self.assertEqual(single["nodes"], packed_single["nodes"])

    # ------------------------------------------------------------------
    # 3. Level 1: Monotonic Relaxation C2+
    # ------------------------------------------------------------------
    def test_l1_monotonic_c2_plus_invariants(self) -> None:
        raw, _ = pack_components(_make_synthetic_dense_hypergraph())
        r_max = 0.08
        cfg = MonotonicRepairConfig(r_max=r_max, max_sweeps=10, time_budget=5.0)
        repaired, report = repair_monotonic_xy(raw, cfg)
        _indep_membership_preserved(raw, repaired, allow_order_change=True)

        # C_after <= C_before (0 newly added overlaps)
        ov_b = set(overlap_pairs(raw["nodes"], [e["nodes"] for e in raw["hyperedges"]]))
        ov_a = set(overlap_pairs(repaired["nodes"], [e["nodes"] for e in repaired["hyperedges"]]))
        self.assertEqual(len(ov_a - ov_b), 0, f"L1 introduced new overlaps: {ov_a - ov_b}")

        # Zero newly added covers & contains
        cov_b, con_b = _indep_containment_sets(raw)
        cov_a, con_a = _indep_containment_sets(repaired)
        self.assertEqual(len(cov_a - cov_b), 0, "L1 must add 0 new covers containments")
        self.assertEqual(len(con_a - con_b), 0, "L1 must add 0 new strict contains containments")

        # Bounded displacement <= r_max * span_core
        arr_b = np.array([[n["x"], n["y"]] for n in raw["nodes"]], dtype=float)
        arr_a = np.array([[n["x"], n["y"]] for n in repaired["nodes"]], dtype=float)
        span_core = compute_span_stats(arr_b)["core_span_q5_95"]
        max_disp = float(np.linalg.norm(arr_a - arr_b, axis=1).max())
        self.assertLessEqual(max_disp, r_max * span_core + 1e-7)

        # All polygons valid & simple
        _, invalid_ids = _indep_polygons_and_validity(repaired)
        self.assertEqual(invalid_ids, [])
        self.assertTrue(report["verification"]["passed"])

    # ------------------------------------------------------------------
    # 4. Level 2 & Level 3: 2.5D-Aware Alternating XY-Z Co-Optimization
    # ------------------------------------------------------------------
    def test_l2_and_l3_coopt_25d_invariants(self) -> None:
        raw = _make_synthetic_dense_hypergraph()
        packed, _ = pack_components(raw)
        for level_id, mu, free_init in (
            ("L2_test_mid", 2.8, False),
            ("L3_test_free", 0.0, True),
        ):
            cfg = CooptConfig(
                level_id=level_id,
                mu=mu,
                free_init=free_init,
                outer_cycles=2,
                inner_steps=20,
                inter_z_budget=0.4,
                inter_z_iters=500,
                final_z_budget=0.8,
                final_z_iters=1500,
                seed=0,
            )
            layout, report = run_coopt_25d(packed, raw, cfg)
            _indep_membership_preserved(raw, layout, allow_order_change=True)
            _, invalid_ids = _indep_polygons_and_validity(layout)
            self.assertEqual(invalid_ids, [], f"{level_id} produced invalid faces: {invalid_ids}")
            same_layer_viols = _indep_same_layer_overlap_count(layout)
            self.assertEqual(same_layer_viols, 0, f"{level_id} produced {same_layer_viols} same-layer overlaps")
            self.assertIn("metrics_3d", report)

    # ------------------------------------------------------------------
    # 5. Saved Benchmark Artifacts Audit (L0, L0.5, L1, L2, L3)
    # ------------------------------------------------------------------
    def test_saved_level_artifacts_independent_invariants(self) -> None:
        """Independently audit all generated layouts under results/experiments/visnotes_xy_constraint_study_01/levels/."""
        if not LEVELS_ROOT.is_dir():
            self.skipTest("Spectrum levels output directory not yet generated")

        checked_count = 0
        for ds in BENCHMARK_DATASETS:
            _, raw_in = resolve_benchmark_input(ds)
            l05_in_path = LEVELS_ROOT / ds / "L05_packed" / "input_packed.json"
            l05_in = json.loads(l05_in_path.read_text(encoding="utf-8")) if l05_in_path.is_file() else raw_in

            # L0_c2_fixed
            l0_path = LEVELS_ROOT / ds / "L0_c2_fixed" / "layout.json"
            if l0_path.is_file():
                layout = json.loads(l0_path.read_text(encoding="utf-8"))
                _indep_membership_preserved(raw_in, layout, allow_order_change=False)
                _, invalid = _indep_polygons_and_validity(layout)
                self.assertEqual(invalid, [], f"{ds}/L0_c2_fixed invalid faces: {invalid}")
                self.assertEqual(_indep_same_layer_overlap_count(layout), 0, f"{ds}/L0_c2_fixed same-layer overlaps")
                ov_b = set(overlap_pairs(raw_in["nodes"], [e["nodes"] for e in raw_in["hyperedges"]]))
                ov_a = set(overlap_pairs(layout["nodes"], [e["nodes"] for e in layout["hyperedges"]]))
                self.assertEqual(ov_b, ov_a, f"{ds}/L0_c2_fixed altered overlap graph C")
                cov_b, con_b = _indep_containment_sets(raw_in)
                cov_a, con_a = _indep_containment_sets(layout)
                self.assertEqual(len(cov_a - cov_b), 0, f"{ds}/L0_c2_fixed added covers")
                self.assertEqual(len(con_a - con_b), 0, f"{ds}/L0_c2_fixed added contains")
                checked_count += 1

            # L05_packed
            l05_path = LEVELS_ROOT / ds / "L05_packed" / "layout.json"
            if l05_path.is_file():
                layout = json.loads(l05_path.read_text(encoding="utf-8"))
                _indep_membership_preserved(raw_in, layout, allow_order_change=False)
                self.assertEqual(_indep_same_layer_overlap_count(layout), 0, f"{ds}/L05_packed same-layer overlaps")
                ov_b = set(overlap_pairs(raw_in["nodes"], [e["nodes"] for e in raw_in["hyperedges"]]))
                ov_a = set(overlap_pairs(layout["nodes"], [e["nodes"] for e in layout["hyperedges"]]))
                self.assertEqual(ov_b, ov_a, f"{ds}/L05_packed altered overlap graph C")
                checked_count += 1

            # L1_mono_r{03,06,10}
            ov_l05 = set(overlap_pairs(l05_in["nodes"], [e["nodes"] for e in l05_in["hyperedges"]]))
            cov_l05, con_l05 = _indep_containment_sets(l05_in)
            arr_l05 = np.array([[n["x"], n["y"]] for n in l05_in["nodes"]], dtype=float)
            span_core = compute_span_stats(arr_l05)["core_span_q5_95"]
            for tag, r_val in (("r03", 0.03), ("r06", 0.06), ("r10", 0.10)):
                p = LEVELS_ROOT / ds / f"L1_mono_{tag}" / "layout.json"
                if not p.is_file():
                    continue
                layout = json.loads(p.read_text(encoding="utf-8"))
                _indep_membership_preserved(l05_in, layout, allow_order_change=True)
                _, invalid = _indep_polygons_and_validity(layout)
                self.assertEqual(invalid, [], f"{ds}/L1_mono_{tag} invalid faces: {invalid}")
                self.assertEqual(_indep_same_layer_overlap_count(layout), 0, f"{ds}/L1_mono_{tag} same-layer overlaps")
                ov_a = set(overlap_pairs(layout["nodes"], [e["nodes"] for e in layout["hyperedges"]]))
                self.assertEqual(len(ov_a - ov_l05), 0, f"{ds}/L1_mono_{tag} added new overlaps")
                cov_a, con_a = _indep_containment_sets(layout)
                self.assertEqual(len(cov_a - cov_l05), 0, f"{ds}/L1_mono_{tag} added covers")
                self.assertEqual(len(con_a - con_l05), 0, f"{ds}/L1_mono_{tag} added contains")
                arr_a = np.array([[n["x"], n["y"]] for n in layout["nodes"]], dtype=float)
                max_disp = float(np.linalg.norm(arr_a - arr_l05, axis=1).max())
                self.assertLessEqual(max_disp, r_val * span_core + 1e-6, f"{ds}/L1_mono_{tag} exceeded r_max")
                checked_count += 1

            # L2 / L3 co-optimization
            for lvl in ("L2_coopt_mu_high", "L2_coopt_mu_mid", "L2_coopt_mu_low", "L3_free_25d"):
                p = LEVELS_ROOT / ds / lvl / "layout.json"
                if not p.is_file():
                    continue
                layout = json.loads(p.read_text(encoding="utf-8"))
                _indep_membership_preserved(raw_in, layout, allow_order_change=True)
                _, invalid = _indep_polygons_and_validity(layout)
                self.assertEqual(invalid, [], f"{ds}/{lvl} invalid faces: {invalid}")
                self.assertEqual(_indep_same_layer_overlap_count(layout), 0, f"{ds}/{lvl} same-layer overlaps")
                checked_count += 1

        self.assertEqual(checked_count, 36, f"Expected all 36 saved level artifacts (4 datasets x 9 levels), audited {checked_count}")


if __name__ == "__main__":
    unittest.main()
