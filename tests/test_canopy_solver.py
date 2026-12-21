"""Unit tests for Phase 1B (Canopy-Free Omega_asym + SearchInputV4) and Phase 1C-Search (Guided SA)."""

from __future__ import annotations

from contextlib import redirect_stderr, redirect_stdout
import io
import json
import math
from pathlib import Path
import unittest
from tempfile import TemporaryDirectory

import numpy as np
from shapely.affinity import affine_transform
from shapely.geometry import Polygon

import solve_layers_compact as solver
from native.compact_search import DEFAULT_LIBRARY


AZIMUTHS_4DIR = (45.0, 135.0, 225.0, 315.0)


def rect(x0: float, y0: float, x1: float, y1: float) -> list[tuple[float, float]]:
    return [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]


def l_shape(x0: float, y0: float, size: float) -> list[tuple[float, float]]:
    """Non-convex simple polygon to verify exact Green's theorem area in C++."""
    s = size
    return [
        (x0, y0),
        (x0 + s, y0),
        (x0 + s, y0 + 0.4 * s),
        (x0 + 0.4 * s, y0 + 0.4 * s),
        (x0 + 0.4 * s, y0 + s),
        (x0, y0 + s),
    ]


def build_polygon_dataset(boundaries, *, extra_edges=()):
    """Build hypergraph JSON sharing identical XY vertices automatically."""
    coord_to_id: dict[tuple[float, float], int] = {}
    edges = []
    for idx, boundary in enumerate(boundaries):
        node_ids = [coord_to_id.setdefault((float(x), float(y)), len(coord_to_id)) for x, y in boundary]
        edges.append({"id": idx, "nodes": node_ids, "name": f"E{idx}"})
    for extra in extra_edges:
        node_ids = [coord_to_id.setdefault((float(x), float(y)), len(coord_to_id)) for x, y in extra]
        edges.append({"id": len(edges), "nodes": node_ids, "name": f"E{len(edges)}"})
    nodes = [{"id": nid, "x": x, "y": y} for (x, y), nid in coord_to_id.items()]
    return {"nodes": nodes, "hyperedges": edges}


def rich_canopy_fixture():
    """Fixture combining non-sharing pairs, sharing umbrella pairs, <0.05 pruned pairs,
    non-convex L-shape, hub pillars, active penetrations, and free edges."""
    # E0: giant canopy rectangle [0, 10] x [0, 10]
    # E1: small rectangle [3, 6] x [3, 6] strictly inside E0 (non-sharing -> c=1)
    # E2: small rectangle sharing corner (0, 0) with E0 -> sharing with large kappa > 0.05
    # E3: medium L-shape overlapping E0 and E1 (non-convex)
    # E4: near-equal size rectangle sharing vertex (10, 10) with E5 -> kappa < 0.05 (pruned)
    # E5: almost identical size rectangle sharing (10, 10) with E4
    # E6: triangle containing hub node (5, 5) strictly inside E0, creating pillar penetration with E7
    # E7: free binary edge sharing hub node (5, 5) with E6 (also hub pillar!)
    # E8: disjoint free triangle far away to test free components
    # E9: another free triangle sharing a vertex with E8 (multi-edge free component)
    e0 = rect(0.0, 0.0, 10.0, 10.0)
    e1 = rect(3.0, 3.0, 6.0, 6.0)
    e2 = rect(0.0, 0.0, 2.5, 2.5)
    e3 = l_shape(2.0, 1.5, 5.5)
    e4 = rect(10.0, 10.0, 14.0, 14.0)          # area = 16.0
    e5 = rect(10.0, 10.0, 10.0 - 3.96, 14.0)   # area = 15.84 -> kappa = 0.01 < 0.05
    e6 = [(5.0, 5.0), (5.0, 12.0), (8.0, 12.0)]
    e7 = [(18.0, 0.0), (20.0, 0.0), (19.0, 2.0)]
    e8 = [(20.0, 0.0), (22.0, 0.0), (21.0, 2.0)]
    e9 = [(5.0, 5.0), (5.5, 11.5), (9.0, 10.5)]  # constrained triangle sharing (5,5) with E6 & overlapping E0,E1,E5,E6
    return build_polygon_dataset([e0, e1, e2, e3, e4, e5, e6, e7, e8, e9])


def independent_canopy_energy(
    data: dict,
    layers,
    *,
    mu: float = 0.5,
    eta: float = 0.0,
    kappa_min: float = 0.05,
) -> float:
    """Direct 4-azimuth Shapely reference computation of Omega_asym (no 2-axis folding)."""
    layers_arr = np.asarray(layers, dtype=np.int64)
    faces = solver._extract_normalized_faces(data)
    if len(faces) < 2:
        return 0.0
    pitch = math.radians(solver.PROJ_ELEVATION)
    sin_p = math.sin(pitch)
    z_step = math.cos(pitch) / 100.0

    # Pre-project for all 4 azimuths directly.
    proj_by_az = {}
    for az in AZIMUTHS_4DIR:
        yaw = math.radians(az)
        a, b = -math.sin(yaw), math.cos(yaw)
        d, e = -math.cos(yaw) * sin_p, -math.sin(yaw) * sin_p
        proj_by_az[az] = {
            eid: affine_transform(poly, [a, b, d, e, 0.0, float(layers_arr[eid]) * z_step])
            for eid, poly in faces
        }

    norm_area = {eid: float(poly.area) for eid, poly in faces}
    proj_area = {eid: norm_area[eid] * sin_p for eid in norm_area}
    memberships = [set(edge["nodes"]) for edge in data["hyperedges"]]

    total = 0.0
    eids = [eid for eid, _ in faces]
    for i_idx in range(len(eids)):
        u = eids[i_idx]
        for j_idx in range(len(eids)):
            if i_idx == j_idx:
                continue
            v = eids[j_idx]
            if layers_arr[u] <= layers_arr[v]:
                continue
            shared = len(memberships[u] & memberships[v]) > 0
            if not shared:
                coeff = 1.0
            else:
                if mu <= 0.0:
                    continue
                k_uv = max(0.0, 1.0 - norm_area[v] / norm_area[u])
                k_vu = max(0.0, 1.0 - norm_area[u] / norm_area[v])
                if max(k_uv, k_vu) < kappa_min or k_uv <= 0.0:
                    continue
                coeff = mu * k_uv

            area_sum = 0.0
            for az in AZIMUTHS_4DIR:
                inter = proj_by_az[az][u].intersection(proj_by_az[az][v])
                ia = float(inter.area)
                if ia > solver.PROJ_AREA_EPS:
                    area_sum += ia
            bar_i = 0.25 * area_sum
            if bar_i <= 0.0:
                continue
            rho = bar_i / proj_area[v]
            psi = rho + eta * (rho * rho)
            total += coeff * psi
    return total


class CanopySolverTests(unittest.TestCase):
    def test_two_axis_180_symmetry_and_jacobian_full_cover(self):
        # Giant canopy E0 strictly covering small square E1 (non-sharing) -> rho == 1.0 at small dz.
        data = build_polygon_dataset([
            rect(-50.0, -50.0, 50.0, 50.0),
            rect(-1.0, -1.0, 1.0, 1.0),
        ])
        faces = solver._extract_normalized_faces(data)
        pitch = math.radians(solver.PROJ_ELEVATION)
        sin_p = math.sin(pitch)
        z_step = math.cos(pitch) / 100.0

        # Verify I_{theta+180}(i, j, +dz) == I_{theta}(i, j, -dz) on non-convex asymmetric fixture.
        asym_data = rich_canopy_fixture()
        asym_faces = solver._extract_normalized_faces(asym_data)
        for theta in (45.0, 135.0):
            base_t, _ = solver._project_faces_for_azimuth(asym_faces, theta)
            base_opp, _ = solver._project_faces_for_azimuth(asym_faces, theta + 180.0)
            for dz in (1, 3):
                sh = dz * z_step
                p_t = affine_transform(base_t[0], [1, 0, 0, 1, 0.0, -sh])
                p_opp = affine_transform(base_opp[0], [1, 0, 0, 1, 0.0, sh])
                a_t = float(p_t.intersection(base_t[3]).area)
                a_opp = float(p_opp.intersection(base_opp[3]).area)
                self.assertAlmostEqual(a_t, a_opp, places=11)

        # Verify exact Jacobian normalization: full occlusion gives rho == 1.0 (not sin(35 deg) ~ 0.574).
        problem = solver.prepare_problem(data)
        cfg = solver.Config(canopy_weight=1.0, canopy_mu=0.5, canopy_eta=0.0)
        obj = solver.Objective(problem, cfg, canopy_cap=3, native_library=None)
        # E0 on top (layer 1), E1 below (layer 0): complete cover -> rho == 1.0.
        e0_above = np.array([1, 0], dtype=np.int64)
        self.assertAlmostEqual(obj.canopy_raw_energy(e0_above), 1.0, places=9)
        # With eta=1.0: psi(1.0) = 1.0 + 1.0 * 1.0^2 = 2.0.
        obj_quad = solver.Objective(
            problem, solver.Config(canopy_weight=1.0, canopy_eta=1.0), canopy_cap=3, native_library=None,
        )
        self.assertAlmostEqual(obj_quad.canopy_raw_energy(e0_above), 2.0, places=9)
        # Flip E1 on top (layer 1), E0 below (layer 0): tiny face covers tiny fraction of giant face.
        e1_above = np.array([0, 1], dtype=np.int64)
        expected_small_over_large = (2.0 * 2.0) / (100.0 * 100.0)
        self.assertAlmostEqual(obj.canopy_raw_energy(e1_above), expected_small_over_large, places=9)
        self.assertGreater(obj.canopy_raw_energy(e0_above), 1000.0 * obj.canopy_raw_energy(e1_above))
        # Verify Jacobian area relation directly.
        self.assertAlmostEqual(obj.canopy_proj_areas[1], float(faces[1][1].area) * sin_p, places=12)

    def test_sharing_pair_asymmetry_and_kappa_pruning(self):
        # E0 (area 100) and E1 (area 4) share corner (0,0) -> kappa(0->1) = 0.96, kappa(1->0) = 0.0.
        data = build_polygon_dataset([
            rect(0.0, 0.0, 10.0, 10.0),
            rect(0.0, 0.0, 2.0, 2.0),
        ])
        problem = solver.prepare_problem(data)
        cfg = solver.Config(canopy_weight=1.0, canopy_mu=0.5, canopy_eta=0.0)
        obj = solver.Objective(problem, cfg, canopy_cap=3, native_library=None)
        # Large on top -> positive umbrella penalty.
        large_top = obj.canopy_raw_energy(np.array([1, 0], dtype=np.int64))
        # Small on top -> strictly zero penalty (pyramid order!).
        small_top = obj.canopy_raw_energy(np.array([0, 1], dtype=np.int64))
        self.assertGreater(large_top, 0.1)
        self.assertEqual(small_top, 0.0)
        self.assertAlmostEqual(
            large_top, independent_canopy_energy(data, [1, 0], mu=0.5, eta=0.0), places=9,
        )

        # Near-equal area sharing pair: area 100 vs area 97 -> kappa = 0.03 < 0.05 -> pruned!
        near_equal = build_polygon_dataset([
            rect(0.0, 0.0, 10.0, 10.0),
            rect(0.0, 0.0, 9.7, 10.0),
        ])
        prob_ne = solver.prepare_problem(near_equal)
        obj_ne = solver.Objective(prob_ne, cfg, canopy_cap=3, native_library=None)
        self.assertEqual(len(obj_ne.canopy_a), 0)
        self.assertEqual(obj_ne.canopy_raw_energy(np.array([1, 0], dtype=np.int64)), 0.0)

    def test_direct_python_4dir_matches_table_and_deltas_python_and_native(self):
        data = rich_canopy_fixture()
        problem = solver.prepare_problem(data)
        layers = np.array([4, 1, 0, 2, 3, 2, 0, 1, 2, 3], dtype=np.int64)
        cap = 6

        libraries = [None]
        if DEFAULT_LIBRARY.is_file() and solver._supports_v4_native(DEFAULT_LIBRARY):
            libraries.append(DEFAULT_LIBRARY)

        for lib in libraries:
            for mu in (0.0, 0.5, 1.0):
                for eta in (0.0, 1.0):
                    with self.subTest(native=lib is not None, mu=mu, eta=eta):
                        cfg = solver.Config(
                            alpha=0.25, gamma=0.5, canopy_weight=1.25,
                            canopy_mu=mu, canopy_eta=eta,
                        )
                        obj = solver.Objective(problem, cfg, canopy_cap=cap, native_library=lib)
                        expected_omega = independent_canopy_energy(data, layers, mu=mu, eta=eta)
                        actual_omega = obj.canopy_raw_energy(layers)
                        self.assertLess(abs(actual_omega - expected_omega), 1e-9)

                        # Verify free-edge coordinate_deltas match exact value differences.
                        targets = np.arange(cap, dtype=np.int64)
                        base_val = obj.value(layers)
                        for comp in obj.free_components:
                            for free_edge in comp:
                                deltas = obj.coordinate_deltas(layers, free_edge, targets)
                                for t in range(cap):
                                    cand = layers.copy()
                                    cand[free_edge] = t
                                    self.assertLess(abs(deltas[t] - (obj.value(cand) - base_val)), 1e-9)

                        # Verify multi-edge free-component shift deltas match exact value differences.
                        total_sum = int(layers.sum())
                        for rec in obj._component_records:
                            deltas = obj.component_shift_deltas(layers, rec, targets, total_sum)
                            for t in range(cap):
                                cand = layers.copy()
                                cand[rec["comp"]] = t
                                self.assertLess(abs(deltas[t] - (obj.value(cand) - base_val)), 1e-9)

    def test_native_v4_incremental_search_matches_direct_python_within_1e9(self):
        if not (DEFAULT_LIBRARY.is_file() and solver._supports_v4_native(DEFAULT_LIBRARY)):
            self.skipTest("Native library with compact_search_v4 is not built yet.")

        data = rich_canopy_fixture()
        for eta in (0.0, 1.0):
            for guided_prob in (0.0, 0.5):
                with self.subTest(eta=eta, guided_prob=guided_prob):
                    cfg = solver.Config(
                        alpha=0.25, gamma=0.5,
                        canopy_weight=1.0, canopy_mu=0.5, canopy_eta=eta,
                        guided_prob=guided_prob,
                        guided_refresh_accepts=16, guided_refresh_iters=32,
                        max_iterations=500, seed=7,
                        warm_start_extra_layers=1,
                    )
                    output, report = solver.solve(data, cfg, backend="native", native_library=DEFAULT_LIBRARY)
                    self.assertEqual(report["backend"], "native")
                    self.assertEqual(report["metrics"]["overlap_violation_count"], 0)
                    final_layers = np.array([e["layer"] for e in output["hyperedges"]], dtype=np.int64)
                    direct_omega = independent_canopy_energy(data, final_layers, mu=0.5, eta=eta)
                    self.assertLess(
                        abs(report["metrics"]["canopy_occlusion_energy"] - direct_omega), 1e-9,
                    )
                    self.assertFalse(report["z_inverted"])
                    # Verify convergence trajectory is recorded and monotonically non-increasing.
                    traj = report["stages"][0]["trajectory"]
                    self.assertGreaterEqual(len(traj), 1)
                    for prev, curr in zip(traj, traj[1:]):
                        self.assertLessEqual(curr["optimized_value"], prev["optimized_value"] + 1e-9)

    def test_asymmetric_z_align_suppressed_and_guarded(self):
        data = build_polygon_dataset([
            rect(0.0, 0.0, 10.0, 10.0),
            rect(3.0, 3.0, 6.0, 6.0),
        ])
        cfg_default = solver.Config(canopy_weight=1.0, max_iterations=100, seed=0)
        self.assertFalse(cfg_default.should_z_align(100))
        _, rep_default = solver.solve(data, cfg_default, backend="python")
        self.assertFalse(rep_default["z_inverted"])

        # Even when z_align=True is explicitly requested under asymmetric objective,
        # solve() must strictly guard objective value and never accept a worsening flip.
        cfg_forced = solver.Config(canopy_weight=1.0, z_align=True, max_iterations=100, seed=0)
        _, rep_forced = solver.solve(data, cfg_forced, backend="python")
        self.assertLessEqual(rep_forced["optimized_value"], rep_default["optimized_value"] + 1e-9)

    def test_guided_sa_three_operators_disable_flags_and_piercing_fallback(self):
        data = rich_canopy_fixture()
        backends = ["python"]
        if DEFAULT_LIBRARY.is_file() and solver._supports_v4_native(DEFAULT_LIBRARY):
            backends.append("native")

        # Initial layers specifically exposing canopy occlusion + wide hub + active constrained penetration:
        # E0=4 (giant on top), E1=1 (inside E0, strictly contains (5,5)), E2=0 (sharing inside E0),
        # E3=2 (L-shape), E4=3, E5=2, E6=0 & E9=3 -> constrained hub at (5,5) spans [0,3] with E1=1 piercing!
        init = [4, 1, 0, 2, 3, 2, 0, 1, 2, 3]

        for backend in backends:
            with self.subTest(backend=backend):
                # 1. All three operators active.
                cfg_all = solver.Config(
                    alpha=0.25, gamma=1.0, canopy_weight=1.0, canopy_mu=0.5,
                    guided_prob=0.60,
                    guided_refresh_accepts=8, guided_refresh_iters=20,
                    max_iterations=300, seed=11,
                )
                _, rep_all = solver.solve(data, cfg_all, initial_layers=init, backend=backend)
                self.assertEqual(rep_all["metrics"]["overlap_violation_count"], 0)
                gm = rep_all["stages"][0]["guided_moves"]
                self.assertGreater(gm["canopy_flip"]["attempted"], 0)
                self.assertGreater(gm["hub_squeeze"]["attempted"], 0)
                self.assertGreater(gm["piercing_escape"]["attempted"], 0)
                std_attempts = sum(m["attempted"] for m in rep_all["stages"][0]["moves"].values())
                gui_attempts = sum(m["attempted"] for m in gm.values())
                self.assertEqual(std_attempts + gui_attempts, rep_all["stages"][0]["iterations"])

                # 2. Individual operator disable flags.
                cfg_no_cf = solver.Config(
                    alpha=0.25, gamma=1.0, canopy_weight=1.0,
                    guided_prob=0.60, guided_canopy_flip=False,
                    max_iterations=120, seed=11,
                )
                _, rep_no_cf = solver.solve(data, cfg_no_cf, initial_layers=init, backend=backend)
                self.assertEqual(rep_no_cf["stages"][0]["guided_moves"]["canopy_flip"]["attempted"], 0)
                self.assertGreater(rep_no_cf["stages"][0]["guided_moves"]["hub_squeeze"]["attempted"], 0)

                cfg_no_hs = solver.Config(
                    alpha=0.25, gamma=1.0, canopy_weight=1.0,
                    guided_prob=0.60, guided_hub_squeeze=False,
                    max_iterations=120, seed=11,
                )
                _, rep_no_hs = solver.solve(data, cfg_no_hs, initial_layers=init, backend=backend)
                self.assertEqual(rep_no_hs["stages"][0]["guided_moves"]["hub_squeeze"]["attempted"], 0)

                cfg_no_pe = solver.Config(
                    alpha=0.25, gamma=1.0, canopy_weight=1.0,
                    guided_prob=0.60, guided_piercing_escape=False,
                    max_iterations=120, seed=11,
                )
                _, rep_no_pe = solver.solve(data, cfg_no_pe, initial_layers=init, backend=backend)
                self.assertEqual(rep_no_pe["stages"][0]["guided_moves"]["piercing_escape"]["attempted"], 0)

                # 3. Piercing-Escape fallback when P(z) == 0 (no non-member penetrations possible).
                no_pen_data = build_polygon_dataset([
                    rect(0.0, 0.0, 10.0, 10.0),
                    rect(3.0, 3.0, 6.0, 6.0),
                    rect(0.0, 0.0, 4.0, 4.0),
                ])
                cfg_fb = solver.Config(
                    alpha=0.25, gamma=1.0, canopy_weight=1.0,
                    guided_prob=0.70, max_iterations=150, seed=5,
                )
                _, rep_fb = solver.solve(no_pen_data, cfg_fb, backend=backend)
                self.assertEqual(rep_fb["metrics"]["overlap_violation_count"], 0)
                gm_fb = rep_fb["stages"][0]["guided_moves"]
                self.assertEqual(gm_fb["piercing_escape"]["attempted"], 0)
                self.assertGreater(
                    gm_fb["canopy_flip"]["attempted"] + gm_fb["hub_squeeze"]["attempted"], 0,
                )

    def test_external_initial_layers_validation_and_cli_integration(self):
        data = rich_canopy_fixture()
        valid_init = [4, 1, 0, 2, 3, 2, 0, 1, 2, 3]
        output, report = solver.solve(
            data,
            solver.Config(canopy_weight=1.0, guided_prob=0.5, max_iterations=60, seed=3),
            initial_layers=valid_init,
            backend="python",
        )
        self.assertEqual(report["initial_layers_source"], "external")
        self.assertIsNone(report["dsatur_upper_bound"])
        self.assertEqual(report["metrics"]["overlap_violation_count"], 0)
        self.assertEqual(len(output["hyperedges"]), len(data["hyperedges"]))

        # Overlapping polygons on same layer must be rejected.
        bad_init = [0] * len(data["hyperedges"])
        with self.assertRaises(ValueError):
            solver.solve(data, solver.Config(max_iterations=10), initial_layers=bad_init, backend="python")

        # Wrong length must be rejected.
        with self.assertRaises(ValueError):
            solver.solve(data, solver.Config(max_iterations=10), initial_layers=[0, 1], backend="python")

        # Verify CLI parsing and execution with canopy + guided SA + initial_layers file.
        with TemporaryDirectory() as tmpdir:
            folder = Path(tmpdir)
            src = folder / "in.json"
            init_p = folder / "init.json"
            out_p = folder / "out.json"
            rep_p = folder / "rep.json"
            src.write_text(json.dumps(data), encoding="utf-8")
            init_p.write_text(json.dumps(valid_init), encoding="utf-8")
            argv = [
                str(src), str(out_p), "--report", str(rep_p),
                "--backend", "python",
                "--canopy-weight", "1.0", "--canopy-mu", "0.5", "--canopy-eta", "1.0",
                "--guided-sa", "--no-guided-piercing-escape",
                "--initial-layers", str(init_p),
                "--max-iterations", "50", "--seed", "0",
            ]
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                rc = solver.main(argv)
            self.assertEqual(rc, 0)
            rep = json.loads(rep_p.read_text(encoding="utf-8"))
            self.assertEqual(rep["settings"]["canopy_weight"], 1.0)
            self.assertEqual(rep["settings"]["canopy_mu"], 0.5)
            self.assertEqual(rep["settings"]["canopy_eta"], 1.0)
            self.assertEqual(rep["settings"]["guided_prob"], 0.5)
            self.assertFalse(rep["settings"]["guided_piercing_escape"])
            self.assertEqual(rep["initial_layers_source"], "external")
            self.assertIn("canopy_occlusion_energy", rep["metrics"])

    def test_v2_and_v3_native_backward_compatibility(self):
        if not DEFAULT_LIBRARY.is_file():
            self.skipTest("Native library is not built yet.")
        data = rich_canopy_fixture()
        problem = solver.prepare_problem(data)
        cfg_v3 = solver.Config(gamma=0.5, proj_weight=0.5, proj_mode="4dir", max_iterations=80, seed=0)
        obj_v3 = solver.Objective(problem, cfg_v3, proj_cap=6, native_library=DEFAULT_LIBRARY)
        init = solver.initial_coloring(problem, "dsatur")
        import random
        import time

        if solver._supports_v2_native(DEFAULT_LIBRARY):
            cfg_v2 = solver.Config(gamma=0.5, max_iterations=80, seed=0)
            obj_v2 = solver.Objective(problem, cfg_v2)
            nv2 = solver.NativeSearchV2(obj_v2, solver.MOVES, DEFAULT_LIBRARY)
            best2, _, val2, _ = nv2.run(init, 6, 80, 0, random.Random(0), time.perf_counter(), None)
            self.assertLess(abs(val2 - obj_v2.value(best2)), 1e-9)

        if solver._supports_v3_native(DEFAULT_LIBRARY):
            nv3 = solver.NativeSearchV3(obj_v3, solver.MOVES, DEFAULT_LIBRARY)
            best3, _, val3, _ = nv3.run(init, 6, 80, 0, random.Random(0), time.perf_counter(), None)
            self.assertLess(abs(val3 - obj_v3.value(best3)), 1e-9)

    def test_objective_new_backward_compatibility(self):
        """Legacy callers using Objective.__new__(Objective) without canopy_* must keep working."""
        data = rich_canopy_fixture()
        cfg = solver.Config(alpha=0.25, gamma=0.5, proj_weight=0.0)
        problem = solver.prepare_problem(data, reg=cfg.reg)
        full_obj = solver.Objective(problem, cfg)
        legacy_obj = solver.Objective.__new__(solver.Objective)
        for attr, val in full_obj.__dict__.items():
            if attr.startswith("canopy_") or attr in ("edge_inv_proj_area", "_canopy_adj_slices"):
                continue
            if attr == "_component_records":
                legacy_recs = tuple(
                    {k: v for k, v in rec.items() if not k.startswith("canopy_")}
                    for rec in val
                )
                setattr(legacy_obj, attr, legacy_recs)
            else:
                setattr(legacy_obj, attr, val)
        self.assertNotIn("canopy_weight", legacy_obj.__dict__)
        layers = np.array([4, 1, 0, 2, 3, 2, 0, 1, 2, 3], dtype=np.int64)
        self.assertEqual(legacy_obj.canopy_penalty(layers), 0.0)
        self.assertEqual(legacy_obj.canopy_raw_energy(layers), 0.0)
        self.assertAlmostEqual(legacy_obj.value(layers), full_obj.value(layers), places=12)
        metrics = legacy_obj.metrics(layers)
        self.assertEqual(metrics["canopy_penalty"], 0.0)
        self.assertAlmostEqual(legacy_obj.reported_value(metrics), full_obj.value(layers), places=12)
        targets = np.arange(5, dtype=np.int64)
        for comp in legacy_obj.free_components:
            for free_edge in comp:
                np.testing.assert_allclose(
                    legacy_obj.coordinate_deltas(layers, free_edge, targets),
                    full_obj.coordinate_deltas(layers, free_edge, targets),
                )
        for lrec, frec in zip(legacy_obj._component_records, full_obj._component_records, strict=True):
            np.testing.assert_allclose(
                legacy_obj.component_shift_deltas(layers, lrec, targets, int(layers.sum())),
                full_obj.component_shift_deltas(layers, frec, targets, int(layers.sum())),
            )

    def test_clique_core_shell_interoperability(self):
        try:
            from experiments.clique_core_shell import (
                CliqueCoreShellConfig,
                clique_core_shell_layering,
                coerce_canopy_table,
            )
        except ImportError:
            self.skipTest("experiments/clique_core_shell.py not available.")

        data = rich_canopy_fixture()
        problem = solver.prepare_problem(data)
        cfg = solver.Config(alpha=0.25, gamma=0.5, canopy_weight=1.0, canopy_mu=0.5, canopy_eta=0.0,
                            guided_prob=0.5, max_iterations=100, seed=0)
        obj = solver.Objective(problem, cfg, canopy_cap=6, native_library=None)
        injected = coerce_canopy_table(obj, problem, mu=0.5, eta=0.0)
        self.assertEqual(injected.source, "injected")
        ccs_cfg = CliqueCoreShellConfig(alpha=0.25, gamma=0.5, lam=1.0, mu=0.5, eta=0.0)
        z0, stats = clique_core_shell_layering(problem, ccs_cfg, canopy_table=injected)
        self.assertEqual(len(z0), problem.n)
        self.assertLess(abs(obj.value(z0) - stats["initial_j_vis"]), 1e-9)
        _, report = solver.solve(data, cfg, initial_layers=z0, backend="python")
        self.assertEqual(report["initial_layers_source"], "external")
        self.assertEqual(report["metrics"]["overlap_violation_count"], 0)
        self.assertLessEqual(report["optimized_value"], stats["initial_j_vis"] + 1e-6)


if __name__ == "__main__":
    unittest.main()
