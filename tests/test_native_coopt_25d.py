#!/usr/bin/env python3
"""Unit tests and benchmarks for the Phase-2 C++17 native coopt_25d kernel."""

from __future__ import annotations

from collections import Counter
import json
from pathlib import Path
import sys
import time
import unittest
from unittest.mock import patch

import numpy as np
from shapely.geometry import Polygon

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.free_xy_coopt_01.coopt_v2 import (
    CooptV2Config,
    _build_flat_face_arrays,
    _compute_node_z_spans,
    _eval_total_xy_energy_and_grad,
    _refresh_active_constraints_v2,
    simple_ring_non_crossing,
)
from native.build import default_output_path
from native.coopt_25d import (
    COOPT_ABI_VERSION,
    _pack_faces_from_data,
    build_coopt_library,
    build_projection_tables_native,
    dsatur_coloring_native,
    eval_xy_native,
    extract_overlaps_fast,
    is_native_available,
    load_coopt_library,
    optimize_xy_coopt_25d,
    point_in_faces_native,
)
from solve_polygon_layout import PolygonProblem


def _make_rich_test_problem():
    """Synthetic problem exercising 0-shared, same-layer shared, diff-layer shared,
    concave hull deficit, FI+P with Z pillar boost, 2-vertex edges, and 4-dir projection.
    """
    nodes = [
        # Face 0 (concave pentagon, layer 0)
        {"id": 0, "x": 0.0, "y": 0.0},
        {"id": 1, "x": 2.0, "y": 0.2},
        {"id": 2, "x": 1.0, "y": 0.7},
        {"id": 3, "x": 1.6, "y": 2.0},
        {"id": 4, "x": -0.2, "y": 1.5},
        # Face 1 (0-shared square overlapping Face 0, layer 1)
        {"id": 5, "x": 0.7, "y": 0.5},
        {"id": 6, "x": 2.4, "y": 0.5},
        {"id": 7, "x": 2.4, "y": 2.1},
        {"id": 8, "x": 0.7, "y": 2.1},
        # Face 2 (shares v0, v1 with Face 0 on same layer 0, overlapping slightly)
        {"id": 9, "x": 1.2, "y": 0.8},
        {"id": 10, "x": 1.0, "y": -1.2},
        # Face 3 (shares v5 with Face 1 on different layer 2 -> cohesion + pillar on v5)
        {"id": 11, "x": 0.4, "y": 1.6},
        {"id": 12, "x": -0.8, "y": 0.8},
        # Isolated binary edge node
        {"id": 13, "x": 3.0, "y": 1.2},
    ]
    hyperedges = [
        {"id": "e0", "nodes": [0, 1, 2, 3, 4], "layer": 0},
        {"id": "e1", "nodes": [5, 6, 7, 8], "layer": 1},
        {"id": "e2", "nodes": [0, 10, 1, 9], "layer": 0},
        {"id": "e3", "nodes": [5, 11, 12], "layer": 2},
        {"id": "e4", "nodes": [6, 13], "layer": 1},
    ]
    data = {"nodes": nodes, "hyperedges": hyperedges}
    prob = PolygonProblem(data)
    xy = prob.initial.copy()
    lo, hi = xy.min(axis=0), xy.max(axis=0)
    span = max(float(hi[0] - lo[0]), float(hi[1] - lo[1]), 1e-6)
    center = 0.5 * (lo + hi)
    xy_norm = (xy - center) / span
    xy0_norm = xy_norm.copy()
    # Perturb slightly so mental-map anchor mu > 0 is non-zero
    xy_norm[5] += np.array([0.02, -0.01])

    layers = np.array([int(e["layer"]) for e in hyperedges], dtype=int)
    members = [m.copy() for m in prob.members]
    face_indices = prob.faces
    edge2_indices = [i for i, m in enumerate(members) if len(m) == 2]
    face_sets = [set(map(int, members[fi])) for fi in face_indices]

    vert_to_face_pos: list[list[int]] = [[] for _ in range(prob.n)]
    for a_i, s in enumerate(face_sets):
        for v in s:
            vert_to_face_pos[v].append(a_i)
    pair_shared: Counter[tuple[int, int]] = Counter()
    for v_faces in vert_to_face_pos:
        lf = len(v_faces)
        for p in range(lf):
            for q in range(p + 1, lf):
                a, b = v_faces[p], v_faces[q]
                pair_shared[(a, b) if a < b else (b, a)] += 1
    shared_face_pairs = [(a, b, cnt) for (a, b), cnt in pair_shared.items()]
    shared_pair_set = set(pair_shared.keys())

    min_face_areas = np.full(len(face_indices), 1e-4, dtype=float)
    edge2_target_len = np.array([0.25 for _ in edge2_indices], dtype=float)
    node_z_span = _compute_node_z_spans(prob.n, members, layers)
    med_edge_ref = 0.25
    rms_ref = 0.35
    d_min_norm = 0.005
    return {
        "data": data,
        "prob": prob,
        "xy_norm": xy_norm,
        "xy0_norm": xy0_norm,
        "members": members,
        "face_indices": face_indices,
        "edge2_indices": edge2_indices,
        "face_sets": face_sets,
        "shared_face_pairs": shared_face_pairs,
        "shared_pair_set": shared_pair_set,
        "min_face_areas": min_face_areas,
        "edge2_target_len": edge2_target_len,
        "layers": layers,
        "node_z_span": node_z_span,
        "med_edge_ref": med_edge_ref,
        "rms_ref": rms_ref,
        "d_min_norm": d_min_norm,
    }


class TestNativeCoopt25D(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        built = build_coopt_library(force=False)
        cls.lib_path = built

    def test_build_and_abi_version(self) -> None:
        self.assertTrue(self.lib_path.is_file())
        self.assertEqual(self.lib_path.name, default_output_path(REPO_ROOT / "native", "coopt_25d_kernel").name)
        lib = load_coopt_library(self.lib_path, auto_build=False)
        self.assertIsNotNone(lib)
        self.assertEqual(int(lib.coopt_25d_abi_version()), COOPT_ABI_VERSION)
        self.assertTrue(is_native_available(auto_build=False))

    def test_eval_matches_python_reference_energy_and_gradient(self) -> None:
        ctx = _make_rich_test_problem()
        cfg = CooptV2Config(
            level_id="test_ref",
            mu=1.2,
            free_init=False,
            w_pr=1.8,
            w_pa=0.9,
            w_conv=3.0,
            w_sep=14.0,
            w_fi=12.0,
            fi_pillar_boost=2.5,
            w_coh=0.4,
            w_proj=4.5,
            w_scale=6.0,
            w_edge2=0.35,
            sep_margin_frac=0.12,
            pen_margin_frac=0.10,
            proj_margin_frac=0.05,
            lse_tau_frac=0.14,
        )

        # Native C++ evaluation
        e_nat, g_nat, details = eval_xy_native(
            pos=ctx["xy_norm"],
            xy0=ctx["xy0_norm"],
            members=ctx["members"],
            face_indices=ctx["face_indices"],
            edge2_indices=ctx["edge2_indices"],
            min_face_areas=ctx["min_face_areas"],
            edge2_target_len=ctx["edge2_target_len"],
            layers=ctx["layers"],
            node_z_span=ctx["node_z_span"],
            cfg=cfg,
            med_edge_ref=ctx["med_edge_ref"],
            rms_ref=ctx["rms_ref"],
            d_min_norm=ctx["d_min_norm"],
            compute_grad=True,
            library_path=self.lib_path,
        )

        # Python reference evaluation (`coopt_v2.py`)
        flat = _build_flat_face_arrays(ctx["members"], ctx["face_indices"])
        layers_face = np.array([int(ctx["layers"][fi]) for fi in ctx["face_indices"]], dtype=float)
        coh_ia_l, coh_ib_l, coh_w_l = [], [], []
        for a_i, b_i, cnt in ctx["shared_face_pairs"]:
            fi, fj = ctx["face_indices"][a_i], ctx["face_indices"][b_i]
            dz = abs(int(ctx["layers"][fi]) - int(ctx["layers"][fj]))
            if dz > 0:
                ki, kj = len(ctx["members"][fi]), len(ctx["members"][fj])
                coh_ia_l.append(a_i)
                coh_ib_l.append(b_i)
                coh_w_l.append((float(cnt) / np.sqrt(float(ki * kj))) * (1.0 + 0.15 * dz))

        sep_margin = cfg.sep_margin_frac * ctx["med_edge_ref"]
        pen_margin = cfg.pen_margin_frac * ctx["med_edge_ref"]
        proj_margin = cfg.proj_margin_frac * max(ctx["med_edge_ref"], 0.05)
        sep_tau = max(cfg.lse_tau_frac * sep_margin, 1e-4)

        from experiments.free_xy_coopt_01.coopt_v2 import _eval_shape_energy_and_grad

        _, _, sa_init, _, _ = _eval_shape_energy_and_grad(
            ctx["xy_norm"], flat, ctx["members"], ctx["face_indices"],
            ctx["min_face_areas"], cfg.w_pr, cfg.w_pa, cfg.w_conv, 0.45 * cfg.w_scale,
            compute_grad=False,
        )
        active = _refresh_active_constraints_v2(
            pos=ctx["xy_norm"],
            members=ctx["members"],
            face_indices=ctx["face_indices"],
            face_sets=ctx["face_sets"],
            shared_pair_set=ctx["shared_pair_set"],
            layers=ctx["layers"],
            node_z_span=ctx["node_z_span"],
            sa_all=sa_init,
            sep_margin=sep_margin,
            pen_margin=pen_margin,
            proj_margin=proj_margin,
            fi_pillar_boost=cfg.fi_pillar_boost,
        )
        e2_u = np.array([int(ctx["members"][ei][0]) for ei in ctx["edge2_indices"]], dtype=int)
        e2_v = np.array([int(ctx["members"][ei][1]) for ei in ctx["edge2_indices"]], dtype=int)

        e_py, g_py, _, _ = _eval_total_xy_energy_and_grad(
            pos=ctx["xy_norm"],
            xy0=ctx["xy0_norm"],
            flat=flat,
            members=ctx["members"],
            face_indices=ctx["face_indices"],
            min_face_areas=ctx["min_face_areas"],
            active=active,
            coh_ia=np.asarray(coh_ia_l, dtype=int),
            coh_ib=np.asarray(coh_ib_l, dtype=int),
            coh_w=np.asarray(coh_w_l, dtype=float),
            e2_u=e2_u,
            e2_v=e2_v,
            e2_target=ctx["edge2_target_len"],
            layers_face=layers_face,
            cfg=cfg,
            med_edge_ref=ctx["med_edge_ref"],
            rms_ref=ctx["rms_ref"],
            sep_tau=sep_tau,
            pen_margin=pen_margin,
            proj_margin=proj_margin,
            compute_grad=True,
        )

        self.assertGreater(e_nat, 0.0)
        self.assertGreater(details["active_sep_pairs"], 0)
        self.assertGreater(details["active_pen_pairs"], 0)
        self.assertAlmostEqual(e_nat, e_py, places=7)
        np.testing.assert_allclose(g_nat, g_py, rtol=1e-6, atol=1e-6)

        # Also verify against central finite differences
        eps = 1e-6
        fd = np.zeros_like(g_nat)
        for i in range(len(ctx["xy_norm"])):
            for c in range(2):
                p_plus = ctx["xy_norm"].copy()
                p_minus = ctx["xy_norm"].copy()
                p_plus[i, c] += eps
                p_minus[i, c] -= eps
                ep, _, _ = eval_xy_native(
                    p_plus, ctx["xy0_norm"], ctx["members"], ctx["face_indices"],
                    ctx["edge2_indices"], ctx["min_face_areas"], ctx["edge2_target_len"],
                    ctx["layers"], ctx["node_z_span"], cfg,
                    med_edge_ref=ctx["med_edge_ref"], rms_ref=ctx["rms_ref"],
                    d_min_norm=ctx["d_min_norm"], compute_grad=False,
                    library_path=self.lib_path,
                )
                em, _, _ = eval_xy_native(
                    p_minus, ctx["xy0_norm"], ctx["members"], ctx["face_indices"],
                    ctx["edge2_indices"], ctx["min_face_areas"], ctx["edge2_target_len"],
                    ctx["layers"], ctx["node_z_span"], cfg,
                    med_edge_ref=ctx["med_edge_ref"], rms_ref=ctx["rms_ref"],
                    d_min_norm=ctx["d_min_norm"], compute_grad=False,
                    library_path=self.lib_path,
                )
                fd[i, c] = (ep - em) / (2.0 * eps)
        np.testing.assert_allclose(g_nat, fd, rtol=5e-4, atol=5e-4)

    def test_strict_geometry_guards_pinch_and_micro_scale_overlap(self) -> None:
        cfg = CooptV2Config(level_id="guard_test", mu=0.0, free_init=True)

        # (a) Degenerate pinch polygon: [(0,0),(1,0),(1,1),(0,0)] (duplicate vertex)
        pinch_pos = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 0.0]], dtype=float)
        _, _, det_pinch = eval_xy_native(
            pinch_pos, pinch_pos, [np.array([0, 1, 2, 3], dtype=int)], [0], [],
            np.array([1e-6]), np.zeros(0), np.array([0], dtype=int), [None] * 4, cfg,
            med_edge_ref=1.0, rms_ref=0.5, d_min_norm=0.01, compute_grad=False,
            library_path=self.lib_path,
        )
        self.assertGreater(det_pinch["invalid_faces"], 0)

        # (b) Bowtie self-crossing quad
        bowtie_pos = np.array([[0.0, 0.0], [1.0, 1.0], [1.0, 0.0], [0.0, 1.0]], dtype=float)
        _, _, det_bow = eval_xy_native(
            bowtie_pos, bowtie_pos, [np.array([0, 1, 2, 3], dtype=int)], [0], [],
            np.array([1e-6]), np.zeros(0), np.array([0], dtype=int), [None] * 4, cfg,
            med_edge_ref=1.0, rms_ref=0.5, d_min_norm=0.01, compute_grad=False,
            library_path=self.lib_path,
        )
        self.assertGreater(det_bow["invalid_faces"], 0)

        # (c) Micro-scale (1e-5) valid squares overlapping on same layer (shared vertex)
        s = 1e-5
        micro_pos = np.array(
            [
                [0.0, 0.0], [s, 0.0], [s, s], [0.0, s],
                [0.5 * s, 0.5 * s], [1.5 * s, 0.5 * s], [1.5 * s, 1.5 * s],
            ],
            dtype=float,
        )
        # Share vertex 0? Let's make shared vertex between Face 0 and Face 1 at [0.5*s, 0.5*s] -> vertex 4 is not in Face 0,
        # let's share vertex 2=(s, s) and still have area overlap!
        micro_shared = np.array(
            [
                [0.0, 0.0], [s, 0.0], [s, s], [0.0, s],
                [0.3 * s, 0.3 * s], [1.3 * s, 0.3 * s], [0.3 * s, 1.3 * s],
            ],
            dtype=float,
        )
        micro_mem = [np.array([0, 1, 2, 3], dtype=int), np.array([4, 5, 2, 6], dtype=int)]
        _, g_micro, det_micro = eval_xy_native(
            micro_shared, micro_shared, micro_mem, [0, 1], [],
            np.array([1e-14, 1e-14]), np.zeros(0), np.array([0, 0], dtype=int), [None] * 7, cfg,
            med_edge_ref=s, rms_ref=s, d_min_norm=1e-7, compute_grad=True,
            library_path=self.lib_path,
        )
        self.assertEqual(det_micro["invalid_faces"], 0)
        self.assertEqual(det_micro["degenerate_faces"], 0)
        self.assertGreater(det_micro["active_sep_pairs"], 0)
        self.assertGreater(det_micro["e_sep"], 0.0)
        self.assertGreater(float(np.linalg.norm(g_micro)), 0.0)

    def test_optimizers_and_lightweight_2opt_keep_zero_self_crossings(self) -> None:
        ctx = _make_rich_test_problem()
        # Intentionally scramble Face 0 into a self-crossing order to test starrize + 2-opt recovery
        scrambled_members = [m.copy() for m in ctx["members"]]
        scrambled_members[0] = np.array([0, 2, 1, 3, 4], dtype=int)

        cfg = CooptV2Config(
            level_id="opt_modes",
            mu=0.25,
            free_init=False,
            inner_steps=40,
            refresh_interval=5,
            step_scale=0.35,
            max_step_frac=0.04,
            allow_starrize=True,
            strict_starrize_improve=False,
        )
        for mode in ("lbfgs", "bb", "adam"):
            with self.subTest(optimizer_mode=mode):
                out_xy, out_mem, info = optimize_xy_coopt_25d(
                    xy_norm=ctx["xy_norm"],
                    xy0_norm=ctx["xy0_norm"],
                    members=scrambled_members,
                    face_indices=ctx["face_indices"],
                    edge2_indices=ctx["edge2_indices"],
                    min_face_areas=ctx["min_face_areas"],
                    edge2_target_len=ctx["edge2_target_len"],
                    layers=ctx["layers"],
                    node_z_span=ctx["node_z_span"],
                    cfg=cfg,
                    med_edge_ref=ctx["med_edge_ref"],
                    rms_ref=ctx["rms_ref"],
                    d_min_norm=ctx["d_min_norm"],
                    optimizer_mode=mode,
                    enable_2opt=True,
                    final_repair=True,
                    backend="native",
                    library_path=self.lib_path,
                )
                self.assertEqual(info["backend"], "native")
                self.assertEqual(info["invalid_faces_after"], 0)
                self.assertEqual(info["degenerate_faces_after"], 0)
                self.assertLessEqual(info["energy_after"], info["energy_before"] + 1e-6)
                for fi in ctx["face_indices"]:
                    self.assertEqual(Counter(out_mem[fi].tolist()), Counter(scrambled_members[fi].tolist()))
                    pts = out_xy[out_mem[fi]]
                    self.assertTrue(simple_ring_non_crossing(pts))
                    poly = Polygon(pts)
                    self.assertTrue(poly.is_valid)
                    self.assertGreater(poly.area, 1e-10)

    def test_fallback_behavior_when_library_missing(self) -> None:
        ctx = _make_rich_test_problem()
        cfg = CooptV2Config(level_id="fallback_test", mu=0.5, inner_steps=5)
        missing_path = REPO_ROOT / "native" / "build" / "does_not_exist_coopt_25d.dll"

        # backend='native' raises when DLL is missing and auto_build=False
        with self.assertRaises(RuntimeError):
            optimize_xy_coopt_25d(
                xy_norm=ctx["xy_norm"],
                xy0_norm=ctx["xy0_norm"],
                members=ctx["members"],
                face_indices=ctx["face_indices"],
                edge2_indices=ctx["edge2_indices"],
                min_face_areas=ctx["min_face_areas"],
                edge2_target_len=ctx["edge2_target_len"],
                layers=ctx["layers"],
                node_z_span=ctx["node_z_span"],
                cfg=cfg,
                med_edge_ref=ctx["med_edge_ref"],
                rms_ref=ctx["rms_ref"],
                d_min_norm=ctx["d_min_norm"],
                backend="native",
                library_path=missing_path,
                auto_build=False,
            )

        # backend='auto' cleanly falls back to Python reference implementation
        out_xy, out_mem, info = optimize_xy_coopt_25d(
            xy_norm=ctx["xy_norm"],
            xy0_norm=ctx["xy0_norm"],
            members=ctx["members"],
            face_indices=ctx["face_indices"],
            edge2_indices=ctx["edge2_indices"],
            min_face_areas=ctx["min_face_areas"],
            edge2_target_len=ctx["edge2_target_len"],
            layers=ctx["layers"],
            node_z_span=ctx["node_z_span"],
            cfg=cfg,
            med_edge_ref=ctx["med_edge_ref"],
            rms_ref=ctx["rms_ref"],
            d_min_norm=ctx["d_min_norm"],
            backend="auto",
            library_path=missing_path,
            auto_build=False,
        )
        self.assertEqual(info["backend"], "python")
        self.assertEqual(out_xy.shape, ctx["xy_norm"].shape)
        self.assertEqual(len(out_mem), len(ctx["members"]))

    def test_dblp_tpami_2020_large_scale_performance(self) -> None:
        dblp_path = REPO_ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami_2020.json"
        raw = json.loads(dblp_path.read_text(encoding="utf-8-sig"))
        prob = PolygonProblem(raw)
        self.assertEqual(prob.n, 2054)
        self.assertEqual(len(prob.members), 947)

        xy = prob.initial.copy()
        lo, hi = xy.min(axis=0), xy.max(axis=0)
        span = max(float(hi[0] - lo[0]), float(hi[1] - lo[1]), 1e-6)
        center = 0.5 * (lo + hi)
        xy_norm = (xy - center) / span
        xy0_norm = xy_norm.copy()
        members = [m.copy() for m in prob.members]
        face_indices = prob.faces
        edge2_indices = [i for i, m in enumerate(members) if len(m) == 2]

        layers = np.arange(len(members), dtype=int) % 6
        edge_lens = []
        for fi in face_indices:
            pts = xy_norm[members[fi]]
            diffs = np.linalg.norm(pts - np.roll(pts, -1, axis=0), axis=1)
            edge_lens.extend(diffs[diffs > 1e-9].tolist())
        med_edge = float(np.median(edge_lens)) if edge_lens else 0.05
        centered0 = xy_norm - np.mean(xy_norm, axis=0)
        rms_ref = float(np.sqrt(max(float(np.mean(np.sum(centered0 * centered0, axis=1))), 1e-12)))
        d_min_norm = 1.0e-3

        init_areas = np.array(
            [abs(0.5 * np.sum(xy_norm[members[fi], 0] * np.roll(xy_norm[members[fi], 1], -1)
                             - xy_norm[members[fi], 1] * np.roll(xy_norm[members[fi], 0], -1)))
             for fi in face_indices],
            dtype=float,
        )
        min_face_areas = np.maximum(0.25 * init_areas, (1.5 * d_min_norm) ** 2)
        edge2_target = np.array(
            [max(float(np.linalg.norm(xy_norm[members[ei][1]] - xy_norm[members[ei][0]])), med_edge)
             for ei in edge2_indices],
            dtype=float,
        )
        node_z_span = _compute_node_z_spans(prob.n, members, layers)

        cfg = CooptV2Config(
            level_id="dblp_bench",
            mu=0.25,
            free_init=False,
            outer_cycles=3,
            inner_steps=20,
            refresh_interval=5,
            step_scale=0.40,
            max_step_frac=0.03,
        )

        t0 = time.perf_counter()
        out_xy, out_mem, info = optimize_xy_coopt_25d(
            xy_norm=xy_norm,
            xy0_norm=xy0_norm,
            members=members,
            face_indices=face_indices,
            edge2_indices=edge2_indices,
            min_face_areas=min_face_areas,
            edge2_target_len=edge2_target,
            layers=layers,
            node_z_span=node_z_span,
            cfg=cfg,
            med_edge_ref=med_edge,
            rms_ref=rms_ref,
            d_min_norm=d_min_norm,
            optimizer_mode="lbfgs",
            enable_2opt=True,
            final_repair=True,
            time_budget=2.5,
            backend="native",
            library_path=self.lib_path,
        )
        elapsed = time.perf_counter() - t0
        print(
            f"\n[bench dblp_tpami_2020] nodes={prob.n} faces={len(face_indices)} edges2={len(edge2_indices)} "
            f"steps={info['steps_completed']} elapsed={elapsed:.4f}s (native={info['native_elapsed_seconds']:.4f}s) "
            f"E: {info['energy_before']:.3f} -> {info['energy_after']:.3f} "
            f"invalid={info['invalid_faces_after']} deg={info['degenerate_faces_after']} "
            f"active(sep={info['active_sep_pairs']}, pen={info['active_pen_pairs']}, proj={info['active_proj_pairs']})",
            flush=True,
        )

        self.assertEqual(info["backend"], "native")
        self.assertEqual(info["invalid_faces_after"], 0)
        self.assertEqual(info["degenerate_faces_after"], 0)
        self.assertLess(info["energy_after"], info["energy_before"] * 0.6)
        self.assertTrue(np.isfinite(out_xy).all())
        # XY optimization step easily fits within <= 10s total co-opt budget alongside Z search
        self.assertLess(elapsed, 4.0)
        for fi in face_indices:
            self.assertEqual(Counter(out_mem[fi].tolist()), Counter(members[fi].tolist()))

    def test_cpp_overlap_projection_fi_and_dsatur_exact_parity(self) -> None:
        from experiments.free_xy_coopt_01.coopt_v2 import compute_false_inclusions
        from experiments.free_xy_coopt_01.metrics_and_bounds import compute_area_tolerance
        from solve_layers import dsatur_coloring
        from solve_layers_compact import build_projection_tables, extract_overlaps_strtree
        from solve_layers_tree import prepare_problem

        # 1. Parity on real datasets: marseille_fixed and dblp_tvcg
        for ds_name in ("marseille_fixed", "dblp_tvcg"):
            path = REPO_ROOT / "experiments" / "visnotes_revision_01" / "data" / f"{ds_name}.json"
            if not path.is_file():
                self.skipTest(f"{ds_name}.json not present")
            raw = json.loads(path.read_text(encoding="utf-8-sig"))
            clean = {
                "nodes": [dict(n) for n in raw["nodes"]],
                "hyperedges": [{k: v for k, v in e.items() if k != "layer"} for e in raw["hyperedges"]],
            }
            n_edges = len(clean["hyperedges"])

            ov_py = extract_overlaps_strtree(clean)
            ov_cpp = extract_overlaps_fast(clean, area_tol=1e-9, library_path=self.lib_path)
            self.assertEqual(ov_cpp, ov_py, f"Overlap mismatch on {ds_name}")

            c_py_d = dsatur_coloring(n_edges, list(ov_py))
            c_py = np.array([c_py_d[i] for i in range(n_edges)], dtype=np.int64)
            c_cpp = dsatur_coloring_native(n_edges, ov_py, library_path=self.lib_path)
            np.testing.assert_array_equal(c_cpp, c_py)

            packed = _pack_faces_from_data(clean)
            self.assertIsNotNone(packed)
            x, y, fo, fn, fe = packed
            pif = point_in_faces_native(x, y, fo, fn, area_tol=0.0, library_path=self.lib_path)
            fi_ref = compute_false_inclusions(clean)
            self.assertEqual(pif["contains_count"], fi_ref["contains"])
            self.assertEqual(pif["covers_count"], fi_ref["covers"])

            cap = int(c_cpp.max()) + 1
            prob = prepare_problem(clean, reg=1e-5, overlaps=ov_py)
            for pmode in ("4dir", "single"):
                pa_py, pb_py, tbl_py, off_py = build_projection_tables(prob, cap, pmode, None)
                pa_c, pb_c, tbl_c, off_c, adj_off, adj_nbr, adj_row, adj_isl = build_projection_tables_native(
                    x, y, fo, fn, fe, n_edges,
                    cap=cap, proj_mode=pmode, area_eps=1e-12, library_path=self.lib_path,
                )
                self.assertEqual(off_c, off_py)
                # Normalize Python STRtree order in 'single' mode (C++ always emits sorted (ea, eb))
                if pmode == "single" and len(pa_py) > 0:
                    ord_py = np.lexsort((pb_py, pa_py))
                    pa_py = pa_py[ord_py]
                    pb_py = pb_py[ord_py]
                    tbl_py = tbl_py[ord_py]
                np.testing.assert_array_equal(pa_c, pa_py)
                np.testing.assert_array_equal(pb_c, pb_py)
                np.testing.assert_array_equal(tbl_c, tbl_py)
                self.assertEqual(int(adj_off[-1]), 2 * len(pa_c))
                self.assertEqual(len(adj_nbr), 2 * len(pa_c))
                self.assertEqual(len(adj_row), 2 * len(pa_c))
                self.assertEqual(len(adj_isl), 2 * len(pa_c))

        # 2. Synthetic tiny-scale (1e-5) overlap + boundary-touching false inclusion parity
        s = 1e-5
        tiny = {
            "nodes": [
                {"id": 0, "x": 0.0, "y": 0.0},
                {"id": 1, "x": s, "y": 0.0},
                {"id": 2, "x": s, "y": s},
                {"id": 3, "x": 0.0, "y": s},
                {"id": 4, "x": 0.5 * s, "y": 0.5 * s},
                {"id": 5, "x": 1.5 * s, "y": 0.5 * s},
                {"id": 6, "x": 1.5 * s, "y": 1.5 * s},
                {"id": 7, "x": 0.5 * s, "y": 0.0},  # lies exactly on boundary of face 0
            ],
            "hyperedges": [
                {"id": "e0", "nodes": [0, 1, 2, 3]},
                {"id": "e1", "nodes": [4, 5, 6]},
                {"id": "e2", "nodes": [5, 6, 7]},
            ],
        }
        atol_tiny = compute_area_tolerance(tiny)
        ov_tiny = extract_overlaps_fast(tiny, area_tol=atol_tiny, library_path=self.lib_path)
        self.assertIn((0, 1), ov_tiny)
        packed_t = _pack_faces_from_data(tiny)
        self.assertIsNotNone(packed_t)
        xt, yt, fot, fnt, _ = packed_t
        pif_t = point_in_faces_native(xt, yt, fot, fnt, area_tol=0.0, library_path=self.lib_path)
        fi_tiny_ref = compute_false_inclusions(tiny)
        # Node 4 is strictly inside face 0; node 7 lies on boundary of face 0; node 2 lies on hypotenuse of face 1
        self.assertEqual(pif_t["contains_count"], fi_tiny_ref["contains"])
        self.assertEqual(pif_t["covers_count"], fi_tiny_ref["covers"])
        self.assertEqual(pif_t["contains_count"], 1)
        self.assertEqual(pif_t["covers_count"], 3)
        self.assertGreater(pif_t["covers_count"], pif_t["contains_count"])


if __name__ == "__main__":
    unittest.main()
