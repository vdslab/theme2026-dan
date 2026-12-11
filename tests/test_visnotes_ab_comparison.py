"""Unit and smoke tests for visnotes_ab_comparison_01 core engine & benchmark pipeline."""

from __future__ import annotations

import builtins
from contextlib import redirect_stderr, redirect_stdout
from dataclasses import asdict
import io
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import time
import unittest
from unittest.mock import patch

import numpy as np

from experiments.free_xy_coopt_01.coopt_v2 import CooptV2Config, get_preset, run_coopt_v2
from experiments.free_xy_coopt_01.metrics_and_bounds import inspect_polygon_validity, sha256_file
from experiments.visnotes_ab_comparison_01 import prepare_masuta_fresh as fresh_mod
from experiments.visnotes_ab_comparison_01 import run_experiment as ab_runner
import solve_layers_compact as slc
from solve_polygon_layout import PolygonProblem, measure

REPO_ROOT = Path(__file__).resolve().parents[1]
FRESH_DATA_DIR = REPO_ROOT / "results" / "experiments" / "visnotes_ab_comparison_01" / "data"


def _make_grid_polygons(n_faces: int, *, overlap_neighbors: bool = True) -> dict:
    """Create a deterministic valid polygon hypergraph with `n_faces` quads."""
    cols = max(2, int(math.ceil(math.sqrt(n_faces))))
    nodes: list[dict] = []
    edges: list[dict] = []
    nid = 0
    step = 1.6 if overlap_neighbors else 2.5
    size = 1.9
    for idx in range(n_faces):
        gx = idx % cols
        gy = idx // cols
        x0 = gx * step
        y0 = gy * step
        pts = [(x0, y0), (x0 + size, y0), (x0 + size, y0 + size), (x0, y0 + size)]
        member_ids = []
        for x, y in pts:
            nodes.append({"id": nid, "x": float(x), "y": float(y)})
            member_ids.append(nid)
            nid += 1
        edges.append({"id": idx, "nodes": member_ids})
    # Add a few shared-vertex edges so pillars and 4-dir penalties are non-trivial.
    if n_faces >= 4:
        edges.append({"id": n_faces, "nodes": [0, 1, 4, 5]})
    return {"nodes": nodes, "hyperedges": edges}


def _make_small_connected_smoke_graph() -> dict:
    """Create a small, rich connected hypergraph (14 nodes, 10 edges) for full 5-method smoke."""
    # Two overlapping clusters + 1 disconnected triangle to exercise L0.5 rigid packing as well.
    nodes = [
        {"id": 0, "x": 0.0, "y": 0.0},
        {"id": 1, "x": 2.0, "y": 0.1},
        {"id": 2, "x": 2.1, "y": 2.0},
        {"id": 3, "x": 0.1, "y": 2.1},
        {"id": 4, "x": 1.0, "y": 1.0},
        {"id": 5, "x": 3.2, "y": 0.9},
        {"id": 6, "x": 3.1, "y": 3.0},
        {"id": 7, "x": 1.1, "y": 3.1},
        {"id": 8, "x": 0.8, "y": 1.9},
        {"id": 9, "x": 2.4, "y": 1.5},
        {"id": 10, "x": 2.2, "y": 3.8},
        {"id": 11, "x": 0.2, "y": 3.7},
        # Disconnected component placed far away to test L0.5 packing
        {"id": 12, "x": 25.0, "y": 25.0},
        {"id": 13, "x": 27.0, "y": 25.0},
        {"id": 14, "x": 26.0, "y": 26.8},
    ]
    hyperedges = [
        {"id": 0, "nodes": [0, 1, 2, 3]},
        {"id": 1, "nodes": [4, 5, 6, 7]},
        {"id": 2, "nodes": [0, 1, 4, 3]},
        {"id": 3, "nodes": [8, 9, 10, 11]},
        {"id": 4, "nodes": [1, 5, 6, 2]},
        {"id": 5, "nodes": [3, 8, 7, 11]},
        {"id": 6, "nodes": [0, 4, 8]},
        {"id": 7, "nodes": [2, 9, 6]},
        {"id": 8, "nodes": [4, 9]},
        {"id": 9, "nodes": [12, 13, 14]},
    ]
    return {"nodes": nodes, "hyperedges": hyperedges}


class TestTimerSeparationInSolveLayersCompact(unittest.TestCase):
    def test_search_budget_mode_ignores_preprocessing_overrun_and_records_sa_iterations(self) -> None:
        data = _make_small_connected_smoke_graph()
        past_start = time.perf_counter() - 10.0  # Simulate 10s of preprocessing

        # Default budget_mode="total" preserves legacy behavior: immediate timeout -> 0 iterations
        cfg_total = slc.Config(
            method="anneal",
            objective="hybrid",
            alpha=0.25,
            gamma=0.25,
            proj_mode="4dir",
            proj_weight=1.0,
            max_iterations=250,
            time_budget=1.0,
            seed=0,
        )
        self.assertEqual(cfg_total.budget_mode, "total")
        _, rep_total = slc.solve(data, cfg_total, started_at=past_start, backend="python")
        self.assertEqual(rep_total["iterations"], 0)
        self.assertEqual(rep_total["sa_iterations"], 0)
        self.assertEqual(rep_total["termination_reason"], "time_budget")

        # budget_mode="search" resets deadline after preprocessing -> runs full 250 iterations
        for backend in ("python", "native"):
            with self.subTest(backend=backend):
                cfg_search = slc.Config(
                    method="anneal",
                    objective="hybrid",
                    alpha=0.25,
                    gamma=0.25,
                    proj_mode="4dir",
                    proj_weight=1.0,
                    max_iterations=250,
                    time_budget=5.0,
                    budget_mode="search",
                    seed=0,
                )
                _, rep_search = slc.solve(data, cfg_search, started_at=past_start, backend=backend)
                self.assertEqual(rep_search["iterations"], 250)
                self.assertEqual(rep_search["sa_iterations"], 250)
                self.assertEqual(rep_search["termination_reason"], "iteration_budget")
                self.assertGreaterEqual(rep_search["preprocessing_seconds"], 9.5)
                self.assertLess(rep_search["search_seconds"], 5.0)
                self.assertEqual(rep_search["settings"]["budget_mode"], "search")
                self.assertEqual(rep_search["metrics"]["overlap_violation_count"], 0)

    def test_cli_budget_mode_search(self) -> None:
        data = _make_small_connected_smoke_graph()
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            src, out_p, rep_p = folder / "in.json", folder / "out.json", folder / "rep.json"
            src.write_text(json.dumps(data), encoding="utf-8")
            argv = [
                str(src), str(out_p), "--report", str(rep_p),
                "--max-iterations", "120",
                "--time-budget", "5.0",
                "--budget-mode", "search",
                "--proj-weight", "1.0",
                "--proj-mode", "4dir",
                "--seed", "0",
            ]
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                rc = slc.main(argv)
            self.assertEqual(rc, 0)
            rep = json.loads(rep_p.read_text(encoding="utf-8"))
            self.assertEqual(rep["iterations"], 120)
            self.assertEqual(rep["sa_iterations"], 120)
            self.assertEqual(rep["settings"]["budget_mode"], "search")
            self.assertIn("search_seconds", rep)


class TestCooptV2LargeGraphClampFlag(unittest.TestCase):
    def test_disable_large_graph_clamp_default_false_and_override_true(self) -> None:
        # 505 non-overlapping quads (>500 faces triggers is_large_graph when clamp is enabled).
        data = _make_grid_polygons(505, overlap_neighbors=False)
        base = get_preset("mode_a_mu_high")
        self.assertFalse(base.disable_large_graph_clamp)

        # Case 1: Default disable_large_graph_clamp=False clamps outer_cycles=1, final_z_iters<=2500, budget<=1.0
        cfg_clamped = CooptV2Config(
            **{
                **asdict(base),
                "level_id": "test_clamped",
                "outer_cycles": 2,
                "inner_steps": 3,
                "inter_z_iters": 100,
                "inter_z_budget": 1.0,
                "final_z_iters": 3200,
                "final_z_budget": 12.0,
                "disable_large_graph_clamp": False,
                "z_budget_mode": "search",
                "seed": 0,
            }
        )
        _, rep_clamped = run_coopt_v2(data, data, cfg_clamped, unified_eval="off")
        self.assertTrue(rep_clamped["large_graph_clamp_applied"])
        self.assertEqual(rep_clamped["effective_outer_cycles"], 1)
        self.assertEqual(rep_clamped["effective_final_z_iters"], 2500)
        self.assertLessEqual(rep_clamped["effective_final_z_budget"], 1.0)
        self.assertEqual(rep_clamped["verification"]["same_layer_overlap_violations"], 0)

        # Case 2: disable_large_graph_clamp=True disables all large-graph clamping
        cfg_unclamped = CooptV2Config(
            **{
                **asdict(cfg_clamped),
                "level_id": "test_unclamped",
                "disable_large_graph_clamp": True,
                "z_budget_mode": "search",
            }
        )
        _, rep_unclamped = run_coopt_v2(data, data, cfg_unclamped, unified_eval="off")
        self.assertFalse(rep_unclamped["large_graph_clamp_applied"])
        self.assertEqual(rep_unclamped["effective_outer_cycles"], 2)
        self.assertEqual(rep_unclamped["effective_final_z_iters"], 3200)
        self.assertEqual(rep_unclamped["effective_final_z_budget"], 12.0)
        self.assertEqual(rep_unclamped["final_z_iterations"], 3200)
        self.assertEqual(len(rep_unclamped["outer_history"]), 3)  # cycle 0 + 2 outer cycles
        self.assertEqual(rep_unclamped["verification"]["same_layer_overlap_violations"], 0)


class TestPrepareMasutaFreshZeroOriginalDependency(unittest.TestCase):
    def test_zero_reference_to_original_json_or_txt_and_deterministic_build(self) -> None:
        # 1. Verify runtime never opens original.json or original.txt even if guarded.
        orig_open = builtins.open
        orig_read_bytes = Path.read_bytes
        orig_read_text = Path.read_text

        def _guard_path(p) -> None:
            name = Path(p).name.lower() if isinstance(p, (str, Path)) else ""
            if name in ("original.json", "original.txt"):
                raise AssertionError(f"Forbidden access to {name} during prepare_masuta_fresh!")

        def guarded_open(file, *args, **kwargs):
            _guard_path(file)
            return orig_open(file, *args, **kwargs)

        def guarded_read_bytes(self_path: Path):
            _guard_path(self_path)
            return orig_read_bytes(self_path)

        def guarded_read_text(self_path: Path, *args, **kwargs):
            _guard_path(self_path)
            return orig_read_text(self_path, *args, **kwargs)

        with TemporaryDirectory() as tmp1, TemporaryDirectory() as tmp2:
            dir1, dir2 = Path(tmp1), Path(tmp2)
            with (
                patch.object(builtins, "open", side_effect=guarded_open),
                patch.object(Path, "read_bytes", autospec=True, side_effect=guarded_read_bytes),
                patch.object(Path, "read_text", autospec=True, side_effect=guarded_read_text),
            ):
                res1 = fresh_mod.build_masuta_fresh(output_dir=dir1, seed=0)
                res2 = fresh_mod.build_masuta_fresh(output_dir=dir2, seed=0)

            # Deterministic byte-identical outputs across two independent builds
            for fname in (
                "masuta_from_csv.json",
                "organ_urologic_from_csv.json",
                "organ_gynecologic_from_csv.json",
            ):
                self.assertEqual(
                    sha256_file(dir1 / fname),
                    sha256_file(dir2 / fname),
                    f"{fname} is not deterministic",
                )
                if (FRESH_DATA_DIR / fname).is_file():
                    self.assertEqual(
                        sha256_file(dir1 / fname),
                        sha256_file(FRESH_DATA_DIR / fname),
                        f"{fname} differs from committed/generated output in {FRESH_DATA_DIR}",
                    )

            manifest = res1["manifest"]
            self.assertFalse(manifest["uses_original_json"])
            self.assertFalse(manifest["uses_original_txt"])

            masuta = json.loads((dir1 / "masuta_from_csv.json").read_text(encoding="utf-8"))
            self.assertEqual(len(masuta["nodes"]), 454)
            self.assertEqual(len(masuta["hyperedges"]), 375)
            edge_labels = {e["label"] for e in masuta["hyperedges"]}
            node_labels = {n["label"] for n in masuta["nodes"]}
            self.assertIn("OCT-4", edge_labels)
            self.assertNotIn("4-Oct", edge_labels)
            self.assertIn("Clear cell carcinoma", node_labels)
            self.assertNotIn("Clrear cell carcinoma", node_labels)
            self.assertIn("PAX5", edge_labels)
            self.assertNotIn("No recommendation", edge_labels)

            # Verify XY coordinates are genuinely fresh and NOT copied from original.json
            orig_data = json.loads((REPO_ROOT / "original.json").read_text(encoding="utf-8-sig"))
            orig_xy_set = {(round(float(n["x"]), 4), round(float(n["y"]), 4)) for n in orig_data["nodes"]}
            fresh_xy_set = {(round(float(n["x"]), 4), round(float(n["y"]), 4)) for n in masuta["nodes"]}
            overlap_coords = orig_xy_set & fresh_xy_set
            self.assertLess(
                len(overlap_coords),
                5,
                f"Fresh masuta coordinates unexpectedly match original.json ({len(overlap_coords)} matches)",
            )

            # Verify zero self-intersections, zero degenerate faces, and strictly positive min vertex distance
            for fname, exp_v, exp_e in (
                ("masuta_from_csv.json", 454, 375),
                ("organ_urologic_from_csv.json", 57, 31),
                ("organ_gynecologic_from_csv.json", 57, 41),
            ):
                payload = json.loads((dir1 / fname).read_text(encoding="utf-8"))
                self.assertEqual(len(payload["nodes"]), exp_v, fname)
                self.assertEqual(len(payload["hyperedges"]), exp_e, fname)
                vinfo = inspect_polygon_validity(payload)
                self.assertEqual(vinfo["invalid_or_self_crossing"], 0, fname)
                self.assertEqual(vinfo["pinched_or_degenerate"], 0, fname)
                prob = PolygonProblem(payload)
                shape = measure(prob, prob.initial, reorder=False)
                self.assertEqual(shape["invalid_faces"], 0, fname)
                self.assertEqual(shape["degenerate_faces"], 0, fname)
                self.assertGreater(shape["minimum_node_distance"], 0.0, fname)

    def test_committed_fresh_manifest_matches_files(self) -> None:
        manifest_path = FRESH_DATA_DIR / "masuta_fresh_manifest.json"
        self.assertTrue(manifest_path.is_file(), f"Missing {manifest_path}")
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        self.assertFalse(manifest["uses_original_json"])
        self.assertEqual(manifest["source_csv"]["sha256"], sha256_file(REPO_ROOT / "masuta.csv"))
        for key, info in manifest["datasets"].items():
            p = FRESH_DATA_DIR / info["file"]
            self.assertTrue(p.is_file(), f"Missing dataset file {p}")
            self.assertEqual(info["sha256"], sha256_file(p), key)


class TestABComparisonRunnerSmoke(unittest.TestCase):
    def test_all_five_methods_smoke_with_20000_iterations_and_zero_violations(self) -> None:
        smoke_graph = _make_small_connected_smoke_graph()
        with TemporaryDirectory() as tmp:
            tmp_root = Path(tmp)
            data_dir = tmp_root / "data"
            data_dir.mkdir(parents=True, exist_ok=True)
            (data_dir / "smoke_small.json").write_text(
                json.dumps(smoke_graph, indent=2) + "\n", encoding="utf-8",
            )
            out_root = tmp_root / "out"

            methods = list(ab_runner.DEFAULT_METHODS) + ["B1_mode_a_mid"]
            cases = []
            for method_id in methods:
                res = ab_runner.run_single_case(
                    "smoke_small",
                    method_id,
                    seed=0,
                    out_root=out_root,
                    z_max_iterations=20000,
                    search_time_budget=60.0,
                    enforce_exact_iterations=True,
                    resume=True,
                    extra_data_dir=data_dir,
                    coopt_outer_cycles=2,
                    coopt_inner_steps=15,
                )
                cases.append(res)
                self.assertEqual(res["status"], "ok", method_id)
                self.assertFalse(res["provenance"]["reference_re_eval_used"], method_id)
                ver = res["independent_verification"]
                self.assertTrue(ver["passed"], f"{method_id}: {ver}")
                self.assertEqual(ver["same_layer_overlap_violations"], 0, method_id)
                self.assertEqual(ver["invalid_faces"], 0, method_id)
                self.assertEqual(ver["pinched_faces"], 0, method_id)

                if method_id == "A0_greedy":
                    self.assertEqual(res["solver_meta"]["z_iterations"], 0)
                else:
                    self.assertEqual(res["solver_meta"]["z_iterations"], 20000, method_id)

                # Check all 3 FP scales + max_fp + TP + 2D shape + mental map + SHA-256
                m3 = res["evaluation"]["metrics_3d"]
                for key in (
                    "proj4_core_q5_95_mean_fp", "proj4_core_q5_95_max_fp", "proj4_core_q5_95_mean_tp",
                    "proj4_median_edge_mean_fp", "proj4_median_edge_max_fp", "proj4_median_edge_mean_tp",
                    "proj4_span_mean_fp", "proj4_span_max_fp", "proj4_span_mean_tp",
                ):
                    self.assertIsNotNone(m3.get(key), f"{method_id} missing {key}")

                m2 = res["evaluation"]["metrics_2d_shape"]
                for key in ("regularity_mean", "acute_lt15_faces", "false_inclusion_contains", "false_inclusion_covers"):
                    self.assertIn(key, m2, f"{method_id} missing {key}")

                mm = res["evaluation"]["metrics_mental_map"]
                for key in ("knn5_preservation", "knn10_preservation", "mean_disp_norm", "procrustes_residual"):
                    self.assertIsNotNone(mm.get(key), f"{method_id} missing {key}")

                self.assertEqual(len(res["input_sha256"]), 64)
                self.assertEqual(len(res["output_layout_sha256"]), 64)

            # Verify resumability skips already-verified case
            resumed = ab_runner.run_single_case(
                "smoke_small",
                "A1_fixed_l0",
                seed=0,
                out_root=out_root,
                z_max_iterations=20000,
                search_time_budget=60.0,
                enforce_exact_iterations=True,
                resume=True,
                extra_data_dir=data_dir,
            )
            self.assertTrue(resumed.get("resumed_from_verified_case"))

            # Verify aggregate JSON/CSV/MD output generation
            summary_paths = ab_runner.write_aggregate_summaries(cases, out_root, planned_count=len(cases))
            for kind, p in summary_paths.items():
                self.assertTrue(p.is_file(), f"Missing aggregate {kind}: {p}")
                self.assertGreater(p.stat().st_size, 100, f"Empty aggregate {kind}: {p}")


if __name__ == "__main__":
    unittest.main()
