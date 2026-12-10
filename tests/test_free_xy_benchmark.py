#!/usr/bin/env python3
"""Smoke, determinism, figure-generation, and benchmark-integrity tests for Phase 3."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import re
import sys
import tempfile
import unittest

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.free_xy_coopt_01.metrics_and_bounds import inspect_polygon_validity
from experiments.free_xy_coopt_01.plot_benchmark_figures import (
    DEFAULT_OUT_DIR as BENCHMARK_FIGURES_DIR,
    DEFAULT_SUMMARY as BENCHMARK_SUMMARY_PATH,
    generate_all_figures,
)
from experiments.free_xy_coopt_01.run_experiment import (
    ABLATION_METHODS,
    REAL_DATASETS,
    SYNTH_DATASETS,
    generate_synthetic_scaling_dataset,
    main as run_experiment_main,
    to_repo_rel_posix,
)

ABS_PATH_LEAK_RE = re.compile(r"(?:worktrees|(?<![A-Za-z])[A-Za-z]:[/\\])")


class TestFreeXYBenchmark(unittest.TestCase):
    def test_synthetic_scaling_generator_deterministic_and_valid(self) -> None:
        a = generate_synthetic_scaling_dataset(40, seed=0)
        b = generate_synthetic_scaling_dataset(40, seed=0)
        self.assertEqual(a, b)
        self.assertGreaterEqual(len(a["hyperedges"]), 35)
        pv = inspect_polygon_validity(a)
        self.assertEqual(pv["invalid_or_self_crossing"], 0)
        self.assertEqual(pv["pinched_or_degenerate"], 0)

    def test_smoke_benchmark_and_figures(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            out_root = tmp_path / "bench"
            fig_dir = tmp_path / "figs"
            rc = run_experiment_main([
                "--mode", "custom",
                "--datasets", "organ_hematolymphoid",
                "--methods", "B1_sfdp_greedy", "CoOpt_v2_ModeB", "ablation_no_fi_barrier",
                "--seeds", "0",
                "--output-root", str(out_root),
                "--overwrite",
            ])
            self.assertEqual(rc, 0)

            summary_path = out_root / "benchmark_summary.json"
            self.assertTrue(summary_path.is_file())
            self.assertTrue((out_root / "benchmark_summary.csv").is_file())
            self.assertTrue((out_root / "benchmark_summary.md").is_file())
            self.assertTrue((out_root / "manifest.json").is_file())

            summary = json.loads(summary_path.read_text(encoding="utf-8"))
            self.assertEqual(summary["counts"]["total_cases"], 3)
            self.assertEqual(summary["counts"]["ok_cases"], 3)
            self.assertTrue(summary["counts"]["all_valid_and_zero_violation"])
            for row in summary["flat_rows"]:
                self.assertEqual(row["status"], "ok")
                self.assertTrue(row["all_valid"])
                self.assertEqual(row["overlap_violation_count"], 0)
                self.assertEqual(row["invalid_faces"], 0)

            generated = generate_all_figures(
                summary_path=summary_path,
                pilot_dir=None,
                seq_summary_path=None,
                out_dir=fig_dir,
            )
            self.assertEqual(len(generated), 6)
            expected_names = {
                "fig_main_comparison.pdf",
                "fig_main_comparison.png",
                "fig_pareto_mu_sweep.pdf",
                "fig_pareto_mu_sweep.png",
                "fig_ablation_and_scaling.pdf",
                "fig_ablation_and_scaling.png",
            }
            self.assertEqual({p.name for p in generated}, expected_names)
            for p in generated:
                self.assertTrue(p.is_file())
                self.assertGreater(p.stat().st_size, 0)

    def test_relative_paths_and_solve_eval_separation(self) -> None:
        # Unit check for portable relative POSIX path helper
        rel_data = to_repo_rel_posix(REPO_ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami.json")
        self.assertEqual(rel_data, "experiments/visnotes_revision_01/data/dblp_tpami.json")
        self.assertEqual(
            to_repo_rel_posix(r"C:\Users\example\repo\.venv\Scripts\python.exe"),
            ".venv/Scripts/python.exe",
        )
        self.assertEqual(
            to_repo_rel_posix(r"C:\Program Files (x86)\Graphviz\bin\sfdp.exe"),
            "sfdp.exe",
        )

        # End-to-end check via --output-dir inside a temporary subdir under repo scratch
        with tempfile.TemporaryDirectory(dir=str(REPO_ROOT / "results" / "experiments" / "free_xy_coopt_01")) as tmp:
            out_dir = Path(tmp) / "bench_rel_test"
            rc = run_experiment_main([
                "--mode", "custom",
                "--datasets", "organ_hematolymphoid",
                "--methods", "B1_sfdp_greedy", "B2_published", "CoOpt_v2_ModeB",
                "--seeds", "0",
                "--output-dir", str(out_dir),
                "--overwrite",
            ])
            self.assertEqual(rc, 0)

            summary_path = out_dir / "benchmark_summary.json"
            csv_path = out_dir / "benchmark_summary.csv"
            md_path = out_dir / "benchmark_summary.md"
            manifest_path = out_dir / "manifest.json"
            for p in (summary_path, csv_path, md_path, manifest_path):
                self.assertTrue(p.is_file(), msg=f"Missing output file: {p}")

            # Ensure no worktree or drive-letter absolute paths exist in any JSON/CSV/MD
            for p in list(out_dir.rglob("*.json")) + list(out_dir.rglob("*.csv")) + list(out_dir.rglob("*.md")):
                text = p.read_text(encoding="utf-8")
                m = ABS_PATH_LEAK_RE.search(text)
                self.assertIsNone(
                    m,
                    msg=f"Absolute/worktree path leak in {p.relative_to(out_dir)}: {m.group(0) if m else ''}",
                )

            summary = json.loads(summary_path.read_text(encoding="utf-8"))
            self.assertIn("aggregated_rows", summary)
            self.assertEqual(len(summary["aggregated_rows"]), 3)

            for case in summary["cases"]:
                self.assertEqual(case["status"], "ok")
                self.assertEqual(case["input_path"], "experiments/visnotes_revision_01/data/organ_hematolymphoid.json")
                self.assertTrue(case["output_layout_path"].startswith("results/experiments/free_xy_coopt_01/"))
                self.assertNotIn("\\", case["output_layout_path"])
                tm = case["timing_s"]
                for key in ("solve_s", "eval_s", "total_s", "init_s", "xy_stage_s", "z_stage_s"):
                    self.assertIn(key, tm)
                    self.assertIsInstance(tm[key], (int, float))
                    self.assertGreaterEqual(tm[key], 0.0)
                if case["method_id"].startswith("CoOpt_v2_"):
                    self.assertEqual(case["solver_meta"].get("xy_backend_used"), "native")

            for agg in summary["aggregated_rows"]:
                for key in ("solve_s", "eval_s", "total_s", "init_s", "xy_stage_s", "z_stage_s"):
                    self.assertIn(key, agg)
                    self.assertIsNotNone(agg[key])

            with csv_path.open("r", encoding="utf-8", newline="") as fh:
                reader = csv.DictReader(fh)
                fieldnames = reader.fieldnames or []
                for col in ("solve_s", "eval_s", "total_s", "init_s", "xy_stage_s", "z_stage_s"):
                    self.assertIn(col, fieldnames)
                rows = list(reader)
                self.assertEqual(len(rows), 3)
                for row in rows:
                    for col in ("solve_s", "eval_s", "total_s", "init_s", "xy_stage_s", "z_stage_s"):
                        self.assertNotEqual(row[col], "")
                        self.assertGreaterEqual(float(row[col]), 0.0)

            md_text = md_path.read_text(encoding="utf-8")
            self.assertIn("## Aggregated Summary by `(dataset, method)`", md_text)
            self.assertIn("## Per-Case Results", md_text)
            self.assertIn("| solve_s | eval_s | total_s | init/xy/z(s) |", md_text)

    def test_generated_benchmark_summary_integrity(self) -> None:
        self.assertTrue(
            BENCHMARK_SUMMARY_PATH.is_file(),
            f"Missing full benchmark summary: {BENCHMARK_SUMMARY_PATH}",
        )
        summary = json.loads(BENCHMARK_SUMMARY_PATH.read_text(encoding="utf-8-sig"))
        rows = summary.get("flat_rows", [])
        self.assertGreater(len(rows), 0)
        self.assertTrue(summary["counts"]["all_valid_and_zero_violation"])
        self.assertEqual(summary["counts"]["violation_cases"], 0)

        ok_rows = [r for r in rows if r["status"] == "ok"]
        self.assertGreater(len(ok_rows), 0)
        for r in ok_rows:
            self.assertTrue(r["all_valid"], msg=f"Invalid layout in {r['dataset']}/{r['method_id']}")
            self.assertEqual(
                r["overlap_violation_count"],
                0,
                msg=f"STRtree overlap violation in {r['dataset']}/{r['method_id']}",
            )
            self.assertEqual(
                r["invalid_faces"],
                0,
                msg=f"Invalid faces in {r['dataset']}/{r['method_id']}",
            )

        present_datasets = {r["dataset"] for r in rows}
        for ds in REAL_DATASETS:
            self.assertIn(ds, present_datasets, msg=f"Missing real dataset {ds}")
        for ds in SYNTH_DATASETS:
            self.assertIn(ds, present_datasets, msg=f"Missing synthetic dataset {ds}")

        present_methods = {r["method_id"] for r in rows}
        for abl in ABLATION_METHODS:
            self.assertIn(abl, present_methods, msg=f"Missing ablation {abl}")

        for stem in ("fig_main_comparison", "fig_pareto_mu_sweep", "fig_ablation_and_scaling"):
            for ext in ("pdf", "png"):
                fig_path = BENCHMARK_FIGURES_DIR / f"{stem}.{ext}"
                self.assertTrue(fig_path.is_file(), msg=f"Missing figure: {fig_path}")
                self.assertGreater(fig_path.stat().st_size, 0)


if __name__ == "__main__":
    unittest.main()
