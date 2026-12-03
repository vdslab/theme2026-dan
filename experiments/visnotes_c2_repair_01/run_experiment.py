#!/usr/bin/env python3
"""Run and independently verify C2 3-constraint safe local shape repair experiments."""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import platform
import subprocess
import sys

THREAD_LIMITS = dict.fromkeys(
    ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"),
    "1",
)
os.environ.update(THREAD_LIMITS)

import numpy as np
import scipy
import shapely

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.tree_optimization_comparison_01.review_results import file_hash, read_json
from experiments.visnotes_c2_repair_01.local_repair import (
    RepairConfig,
    repair_local_shapes,
    verify_repair_invariants,
)

DATA_DIR = REPO_ROOT / "experiments" / "visnotes_revision_01" / "data"
DEFAULT_OUTPUT_DIR = REPO_ROOT / "results" / "experiments" / "visnotes_c2_repair_01"

DATASETS = {
    "cleaned_masuta_separated": DATA_DIR / "cleaned_masuta_separated.json",
    "cleaned_masuta": DATA_DIR / "cleaned_masuta.json",
    "dblp_tvcg": DATA_DIR / "dblp_tvcg.json",
    "original": REPO_ROOT / "original.json",
}


def _write_json(path: Path, payload: object) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = (json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n").encode("utf-8")
    path.write_bytes(raw)
    return file_hash(path)


def _git_metadata() -> dict:
    try:
        commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, text=True).strip()
        branch = subprocess.check_output(["git", "branch", "--show-current"], cwd=REPO_ROOT, text=True).strip()
        status = subprocess.check_output(
            ["git", "status", "--porcelain", "--", "experiments/visnotes_c2_repair_01", "experiments/visnotes_revision_01/data"],
            cwd=REPO_ROOT,
            text=True,
        ).splitlines()
    except subprocess.CalledProcessError:
        commit, branch, status = None, None, []
    return {"git_commit": commit, "git_branch": branch, "relevant_git_status": status}


def run_suite(
    output_dir: Path = DEFAULT_OUTPUT_DIR,
    dataset_names: tuple[str, ...] = tuple(DATASETS),
    max_sweeps: int = 12,
    time_budget: float = 35.0,
) -> dict:
    output_dir.mkdir(parents=True, exist_ok=True)
    cfg = RepairConfig(max_sweeps=max_sweeps, time_budget=time_budget, shape_tolerance=0.0)

    case_rows: list[dict] = []
    cases_detail: dict[str, dict] = {}
    for name in dataset_names:
        in_path = DATASETS[name]
        input_sha = file_hash(in_path)
        data = read_json(in_path)
        print(f"[c2-repair] running {name} ({in_path.name}) ...", flush=True)
        repaired, report = repair_local_shapes(data, cfg)

        # Independent second-pass verification on saved JSON bytes.
        case_dir = output_dir / "cases" / name
        out_layout_path = case_dir / "repaired_layout.json"
        out_sha = _write_json(out_layout_path, repaired)
        reloaded = read_json(out_layout_path)
        independent_verif = verify_repair_invariants(data, reloaded, shape_tolerance=0.0)
        if not independent_verif["passed"]:
            raise RuntimeError(f"{name}: independent verification failed after reload")

        report_payload = {
            "dataset": name,
            "input_path": in_path.relative_to(REPO_ROOT).as_posix(),
            "input_sha256": input_sha,
            "output_path": out_layout_path.relative_to(REPO_ROOT).as_posix(),
            "output_sha256": out_sha,
            **report,
        }
        _write_json(case_dir / "report.json", report_payload)
        _write_json(case_dir / "verification.json", independent_verif)

        bs = independent_verif["before_summary"]
        as_ = independent_verif["after_summary"]
        row = {
            "dataset": name,
            "vertices": bs["vertex_count"],
            "hyperedges": bs["hyperedge_count"],
            "faces": bs["face_count"],
            "passed": independent_verif["passed"],
            "elapsed_seconds": round(report["elapsed_seconds"], 4),
            "sweeps_completed": report["sweeps_completed"],
            "accepted_moves": report["accepted_moves"],
            "c_added": independent_verif["overlap_changes"]["added_count"],
            "c_removed": independent_verif["overlap_changes"]["removed_count"],
            "k_before": independent_verif["coloring"]["dsatur_k_before"],
            "k_after": independent_verif["coloring"]["dsatur_k_after"],
            "coloring_conflicts": independent_verif["coloring"]["existing_coloring_conflicts_after"],
            "worsened_faces": independent_verif["face_judgment_summary"]["regression_count"],
            "improved_faces": independent_verif["face_judgment_summary"]["changes"]["improved"],
            "unchanged_faces": independent_verif["face_judgment_summary"]["changes"]["unchanged"],
            "added_nonmember_containments": independent_verif["nonmember_containment"]["added_count"],
            "removed_nonmember_containments": independent_verif["nonmember_containment"]["removed_count"],
            "nonmember_containment_before": independent_verif["nonmember_containment"]["before_count"],
            "nonmember_containment_after": independent_verif["nonmember_containment"]["after_count"],
            "min_node_dist_before": bs["shape_metrics"]["minimum_node_distance"],
            "min_node_dist_after": as_["shape_metrics"]["minimum_node_distance"],
            "mean_reg_before": bs["regularity_ratio"]["mean"],
            "mean_reg_after": as_["regularity_ratio"]["mean"],
            "median_reg_before": bs["regularity_ratio"]["median"],
            "median_reg_after": as_["regularity_ratio"]["median"],
            "mean_perim_before": bs["perimeter"]["mean"],
            "mean_perim_after": as_["perimeter"]["mean"],
            "total_perim_before": bs["perimeter"]["total"],
            "total_perim_after": as_["perimeter"]["total"],
            "median_min_angle_before": bs["minimum_angle_degrees"]["median"],
            "median_min_angle_after": as_["minimum_angle_degrees"]["median"],
            "mean_min_angle_before": bs["minimum_angle_degrees"]["mean"],
            "mean_min_angle_after": as_["minimum_angle_degrees"]["mean"],
            "mean_hull_deficit_before": bs["hull_deficit"]["mean"],
            "mean_hull_deficit_after": as_["hull_deficit"]["mean"],
            "input_sha256": input_sha,
            "output_sha256": out_sha,
        }
        case_rows.append(row)
        cases_detail[name] = {
            "report_summary": {k: v for k, v in report_payload.items() if k != "verification"},
            "verification": independent_verif,
            "row": row,
        }
        print(
            f"  passed={row['passed']} moves={row['accepted_moves']} "
            f"mean_reg: {row['mean_reg_before']:.4f}->{row['mean_reg_after']:.4f} "
            f"med_min_ang: {row['median_min_angle_before']:.2f}->{row['median_min_angle_after']:.2f} "
            f"C_delta={row['c_added']+row['c_removed']} K={row['k_before']}->{row['k_after']} "
            f"worsened={row['worsened_faces']} added_cont={row['added_nonmember_containments']}",
            flush=True,
        )

    csv_path = output_dir / "summary.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(case_rows[0]))
        writer.writeheader()
        writer.writerows(case_rows)

    summary_payload = {
        "experiment_id": "visnotes_c2_repair_01",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "all_cases_passed": all(r["passed"] for r in case_rows),
        "rows": case_rows,
        "cases": cases_detail,
    }
    _write_json(output_dir / "summary.json", summary_payload)

    manifest = {
        "experiment_id": "visnotes_c2_repair_01",
        "generated_utc": summary_payload["generated_utc"],
        **_git_metadata(),
        "environment": {
            "python": sys.executable,
            "python_version": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "shapely": shapely.__version__,
            "geos": shapely.geos_version_string,
            "thread_limits": THREAD_LIMITS,
        },
        "command": [sys.executable, "-B", *sys.argv],
        "config": {
            "max_sweeps": max_sweeps,
            "time_budget": time_budget,
            "shape_tolerance": 0.0,
        },
        "source_sha256": {
            "experiments/visnotes_c2_repair_01/local_repair.py": file_hash(
                REPO_ROOT / "experiments" / "visnotes_c2_repair_01" / "local_repair.py"
            ),
            "experiments/visnotes_c2_repair_01/run_experiment.py": file_hash(Path(__file__).resolve()),
            "experiments/visnotes_revision_01/data/clean_masuta.py": file_hash(
                DATA_DIR / "clean_masuta.py"
            ),
        },
        "inputs_sha256": {name: file_hash(path) for name, path in DATASETS.items() if name in dataset_names},
    }
    _write_json(output_dir / "manifest.json", manifest)

    # Human-readable Markdown summary.
    md_lines = [
        "# C2 Safe Local Shape Repair (`visnotes_c2_repair_01`)",
        "",
        "Qu et al. (2017) §4 の 4 原則に基づく 3 制約安全局所形状修復の検証結果。",
        "",
        "| Dataset | Faces | Moves | Time (s) | ΔC | K (Before→After) | Worsened | New Cont. | Removed Cont. | Mean Reg (Before→After) | Med Reg (Before→After) | Mean Perim (Before→After) | Med Min Angle (Before→After) |",
        "|---|---:|---:|---:|---:|---|---:|---:|---:|---|---|---|---|",
    ]
    for r in case_rows:
        md_lines.append(
            f"| `{r['dataset']}` | {r['faces']} | {r['accepted_moves']} | {r['elapsed_seconds']:.2f} | "
            f"{r['c_added'] + r['c_removed']} | {r['k_before']}→{r['k_after']} | {r['worsened_faces']} | "
            f"{r['added_nonmember_containments']} | {r['removed_nonmember_containments']} | "
            f"{r['mean_reg_before']:.4f}→{r['mean_reg_after']:.4f} | "
            f"{r['median_reg_before']:.4f}→{r['median_reg_after']:.4f} | "
            f"{r['mean_perim_before']:.4f}→{r['mean_perim_after']:.4f} | "
            f"{r['median_min_angle_before']:.2f}°→{r['median_min_angle_after']:.2f}° |"
        )
    (output_dir / "summary.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8", newline="\n")
    return summary_payload


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--datasets", nargs="+", choices=tuple(DATASETS), default=tuple(DATASETS))
    parser.add_argument("--max-sweeps", type=int, default=12)
    parser.add_argument("--time-budget", type=float, default=35.0)
    args = parser.parse_args(argv)
    run_suite(
        output_dir=args.output,
        dataset_names=tuple(args.datasets),
        max_sweeps=args.max_sweeps,
        time_budget=args.time_budget,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
