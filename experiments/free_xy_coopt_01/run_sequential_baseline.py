#!/usr/bin/env python3
"""Sequential 2D-then-Z baseline runner for `free_xy_coopt_01`.

Runs and evaluates:
  - `B2_published`: Raw input XY (`raw_baseline`) -> `solve_layers_compact.py` (`proj35_4dir_w10`)
  - `B2_scratch_paper`: `solve_polygon_layout.py --mode paper` -> `solve_layers_compact.py` (`proj35_4dir_w10`)
  - `B2_scratch_scalable`: `solve_polygon_layout.py --mode scalable` -> `solve_layers_compact.py` (`proj35_4dir_w10`)

Uses `experiments.free_xy_coopt_01.metrics_and_bounds` for separated Z-step
4-Dir FP/TP metrics, topological lower bounds (`omega(C_{>=3}^{topo})`, 2-adjacent
bundle bounds), and independent Shapely `STRtree` verification.

Never overwrites original data, existing viewer JSONs, or past experiment results.
"""

from __future__ import annotations

import argparse
import copy
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

THREAD_LIMITS = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "BLIS_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
}
os.environ.update(THREAD_LIMITS)

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.free_xy_coopt_01.metrics_and_bounds import (
    compute_xy_scales,
    evaluate_layout_unified,
    sha256_file,
)
from polygon_layout.polygon_paper import find_sfdp

DATA_DIR = ROOT / "experiments" / "visnotes_revision_01" / "data"
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / "free_xy_coopt_01" / "sequential"
ALL_METHODS = ("B2_published", "B2_scratch_paper", "B2_scratch_scalable")
DEFAULT_DATASETS = ("marseille_fixed", "dblp_tvcg")


def strip_to_clean_input(data: dict) -> dict:
    return {
        "nodes": copy.deepcopy(data["nodes"]),
        "hyperedges": [
            {k: copy.deepcopy(v) for k, v in edge.items() if k != "layer"}
            for edge in data["hyperedges"]
        ],
    }


def resolve_input_path(dataset: str) -> Path:
    candidates = [
        DATA_DIR / f"{dataset}.json",
        ROOT / f"{dataset}.json",
    ]
    for p in candidates:
        if p.is_file():
            return p
    raise FileNotFoundError(f"Cannot find dataset JSON for {dataset!r}")


def resolve_compact_native_library(explicit: Path | None = None) -> Path | None:
    if explicit is not None:
        return explicit if explicit.is_file() else None
    local = ROOT / "native" / "build" / "compact_search.dll"
    if local.is_file():
        return local
    # Fallback to common git worktree parent repository build if present
    try:
        common_dir = subprocess.check_output(
            ["git", "rev-parse", "--git-common-dir"],
            cwd=ROOT,
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
        if common_dir:
            repo_root = Path(common_dir).resolve().parent
            parent_dll = repo_root / "native" / "build" / "compact_search.dll"
            if parent_dll.is_file():
                return parent_dll
    except Exception:
        pass
    return None


def detect_sfdp(explicit: str | None = None) -> tuple[bool, str | None, str | None]:
    try:
        exe = find_sfdp(explicit)
        return True, exe, None
    except Exception as exc:
        return False, None, str(exc)


def current_git_commit() -> str:
    try:
        return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    except Exception:
        return "unknown"


def _run_subprocess(cmd: list[str], log_path: Path) -> tuple[int, float, str]:
    t0 = time.monotonic()
    env = os.environ.copy()
    env.update(THREAD_LIMITS)
    proc = subprocess.run(
        cmd,
        cwd=ROOT,
        env=env,
        capture_output=True,
        text=True,
    )
    elapsed = time.monotonic() - t0
    log_text = (
        f"$ {' '.join(cmd)}\n"
        f"# exit={proc.returncode} elapsed_s={elapsed:.3f}\n\n"
        f"--- STDOUT ---\n{proc.stdout}\n"
        f"--- STDERR ---\n{proc.stderr}\n"
    )
    log_path.write_text(log_text, encoding="utf-8")
    return proc.returncode, elapsed, (proc.stderr or proc.stdout).strip()


def run_single_case(
    dataset: str,
    method_id: str,
    *,
    seed: int,
    out_root: Path,
    xy_iterations: int,
    xy_max_cycles: int,
    xy_init: str,
    strict_sfdp: bool,
    sfdp_path: str | None,
    z_max_iterations: int,
    z_time_budget: float,
    native_library: Path | None,
    overwrite: bool,
) -> dict:
    input_path = resolve_input_path(dataset)
    raw_payload = json.loads(input_path.read_text(encoding="utf-8-sig"))
    clean_input = strip_to_clean_input(raw_payload)
    ref_scales = compute_xy_scales(clean_input)

    case_dir = out_root / dataset / method_id / f"seed-{seed}"
    if case_dir.exists() and any(case_dir.iterdir()):
        if not overwrite:
            raise FileExistsError(
                f"Case directory already exists and is non-empty: {case_dir} (pass --overwrite to replace)"
            )
        shutil.rmtree(case_dir)
    case_dir.mkdir(parents=True, exist_ok=True)

    clean_input_path = case_dir / "input_clean.json"
    clean_input_path.write_text(json.dumps(clean_input, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    input_sha = sha256_file(input_path)

    commands_executed: list[list[str]] = []
    xy_elapsed = 0.0
    z_elapsed = 0.0
    fallback_notes: list[str] = []
    sfdp_ok, sfdp_exe, sfdp_err = detect_sfdp(sfdp_path)

    if method_id == "B2_published":
        xy_layout_path = clean_input_path
        xy_init_used = "input_published"
    elif method_id in ("B2_scratch_paper", "B2_scratch_scalable"):
        xy_mode = "paper" if method_id == "B2_scratch_paper" else "scalable"
        default_hu = "hu-clique" if xy_mode == "paper" else "hu-bipartite"

        if xy_init == "auto":
            if sfdp_ok:
                xy_init_used = default_hu
            else:
                if strict_sfdp:
                    return {
                        "dataset": dataset,
                        "method_id": method_id,
                        "seed": seed,
                        "status": "failed",
                        "error": f"sfdp unavailable with --strict-sfdp: {sfdp_err}",
                        "sfdp_available": False,
                        "case_dir": str(case_dir),
                    }
                xy_init_used = "circular"
                fallback_notes.append(
                    f"sfdp unavailable ({sfdp_err}); fell back from {default_hu} to circular scratch initialization"
                )
        else:
            if xy_init.startswith("hu-") and not sfdp_ok:
                if strict_sfdp:
                    return {
                        "dataset": dataset,
                        "method_id": method_id,
                        "seed": seed,
                        "status": "failed",
                        "error": f"Requested {xy_init} but sfdp unavailable: {sfdp_err}",
                        "sfdp_available": False,
                        "case_dir": str(case_dir),
                    }
                xy_init_used = "circular"
                fallback_notes.append(
                    f"Requested {xy_init} without sfdp ({sfdp_err}); fell back to circular"
                )
            else:
                xy_init_used = xy_init

        xy_layout_path = case_dir / "xy_layout.json"
        xy_report_path = case_dir / "xy_report.json"
        xy_preview_path = case_dir / "xy_preview.svg"
        xy_quality_path = case_dir / "xy_all_faces.html"
        xy_cmd = [
            sys.executable,
            "-B",
            str(ROOT / "solve_polygon_layout.py"),
            str(clean_input_path),
            str(xy_layout_path),
            "--mode",
            xy_mode,
            "--initialization",
            xy_init_used,
            "--iterations",
            str(xy_iterations),
            "--max-cycles",
            str(xy_max_cycles),
            "--seed",
            str(seed),
            "--report",
            str(xy_report_path),
            "--preview",
            str(xy_preview_path),
            "--quality-preview",
            str(xy_quality_path),
        ]
        if sfdp_exe and xy_init_used.startswith("hu-"):
            xy_cmd.extend(["--sfdp", sfdp_exe])
        commands_executed.append(xy_cmd)
        rc, xy_elapsed, xy_err = _run_subprocess(xy_cmd, case_dir / "xy_stage.log")
        if rc != 0 or not xy_layout_path.is_file():
            # If hu-* failed unexpectedly at runtime and not strict_sfdp, retry with circular fallback
            if xy_init_used.startswith("hu-") and not strict_sfdp:
                fallback_notes.append(
                    f"{xy_init_used} runtime failure (exit={rc}): {xy_err[:300]}; retried with circular"
                )
                xy_init_used = "circular"
                xy_cmd_retry = [
                    c if c != default_hu and not c.startswith("hu-") else "circular"
                    for c in xy_cmd
                ]
                # Remove --sfdp pair if present
                cleaned_retry: list[str] = []
                skip_next = False
                for tok in xy_cmd_retry:
                    if skip_next:
                        skip_next = False
                        continue
                    if tok == "--sfdp":
                        skip_next = True
                        continue
                    cleaned_retry.append(tok)
                commands_executed.append(cleaned_retry)
                rc, retry_elapsed, xy_err = _run_subprocess(cleaned_retry, case_dir / "xy_stage_fallback.log")
                xy_elapsed += retry_elapsed
                if rc != 0 or not xy_layout_path.is_file():
                    return {
                        "dataset": dataset,
                        "method_id": method_id,
                        "seed": seed,
                        "status": "failed",
                        "error": f"solve_polygon_layout.py failed after circular fallback (exit={rc}): {xy_err[:400]}",
                        "fallback_notes": fallback_notes,
                        "case_dir": str(case_dir),
                    }
            else:
                return {
                    "dataset": dataset,
                    "method_id": method_id,
                    "seed": seed,
                    "status": "failed",
                    "error": f"solve_polygon_layout.py failed (exit={rc}): {xy_err[:400]}",
                    "fallback_notes": fallback_notes,
                    "case_dir": str(case_dir),
                }
    else:
        raise ValueError(f"Unsupported method_id: {method_id!r}")

    # Stage 2: C1 Z-layer optimization (`proj35_4dir_w10`)
    final_layout_path = case_dir / "layout.json"
    z_report_path = case_dir / "z_report.json"
    backend = "native" if native_library is not None else "python"
    if native_library is None:
        fallback_notes.append("compact_search.dll not found; used python backend for solve_layers_compact.py")

    z_cmd = [
        sys.executable,
        "-B",
        str(ROOT / "solve_layers_compact.py"),
        str(xy_layout_path),
        str(final_layout_path),
        "--report",
        str(z_report_path),
        "--backend",
        backend,
        "--method",
        "anneal",
        "--objective",
        "hybrid",
        "--alpha",
        "0.25",
        "--gamma",
        "0.25",
        "--penetration-mode",
        "inclusive",
        "--proj-mode",
        "4dir",
        "--proj-weight",
        "1.0",
        "--seed",
        str(seed),
        "--reg",
        "1e-5",
        "--max-iterations",
        str(z_max_iterations),
        "--time-budget",
        f"{z_time_budget:.3f}",
        "--z-align",
    ]
    if native_library is not None:
        z_cmd.extend(["--native-library", str(native_library)])
    commands_executed.append(z_cmd)
    rc, z_elapsed, z_err = _run_subprocess(z_cmd, case_dir / "z_stage.log")
    if rc != 0 or not final_layout_path.is_file():
        return {
            "dataset": dataset,
            "method_id": method_id,
            "seed": seed,
            "status": "failed",
            "error": f"solve_layers_compact.py failed (exit={rc}): {z_err[:400]}",
            "fallback_notes": fallback_notes,
            "case_dir": str(case_dir),
        }

    final_payload = json.loads(final_layout_path.read_text(encoding="utf-8-sig"))
    z_report = json.loads(z_report_path.read_text(encoding="utf-8-sig")) if z_report_path.is_file() else {}
    eval_res = evaluate_layout_unified(
        final_payload,
        ref_payload=clean_input,
        dataset_name=dataset,
        method_id=method_id,
        fixed_z_step_world=ref_scales["z_step_world_core_q5_95"] if method_id == "B2_published" else None,
        fixed_norm_scale=ref_scales["core_span_q5_95"] if method_id == "B2_published" else None,
        fixed_center=ref_scales["core_center_q5_95"] if method_id == "B2_published" else None,
    )

    case_summary = {
        "dataset": dataset,
        "method_id": method_id,
        "seed": seed,
        "status": "ok" if eval_res["verification"]["all_valid"] else "invalid_layout",
        "git_commit": current_git_commit(),
        "input_path": str(input_path),
        "input_sha256": input_sha,
        "output_layout_path": str(final_layout_path),
        "output_sha256": sha256_file(final_layout_path),
        "xy_init_used": xy_init_used,
        "sfdp_available": sfdp_ok,
        "sfdp_executable": sfdp_exe,
        "compact_backend": backend,
        "fallback_notes": fallback_notes,
        "commands": commands_executed,
        "timing_s": {
            "xy_stage_s": round(xy_elapsed, 4),
            "z_stage_s": round(z_elapsed, 4),
            "total_s": round(xy_elapsed + z_elapsed, 4),
        },
        "z_solver_meta": {
            "iterations": z_report.get("iterations"),
            "stop_reason": z_report.get("stop_reason"),
            "objective": z_report.get("objective"),
        },
        "evaluation": eval_res,
    }
    (case_dir / "case_summary.json").write_text(
        json.dumps(case_summary, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    return case_summary


def write_aggregate_summaries(cases: list[dict], out_root: Path) -> None:
    out_root.mkdir(parents=True, exist_ok=True)
    summary_payload = {
        "experiment_id": "free_xy_coopt_01_sequential",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "case_count": len(cases),
        "cases": cases,
    }
    (out_root / "sequential_summary.json").write_text(
        json.dumps(summary_payload, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )

    csv_cols = [
        "dataset", "method_id", "seed", "status", "xy_init_used", "total_s",
        "K", "B", "P_inclusive", "overlaps_total", "overlaps_0_shared",
        "xy_omega_ge1", "xy_dsatur_K_ge1", "topo_omega_ge3",
        "bundle_count_q_ge_3", "bundle_lower_bound", "combined_topo_lower_bound",
        "proj4_span_mean_fp", "proj4_span_max_fp", "proj4_span_mean_tp",
        "proj4_median_edge_mean_fp", "proj4_median_edge_max_fp", "proj4_median_edge_mean_tp",
        "proj4_core_q5_95_mean_fp", "proj4_core_q5_95_max_fp", "proj4_core_q5_95_mean_tp",
        "regularity_mean", "concave_faces", "false_inclusion_contains",
        "xy_span", "core_span_q5_95", "median_edge_length", "all_valid", "error",
    ]
    with (out_root / "sequential_summary.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=csv_cols)
        w.writeheader()
        for c in cases:
            if "evaluation" not in c:
                w.writerow({
                    "dataset": c["dataset"],
                    "method_id": c["method_id"],
                    "seed": c["seed"],
                    "status": c["status"],
                    "error": c.get("error", ""),
                })
                continue
            ev = c["evaluation"]
            m3 = ev["metrics_3d"]
            m2 = ev["metrics_2d_shape"]
            bs = ev["bounds_diagnosis"]["summary"]
            bd = ev["bounds_diagnosis"]["two_adjacent_bundle_diagnosis"]
            w.writerow({
                "dataset": c["dataset"],
                "method_id": c["method_id"],
                "seed": c["seed"],
                "status": c["status"],
                "xy_init_used": c["xy_init_used"],
                "total_s": c["timing_s"]["total_s"],
                "K": m3["K"],
                "B": m3["B"],
                "P_inclusive": m3["P_inclusive"],
                "overlaps_total": m3["overlaps_total"],
                "overlaps_0_shared": m3["overlaps_0_shared"],
                "xy_omega_ge1": bs["xy_omega_ge1"],
                "xy_dsatur_K_ge1": bs["xy_dsatur_K_ge1"],
                "topo_omega_ge3": bs["topo_omega_ge3"],
                "bundle_count_q_ge_3": bd["bundle_count_q_ge_3"],
                "bundle_lower_bound": bs["bundle_lower_bound"],
                "combined_topo_lower_bound": bs["combined_topo_lower_bound"],
                "proj4_span_mean_fp": m3["proj4_span_mean_fp"],
                "proj4_span_max_fp": m3["proj4_span_max_fp"],
                "proj4_span_mean_tp": m3["proj4_span_mean_tp"],
                "proj4_median_edge_mean_fp": m3["proj4_median_edge_mean_fp"],
                "proj4_median_edge_max_fp": m3["proj4_median_edge_max_fp"],
                "proj4_median_edge_mean_tp": m3["proj4_median_edge_mean_tp"],
                "proj4_core_q5_95_mean_fp": m3["proj4_core_q5_95_mean_fp"],
                "proj4_core_q5_95_max_fp": m3["proj4_core_q5_95_max_fp"],
                "proj4_core_q5_95_mean_tp": m3["proj4_core_q5_95_mean_tp"],
                "regularity_mean": m2["regularity_mean"],
                "concave_faces": m2["concave_faces"],
                "false_inclusion_contains": m2["false_inclusion_contains"],
                "xy_span": m2["xy_span"],
                "core_span_q5_95": m2["core_span_q5_95"],
                "median_edge_length": m2["median_edge_length"],
                "all_valid": ev["verification"]["all_valid"],
                "error": "",
            })

    lines = [
        "# Sequential 2D-then-Z Baseline Summary (`free_xy_coopt_01`)",
        "",
        f"- Generated (UTC): `{summary_payload['generated_utc']}`",
        f"- Cases: `{len(cases)}`",
        "",
        "| Dataset | Method | Init | Time(s) | K | B | P(z) | 0-Sh | ω(C≥1)/K_DS | ω_topo(≥3) | Bnd_LB | 4Dir FP (Span / MedEdge / Core) | Reg | FI | Valid |",
        "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | :---: |",
    ]
    for c in cases:
        if "evaluation" not in c:
            lines.append(
                f"| `{c['dataset']}` | `{c['method_id']}` | - | - | - | - | - | - | - | - | - | - | - | - | FAIL |"
            )
            continue
        ev = c["evaluation"]
        m3 = ev["metrics_3d"]
        m2 = ev["metrics_2d_shape"]
        bs = ev["bounds_diagnosis"]["summary"]
        fp_str = (
            f"{m3['proj4_span_mean_fp']:.1f} / "
            f"{m3['proj4_median_edge_mean_fp']:.1f} / "
            f"{m3['proj4_core_q5_95_mean_fp']:.1f}"
        )
        ok = "PASS" if ev["verification"]["all_valid"] else "FAIL"
        lines.append(
            f"| `{c['dataset']}` | `{c['method_id']}` | `{c['xy_init_used']}` | {c['timing_s']['total_s']:.2f} | "
            f"{m3['K']} | {m3['B']} | {m3['P_inclusive']} | {m3['overlaps_0_shared']} | "
            f"{bs['xy_omega_ge1']}/{bs['xy_dsatur_K_ge1']} | {bs['topo_omega_ge3']} | {bs['bundle_lower_bound']} | "
            f"{fp_str} | {m2['regularity_mean']:.3f} | {m2['false_inclusion_contains']} | {ok} |"
        )
    lines.append("")
    (out_root / "sequential_summary.md").write_text("\n".join(lines), encoding="utf-8")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--datasets", nargs="+", default=list(DEFAULT_DATASETS))
    parser.add_argument("--methods", nargs="+", choices=ALL_METHODS, default=list(ALL_METHODS))
    parser.add_argument("--seeds", nargs="+", type=int, default=[0])
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--smoke", action="store_true", help="Use lightweight budgets for quick verification")
    parser.add_argument("--xy-iterations", type=int, default=400)
    parser.add_argument("--xy-max-cycles", type=int, default=4)
    parser.add_argument(
        "--xy-init",
        choices=("auto", "hu-clique", "hu-bipartite", "circular", "random", "input"),
        default="auto",
    )
    parser.add_argument("--strict-sfdp", action="store_true", help="Fail instead of falling back if sfdp is missing")
    parser.add_argument("--sfdp", type=str, default=None)
    parser.add_argument("--z-max-iterations", type=int, default=20000)
    parser.add_argument("--z-time-budget", type=float, default=15.0)
    parser.add_argument("--native-library", type=Path, default=None)
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args(argv)

    if args.smoke:
        xy_iters = min(args.xy_iterations, 60)
        xy_cycles = min(args.xy_max_cycles, 2)
        z_iters = min(args.z_max_iterations, 5000)
        z_budget = min(args.z_time_budget, 3.0)
    else:
        xy_iters = args.xy_iterations
        xy_cycles = args.xy_max_cycles
        z_iters = args.z_max_iterations
        z_budget = args.z_time_budget

    dll_path = resolve_compact_native_library(args.native_library)
    cases: list[dict] = []
    for ds in args.datasets:
        for method_id in args.methods:
            for seed in args.seeds:
                print(f"[sequential] dataset={ds} method={method_id} seed={seed}", flush=True)
                res = run_single_case(
                    ds,
                    method_id,
                    seed=seed,
                    out_root=args.out_dir,
                    xy_iterations=xy_iters,
                    xy_max_cycles=xy_cycles,
                    xy_init=args.xy_init,
                    strict_sfdp=args.strict_sfdp,
                    sfdp_path=args.sfdp,
                    z_max_iterations=z_iters,
                    z_time_budget=z_budget,
                    native_library=dll_path,
                    overwrite=args.overwrite,
                )
                cases.append(res)
                if res["status"] != "ok":
                    print(f"  -> {res['status']}: {res.get('error', '')}", flush=True)
                else:
                    m3 = res["evaluation"]["metrics_3d"]
                    bs = res["evaluation"]["bounds_diagnosis"]["summary"]
                    print(
                        f"  -> ok ({res['timing_s']['total_s']:.2f}s) "
                        f"K={m3['K']} 0-sh={m3['overlaps_0_shared']} "
                        f"topo_ge3={bs['topo_omega_ge3']} bnd={bs['bundle_lower_bound']} "
                        f"FP(span/med/core)={m3['proj4_span_mean_fp']}/{m3['proj4_median_edge_mean_fp']}/{m3['proj4_core_q5_95_mean_fp']}",
                        flush=True,
                    )

    write_aggregate_summaries(cases, args.out_dir)
    print(f"Wrote sequential summaries to {args.out_dir}")
    return 0 if all(c["status"] == "ok" for c in cases) else 1


if __name__ == "__main__":
    raise SystemExit(main())
