#!/usr/bin/env python3
"""Phase 1B Real-Data Pilot Verification for Z-Driven Bounded XY Relaxation.

Evaluates Fixed-Step WYSIWYG (delta_vis(K_ref)) across public benchmarks covering
all structural regimes:
  - dblp_tpami      (Sparse, W=0 ratio 0.0% — zero-regression stability check)
  - dblp_tvcg       (Medium, W=0 ratio 65.2%, K_ref=10 — 4-stage & tau Pareto)
  - dblp_thms_2023  (Medium-Large, W=0 ratio 32.8%, K_ref=17 — piercing + core framing)
  - marseille_fixed (Ultra-Dense, W=0 ratio 83.9%, K_ref=34 — clique compression & Z-slice)
  - dblp_tpami_2020 (Large-Dense, W=0 ratio 94.0%, K_ref=46 — large-scale compression & Z-slice)

Compares on the IDENTICAL fixed step delta_vis(K_ref):
  - legacy_4dir           (tau=0, DSATUR + Uniform SA + 0/1 4-dir, Uniform Z)
  - proposed_fixed_xy     (tau=0.00, Canopy-Free + CCS + Guided SA + Adaptive Z)
  - blind_xy_sep          (tau=0.05, controlled C++17 64-dir separation under same tau & guards)
  - proposed_z_xy_tau002  (tau=0.02, rep datasets)
  - proposed_z_xy_tau005  (tau=0.05, all datasets)
  - proposed_z_xy_tau008  (tau=0.08, rep datasets)
"""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time
from typing import Any

THREAD_LIMITS = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "BLIS_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
}
os.environ.update(THREAD_LIMITS)

import numpy as np
import scipy
import shapely

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_visibility import (
    DEFAULT_SLICE_WINDOW,
    canonical_z_step,
    evaluate_mental_map,
    evaluate_visibility,
    evaluate_z_slice_window_visibility,
    extract_overlaps_independent,
)
from experiments.visnotes_z_driven_xy import (
    ZDrivenXYConfig,
    solve_blind_xy_sep,
    solve_z_driven_bounded_xy,
)
from solve_layers_compact import Config, clique_witness, extract_overlaps_strtree, initial_coloring, solve
from solve_layers_tree import prepare_problem

EXPERIMENT_ID = "visnotes_z_driven_xy_01"
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / EXPERIMENT_ID

DATASETS: tuple[tuple[str, str, Path], ...] = (
    ("dblp_tpami", "DBLP-TPAMI '13-'15", ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami.json"),
    ("dblp_tvcg", "DBLP-TVCG '15-'17", ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tvcg.json"),
    ("dblp_thms_2023", "DBLP-THMS+ '13-'23", ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_thms_2023.json"),
    ("marseille_fixed", "Marseilles '13", ROOT / "experiments" / "visnotes_revision_01" / "data" / "marseille_fixed.json"),
    ("dblp_tpami_2020", "DBLP-TPAMI '13-'20", ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami_2020.json"),
)

TAU_SWEEP_DATASETS = {"dblp_tvcg", "marseille_fixed", "dblp_tpami_2020"}


def write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def collect_provenance() -> dict[str, Any]:
    git_commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    git_branch = subprocess.check_output(["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=ROOT, text=True).strip()
    dirty_lines = [
        line for line in subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).splitlines()
        if line.strip()
    ]
    return {
        "experiment_id": EXPERIMENT_ID,
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "git_branch": git_branch,
        "git_commit": git_commit,
        "git_dirty": bool(dirty_lines),
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "shapely": shapely.__version__,
            "thread_limits": dict(THREAD_LIMITS),
        },
        "command": sys.argv,
    }


def run_legacy_4dir(
    data: dict[str, Any],
    *,
    k_ref: int,
    delta_vis: float,
    budget: int,
    seed: int,
) -> tuple[dict[str, Any], dict[str, Any]]:
    t0 = time.perf_counter()
    overlaps = extract_overlaps_strtree(data)
    problem = prepare_problem(data, reg=1e-5, overlaps=overlaps)
    cfg = Config(
        method="anneal",
        objective="hybrid",
        alpha=0.25,
        gamma=0.25,
        proj_weight=1.0,
        proj_mode="4dir",
        canopy_weight=0.0,
        z_step_ratio=delta_vis,
        guided_prob=0.0,
        max_iterations=int(budget),
        seed=int(seed),
        layer_cap=k_ref,
    )
    out, solver_rep = solve(data, cfg)
    indep_ov = extract_overlaps_independent(out)
    vis = evaluate_visibility(out, z_step_ratio=delta_vis, overlaps=indep_ov)
    zsw = evaluate_z_slice_window_visibility(out, z_step_ratio=delta_vis, window_size=DEFAULT_SLICE_WINDOW)
    mm = evaluate_mental_map(data, out, k_nn=10, tau_limit=0.0)
    edge_sets = [frozenset(e.get("nodes", ())) for e in out.get("hyperedges", ())]
    w0 = sum(1 for a, b in indep_ov if edge_sets[a].isdisjoint(edge_sets[b]))
    out_with_meta = dict(out)
    out_with_meta["z_spacing"] = {"mode": "uniform", "z_step_ratio": float(delta_vis), "k_ref": int(k_ref)}
    report = {
        "method": "legacy_4dir",
        "verified": bool(vis["overlap_violation_count"] == 0 and mm["all_guards_passed"]),
        "k_ref": int(k_ref),
        "delta_vis": float(delta_vis),
        "tau": 0.0,
        "omega": len(clique_witness(problem.adjacency, max(1, k_ref))) if problem.n > 0 else 0,
        "total_overlaps": len(indep_ov),
        "nonsharing_overlaps": int(w0),
        "uniform": vis,
        "adaptive": vis,
        "z_slice_uniform": {k: v for k, v in zsw.items() if k != "windows"},
        "z_slice_adaptive": {k: v for k, v in zsw.items() if k != "windows"},
        "mental_map": mm,
        "total_elapsed_seconds": float(time.perf_counter() - t0),
        "solver_iterations": int(solver_rep["iterations"]),
    }
    return out_with_meta, report


def flatten_row(dataset: str, label: str, method: str, rep: dict[str, Any]) -> dict[str, Any]:
    vis = rep["adaptive"]
    zsw = rep["z_slice_adaptive"]
    mm = rep["mental_map"]
    return {
        "dataset": dataset,
        "label": label,
        "method": method,
        "tau": rep["tau"],
        "k_ref": rep["k_ref"],
        "delta_vis": rep["delta_vis"],
        "verified": rep["verified"],
        "omega": rep["omega"],
        "used_layers": vis["used_layer_count"],
        "total_overlaps": rep["total_overlaps"],
        "nonsharing_overlaps": rep["nonsharing_overlaps"],
        "overlap_violations": vis["overlap_violation_count"],
        "mvar": vis["mvar"],
        "mvar_worst": vis["mvar_worst"],
        "mvar_aw": vis["mvar_area_weighted"],
        "cvr80": vis["cvr80"],
        "cvr80_worst": vis["cvr80_worst"],
        "sop50": vis["sop50"],
        "sop50_ratio": vis["sop50_ratio"],
        "sop50_worst": vis["sop50_worst"],
        "sop50_worst_ratio": vis["sop50_worst_ratio"],
        "mvar_w5": zsw["mvar_w"],
        "cvr80_w5": zsw["cvr80_w"],
        "penetrations": vis["penetration_count"],
        "b_phys": vis["b_phys"],
        "max_disp": mm["max_disp_norm"],
        "rms_disp": mm["rms_disp_norm"],
        "moved_ratio": mm["moved_node_ratio"],
        "knn_pres": mm["knn_preservation"],
        "all_guards_passed": mm["all_guards_passed"],
        "elapsed_sec": rep["total_elapsed_seconds"],
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run Phase 1B pilot verification on public datasets.")
    parser.add_argument("--datasets", nargs="*", default=None, help="Subset of dataset keys to run.")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--z-budget-mid", type=int, default=5000)
    parser.add_argument("--z-budget-final", type=int, default=12000)
    parser.add_argument("--t-alt", type=int, default=2)
    parser.add_argument("--beta-reg", type=float, default=0.30)
    args = parser.parse_args(argv)

    selected = set(args.datasets) if args.datasets else {d[0] for d in DATASETS}
    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    prov = collect_provenance()
    prov["dataset_sha256"] = {}

    rows: list[dict[str, Any]] = []
    for ds_key, label, path in DATASETS:
        if ds_key not in selected:
            continue
        raw = path.read_bytes()
        prov["dataset_sha256"][ds_key] = sha256(raw).hexdigest()
        data = json.loads(raw.decode("utf-8-sig"))
        init_ov = extract_overlaps_strtree(data)
        init_prob = prepare_problem(data, reg=1e-5, overlaps=init_ov)
        k_ref = int(initial_coloring(init_prob, "dsatur").max()) + 1
        delta_vis = canonical_z_step(k_ref)
        print(f"\n=== {ds_key} ({label}): K_ref={k_ref}, delta_vis={delta_vis:.4f}, |C|={len(init_ov)} ===", flush=True)

        # Configure per-dataset pair limits so dense 947-edge data stays fast while breaking many cliques.
        is_large = len(data["hyperedges"]) >= 700
        max_clq_pairs = 96 if ds_key in ("marseille_fixed", "dblp_tpami_2020") else 64
        t_alt_ds = args.t_alt if not is_large else min(args.t_alt, 2)

        methods: list[tuple[str, str, float]] = [
            ("legacy_4dir", "legacy", 0.0),
            ("proposed_fixed_xy", "proposed", 0.0),
            ("blind_xy_sep", "blind", 0.05),
            ("proposed_z_xy_tau005", "proposed", 0.05),
        ]
        if ds_key in TAU_SWEEP_DATASETS:
            methods.extend([
                ("proposed_z_xy_tau002", "proposed", 0.02),
                ("proposed_z_xy_tau008", "proposed", 0.08),
            ])

        for m_name, kind, tau in methods:
            if kind == "legacy":
                layout, rep = run_legacy_4dir(
                    data, k_ref=k_ref, delta_vis=delta_vis, budget=args.z_budget_final, seed=args.seed,
                )
            else:
                cfg = ZDrivenXYConfig(
                    tau=tau,
                    t_alt=t_alt_ds,
                    z_budget_mid=args.z_budget_mid,
                    z_budget_final=args.z_budget_final,
                    adaptive_beta_reg=args.beta_reg,
                    max_clique_pairs_per_round=max_clq_pairs,
                    seed=args.seed,
                )
                if kind == "blind":
                    layout, rep = solve_blind_xy_sep(data, cfg, k_ref=k_ref, delta_vis=delta_vis)
                else:
                    layout, rep = solve_z_driven_bounded_xy(data, cfg, k_ref=k_ref, delta_vis=delta_vis)

            case_dir = out_dir / "cases" / ds_key / m_name
            write_json(case_dir / "layout.json", layout)
            write_json(case_dir / "metrics.json", rep)
            row = flatten_row(ds_key, label, m_name, rep)
            rows.append(row)
            print(
                f"  [{m_name:20s}] ok={str(row['verified']):5s} "
                f"omega={row['omega']:2d} K={row['used_layers']:2d} |C_W0|={row['nonsharing_overlaps']:5d} "
                f"MVAR={row['mvar']:.4f} CVR80={row['cvr80']:.4f} SOP50={row['sop50']:3d}(w={row['sop50_worst']:3d}) "
                f"MVARw5={row['mvar_w5']:.4f} P={row['penetrations']:4d} B={row['b_phys']:6.1f} "
                f"maxD={row['max_disp']:.4f} kNN={row['knn_pres']:.3f} ({row['elapsed_sec']:.1f}s)",
                flush=True,
            )

    csv_path = out_dir / "pilot_summary.csv"
    if rows:
        fieldnames = list(rows[0].keys())
        with csv_path.open("w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(rows)
    write_json(out_dir / "pilot_summary.json", {"provenance": prov, "rows": rows})
    print(f"\nSaved pilot summary to {csv_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
