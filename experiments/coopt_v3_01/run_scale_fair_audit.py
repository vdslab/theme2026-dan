#!/usr/bin/env python3
"""Stage 2 Phase 1 (`coopt_v3_01`) 9-dataset scale-fair audit runner.

Evaluates 9 datasets:
  - 8 datasets from `visnotes_ab_comparison_01`:
      `dblp_tpami`, `dblp_tor_2020`, `dblp_tvcg`,
      `organ_urologic_from_csv`, `organ_gynecologic_from_csv`,
      `marseille_fixed`, `dblp_tpami_2020`, `masuta_from_csv`
  - + `cleaned_masuta_separated` from `free_xy_coopt_01/benchmark_v2`

Across 5 unified comparison methods:
  1. `A1_fixed_l0`      (`B2_published` for `cleaned_masuta_separated`) — scale reference
  2. `B1_l05_l1`        (`B3_L1_mono` for `cleaned_masuta_separated`)
  3. `B0_sfdp_4dir`     (existing `B0_sfdp_4dir`, or `B1_sfdp_greedy` XY + C1 4-dir Z-SA for `cleaned_masuta_separated`)
  4. `B0_fair`          (newly built via `build_b0_fair_layout` with unified C1 4-dir Z-SA & independent STRtree check)
  5. `B2_coopt_mode_b`  (`CoOpt_v2_ModeB` for `cleaned_masuta_separated`)

Outputs `scale_fair_summary.{json,csv,md}` and generated `B0_fair` layouts under
`results/experiments/coopt_v3_01/scale_fair_audit/`. All recorded paths are portable
repo-relative POSIX paths. Never overwrites original data or past experiment results.
"""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import hashlib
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
import shapely

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.coopt_v3_01.scale_fair_metrics import (
    DEFAULT_SEARCH_TIME_BUDGET,
    DEFAULT_Z_MAX_ITERATIONS,
    build_b0_fair_layout,
    compute_scale_fair_metrics,
)
from experiments.free_xy_coopt_01.metrics_and_bounds import (
    evaluate_layout_unified,
    sha256_file,
)
from experiments.free_xy_coopt_01.run_experiment import (
    current_git_commit,
    current_git_dirty,
    to_repo_rel_posix,
)
from experiments.visnotes_ab_comparison_01.run_experiment import (
    DEFAULT_OUT_ROOT as AB_OUT_ROOT,
    FRESH_DATA_DIR,
    REVISION_DATA_DIR,
    independent_strtree_verify,
    make_c1_layer_config,
    resolve_native_dll,
    strip_to_clean_input,
    write_json_atomic,
)
from native.build import TARGET_SOURCES, library_filename
from solve_layers_compact import solve as solve_layers_compact

BENCHMARK_V2_ROOT = ROOT / "results" / "experiments" / "free_xy_coopt_01" / "benchmark_v2"
DEFAULT_AUDIT_OUT = ROOT / "results" / "experiments" / "coopt_v3_01" / "scale_fair_audit"

AUDIT_DATASETS: tuple[str, ...] = (
    "dblp_tpami",
    "dblp_tor_2020",
    "dblp_tvcg",
    "organ_urologic_from_csv",
    "organ_gynecologic_from_csv",
    "marseille_fixed",
    "dblp_tpami_2020",
    "masuta_from_csv",
    "cleaned_masuta_separated",
)

DATASET_TIERS: dict[str, str] = {
    "dblp_tpami": "R1",
    "dblp_tor_2020": "R1",
    "dblp_tvcg": "R2",
    "organ_urologic_from_csv": "R2",
    "organ_gynecologic_from_csv": "R2",
    "marseille_fixed": "R3",
    "dblp_tpami_2020": "R3",
    "masuta_from_csv": "R4",
    "cleaned_masuta_separated": "R4-clean",
}

AUDIT_METHODS: tuple[str, ...] = (
    "A1_fixed_l0",
    "B1_l05_l1",
    "B0_sfdp_4dir",
    "B0_fair",
    "B2_coopt_mode_b",
)


def ensure_native_dlls_built() -> dict[str, str | None]:
    """Ensure `native/build/*.dll` exist; build via `native/build.py --target all` if missing."""
    build_dir = ROOT / "native" / "build"
    expected = {name: build_dir / library_filename(name) for name in TARGET_SOURCES}
    missing = [name for name, path in expected.items() if not path.is_file()]
    if missing:
        cmd = [sys.executable, "-B", str(ROOT / "native" / "build.py"), "--target", "all"]
        subprocess.run(cmd, cwd=str(ROOT), check=True)
    resolved: dict[str, str | None] = {}
    for name, path in expected.items():
        if path.is_file():
            resolved[name] = to_repo_rel_posix(path, base=ROOT)
        else:
            alt = resolve_native_dll(library_filename(name))
            resolved[name] = to_repo_rel_posix(alt, base=ROOT) if alt is not None else None
    return resolved


def resolve_input_path(dataset: str) -> Path:
    if dataset.endswith("_from_csv"):
        p = FRESH_DATA_DIR / f"{dataset}.json"
        if p.is_file():
            return p
    p = REVISION_DATA_DIR / f"{dataset}.json"
    if p.is_file():
        return p
    raise FileNotFoundError(f"Input JSON not found for dataset {dataset!r}")


def resolve_existing_method_layout(dataset: str, method: str, seed: int) -> tuple[Path | None, str]:
    """Return `(layout_path, source_method_label)` for an existing baseline layout, or `(None, label)`."""
    if dataset != "cleaned_masuta_separated":
        p = AB_OUT_ROOT / "cases" / dataset / method / f"seed-{seed}" / "layout.json"
        return (p if p.is_file() else None), method

    mapping = {
        "A1_fixed_l0": "B2_published",
        "B1_l05_l1": "B3_L1_mono",
        "B2_coopt_mode_b": "CoOpt_v2_ModeB",
    }
    if method in mapping:
        src_m = mapping[method]
        p = BENCHMARK_V2_ROOT / dataset / src_m / f"seed-{seed}" / "layout.json"
        return (p if p.is_file() else None), src_m
    if method == "B0_sfdp_4dir":
        # `benchmark_v2` stores `B1_sfdp_greedy` (same bipartite SFDP XY); we apply unified C1 4-dir Z-SA.
        return None, "B1_sfdp_greedy+C1_4dir"
    return None, method


def _load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8-sig"))


def _build_or_load_cleaned_masuta_b0_4dir(
    clean_input: dict[str, Any],
    *,
    seed: int,
    out_dir: Path,
    z_max_iterations: int,
    search_time_budget: float,
    compact_dll: Path | None,
    resume: bool,
) -> tuple[dict[str, Any], Path, dict[str, Any]]:
    case_dir = out_dir / "cases" / "cleaned_masuta_separated" / "B0_sfdp_4dir" / f"seed-{seed}"
    layout_path = case_dir / "layout.json"
    meta_path = case_dir / "meta.json"
    if resume and layout_path.is_file() and meta_path.is_file():
        layout = _load_json(layout_path)
        ver = independent_strtree_verify(layout, clean_input)
        if ver["passed"]:
            return layout, layout_path, _load_json(meta_path)

    b1_path = BENCHMARK_V2_ROOT / "cleaned_masuta_separated" / "B1_sfdp_greedy" / f"seed-{seed}" / "layout.json"
    if not b1_path.is_file():
        raise FileNotFoundError(f"Missing SFDP source layout for cleaned_masuta_separated: {b1_path}")
    sfdp_xy = strip_to_clean_input(_load_json(b1_path))
    z_cfg = make_c1_layer_config(
        seed=seed,
        max_iterations=z_max_iterations,
        search_time_budget=search_time_budget,
    )
    backend = "native" if compact_dll is not None else "python"
    t0 = time.perf_counter()
    layout, z_report = solve_layers_compact(
        sfdp_xy,
        z_cfg,
        backend=backend,
        native_library=compact_dll,
    )
    elapsed = time.perf_counter() - t0
    ver = independent_strtree_verify(layout, clean_input)
    if not ver["passed"]:
        raise RuntimeError(f"cleaned_masuta_separated B0_sfdp_4dir verification FAILED: {ver}")

    meta = {
        "source_xy_layout": to_repo_rel_posix(b1_path, base=ROOT),
        "z_stage_s": round(elapsed, 4),
        "z_iterations": int(z_report.get("sa_iterations", z_report.get("iterations", 0))),
        "z_termination_reason": z_report.get("termination_reason"),
        "compact_backend": z_report.get("backend", backend),
        "independent_verification": ver,
    }
    write_json_atomic(layout_path, layout)
    write_json_atomic(meta_path, meta)
    return layout, layout_path, meta


def _build_or_load_b0_fair(
    dataset: str,
    clean_input: dict[str, Any],
    ref_layout: dict[str, Any],
    b0_layout: dict[str, Any],
    *,
    seed: int,
    out_dir: Path,
    z_max_iterations: int,
    search_time_budget: float,
    compact_dll: Path | None,
    resume: bool,
) -> tuple[dict[str, Any], Path, dict[str, Any]]:
    case_dir = out_dir / "cases" / dataset / "B0_fair" / f"seed-{seed}"
    layout_path = case_dir / "layout.json"
    diag_path = case_dir / "diagnostics.json"
    if resume and layout_path.is_file() and diag_path.is_file():
        layout = _load_json(layout_path)
        ver = independent_strtree_verify(layout, clean_input)
        if ver["passed"]:
            return layout, layout_path, _load_json(diag_path)

    layout, diag = build_b0_fair_layout(
        clean_input,
        b0_layout,
        seed=seed,
        ref_layout=ref_layout,
        z_max_iterations=z_max_iterations,
        search_time_budget=search_time_budget,
        compact_dll=compact_dll,
        return_diagnostics=True,
    )
    write_json_atomic(layout_path, layout)
    write_json_atomic(diag_path, diag)
    return layout, layout_path, diag


def _evaluate_case(
    *,
    dataset: str,
    method: str,
    source_method: str,
    seed: int,
    layout: dict[str, Any],
    layout_path: Path,
    clean_input: dict[str, Any],
    ref_layout: dict[str, Any],
    input_path: Path,
    input_sha: str,
    extra_meta: dict[str, Any] | None = None,
) -> dict[str, Any]:
    indep_ver = independent_strtree_verify(layout, clean_input)
    if not indep_ver["passed"]:
        raise RuntimeError(f"STRtree verification FAILED for {dataset}/{method}/seed-{seed}: {indep_ver}")
    scale_m = compute_scale_fair_metrics(layout, ref_layout_dict=ref_layout)
    uni = evaluate_layout_unified(
        layout,
        ref_payload=clean_input,
        dataset_name=dataset,
        method_id=method,
    )
    if not uni["verification"]["all_valid"]:
        raise RuntimeError(f"Unified verification FAILED for {dataset}/{method}/seed-{seed}: {uni['verification']}")

    m3 = uni["metrics_3d"]
    m2 = uni["metrics_2d_shape"]
    mm = uni["metrics_mental_map"]

    row = {
        "dataset": dataset,
        "tier": DATASET_TIERS.get(dataset, "custom"),
        "method": method,
        "source_method": source_method,
        "seed": int(seed),
        "input_path": to_repo_rel_posix(input_path, base=ROOT),
        "input_sha256": input_sha,
        "layout_path": to_repo_rel_posix(layout_path, base=ROOT),
        "layout_sha256": sha256_file(layout_path),
        "scale_fair_metrics": scale_m,
        "metrics_3d": m3,
        "metrics_2d_shape": m2,
        "metrics_mental_map": mm,
        "independent_verification": indep_ver,
        "extra_meta": extra_meta or {},
    }
    return row


def _flatten_row_for_csv(row: dict[str, Any]) -> dict[str, Any]:
    sf = row["scale_fair_metrics"]
    m3 = row["metrics_3d"]
    m2 = row["metrics_2d_shape"]
    mm = row["metrics_mental_map"]
    iv = row["independent_verification"]
    return {
        "dataset": row["dataset"],
        "tier": row["tier"],
        "method": row["method"],
        "source_method": row["source_method"],
        "seed": row["seed"],
        "face_count": sf["face_count"],
        "bbox_w": round(sf["bbox_w"], 6),
        "bbox_h": round(sf["bbox_h"], 6),
        "bbox_area": round(sf["bbox_area"], 6),
        "diag": round(sf["diag"], 6),
        "sum_poly_area": round(sf["sum_poly_area"], 6),
        "fill": round(sf["fill"], 6),
        "med_area_norm": f"{sf['med_area_norm']:.6e}",
        "p10_area_norm": f"{sf['p10_area_norm']:.6e}",
        "min_area_norm": f"{sf['min_area_norm']:.6e}",
        "med_len_norm": round(sf["med_len_norm"], 6),
        "med_area_ratio_vs_ref": round(sf["med_area_ratio_vs_ref"], 4) if sf["med_area_ratio_vs_ref"] is not None else "",
        "p10_area_ratio_vs_ref": round(sf["p10_area_ratio_vs_ref"], 4) if sf["p10_area_ratio_vs_ref"] is not None else "",
        "fill_ratio_vs_ref": round(sf["fill_ratio_vs_ref"], 4) if sf["fill_ratio_vs_ref"] is not None else "",
        "min_visible_area_threshold": f"{sf['min_visible_area_threshold']:.6e}",
        "min_visible_area_violations": sf["min_visible_area_violations"],
        "min_visible_area_violation_rate": round(sf["min_visible_area_violation_rate"], 4),
        "outlier_expansion_ratio": round(sf["outlier_expansion_ratio"], 4),
        "area_shrinkage_detected": sf["area_shrinkage_detected"],
        "K": m3["K"],
        "B": m3["B"],
        "P_inclusive": m3["P_inclusive"],
        "overlaps_total": m3["overlaps_total"],
        "overlaps_0_shared": m3["overlaps_0_shared"],
        "FP4_core_mean": m3["proj4_core_q5_95_mean_fp"],
        "FP4_core_max": m3["proj4_core_q5_95_max_fp"],
        "FP4_med_mean": m3["proj4_median_edge_mean_fp"],
        "FP4_span_mean": m3["proj4_span_mean_fp"],
        "Reg_mean": m2["regularity_mean"],
        "acute_lt15_faces": m2["acute_lt15_faces"],
        "FI_contains": m2["false_inclusion_contains"],
        "kNN5": mm["knn5_preservation"],
        "kNN10": mm["knn10_preservation"],
        "procrustes": mm["procrustes_residual"],
        "same_layer_overlap_violations": iv["same_layer_overlap_violations"],
        "invalid_faces": iv["invalid_faces"],
        "layout_path": row["layout_path"],
    }


def _fmt_ratio(val: float | None) -> str:
    return f"{val:.3f}x" if val is not None else "-"


def _build_markdown_report(summary: dict[str, Any]) -> str:
    rows = summary["cases"]
    by_ds_m: dict[tuple[str, str], dict[str, Any]] = {}
    for r in rows:
        by_ds_m[(r["dataset"], r["method"])] = r

    lines: list[str] = [
        "# Stage 2 Phase 1: 面積公平性監査レポート（`coopt_v3_01/scale_fair_audit`）",
        "",
        f"- **生成日時 (UTC)**: {summary['generated_utc']}",
        f"- **Git コミット**: `{summary['provenance']['git_commit']}` (dirty={summary['provenance']['git_dirty']})",
        f"- **実行環境**: Python `{summary['provenance']['python_version']}`, NumPy `{summary['provenance']['numpy_version']}`, Shapely `{summary['provenance']['shapely_version']}`",
        f"- **ネイティブ DLL**: `{summary['provenance']['native_dlls']}`",
        f"- **対象**: {len(summary['datasets'])} データセット × {len(summary['methods'])} 条件（seed={summary['seeds']}、総 {len(rows)} ケース）",
        f"- **健全性監査**: 全 {len(rows)}/{len(rows)} ケースで独立 Shapely `STRtree` 同層重なり違反 **0 件**・不正面 **0 件**・所属 100% 保存を確認済み。",
        "",
        "## 1. 全 9 データセット × 5 手法 面積公平性＆3D/2D 統一指標表",
        "",
        "| Tier | Dataset | Method | Source | Fill | MedArea/D² | MedRatio | p10Ratio | VisViol | Out.Exp | K | B | P(z) | 0-Sh | FP4_core | Reg | FI | kNN10 |",
        "| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for ds in summary["datasets"]:
        for m in summary["methods"]:
            r = by_ds_m.get((ds, m))
            if r is None:
                continue
            sf = r["scale_fair_metrics"]
            m3 = r["metrics_3d"]
            m2 = r["metrics_2d_shape"]
            mm = r["metrics_mental_map"]
            lines.append(
                f"| {r['tier']} | `{ds}` | `{m}` | `{r['source_method']}` "
                f"| {sf['fill']:.4f} | {sf['med_area_norm']:.2e} "
                f"| {_fmt_ratio(sf['med_area_ratio_vs_ref'])} | {_fmt_ratio(sf['p10_area_ratio_vs_ref'])} "
                f"| {sf['min_visible_area_violations']} | {sf['outlier_expansion_ratio']:.2f} "
                f"| {m3['K']} | {m3['B']} | {m3['P_inclusive']} | {m3['overlaps_0_shared']} "
                f"| {m3['proj4_core_q5_95_mean_fp']:.1f} | {m2['regularity_mean']:.2f} "
                f"| {m2['false_inclusion_contains']} | {mm['knn10_preservation']:.3f} |"
            )

    lines.extend([
        "",
        "## 2. `B0_sfdp_4dir` vs `B0_fair` vs `A1` / `B2` 比較（豆粒縮小チート排除の定量影響）",
        "",
        "| Dataset | A1 (K / B / FP4 / Fill) | B0 (MedR / Viol / K / B / FP4 / 0-Sh) | B0_fair (MedR / Viol / K / B / FP4 / 0-Sh) | B2 (MedR / Viol / K / B / FP4 / 0-Sh) |",
        "| --- | --- | --- | --- | --- |",
    ])
    for ds in summary["datasets"]:
        ra = by_ds_m.get((ds, "A1_fixed_l0"))
        r0 = by_ds_m.get((ds, "B0_sfdp_4dir"))
        rf = by_ds_m.get((ds, "B0_fair"))
        r2 = by_ds_m.get((ds, "B2_coopt_mode_b"))
        if not (ra and r0 and rf and r2):
            continue
        def _fmt_a(x: dict) -> str:
            return f"{x['metrics_3d']['K']} / {x['metrics_3d']['B']} / {x['metrics_3d']['proj4_core_q5_95_mean_fp']:.1f} / {x['scale_fair_metrics']['fill']:.3f}"
        def _fmt_b(x: dict) -> str:
            sf = x["scale_fair_metrics"]
            m3 = x["metrics_3d"]
            return f"{sf['med_area_ratio_vs_ref']:.2f}x / {sf['min_visible_area_violations']} / {m3['K']} / {m3['B']} / {m3['proj4_core_q5_95_mean_fp']:.1f} / {m3['overlaps_0_shared']}"
        lines.append(f"| `{ds}` | {_fmt_a(ra)} | {_fmt_b(r0)} | {_fmt_b(rf)} | {_fmt_b(r2)} |")

    lines.extend([
        "",
        "## 3. 再実行コマンド",
        "",
        "```powershell",
        "$env:OMP_NUM_THREADS='1'; $env:OPENBLAS_NUM_THREADS='1'; $env:MKL_NUM_THREADS='1'; $env:BLIS_NUM_THREADS='1'; $env:NUMEXPR_NUM_THREADS='1'",
        ".venv\\Scripts\\python.exe -B experiments/coopt_v3_01/run_scale_fair_audit.py --seeds 0 --z-max-iterations 20000 --search-time-budget 60.0",
        "```",
        "",
    ])
    return "\n".join(lines)


def run_audit(
    *,
    datasets: tuple[str, ...] = AUDIT_DATASETS,
    seeds: tuple[int, ...] = (0,),
    out_dir: Path = DEFAULT_AUDIT_OUT,
    z_max_iterations: int = DEFAULT_Z_MAX_ITERATIONS,
    search_time_budget: float = DEFAULT_SEARCH_TIME_BUDGET,
    resume: bool = True,
) -> dict[str, Any]:
    t_all0 = time.perf_counter()
    out_dir.mkdir(parents=True, exist_ok=True)
    native_dlls = ensure_native_dlls_built()
    compact_dll_path = ROOT / native_dlls["compact_search"] if native_dlls.get("compact_search") else None

    rows: list[dict[str, Any]] = []
    for ds in datasets:
        input_path = resolve_input_path(ds)
        input_sha = sha256_file(input_path)
        clean_input = strip_to_clean_input(_load_json(input_path))

        for seed in seeds:
            # 1) Reference layout (`A1_fixed_l0` or `B2_published`)
            ref_path, ref_src = resolve_existing_method_layout(ds, "A1_fixed_l0", seed)
            if ref_path is None:
                raise FileNotFoundError(f"Missing reference layout for {ds}/A1_fixed_l0/seed-{seed}")
            ref_layout = _load_json(ref_path)
            rows.append(_evaluate_case(
                dataset=ds, method="A1_fixed_l0", source_method=ref_src, seed=seed,
                layout=ref_layout, layout_path=ref_path, clean_input=clean_input,
                ref_layout=ref_layout, input_path=input_path, input_sha=input_sha,
            ))
            print(f"[ok] {ds} / A1_fixed_l0 (seed={seed})", flush=True)

            # 2) B1_l05_l1 (`B3_L1_mono` for cleaned_masuta_separated)
            b1_path, b1_src = resolve_existing_method_layout(ds, "B1_l05_l1", seed)
            if b1_path is None:
                raise FileNotFoundError(f"Missing B1 layout for {ds}/B1_l05_l1/seed-{seed}")
            b1_layout = _load_json(b1_path)
            rows.append(_evaluate_case(
                dataset=ds, method="B1_l05_l1", source_method=b1_src, seed=seed,
                layout=b1_layout, layout_path=b1_path, clean_input=clean_input,
                ref_layout=ref_layout, input_path=input_path, input_sha=input_sha,
            ))
            print(f"[ok] {ds} / B1_l05_l1 (seed={seed})", flush=True)

            # 3) B0_sfdp_4dir
            b0_path, b0_src = resolve_existing_method_layout(ds, "B0_sfdp_4dir", seed)
            b0_extra: dict[str, Any] = {}
            if b0_path is not None:
                b0_layout = _load_json(b0_path)
            elif ds == "cleaned_masuta_separated":
                b0_layout, b0_path, b0_extra = _build_or_load_cleaned_masuta_b0_4dir(
                    clean_input,
                    seed=seed,
                    out_dir=out_dir,
                    z_max_iterations=z_max_iterations,
                    search_time_budget=search_time_budget,
                    compact_dll=compact_dll_path,
                    resume=resume,
                )
            else:
                raise FileNotFoundError(f"Missing B0_sfdp_4dir layout for {ds}/seed-{seed}")
            rows.append(_evaluate_case(
                dataset=ds, method="B0_sfdp_4dir", source_method=b0_src, seed=seed,
                layout=b0_layout, layout_path=b0_path, clean_input=clean_input,
                ref_layout=ref_layout, input_path=input_path, input_sha=input_sha,
                extra_meta=b0_extra,
            ))
            print(f"[ok] {ds} / B0_sfdp_4dir (seed={seed})", flush=True)

            # 4) B0_fair (newly constructed with area fairness + C1 4-dir Z-SA + STRtree check)
            fair_layout, fair_path, fair_diag = _build_or_load_b0_fair(
                ds,
                clean_input,
                ref_layout,
                b0_layout,
                seed=seed,
                out_dir=out_dir,
                z_max_iterations=z_max_iterations,
                search_time_budget=search_time_budget,
                compact_dll=compact_dll_path,
                resume=resume,
            )
            rows.append(_evaluate_case(
                dataset=ds, method="B0_fair", source_method="build_b0_fair_layout", seed=seed,
                layout=fair_layout, layout_path=fair_path, clean_input=clean_input,
                ref_layout=ref_layout, input_path=input_path, input_sha=input_sha,
                extra_meta={
                    "xy_stage_s": fair_diag.get("xy_stage_s"),
                    "z_stage_s": fair_diag.get("z_stage_s"),
                    "z_iterations": fair_diag.get("z_iterations"),
                    "xy_adjustment": fair_diag.get("xy_adjustment"),
                },
            ))
            print(
                f"[ok] {ds} / B0_fair (seed={seed}) "
                f"medR={fair_diag['scale_after']['med_area_ratio_vs_ref']:.3f} "
                f"viol={fair_diag['scale_after']['min_visible_area_violations']}",
                flush=True,
            )

            # 5) B2_coopt_mode_b (`CoOpt_v2_ModeB` for cleaned_masuta_separated)
            b2_path, b2_src = resolve_existing_method_layout(ds, "B2_coopt_mode_b", seed)
            if b2_path is None:
                raise FileNotFoundError(f"Missing B2 layout for {ds}/B2_coopt_mode_b/seed-{seed}")
            b2_layout = _load_json(b2_path)
            rows.append(_evaluate_case(
                dataset=ds, method="B2_coopt_mode_b", source_method=b2_src, seed=seed,
                layout=b2_layout, layout_path=b2_path, clean_input=clean_input,
                ref_layout=ref_layout, input_path=input_path, input_sha=input_sha,
            ))
            print(f"[ok] {ds} / B2_coopt_mode_b (seed={seed})", flush=True)

    summary = {
        "experiment_id": "coopt_v3_01/scale_fair_audit",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_seconds": round(time.perf_counter() - t_all0, 3),
        "datasets": list(datasets),
        "methods": list(AUDIT_METHODS),
        "seeds": list(seeds),
        "z_max_iterations": int(z_max_iterations),
        "search_time_budget": float(search_time_budget),
        "provenance": {
            "git_commit": current_git_commit(),
            "git_dirty": current_git_dirty(),
            "python_version": platform.python_version(),
            "numpy_version": np.__version__,
            "shapely_version": shapely.__version__,
            "thread_limits": THREAD_LIMITS,
            "native_dlls": native_dlls,
            "output_dir": to_repo_rel_posix(out_dir, base=ROOT),
        },
        "verification_totals": {
            "total_cases": len(rows),
            "passed_cases": sum(1 for r in rows if r["independent_verification"]["passed"]),
            "total_same_layer_overlap_violations": sum(
                int(r["independent_verification"]["same_layer_overlap_violations"]) for r in rows
            ),
            "total_invalid_faces": sum(
                int(r["independent_verification"]["invalid_faces"]) for r in rows
            ),
        },
        "cases": rows,
    }

    # Save JSON
    write_json_atomic(out_dir / "scale_fair_summary.json", summary)

    # Save CSV
    flat_rows = [_flatten_row_for_csv(r) for r in rows]
    csv_path = out_dir / "scale_fair_summary.csv"
    if flat_rows:
        with csv_path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(flat_rows[0].keys()))
            writer.writeheader()
            writer.writerows(flat_rows)

    # Save Markdown
    md_text = _build_markdown_report(summary)
    (out_dir / "scale_fair_summary.md").write_text(md_text, encoding="utf-8", newline="\n")

    return summary


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--datasets", nargs="+", choices=AUDIT_DATASETS, default=list(AUDIT_DATASETS))
    parser.add_argument("--seeds", nargs="+", type=int, default=[0])
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_AUDIT_OUT)
    parser.add_argument("--z-max-iterations", type=int, default=DEFAULT_Z_MAX_ITERATIONS)
    parser.add_argument("--search-time-budget", type=float, default=DEFAULT_SEARCH_TIME_BUDGET)
    parser.add_argument("--no-resume", action="store_true", help="Recompute B0_fair even if cached")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    summary = run_audit(
        datasets=tuple(args.datasets),
        seeds=tuple(args.seeds),
        out_dir=args.out_dir.resolve(),
        z_max_iterations=int(args.z_max_iterations),
        search_time_budget=float(args.search_time_budget),
        resume=not args.no_resume,
    )
    vt = summary["verification_totals"]
    print(
        f"Audit complete: {vt['passed_cases']}/{vt['total_cases']} passed, "
        f"violations={vt['total_same_layer_overlap_violations']}, "
        f"invalid_faces={vt['total_invalid_faces']} in {summary['elapsed_seconds']}s",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
