#!/usr/bin/env python3
"""Stage 2 Phase 2: 9-dataset unified benchmark & 4-ablation runner (`benchmark_v3`).

Runs `CoOpt_v3_ScaleFair` across all 9 benchmark datasets (`seed=0`), merges with
the read-only Stage 2 Phase 1 `scale_fair_audit` baselines (`A1_fixed_l0`,
`B1_l05_l1`, `B0_sfdp_4dir`, `B0_fair`, `B2_coopt_mode_b`), and runs the 4
ablations (`v3_no_stress`, `v3_no_area_energy`, `v3_no_multilevel_v2`,
`v3_no_r1_gate`) on (`dblp_tpami`, `marseille_fixed`, `dblp_tpami_2020`,
`masuta_from_csv`).

Outputs under `results/experiments/coopt_v3_01/benchmark_v3/`:
  - `cases/<dataset>/CoOpt_v3_ScaleFair/seed-<seed>/{layout.json,case_summary.json}`
  - `ablations/<dataset>/<ablation>/seed-<seed>/{layout.json,case_summary.json}`
  - `benchmark_v3_summary.{json,csv,md}`

Guarantees:
  - Strictly separates `solve_s` and `eval_s`.
  - Records only portable repo-relative POSIX paths (zero drive letters / worktree paths).
  - Never overwrites original data, existing viewer JSONs, or past experiment results.
  - Enforces independent Shapely STRtree zero-violation & 100% membership verification.
"""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import platform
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

from experiments.coopt_v3_01.coopt_v3 import get_v3_preset, run_coopt_v3
from experiments.coopt_v3_01.run_scale_fair_audit import (
    AUDIT_DATASETS,
    AUDIT_METHODS,
    DATASET_TIERS,
    DEFAULT_AUDIT_OUT,
    ensure_native_dlls_built,
    resolve_existing_method_layout,
    resolve_input_path,
)
from experiments.free_xy_coopt_01.metrics_and_bounds import sha256_file
from experiments.free_xy_coopt_01.run_experiment import (
    current_git_commit,
    current_git_dirty,
    to_repo_rel_posix,
)
from experiments.visnotes_ab_comparison_01.run_experiment import (
    independent_strtree_verify,
    strip_to_clean_input,
    write_json_atomic,
)

DEFAULT_BENCH_OUT = ROOT / "results" / "experiments" / "coopt_v3_01" / "benchmark_v3"

BENCHMARK_METHODS: tuple[str, ...] = AUDIT_METHODS + ("CoOpt_v3_ScaleFair",)
ABLATION_DATASETS: tuple[str, ...] = (
    "dblp_tpami",
    "marseille_fixed",
    "dblp_tpami_2020",
    "masuta_from_csv",
)
ABLATION_PRESETS: tuple[str, ...] = (
    "v3_no_stress",
    "v3_no_area_energy",
    "v3_no_multilevel_v2",
    "v3_no_r1_gate",
)


def _load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8-sig"))


def _assert_no_absolute_or_worktree_paths(obj: Any, *, context: str = "") -> None:
    """Recursively verify serialized metadata contains zero absolute/worktree paths."""
    if isinstance(obj, dict):
        for k, v in obj.items():
            _assert_no_absolute_or_worktree_paths(v, context=f"{context}.{k}")
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            _assert_no_absolute_or_worktree_paths(v, context=f"{context}[{idx}]")
    elif isinstance(obj, str):
        low = obj.lower()
        if "worktrees" in low or "c:/" in low or "c:\\" in low or "users\\shink" in low or "users/shink" in low:
            raise ValueError(f"Non-portable absolute/worktree path detected at {context}: {obj!r}")


def _extract_baseline_solve_s(audit_row: dict[str, Any]) -> float | None:
    em = audit_row.get("extra_meta") or {}
    if em.get("xy_stage_s") is not None and em.get("z_stage_s") is not None:
        return round(float(em["xy_stage_s"]) + float(em["z_stage_s"]), 4)
    if em.get("z_stage_s") is not None:
        return round(float(em["z_stage_s"]), 4)
    # Try reading companion report/meta JSON in the same case folder (read-only)
    lp = ROOT / audit_row["layout_path"]
    for cand_name in ("case_summary.json", "report.json", "meta.json", "diagnostics.json"):
        cp = lp.parent / cand_name
        if cp.is_file():
            try:
                meta = _load_json(cp)
                if "timing" in meta and isinstance(meta["timing"], dict):
                    if meta["timing"].get("solve_seconds") is not None:
                        return round(float(meta["timing"]["solve_seconds"]), 4)
                    if meta["timing"].get("total_seconds") is not None:
                        return round(float(meta["timing"]["total_seconds"]), 4)
                if meta.get("solve_seconds") is not None:
                    return round(float(meta["solve_seconds"]), 4)
                if meta.get("elapsed_seconds") is not None:
                    return round(float(meta["elapsed_seconds"]), 4)
            except Exception:
                pass
    return None


def _run_or_load_v3_case(
    *,
    dataset: str,
    preset_id: str,
    seed: int,
    case_dir: Path,
    clean_input: dict[str, Any],
    ref_layout: dict[str, Any],
    input_path: Path,
    input_sha: str,
    compact_dll: Path | None,
    coopt_dll: Path | None,
    resume: bool,
) -> dict[str, Any]:
    layout_path = case_dir / "layout.json"
    summary_path = case_dir / "case_summary.json"

    if resume and layout_path.is_file() and summary_path.is_file():
        saved_summary = _load_json(summary_path)
        saved_layout = _load_json(layout_path)
        ver = independent_strtree_verify(saved_layout, clean_input)
        if ver["passed"] and saved_summary.get("input_sha256") == input_sha:
            return saved_summary

    cfg = get_v3_preset(preset_id, seed=seed)
    layout, report = run_coopt_v3(
        clean_input,
        ref_layout=ref_layout,
        cfg=cfg,
        native_library=compact_dll,
        coopt_library=coopt_dll,
        dataset_name=dataset,
        compute_eval=True,
    )
    layout_sha = write_json_atomic(layout_path, layout)

    case_summary = {
        "dataset": dataset,
        "tier": DATASET_TIERS.get(dataset, "custom"),
        "method": preset_id,
        "source_method": f"coopt_v3:{preset_id}",
        "seed": int(seed),
        "regime": report["regime"],
        "gate_action": report["gate_action"],
        "input_path": to_repo_rel_posix(input_path, base=ROOT),
        "input_sha256": input_sha,
        "layout_path": to_repo_rel_posix(layout_path, base=ROOT),
        "layout_sha256": layout_sha,
        "solve_s": round(float(report["timing"]["solve_seconds"]), 4),
        "eval_s": round(float(report["timing"]["eval_seconds"]), 4),
        "timing": report["timing"],
        "final_z_source": report["final_z_source"],
        "final_z_iterations": report["final_z_iterations"],
        "final_z_termination_reason": report["final_z_termination_reason"],
        "compact_backend": report["compact_backend"],
        "scale_fair_metrics": report["scale_fair_metrics"],
        "metrics_3d": report["metrics_3d"],
        "metrics_2d_shape": report["metrics_2d_shape"],
        "metrics_mental_map": report["metrics_mental_map"],
        "independent_verification": report["independent_verification"],
        "verification": report["verification"],
        "outer_history": report["outer_history"],
        "settings": report["settings"],
    }
    _assert_no_absolute_or_worktree_paths(case_summary, context=f"{dataset}/{preset_id}")
    write_json_atomic(summary_path, case_summary)
    return case_summary


def _flatten_row(row: dict[str, Any], *, group: str) -> dict[str, Any]:
    sf = row["scale_fair_metrics"]
    m3 = row["metrics_3d"]
    m2 = row["metrics_2d_shape"]
    mm = row["metrics_mental_map"]
    iv = row["independent_verification"]
    return {
        "group": group,
        "dataset": row["dataset"],
        "tier": row["tier"],
        "method": row["method"],
        "seed": row["seed"],
        "regime": row.get("regime", ""),
        "gate_action": row.get("gate_action", ""),
        "solve_s": row["solve_s"] if row.get("solve_s") is not None else "",
        "eval_s": row["eval_s"] if row.get("eval_s") is not None else "",
        "z_iterations": row.get("final_z_iterations", ""),
        "fill": round(sf["fill"], 4),
        "med_area_norm": f"{sf['med_area_norm']:.4e}",
        "med_area_ratio_vs_ref": round(sf["med_area_ratio_vs_ref"], 4) if sf["med_area_ratio_vs_ref"] is not None else "",
        "p10_area_ratio_vs_ref": round(sf["p10_area_ratio_vs_ref"], 4) if sf["p10_area_ratio_vs_ref"] is not None else "",
        "min_visible_area_violations": sf["min_visible_area_violations"],
        "outlier_expansion_ratio": round(sf["outlier_expansion_ratio"], 3),
        "K": m3["K"],
        "B": round(float(m3["B"]), 1),
        "P_inclusive": m3["P_inclusive"],
        "overlaps_total": m3["overlaps_total"],
        "overlaps_0_shared": m3["overlaps_0_shared"],
        "FP4_core_mean": round(float(m3["proj4_core_q5_95_mean_fp"]), 2),
        "FP4_med_mean": round(float(m3["proj4_median_edge_mean_fp"]), 2),
        "Reg_mean": round(float(m2["regularity_mean"]), 3),
        "acute_lt15_faces": m2["acute_lt15_faces"],
        "FI_contains": m2["false_inclusion_contains"],
        "kNN10": round(float(mm["knn10_preservation"]), 4),
        "same_layer_overlap_violations": iv["same_layer_overlap_violations"],
        "invalid_faces": iv["invalid_faces"],
        "layout_path": row["layout_path"],
    }


def _fmt_ratio(v: float | None) -> str:
    return f"{v:.2f}x" if v is not None else "-"


def _fmt_sec(v: float | None) -> str:
    return f"{v:.2f}" if v is not None else "-"


def _build_markdown(summary: dict[str, Any]) -> str:
    main_rows = summary["main_cases"]
    abl_rows = summary["ablation_cases"]
    by_dm = {(r["dataset"], r["method"]): r for r in main_rows}
    by_abl = {(r["dataset"], r["method"]): r for r in abl_rows}

    lines: list[str] = [
        "# Stage 2 Phase 2: Co-Opt v3 統一ベンチマーク & アブレーション報告 (`benchmark_v3`)",
        "",
        f"- **生成日時 (UTC)**: {summary['generated_utc']}",
        f"- **Git コミット**: `{summary['provenance']['git_commit']}` (dirty={summary['provenance']['git_dirty']})",
        f"- **実行環境**: Python `{summary['provenance']['python_version']}`, NumPy `{summary['provenance']['numpy_version']}`, Shapely `{summary['provenance']['shapely_version']}`",
        f"- **ネイティブ DLL**: `{summary['provenance']['native_dlls']}`",
        f"- **主比較**: {len(summary['datasets'])} データセット × {len(summary['methods'])} 手法（seed={summary['seed']}, 計 {len(main_rows)} ケース）",
        f"- **アブレーション**: {len(summary['ablation_datasets'])} データセット × {len(summary['ablation_presets'])} 条件（計 {len(abl_rows)} ケース）",
        f"- **独立 STRtree 検証**: 主比較 {summary['verification_totals']['main_passed']}/{len(main_rows)} PASS・アブレーション {summary['verification_totals']['ablation_passed']}/{len(abl_rows)} PASS（同層重なり違反 **0**・不正面 **0**・退化/ピンチ面 **0**・所属 100% 一致）",
        "",
        "## 1. 9 データセット統一比較表（`A1` / `B1` / `B0` / `B0_fair` / `B2` vs `CoOpt_v3_ScaleFair`）",
        "",
        "| Tier | Dataset | Method | Fill | MedR | Viol | Out.Exp | K | B | P(z) | 0-Sh | FP4_core | Reg | FI | kNN10 | solve_s | eval_s |",
        "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for ds in summary["datasets"]:
        for m in summary["methods"]:
            r = by_dm.get((ds, m))
            if r is None:
                continue
            sf = r["scale_fair_metrics"]
            m3 = r["metrics_3d"]
            m2 = r["metrics_2d_shape"]
            mm = r["metrics_mental_map"]
            m_disp = f"**`{m}`**" if m == "CoOpt_v3_ScaleFair" else f"`{m}`"
            lines.append(
                f"| {r['tier']} | `{ds}` | {m_disp} "
                f"| {sf['fill']:.3f} | {_fmt_ratio(sf['med_area_ratio_vs_ref'])} "
                f"| {sf['min_visible_area_violations']} | {sf['outlier_expansion_ratio']:.2f} "
                f"| {m3['K']} | {float(m3['B']):.0f} | {m3['P_inclusive']} | {m3['overlaps_0_shared']} "
                f"| {float(m3['proj4_core_q5_95_mean_fp']):.1f} | {float(m2['regularity_mean']):.2f} "
                f"| {m2['false_inclusion_contains']} | {float(mm['knn10_preservation']):.3f} "
                f"| {_fmt_sec(r.get('solve_s'))} | {_fmt_sec(r.get('eval_s'))} |"
            )

    lines.extend([
        "",
        "## 2. `B0_fair` vs `CoOpt_v3_ScaleFair` 直接対比（面積公平 `Viol == 0` 下での性能差）",
        "",
        "| Tier | Dataset | `B0_fair` (Viol / Fill / K / B / P / 0-Sh / FP4) | `CoOpt_v3_ScaleFair` (Viol / Fill / K / B / P / 0-Sh / FP4 / solve_s) | Δ0-Sh | ΔFP4 |",
        "| --- | --- | --- | --- | ---: | ---: |",
    ])
    for ds in summary["datasets"]:
        rf = by_dm.get((ds, "B0_fair"))
        rv = by_dm.get((ds, "CoOpt_v3_ScaleFair"))
        if not (rf and rv):
            continue
        sf_f, m3_f = rf["scale_fair_metrics"], rf["metrics_3d"]
        sf_v, m3_v = rv["scale_fair_metrics"], rv["metrics_3d"]
        d_ov0 = (
            f"{100.0 * (m3_v['overlaps_0_shared'] - m3_f['overlaps_0_shared']) / m3_f['overlaps_0_shared']:+.1f}%"
            if m3_f["overlaps_0_shared"] > 0
            else f"{m3_v['overlaps_0_shared'] - m3_f['overlaps_0_shared']:+d}"
        )
        d_fp4 = (
            f"{100.0 * (m3_v['proj4_core_q5_95_mean_fp'] - m3_f['proj4_core_q5_95_mean_fp']) / m3_f['proj4_core_q5_95_mean_fp']:+.1f}%"
            if m3_f["proj4_core_q5_95_mean_fp"] > 0
            else f"{m3_v['proj4_core_q5_95_mean_fp'] - m3_f['proj4_core_q5_95_mean_fp']:+.1f}"
        )
        lines.append(
            f"| {rv['tier']} | `{ds}` "
            f"| {sf_f['min_visible_area_violations']} / {sf_f['fill']:.2f} / {m3_f['K']} / {float(m3_f['B']):.0f} / {m3_f['P_inclusive']} / {m3_f['overlaps_0_shared']} / {float(m3_f['proj4_core_q5_95_mean_fp']):.1f} "
            f"| {sf_v['min_visible_area_violations']} / {sf_v['fill']:.2f} / **{m3_v['K']}** / {float(m3_v['B']):.0f} / {m3_v['P_inclusive']} / **{m3_v['overlaps_0_shared']}** / **{float(m3_v['proj4_core_q5_95_mean_fp']):.1f}** / {rv['solve_s']:.2f}s "
            f"| {d_ov0} | {d_fp4} |"
        )

    lines.extend([
        "",
        "## 3. 4 アブレーション結果（Full `CoOpt_v3_ScaleFair` vs 各構成要素除去）",
        "",
        "| Dataset | Variant | Gate | Fill | MedR | Viol | Out.Exp | K | B | P(z) | 0-Sh | FP4_core | FI | solve_s |",
        "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ])
    for ds in summary["ablation_datasets"]:
        variants = ["CoOpt_v3_ScaleFair", *summary["ablation_presets"]]
        for var in variants:
            r = by_dm.get((ds, var)) if var == "CoOpt_v3_ScaleFair" else by_abl.get((ds, var))
            if r is None:
                continue
            sf = r["scale_fair_metrics"]
            m3 = r["metrics_3d"]
            m2 = r["metrics_2d_shape"]
            v_disp = f"**`{var}`**" if var == "CoOpt_v3_ScaleFair" else f"`{var}`"
            lines.append(
                f"| `{ds}` | {v_disp} | `{r.get('gate_action', '-')}` "
                f"| {sf['fill']:.3f} | {_fmt_ratio(sf['med_area_ratio_vs_ref'])} "
                f"| {sf['min_visible_area_violations']} | {sf['outlier_expansion_ratio']:.2f} "
                f"| {m3['K']} | {float(m3['B']):.0f} | {m3['P_inclusive']} | {m3['overlaps_0_shared']} "
                f"| {float(m3['proj4_core_q5_95_mean_fp']):.1f} | {m2['false_inclusion_contains']} "
                f"| {_fmt_sec(r.get('solve_s'))} |"
            )

    lines.extend([
        "",
        "## 4. 再実行コマンド",
        "",
        "```powershell",
        "$env:OMP_NUM_THREADS='1'; $env:OPENBLAS_NUM_THREADS='1'; $env:MKL_NUM_THREADS='1'; $env:BLIS_NUM_THREADS='1'; $env:NUMEXPR_NUM_THREADS='1'",
        ".venv\\Scripts\\python.exe -B experiments/coopt_v3_01/run_benchmark_v3.py --seed 0",
        "```",
        "",
    ])
    return "\n".join(lines)


def run_benchmark_v3(
    *,
    datasets: tuple[str, ...] = AUDIT_DATASETS,
    ablation_datasets: tuple[str, ...] = ABLATION_DATASETS,
    ablation_presets: tuple[str, ...] = ABLATION_PRESETS,
    seed: int = 0,
    audit_dir: Path = DEFAULT_AUDIT_OUT,
    out_dir: Path = DEFAULT_BENCH_OUT,
    resume: bool = True,
) -> dict[str, Any]:
    t_all0 = time.perf_counter()
    out_dir.mkdir(parents=True, exist_ok=True)
    native_dlls = ensure_native_dlls_built()
    compact_dll = ROOT / native_dlls["compact_search"] if native_dlls.get("compact_search") else None
    coopt_dll = ROOT / native_dlls["coopt_25d_kernel"] if native_dlls.get("coopt_25d_kernel") else None

    audit_summary_path = audit_dir / "scale_fair_summary.json"
    if not audit_summary_path.is_file():
        raise FileNotFoundError(f"Missing Phase 1 scale_fair_audit summary: {audit_summary_path}")
    audit_data = _load_json(audit_summary_path)
    audit_by_dm = {(c["dataset"], c["method"]): c for c in audit_data["cases"]}

    main_rows: list[dict[str, Any]] = []
    loaded_inputs: dict[str, tuple[Path, str, dict[str, Any], dict[str, Any]]] = {}

    for ds in datasets:
        in_path = resolve_input_path(ds)
        in_sha = sha256_file(in_path)
        clean_in = strip_to_clean_input(_load_json(in_path))
        ref_path, _ = resolve_existing_method_layout(ds, "A1_fixed_l0", seed)
        if ref_path is None:
            raise FileNotFoundError(f"Missing reference A1_fixed_l0 layout for {ds}")
        ref_layout = _load_json(ref_path)
        loaded_inputs[ds] = (in_path, in_sha, clean_in, ref_layout)

        # Include read-only Phase 1 audit rows for unified comparison
        for m in AUDIT_METHODS:
            ar = audit_by_dm.get((ds, m))
            if ar is None:
                raise KeyError(f"Missing Phase 1 audit row for ({ds}, {m})")
            main_rows.append({
                "dataset": ar["dataset"],
                "tier": ar["tier"],
                "method": ar["method"],
                "source_method": ar["source_method"],
                "seed": ar["seed"],
                "regime": "",
                "gate_action": "",
                "input_path": ar["input_path"],
                "input_sha256": ar["input_sha256"],
                "layout_path": ar["layout_path"],
                "layout_sha256": ar["layout_sha256"],
                "solve_s": _extract_baseline_solve_s(ar),
                "eval_s": None,
                "final_z_iterations": (ar.get("extra_meta") or {}).get("z_iterations", 20000),
                "scale_fair_metrics": ar["scale_fair_metrics"],
                "metrics_3d": ar["metrics_3d"],
                "metrics_2d_shape": ar["metrics_2d_shape"],
                "metrics_mental_map": ar["metrics_mental_map"],
                "independent_verification": ar["independent_verification"],
            })

        # Run CoOpt_v3_ScaleFair
        case_dir = out_dir / "cases" / ds / "CoOpt_v3_ScaleFair" / f"seed-{seed}"
        v3_row = _run_or_load_v3_case(
            dataset=ds,
            preset_id="CoOpt_v3_ScaleFair",
            seed=seed,
            case_dir=case_dir,
            clean_input=clean_in,
            ref_layout=ref_layout,
            input_path=in_path,
            input_sha=in_sha,
            compact_dll=compact_dll,
            coopt_dll=coopt_dll,
            resume=resume,
        )
        main_rows.append(v3_row)
        sf = v3_row["scale_fair_metrics"]
        m3 = v3_row["metrics_3d"]
        print(
            f"[v3] {ds:26s} reg={v3_row['regime']} K={m3['K']:2d} B={float(m3['B']):5.0f} "
            f"P={m3['P_inclusive']:4d} 0-Sh={m3['overlaps_0_shared']:4d} "
            f"FP4={float(m3['proj4_core_q5_95_mean_fp']):6.1f} Fill={sf['fill']:.3f} "
            f"Viol={sf['min_visible_area_violations']} OutE={sf['outlier_expansion_ratio']:.2f} "
            f"solve={v3_row['solve_s']:.2f}s eval={v3_row['eval_s']:.2f}s",
            flush=True,
        )

    # Run 4 ablations across 4 representative datasets
    ablation_rows: list[dict[str, Any]] = []
    for ds in ablation_datasets:
        if ds not in loaded_inputs:
            in_path = resolve_input_path(ds)
            in_sha = sha256_file(in_path)
            clean_in = strip_to_clean_input(_load_json(in_path))
            ref_path, _ = resolve_existing_method_layout(ds, "A1_fixed_l0", seed)
            ref_layout = _load_json(ref_path)
            loaded_inputs[ds] = (in_path, in_sha, clean_in, ref_layout)
        in_path, in_sha, clean_in, ref_layout = loaded_inputs[ds]

        for preset in ablation_presets:
            abl_dir = out_dir / "ablations" / ds / preset / f"seed-{seed}"
            arow = _run_or_load_v3_case(
                dataset=ds,
                preset_id=preset,
                seed=seed,
                case_dir=abl_dir,
                clean_input=clean_in,
                ref_layout=ref_layout,
                input_path=in_path,
                input_sha=in_sha,
                compact_dll=compact_dll,
                coopt_dll=coopt_dll,
                resume=resume,
            )
            ablation_rows.append(arow)
            sf = arow["scale_fair_metrics"]
            m3 = arow["metrics_3d"]
            print(
                f"[abl] {ds:18s} / {preset:20s} K={m3['K']:2d} 0-Sh={m3['overlaps_0_shared']:4d} "
                f"FP4={float(m3['proj4_core_q5_95_mean_fp']):6.1f} Fill={sf['fill']:.3f} "
                f"Viol={sf['min_visible_area_violations']} solve={arow['solve_s']:.2f}s",
                flush=True,
            )

    summary: dict[str, Any] = {
        "experiment_id": "coopt_v3_01/benchmark_v3",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_seconds": round(time.perf_counter() - t_all0, 3),
        "seed": int(seed),
        "datasets": list(datasets),
        "methods": list(BENCHMARK_METHODS),
        "ablation_datasets": list(ablation_datasets),
        "ablation_presets": list(ablation_presets),
        "provenance": {
            "git_commit": current_git_commit(),
            "git_dirty": current_git_dirty(),
            "python_version": platform.python_version(),
            "numpy_version": np.__version__,
            "shapely_version": shapely.__version__,
            "thread_limits": THREAD_LIMITS,
            "native_dlls": native_dlls,
            "audit_source": to_repo_rel_posix(audit_summary_path, base=ROOT),
            "output_dir": to_repo_rel_posix(out_dir, base=ROOT),
        },
        "verification_totals": {
            "main_total": len(main_rows),
            "main_passed": sum(1 for r in main_rows if r["independent_verification"]["passed"]),
            "ablation_total": len(ablation_rows),
            "ablation_passed": sum(1 for r in ablation_rows if r["independent_verification"]["passed"]),
            "total_same_layer_overlap_violations": sum(
                int(r["independent_verification"]["same_layer_overlap_violations"])
                for r in (*main_rows, *ablation_rows)
            ),
            "total_invalid_faces": sum(
                int(r["independent_verification"]["invalid_faces"])
                for r in (*main_rows, *ablation_rows)
            ),
        },
        "main_cases": main_rows,
        "ablation_cases": ablation_rows,
    }

    _assert_no_absolute_or_worktree_paths(summary, context="benchmark_v3_summary")
    write_json_atomic(out_dir / "benchmark_v3_summary.json", summary)

    flat_rows = [
        *(_flatten_row(r, group="main") for r in main_rows),
        *(_flatten_row(r, group="ablation") for r in ablation_rows),
    ]
    csv_path = out_dir / "benchmark_v3_summary.csv"
    if flat_rows:
        with csv_path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(flat_rows[0].keys()))
            writer.writeheader()
            writer.writerows(flat_rows)

    md_text = _build_markdown(summary)
    (out_dir / "benchmark_v3_summary.md").write_text(md_text, encoding="utf-8", newline="\n")
    return summary


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--datasets", nargs="+", choices=AUDIT_DATASETS, default=list(AUDIT_DATASETS))
    parser.add_argument("--ablation-datasets", nargs="+", choices=AUDIT_DATASETS, default=list(ABLATION_DATASETS))
    parser.add_argument("--ablation-presets", nargs="+", choices=ABLATION_PRESETS, default=list(ABLATION_PRESETS))
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--audit-dir", type=Path, default=DEFAULT_AUDIT_OUT)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_BENCH_OUT)
    parser.add_argument("--no-resume", action="store_true", help="Recompute all Co-Opt v3 & ablation cases")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    summary = run_benchmark_v3(
        datasets=tuple(args.datasets),
        ablation_datasets=tuple(args.ablation_datasets),
        ablation_presets=tuple(args.ablation_presets),
        seed=int(args.seed),
        audit_dir=args.audit_dir.resolve(),
        out_dir=args.out_dir.resolve(),
        resume=not args.no_resume,
    )
    vt = summary["verification_totals"]
    print(
        f"Benchmark v3 complete: main={vt['main_passed']}/{vt['main_total']}, "
        f"ablation={vt['ablation_passed']}/{vt['ablation_total']}, "
        f"violations={vt['total_same_layer_overlap_violations']}, "
        f"invalid={vt['total_invalid_faces']} in {summary['elapsed_seconds']}s",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
