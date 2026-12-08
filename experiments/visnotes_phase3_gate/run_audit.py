"""Programmatic Phase 3 (2026-12-14 Go/No-Go Gate) audit for research_plan_revision.md §4.2."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import statistics
from typing import Any


DEFAULT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT = Path("results/experiments/visnotes_phase3_gate/audit.json")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _rel(root: Path, path: Path) -> str:
    try:
        return path.resolve().relative_to(root.resolve()).as_posix()
    except ValueError:
        return path.as_posix()


def _index_aggregated(summary_data: dict[str, Any]) -> dict[tuple[str, str], dict[str, Any]]:
    return {
        (row["input"], row["condition"]): row
        for row in summary_data.get("aggregated", [])
    }


def _audit_criterion_1(
    root: Path,
    bench_summary: dict[str, Any],
    bench_report_text: str,
    agg: dict[tuple[str, str], dict[str, Any]],
) -> dict[str, Any]:
    """Audit Criterion 1: C1-C++ CSR proj35_4dir speed, max_dir FP reduction, TP/FP & 4-dir stats."""
    cpp_path = root / "native/compact_search.cpp"
    solver_path = root / "solve_layers_compact.py"
    cpp_text = cpp_path.read_text(encoding="utf-8") if cpp_path.is_file() else ""
    solver_text = solver_path.read_text(encoding="utf-8") if solver_path.is_file() else ""

    cpp_has_csr_proj = (
        "proj_adj_offsets" in cpp_text
        and "proj_table" in cpp_text
        and "d_proj_sum" in cpp_text
    )
    solver_has_strtree_and_folding = (
        "extract_overlaps_strtree" in solver_text
        and "180-deg reflection symmetry" in solver_text
        and "STRtree" in solver_text
    )

    cases = bench_summary.get("cases", [])
    compact_cases = [c for c in cases if c.get("solver") == "solve_layers_compact.py"]
    native_backend_cases = [
        c for c in compact_cases
        if "--backend" in (c.get("command") or []) and "native" in (c.get("command") or [])
    ]

    masuta_base = agg[("cleaned_masuta_separated", "base_3d")]
    masuta_w10 = agg[("cleaned_masuta_separated", "proj35_4dir_w10")]
    masuta_search_s = masuta_w10["metrics"]["search_elapsed_seconds"]["median"]
    masuta_preproc_s = masuta_w10["metrics"]["preprocessing_seconds"]["median"]
    masuta_wall_s = masuta_w10["metrics"]["wall_seconds"]["median"]

    per_input_comparison: list[dict[str, Any]] = []
    ratios_mean_nonzero: list[float] = []
    ratios_max_nonzero: list[float] = []
    ratios_mean_ge5: list[float] = []
    ratios_max_ge5: list[float] = []

    for inp_name in bench_summary.get("inputs", {}):
        base_row = agg.get((inp_name, "base_3d"))
        w10_row = agg.get((inp_name, "proj35_4dir_w10"))
        if not base_row or not w10_row:
            continue
        base_mean = base_row["proj35_4dir"]["mean_fp"]["median"]
        w10_mean = w10_row["proj35_4dir"]["mean_fp"]["median"]
        base_max = base_row["proj35_4dir"]["max_fp"]["median"]
        w10_max = w10_row["proj35_4dir"]["max_fp"]["median"]
        base_p = base_row["metrics"]["pillar_penetration_count"]["median"]
        w10_p = w10_row["metrics"]["pillar_penetration_count"]["median"]

        ratio_mean = (w10_mean / base_mean) if base_mean > 0 else None
        ratio_max = (w10_max / base_max) if base_max > 0 else None
        if ratio_mean is not None and ratio_max is not None:
            ratios_mean_nonzero.append(ratio_mean)
            ratios_max_nonzero.append(ratio_max)
        if base_mean >= 5.0 and ratio_mean is not None and ratio_max is not None:
            ratios_mean_ge5.append(ratio_mean)
            ratios_max_ge5.append(ratio_max)

        per_input_comparison.append(
            {
                "input": inp_name,
                "base_mean_fp": base_mean,
                "w10_mean_fp": w10_mean,
                "mean_fp_ratio": ratio_mean,
                "base_max_dir_fp": base_max,
                "w10_max_dir_fp": w10_max,
                "max_dir_fp_ratio": ratio_max,
                "base_P_z": base_p,
                "w10_P_z": w10_p,
                "w10_search_median_s": w10_row["metrics"]["search_elapsed_seconds"]["median"],
            }
        )

    tp_fp_keys = (
        "mean_fp", "max_fp", "min_fp", "std_fp", "mean_tp",
        "az45_fp", "az135_fp", "az225_fp", "az315_fp",
        "az45_tp", "az135_tp", "az225_tp", "az315_tp",
    )
    cases_with_full_tp_fp = sum(
        1
        for c in cases
        if all(k in (c.get("proj35_4dir") or {}) for k in tp_fp_keys)
        and "projected_crossing_tp" in ((c.get("projections") or {}).get("35") or {})
        and "projected_crossing_fp" in ((c.get("projections") or {}).get("35") or {})
    )
    report_has_tp_fp_and_4dir = (
        "35° TP / FP" in bench_report_text
        and "35° 4方位 FP (45 / 135 / 225 / 315)" in bench_report_text
        and "35° 4方位 FP 平均" in bench_report_text
        and "`max_dir` FP" in bench_report_text
        and "35° 4方位 SD" in bench_report_text
    )

    cross_median_max_nonzero = statistics.median(ratios_max_nonzero)
    cross_median_mean_nonzero = statistics.median(ratios_mean_nonzero)
    cross_median_max_ge5 = statistics.median(ratios_max_ge5)
    cross_median_mean_ge5 = statistics.median(ratios_mean_ge5)

    checks = {
        "cpp_csr_proj_implemented": cpp_has_csr_proj,
        "python_strtree_and_180deg_folding_implemented": solver_has_strtree_and_folding,
        "all_compact_cases_used_native_backend": len(compact_cases) > 0 and len(native_backend_cases) == len(compact_cases),
        "cleaned_masuta_search_le_2s": masuta_search_s <= 2.0,
        "cleaned_masuta_max_dir_reduced": masuta_w10["proj35_4dir"]["max_fp"]["median"] < masuta_base["proj35_4dir"]["max_fp"]["median"],
        "cross_dataset_max_dir_reduced": cross_median_max_nonzero < 1.0 and cross_median_max_ge5 < 1.0,
        "all_344_cases_have_tp_fp_and_4dir_stats": cases_with_full_tp_fp == len(cases) and len(cases) == 344,
        "bench_report_outputs_tp_fp_and_4dir_tables": report_has_tp_fp_and_4dir,
    }

    return {
        "id": "criterion_1_c1_cpp",
        "title": "C1-C++ 達成（CSR 差分・STRtree・実用速度・max_dir FP 削減・TP/FP 分離統計）",
        "status": "PASS" if all(checks.values()) else "FAIL",
        "checks": checks,
        "metrics": {
            "compact_case_count": len(compact_cases),
            "native_backend_case_count": len(native_backend_cases),
            "cases_with_tp_fp_and_4dir_stats": cases_with_full_tp_fp,
            "cleaned_masuta_separated": {
                "search_elapsed_median_s": masuta_search_s,
                "preprocessing_median_s": masuta_preproc_s,
                "wall_median_s": masuta_wall_s,
                "base_3d_mean_fp": masuta_base["proj35_4dir"]["mean_fp"]["median"],
                "proj35_4dir_w10_mean_fp": masuta_w10["proj35_4dir"]["mean_fp"]["median"],
                "base_3d_max_dir_fp": masuta_base["proj35_4dir"]["max_fp"]["median"],
                "proj35_4dir_w10_max_dir_fp": masuta_w10["proj35_4dir"]["max_fp"]["median"],
            },
            "cross_dataset_nonzero_fp_count": len(ratios_max_nonzero),
            "cross_dataset_nonzero_mean_fp_ratio_median": cross_median_mean_nonzero,
            "cross_dataset_nonzero_max_dir_fp_ratio_median": cross_median_max_nonzero,
            "cross_dataset_ge5_fp_count": len(ratios_max_ge5),
            "cross_dataset_ge5_mean_fp_ratio_median": cross_median_mean_ge5,
            "cross_dataset_ge5_max_dir_fp_ratio_median": cross_median_max_ge5,
            "per_input_base_vs_w10": per_input_comparison,
        },
        "evidence_paths": [
            "native/compact_search.cpp",
            "solve_layers_compact.py",
            "results/experiments/visnotes_final_bench_01/summary.json",
            "results/experiments/visnotes_final_bench_01/report.md",
        ],
    }


def _audit_criterion_2(root: Path, milp_summary: dict[str, Any]) -> dict[str, Any]:
    """Audit Criterion 2: Enhanced MILP P(z) linearization, cuts, root LP > 0, gap <= 30%."""
    exact_path = root / "experiments/visnotes_exact.py"
    exact_text = exact_path.read_text(encoding="utf-8") if exact_path.is_file() else ""
    has_cgl_and_cuts = (
        "maximal_cliques" in exact_text
        and "max_clique_size_induced" in exact_text
        and "cgl" in exact_text
        and "penetration" in exact_text
    )

    rows = milp_summary.get("rows", [])
    by_key = {(r["dataset"], r["condition"]): r for r in rows}

    small_exact_datasets = ("four-path", "five-cycle", "six-mixed")
    small_exact_rows = [by_key.get((ds, "enh_cgl_g025_p4")) for ds in small_exact_datasets]
    small_exact_optimal = all(
        r is not None
        and r["solver_relative_gap"] == 0.0
        and r["certified_gap_vs_best_ub"] <= 1e-12
        and r["elapsed_seconds"] <= 600.0
        for r in small_exact_rows
    )

    hema_leg = by_key.get(("organ_hematolymphoid", "legacy_ext_g0"))
    hema_enh = by_key.get(("organ_hematolymphoid", "enh_cgl_g025_incl"))
    hema_p4 = by_key.get(("organ_hematolymphoid", "enh_cgl_g025_proj4"))
    uro_leg = by_key.get(("organ_urologic", "legacy_ext_g0"))
    uro_enh = by_key.get(("organ_urologic", "enh_cgl_g025_incl"))
    uro_p4 = by_key.get(("organ_urologic", "enh_cgl_g025_proj4"))
    gyn_leg = by_key.get(("organ_gynecologic", "legacy_ext_g0"))
    gyn_enh = by_key.get(("organ_gynecologic", "enh_cgl_g025_incl"))
    tpami_leg = by_key.get(("dblp_tpami", "legacy_ext_g0"))
    tpami_enh = by_key.get(("dblp_tpami", "enh_cgl_g025_incl"))
    tpami_p4 = by_key.get(("dblp_tpami", "enh_cgl_g025_proj4"))

    checks = {
        "visnotes_exact_has_cgl_penetration_and_clique_cuts": has_cgl_and_cuts,
        "small_instances_exact_optimal_with_proj4": small_exact_optimal,
        "hematolymphoid_root_lp_nonzero_and_solver_and_cert_gap_le_30pct": (
            hema_leg is not None
            and hema_enh is not None
            and hema_p4 is not None
            and hema_leg["root_lp_bound"] < 0.01
            and hema_enh["root_lp_bound"] > 50.0
            and hema_enh["solver_relative_gap"] <= 0.30
            and hema_enh["certified_gap_vs_best_ub"] <= 0.30
            and hema_p4["certified_gap_vs_best_ub"] <= 0.30
        ),
        "urologic_and_gynecologic_cert_gap_le_30pct_within_90s": (
            uro_enh is not None
            and uro_p4 is not None
            and gyn_enh is not None
            and uro_enh["root_lp_bound"] > 100.0
            and uro_enh["certified_gap_vs_best_ub"] <= 0.30
            and uro_p4["certified_gap_vs_best_ub"] <= 0.30
            and gyn_enh["root_lp_bound"] > 100.0
            and gyn_enh["certified_gap_vs_best_ub"] <= 0.30
        ),
        "dblp_tpami_solver_and_cert_gap_le_5pct": (
            tpami_leg is not None
            and tpami_enh is not None
            and tpami_p4 is not None
            and tpami_leg["root_lp_bound"] == 0.0
            and tpami_enh["root_lp_bound"] > 20.0
            and tpami_enh["solver_relative_gap"] <= 0.05
            and tpami_enh["certified_gap_vs_best_ub"] <= 0.05
            and tpami_p4["certified_gap_vs_best_ub"] <= 0.05
        ),
    }

    summary_rows = [
        {
            "dataset": r["dataset"],
            "E": r["E"],
            "condition": r["condition"],
            "root_lp_bound": r["root_lp_bound"],
            "lower_bound": r["lower_bound"],
            "milp_primal_ub": r["milp_primal_ub"],
            "best_known_ub": r["best_known_ub"],
            "solver_relative_gap": r["solver_relative_gap"],
            "certified_gap_vs_best_ub": r["certified_gap_vs_best_ub"],
            "elapsed_seconds": r["elapsed_seconds"],
        }
        for r in rows
    ]

    return {
        "id": "criterion_2_milp_exact",
        "title": "MILP 強化達成（P(z) 線形化・有効不等式・root LP 非零化・gap <= 30%）",
        "status": "PASS" if all(checks.values()) else "FAIL",
        "checks": checks,
        "metrics": {
            "total_probe_rows": len(rows),
            "rows": summary_rows,
        },
        "evidence_paths": [
            "experiments/visnotes_exact.py",
            "results/experiments/visnotes_milp_probe_01/summary.json",
        ],
    }


def _audit_criterion_3(
    root: Path,
    manifest: dict[str, Any],
    bench_summary: dict[str, Any],
    hg_summary: dict[str, Any],
) -> dict[str, Any]:
    """Audit Criterion 3: Public datasets XY freeze, STRtree preprocessing, full 344/344 benchmark."""
    required_public = ("dblp_tvcg", "dblp_tor_2020", "dblp_thms_2023", "dblp_tpami_2020")
    new_hg_keys = ("dblp_tor_2020.json", "dblp_thms_2023.json", "dblp_tpami_2020.json")

    hg_datasets = hg_summary.get("datasets", {})
    hg_frozen_ok = True
    hg_details: list[dict[str, Any]] = []
    for key in new_hg_keys:
        entry = hg_datasets.get(key)
        if not entry:
            hg_frozen_ok = False
            continue
        data_file = root / entry["path"]
        actual_sha = _sha256(data_file) if data_file.is_file() else None
        sha_match = actual_sha == entry["sha256"]
        policy_ok = entry.get("xy_freeze_policy") == "published_2d_coordinates_frozen_verbatim"
        strtree_bench = entry.get("strtree_benchmark") or {}
        speedup = strtree_bench.get("speedup_vs_bruteforce", 0.0)
        if not (sha_match and policy_ok and speedup > 1.0):
            hg_frozen_ok = False
        hg_details.append(
            {
                "dataset": key,
                "hyperedge_count": entry.get("hyperedge_count"),
                "vertex_count": entry.get("vertex_count"),
                "overlap_count": (entry.get("overlap_bounds") or {}).get("overlap_count"),
                "xy_freeze_policy": entry.get("xy_freeze_policy"),
                "sha256_match": sha_match,
                "strtree_seconds": strtree_bench.get("strtree_seconds"),
                "bruteforce_seconds": strtree_bench.get("bruteforce_seconds"),
                "speedup_vs_bruteforce": speedup,
            }
        )

    manifest_inputs = manifest.get("inputs", {})
    input_sha_matches: dict[str, bool] = {}
    for name, info in manifest_inputs.items():
        fpath = root / info["path"]
        input_sha_matches[name] = fpath.is_file() and _sha256(fpath) == info["input_sha256"]

    cases = bench_summary.get("cases", [])
    verified_cases = [c for c in cases if c.get("status") == "verified"]
    max_overlap_viol = max((c.get("overlap_violation_count", 0) for c in cases), default=-1)
    max_order_viol = max((c.get("order_violation_count", 0) for c in cases), default=-1)

    checks = {
        "required_public_datasets_present": all(k in manifest_inputs for k in required_public),
        "new_hgpolyvis_datasets_frozen_verbatim_with_strtree_speedup": hg_frozen_ok,
        "all_13_input_sha256_match_disk": len(input_sha_matches) == 13 and all(input_sha_matches.values()),
        "benchmark_complete_and_sources_unchanged": (
            bench_summary.get("complete") is True
            and bench_summary.get("sources_unchanged") is True
            and bench_summary.get("interrupted") is False
        ),
        "all_344_cases_verified_with_zero_violations": (
            bench_summary.get("total_cases") == 344
            and len(verified_cases) == 344
            and max_overlap_viol == 0
            and max_order_viol == 0
        ),
    }

    return {
        "id": "criterion_3_public_freeze_and_bench",
        "title": "公開データ凍結・計測完了（dblp_tvcg＋新規公開 3 件凍結・STRtree・全 344 件完走）",
        "status": "PASS" if all(checks.values()) else "FAIL",
        "checks": checks,
        "metrics": {
            "manifest_input_count": len(manifest_inputs),
            "input_sha256_verified_count": sum(1 for v in input_sha_matches.values() if v),
            "total_cases": bench_summary.get("total_cases"),
            "verified_cases": len(verified_cases),
            "elapsed_seconds": bench_summary.get("elapsed_seconds"),
            "max_overlap_violation_count": max_overlap_viol,
            "max_order_violation_count": max_order_viol,
            "hgpolyvis_frozen_datasets": hg_details,
        },
        "evidence_paths": [
            "experiments/visnotes_revision_01/data/hgpolyvis_benchmarks_summary.json",
            "results/experiments/visnotes_final_bench_01/manifest.json",
            "results/experiments/visnotes_final_bench_01/summary.json",
        ],
    }


def _audit_criterion_4(
    root: Path,
    c2_summary: dict[str, Any],
    agg: dict[tuple[str, str], dict[str, Any]],
) -> dict[str, Any]:
    """Audit Criterion 4: C2 safety proof (delta C=0, delta K=0, worsened=0, added_nm=0, min_dist>0)."""
    rows = c2_summary.get("rows", [])
    cases = c2_summary.get("cases", {})
    expected_targets = ("cleaned_masuta_separated", "cleaned_masuta", "dblp_tvcg", "original")

    per_target: list[dict[str, Any]] = []
    all_targets_safe = len(rows) == 4
    output_sha_matches = True

    for row in rows:
        ds = row["dataset"]
        case_ver = (cases.get(ds) or {}).get("verification") or {}
        checks_obj = case_ver.get("checks") or {}
        out_path = root / ((cases.get(ds) or {}).get("report_summary") or {}).get("output_path", "")
        out_sha_ok = out_path.is_file() and _sha256(out_path) == row.get("output_sha256")
        if not out_sha_ok:
            output_sha_matches = False

        row_safe = (
            row.get("passed") is True
            and row.get("c_added") == 0
            and row.get("c_removed") == 0
            and row.get("k_after") == row.get("k_before")
            and row.get("coloring_conflicts") == 0
            and row.get("worsened_faces") == 0
            and row.get("added_nonmember_containments") == 0
            and row.get("min_node_dist_after", 0.0) > 0.0
            and all(checks_obj.values())
            and len(checks_obj) == 7
        )
        if not row_safe:
            all_targets_safe = False

        per_target.append(
            {
                "dataset": ds,
                "passed": row.get("passed"),
                "c_added": row.get("c_added"),
                "c_removed": row.get("c_removed"),
                "k_before": row.get("k_before"),
                "k_after": row.get("k_after"),
                "coloring_conflicts": row.get("coloring_conflicts"),
                "worsened_faces": row.get("worsened_faces"),
                "improved_faces": row.get("improved_faces"),
                "added_nonmember_containments": row.get("added_nonmember_containments"),
                "removed_nonmember_containments": row.get("removed_nonmember_containments"),
                "min_node_dist_before": row.get("min_node_dist_before"),
                "min_node_dist_after": row.get("min_node_dist_after"),
                "output_sha256_match": out_sha_ok,
            }
        )

    tvcg_rep_w10 = agg.get(("dblp_tvcg_c2_repaired", "proj35_4dir_w10"))
    masuta_rep_w10 = agg.get(("cleaned_masuta_separated_c2_repaired", "proj35_4dir_w10"))
    repaired_c1_ok = (
        tvcg_rep_w10 is not None
        and masuta_rep_w10 is not None
        and tvcg_rep_w10["metrics"]["used_layer_count"]["median"] == 10.0
        and tvcg_rep_w10["metrics"]["overlap_violation_count"]["max"] == 0.0
        and masuta_rep_w10["metrics"]["used_layer_count"]["median"] == 40.0
        and masuta_rep_w10["metrics"]["overlap_violation_count"]["max"] == 0.0
    )

    checks = {
        "all_cases_passed_flag_true": c2_summary.get("all_cases_passed") is True,
        "all_4_targets_present": all(t in {r["dataset"] for r in rows} for t in expected_targets),
        "all_4_targets_satisfy_3_constraints_and_separation": all_targets_safe,
        "repaired_layout_sha256_match_disk": output_sha_matches,
        "repaired_inputs_verified_in_final_bench": repaired_c1_ok,
    }

    return {
        "id": "criterion_4_c2_safety",
        "title": "C2 安全性実証完了（退化点分離＋3 制約修復で ΔC=0, ΔK=0, 悪化面=0, 新規包含=0）",
        "status": "PASS" if all(checks.values()) else "FAIL",
        "checks": checks,
        "metrics": {
            "targets": per_target,
            "final_bench_c2_repaired": {
                "dblp_tvcg_c2_repaired_K": tvcg_rep_w10["metrics"]["used_layer_count"]["median"] if tvcg_rep_w10 else None,
                "dblp_tvcg_c2_repaired_w10_max_dir_fp": tvcg_rep_w10["proj35_4dir"]["max_fp"]["median"] if tvcg_rep_w10 else None,
                "cleaned_masuta_separated_c2_repaired_K": masuta_rep_w10["metrics"]["used_layer_count"]["median"] if masuta_rep_w10 else None,
                "cleaned_masuta_separated_c2_repaired_w10_max_dir_fp": masuta_rep_w10["proj35_4dir"]["max_fp"]["median"] if masuta_rep_w10 else None,
            },
        },
        "evidence_paths": [
            "results/experiments/visnotes_c2_repair_01/summary.json",
            "results/experiments/visnotes_final_bench_01/summary.json",
        ],
    }


def _find_first_existing(root: Path, candidates: list[str]) -> Path | None:
    for rel in candidates:
        p = root / rel
        if p.is_file():
            return p
    return None


def _audit_criterion_5(root: Path, c3_data: dict[str, Any]) -> dict[str, Any]:
    """Audit Criterion 5: C3 consistency (pad=0.02*xy_span, local Three.js, counterfactual, Phase 4 items)."""
    html_path = root / "viewer_visnotes.html"
    js_path = root / "viewer_visnotes.js"
    plot_path = root / "experiments/visnotes_final_bench_01/plot_paper_figures.py"
    opt1_path = root / "experiments/visnotes_options_study_01/option1_focus_context.py"
    gen_fig1_path = root / "experiments/visnotes_revision_01/render/generate_fig1_teaser.py"

    html_text = html_path.read_text(encoding="utf-8") if html_path.is_file() else ""
    js_text = js_path.read_text(encoding="utf-8") if js_path.is_file() else ""
    plot_text = plot_path.read_text(encoding="utf-8") if plot_path.is_file() else ""
    opt1_text = opt1_path.read_text(encoding="utf-8") if opt1_path.is_file() else ""
    gen_fig1_text = gen_fig1_path.read_text(encoding="utf-8") if gen_fig1_path.is_file() else ""

    no_external_urls = not bool(re.search(r"https?://", html_text)) and "cdn.jsdelivr.net" not in html_text
    importmap_match = re.search(r'<script\s+type="importmap">\s*(\{.*?\})\s*</script>', html_text, flags=re.DOTALL)
    importmap_local_ok = False
    if importmap_match:
        imports = json.loads(importmap_match.group(1)).get("imports", {})
        importmap_local_ok = (
            imports.get("three") == "./vendor/three/build/three.module.js"
            and imports.get("three/addons/") == "./vendor/three/examples/jsm/"
        )

    vendor_files = (
        root / "vendor/three/build/three.module.js",
        root / "vendor/three/build/three.core.js",
        root / "vendor/three/examples/jsm/controls/OrbitControls.js",
        root / "vendor/three/package.json",
        root / "vendor/three/LICENSE",
    )
    three_pkg = _load_json(root / "vendor/three/package.json") if (root / "vendor/three/package.json").is_file() else {}
    three_bundled_ok = all(p.is_file() for p in vendor_files) and three_pkg.get("name") == "three"

    js_pad_002_ok = (
        "const pad = 0.02;" in js_text
        or ("const ONE_HOP_PAD = 0.02;" in js_text and "const pad = ONE_HOP_PAD;" in js_text)
    )
    pad_unified_ok = (
        js_pad_002_ok
        and "pad_norm=0.02" in plot_text
        and "pad_norm: float = 0.02" in opt1_text
        and "pad_norm: float = 0.02" in gen_fig1_text
        and c3_data.get("pad_norm") == 0.02
    )

    datasets_c3 = c3_data.get("datasets", {})
    tvcg_c3 = datasets_c3.get("dblp_tvcg", {})
    masuta_c3 = datasets_c3.get("cleaned_masuta_separated", {})

    tvcg_1hop_count_ok = (
        tvcg_c3.get("focus_edge_count") == 12
        and tvcg_c3.get("context_edge_count") == 75
        and tvcg_c3.get("local_edge_count") == 87
    )

    tvcg_mm_w10 = ((tvcg_c3.get("mental_map_by_condition") or {}).get("proj35_4dir_w10") or {}).get("summary") or {}
    masuta_mm_w10 = ((masuta_c3.get("mental_map_by_condition") or {}).get("proj35_4dir_w10") or {}).get("summary") or {}

    counterfactual_ok = (
        tvcg_mm_w10.get("global_local_exact_z_match_rate") == 1.0
        and tvcg_mm_w10.get("global_context_exact_z_match_rate") == 1.0
        and tvcg_mm_w10.get("global_max_abs_z_shift") == 0
        and tvcg_mm_w10.get("independent_local_mean_z_match_rate", 1.0) < 0.5
        and masuta_mm_w10.get("global_local_exact_z_match_rate") == 1.0
        and masuta_mm_w10.get("global_context_exact_z_match_rate") == 1.0
        and masuta_mm_w10.get("global_max_abs_z_shift") == 0
        and masuta_mm_w10.get("independent_max_abs_z_shift", 0) >= 30
        and all(row.get("xy_preservation_pct") == 100.0 and row.get("membership_preserved") is True for row in tvcg_c3.get("rows", []))
        and all(row.get("xy_preservation_pct") == 100.0 and row.get("membership_preserved") is True for row in masuta_c3.get("rows", []))
    )

    fig_dir = root / "results/experiments/visnotes_final_bench_01/figures"
    required_figures = [
        fig_dir / "fig1_teaser_1hop.png",
        fig_dir / "fig1_teaser_1hop.pdf",
        fig_dir / "fig2_viewpoint_4dir.png",
        fig_dir / "fig2_viewpoint_4dir.pdf",
        fig_dir / "fig3_xy_z_paradox_c2_repair.png",
        fig_dir / "fig3_xy_z_paradox_c2_repair.pdf",
        fig_dir / "fig4_viewer_case_study.png",
        fig_dir / "fig4_viewer_case_study.pdf",
        fig_dir / "fig5_eval_milp_strtree.png",
        fig_dir / "fig5_eval_milp_strtree.pdf",
        fig_dir / "viewer_dblp_v103_compare.png",
        fig_dir / "viewer_masuta_sep_v90_compare.png",
        fig_dir / "viewer_organ_uro_v1_compare.png",
    ]
    all_figures_exist = all(p.is_file() for p in required_figures)

    # Phase 4 deliverables (paper-writer & video-maker)
    paper_pdf = _find_first_existing(
        root,
        ["paper/build/main.pdf", "paper/main.pdf", "paper/visnotes.pdf", "paper/paper.pdf"],
    )
    if paper_pdf is None and (root / "paper").is_dir():
        pdfs = sorted((root / "paper").rglob("*.pdf"))
        paper_pdf = pdfs[0] if pdfs else None

    video_file = _find_first_existing(
        root,
        [
            "paper/video/visnotes_supplemental_1min.mp4",
            "paper/supplemental_video.mp4",
            "paper/video.mp4",
            "results/experiments/visnotes_final_bench_01/supplemental_video.mp4",
        ],
    )
    if video_file is None:
        for base_dir in (root / "paper", root / "video"):
            if base_dir.is_dir():
                vids = sorted([*base_dir.rglob("*.mp4"), *base_dir.rglob("*.webm"), *base_dir.rglob("*.mkv")])
                if vids:
                    video_file = vids[0]
                    break

    engineering_checks = {
        "pad_002_xy_span_unified": pad_unified_ok,
        "dblp_tvcg_1hop_87_edges_consistent": tvcg_1hop_count_ok,
        "viewer_offline_no_external_urls": no_external_urls,
        "viewer_importmap_points_to_vendor_three": importmap_local_ok,
        "vendor_three_bundle_complete": three_bundled_ok,
        "c3_counterfactual_xy100_and_mental_map_verified": counterfactual_ok,
        "paper_figures_1_to_5_and_viewer_screenshots_exist": all_figures_exist,
    }
    phase4_checks = {
        "six_page_paper_pdf_present": paper_pdf is not None,
        "one_minute_supplemental_video_present": video_file is not None,
    }

    if all(engineering_checks.values()) and all(phase4_checks.values()):
        status = "PASS"
    elif all(engineering_checks.values()):
        status = "PENDING_PHASE4_DELIVERABLES"
    else:
        status = "FAIL"

    return {
        "id": "criterion_5_c3_consistency",
        "title": "C3 整合完了（pad=0.02 統一・Three.js 同梱・1-hop 反実仮想比較・6p PDF & 1分動画確認）",
        "status": status,
        "engineering_and_figures_status": "PASS" if all(engineering_checks.values()) else "FAIL",
        "phase4_deliverables_status": "PASS" if all(phase4_checks.values()) else "PENDING",
        "checks": {**engineering_checks, **phase4_checks},
        "metrics": {
            "three_version": three_pkg.get("version"),
            "dblp_tvcg_hub103_local_edges": tvcg_c3.get("local_edge_count"),
            "dblp_tvcg_mental_map_w10": tvcg_mm_w10,
            "cleaned_masuta_separated_mental_map_w10": masuta_mm_w10,
            "paper_pdf_path": _rel(root, paper_pdf) if paper_pdf else None,
            "supplemental_video_path": _rel(root, video_file) if video_file else None,
        },
        "evidence_paths": [
            "viewer_visnotes.html",
            "viewer_visnotes.js",
            "vendor/three/package.json",
            "results/experiments/visnotes_final_bench_01/c3_counterfactual.json",
            "results/experiments/visnotes_final_bench_01/figures/",
        ],
    }


def run_audit(root: Path, output_path: Path) -> dict[str, Any]:
    """Run full Phase 3 Go/No-Go audit against frozen repository artifacts."""
    manifest = _load_json(root / "results/experiments/visnotes_final_bench_01/manifest.json")
    bench_summary = _load_json(root / "results/experiments/visnotes_final_bench_01/summary.json")
    bench_report_text = (root / "results/experiments/visnotes_final_bench_01/report.md").read_text(encoding="utf-8")
    c3_data = _load_json(root / "results/experiments/visnotes_final_bench_01/c3_counterfactual.json")
    milp_summary = _load_json(root / "results/experiments/visnotes_milp_probe_01/summary.json")
    c2_summary = _load_json(root / "results/experiments/visnotes_c2_repair_01/summary.json")
    hg_summary = _load_json(root / "experiments/visnotes_revision_01/data/hgpolyvis_benchmarks_summary.json")

    agg = _index_aggregated(bench_summary)

    c1 = _audit_criterion_1(root, bench_summary, bench_report_text, agg)
    c2 = _audit_criterion_2(root, milp_summary)
    c3 = _audit_criterion_3(root, manifest, bench_summary, hg_summary)
    c4 = _audit_criterion_4(root, c2_summary, agg)
    c5 = _audit_criterion_5(root, c3_data)

    criteria = [c1, c2, c3, c4, c5]
    core_1_to_4_pass = all(c["status"] == "PASS" for c in (c1, c2, c3, c4))
    c5_eng_pass = c5["engineering_and_figures_status"] == "PASS"
    c5_full_pass = c5["status"] == "PASS"

    if core_1_to_4_pass and c5_full_pass:
        overall_decision = "GO"
        phase3_gate_summary = "All 5 Go/No-Go criteria fully satisfied."
    elif core_1_to_4_pass and c5_eng_pass:
        overall_decision = "GO_FOR_PHASE4_PENDING_PDF_AND_VIDEO"
        phase3_gate_summary = (
            "Criteria 1-4 and Criterion 5 engineering/viewer/figures/counterfactual checks PASS; "
            "Criterion 5 Phase 4 deliverables (6p PDF & 1-min video) remain pending until paper-writer and video-maker complete."
        )
    else:
        overall_decision = "NO_GO"
        phase3_gate_summary = "One or more core technical criteria failed."

    audit_result = {
        "experiment_id": "visnotes_phase3_gate",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "plan_reference": "research_plan_revision.md §4.2 (2026-12-14 Go/No-Go Gate)",
        "overall_decision": overall_decision,
        "core_technical_criteria_1_to_4_passed": core_1_to_4_pass,
        "criterion_5_engineering_and_figures_passed": c5_eng_pass,
        "criterion_5_phase4_deliverables_passed": c5_full_pass,
        "summary": phase3_gate_summary,
        "criteria": criteria,
    }

    out_abs = output_path if output_path.is_absolute() else (root / output_path)
    out_abs.parent.mkdir(parents=True, exist_ok=True)
    out_abs.write_text(json.dumps(audit_result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return audit_result


def main() -> int:
    parser = argparse.ArgumentParser(description="Programmatic Phase 3 Go/No-Go audit for VisNotes.")
    parser.add_argument("--root", type=Path, default=DEFAULT_ROOT, help="Repository/worktree root.")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT, help="Output audit.json path.")
    parser.add_argument("--require-full-phase4", action="store_true", help="Exit nonzero unless Phase 4 PDF/video also pass.")
    args = parser.parse_args()

    result = run_audit(args.root.resolve(), args.output)
    print(json.dumps(
        {
            "overall_decision": result["overall_decision"],
            "criteria": {c["id"]: c["status"] for c in result["criteria"]},
        },
        indent=2,
        ensure_ascii=False,
    ))
    if result["overall_decision"] == "NO_GO":
        return 1
    if args.require_full_phase4 and result["overall_decision"] != "GO":
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
