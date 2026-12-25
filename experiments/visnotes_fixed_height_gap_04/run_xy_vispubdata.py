#!/usr/bin/env python3
"""visnotes_fixed_height_gap_04: vispubdata_2010_2021_lcc RQ-XY Pilot Completion.

Completes the single case skipped by the soft deadline guard in
visnotes_fixed_height_gap_03/xy_pilot:
  - Dataset: vispubdata_2010_2021_lcc (seed=0)
  - Variant: free_aref_cap ONLY (kappa = 1.5, default GoldilocksCoLayoutConfig
    weights; free_aref_rebal omitted as instructed because gap_03 showed
    equivalent/worse NO-GO behavior).
  - Evaluation: core_fast under normalized_fh_wf_deff @ H_ref with BOTH:
      * wf_ctrl: (beta_pil=0.25, beta_reg=0.0, alpha_min=0.45, alpha_max=2.25)
      * wf_best: (beta_pil=0.25, beta_reg=2.0, alpha_min=0.45, alpha_max=2.25)
    using full-width 0.20H sliding band windows, compared against existing
    saved baseline layouts (greedy_firstfit, proposed_fixedxy, proposed_free).

Reuses read-only helpers from visnotes_fixed_height_gap_03/run_xy_anchor_pilot.py
and core_fast.py without modifying gap_01, gap_03, goldilocks_bench_01,
visnotes_goldilocks_co_layout.py, visnotes_visibility.py, or original data.
Strictly single-threaded BLAS and sequential execution (max_workers=1).
Primary evaluation CSV/JSON exclude B_phys, ink_ratio_35, b_int, b_unit_h, and
pillar_ink_length_35.
"""

from __future__ import annotations

import os

THREAD_LIMITS = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "BLIS_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
}
for _env_k, _env_v in THREAD_LIMITS.items():
    os.environ[_env_k] = _env_v

import argparse
import csv
from datetime import datetime, timezone
import gc
import json
from pathlib import Path
import platform
import sys
import time
from typing import Any

import numpy as np
import scipy
import shapely

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import experiments.visnotes_goldilocks_co_layout as glc
from experiments.visnotes_fixed_height_gap_01.fixed_height_core import (
    DEFAULT_ALPHA_MAX,
    DEFAULT_ALPHA_MIN,
    audit_invariant_4_prime,
    compute_s_factor,
)
from experiments.visnotes_fixed_height_gap_03 import core_fast as cf
from experiments.visnotes_fixed_height_gap_03 import run_xy_anchor_pilot as rxp
from experiments.visnotes_readability_metrics import (
    compute_canvas_coverage_metrics,
    compute_shape_quality_metrics,
    evaluate_goldilocks_fairness,
)
from experiments.visnotes_visibility import (
    count_overlap_violations,
    extract_layers,
    extract_overlaps_independent,
)
from native.co_unfold_kernel import DEFAULT_LIBRARY as DEFAULT_KERNEL_LIBRARY

EXPERIMENT_ID = "visnotes_fixed_height_gap_04"
SUB_NAME = "xy_vispubdata"
DATASET_KEY = "vispubdata_2010_2021_lcc"
VARIANT = "free_aref_cap"
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / EXPERIMENT_ID / SUB_NAME
EXPECTED_BRANCH = "feat/visnotes-fixed-height-gap-04"
BASELINE_DLL_SHA256 = "91f7222ee6583cdb905515ebbf0a16a19c52543179ec1d913d46a5e5505fbfb4"

WF_PROFILES: tuple[tuple[str, float, float, float], ...] = (
    ("wf_ctrl", 0.25, 0.0, DEFAULT_ALPHA_MIN),
    ("wf_best", 0.25, 2.0, DEFAULT_ALPHA_MIN),
)

FORBIDDEN_EVAL_COLS: frozenset[str] = frozenset(
    {"b_phys", "ink_ratio_35", "b_int", "b_unit_h", "pillar_ink_length_35"}
)


def _solve_free_aref_cap(
    spec: rxp.PilotDatasetSpec,
    *,
    raw_data: dict[str, Any],
    base: dict[str, Any],
    out_dir: Path,
    kappa: float,
    seed: int,
    t_outer: int,
    z_budget_final: int,
    git_meta: dict[str, Any],
    dll_sha256: str,
    cmd_str: str,
    resume: bool,
) -> dict[str, Any]:
    """Run vispubdata_2010_2021_lcc free_aref_cap (seed=0) sequentially."""
    layout_path = out_dir / "layouts" / f"{DATASET_KEY}_{VARIANT}_seed{seed}.json"
    run_path = out_dir / "runs" / f"{DATASET_KEY}_{VARIANT}_seed{seed}.json"
    if resume and layout_path.exists() and run_path.exists():
        print(f"[resume] reusing solved {layout_path}", flush=True)
        return json.loads(run_path.read_text(encoding="utf-8"))

    k_ref = int(base["k_ref"])
    delta_ref = float(base["delta_ref"])
    cfg = rxp._build_variant_cfg(
        VARIANT,
        seed=seed,
        t_outer=t_outer,
        z_budget_final=z_budget_final,
        library_path=str(DEFAULT_KERNEL_LIBRARY),
    )

    print(
        f"[solve] starting {DATASET_KEY}/{VARIANT} seed={seed} kappa={kappa} "
        f"k_ref={k_ref} delta_ref={delta_ref:.6f} ...",
        flush=True,
    )
    t0 = time.perf_counter()
    with rxp._patched_free_a_max(kappa):
        layout, rep = glc.solve_goldilocks_co_layout(
            raw_data, cfg, k_ref=k_ref, delta_vis=delta_ref
        )
    wall_sec = time.perf_counter() - t0

    # Save layout immediately before post-hoc audits so results are never lost.
    rxp._write_json_atomic(layout_path, layout)

    layers_arr = extract_layers(layout)
    indep_ov = extract_overlaps_independent(layout)
    ov_viol = int(count_overlap_violations(layout, layers_arr, overlaps=indep_ov))
    fair = evaluate_goldilocks_fairness(
        raw_data,
        layout,
        layers=layers_arr,
        mode="free",
        tau=None,
        k_ref=k_ref,
        delta_vis=delta_ref,
    )
    shape = compute_shape_quality_metrics(layout, normalize_canvas="auto")
    cov = compute_canvas_coverage_metrics(layout, normalize_canvas="auto")
    xy_stats = rxp._compute_xy_size_stats(raw_data, layout, kappa=kappa)
    heights_arr = np.asarray(layout.get("layer_heights", []), dtype=np.float64)
    order_viol = int(np.count_nonzero(np.diff(heights_arr) <= 0.0)) if len(heights_arr) >= 2 else 0
    k_used = int(len(np.unique(layers_arr))) if len(layers_arr) else 0
    k_span = int(layers_arr.max()) + 1 if len(layers_arr) else 0

    p1 = rep.get("phase1", {}) if isinstance(rep.get("phase1"), dict) else {}
    p4 = rep.get("phase4", {}) if isinstance(rep.get("phase4"), dict) else {}
    weights_used = {k: float(getattr(cfg, k)) for k in rxp.DEFAULT_WEIGHT_SNAPSHOT}

    rec: dict[str, Any] = {
        "schema_version": 1,
        "experiment_id": EXPERIMENT_ID,
        "sub_task": SUB_NAME,
        "recorded_utc": datetime.now(timezone.utc).isoformat(),
        "dataset": DATASET_KEY,
        "variant": VARIANT,
        "seed": seed,
        "kappa": kappa,
        "weights_used": weights_used,
        "input_path": str(spec.input_path),
        "input_sha256": rxp._file_sha256(spec.input_path),
        "layout_path": str(layout_path),
        "layout_sha256": rxp._file_sha256(layout_path),
        "k_ref": k_ref,
        "delta_ref": delta_ref,
        "t_outer": t_outer,
        "z_budget_final": z_budget_final,
        "elapsed_sec": float(rep.get("elapsed_seconds", wall_sec)),
        "wall_sec": float(wall_sec),
        "used_layers": k_used,
        "num_layers": k_span,
        "total_overlaps": int(len(indep_ov)),
        "overlap_violation_count": ov_viol,
        "height_order_violation_count": order_viol,
        "self_intersection_count": int(shape["self_intersection_count"]),
        "fairness_passed": bool(fair["passed"]),
        "fairness_violations": list(fair["violations"]),
        "kkt_max_residual": float(rxp._extract_kkt(rep)),
        "r_med_pt": float(shape["median_radius_pt"]),
        "theta_p10_deg": float(shape["min_angle_p10_deg"]),
        "cov_canvas": float(cov["canvas_coverage_ratio"]),
        "empty_cell_ratio_16x16": float(cov["empty_cell_ratio_16x16"]),
        "xy_stats": xy_stats,
        "phase1_source": p1.get("source"),
        "outer_history": rep.get("outer_history"),
        "phase4_summary": {
            "c3_accepted": p4.get("c3_accepted"),
            "c3_blend": p4.get("c3_blend"),
            "c3_repair": p4.get("c3_repair"),
        },
        "git_branch": git_meta["git_branch"],
        "git_commit": git_meta["git_commit"],
        "git_dirty": bool(git_meta["git_dirty"]),
        "dll_sha256": dll_sha256,
        "command": cmd_str,
    }
    rxp._write_json_atomic(run_path, rec)
    print(
        f"[solve] DONE {DATASET_KEY}/{VARIANT} K={k_used} "
        f"r={rec['r_med_pt']:.3f}pt r/r*={xy_stats.get('r_med_over_rstar_med', 0.0):.3f} "
        f"medA={xy_stats.get('med_area_ratio_vs_input', 0.0):.2f}x "
        f"cap_ex={xy_stats.get('cap_exceeded_count')} fair={rec['fairness_passed']} "
        f"ov={ov_viol} si={rec['self_intersection_count']} "
        f"p1={rec['phase1_source']} ({rec['elapsed_sec']:.1f}s)",
        flush=True,
    )
    del layout, rep
    gc.collect()
    return rec


def _score_all_methods(
    *,
    raw_data: dict[str, Any],
    base: dict[str, Any],
    pilot_rec: dict[str, Any],
    kappa: float,
    out_dir: Path,
) -> list[dict[str, Any]]:
    """Score greedy_firstfit, proposed_fixedxy, proposed_free, and free_aref_cap under wf_ctrl & wf_best."""
    k_ref = int(base["k_ref"])
    delta_ref = float(base["delta_ref"])
    h_ref = float(base["h_ref"])

    entries: list[tuple[str, Path, bool]] = [
        (mk, Path(base["baseline_paths"][mk]), True) for mk in rxp.BASELINE_METHODS
    ]
    entries.append((VARIANT, Path(pilot_rec["layout_path"]), False))

    rows: list[dict[str, Any]] = []
    for mk, layout_path, is_baseline in entries:
        t_lay = time.perf_counter()
        layout = json.loads(layout_path.read_text(encoding="utf-8"))
        layout_sha = rxp._file_sha256(layout_path)
        z = extract_layers(layout)
        k_val = int(z.max()) + 1 if len(z) else 0
        k_used = int(len(np.unique(z))) if len(z) else 0
        sc = compute_s_factor(k_val, h_ref, delta_ref)
        s_val = float(sc["s_factor"])
        d_eff = float(sc["delta_eff"])
        exp_h_phys = float(sc["expected_total_height_phys"])

        print(f"[score] building ctx/cong for {DATASET_KEY}/{mk} K={k_used} s={s_val:.4f} ...", flush=True)
        ctx = cf.build_layout_context_fast(
            layout, z, delta_ref=delta_ref, layout_key=f"{DATASET_KEY}/{mk}"
        )
        cong = cf.compute_congestion_at_delta_eff_fast(
            layout, z, delta_eff=d_eff, num_layers=k_val
        )
        fair_mode = "fixed" if mk in ("greedy_firstfit", "proposed_fixedxy") else "free"
        fair = evaluate_goldilocks_fairness(
            raw_data,
            layout,
            layers=z,
            mode=fair_mode,
            tau=0.0 if fair_mode == "fixed" else None,
            k_ref=k_ref,
            delta_vis=delta_ref,
        )
        shape = compute_shape_quality_metrics(layout, normalize_canvas="auto")
        cov = compute_canvas_coverage_metrics(layout, normalize_canvas="auto")
        xy_stats = rxp._compute_xy_size_stats(raw_data, layout, kappa=kappa)
        solve_elapsed = None if is_baseline else pilot_rec.get("elapsed_sec")
        p1_source = None if is_baseline else pilot_rec.get("phase1_source")

        for wf_label, beta_pil, beta_reg, u_min in WF_PROFILES:
            t_p = time.perf_counter()
            wf = cf.solve_normalized_wf_custom(
                cong["congestion"],
                cong["pillars"],
                s_factor=s_val,
                alpha_min=u_min,
                alpha_max=DEFAULT_ALPHA_MAX,
                beta_pil=beta_pil,
                beta_reg=beta_reg,
            )
            heights = list(wf["layer_heights"])
            m = cf.evaluate_gap_layout_metrics_fast(
                layout,
                z,
                heights,
                delta_ref=delta_ref,
                h_ref=h_ref,
                ctx=ctx,
                full_width_band=True,
            )
            inv4 = audit_invariant_4_prime(
                height_mode="normalized_fh_wf_deff",
                layers=z,
                layer_heights=heights,
                delta_ref=delta_ref,
                expected_total_height_phys=exp_h_phys,
                s_factor=s_val,
                overlap_violation_count=int(m["overlap_violation_count"]),
                penetration_inclusive=int(m["penetration_inclusive"]),
                reference_penetration_inclusive=int(ctx["pen_info"]["inclusive"]),
                b_int=float(m["b_int"]),
                b_unit_h=float(m["b_unit_h"]),
                b_phys=float(m["b_phys"]),
                wf_result=wf,
                alpha_min=u_min,
                alpha_max=DEFAULT_ALPHA_MAX,
            )
            row: dict[str, Any] = {
                "dataset": DATASET_KEY,
                "method": mk,
                "wf_profile": wf_label,
                "beta_pil": beta_pil,
                "beta_reg": beta_reg,
                "alpha_min": u_min,
                "alpha_max": DEFAULT_ALPHA_MAX,
                "is_baseline": is_baseline,
                "k_ref": k_ref,
                "delta_ref": delta_ref,
                "H_ref": h_ref,
                "K_used": k_used,
                "K_span": k_val,
                "s_factor": s_val,
                "delta_eff": d_eff,
                "gap_ratio_max_min": m.get("gap_ratio_max_min"),
                "r_med_pt": float(shape["median_radius_pt"]),
                "r_star_med_pt": xy_stats.get("r_star_med_pt"),
                "r_med_over_rstar_med": xy_stats.get("r_med_over_rstar_med"),
                "r_over_rstar_face_med": xy_stats.get("r_over_rstar_face_med"),
                "medA_vs_input": xy_stats.get("med_area_ratio_vs_input"),
                "medA_vs_star": xy_stats.get("med_area_ratio_vs_star"),
                "cap_exceeded_count": xy_stats.get("cap_exceeded_count"),
                "cap_exceeded_4pct_count": xy_stats.get("cap_exceeded_4pct_count"),
                "cov_canvas": float(cov["canvas_coverage_ratio"]),
                "theta_p10_deg": float(shape["min_angle_p10_deg"]),
                "self_intersections": int(shape["self_intersection_count"]),
                "overlap_violations": int(m.get("overlap_violation_count", 0)),
                "height_order_violations": int(m.get("height_order_violation_count", 0)),
                "fairness_passed": bool(fair["passed"]),
                "fairness_violations": "; ".join(fair["violations"]),
                "inv4_passed": bool(inv4["passed"]),
                "inv4_violations": "; ".join(inv4.get("violations", ())),
                "kkt_u_max": float(wf["kkt_u_max"]),
                "kkt_dh_max": float(wf["kkt_dh_max"]),
                "kkt_ok": bool(wf["kkt_ok"]),
                "x2d": int(m.get("x2d", 0)),
                "X_25D": float(m["x25d"]) if m.get("x25d") is not None else None,
                "x25d_w5": float(m["x25d_w5"]) if m.get("x25d_w5") is not None else None,
                "x25d_band_020h": float(m["x25d_band_020h"]) if m.get("x25d_band_020h") is not None else None,
                "mvar_35": float(m.get("mvar_35", 0.0)),
                "cvr80_35": float(m.get("cvr80_35", 0.0)),
                "sop50_35": int(m.get("sop50_35", 0)),
                "mvar_18": float(m.get("mvar_18", 0.0)) if m.get("mvar_18") is not None else None,
                "mvar_band_020h_min": m.get("mvar_band_020h_min"),
                "mvar_band_020h_weighted": m.get("mvar_band_020h_weighted"),
                "mvar_band_020h_densest": m.get("mvar_band_020h_densest"),
                "mvar_band_020h_mean": m.get("mvar_band_020h_mean"),
                "mvar_band_020h_windows": m.get("mvar_band_020h_windows"),
                "mvar_band_020h_truncated_skipped": m.get("mvar_band_020h_truncated_skipped"),
                "mvar_band_020h_is_full_width": m.get("mvar_band_020h_is_full_width"),
                "solve_elapsed_sec": solve_elapsed,
                "score_elapsed_sec": float(time.perf_counter() - t_p),
                "phase1_source": p1_source,
                "layout_sha256": layout_sha,
                "layout_path": str(layout_path),
            }
            assert FORBIDDEN_EVAL_COLS.isdisjoint(row.keys()), f"Forbidden cols in row: {FORBIDDEN_EVAL_COLS & set(row.keys())}"
            rows.append(row)
            print(
                f"[score] {mk:18s} {wf_label:7s} K={k_used:2d} "
                f"r={row['r_med_pt']:.3f}pt r/r*={row['r_med_over_rstar_med']:.3f} "
                f"medA={row['medA_vs_input']:.2f}x m35={row['mvar_35']:.4f} "
                f"m18={row['mvar_18']:.4f} b_min={row['mvar_band_020h_min']:.4f} "
                f"b_den={row['mvar_band_020h_densest']:.4f} gr={row['gap_ratio_max_min']:.2f} "
                f"fair={row['fairness_passed']} inv4={row['inv4_passed']} "
                f"({row['score_elapsed_sec']:.1f}s)",
                flush=True,
            )
            del wf, m
        print(f"[score] finished layout {mk} in {time.perf_counter() - t_lay:.1f}s", flush=True)
        del ctx, cong, layout
        gc.collect()

    csv_path = out_dir / "xy_vispubdata_summary.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    rxp._write_json_atomic(out_dir / "xy_vispubdata_summary.json", {"rows": rows})
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="vispubdata_2010_2021_lcc RQ-XY free_aref_cap completion")
    parser.add_argument("--kappa", type=float, default=rxp.DEFAULT_KAPPA)
    parser.add_argument("--seed", type=int, default=rxp.DEFAULT_SEED)
    parser.add_argument("--t-outer", type=int, default=rxp.DEFAULT_T_OUTER)
    parser.add_argument("--z-budget-final", type=int, default=rxp.DEFAULT_Z_BUDGET_FINAL)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--allow-other-branch", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args(argv)

    spec = rxp.DATASET_BY_KEY[DATASET_KEY]
    out_dir = Path(args.out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd_str = " ".join(sys.argv)
    git_meta = rxp._git_info()
    if git_meta["git_branch"] != EXPECTED_BRANCH and not args.allow_other_branch:
        raise RuntimeError(
            f"Expected branch {EXPECTED_BRANCH!r}, got {git_meta['git_branch']!r}. "
            "Wait for feat/visnotes-fixed-height-gap-04 checkout or pass --allow-other-branch."
        )

    input_sha = rxp._file_sha256(spec.input_path)
    if input_sha != spec.expected_sha256:
        raise RuntimeError(f"{DATASET_KEY}: SHA-256 mismatch {input_sha} != {spec.expected_sha256}")
    dll_sha = rxp._file_sha256(Path(DEFAULT_KERNEL_LIBRARY))
    raw_data = json.loads(spec.input_path.read_text(encoding="utf-8"))
    base = rxp._load_baseline_reference(spec)
    cap_diag = rxp._compute_aref_cap_diagnostics(raw_data, kappa=float(args.kappa))

    if args.dry_run:
        print(
            f"[dry-run] {DATASET_KEY} branch={git_meta['git_branch']} "
            f"k_ref={base['k_ref']} H_ref={base['h_ref']:.5f} "
            f"med_cap/med_lb={cap_diag['cap_med_over_med_lb']:.3f} "
            f"sum_cap/sum_lb={cap_diag['cap_sum_over_sum_lb']:.3f} "
            f"agg_feasible={cap_diag['agg_feasible']} "
            f"clamped_tiny={cap_diag['clamped_tiny_count']}/{cap_diag['n_valid_faces']}"
        )
        return 0

    t_total0 = time.perf_counter()
    manifest: dict[str, Any] = {
        "experiment_id": EXPERIMENT_ID,
        "sub_task": SUB_NAME,
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "command": cmd_str,
        **git_meta,
        "environment": {
            "python": sys.version,
            "platform": platform.platform(),
            "cpu_count": os.cpu_count(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "shapely": shapely.__version__,
            "thread_limits": THREAD_LIMITS,
            "kernel_library": str(DEFAULT_KERNEL_LIBRARY),
            "kernel_library_sha256": dll_sha,
            "baseline_bench01_kernel_sha256": BASELINE_DLL_SHA256,
        },
        "parameters": {
            "dataset": DATASET_KEY,
            "variant": VARIANT,
            "omitted_variant_note": "free_aref_rebal omitted per coordinator #627 (equivalent/worse NO-GO in gap_03).",
            "seed": int(args.seed),
            "t_outer": int(args.t_outer),
            "z_budget_final": int(args.z_budget_final),
            "kappa": float(args.kappa),
            "max_workers": 1,
            "a_max_formula": "np.minimum(3.80 * area_star, np.maximum(a_ref * kappa, a_min * 1.15))",
            "weights": rxp.DEFAULT_WEIGHT_SNAPSHOT,
            "wf_profiles": [
                {"wf_profile": lbl, "beta_pil": bp, "beta_reg": br, "alpha_min": um, "alpha_max": DEFAULT_ALPHA_MAX}
                for lbl, bp, br, um in WF_PROFILES
            ],
        },
        "dataset_info": {
            "display_name": spec.display_name,
            "input_path": str(spec.input_path),
            "input_sha256": input_sha,
            **base,
            "aref_cap_diagnostics": cap_diag,
        },
    }
    manifest_path = out_dir / "manifest.json"
    rxp._write_json_atomic(manifest_path, manifest)

    pilot_rec = _solve_free_aref_cap(
        spec,
        raw_data=raw_data,
        base=base,
        out_dir=out_dir,
        kappa=float(args.kappa),
        seed=int(args.seed),
        t_outer=int(args.t_outer),
        z_budget_final=int(args.z_budget_final),
        git_meta=git_meta,
        dll_sha256=dll_sha,
        cmd_str=cmd_str,
        resume=bool(args.resume),
    )
    manifest["solve_elapsed_sec"] = float(pilot_rec["elapsed_sec"])
    manifest["pilot_layout_path"] = pilot_rec["layout_path"]
    manifest["pilot_layout_sha256"] = pilot_rec["layout_sha256"]
    rxp._write_json_atomic(manifest_path, manifest)

    rows = _score_all_methods(
        raw_data=raw_data,
        base=base,
        pilot_rec=pilot_rec,
        kappa=float(args.kappa),
        out_dir=out_dir,
    )
    manifest["completed_utc"] = datetime.now(timezone.utc).isoformat()
    manifest["total_wall_sec"] = float(time.perf_counter() - t_total0)
    manifest["scored_row_count"] = len(rows)
    manifest["summary_csv"] = str(out_dir / "xy_vispubdata_summary.csv")
    manifest["summary_json"] = str(out_dir / "xy_vispubdata_summary.json")
    rxp._write_json_atomic(manifest_path, manifest)
    print(f"[done] total_wall={manifest['total_wall_sec']:.1f}s rows={len(rows)}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
