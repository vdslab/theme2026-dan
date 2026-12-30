#!/usr/bin/env python3
"""Runner for visnotes_fixed_height_gap_04 (wf-rob-runner slice).

Executes strictly sequentially (max_workers=1, single-threaded BLAS) for 8 GB RAM safety:
  (a) Missing 5 datasets' RQ-SA (vispubdata_2010_2021_lcc, dblp_tvcg, dblp_thms_2023,
      dblp_tpami, dblp_tor_2020 x proposed_free @ H_ref, seed0) x
      {a_baseline, b_rebal, e_adapt_t0_warm_rebal} (15 runs, budget=8000),
      reusing run_opt_sa._run_sa_single_case without editing gap_03.
      Produces sa_ablation_missing.csv, sa_trajectories_missing.json,
      sa_ablation_all8_merged.csv (24 rows: 8 datasets x 3 configs), and
      sa_all8_win_summary.json.
  (b) Fast 3 datasets' multiseed H_ref (RQ-ROB): deterministically regenerates
      seed 1..4 layouts for dblp_tvcg, dblp_tpami, dblp_tor_2020 x
      proposed_{fixedxy, anchored_025, free} (36 JSONs) into
      sa_rob_missing/regen_bench_layouts/ with gb/runs parity checks and DLL
      SHA-256 tracking (NEVER mixes rev6_final_01/stage1_cache), then evaluates
      uniform / wf_ctrl (0.25,0.0,0.45) / wf_best (0.25,2.0,0.45) with core_fast
      full-width 0.20H band + fallback 4 rules.
      Produces multiseed_h_ref_extra3.csv (144 rows),
      multiseed_h_ref_extra3_summary.csv (36 rows), fallback_extra3.csv (180 rows),
      and fallback_all6_merged_summary.json (30 seeds across 6/8 datasets).

Policy:
  - Strictly excludes B_phys, ink_ratio_35, B_int, B_unit_h, pillar_ink_length_35
    from all primary evaluation CSVs.
  - Does NOT modify gap_01, gap_03, goldilocks_bench_01, visnotes_visibility.py,
    visnotes_goldilocks_co_layout.py, pacificvis2027-visnotes-dan, original data,
    or display JSONs.
  - vispubdata_2010_2021_lcc & dblp_tvcg_2013_2020 Stage 1 seed 1..2 regeneration
    is intentionally deferred/unrun in gap_04.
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
os.environ.update(THREAD_LIMITS)

import argparse
import csv
from datetime import datetime, timezone
from hashlib import sha256
import json
import math
from pathlib import Path
import platform
import subprocess
import sys
import time
from typing import Any

import numpy as np
import scipy
import shapely

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_fixed_height_gap_01 import fixed_height_core as fhc
from experiments.visnotes_fixed_height_gap_03 import core_fast as cf
from experiments.visnotes_fixed_height_gap_03.run_opt_sa import (
    SA_CONFIGS,
    _run_sa_single_case,
)
from experiments.visnotes_fixed_height_gap_03.run_wf_rob import (
    FALLBACK_COLUMNS,
    MULTISEED_COLUMNS,
    MULTISEED_SUMMARY_COLUMNS,
    WF_ALPHA_MAX,
    WF_CTRL_OLD,
    _atomic_write_csv,
    _atomic_write_text,
    _eval_fast_020h_only,
    _eval_fallback_rules,
    _git_info,
    _iqr,
    _median,
    _regen_one_worker,
    _rel_path,
    _sha256_file,
    _verify_bench_manifest,
    _wf_cfg_id,
)
from experiments.visnotes_visibility import extract_layers
from native.co_unfold_kernel import DEFAULT_LIBRARY as DEFAULT_KERNEL_LIBRARY

EXPERIMENT_ID = "visnotes_fixed_height_gap_04"
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / EXPERIMENT_ID / "sa_rob_missing"
BENCH_DIR = fhc.BENCH_DIR
BENCH_COMMIT = fhc.BENCH_COMMIT
BENCH_METHODS = fhc.BENCH_METHODS

GAP03_SA_CSV = ROOT / "results" / "experiments" / "visnotes_fixed_height_gap_03" / "opt_sa" / "sa_ablation.csv"
GAP03_ROB_FB_CSV = ROOT / "results" / "experiments" / "visnotes_fixed_height_gap_03" / "wf_rob" / "fallback_guard_eval.csv"

WF_BEST_CFG: tuple[float, float, float] = (0.25, 2.0, 0.45)

# (a) Missing 5 datasets for RQ-SA (run small-to-large for quick feedback)
SA_MISSING_SPECS: tuple[tuple[str, str, str, str, int, int], ...] = (
    ("tpami_free_s0", "dblp_tpami", "proposed_free", "H_ref", 0, 0),
    ("tor2020_free_s0", "dblp_tor_2020", "proposed_free", "H_ref", 0, 0),
    ("tvcg_free_s0", "dblp_tvcg", "proposed_free", "H_ref", 0, 0),
    ("thms2023_free_s0", "dblp_thms_2023", "proposed_free", "H_ref", 0, 0),
    ("vispubdata_free_s0", "vispubdata_2010_2021_lcc", "proposed_free", "H_ref", 0, 0),
)
SA_TARGET_CONFIG_NAMES: tuple[str, ...] = (
    "a_baseline",
    "b_rebal",
    "e_adapt_t0_warm_rebal",
)

# (b) Fast 3 datasets for RQ-ROB multiseed H_ref
ROB_EXTRA3_DATASETS: tuple[str, ...] = ("dblp_tpami", "dblp_tor_2020", "dblp_tvcg")
ROB_PROPOSED_METHODS: tuple[str, ...] = (
    "proposed_fixedxy",
    "proposed_anchored_025",
    "proposed_free",
)
ROB_SEEDS: tuple[int, ...] = (0, 1, 2, 3, 4)

FORBIDDEN_COL_TOKENS_STRICT: tuple[str, ...] = (
    "b_phys", "ink_ratio", "b_int", "b_unit", "pillar_ink",
)
FORBIDDEN_COL_TOKENS_OPT_LOG: tuple[str, ...] = (
    "b_phys", "ink_ratio", "b_unit", "pillar_ink",
)


def _assert_no_forbidden_cols(columns: list[str], label: str, *, allow_b_int_opt_log: bool = False) -> None:
    tokens = FORBIDDEN_COL_TOKENS_OPT_LOG if allow_b_int_opt_log else FORBIDDEN_COL_TOKENS_STRICT
    bad = [c for c in columns if any(t in c.lower() for t in tokens)]
    if bad:
        raise RuntimeError(f"Forbidden column(s) detected in {label}: {bad}")


def _load_csv(path: Path) -> list[dict[str, Any]]:
    if not path.is_file():
        return []
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def _union_columns(rows: list[dict[str, Any]]) -> list[str]:
    cols: list[str] = []
    seen: set[str] = set()
    for r in rows:
        for k in r.keys():
            if k not in seen:
                seen.add(k)
                cols.append(k)
    return cols


# ===========================================================================
# Part (a): Missing 5 datasets' RQ-SA (sequential, 15 runs, budget=8000)
# ===========================================================================

def run_sa_missing(out_dir: Path, *, resume: bool = False) -> dict[str, Any]:
    t0 = time.perf_counter()
    cfg_subset = tuple(c for c in SA_CONFIGS if c["name"] in SA_TARGET_CONFIG_NAMES)
    assert len(cfg_subset) == 3

    sa_csv = out_dir / "sa_ablation_missing.csv"
    traj_json = out_dir / "sa_trajectories_missing.json"
    all_rows: list[dict[str, Any]] = _load_csv(sa_csv) if resume else []
    all_trajs: dict[str, Any] = (
        json.loads(traj_json.read_text(encoding="utf-8")) if (resume and traj_json.is_file()) else {}
    )
    done_cases = {
        cid for cid in (s[0] for s in SA_MISSING_SPECS)
        if sum(1 for r in all_rows if r.get("case_id") == cid) == len(cfg_subset)
    }

    input_shas: dict[str, str] = {}
    timings: dict[str, float] = {}
    audits: list[dict[str, Any]] = []

    print(f"[sa_missing] running {len(SA_MISSING_SPECS)} datasets x {len(cfg_subset)} configs (sequential)", flush=True)
    for spec in SA_MISSING_SPECS:
        cid, ds, m, rk, ls, ss = spec
        src_p = BENCH_DIR / "layouts" / ds / f"{m}_seed{ls}.json"
        input_shas[cid] = _sha256_file(src_p)
        if resume and cid in done_cases:
            print(f"[sa_missing] resume skip {cid}", flush=True)
            continue
        tc = time.perf_counter()
        print(f"[sa_missing] start {cid} ({ds}/{m}/{rk})", flush=True)
        res = _run_sa_single_case(spec, str(out_dir), cfg_subset)
        dt = time.perf_counter() - tc
        timings[cid] = dt
        all_rows = [r for r in all_rows if r.get("case_id") != cid] + res["rows"]
        all_trajs.update(res["trajectories"])
        audits.extend(res["audits"])

        cols = _union_columns(all_rows)
        _assert_no_forbidden_cols(cols, "sa_ablation_missing.csv", allow_b_int_opt_log=True)
        _atomic_write_csv(sa_csv, cols, all_rows)
        _atomic_write_text(traj_json, json.dumps(all_trajs, ensure_ascii=False, indent=2))
        for r in res["rows"]:
            print(
                f"  done {cid}/{r['config_name']}: T0={float(r['t0']):.2f} "
                f"dJs={float(r['delta_obj_js']):.2f} i0_4k={r['imp_0_4k']} "
                f"dM35={float(r['delta_mvar_35']):+.4f} dP={r['delta_pz']} "
                f"sa={float(r['sa_seconds']):.1f}s kkt={float(r['kkt_u_max']):.2e} inv4={r['invariant_4p_passed']}",
                flush=True,
            )
        print(f"[sa_missing] finished {cid} in {dt:.1f}s", flush=True)

    # Read-only merge with gap_03 opt_sa/sa_ablation.csv (3 datasets x 3 matching configs = 9 rows)
    gap03_rows = [
        r for r in _load_csv(GAP03_SA_CSV)
        if r.get("config_name") in SA_TARGET_CONFIG_NAMES
    ]
    merged_rows: list[dict[str, Any]] = []
    for r in gap03_rows:
        rr = dict(r)
        rr["source_experiment"] = "visnotes_fixed_height_gap_03"
        merged_rows.append(rr)
    for r in all_rows:
        rr = dict(r)
        rr["source_experiment"] = EXPERIMENT_ID
        merged_rows.append(rr)

    merged_cols = _union_columns(merged_rows)
    _assert_no_forbidden_cols(merged_cols, "sa_ablation_all8_merged.csv", allow_b_int_opt_log=True)
    _atomic_write_csv(out_dir / "sa_ablation_all8_merged.csv", merged_cols, merged_rows)

    # 8/8 win summary across datasets
    by_ds: dict[str, dict[str, dict[str, Any]]] = {}
    for r in merged_rows:
        by_ds.setdefault(r["dataset"], {})[r["config_name"]] = r
    datasets_8 = sorted(by_ds.keys())
    win_summary = {
        "n_datasets": len(datasets_8),
        "datasets": datasets_8,
        "configs": list(SA_TARGET_CONFIG_NAMES),
        "per_dataset": {},
        "best_dJs_count": {c: 0 for c in SA_TARGET_CONFIG_NAMES},
        "best_imp_0_4k_count": {c: 0 for c in SA_TARGET_CONFIG_NAMES},
        "e_beats_a_dJs": 0,
        "e_beats_b_dJs": 0,
        "e_beats_a_imp_0_4k": 0,
        "e_beats_a_mvar35": 0,
        "b_beats_a_dJs": 0,
    }
    for d in datasets_8:
        cfg_map = by_ds[d]
        best_dj = min(SA_TARGET_CONFIG_NAMES, key=lambda c: float(cfg_map[c]["delta_obj_js"]))
        best_i4 = max(SA_TARGET_CONFIG_NAMES, key=lambda c: int(cfg_map[c]["imp_0_4k"]))
        win_summary["best_dJs_count"][best_dj] += 1
        win_summary["best_imp_0_4k_count"][best_i4] += 1
        da = float(cfg_map["a_baseline"]["delta_obj_js"])
        db = float(cfg_map["b_rebal"]["delta_obj_js"])
        de = float(cfg_map["e_adapt_t0_warm_rebal"]["delta_obj_js"])
        if de < da:
            win_summary["e_beats_a_dJs"] += 1
        if de < db:
            win_summary["e_beats_b_dJs"] += 1
        if db < da:
            win_summary["b_beats_a_dJs"] += 1
        if int(cfg_map["e_adapt_t0_warm_rebal"]["imp_0_4k"]) > int(cfg_map["a_baseline"]["imp_0_4k"]):
            win_summary["e_beats_a_imp_0_4k"] += 1
        if float(cfg_map["e_adapt_t0_warm_rebal"]["reopt_mvar_35"]) > float(cfg_map["a_baseline"]["reopt_mvar_35"]):
            win_summary["e_beats_a_mvar35"] += 1
        win_summary["per_dataset"][d] = {
            "source_experiment": cfg_map["a_baseline"]["source_experiment"],
            "ref_kind": cfg_map["a_baseline"]["ref_kind"],
            "s_factor": float(cfg_map["a_baseline"]["s_factor"]),
            "fixed_k": int(cfg_map["a_baseline"]["fixed_k"]),
            "dJs": {c: float(cfg_map[c]["delta_obj_js"]) for c in SA_TARGET_CONFIG_NAMES},
            "imp_0_4k": {c: int(cfg_map[c]["imp_0_4k"]) for c in SA_TARGET_CONFIG_NAMES},
            "t0": {c: float(cfg_map[c]["t0"]) for c in SA_TARGET_CONFIG_NAMES},
            "dM35": {c: float(cfg_map[c]["delta_mvar_35"]) for c in SA_TARGET_CONFIG_NAMES},
            "dP": {c: int(cfg_map[c]["delta_pz"]) for c in SA_TARGET_CONFIG_NAMES},
            "best_dJs": best_dj,
            "best_imp_0_4k": best_i4,
        }
    _atomic_write_text(out_dir / "sa_all8_win_summary.json", json.dumps(win_summary, ensure_ascii=False, indent=2))
    all_pass = all(str(r.get("invariant_4p_passed", "")).lower() == "true" for r in all_rows)
    return {
        "total_new_rows": len(all_rows),
        "total_merged_rows": len(merged_rows),
        "all_inv4_passed": all_pass,
        "input_shas": input_shas,
        "timings_seconds": timings,
        "elapsed_seconds": time.perf_counter() - t0,
        "win_summary_counts": {
            "best_dJs_count": win_summary["best_dJs_count"],
            "best_imp_0_4k_count": win_summary["best_imp_0_4k_count"],
            "e_beats_a_dJs": win_summary["e_beats_a_dJs"],
            "e_beats_b_dJs": win_summary["e_beats_b_dJs"],
            "b_beats_a_dJs": win_summary["b_beats_a_dJs"],
            "e_beats_a_imp_0_4k": win_summary["e_beats_a_imp_0_4k"],
            "e_beats_a_mvar35": win_summary["e_beats_a_mvar35"],
        },
        "note": "Primary eval uses wf_ctrl (0.25,0.0,0.45) to match gap_03 sa_ablation.csv schema apples-to-apples.",
    }


# ===========================================================================
# Part (b): Fast 3 datasets' deterministic seed 1..4 regen + RQ-ROB H_ref
# ===========================================================================

def run_rob_extra3(out_dir: Path) -> dict[str, Any]:
    t0 = time.perf_counter()
    regen_dir = out_dir / "regen_bench_layouts"
    regen_dir.mkdir(parents=True, exist_ok=True)
    head_dll_sha = _sha256_file(Path(DEFAULT_KERNEL_LIBRARY)) if Path(DEFAULT_KERNEL_LIBRARY).is_file() else "missing"
    bench_manifest = json.loads((BENCH_DIR / "manifest.json").read_text(encoding="utf-8-sig"))
    bench_dll_sha = str(bench_manifest.get("co_unfold_kernel_sha256", "unknown"))

    # Sequential deterministic regeneration of 36 layouts (3 datasets x 3 methods x seeds 1..4)
    print(f"[rob_extra3] regenerating 36 layouts sequentially into {_rel_path(regen_dir)}", flush=True)
    regen_records: list[dict[str, Any]] = []
    for ds in ROB_EXTRA3_DATASETS:
        for m in ROB_PROPOSED_METHODS:
            for s in (1, 2, 3, 4):
                rec = _regen_one_worker((ds, m, s, str(regen_dir), 8000))
                regen_records.append(rec)
                print(
                    f"  [regen] {ds}/{m}/seed{s}: K={rec['k_observed']}/{rec['k_expected']} "
                    f"x2d={rec['x2d_observed']}/{rec['x2d_expected']} "
                    f"pen={rec['pen_observed']}/{rec['pen_expected']} "
                    f"dmvar={rec['mvar_abs_diff']:.2e} parity={rec['parity_ok']} "
                    f"reused={rec['reused']} {rec['elapsed_seconds']:.1f}s",
                    flush=True,
                )
    regen_map = {(r["dataset"], r["method"], int(r["seed"])): r for r in regen_records}
    regen_manifest = {
        "experiment_id": EXPERIMENT_ID,
        "task": "regen_bench_layouts_extra3",
        "bench_commit": BENCH_COMMIT,
        "bench_dll_sha256": bench_dll_sha,
        "head_dll_sha256": head_dll_sha,
        "total_records": len(regen_records),
        "parity_ok_count": sum(1 for r in regen_records if r["parity_ok"]),
        "all_parity_ok": all(r["parity_ok"] for r in regen_records),
        "records": regen_records,
    }
    _atomic_write_text(regen_dir / "regen_manifest.json", json.dumps(regen_manifest, ensure_ascii=False, indent=2))

    # Evaluate uniform / wf_ctrl / wf_best under H_ref with core_fast full-width 0.20H band
    spacing_specs = [
        ("uniform", "uniform", None),
        ("wf_ctrl", _wf_cfg_id(*WF_CTRL_OLD), WF_CTRL_OLD),
        ("wf_best", _wf_cfg_id(*WF_BEST_CFG), WF_BEST_CFG),
    ]
    all_rows: list[dict[str, Any]] = []
    input_shas: dict[str, str] = {}

    print("[rob_extra3] evaluating H_ref (uniform, wf_ctrl, wf_best) with core_fast full-width 0.20H", flush=True)
    for ds in ROB_EXTRA3_DATASETS:
        method_ks_s0: dict[str, int] = {}
        k_ref: int | None = None
        for m in BENCH_METHODS:
            p0 = BENCH_DIR / "layouts" / ds / f"{m}_seed0.json"
            d0 = json.loads(p0.read_text(encoding="utf-8-sig"))
            z0 = extract_layers(d0)
            method_ks_s0[m] = int(z0.max()) + 1 if len(z0) else 0
            if isinstance(d0.get("z_spacing"), dict) and d0["z_spacing"].get("k_ref") is not None:
                k_ref = int(d0["z_spacing"]["k_ref"])
        assert k_ref is not None
        refs = cf.compute_height_references(k_ref, method_ks_s0)
        delta_ref = float(refs["delta_ref"])
        h_ref = float(refs["H_ref"])

        jobs: list[tuple[str, int]] = [("greedy_firstfit", 0)]
        for m in ROB_PROPOSED_METHODS:
            for s in ROB_SEEDS:
                jobs.append((m, s))

        for m, seed in jobs:
            if seed == 0:
                lpath = BENCH_DIR / "layouts" / ds / f"{m}_seed0.json"
                lkind = "bench_01_layouts"
                row_dll_sha = bench_dll_sha
                row_parity_ok = True
                row_gb_diff = "seed0_from_bench_01"
            else:
                lpath = regen_dir / ds / f"{m}_seed{seed}.json"
                lkind = "gap_04_regen_verified"
                row_dll_sha = head_dll_sha
                rrec = regen_map[(ds, m, seed)]
                row_parity_ok = bool(rrec["parity_ok"])
                row_gb_diff = (
                    f"dK={int(rrec['k_observed'])-int(rrec['k_expected'])};"
                    f"dx2d={int(rrec['x2d_observed'])-int(rrec['x2d_expected'])};"
                    f"dpen={int(rrec['pen_observed'])-int(rrec['pen_expected'])};"
                    f"dmvar={float(rrec['mvar_abs_diff']):.2e}"
                )
            data = json.loads(lpath.read_text(encoding="utf-8-sig"))
            input_shas[f"{ds}/{m}_seed{seed}"] = _sha256_file(lpath)
            z = extract_layers(data)
            k_val = int(z.max()) + 1 if len(z) else 0
            lkey = f"{ds}/{m}/s{seed}"
            ctx = cf.build_layout_context_fast(data, z, delta_ref=delta_ref, layout_key=lkey)
            ref_pz = int(ctx["pen_info"]["inclusive"])
            vis_cache = cf.Vis35Cache(max_band_entries=2, max_scalar_entries=16)

            sc = cf.compute_s_factor(k_val, h_ref, delta_ref)
            s_val = float(sc["s_factor"])
            d_eff = float(sc["delta_eff"])
            cong = cf.compute_congestion_at_delta_eff_fast(data, z, delta_eff=d_eff, num_layers=k_val)

            for sp_tag, cid, wf_tuple in spacing_specs:
                if wf_tuple is None:
                    heights = (np.arange(k_val, dtype=np.float64) * s_val).tolist()
                    wf = None
                    bp = br = umin = ""
                    hmode = "cross_layout_fixed_height_uniform"
                else:
                    bp, br, umin = wf_tuple
                    wf = cf.solve_normalized_wf_custom(
                        cong["congestion"], cong["pillars"], s_factor=s_val,
                        alpha_min=umin, alpha_max=WF_ALPHA_MAX, beta_pil=bp, beta_reg=br,
                    )
                    heights = wf["layer_heights"]
                    hmode = f"normalized_fh_{sp_tag}"

                met, _, dt_m = _eval_fast_020h_only(
                    ctx, data, z, heights, delta_ref=delta_ref, h_ref=h_ref,
                    vis35_cache=vis_cache, layout_key=lkey,
                )
                inv = fhc.audit_invariant_4_prime(
                    height_mode=hmode, layers=z, layer_heights=heights,
                    delta_ref=delta_ref,
                    expected_total_height_phys=float(sc["expected_total_height_phys"]),
                    s_factor=s_val,
                    overlap_violation_count=met["overlap_violation_count"],
                    penetration_inclusive=met["penetration_inclusive"],
                    reference_penetration_inclusive=ref_pz,
                    b_int=met["b_int"], b_unit_h=met["b_unit_h"], b_phys=met["b_phys"],
                    wf_result=wf,
                    alpha_min=(0.45 if wf_tuple is None else wf_tuple[2]),
                    alpha_max=WF_ALPHA_MAX,
                    kkt_tol=1e-12,
                )
                all_rows.append({
                    "dataset": ds, "method": m, "seed": seed, "source_layout_kind": lkind,
                    "dll_sha256": row_dll_sha, "parity_ok": row_parity_ok, "gb_runs_diff": row_gb_diff,
                    "ref_kind": "H_ref", "spacing_tag": sp_tag, "cfg_id": cid,
                    "beta_pil": bp, "beta_reg": br, "u_min": umin,
                    "num_layers": k_val, "used_layers": met["used_layers"],
                    "empty_layer_count": met["empty_layer_count"],
                    "k_ref": k_ref, "delta_ref": delta_ref,
                    "target_height_phys": h_ref,
                    "actual_total_height_phys": inv["actual_total_height"],
                    "s_factor": s_val, "delta_eff": d_eff,
                    "u_min_obs": (1.0 if wf is None else wf["u_min"]),
                    "u_max_obs": (1.0 if wf is None else wf["u_max"]),
                    "gap_ratio_max_min": (1.0 if wf is None else wf["gap_ratio_max_min"]),
                    "at_lo_count": (0 if wf is None else wf["at_lo_count"]),
                    "at_hi_count": (0 if wf is None else wf["at_hi_count"]),
                    "kkt_u_max_residual": ("" if wf is None else wf["kkt_u_max"]),
                    "kkt_dh_max_residual": ("" if wf is None else wf["kkt_dh_max"]),
                    "invariant_4p_passed": bool(inv["passed"]),
                    "eval_seconds": dt_m,
                    **{k: met[k] for k in (
                        "mvar_35", "mvar_aw_35", "cvr80_35", "sop50_35",
                        "mvar_18", "cvr80_18", "sop50_18",
                        "mvar_band_020h_mean", "mvar_band_020h_weighted",
                        "mvar_band_020h_densest", "mvar_band_020h_min",
                        "mvar_band_020h_windows", "mvar_band_020h_truncated_skipped",
                        "x2d", "x25d", "x25d_w5", "x25d_band_020h",
                        "sqrt_medA_over_dz_cot35",
                        "penetration_inclusive", "overlap_violation_count", "height_order_violation_count",
                    )},
                })

    _assert_no_forbidden_cols(MULTISEED_COLUMNS, "multiseed_h_ref_extra3.csv")
    _atomic_write_csv(out_dir / "multiseed_h_ref_extra3.csv", MULTISEED_COLUMNS, all_rows)

    # Summary median + IQR
    idx: dict[tuple[str, str, str, int], dict[str, Any]] = {
        (r["dataset"], r["spacing_tag"], r["method"], int(r["seed"])): r
        for r in all_rows
    }
    sum_rows: list[dict[str, Any]] = []
    for ds in ROB_EXTRA3_DATASETS:
        for sp_tag in ("uniform", "wf_ctrl", "wf_best"):
            gr = idx[(ds, sp_tag, "greedy_firstfit", 0)]
            for m in ("greedy_firstfit",) + ROB_PROPOSED_METHODS:
                seeds = [0] if m == "greedy_firstfit" else list(ROB_SEEDS)
                grp = [idx[(ds, sp_tag, m, s)] for s in seeds]
                ks = [int(r["num_layers"]) for r in grp]
                ss = [float(r["s_factor"]) for r in grp]
                m35s = [float(r["mvar_35"]) for r in grp]
                m18s = [float(r["mvar_18"]) for r in grp]
                cvrs = [float(r["cvr80_35"]) for r in grp]
                sops = [float(r["sop50_35"]) for r in grp]
                x25s = [float(r["x25d"]) for r in grp]
                bmins = [float(r["mvar_band_020h_min"]) for r in grp]
                bwgts = [float(r["mvar_band_020h_weighted"]) for r in grp]
                bdens = [float(r["mvar_band_020h_densest"]) for r in grp]
                pens = [float(r["penetration_inclusive"]) for r in grp]
                fx_deltas = (
                    [float(idx[(ds, sp_tag, "proposed_free", s)]["mvar_35"]) - float(idx[(ds, sp_tag, "proposed_fixedxy", s)]["mvar_35"]) for s in seeds]
                    if m == "proposed_free" else []
                )
                sum_rows.append({
                    "dataset": ds, "method": m, "spacing_tag": sp_tag,
                    "n_seeds": len(seeds), "seeds": ",".join(str(s) for s in seeds),
                    "k_list": ",".join(str(k) for k in ks),
                    "k_median": _median([float(k) for k in ks]), "k_iqr": _iqr([float(k) for k in ks]),
                    "s_median": _median(ss), "s_iqr": _iqr(ss),
                    "mvar_35_median": _median(m35s), "mvar_35_iqr": _iqr(m35s),
                    "mvar_35_min": min(m35s), "mvar_35_max": max(m35s),
                    "mvar_18_median": _median(m18s), "mvar_18_iqr": _iqr(m18s),
                    "cvr80_35_median": _median(cvrs), "cvr80_35_iqr": _iqr(cvrs),
                    "sop50_35_median": _median(sops), "sop50_35_iqr": _iqr(sops),
                    "x25d_median": _median(x25s), "x25d_iqr": _iqr(x25s),
                    "mvar_020h_min_median": _median(bmins), "mvar_020h_min_iqr": _iqr(bmins),
                    "mvar_020h_weighted_median": _median(bwgts), "mvar_020h_densest_median": _median(bdens),
                    "penetration_median": _median(pens), "penetration_iqr": _iqr(pens),
                    "gap_ratio_max": max(float(r["gap_ratio_max_min"]) for r in grp),
                    "at_lo_sum": sum(int(r["at_lo_count"]) for r in grp),
                    "vs_greedy_mvar35_median_delta": _median(m35s) - float(gr["mvar_35"]),
                    "vs_greedy_win_count": sum(1 for v in m35s if v > float(gr["mvar_35"])),
                    "free_vs_fixedxy_mvar35_median_delta": (_median(fx_deltas) if fx_deltas else ""),
                    "free_beats_fixedxy_count": (sum(1 for v in fx_deltas if v > 0.0) if fx_deltas else ""),
                })
    _assert_no_forbidden_cols(MULTISEED_SUMMARY_COLUMNS, "multiseed_h_ref_extra3_summary.csv")
    _atomic_write_csv(out_dir / "multiseed_h_ref_extra3_summary.csv", MULTISEED_SUMMARY_COLUMNS, sum_rows)

    # Fallback 4 rules on extra3 (15 seeds) + merged 6/8 summary (30 seeds)
    fb_rows: list[dict[str, Any]] = []
    for sp_tag in ("uniform", "wf_ctrl", "wf_best"):
        ms_map = {(r["dataset"], r["method"], int(r["seed"])): r for r in all_rows if r["spacing_tag"] == sp_tag}
        fb_rows.extend(_eval_fallback_rules(
            "multiseed_extra3_seed0to4", sp_tag, ms_map,
            list(ROB_EXTRA3_DATASETS), {d: list(ROB_SEEDS) for d in ROB_EXTRA3_DATASETS},
        ))
    _assert_no_forbidden_cols(FALLBACK_COLUMNS, "fallback_extra3.csv")
    _atomic_write_csv(out_dir / "fallback_extra3.csv", FALLBACK_COLUMNS, fb_rows)

    gap03_fb = [r for r in _load_csv(GAP03_ROB_FB_CSV) if r.get("eval_set") == "multiseed_3ds_seed0to4"]
    def _agg_fb(rows_in: list[dict[str, Any]], label: str) -> list[dict[str, Any]]:
        out_l = []
        for sp_tag in ("uniform", "wf_ctrl", "wf_best"):
            for rid in ("rule_a_mvar35_only", "rule_b_mvar35_and_x25d", "rule_c_mvar35_and_k_le", "rule_d_mvar35_tol005_k_lt"):
                grp = [r for r in rows_in if r["spacing_tag"] == sp_tag and r["rule_id"] == rid]
                if not grp:
                    continue
                out_l.append({
                    "eval_set": label, "spacing_tag": sp_tag, "rule_id": rid,
                    "n": len(grp),
                    "picked_free": sum(1 for r in grp if r["selected_method"] == "proposed_free"),
                    "win_greedy_mvar35": sum(1 for r in grp if str(r["beats_greedy_mvar35"]).lower() == "true"),
                    "win_greedy_x25d": sum(1 for r in grp if str(r["beats_greedy_x25d"]).lower() == "true"),
                    "mean_delta_vs_fx_mvar35": float(np.mean([float(r["delta_vs_fx_mvar35"]) for r in grp])),
                })
        return out_l

    fb_merged_summary = {
        "extra3_datasets": list(ROB_EXTRA3_DATASETS),
        "all6_datasets": ["dblp_tpami_2020", "marseille_fixed", "dblp_thms_2023", *ROB_EXTRA3_DATASETS],
        "deferred_unrun_multiseed": ["vispubdata_2010_2021_lcc", "dblp_tvcg_2013_2020"],
        "extra3_15seeds": _agg_fb(fb_rows, "extra3_15seeds"),
        "all6_30seeds": _agg_fb(gap03_fb + fb_rows, "all6_30seeds"),
    }
    _atomic_write_text(out_dir / "fallback_all6_merged_summary.json", json.dumps(fb_merged_summary, ensure_ascii=False, indent=2))

    kkt_vals = [float(r["kkt_u_max_residual"]) for r in all_rows if r["kkt_u_max_residual"] != ""]
    return {
        "regen_total": len(regen_records),
        "regen_parity_ok": sum(1 for r in regen_records if r["parity_ok"]),
        "regen_drift": [
            {"dataset": r["dataset"], "method": r["method"], "seed": r["seed"],
             "k_obs": r["k_observed"], "k_exp": r["k_expected"], "mvar_diff": r["mvar_abs_diff"]}
            for r in regen_records if not r["parity_ok"]
        ],
        "multiseed_rows": len(all_rows),
        "fallback_rows": len(fb_rows),
        "max_kkt_u": max(kkt_vals) if kkt_vals else 0.0,
        "inv4_failed": sum(1 for r in all_rows if not r["invariant_4p_passed"]),
        "input_shas": input_shas,
        "elapsed_seconds": time.perf_counter() - t0,
    }


def main(argv: list[str] | None = None) -> int:
    started_utc = datetime.now(timezone.utc).isoformat()
    t0 = time.perf_counter()
    parser = argparse.ArgumentParser(description="gap_04 wf-rob-runner: missing 5 RQ-SA + fast 3 multiseed RQ-ROB.")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--stage", choices=("all", "sa_missing", "rob_extra3"), default="all")
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args(argv)

    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    stages: dict[str, Any] = {}

    if args.stage in ("all", "sa_missing"):
        stages["sa_missing"] = run_sa_missing(out_dir, resume=args.resume)

    if args.stage in ("all", "rob_extra3"):
        stages["rob_extra3"] = run_rob_extra3(out_dir)

    git = _git_info()
    bench_prov = _verify_bench_manifest(BENCH_DIR)
    output_shas = {}
    for p in sorted(out_dir.glob("*")):
        if p.is_file() and p.name != "manifest.json":
            output_shas[p.name] = _sha256_file(p)
    manifest = {
        "experiment_id": EXPERIMENT_ID,
        "component": "sa_rob_missing",
        "started_utc": started_utc,
        "finished_utc": datetime.now(timezone.utc).isoformat(),
        "total_elapsed_seconds": time.perf_counter() - t0,
        "source_benchmark": bench_prov,
        "head_co_unfold_kernel_sha256": _sha256_file(Path(DEFAULT_KERNEL_LIBRARY)) if Path(DEFAULT_KERNEL_LIBRARY).is_file() else "missing",
        "gap03_sa_source": _rel_path(GAP03_SA_CSV),
        "gap03_sa_sha256": _sha256_file(GAP03_SA_CSV),
        "gap03_fb_source": _rel_path(GAP03_ROB_FB_CSV),
        "gap03_fb_sha256": _sha256_file(GAP03_ROB_FB_CSV),
        **git,
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "shapely": shapely.__version__,
            "geos": shapely.geos_version_string,
            "thread_limits": THREAD_LIMITS,
            "max_workers": 1,
        },
        "command": sys.argv,
        "policy": {
            "primary_tables_exclude": list(FORBIDDEN_COL_TOKENS_STRICT),
            "sa_opt_log_allows_delta_b_int_only": True,
            "rev6_final_01_mixed": False,
            "deferred_unrun_multiseed_stage1": ["vispubdata_2010_2021_lcc", "dblp_tvcg_2013_2020"],
        },
        "output_sha256": output_shas,
        "stages": stages,
    }
    _atomic_write_text(out_dir / "manifest.json", json.dumps(manifest, ensure_ascii=False, indent=2))
    print(f"[gap04 sa_rob_missing] complete elapsed={manifest['total_elapsed_seconds']:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
