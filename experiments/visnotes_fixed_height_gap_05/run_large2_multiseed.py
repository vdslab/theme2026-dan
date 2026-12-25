#!/usr/bin/env python3
"""Runner for visnotes_fixed_height_gap_05: large-2 multiseed H_ref (RQ-ROB).

Deterministically regenerates the remaining 12 Stage 1 layouts from
visnotes_goldilocks_bench_01 (commit db66102b) that were deferred in gap_04:
  - vispubdata_2010_2021_lcc x proposed_{fixedxy, anchored_025, free} x seed {1, 2}
  - dblp_tvcg_2013_2020      x proposed_{fixedxy, anchored_025, free} x seed {1, 2}
into results/experiments/visnotes_fixed_height_gap_05/regen_bench_layouts/
(never touching goldilocks_bench_01, gap_01, gap_03, or gap_04).

Evaluates all 20 layouts (greedy seed0 + 3 proposed x seeds {0, 1, 2} x 2 datasets)
under H_ref fixed height across {uniform, wf_ctrl (0.25,0.0,0.45), wf_best (0.25,2.0,0.45)}
using core_fast full-width 0.20H band (60 rows), computes median+IQR summary (24 rows),
fallback 4-rule evaluation (72 rows), and merges with gap_03 (15 seeds) + gap_04 (15 seeds)
into a complete 8/8-dataset, 36/36-seed fallback summary.

Runs strictly sequentially (max_workers=1, single-threaded BLAS) for 8 GB RAM safety.
Excludes B_phys, ink_ratio_35, b_int, b_unit_h, pillar_ink_length_35 from all primary CSVs.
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

from experiments.visnotes_fixed_height_gap_01 import fixed_height_core as fhc
from experiments.visnotes_fixed_height_gap_03 import core_fast as cf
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

EXPERIMENT_ID = "visnotes_fixed_height_gap_05"
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / EXPERIMENT_ID
BENCH_DIR = fhc.BENCH_DIR
BENCH_COMMIT = fhc.BENCH_COMMIT
BENCH_METHODS = fhc.BENCH_METHODS

GAP03_FB_CSV = ROOT / "results" / "experiments" / "visnotes_fixed_height_gap_03" / "wf_rob" / "fallback_guard_eval.csv"
GAP04_FB_CSV = ROOT / "results" / "experiments" / "visnotes_fixed_height_gap_04" / "sa_rob_missing" / "fallback_extra3.csv"

WF_BEST_CFG: tuple[float, float, float] = (0.25, 2.0, 0.45)

LARGE2_DATASETS: tuple[str, ...] = (
    "vispubdata_2010_2021_lcc",
    "dblp_tvcg_2013_2020",
)
PROPOSED_METHODS: tuple[str, ...] = (
    "proposed_fixedxy",
    "proposed_anchored_025",
    "proposed_free",
)
LARGE2_SEEDS: tuple[int, ...] = (0, 1, 2)
REGEN_SEEDS: tuple[int, ...] = (1, 2)

FORBIDDEN_COL_TOKENS: tuple[str, ...] = (
    "b_phys", "ink_ratio", "b_int", "b_unit", "pillar_ink",
)


def _assert_no_forbidden_cols(columns: list[str], label: str) -> None:
    bad = [c for c in columns if any(t in c.lower() for t in FORBIDDEN_COL_TOKENS)]
    if bad:
        raise RuntimeError(f"Forbidden column(s) detected in {label}: {bad}")


def _load_csv(path: Path) -> list[dict[str, Any]]:
    if not path.is_file():
        raise FileNotFoundError(f"Missing required CSV: {path}")
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def _agg_fb(rows_in: list[dict[str, Any]], label: str) -> list[dict[str, Any]]:
    out_l: list[dict[str, Any]] = []
    rule_ids = (
        "rule_a_mvar35_only",
        "rule_b_mvar35_and_x25d",
        "rule_c_mvar35_and_k_le",
        "rule_d_mvar35_tol005_k_lt",
    )
    for sp_tag in ("uniform", "wf_ctrl", "wf_best"):
        for rid in rule_ids:
            grp = [r for r in rows_in if r["spacing_tag"] == sp_tag and r["rule_id"] == rid]
            if not grp:
                continue
            out_l.append({
                "eval_set": label,
                "spacing_tag": sp_tag,
                "rule_id": rid,
                "n": len(grp),
                "picked_free": sum(1 for r in grp if r["selected_method"] == "proposed_free"),
                "win_greedy_mvar35": sum(1 for r in grp if str(r["beats_greedy_mvar35"]).lower() == "true"),
                "win_greedy_x25d": sum(1 for r in grp if str(r["beats_greedy_x25d"]).lower() == "true"),
                "mean_delta_vs_fx_mvar35": float(np.mean([float(r["delta_vs_fx_mvar35"]) for r in grp])),
            })
    return out_l


def main(argv: list[str] | None = None) -> int:
    started_utc = datetime.now(timezone.utc).isoformat()
    t0 = time.perf_counter()
    parser = argparse.ArgumentParser(description="gap_05: large-2 multiseed H_ref regeneration and evaluation.")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--skip-eval", action="store_true", help="Only regenerate layouts.")
    args = parser.parse_args(argv)

    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    regen_dir = out_dir / "regen_bench_layouts"
    regen_dir.mkdir(parents=True, exist_ok=True)

    bench_prov = _verify_bench_manifest(BENCH_DIR)
    head_dll_sha = _sha256_file(Path(DEFAULT_KERNEL_LIBRARY)) if Path(DEFAULT_KERNEL_LIBRARY).is_file() else "missing"
    bench_manifest = json.loads((BENCH_DIR / "manifest.json").read_text(encoding="utf-8-sig"))
    bench_dll_sha = str(bench_manifest.get("co_unfold_kernel_sha256", "unknown"))

    # Step 1: Deterministic Stage 1 regeneration (12 layouts, strictly sequential)
    print(f"[gap_05] regenerating 12 large-2 layouts sequentially into {_rel_path(regen_dir)}", flush=True)
    regen_records: list[dict[str, Any]] = []
    idx_job = 0
    for ds in LARGE2_DATASETS:
        for m in PROPOSED_METHODS:
            for s in REGEN_SEEDS:
                idx_job += 1
                print(f"  [regen {idx_job}/12] start {ds}/{m}/seed{s}", flush=True)
                rec = _regen_one_worker((ds, m, s, str(regen_dir), 8000))
                regen_records.append(rec)
                print(
                    f"  [regen {idx_job}/12] done  {ds}/{m}/seed{s}: "
                    f"K={rec['k_observed']}/{rec['k_expected']} "
                    f"x2d={rec['x2d_observed']}/{rec['x2d_expected']} "
                    f"pen={rec['pen_observed']}/{rec['pen_expected']} "
                    f"dmvar={rec['mvar_abs_diff']:.2e} parity={rec['parity_ok']} "
                    f"reused={rec['reused']} {rec['elapsed_seconds']:.1f}s",
                    flush=True,
                )
                # Progressive manifest checkpoint
                regen_manifest = {
                    "experiment_id": EXPERIMENT_ID,
                    "task": "regen_bench_layouts_large2",
                    "bench_commit": BENCH_COMMIT,
                    "bench_dll_sha256": bench_dll_sha,
                    "head_dll_sha256": head_dll_sha,
                    "total_records": len(regen_records),
                    "parity_ok_count": sum(1 for r in regen_records if r["parity_ok"]),
                    "all_parity_ok": all(r["parity_ok"] for r in regen_records),
                    "records": regen_records,
                }
                _atomic_write_text(
                    regen_dir / "regen_manifest.json",
                    json.dumps(regen_manifest, ensure_ascii=False, indent=2),
                )

    if args.skip_eval:
        print("[gap_05] --skip-eval set; exiting after regeneration.", flush=True)
        return 0

    t_eval0 = time.perf_counter()
    regen_map = {(r["dataset"], r["method"], int(r["seed"])): r for r in regen_records}
    spacing_specs = [
        ("uniform", "uniform", None),
        ("wf_ctrl", _wf_cfg_id(*WF_CTRL_OLD), WF_CTRL_OLD),
        ("wf_best", _wf_cfg_id(*WF_BEST_CFG), WF_BEST_CFG),
    ]
    all_rows: list[dict[str, Any]] = []
    input_shas: dict[str, str] = {}

    print("[gap_05] evaluating H_ref (uniform, wf_ctrl, wf_best) with core_fast full-width 0.20H", flush=True)
    for ds in LARGE2_DATASETS:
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
        for m in PROPOSED_METHODS:
            for s in LARGE2_SEEDS:
                jobs.append((m, s))

        for j_i, (m, seed) in enumerate(jobs, start=1):
            if seed == 0:
                lpath = BENCH_DIR / "layouts" / ds / f"{m}_seed0.json"
                lkind = "bench_01_layouts"
                row_dll_sha = bench_dll_sha
                row_parity_ok = True
                row_gb_diff = "seed0_from_bench_01"
            else:
                lpath = regen_dir / ds / f"{m}_seed{seed}.json"
                lkind = "gap_05_regen"
                row_dll_sha = head_dll_sha
                rrec = regen_map[(ds, m, seed)]
                row_parity_ok = bool(rrec["parity_ok"])
                row_gb_diff = (
                    f"dK={int(rrec['k_observed'])-int(rrec['k_expected'])};"
                    f"dx2d={int(rrec['x2d_observed'])-int(rrec['x2d_expected'])};"
                    f"dpen={int(rrec['pen_observed'])-int(rrec['pen_expected'])};"
                    f"dmvar={float(rrec['mvar_abs_diff']):.2e}"
                )
            print(f"  [eval {ds} {j_i}/{len(jobs)}] {m}/seed{seed}", flush=True)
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

            _assert_no_forbidden_cols(MULTISEED_COLUMNS, "multiseed_h_ref_large2.csv")
            _atomic_write_csv(out_dir / "multiseed_h_ref_large2.csv", MULTISEED_COLUMNS, all_rows)

    # Summary median + IQR
    idx: dict[tuple[str, str, str, int], dict[str, Any]] = {
        (r["dataset"], r["spacing_tag"], r["method"], int(r["seed"])): r
        for r in all_rows
    }
    sum_rows: list[dict[str, Any]] = []
    for ds in LARGE2_DATASETS:
        for sp_tag in ("uniform", "wf_ctrl", "wf_best"):
            gr = idx[(ds, sp_tag, "greedy_firstfit", 0)]
            for m in ("greedy_firstfit",) + PROPOSED_METHODS:
                seeds = [0] if m == "greedy_firstfit" else list(LARGE2_SEEDS)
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
    _assert_no_forbidden_cols(MULTISEED_SUMMARY_COLUMNS, "multiseed_h_ref_large2_summary.csv")
    _atomic_write_csv(out_dir / "multiseed_h_ref_large2_summary.csv", MULTISEED_SUMMARY_COLUMNS, sum_rows)

    # Fallback 4 rules on large-2 (6 seeds) + full 8/8-dataset, 36/36-seed merged summary
    fb_rows: list[dict[str, Any]] = []
    for sp_tag in ("uniform", "wf_ctrl", "wf_best"):
        ms_map = {(r["dataset"], r["method"], int(r["seed"])): r for r in all_rows if r["spacing_tag"] == sp_tag}
        fb_rows.extend(_eval_fallback_rules(
            "multiseed_large2_seed0to2", sp_tag, ms_map,
            list(LARGE2_DATASETS), {d: list(LARGE2_SEEDS) for d in LARGE2_DATASETS},
        ))
    _assert_no_forbidden_cols(FALLBACK_COLUMNS, "fallback_large2.csv")
    _atomic_write_csv(out_dir / "fallback_large2.csv", FALLBACK_COLUMNS, fb_rows)

    gap03_fb = [r for r in _load_csv(GAP03_FB_CSV) if r.get("eval_set") == "multiseed_3ds_seed0to4"]
    gap04_fb = [r for r in _load_csv(GAP04_FB_CSV) if r.get("eval_set") == "multiseed_extra3_seed0to4"]
    fb_merged_summary = {
        "large2_datasets": list(LARGE2_DATASETS),
        "all8_datasets": [
            "dblp_tpami_2020", "marseille_fixed", "dblp_thms_2023",
            "dblp_tpami", "dblp_tor_2020", "dblp_tvcg",
            "vispubdata_2010_2021_lcc", "dblp_tvcg_2013_2020",
        ],
        "seed_counts": {
            "dblp_tpami_2020": 5, "marseille_fixed": 5, "dblp_thms_2023": 5,
            "dblp_tpami": 5, "dblp_tor_2020": 5, "dblp_tvcg": 5,
            "vispubdata_2010_2021_lcc": 3, "dblp_tvcg_2013_2020": 3,
        },
        "total_seeds": 36,
        "large2_6seeds": _agg_fb(fb_rows, "large2_6seeds"),
        "all8_36seeds": _agg_fb(gap03_fb + gap04_fb + fb_rows, "all8_36seeds"),
        "source_csvs": {
            "gap_03": _rel_path(GAP03_FB_CSV),
            "gap_04": _rel_path(GAP04_FB_CSV),
            "gap_05": _rel_path(out_dir / "fallback_large2.csv"),
        },
        "source_shas": {
            "gap_03": _sha256_file(GAP03_FB_CSV),
            "gap_04": _sha256_file(GAP04_FB_CSV),
        },
    }
    _atomic_write_text(
        out_dir / "fallback_all8_36seeds_summary.json",
        json.dumps(fb_merged_summary, ensure_ascii=False, indent=2),
    )

    kkt_vals = [float(r["kkt_u_max_residual"]) for r in all_rows if r["kkt_u_max_residual"] != ""]
    output_shas = {
        p.name: _sha256_file(p)
        for p in sorted(out_dir.glob("*"))
        if p.is_file() and p.name != "manifest.json"
    }
    manifest = {
        "experiment_id": EXPERIMENT_ID,
        "started_utc": started_utc,
        "finished_utc": datetime.now(timezone.utc).isoformat(),
        "total_elapsed_seconds": time.perf_counter() - t0,
        "eval_elapsed_seconds": time.perf_counter() - t_eval0,
        "git": _git_info(),
        "command": " ".join(sys.argv),
        "thread_limits": THREAD_LIMITS,
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "shapely": shapely.__version__,
        },
        "source_benchmark": bench_prov,
        "bench_dll_sha256": bench_dll_sha,
        "head_dll_sha256": head_dll_sha,
        "regen_total": len(regen_records),
        "regen_parity_ok": sum(1 for r in regen_records if r["parity_ok"]),
        "regen_drift": [
            {
                "dataset": r["dataset"], "method": r["method"], "seed": r["seed"],
                "k_obs": r["k_observed"], "k_exp": r["k_expected"],
                "x2d_obs": r["x2d_observed"], "x2d_exp": r["x2d_expected"],
                "pen_obs": r["pen_observed"], "pen_exp": r["pen_expected"],
                "mvar_diff": r["mvar_abs_diff"],
            }
            for r in regen_records if not r["parity_ok"]
        ],
        "multiseed_rows": len(all_rows),
        "summary_rows": len(sum_rows),
        "fallback_rows": len(fb_rows),
        "max_kkt_u": max(kkt_vals) if kkt_vals else 0.0,
        "inv4_failed": sum(1 for r in all_rows if not r["invariant_4p_passed"]),
        "primary_eval_excludes": ["b_phys", "ink_ratio_35", "b_int", "b_unit_h", "pillar_ink_length_35"],
        "input_shas": input_shas,
        "output_shas": output_shas,
    }
    _atomic_write_text(out_dir / "manifest.json", json.dumps(manifest, ensure_ascii=False, indent=2))
    print(
        f"[gap_05] COMPLETE in {manifest['total_elapsed_seconds']:.1f}s | "
        f"regen_parity={manifest['regen_parity_ok']}/{manifest['regen_total']} | "
        f"rows={len(all_rows)} | max_kkt_u={manifest['max_kkt_u']:.3e} | "
        f"inv4_failed={manifest['inv4_failed']}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
