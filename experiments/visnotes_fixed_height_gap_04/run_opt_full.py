#!/usr/bin/env python3
"""Phase C full-coverage RQ-OPT runner for visnotes_fixed_height_gap_04 (plan: #627).

Runs 42 sequential strict-fixed-K SA optimizations (budget=8000, seed=0, BLAS 1 thread,
max_workers=1) reusing RecalibratedObjective (with fixed coordinate_deltas) from gap_03
and core_fast full-width 0.20H band metrics, evaluating BOTH:
  - wf_ctrl: (beta_pil=0.25, beta_reg=0.0, alpha_min=0.45, alpha_max=2.25)
  - wf_best: (beta_pil=0.25, beta_reg=2.0, alpha_min=0.45, alpha_max=2.25)

Exact 42-run matrix:
  (a) 6 unverified datasets x proposed_free @ H_ref x {current, gamma_s_vis_boost, dual_elev} = 18
  (b) All 8 datasets x proposed_fixedxy @ H_ref x {current, dual_elev}                        = 16
  (c) 4 inverse-compression datasets x proposed_free @ H_floor x {current, dual_elev}         =  8

Produces:
  - opt_full_results.csv          (42 rows, exact 5-term Delta J_s decomposition err <= 1e-9;
                                   NO B_phys / ink_ratio_35 / b_unit_h / pillar_ink columns)
  - opt_all8_merged_summary.csv   (8/8 H_ref complete matrix incl. read-only gap_03 marseille &
                                   tpami_2020 re-scored under wf_ctrl + wf_best, plus greedy
                                   baselines and H_floor 4-dataset comparison)
  - opt_all8_winloss.json         (win/tie/loss summary vs greedy, incl. dual_elev fallback)
  - layouts/<ds>/<method>__<ref_kind>__<cfg>_seed0.json  (42 layouts)
  - manifest.json, audit.json

Supports crash-safe --resume (incremental atomic CSV flush after every run).
Does NOT modify gap_01, gap_03, goldilocks_bench_01, visnotes_visibility.py,
visnotes_goldilocks_co_layout.py, pacificvis2027-visnotes-dan, or original data/JSONs.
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
import copy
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

from experiments.visnotes_fixed_height_gap_01.fixed_height_core import (
    BENCH_DIR,
    DEFAULT_ALPHA_MAX,
    DEFAULT_ALPHA_MIN,
    audit_invariant_4_prime,
    compute_s_factor,
)
from experiments.visnotes_fixed_height_gap_01.run_exp_b1 import (
    _atomic_write_csv,
    _atomic_write_text,
    _load_dataset_refs,
    _rel_path,
    _sha256_file,
    _verify_bench_manifest,
)
from experiments.visnotes_fixed_height_gap_03 import core_fast as cf
from experiments.visnotes_fixed_height_gap_03.run_opt_sa import (
    DEFAULT_ALPHA,
    DEFAULT_BUDGET,
    DEFAULT_GAMMA,
    DEFAULT_LAMBDA_X,
    DEFAULT_MU,
    DEFAULT_P_DEF,
    DEFAULT_REG,
    RecalibratedObjective,
    _save_reopt_layout,
    merge_crossing_tables,
    solve_recal_fixed_k_sa,
)
from experiments.visnotes_readability_metrics import (
    DEFAULT_W_VIS,
    inject_crossing_table_into_objective,
)
from experiments.visnotes_visibility import extract_layers
from native.compact_search import DEFAULT_LIBRARY as DEFAULT_SEARCH_LIBRARY
from solve_layers_compact import Config, extract_overlaps_strtree
from solve_layers_tree import prepare_problem

EXPERIMENT_ID = "visnotes_fixed_height_gap_04"
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / EXPERIMENT_ID / "opt_full"
GAP03_OPT_DIR = ROOT / "results" / "experiments" / "visnotes_fixed_height_gap_03" / "opt_sa"

ALL_8_DATASETS: tuple[str, ...] = (
    "dblp_tpami",
    "dblp_tor_2020",
    "marseille_fixed",
    "dblp_tvcg",
    "dblp_thms_2023",
    "dblp_tpami_2020",
    "vispubdata_2010_2021_lcc",
    "dblp_tvcg_2013_2020",
)

UNVERIFIED_6_FREE: frozenset[str] = frozenset({
    "dblp_tpami",
    "dblp_tor_2020",
    "dblp_tvcg",
    "dblp_thms_2023",
    "vispubdata_2010_2021_lcc",
    "dblp_tvcg_2013_2020",
})

INV_COMP_4_DATASETS: frozenset[str] = frozenset({
    "dblp_tpami",
    "dblp_tor_2020",
    "dblp_thms_2023",
    "vispubdata_2010_2021_lcc",
})

OPT_CONFIG_SPECS: dict[str, dict[str, Any]] = {
    "current": {"name": "current", "gamma_scale_s": False, "lambda_c": 1.0, "eta": 0.0, "dual_elev": False},
    "gamma_s_vis_boost": {"name": "gamma_s_vis_boost", "gamma_scale_s": True, "lambda_c": 4.0, "eta": 1.0, "dual_elev": False},
    "dual_elev": {"name": "dual_elev", "gamma_scale_s": True, "lambda_c": 4.0, "eta": 1.0, "dual_elev": True},
}

WF_PROFILES: tuple[tuple[str, float, float, float], ...] = (
    ("wf_ctrl", 0.25, 0.0, DEFAULT_ALPHA_MIN),
    ("wf_best", 0.25, 2.0, DEFAULT_ALPHA_MIN),
)

FORBIDDEN_EVAL_COLS: frozenset[str] = frozenset({
    "b_phys",
    "ink_ratio_35",
    "b_unit_h",
    "pillar_ink_length_35",
    "projected_mean_pillar_len",
})


def build_group_plan() -> list[tuple[str, str, str, tuple[str, ...], str]]:
    """Return fast-to-slow (dataset, method, ref_kind, config_names, subset_tag) totaling 42 runs."""
    plan: list[tuple[str, str, str, tuple[str, ...], str]] = []
    for ds in ALL_8_DATASETS:
        if ds in UNVERIFIED_6_FREE:
            plan.append((ds, "proposed_free", "H_ref", ("current", "gamma_s_vis_boost", "dual_elev"), "a_free_href_6ds"))
        plan.append((ds, "proposed_fixedxy", "H_ref", ("current", "dual_elev"), "b_fixedxy_href_8ds"))
        if ds in INV_COMP_4_DATASETS:
            plan.append((ds, "proposed_free", "H_floor", ("current", "dual_elev"), "c_free_hfloor_4ds"))
    total_runs = sum(len(cfgs) for _, _, _, cfgs, _ in plan)
    assert total_runs == 42, f"Expected 42 runs, got {total_runs}"
    return plan


def _clone_recal_objective(
    template: RecalibratedObjective,
    cfg: Config,
    *,
    pillar_scale: float,
    canopy_w_prim: float,
    canopy_w_sec: float,
    crossing_table: dict[str, Any],
    lambda_x: float,
) -> RecalibratedObjective:
    """Fast bit-exact clone sharing immutable problem/incidence/penetration/canopy tables."""
    obj = copy.copy(template)
    obj.config = cfg
    obj.pillar_scale = float(pillar_scale)
    obj.penetration_mode = cfg.penetration_mode
    obj.quadratic_factor = 2.0 * obj.problem.scale * float(cfg.alpha)
    obj.canopy_weight = float(canopy_w_prim)
    obj.canopy_mu = float(cfg.canopy_mu)
    obj.canopy_eta = float(cfg.canopy_eta)
    obj.canopy_kappa_min = float(cfg.canopy_kappa_min)
    obj.secondary_canopy_weight = float(canopy_w_sec)
    # solve_recal_fixed_k_sa never invokes component_shift_deltas; avoid mutating shared records.
    obj._component_records = ()
    inject_crossing_table_into_objective(obj, crossing_table, float(lambda_x))
    return obj


def _evaluate_wf_profiles(
    src_data: dict[str, Any],
    layers: np.ndarray,
    *,
    delta_ref: float,
    delta_eff: float,
    s_factor: float,
    h_ref: float,
    exp_h_phys: float,
    fixed_k: int,
    height_mode_prefix: str,
    crossing_table: dict[str, Any],
    ctx: dict[str, Any] | None = None,
    cong: dict[str, Any] | None = None,
) -> tuple[dict[str, Any], dict[str, Any], dict[str, dict[str, Any]], dict[str, dict[str, Any]], dict[str, dict[str, Any]]]:
    """Evaluate both wf_ctrl and wf_best sharing ctx, cong, and crossing_table."""
    if ctx is None:
        ctx = cf.build_layout_context_fast(src_data, layers, delta_ref=delta_ref)
    if cong is None:
        cong = cf.compute_congestion_at_delta_eff_fast(
            src_data, layers, delta_eff=delta_eff, num_layers=fixed_k, crossing_table=crossing_table,
        )
    wfs: dict[str, dict[str, Any]] = {}
    metrics_by_wf: dict[str, dict[str, Any]] = {}
    audits_by_wf: dict[str, dict[str, Any]] = {}
    for wf_name, beta_pil, beta_reg, alpha_min in WF_PROFILES:
        wf = cf.solve_normalized_wf_custom(
            cong["congestion"],
            cong["pillars"],
            s_factor=s_factor,
            alpha_min=alpha_min,
            alpha_max=DEFAULT_ALPHA_MAX,
            beta_pil=beta_pil,
            beta_reg=beta_reg,
        )
        m = cf.evaluate_gap_layout_metrics_fast(
            src_data, layers, wf["layer_heights"],
            delta_ref=delta_ref, h_ref=h_ref, ctx=ctx, full_width_band=True,
        )
        aud = audit_invariant_4_prime(
            height_mode=f"{height_mode_prefix}_{wf_name}",
            layers=layers,
            layer_heights=wf["layer_heights"],
            delta_ref=delta_ref,
            expected_total_height_phys=exp_h_phys,
            s_factor=s_factor,
            overlap_violation_count=m["overlap_violation_count"],
            penetration_inclusive=m["penetration_inclusive"],
            reference_penetration_inclusive=int(ctx["pen_info"]["inclusive"]),
            b_int=m["b_int"],
            b_unit_h=m["b_unit_h"],
            b_phys=m["b_phys"],
            wf_result=wf,
            alpha_min=alpha_min,
            alpha_max=DEFAULT_ALPHA_MAX,
        )
        wfs[wf_name] = wf
        metrics_by_wf[wf_name] = m
        audits_by_wf[wf_name] = aud
    return ctx, cong, wfs, metrics_by_wf, audits_by_wf


def _extract_primary_metrics(m: dict[str, Any], wf: dict[str, Any], prefix: str) -> dict[str, Any]:
    """Extract strictly B_phys-free primary visibility metrics."""
    p = f"{prefix}_" if prefix else ""
    return {
        f"{p}mvar_35": float(m["mvar_35"]),
        f"{p}mvar_worst_35": float(m["mvar_worst_35"]),
        f"{p}mvar_aw_35": float(m["mvar_aw_35"]),
        f"{p}mvar_18": float(m["mvar_18"]),
        f"{p}cvr80_35": float(m["cvr80_35"]),
        f"{p}sop50_35": int(m["sop50_35"]),
        f"{p}sop50_ratio_35": float(m["sop50_ratio_35"]),
        f"{p}mvar_band_020h_min": float(m["mvar_band_020h_min"]),
        f"{p}mvar_band_020h_weighted": float(m["mvar_band_020h_weighted"]),
        f"{p}mvar_band_020h_densest": float(m["mvar_band_020h_densest"]),
        f"{p}mvar_band_020h_mean": float(m["mvar_band_020h_mean"]),
        f"{p}mvar_band_020h_windows": int(m["mvar_band_020h_windows"]),
        f"{p}mvar_band_020h_truncated_skipped": int(m["mvar_band_020h_truncated_skipped"]),
        f"{p}mvar_band_020h_is_full_width": bool(m["mvar_band_020h_is_full_width"]),
        f"{p}x25d": float(m["x25d"]),
        f"{p}x25d_band_020h": float(m["x25d_band_020h"]),
        f"{p}pz": int(m["penetration_inclusive"]),
        f"{p}gap_ratio": float(wf["gap_ratio_max_min"]),
        f"{p}at_lo_count": int(wf["at_lo_count"]),
        f"{p}kkt_u_max": float(wf["kkt_u"]["max_residual"]),
        f"{p}kkt_dh_max": float(wf["kkt_dh"]["max_residual"]),
        f"{p}overlap_violations": int(m["overlap_violation_count"]),
        f"{p}height_order_violations": int(m["height_order_violation_count"]),
    }


def _union_columns(rows: list[dict[str, Any]]) -> tuple[str, ...]:
    cols: list[str] = []
    seen: set[str] = set()
    for r in rows:
        for k in r.keys():
            if k not in seen:
                seen.add(k)
                cols.append(k)
    bad = [c for c in cols if any(tok in c.lower() for tok in ("b_phys", "ink_ratio", "b_unit_h", "pillar_ink"))]
    if bad:
        raise RuntimeError(f"Forbidden metric columns detected in primary CSV: {bad}")
    return tuple(cols)


def _git_info() -> dict[str, Any]:
    try:
        commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=str(ROOT), text=True, stderr=subprocess.DEVNULL).strip()
        branch = subprocess.check_output(["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=str(ROOT), text=True, stderr=subprocess.DEVNULL).strip()
        dirty = [ln for ln in subprocess.check_output(["git", "status", "--short"], cwd=str(ROOT), text=True, stderr=subprocess.DEVNULL).splitlines() if ln.strip()]
        return {"git_commit": commit, "git_branch": branch, "git_dirty": bool(dirty), "git_dirty_files": dirty}
    except Exception as exc:  # pragma: no cover
        return {"git_commit": "unknown", "git_branch": "unknown", "git_dirty": None, "git_dirty_files": [str(exc)]}


def _load_existing_rows(csv_path: Path) -> dict[tuple[str, str, str, str], dict[str, Any]]:
    if not csv_path.is_file():
        return {}
    out: dict[tuple[str, str, str, str], dict[str, Any]] = {}
    with csv_path.open("r", encoding="utf-8-sig", newline="") as fh:
        for r in csv.DictReader(fh):
            if r.get("status") == "ok" and r.get("invariant_4p_all_passed") == "True":
                lp = ROOT / str(r.get("layout_json_path", ""))
                if lp.is_file():
                    key = (r["dataset"], r["method"], r["ref_kind"], r["config_name"])
                    out[key] = r
    return out


def _compute_med_area_ratio(src_data: dict[str, Any], ds: str) -> float:
    """Compute median face area ratio vs greedy_firstfit (input XY) for fallback transparency."""
    ref_p = BENCH_DIR / "layouts" / ds / "greedy_firstfit_seed0.json"
    ref_d = json.loads(ref_p.read_text(encoding="utf-8-sig"))
    ctx_ref = cf.build_layout_context_fast(ref_d, extract_layers(ref_d), delta_ref=0.02)
    ctx_cur = cf.build_layout_context_fast(src_data, extract_layers(src_data), delta_ref=0.02)
    denom = float(ctx_ref["med_face_area"])
    return float(ctx_cur["med_face_area"] / denom) if denom > 0.0 else 1.0


def build_all8_merged_summary(
    out_dir: Path,
    opt_rows: list[dict[str, Any]],
) -> tuple[list[dict[str, Any]], dict[str, Any], dict[str, str]]:
    """Merge gap_04 (42 runs) + read-only gap_03 (marseille/tpami_2020 free H_ref) + greedy baselines."""
    extra_inputs: dict[str, str] = {}
    # Index gap_04 rows by (ds, method, ref_kind, cfg)
    idx_rows: dict[tuple[str, str, str, str], dict[str, Any]] = {
        (r["dataset"], r["method"], r["ref_kind"], r["config_name"]): dict(r)
        for r in opt_rows
    }

    # Re-score the 2 gap_03 cases (marseille_fixed, dblp_tpami_2020 x proposed_free x H_ref)
    # under BOTH wf_ctrl and wf_best read-only from gap_03/opt_sa/layouts/opt/!
    gap03_map = [
        ("marseille_fixed", "proposed_free", "H_ref", "marseille_free_s0", ("current", "gamma_s_vis_boost", "dual_elev")),
        ("dblp_tpami_2020", "proposed_free", "H_ref", "tpami2020_free_s0", ("current", "gamma_s_vis_boost", "dual_elev")),
    ]
    for ds, method, ref_kind, cid, cfgs in gap03_map:
        src_p = BENCH_DIR / "layouts" / ds / f"{method}_seed0.json"
        src_d = json.loads(src_p.read_text(encoding="utf-8-sig"))
        extra_inputs[_rel_path(src_p)] = _sha256_file(src_p)
        z_init = extract_layers(src_d)
        fixed_k = int(z_init.max()) + 1
        k_ref, refs = _load_dataset_refs(BENCH_DIR, ds)
        delta_ref = float(refs["delta_ref"])
        h_ref = float(refs["H_ref"])
        sc = compute_s_factor(fixed_k, float(refs[ref_kind]), delta_ref)
        s_factor = float(sc["s_factor"])
        delta_eff = float(sc["delta_eff"])
        exp_h_phys = float(sc["expected_total_height_phys"])
        xt_35 = cf.compute_window_crossing_table_fast(src_d, fixed_k, delta_eff, w_vis=DEFAULT_W_VIS, elevation=35.0, normalize_canvas="never")
        _, _, wfs_p, ms_p, _ = _evaluate_wf_profiles(
            src_d, z_init, delta_ref=delta_ref, delta_eff=delta_eff, s_factor=s_factor,
            h_ref=h_ref, exp_h_phys=exp_h_phys, fixed_k=fixed_k,
            height_mode_prefix="posthoc", crossing_table=xt_35,
        )
        # Read gap_03 opt_recalibration.csv for exact 5-term decomposition metadata
        g03_csv = GAP03_OPT_DIR / "opt_recalibration.csv"
        g03_meta: dict[str, dict[str, str]] = {}
        with g03_csv.open("r", encoding="utf-8-sig", newline="") as fh:
            for r in csv.DictReader(fh):
                if r["case_id"] == cid:
                    g03_meta[r["config_name"]] = r
        for cname in cfgs:
            lp = GAP03_OPT_DIR / "layouts" / "opt" / cid / f"{cname}_seed0.json"
            ld = json.loads(lp.read_text(encoding="utf-8-sig"))
            extra_inputs[_rel_path(lp)] = _sha256_file(lp)
            zr = extract_layers(ld)
            _, _, wfs_r, ms_r, auds_r = _evaluate_wf_profiles(
                src_d, zr, delta_ref=delta_ref, delta_eff=delta_eff, s_factor=s_factor,
                h_ref=h_ref, exp_h_phys=exp_h_phys, fixed_k=fixed_k,
                height_mode_prefix=f"gap03_opt_{cname}", crossing_table=xt_35,
            )
            gm = g03_meta[cname]
            rec = {
                "source_exp": "gap_03_reused",
                "subset_tag": "gap03_free_href_2ds",
                "dataset": ds,
                "method": method,
                "ref_kind": ref_kind,
                "config_name": cname,
                "fixed_k": fixed_k,
                "s_factor": s_factor,
                "delta_eff": delta_eff,
                "pz_init": int(ms_p["wf_ctrl"]["penetration_inclusive"]),
                "pz_reopt": int(ms_r["wf_ctrl"]["penetration_inclusive"]),
                "delta_pz": int(ms_r["wf_ctrl"]["penetration_inclusive"] - ms_p["wf_ctrl"]["penetration_inclusive"]),
                "pz_regressed": bool(ms_r["wf_ctrl"]["penetration_inclusive"] > ms_p["wf_ctrl"]["penetration_inclusive"]),
                "decomp_error_delta": float(gm["decomp_error_delta"]),
                "delta_js": float(gm["delta_js"]),
                "opt_delta_sBint": float(gm["delta_sBint"]),
                "opt_delta_alphaF": float(gm["delta_alphaF"]),
                "opt_delta_gammaP": float(gm["delta_gammaP"]),
                "opt_delta_lamCOmega": float(gm["delta_lamCOmega"]),
                "opt_delta_lamXXi": float(gm["delta_lamXXi"]),
                **_extract_primary_metrics(ms_p["wf_ctrl"], wfs_p["wf_ctrl"], "post_wf_ctrl"),
                **_extract_primary_metrics(ms_r["wf_ctrl"], wfs_r["wf_ctrl"], "reopt_wf_ctrl"),
                **_extract_primary_metrics(ms_p["wf_best"], wfs_p["wf_best"], "post_wf_best"),
                **_extract_primary_metrics(ms_r["wf_best"], wfs_r["wf_best"], "reopt_wf_best"),
                "invariant_4p_all_passed": all(a["passed"] for a in auds_r.values()),
                "layout_json_path": _rel_path(lp),
            }
            for wf_n in ("wf_ctrl", "wf_best"):
                rec[f"delta_{wf_n}_mvar_35"] = rec[f"reopt_{wf_n}_mvar_35"] - rec[f"post_{wf_n}_mvar_35"]
                rec[f"delta_{wf_n}_mvar_18"] = rec[f"reopt_{wf_n}_mvar_18"] - rec[f"post_{wf_n}_mvar_18"]
                rec[f"delta_{wf_n}_cvr80_35"] = rec[f"reopt_{wf_n}_cvr80_35"] - rec[f"post_{wf_n}_cvr80_35"]
                rec[f"delta_{wf_n}_mvar_020h_min"] = rec[f"reopt_{wf_n}_mvar_band_020h_min"] - rec[f"post_{wf_n}_mvar_band_020h_min"]
                rec[f"delta_{wf_n}_x25d"] = rec[f"reopt_{wf_n}_x25d"] - rec[f"post_{wf_n}_x25d"]
            idx_rows[(ds, method, ref_kind, cname)] = rec

    # Evaluate greedy_firstfit baseline at H_ref (all 8) and H_floor (4 inv-comp)
    greedy_cache: dict[tuple[str, str], dict[str, Any]] = {}
    med_area_ratios: dict[str, float] = {}
    summary_rows: list[dict[str, Any]] = []

    for ds in ALL_8_DATASETS:
        g_p = BENCH_DIR / "layouts" / ds / "greedy_firstfit_seed0.json"
        g_d = json.loads(g_p.read_text(encoding="utf-8-sig"))
        extra_inputs[_rel_path(g_p)] = _sha256_file(g_p)
        zg = extract_layers(g_d)
        kg = int(zg.max()) + 1
        k_ref, refs = _load_dataset_refs(BENCH_DIR, ds)
        delta_ref = float(refs["delta_ref"])
        h_ref = float(refs["H_ref"])
        ctx_g = cf.build_layout_context_fast(g_d, zg, delta_ref=delta_ref)
        f_p = BENCH_DIR / "layouts" / ds / "proposed_free_seed0.json"
        f_d = json.loads(f_p.read_text(encoding="utf-8-sig"))
        ctx_f = cf.build_layout_context_fast(f_d, extract_layers(f_d), delta_ref=delta_ref)
        med_area_ratios[ds] = float(ctx_f["med_face_area"] / ctx_g["med_face_area"]) if ctx_g["med_face_area"] > 0 else 1.0

        ref_list = ("H_ref", "H_floor") if ds in INV_COMP_4_DATASETS else ("H_ref",)
        for ref_kind in ref_list:
            sc_g = compute_s_factor(kg, float(refs[ref_kind]), delta_ref)
            xt_g = cf.compute_window_crossing_table_fast(g_d, kg, float(sc_g["delta_eff"]), w_vis=DEFAULT_W_VIS, elevation=35.0, normalize_canvas="never")
            _, _, wfs_g, ms_g, auds_g = _evaluate_wf_profiles(
                g_d, zg, delta_ref=delta_ref, delta_eff=float(sc_g["delta_eff"]),
                s_factor=float(sc_g["s_factor"]), h_ref=h_ref,
                exp_h_phys=float(sc_g["expected_total_height_phys"]), fixed_k=kg,
                height_mode_prefix="greedy", crossing_table=xt_g, ctx=ctx_g,
            )
            g_rec = {
                "dataset": ds,
                "ref_kind": ref_kind,
                "method": "greedy_firstfit",
                "config_name": "posthoc_baseline",
                "source_exp": "bench_01_rescored",
                "fixed_k": kg,
                "s_factor": float(sc_g["s_factor"]),
                "med_area_ratio_free_vs_greedy": med_area_ratios[ds],
                "pz_init": int(ms_g["wf_ctrl"]["penetration_inclusive"]),
                "pz_reopt": int(ms_g["wf_ctrl"]["penetration_inclusive"]),
                "delta_pz": 0,
                "pz_regressed": False,
                "wf_ctrl_mvar_35": float(ms_g["wf_ctrl"]["mvar_35"]),
                "wf_ctrl_mvar_18": float(ms_g["wf_ctrl"]["mvar_18"]),
                "wf_ctrl_cvr80_35": float(ms_g["wf_ctrl"]["cvr80_35"]),
                "wf_ctrl_sop50_35": int(ms_g["wf_ctrl"]["sop50_35"]),
                "wf_ctrl_b020_min": float(ms_g["wf_ctrl"]["mvar_band_020h_min"]),
                "wf_ctrl_b020_weighted": float(ms_g["wf_ctrl"]["mvar_band_020h_weighted"]),
                "wf_ctrl_b020_densest": float(ms_g["wf_ctrl"]["mvar_band_020h_densest"]),
                "wf_ctrl_x25d": float(ms_g["wf_ctrl"]["x25d"]),
                "wf_ctrl_gap_ratio": float(wfs_g["wf_ctrl"]["gap_ratio_max_min"]),
                "wf_best_mvar_35": float(ms_g["wf_best"]["mvar_35"]),
                "wf_best_mvar_18": float(ms_g["wf_best"]["mvar_18"]),
                "wf_best_cvr80_35": float(ms_g["wf_best"]["cvr80_35"]),
                "wf_best_sop50_35": int(ms_g["wf_best"]["sop50_35"]),
                "wf_best_b020_min": float(ms_g["wf_best"]["mvar_band_020h_min"]),
                "wf_best_b020_weighted": float(ms_g["wf_best"]["mvar_band_020h_weighted"]),
                "wf_best_b020_densest": float(ms_g["wf_best"]["mvar_band_020h_densest"]),
                "wf_best_x25d": float(ms_g["wf_best"]["x25d"]),
                "wf_best_gap_ratio": float(wfs_g["wf_best"]["gap_ratio_max_min"]),
                "invariant_4p_all_passed": all(a["passed"] for a in auds_g.values()),
            }
            greedy_cache[(ds, ref_kind)] = g_rec
            summary_rows.append(g_rec)

            # Emit posthoc + opt rows for fixedxy and free
            for method in ("proposed_fixedxy", "proposed_free"):
                if ref_kind == "H_floor" and method != "proposed_free":
                    continue
                cfgs = ("current", "gamma_s_vis_boost", "dual_elev") if (method == "proposed_free" and ref_kind == "H_ref") else ("current", "dual_elev")
                # Emit posthoc row once from current
                cur_r = idx_rows[(ds, method, ref_kind, "current")]
                summary_rows.append({
                    "dataset": ds,
                    "ref_kind": ref_kind,
                    "method": method,
                    "config_name": "posthoc_baseline",
                    "source_exp": cur_r.get("source_exp", "gap_04"),
                    "fixed_k": int(cur_r["fixed_k"]),
                    "s_factor": float(cur_r["s_factor"]),
                    "med_area_ratio_free_vs_greedy": med_area_ratios[ds],
                    "pz_init": int(cur_r["pz_init"]),
                    "pz_reopt": int(cur_r["pz_init"]),
                    "delta_pz": 0,
                    "pz_regressed": False,
                    "wf_ctrl_mvar_35": float(cur_r["post_wf_ctrl_mvar_35"]),
                    "wf_ctrl_mvar_18": float(cur_r["post_wf_ctrl_mvar_18"]),
                    "wf_ctrl_cvr80_35": float(cur_r["post_wf_ctrl_cvr80_35"]),
                    "wf_ctrl_sop50_35": int(cur_r["post_wf_ctrl_sop50_35"]),
                    "wf_ctrl_b020_min": float(cur_r["post_wf_ctrl_mvar_band_020h_min"]),
                    "wf_ctrl_b020_weighted": float(cur_r["post_wf_ctrl_mvar_band_020h_weighted"]),
                    "wf_ctrl_b020_densest": float(cur_r["post_wf_ctrl_mvar_band_020h_densest"]),
                    "wf_ctrl_x25d": float(cur_r["post_wf_ctrl_x25d"]),
                    "wf_ctrl_gap_ratio": float(cur_r["post_wf_ctrl_gap_ratio"]),
                    "wf_best_mvar_35": float(cur_r["post_wf_best_mvar_35"]),
                    "wf_best_mvar_18": float(cur_r["post_wf_best_mvar_18"]),
                    "wf_best_cvr80_35": float(cur_r["post_wf_best_cvr80_35"]),
                    "wf_best_sop50_35": int(cur_r["post_wf_best_sop50_35"]),
                    "wf_best_b020_min": float(cur_r["post_wf_best_mvar_band_020h_min"]),
                    "wf_best_b020_weighted": float(cur_r["post_wf_best_mvar_band_020h_weighted"]),
                    "wf_best_b020_densest": float(cur_r["post_wf_best_mvar_band_020h_densest"]),
                    "wf_best_x25d": float(cur_r["post_wf_best_x25d"]),
                    "wf_best_gap_ratio": float(cur_r["post_wf_best_gap_ratio"]),
                    "invariant_4p_all_passed": True,
                })
                for cname in cfgs:
                    rr = idx_rows[(ds, method, ref_kind, cname)]
                    summary_rows.append({
                        "dataset": ds,
                        "ref_kind": ref_kind,
                        "method": method,
                        "config_name": cname,
                        "source_exp": rr.get("source_exp", "gap_04"),
                        "fixed_k": int(rr["fixed_k"]),
                        "s_factor": float(rr["s_factor"]),
                        "med_area_ratio_free_vs_greedy": med_area_ratios[ds],
                        "pz_init": int(rr["pz_init"]),
                        "pz_reopt": int(rr["pz_reopt"]),
                        "delta_pz": int(rr["delta_pz"]),
                        "pz_regressed": str(rr["pz_regressed"]) == "True" or rr["pz_regressed"] is True,
                        "wf_ctrl_mvar_35": float(rr["reopt_wf_ctrl_mvar_35"]),
                        "wf_ctrl_mvar_18": float(rr["reopt_wf_ctrl_mvar_18"]),
                        "wf_ctrl_cvr80_35": float(rr["reopt_wf_ctrl_cvr80_35"]),
                        "wf_ctrl_sop50_35": int(rr["reopt_wf_ctrl_sop50_35"]),
                        "wf_ctrl_b020_min": float(rr["reopt_wf_ctrl_mvar_band_020h_min"]),
                        "wf_ctrl_b020_weighted": float(rr["reopt_wf_ctrl_mvar_band_020h_weighted"]),
                        "wf_ctrl_b020_densest": float(rr["reopt_wf_ctrl_mvar_band_020h_densest"]),
                        "wf_ctrl_x25d": float(rr["reopt_wf_ctrl_x25d"]),
                        "wf_ctrl_gap_ratio": float(rr["reopt_wf_ctrl_gap_ratio"]),
                        "wf_best_mvar_35": float(rr["reopt_wf_best_mvar_35"]),
                        "wf_best_mvar_18": float(rr["reopt_wf_best_mvar_18"]),
                        "wf_best_cvr80_35": float(rr["reopt_wf_best_cvr80_35"]),
                        "wf_best_sop50_35": int(rr["reopt_wf_best_sop50_35"]),
                        "wf_best_b020_min": float(rr["reopt_wf_best_mvar_band_020h_min"]),
                        "wf_best_b020_weighted": float(rr["reopt_wf_best_mvar_band_020h_weighted"]),
                        "wf_best_b020_densest": float(rr["reopt_wf_best_mvar_band_020h_densest"]),
                        "wf_best_x25d": float(rr["reopt_wf_best_x25d"]),
                        "wf_best_gap_ratio": float(rr["reopt_wf_best_gap_ratio"]),
                        "invariant_4p_all_passed": str(rr["invariant_4p_all_passed"]) == "True" or rr["invariant_4p_all_passed"] is True,
                    })

    # Compute comprehensive win/tie/loss summary vs greedy (H_ref all 8 + H_floor 4)
    def _wtl(pairs: list[tuple[float, float]], eps: float = 1e-12) -> dict[str, int]:
        w = sum(1 for a, b in pairs if a > b + eps)
        t = sum(1 for a, b in pairs if abs(a - b) <= eps)
        l = sum(1 for a, b in pairs if a < b - eps)
        return {"win": w, "tie": t, "loss": l}

    def _get(ds: str, rk: str, m: str, c: str) -> dict[str, Any]:
        for r in summary_rows:
            if r["dataset"] == ds and r["ref_kind"] == rk and r["method"] == m and r["config_name"] == c:
                return r
        raise KeyError((ds, rk, m, c))

    wl: dict[str, Any] = {"H_ref_all8": {}, "H_floor_4ds_free": {}, "dual_elev_vs_current": {}, "fallback_detail_href": []}
    for wf_n in ("wf_ctrl", "wf_best"):
        k_m35 = f"{wf_n}_mvar_35"
        k_m18 = f"{wf_n}_mvar_18"
        k_cvr = f"{wf_n}_cvr80_35"
        k_bmin = f"{wf_n}_b020_min"
        k_x = f"{wf_n}_x25d"
        sub: dict[str, Any] = {}
        for m, c in [
            ("proposed_fixedxy", "posthoc_baseline"),
            ("proposed_fixedxy", "current"),
            ("proposed_fixedxy", "dual_elev"),
            ("proposed_free", "posthoc_baseline"),
            ("proposed_free", "current"),
            ("proposed_free", "gamma_s_vis_boost"),
            ("proposed_free", "dual_elev"),
        ]:
            sub[f"{m}__{c}"] = {
                "mvar_35": _wtl([(_get(ds, "H_ref", m, c)[k_m35], _get(ds, "H_ref", "greedy_firstfit", "posthoc_baseline")[k_m35]) for ds in ALL_8_DATASETS]),
                "mvar_18": _wtl([(_get(ds, "H_ref", m, c)[k_m18], _get(ds, "H_ref", "greedy_firstfit", "posthoc_baseline")[k_m18]) for ds in ALL_8_DATASETS]),
                "cvr80_35": _wtl([(_get(ds, "H_ref", m, c)[k_cvr], _get(ds, "H_ref", "greedy_firstfit", "posthoc_baseline")[k_cvr]) for ds in ALL_8_DATASETS]),
                "b020_min": _wtl([(_get(ds, "H_ref", m, c)[k_bmin], _get(ds, "H_ref", "greedy_firstfit", "posthoc_baseline")[k_bmin]) for ds in ALL_8_DATASETS]),
                "x25d_lower": _wtl([(_get(ds, "H_ref", "greedy_firstfit", "posthoc_baseline")[k_x], _get(ds, "H_ref", m, c)[k_x]) for ds in ALL_8_DATASETS]),
                "pz_regressed_vs_init": sum(1 for ds in ALL_8_DATASETS if _get(ds, "H_ref", m, c)["pz_regressed"]),
            }
        # Fallback 1: oracle max(fixedxy, free) after dual_elev
        oracle_m35, oracle_m18, oracle_cvr, oracle_bmin, oracle_x = [], [], [], [], []
        # Fallback 2: label-free rule (select free iff K_free < K_fixedxy and medA_free/medA_greedy <= 1.75)
        rule_m35, rule_m18, rule_cvr, rule_bmin, rule_x = [], [], [], [], []
        for ds in ALL_8_DATASETS:
            g = _get(ds, "H_ref", "greedy_firstfit", "posthoc_baseline")
            fx = _get(ds, "H_ref", "proposed_fixedxy", "dual_elev")
            fr = _get(ds, "H_ref", "proposed_free", "dual_elev")
            oracle_m35.append((max(fx[k_m35], fr[k_m35]), g[k_m35]))
            oracle_m18.append((max(fx[k_m18], fr[k_m18]), g[k_m18]))
            oracle_cvr.append((max(fx[k_cvr], fr[k_cvr]), g[k_cvr]))
            oracle_bmin.append((max(fx[k_bmin], fr[k_bmin]), g[k_bmin]))
            oracle_x.append((g[k_x], min(fx[k_x], fr[k_x])))
            pick_free = (fr["fixed_k"] < fx["fixed_k"]) and (fr["med_area_ratio_free_vs_greedy"] <= 1.75)
            ch = fr if pick_free else fx
            rule_m35.append((ch[k_m35], g[k_m35]))
            rule_m18.append((ch[k_m18], g[k_m18]))
            rule_cvr.append((ch[k_cvr], g[k_cvr]))
            rule_bmin.append((ch[k_bmin], g[k_bmin]))
            rule_x.append((g[k_x], ch[k_x]))
            if wf_n == "wf_best":
                wl["fallback_detail_href"].append({
                    "dataset": ds,
                    "k_greedy": g["fixed_k"],
                    "k_fixedxy": fx["fixed_k"],
                    "k_free": fr["fixed_k"],
                    "medA_free_vs_greedy": fr["med_area_ratio_free_vs_greedy"],
                    "rule_choice": "free" if pick_free else "fixedxy",
                    "wf_best_mvar35_greedy": g[k_m35],
                    "wf_best_mvar35_fx_dual": fx[k_m35],
                    "wf_best_mvar35_free_dual": fr[k_m35],
                    "wf_best_mvar35_oracle": max(fx[k_m35], fr[k_m35]),
                    "wf_best_mvar35_rule": ch[k_m35],
                    "rule_beats_greedy": ch[k_m35] > g[k_m35],
                    "oracle_beats_greedy": max(fx[k_m35], fr[k_m35]) > g[k_m35],
                })
        sub["oracle_max_fx_free__dual_elev"] = {
            "mvar_35": _wtl(oracle_m35),
            "mvar_18": _wtl(oracle_m18),
            "cvr80_35": _wtl(oracle_cvr),
            "b020_min": _wtl(oracle_bmin),
            "x25d_lower": _wtl(oracle_x),
        }
        sub["rule_fx_free_klt_medA175__dual_elev"] = {
            "mvar_35": _wtl(rule_m35),
            "mvar_18": _wtl(rule_m18),
            "cvr80_35": _wtl(rule_cvr),
            "b020_min": _wtl(rule_bmin),
            "x25d_lower": _wtl(rule_x),
        }
        wl["H_ref_all8"][wf_n] = sub

        wl["H_floor_4ds_free"][wf_n] = {
            c: {
                "mvar_35_vs_greedy": _wtl([(_get(ds, "H_floor", "proposed_free", c)[k_m35], _get(ds, "H_floor", "greedy_firstfit", "posthoc_baseline")[k_m35]) for ds in sorted(INV_COMP_4_DATASETS)]),
                "mvar_35_vs_posthoc": _wtl([(_get(ds, "H_floor", "proposed_free", c)[k_m35], _get(ds, "H_floor", "proposed_free", "posthoc_baseline")[k_m35]) for ds in sorted(INV_COMP_4_DATASETS)]),
                "mean_delta_mvar_35_vs_posthoc": float(np.mean([_get(ds, "H_floor", "proposed_free", c)[k_m35] - _get(ds, "H_floor", "proposed_free", "posthoc_baseline")[k_m35] for ds in sorted(INV_COMP_4_DATASETS)])),
            }
            for c in ("current", "dual_elev")
        }

        wl["dual_elev_vs_current"][wf_n] = {
            "free_H_ref_8ds": _wtl([(_get(ds, "H_ref", "proposed_free", "dual_elev")[k_m35], _get(ds, "H_ref", "proposed_free", "current")[k_m35]) for ds in ALL_8_DATASETS]),
            "fixedxy_H_ref_8ds": _wtl([(_get(ds, "H_ref", "proposed_fixedxy", "dual_elev")[k_m35], _get(ds, "H_ref", "proposed_fixedxy", "current")[k_m35]) for ds in ALL_8_DATASETS]),
            "free_H_floor_4ds": _wtl([(_get(ds, "H_floor", "proposed_free", "dual_elev")[k_m35], _get(ds, "H_floor", "proposed_free", "current")[k_m35]) for ds in sorted(INV_COMP_4_DATASETS)]),
            "mean_dM35_free_H_ref_8ds": float(np.mean([_get(ds, "H_ref", "proposed_free", "dual_elev")[k_m35] - _get(ds, "H_ref", "proposed_free", "current")[k_m35] for ds in ALL_8_DATASETS])),
            "mean_dM35_fixedxy_H_ref_8ds": float(np.mean([_get(ds, "H_ref", "proposed_fixedxy", "dual_elev")[k_m35] - _get(ds, "H_ref", "proposed_fixedxy", "current")[k_m35] for ds in ALL_8_DATASETS])),
        }

    return summary_rows, wl, extra_inputs


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run gap_04 full 42-run RQ-OPT suite sequentially.")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--budget", type=int, default=DEFAULT_BUDGET)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--resume", action="store_true", default=True)
    parser.add_argument("--no-resume", dest="resume", action="store_false")
    parser.add_argument("--only-summary", action="store_true")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    started_utc = datetime.now(timezone.utc).isoformat()
    t0 = time.perf_counter()
    args = _parse_args(argv)
    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    bench_prov = _verify_bench_manifest(BENCH_DIR)

    csv_path = out_dir / "opt_full_results.csv"
    existing = _load_existing_rows(csv_path) if args.resume else {}
    rows: list[dict[str, Any]] = list(existing.values())
    audits: list[dict[str, Any]] = []
    inputs_sha: dict[str, str] = {}
    plan = build_group_plan()

    if not args.only_summary:
        lib_path = DEFAULT_SEARCH_LIBRARY if DEFAULT_SEARCH_LIBRARY.is_file() else None
        done_count = 0
        total_runs = 42
        for ds, method, ref_kind, cfg_names, subset_tag in plan:
            pending = [c for c in cfg_names if (ds, method, ref_kind, c) not in existing]
            src_path = BENCH_DIR / "layouts" / ds / f"{method}_seed0.json"
            inputs_sha[_rel_path(src_path)] = _sha256_file(src_path)
            if not pending:
                done_count += len(cfg_names)
                print(f"[skip] {ds}/{method}/{ref_kind} ({len(cfg_names)} cached)", flush=True)
                continue

            g_t0 = time.perf_counter()
            print(f"[group] {ds}/{method}/{ref_kind} pending={pending}", flush=True)
            src_data = json.loads(src_path.read_text(encoding="utf-8-sig"))
            z_init = extract_layers(src_data)
            fixed_k = int(z_init.max()) + 1
            k_ref, refs = _load_dataset_refs(BENCH_DIR, ds)
            delta_ref = float(refs["delta_ref"])
            h_ref = float(refs["H_ref"])
            target_h = float(refs[ref_kind])
            sc = compute_s_factor(fixed_k, target_h, delta_ref)
            s_factor = float(sc["s_factor"])
            delta_eff = float(sc["delta_eff"])
            exp_h_phys = float(sc["expected_total_height_phys"])

            pre_overlaps = extract_overlaps_strtree(src_data)
            problem = prepare_problem(src_data, reg=DEFAULT_REG, overlaps=pre_overlaps)

            xt_35 = cf.compute_window_crossing_table_fast(
                src_data, fixed_k, delta_eff, w_vis=DEFAULT_W_VIS, elevation=35.0, normalize_canvas="never",
            )
            need_dual = "dual_elev" in pending
            xt_dual = None
            if need_dual:
                xt_18 = cf.compute_window_crossing_table_fast(
                    src_data, fixed_k, delta_eff, w_vis=DEFAULT_W_VIS, elevation=18.0, normalize_canvas="never",
                )
                xt_dual = merge_crossing_tables(xt_35, xt_18)

            ctx_p, cong_p, wfs_p, ms_p, auds_p = _evaluate_wf_profiles(
                src_data, z_init,
                delta_ref=delta_ref, delta_eff=delta_eff, s_factor=s_factor,
                h_ref=h_ref, exp_h_phys=exp_h_phys, fixed_k=fixed_k,
                height_mode_prefix="posthoc", crossing_table=xt_35,
            )

            # Build canopy 35° (and 18° if needed) once for this (ds, method, ref_kind) group!
            tmpl_cfg = Config(
                method="anneal",
                objective="hybrid",
                alpha=DEFAULT_ALPHA,
                gamma=DEFAULT_GAMMA,
                seed=int(args.seed),
                reg=DEFAULT_REG,
                max_iterations=int(args.budget),
                layer_cap=fixed_k,
                optimize_free_edges=None,
                penetration_mode="inclusive",
                proj_weight=0.0,
                proj_mode="4dir",
                canopy_weight=1.0,
                canopy_mu=DEFAULT_MU,
                canopy_eta=0.0,
                z_step_ratio=delta_eff,
                guided_prob=DEFAULT_P_DEF,
                z_align=False,
            )
            template_obj = RecalibratedObjective(
                problem,
                tmpl_cfg,
                pillar_scale=s_factor,
                proj_cap=fixed_k,
                canopy_cap=fixed_k,
                native_library=lib_path,
                secondary_elevation=18.0 if need_dual else None,
                secondary_canopy_weight=1.0 if need_dual else 0.0,
            )
            print(
                f"  prep done K={fixed_k} s={s_factor:.3f} xt35={xt_35['elapsed_seconds']:.2f}s prep_total={time.perf_counter()-g_t0:.2f}s",
                flush=True,
            )

            layouts_dir = out_dir / "layouts" / ds
            layouts_dir.mkdir(parents=True, exist_ok=True)

            for cname in cfg_names:
                if (ds, method, ref_kind, cname) in existing:
                    done_count += 1
                    continue
                spec = OPT_CONFIG_SPECS[cname]
                is_dual = bool(spec["dual_elev"])
                gamma_eff = float(DEFAULT_GAMMA * s_factor) if spec["gamma_scale_s"] else float(DEFAULT_GAMMA)
                lambda_c = float(spec["lambda_c"])
                eta = float(spec["eta"])
                cw_prim = 0.5 * lambda_c if is_dual else lambda_c
                cw_sec = 0.5 * lambda_c if is_dual else 0.0

                rt0 = time.perf_counter()
                cfg_obj = Config(
                    method="anneal",
                    objective="hybrid",
                    alpha=DEFAULT_ALPHA,
                    gamma=gamma_eff,
                    seed=int(args.seed),
                    reg=DEFAULT_REG,
                    max_iterations=int(args.budget),
                    layer_cap=fixed_k,
                    optimize_free_edges=None,
                    penetration_mode="inclusive",
                    proj_weight=0.0,
                    proj_mode="4dir",
                    canopy_weight=cw_prim,
                    canopy_mu=DEFAULT_MU,
                    canopy_eta=eta,
                    z_step_ratio=delta_eff,
                    guided_prob=DEFAULT_P_DEF,
                    z_align=False,
                )
                obj = _clone_recal_objective(
                    template_obj,
                    cfg_obj,
                    pillar_scale=s_factor,
                    canopy_w_prim=cw_prim,
                    canopy_w_sec=cw_sec,
                    crossing_table=xt_dual if is_dual else xt_35,
                    lambda_x=(0.5 * DEFAULT_LAMBDA_X) if is_dual else DEFAULT_LAMBDA_X,
                )
                d_init = obj.decompose(z_init)
                if d_init["decomp_error"] > 1e-9:
                    raise RuntimeError(f"Init 5-term decomp error {d_init['decomp_error']:.3e} > 1e-9")

                z_reopt, sa_stats = solve_recal_fixed_k_sa(
                    obj, z_init, budget=int(args.budget), seed=int(args.seed),
                    temp_mode="heuristic", target_acc=0.20, sample_every=500,
                )
                d_reopt = obj.decompose(z_reopt)
                if d_reopt["decomp_error"] > 1e-9:
                    raise RuntimeError(f"Final 5-term decomp error {d_reopt['decomp_error']:.3e} > 1e-9")

                d_pillar = d_reopt["t_pillar"] - d_init["t_pillar"]
                d_quad = d_reopt["t_quad"] - d_init["t_quad"]
                d_pen = d_reopt["t_pen"] - d_init["t_pen"]
                d_canopy = d_reopt["t_canopy"] - d_init["t_canopy"]
                d_xing = d_reopt["t_xing"] - d_init["t_xing"]
                d_total_exact = float(d_reopt["exact_value"] - d_init["exact_value"])
                d_err = abs((d_pillar + d_quad + d_pen + d_canopy + d_xing) - d_total_exact)
                if d_err > 1e-9:
                    raise RuntimeError(f"Delta 5-term decomp error {d_err:.3e} > 1e-9")

                _, _, wfs_r, ms_r, auds_r = _evaluate_wf_profiles(
                    src_data, z_reopt,
                    delta_ref=delta_ref, delta_eff=delta_eff, s_factor=s_factor,
                    h_ref=h_ref, exp_h_phys=exp_h_phys, fixed_k=fixed_k,
                    height_mode_prefix=f"gap04_opt_{cname}", crossing_table=xt_35,
                )
                all_passed = all(a["passed"] for a in auds_r.values())
                out_json = layouts_dir / f"{method}__{ref_kind}__{cname}_seed{args.seed}.json"
                _save_reopt_layout(
                    out_json, src_data, problem, z_reopt, wfs_r["wf_best"], auds_r["wf_best"],
                    height_mode=f"gap04_opt_{cname}_wf_best",
                    meta={
                        "dataset": ds, "method": method, "ref_kind": ref_kind, "config_name": cname,
                        "seed": int(args.seed), "k_ref": k_ref, "fixed_k": fixed_k,
                        "s_factor": s_factor, "delta_ref": delta_ref, "delta_eff": delta_eff,
                        "alpha": DEFAULT_ALPHA, "gamma_eff": gamma_eff, "lambda_c": lambda_c,
                        "lambda_x": DEFAULT_LAMBDA_X, "eta": eta, "dual_elev": is_dual,
                        "wf_profile_saved_heights": "wf_best(0.25,2.0,0.45)",
                        "wf_ctrl_layer_heights": list(wfs_r["wf_ctrl"]["layer_heights"]),
                        "decomp_init": d_init, "decomp_reopt": d_reopt, "delta_decomp_err": d_err,
                    },
                    sa_stats=sa_stats,
                )
                elap = time.perf_counter() - rt0
                rec: dict[str, Any] = {
                    "source_exp": "gap_04",
                    "subset_tag": subset_tag,
                    "dataset": ds,
                    "method": method,
                    "ref_kind": ref_kind,
                    "config_name": cname,
                    "status": "ok",
                    "seed": int(args.seed),
                    "k_ref": k_ref,
                    "fixed_k": fixed_k,
                    "used_layers": int(sa_stats["used_layers"]),
                    "s_factor": s_factor,
                    "delta_ref": delta_ref,
                    "delta_eff": delta_eff,
                    "budget": int(args.budget),
                    "alpha": DEFAULT_ALPHA,
                    "gamma_eff": gamma_eff,
                    "lambda_c": lambda_c,
                    "lambda_x": DEFAULT_LAMBDA_X,
                    "eta": eta,
                    "dual_elev": is_dual,
                    "t0": float(sa_stats["start_temperature"]),
                    "js_init": float(d_init["exact_value"]),
                    "js_reopt": float(d_reopt["exact_value"]),
                    "delta_js": d_total_exact,
                    "opt_delta_sBint": float(d_pillar),
                    "opt_delta_alphaF": float(d_quad),
                    "opt_delta_gammaP": float(d_pen),
                    "opt_delta_lamCOmega": float(d_canopy),
                    "opt_delta_lamXXi": float(d_xing),
                    "decomp_error_init": float(d_init["decomp_error"]),
                    "decomp_error_reopt": float(d_reopt["decomp_error"]),
                    "decomp_error_delta": float(d_err),
                    "opt_b_int_init": float(d_init["raw_b_int"]),
                    "opt_b_int_reopt": float(d_reopt["raw_b_int"]),
                    "pz_init": int(ms_p["wf_ctrl"]["penetration_inclusive"]),
                    "pz_reopt": int(ms_r["wf_ctrl"]["penetration_inclusive"]),
                    "delta_pz": int(ms_r["wf_ctrl"]["penetration_inclusive"] - ms_p["wf_ctrl"]["penetration_inclusive"]),
                    "pz_regressed": bool(ms_r["wf_ctrl"]["penetration_inclusive"] > ms_p["wf_ctrl"]["penetration_inclusive"]),
                    "imp_total": int(sa_stats["imp_total"]),
                    "imp_0_4k": int(sa_stats["imp_0_4k"]),
                    "last_imp": int(sa_stats["last_imp"]),
                    "empty_layer_rejects": int(sa_stats["empty_layer_rejects"]),
                    **_extract_primary_metrics(ms_p["wf_ctrl"], wfs_p["wf_ctrl"], "post_wf_ctrl"),
                    **_extract_primary_metrics(ms_r["wf_ctrl"], wfs_r["wf_ctrl"], "reopt_wf_ctrl"),
                    **_extract_primary_metrics(ms_p["wf_best"], wfs_p["wf_best"], "post_wf_best"),
                    **_extract_primary_metrics(ms_r["wf_best"], wfs_r["wf_best"], "reopt_wf_best"),
                    "invariant_4p_all_passed": all_passed,
                    "sa_seconds": float(sa_stats["sa_seconds"]),
                    "elapsed_seconds": elap,
                    "layout_json_path": _rel_path(out_json),
                }
                for wf_n in ("wf_ctrl", "wf_best"):
                    rec[f"delta_{wf_n}_mvar_35"] = rec[f"reopt_{wf_n}_mvar_35"] - rec[f"post_{wf_n}_mvar_35"]
                    rec[f"delta_{wf_n}_mvar_18"] = rec[f"reopt_{wf_n}_mvar_18"] - rec[f"post_{wf_n}_mvar_18"]
                    rec[f"delta_{wf_n}_cvr80_35"] = rec[f"reopt_{wf_n}_cvr80_35"] - rec[f"post_{wf_n}_cvr80_35"]
                    rec[f"delta_{wf_n}_mvar_020h_min"] = rec[f"reopt_{wf_n}_mvar_band_020h_min"] - rec[f"post_{wf_n}_mvar_band_020h_min"]
                    rec[f"delta_{wf_n}_x25d"] = rec[f"reopt_{wf_n}_x25d"] - rec[f"post_{wf_n}_x25d"]

                rows.append(rec)
                existing[(ds, method, ref_kind, cname)] = rec
                _atomic_write_csv(csv_path, _union_columns(rows), rows)
                done_count += 1
                print(
                    f"  [{done_count:2d}/{total_runs}] {ds}/{method}/{ref_kind}/{cname} "
                    f"dM35_ctrl={rec['delta_wf_ctrl_mvar_35']:+.4f} dM35_best={rec['delta_wf_best_mvar_35']:+.4f} "
                    f"dP={rec['delta_pz']:+d} err={d_err:.1e} pass={all_passed} sa={rec['sa_seconds']:.1f}s elap={elap:.1f}s",
                    flush=True,
                )

    # Sort opt_full_results.csv canonically
    plan_order = {
        (ds, m, rk, cn): i
        for i, (ds, m, rk, cns, _) in enumerate(plan)
        for cn in cns
    }
    rows.sort(key=lambda r: (plan_order.get((r["dataset"], r["method"], r["ref_kind"], r["config_name"]), 999), r["config_name"]))
    _atomic_write_csv(csv_path, _union_columns(rows), rows)

    # Build audit records directly from all 42 verified rows + disk SHA-256
    max_decomp_err = 0.0
    max_kkt_u = 0.0
    max_kkt_dh = 0.0
    for r in rows:
        lp = ROOT / r["layout_json_path"]
        assert lp.is_file(), f"Missing layout file: {lp}"
        d_e = max(float(r["decomp_error_init"]), float(r["decomp_error_reopt"]), float(r["decomp_error_delta"]))
        ku = max(float(r["reopt_wf_ctrl_kkt_u_max"]), float(r["reopt_wf_best_kkt_u_max"]))
        kd = max(float(r["reopt_wf_ctrl_kkt_dh_max"]), float(r["reopt_wf_best_kkt_dh_max"]))
        max_decomp_err = max(max_decomp_err, d_e)
        max_kkt_u = max(max_kkt_u, ku)
        max_kkt_dh = max(max_kkt_dh, kd)
        audits.append({
            "dataset": r["dataset"],
            "method": r["method"],
            "ref_kind": r["ref_kind"],
            "config_name": r["config_name"],
            "fixed_k": int(r["fixed_k"]),
            "used_layers": int(r["used_layers"]),
            "decomp_error_max": d_e,
            "kkt_u_max": ku,
            "kkt_dh_max": kd,
            "invariant_4p_all_passed": str(r["invariant_4p_all_passed"]) == "True" or r["invariant_4p_all_passed"] is True,
            "layout_json_path": r["layout_json_path"],
            "layout_sha256": _sha256_file(lp),
        })

    # Build 8/8 merged summary + win/loss JSON
    print("[summary] building opt_all8_merged_summary.csv & opt_all8_winloss.json...", flush=True)
    summary_rows, wl, extra_inputs = build_all8_merged_summary(out_dir, rows)
    inputs_sha.update(extra_inputs)
    summary_csv = out_dir / "opt_all8_merged_summary.csv"
    wl_json = out_dir / "opt_all8_winloss.json"
    _atomic_write_csv(summary_csv, _union_columns(summary_rows), summary_rows)
    _atomic_write_text(wl_json, json.dumps(wl, ensure_ascii=False, indent=2))

    dll_search = ROOT / "native" / "build" / "compact_search.dll"
    dll_kernel = ROOT / "native" / "build" / "co_unfold_kernel.dll"
    n_pass = sum(1 for a in audits if a["invariant_4p_all_passed"])
    manifest = {
        "experiment_id": EXPERIMENT_ID,
        "phase": "opt_full_42",
        "started_utc": started_utc,
        "finished_utc": datetime.now(timezone.utc).isoformat(),
        "total_elapsed_seconds": time.perf_counter() - t0,
        "source_benchmark": bench_prov,
        "inputs_sha256": inputs_sha,
        "dll_sha256": {
            "compact_search.dll": _sha256_file(dll_search) if dll_search.is_file() else None,
            "co_unfold_kernel.dll": _sha256_file(dll_kernel) if dll_kernel.is_file() else None,
        },
        **_git_info(),
        "environment": {
            "python_executable": sys.executable,
            "python": platform.python_version(),
            "platform": platform.platform(),
            "cpu_count": os.cpu_count(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "shapely": shapely.__version__,
            "geos": shapely.geos_version_string,
            "thread_limits": THREAD_LIMITS,
            "max_workers": 1,
        },
        "command": sys.argv,
        "parameters": {
            "budget": int(args.budget),
            "seed": int(args.seed),
            "alpha": DEFAULT_ALPHA,
            "gamma_base": DEFAULT_GAMMA,
            "lambda_x": DEFAULT_LAMBDA_X,
            "mu": DEFAULT_MU,
            "p_def": DEFAULT_P_DEF,
            "configs": OPT_CONFIG_SPECS,
            "wf_profiles": [list(x) for x in WF_PROFILES],
            "total_planned_runs": 42,
        },
        "outputs": {
            "opt_full_results.csv": {"rows": len(rows), "sha256": _sha256_file(csv_path)},
            "opt_all8_merged_summary.csv": {"rows": len(summary_rows), "sha256": _sha256_file(summary_csv)},
            "opt_all8_winloss.json": {"sha256": _sha256_file(wl_json)},
        },
        "audit_summary": {
            "total_checked": len(audits),
            "total_passed": n_pass,
            "total_failed": len(audits) - n_pass,
            "max_decomp_error_5term": max_decomp_err,
            "max_kkt_u": max_kkt_u,
            "max_kkt_dh": max_kkt_dh,
        },
    }
    _atomic_write_text(out_dir / "manifest.json", json.dumps(manifest, ensure_ascii=False, indent=2))
    _atomic_write_text(
        out_dir / "audit.json",
        json.dumps(
            {
                "experiment_id": EXPERIMENT_ID,
                "phase": "opt_full_42",
                "total_checked": len(audits),
                "total_passed": n_pass,
                "total_failed": len(audits) - n_pass,
                "max_decomp_error_5term": max_decomp_err,
                "max_kkt_u": max_kkt_u,
                "max_kkt_dh": max_kkt_dh,
                "records": audits,
            },
            ensure_ascii=False,
            indent=2,
        ),
    )
    print(
        f"[opt_full] COMPLETE rows={len(rows)} passed={n_pass}/{len(audits)} "
        f"max_decomp_err={max_decomp_err:.3e} max_kkt_u={max_kkt_u:.3e} "
        f"elapsed={manifest['total_elapsed_seconds']:.1f}s",
        flush=True,
    )
    return 0 if n_pass == len(audits) and max_decomp_err <= 1e-9 else 1


if __name__ == "__main__":
    raise SystemExit(main())
