#!/usr/bin/env python3
"""Definitive single-commit fixed-height benchmark runner: visnotes_fixed_height_final_01.

Modes:
  --mode pre_gate : 3-min pre-gate comparing two-elevation x {heuristic, warm 5%} T0
                    via compact_search_v5 on the 4 T0>=10 datasets + dblp_tvcg/fixedxy
                    P(z) non-increase guard check. Picks winning T0 mode honestly.
  --mode final    : Full single-commit (git_dirty == false) benchmark under one DLL set:
                      1) Stage 1 + Stage 2 joint layout: 8 datasets x 36 seeds
                         (greedy_firstfit n=1, blind_goldilocks_2d 36,
                          proposed_fixedxy 36, proposed_anchored_025 36, proposed_free 36)
                         using skip_final_eval=True + fast crossing_table_fn,
                         evaluated post-hoc and after two-elevation fixed-K SA
                         (compact_search_v5, 8,000 iters, winning T0) at common H_ref
                         with wf_best (0.25, 2.0, 0.45) and full-width 0.20H band.
                      2) Zero-threshold (K, X_2D) Pareto selection rule -> Mode-Selected (Ours).
                      3) Re-score 21 ablation + 18 tau-sweep layouts from goldilocks_bench_01
                         at H_ref + wf_best (and uniform), saving layer_heights.
                      4) Sync Tab. 2 fixed-coordinate 10 datasets with provenance and
                         compact_search_v5 eval parity checks (zero B_phys/B_int/ink_ratio).
                      5) Export clean representative layout JSONs (with layer_heights)
                         for publication plotting without Shapely recomputation.

All primary evaluation CSVs strictly exclude B_phys, B_int, B_unit_h, ink_ratio_35,
and pillar_ink_length_35.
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
from contextlib import contextmanager
import csv
import ctypes
from datetime import datetime, timezone
import gc
from hashlib import sha256
import json
import math
from pathlib import Path
import platform
import subprocess
import sys
import time
from typing import Any, Iterator, Sequence

import numpy as np
import scipy
import shapely

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_fixed_height_final_01 import fast_eval as fe
from experiments.visnotes_fixed_height_final_01.compact_search_v5_bridge import (
    CompactSearchV5,
    DEFAULT_SEARCH_LIBRARY,
)
from experiments.visnotes_fixed_height_gap_01.fixed_height_core import (
    BENCH_DIR,
    DEFAULT_ALPHA_MAX,
    DEFAULT_ALPHA_MIN,
    audit_invariant_4_prime,
)
from experiments.visnotes_fixed_height_gap_03.run_opt_sa import (
    DEFAULT_ALPHA,
    DEFAULT_BUDGET,
    DEFAULT_GAMMA,
    DEFAULT_LAMBDA_X,
    DEFAULT_MU,
    DEFAULT_P_DEF,
    DEFAULT_REG,
    REBAL_MOVE_WEIGHTS,
    REBAL_P_DEF,
    RecalibratedObjective,
    merge_crossing_tables,
    solve_recal_fixed_k_sa,
)
from experiments.visnotes_goldilocks_bench_01.run_benchmark import (
    ABLATION_VARIANTS,
    DATASET_BY_KEY,
    DATASET_SPECS,
    DEFAULT_ABLATION_DATASETS,
    DEFAULT_PARETO_DATASETS,
    PARETO_POINTS,
    _make_initial_nodes_list,
    run_greedy_firstfit,
)
from experiments.visnotes_goldilocks_co_layout import (
    GoldilocksCoLayoutConfig,
    solve_blind_goldilocks_2d,
    solve_goldilocks_co_layout,
)
from experiments.visnotes_readability_metrics import (
    DEFAULT_W_VIS,
    inject_crossing_table_into_objective,
    normalize_to_unit_canvas,
)
from experiments.visnotes_visibility import extract_layers, extract_overlaps_independent
from native.co_unfold_kernel import DEFAULT_LIBRARY as DEFAULT_KERNEL_LIBRARY
from solve_layers_compact import Config, extract_overlaps_strtree
from solve_layers_tree import prepare_problem

EXPERIMENT_ID = "visnotes_fixed_height_final_01"
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / EXPERIMENT_ID
OWN_OUTPUT_PREFIX = f"results/experiments/{EXPERIMENT_ID}"
CANOPY_BENCH_DIR = ROOT / "results" / "experiments" / "visnotes_canopy_bench_01"
SCALE1K_BENCH_DIR = ROOT / "results" / "experiments" / "visnotes_scale_1k_bench_01"

WF_BEST_CFG: tuple[float, float, float] = (0.25, 2.0, DEFAULT_ALPHA_MIN)  # (0.25, 2.0, 0.45)
TWO_ELEV_LAMBDA_C = 4.0
TWO_ELEV_ETA = 1.0
SA_SEED_OFFSET = 0

PROPOSED_METHODS: tuple[str, ...] = (
    "blind_goldilocks_2d",
    "proposed_fixedxy",
    "proposed_anchored_025",
    "proposed_free",
)
ALL_METHODS: tuple[str, ...] = ("greedy_firstfit",) + PROPOSED_METHODS

PRE_GATE_T0_GE10_CASES: tuple[tuple[str, str], ...] = (
    ("marseille_fixed", "proposed_free"),
    ("dblp_tpami_2020", "proposed_free"),
    ("vispubdata_2010_2021_lcc", "proposed_free"),
    ("dblp_tvcg_2013_2020", "proposed_free"),
)
PRE_GATE_GUARD_CASES: tuple[tuple[str, str], ...] = (
    ("dblp_tvcg", "proposed_fixedxy"),
)
PRE_GATE_T0_MODES: tuple[tuple[str, str, float], ...] = (
    ("heuristic", "heuristic", 0.20),
    ("warm_5pct", "adaptive_rw", 0.05),
)

REP_EXPORT_DATASETS: tuple[str, ...] = (
    "dblp_tpami_2020",
    "vispubdata_2010_2021_lcc",
    "dblp_tvcg_2013_2020",
    "marseille_fixed",
    "dblp_tvcg",
    "dblp_tpami",
    "dblp_tor_2020",
    "dblp_thms_2023",
)

MEDIUM_TAB2_ORDER: tuple[str, ...] = (
    "dblp_tpami",
    "dblp_tor_2020",
    "dblp_tvcg",
    "marseille_fixed",
    "dblp_thms_2023",
    "dblp_tpami_2020",
)
LARGE_TAB2_ORDER: tuple[str, ...] = (
    "vispubdata_2010_2021_lcc",
    "cornell_contact_high_school_top1050",
    "dblp_tvcg_2013_2020",
    "cornell_email_enron_full",
)

FORBIDDEN_PRIMARY_TOKENS: tuple[str, ...] = (
    "b_phys",
    "ink_ratio",
    "b_int",
    "b_unit",
    "pillar_ink",
)

ES_CONTINUOUS = 0x80000000
ES_SYSTEM_REQUIRED = 0x00000001


class _MemoryStatusEx(ctypes.Structure):
    _fields_ = [
        ("dwLength", ctypes.c_ulong),
        ("dwMemoryLoad", ctypes.c_ulong),
        ("ullTotalPhys", ctypes.c_ulonglong),
        ("ullAvailPhys", ctypes.c_ulonglong),
        ("ullTotalPageFile", ctypes.c_ulonglong),
        ("ullAvailPageFile", ctypes.c_ulonglong),
        ("ullTotalVirtual", ctypes.c_ulonglong),
        ("ullAvailVirtual", ctypes.c_ulonglong),
        ("sullAvailExtendedVirtual", ctypes.c_ulonglong),
    ]


def memory_snapshot() -> dict[str, Any]:
    if sys.platform != "win32":
        return {"platform": sys.platform}
    try:
        st = _MemoryStatusEx()
        st.dwLength = ctypes.sizeof(_MemoryStatusEx)
        ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(st))
        return {
            "total_gib": round(st.ullTotalPhys / (1024 ** 3), 3),
            "avail_gib": round(st.ullAvailPhys / (1024 ** 3), 3),
            "load_pct": int(st.dwMemoryLoad),
        }
    except Exception:
        return {}


@contextmanager
def prevent_windows_sleep() -> Iterator[None]:
    """Prevent Windows idle sleep during long single-process benchmark execution."""
    active = False
    if sys.platform == "win32":
        try:
            res = ctypes.windll.kernel32.SetThreadExecutionState(ES_CONTINUOUS | ES_SYSTEM_REQUIRED)
            active = bool(res)
        except Exception:
            active = False
    try:
        yield
    finally:
        if active:
            try:
                ctypes.windll.kernel32.SetThreadExecutionState(ES_CONTINUOUS)
            except Exception:
                pass


def _sha256_file(path: Path) -> str:
    h = sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _rel_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT)).replace("\\", "/")
    except ValueError:
        return str(path.resolve()).replace("\\", "/")


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(path)


def _atomic_write_json(path: Path, payload: Any, *, indent: int | None = 2) -> None:
    _atomic_write_text(path, json.dumps(payload, ensure_ascii=False, indent=indent))


def _atomic_write_csv(path: Path, columns: Sequence[str], rows: Sequence[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(columns), extrasaction="ignore")
        writer.writeheader()
        for r in rows:
            writer.writerow(r)
    tmp.replace(path)


def _load_csv_rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def _union_columns(rows: Sequence[dict[str, Any]]) -> list[str]:
    cols: list[str] = []
    seen: set[str] = set()
    for r in rows:
        for k in r.keys():
            if k not in seen:
                seen.add(k)
                cols.append(k)
    return cols


def _assert_no_forbidden_cols(columns: Sequence[str], label: str, *, allow_b_int: bool = False) -> None:
    toks = tuple(t for t in FORBIDDEN_PRIMARY_TOKENS if not (allow_b_int and t == "b_int"))
    bad = [c for c in columns if any(t in c.lower() for t in toks)]
    if bad:
        raise RuntimeError(f"Forbidden column(s) detected in {label}: {bad}")


def _git_info() -> dict[str, Any]:
    commit = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=str(ROOT), text=True, stderr=subprocess.DEVNULL
    ).strip()
    branch = subprocess.check_output(
        ["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=str(ROOT), text=True, stderr=subprocess.DEVNULL
    ).strip()
    raw_lines = [
        ln for ln in subprocess.check_output(
            ["git", "status", "--short"], cwd=str(ROOT), text=True, stderr=subprocess.DEVNULL
        ).splitlines()
        if ln.strip()
    ]
    own_untracked: list[str] = []
    dirty_lines: list[str] = []
    norm_prefix = OWN_OUTPUT_PREFIX.replace("\\", "/")
    for ln in raw_lines:
        path_part = ln[3:].strip().replace("\\", "/")
        if ln.startswith("?? ") and (path_part == norm_prefix or path_part.startswith(norm_prefix + "/")):
            own_untracked.append(ln)
        else:
            dirty_lines.append(ln)
    return {
        "git_branch": branch,
        "git_commit": commit,
        "git_dirty": bool(dirty_lines),
        "git_dirty_files": dirty_lines,
        "own_output_untracked_ignored": own_untracked,
    }


def _fast_crossing_table_for_stage1(
    data: dict[str, Any],
    cap: int,
    delta_vis: float,
    *,
    w_vis: int = DEFAULT_W_VIS,
    azimuths: Sequence[float] | None = None,
    elevation: float = 35.0,
    normalize_canvas: str = "auto",
    **kwargs: Any,
) -> dict[str, Any]:
    """Full-cap fast crossing table hook compatible with NativeSearchV4 inside Stage 1."""
    call_kwargs: dict[str, Any] = {
        "w_vis": w_vis,
        "elevation": elevation,
        "normalize_canvas": normalize_canvas,
        "truncate_to_window": False,
    }
    if azimuths is not None:
        call_kwargs["azimuths"] = azimuths
    return fe.compute_window_crossing_table_fast(data, cap, delta_vis, **call_kwargs)


def _compute_xy_disp_and_coverage(unit_data: dict[str, Any], layout: dict[str, Any]) -> dict[str, float]:
    """Lightweight unit-canvas vertex displacement and 2D coverage statistics."""
    init_xy = np.array([[float(n["x"]), float(n["y"])] for n in unit_data["nodes"]], dtype=np.float64)
    out_map = {n["id"]: (float(n["x"]), float(n["y"])) for n in layout["nodes"]}
    out_xy = np.array([out_map[n["id"]] for n in unit_data["nodes"]], dtype=np.float64)
    d = np.linalg.norm(out_xy - init_xy, axis=1)
    max_disp = float(d.max()) if len(d) else 0.0
    rms_disp = float(math.sqrt(float(np.mean(d * d)))) if len(d) else 0.0
    return {"max_disp": max_disp, "rms_disp": rms_disp}


def _dataset_input_info(ds_key: str) -> dict[str, Any]:
    spec = DATASET_BY_KEY[ds_key]
    actual_sha = _sha256_file(spec.path)
    if actual_sha != spec.expected_sha256:
        raise RuntimeError(f"Input SHA-256 mismatch for {ds_key}: {actual_sha} != {spec.expected_sha256}")
    raw_data = json.loads(spec.path.read_text(encoding="utf-8-sig"))
    unit_data = normalize_to_unit_canvas(raw_data, margin=0.0)
    # Dataset-fixed k_ref and delta_ref from goldilocks_bench_01 manifest
    bench_manifest = json.loads((BENCH_DIR / "manifest.json").read_text(encoding="utf-8-sig"))
    ds_meta = bench_manifest["datasets"][ds_key]
    k_ref = int(ds_meta["k_ref"])
    refs = fe.compute_height_references(k_ref, {"greedy_firstfit": k_ref})
    return {
        "spec": spec,
        "raw_data": raw_data,
        "unit_data": unit_data,
        "input_sha256": actual_sha,
        "k_ref": k_ref,
        "delta_ref": float(refs["delta_ref"]),
        "h_ref": float(refs["H_ref"]),
        "overlaps": extract_overlaps_strtree(unit_data),
        "display_name": ds_meta["display_name"],
        "tier": ds_meta["tier"],
        "vertex_count": int(ds_meta["vertex_count"]),
        "hyperedge_count": int(ds_meta["hyperedge_count"]),
    }


def _build_two_elevation_objective(
    src_data: dict[str, Any],
    *,
    fixed_k: int,
    delta_eff: float,
    s_factor: float,
    seed: int = 0,
    budget: int = DEFAULT_BUDGET,
    search_lib_path: Path | None = None,
) -> tuple[RecalibratedObjective, dict[str, Any]]:
    """Build two-elevation (0.5*Omega_35 + 0.5*Omega_18, eta=1.0, lambda_c=4.0, gamma=0.25*s) objective."""
    pre_ov = extract_overlaps_strtree(src_data)
    problem = prepare_problem(src_data, reg=DEFAULT_REG, overlaps=pre_ov)
    xt_35 = fe.compute_window_crossing_table_fast(
        src_data, fixed_k, delta_eff, w_vis=DEFAULT_W_VIS, elevation=35.0,
        normalize_canvas="never", truncate_to_window=False,
    )
    xt_18 = fe.compute_window_crossing_table_fast(
        src_data, fixed_k, delta_eff, w_vis=DEFAULT_W_VIS, elevation=18.0,
        normalize_canvas="never", truncate_to_window=False,
    )
    xt_two = merge_crossing_tables(xt_35, xt_18)
    gamma_eff = float(DEFAULT_GAMMA * s_factor)
    cw = 0.5 * TWO_ELEV_LAMBDA_C
    cfg = Config(
        method="anneal",
        objective="hybrid",
        alpha=DEFAULT_ALPHA,
        gamma=gamma_eff,
        seed=int(seed),
        reg=DEFAULT_REG,
        max_iterations=int(budget),
        layer_cap=int(fixed_k),
        optimize_free_edges=None,
        penetration_mode="inclusive",
        proj_weight=0.0,
        proj_mode="4dir",
        canopy_weight=cw,
        canopy_mu=DEFAULT_MU,
        canopy_eta=TWO_ELEV_ETA,
        z_step_ratio=float(delta_eff),
        guided_prob=REBAL_P_DEF,
        z_align=False,
    )
    obj = RecalibratedObjective(
        problem,
        cfg,
        pillar_scale=float(s_factor),
        proj_cap=int(fixed_k),
        canopy_cap=int(fixed_k),
        native_library=search_lib_path,
        secondary_elevation=18.0,
        secondary_canopy_weight=cw,
    )
    inject_crossing_table_into_objective(obj, xt_two, 0.5 * DEFAULT_LAMBDA_X)
    return obj, {"xt_35": xt_35, "xt_18": xt_18, "xt_two": xt_two, "gamma_eff": gamma_eff, "cw": cw}


def _run_two_elev_sa_v5_with_fallback(
    obj: RecalibratedObjective,
    z_init: np.ndarray,
    *,
    budget: int,
    seed: int,
    temp_mode: str,
    target_acc: float,
    search_lib_path: Path,
    check_python_parity: bool = True,
) -> tuple[np.ndarray, dict[str, Any], dict[str, Any], dict[str, Any]]:
    """Run compact_search_v5 SA with exact parity guard and clean Python fallback."""
    d_init_py = obj.decompose(z_init)
    try:
        runner = CompactSearchV5(obj, library_path=search_lib_path)
        t_init_v5 = runner.eval_terms(z_init, cap=int(z_init.max()) + 1)
        init_diff = abs(float(t_init_v5["total"]) - float(d_init_py["exact_value"]))
        init_rel = init_diff / max(1.0, abs(float(d_init_py["exact_value"])))
        if init_rel > 1e-12 and init_diff > 1e-9:
            raise RuntimeError(f"v5 init parity exceeded tol: abs={init_diff:.3e} rel={init_rel:.3e}")

        z_reopt, stats = runner.run(
            z_init,
            cap=int(z_init.max()) + 1,
            budget=int(budget),
            seed=int(seed),
            strict_fixed_k=True,
            move_weights=REBAL_MOVE_WEIGHTS,
            p_def=REBAL_P_DEF,
            temp_mode=temp_mode,
            target_acc=float(target_acc),
            sample_every=500,
        )
        d_reopt_py = obj.decompose(z_reopt) if check_python_parity else None
        if d_reopt_py is not None:
            re_diff = abs(float(stats["best_terms"]["total"]) - float(d_reopt_py["exact_value"]))
            re_rel = re_diff / max(1.0, abs(float(d_reopt_py["exact_value"])))
            if re_rel > 1e-12 and re_diff > 1e-9:
                raise RuntimeError(f"v5 reopt parity exceeded tol: abs={re_diff:.3e} rel={re_rel:.3e}")
            stats["v5_vs_py_init_rel_err"] = float(init_rel)
            stats["v5_vs_py_reopt_rel_err"] = float(re_rel)
            d_reopt = d_reopt_py
        else:
            stats["v5_vs_py_init_rel_err"] = float(init_rel)
            stats["v5_vs_py_reopt_rel_err"] = 0.0
            d_reopt = {
                "exact_value": float(stats["best_terms"]["total"]),
                "decomp_error": 0.0,
                **stats["best_terms"],
            }
        # Strict feasibility guard
        k_cap = int(z_init.max()) + 1
        cnts = np.bincount(z_reopt, minlength=k_cap)
        if int(cnts.min()) < 1:
            raise RuntimeError(f"v5 created empty layer(s) under strict_fixed_k K={k_cap}")
        edges = obj.problem.edges
        if len(edges) and np.any(z_reopt[edges[:, 0]] == z_reopt[edges[:, 1]]):
            raise RuntimeError("v5 violated overlap separation")
        stats["sa_backend"] = "cpp_v5"
        return z_reopt, stats, d_init_py, d_reopt
    except Exception as exc:
        print(f"  [WARN] compact_search_v5 fallback to Python SA: {exc}", flush=True)
        # Mutate config copy for Python fallback with matching rebalanced move weights
        old_mw = obj.config.move_weights
        old_p = obj.config.guided_prob
        try:
            obj.config.move_weights = REBAL_MOVE_WEIGHTS
            obj.config.guided_prob = REBAL_P_DEF
            z_reopt, stats = solve_recal_fixed_k_sa(
                obj, z_init, budget=int(budget), seed=int(seed),
                temp_mode=temp_mode, target_acc=float(target_acc), sample_every=500,
            )
        finally:
            obj.config.move_weights = old_mw
            obj.config.guided_prob = old_p
        d_reopt = obj.decompose(z_reopt)
        stats["sa_backend"] = "python_fallback"
        stats["fallback_reason"] = str(exc)
        stats["v5_vs_py_init_rel_err"] = 0.0
        stats["v5_vs_py_reopt_rel_err"] = 0.0
        return z_reopt, stats, d_init_py, d_reopt


def _eval_with_wf(
    data: dict[str, Any],
    layers: np.ndarray,
    *,
    delta_ref: float,
    h_ref: float,
    s_factor: float,
    delta_eff: float,
    exp_h_phys: float,
    fixed_k: int,
    height_mode: str,
    spacing_kind: str,
    wf_cfg: tuple[float, float, float] | None,
    shared_xy_cache: fe.SharedXYContextCache,
    vis_cache: fe.Vis35Cache,
    layout_key: str,
    include_secondary_elev: bool = True,
    include_band_metrics: bool = True,
    include_crossings: bool = True,
) -> tuple[dict[str, Any], dict[str, Any] | None, dict[str, Any], list[float], dict[str, Any]]:
    ctx = fe.build_layout_context_fast(
        data, layers, delta_ref=delta_ref, layout_key=layout_key,
        shared_xy_cache=shared_xy_cache,
        include_secondary_elev=include_secondary_elev,
        include_secondary_rings=False,
    )
    if wf_cfg is None:
        heights = (np.arange(fixed_k, dtype=np.float64) * s_factor).tolist()
        wf = None
        alpha_min_aud = DEFAULT_ALPHA_MIN
    else:
        bp, br, umin = wf_cfg
        cong = fe.compute_congestion_at_delta_eff_fast(
            data, layers, delta_eff=delta_eff, num_layers=fixed_k, ctx=ctx, w_vis=DEFAULT_W_VIS,
        )
        wf = fe.solve_normalized_wf_custom(
            cong["congestion"], cong["pillars"], s_factor=s_factor,
            alpha_min=umin, alpha_max=DEFAULT_ALPHA_MAX,
            beta_pil=bp, beta_reg=br, strict_kkt=True,
        )
        heights = [float(v) for v in wf["layer_heights"]]
        alpha_min_aud = umin

    met = fe.evaluate_gap_layout_metrics_fast(
        data, layers, heights, delta_ref=delta_ref, h_ref=h_ref,
        ctx=ctx, shared_xy_cache=shared_xy_cache, vis35_cache=vis_cache,
        layout_key=layout_key,
        include_secondary_elev=include_secondary_elev,
        include_band_metrics=include_band_metrics,
        include_5dv_band=False,
        include_crossings=include_crossings,
        full_width_band=True,
        w_vis=DEFAULT_W_VIS,
    )
    inv = audit_invariant_4_prime(
        height_mode=height_mode,
        layers=layers,
        layer_heights=heights,
        delta_ref=delta_ref,
        expected_total_height_phys=exp_h_phys,
        s_factor=s_factor,
        overlap_violation_count=int(met["overlap_violation_count"]),
        penetration_inclusive=int(met["penetration_inclusive"]),
        reference_penetration_inclusive=int(ctx["pen_info"]["inclusive"]),
        b_int=float(met["b_int"]),
        b_unit_h=float(met["b_unit_h"]),
        b_phys=float(met["b_phys"]),
        wf_result=wf,
        alpha_min=alpha_min_aud,
        alpha_max=DEFAULT_ALPHA_MAX,
        kkt_tol=1e-12,
    )
    return met, wf, inv, heights, ctx


def _extract_primary_met_fields(met: dict[str, Any], wf: dict[str, Any] | None, inv: dict[str, Any], prefix: str) -> dict[str, Any]:
    p = f"{prefix}_" if prefix else ""
    out: dict[str, Any] = {
        f"{p}mvar_35": float(met["mvar_35"]),
        f"{p}mvar_worst_35": float(met["mvar_worst_35"]),
        f"{p}mvar_aw_35": float(met["mvar_aw_35"]),
        f"{p}cvr80_35": float(met["cvr80_35"]),
        f"{p}sop50_35": int(met["sop50_35"]),
        f"{p}sop50_ratio_35": float(met["sop50_ratio_35"]),
        f"{p}mvar_18": "" if met.get("mvar_18") is None else float(met["mvar_18"]),
        f"{p}cvr80_18": "" if met.get("cvr80_18") is None else float(met["cvr80_18"]),
        f"{p}sop50_18": "" if met.get("sop50_18") is None else int(met["sop50_18"]),
        f"{p}mvar_band_020h_mean": "" if met.get("mvar_band_020h_mean") is None else float(met["mvar_band_020h_mean"]),
        f"{p}mvar_band_020h_weighted": "" if met.get("mvar_band_020h_weighted") is None else float(met["mvar_band_020h_weighted"]),
        f"{p}mvar_band_020h_densest": "" if met.get("mvar_band_020h_densest") is None else float(met["mvar_band_020h_densest"]),
        f"{p}mvar_band_020h_min": "" if met.get("mvar_band_020h_min") is None else float(met["mvar_band_020h_min"]),
        f"{p}mvar_band_020h_windows": "" if met.get("mvar_band_020h_windows") is None else int(met["mvar_band_020h_windows"]),
        f"{p}mvar_band_020h_truncated_skipped": "" if met.get("mvar_band_020h_truncated_skipped") is None else int(met["mvar_band_020h_truncated_skipped"]),
        f"{p}x25d": "" if met.get("x25d") is None else float(met["x25d"]),
        f"{p}x25d_w5": "" if met.get("x25d_w5") is None else float(met["x25d_w5"]),
        f"{p}x25d_band_020h": "" if met.get("x25d_band_020h") is None else float(met["x25d_band_020h"]),
        f"{p}penetration_inclusive": int(met["penetration_inclusive"]),
        f"{p}overlap_violations": int(met["overlap_violation_count"]),
        f"{p}height_order_violations": int(met["height_order_violation_count"]),
        f"{p}gap_ratio_max_min": 1.0 if wf is None else float(wf["gap_ratio_max_min"]),
        f"{p}u_min_obs": 1.0 if wf is None else float(wf["u_min"]),
        f"{p}u_max_obs": 1.0 if wf is None else float(wf["u_max"]),
        f"{p}at_lo_count": 0 if wf is None else int(wf["at_lo_count"]),
        f"{p}at_hi_count": 0 if wf is None else int(wf["at_hi_count"]),
        f"{p}kkt_u_max": 0.0 if wf is None else float(wf["kkt_u"]["max_residual"]),
        f"{p}kkt_dh_max": 0.0 if wf is None else float(wf["kkt_dh"]["max_residual"]),
        f"{p}invariant_4p_passed": bool(inv["passed"]),
    }
    return out


def _export_layout_json(
    base_data: dict[str, Any],
    layers: np.ndarray,
    heights: Sequence[float],
    out_path: Path,
    *,
    meta: dict[str, Any],
    delta_ref: float,
    k_ref: int,
    h_ref: float,
    s_factor: float,
    delta_eff: float,
    mode_tag: str,
    wf_result: dict[str, Any] | None = None,
) -> None:
    payload = {
        "nodes": base_data["nodes"],
        "initial_nodes": base_data.get("initial_nodes", _make_initial_nodes_list(base_data)),
        "hyperedges": [
            {**he, "layer": int(layers[i])}
            for i, he in enumerate(base_data["hyperedges"])
        ],
        "layer_heights": [float(v) for v in heights],
        "z_spacing": fe.serialize_layer_heights(
            heights,
            z_spacing=wf_result,
            k_count=len(heights),
            delta_ref=delta_ref,
            h_ref=h_ref,
            s_factor=s_factor,
        ),
        "fixed_height_meta": {
            "mode": mode_tag,
            "k_ref": int(k_ref),
            "delta_ref": float(delta_ref),
            "h_ref": float(h_ref),
            "s_factor": float(s_factor),
            "delta_eff": float(delta_eff),
            **meta,
        },
    }
    _atomic_write_json(out_path, payload, indent=None)


# ===========================================================================
# Mode 1: 3-minute Pre-Gate
# ===========================================================================

def run_pre_gate(out_dir: Path, *, budget: int = DEFAULT_BUDGET, seed: int = 0) -> int:
    t0 = time.perf_counter()
    pg_dir = out_dir / "pre_gate"
    pg_dir.mkdir(parents=True, exist_ok=True)
    search_lib = DEFAULT_SEARCH_LIBRARY.resolve(strict=True)
    kernel_lib = DEFAULT_KERNEL_LIBRARY.resolve(strict=True)
    search_sha = _sha256_file(search_lib)
    kernel_sha = _sha256_file(kernel_lib)

    print(f"[pre_gate] start (compact_search={search_sha[:12]}, budget={budget})", flush=True)
    rows: list[dict[str, Any]] = []
    diag_rows: list[dict[str, Any]] = []
    cases = list(PRE_GATE_T0_GE10_CASES) + list(PRE_GATE_GUARD_CASES)

    for ds_key, method in cases:
        is_guard = (ds_key, method) in PRE_GATE_GUARD_CASES
        src_path = BENCH_DIR / "layouts" / ds_key / f"{method}_seed0.json"
        if not src_path.is_file():
            raise FileNotFoundError(f"Missing pre-gate layout: {src_path}")
        ds_info = _dataset_input_info(ds_key)
        src_data = json.loads(src_path.read_text(encoding="utf-8-sig"))
        z_init = extract_layers(src_data)
        fixed_k = int(z_init.max()) + 1
        sc = fe.compute_s_factor(fixed_k, ds_info["h_ref"], ds_info["delta_ref"])
        s_val = float(sc["s_factor"])
        d_eff = float(sc["delta_eff"])
        exp_h = float(sc["expected_total_height_phys"])

        shared_xy = fe.SharedXYContextCache(max_entries=2)
        vis_cache = fe.Vis35Cache(max_band_entries=1, max_scalar_entries=16)

        met_p, wf_p, inv_p, h_p, _ = _eval_with_wf(
            src_data, z_init, delta_ref=ds_info["delta_ref"], h_ref=ds_info["h_ref"],
            s_factor=s_val, delta_eff=d_eff, exp_h_phys=exp_h, fixed_k=fixed_k,
            height_mode="pre_gate_posthoc_wf_best", spacing_kind="wf_best", wf_cfg=WF_BEST_CFG,
            shared_xy_cache=shared_xy, vis_cache=vis_cache, layout_key=f"{ds_key}/{method}/init",
        )
        obj, prep_meta = _build_two_elevation_objective(
            src_data, fixed_k=fixed_k, delta_eff=d_eff, s_factor=s_val,
            seed=seed, budget=budget, search_lib_path=search_lib,
        )

        for mode_label, temp_mode, target_acc in PRE_GATE_T0_MODES:
            z_reopt, sa_stats, d_init, d_reopt = _run_two_elev_sa_v5_with_fallback(
                obj, z_init, budget=budget, seed=seed,
                temp_mode=temp_mode, target_acc=target_acc,
                search_lib_path=search_lib, check_python_parity=True,
            )
            met_r, wf_r, inv_r, h_r, _ = _eval_with_wf(
                src_data, z_reopt, delta_ref=ds_info["delta_ref"], h_ref=ds_info["h_ref"],
                s_factor=s_val, delta_eff=d_eff, exp_h_phys=exp_h, fixed_k=fixed_k,
                height_mode=f"pre_gate_{mode_label}_wf_best", spacing_kind="wf_best", wf_cfg=WF_BEST_CFG,
                shared_xy_cache=shared_xy, vis_cache=vis_cache, layout_key=f"{ds_key}/{method}/{mode_label}",
            )
            d_m35 = float(met_r["mvar_35"]) - float(met_p["mvar_35"])
            d_m18 = float(met_r["mvar_18"]) - float(met_p["mvar_18"])
            d_pz = int(met_r["penetration_inclusive"]) - int(met_p["penetration_inclusive"])
            row = {
                "role": "pz_guard" if is_guard else "t0_ge10",
                "dataset": ds_key,
                "method": method,
                "t0_mode": mode_label,
                "temp_mode": temp_mode,
                "target_acc": target_acc,
                "sa_backend": sa_stats["sa_backend"],
                "fixed_k": fixed_k,
                "s_factor": s_val,
                "delta_ref": ds_info["delta_ref"],
                "h_ref": ds_info["h_ref"],
                "start_t0": float(sa_stats["start_temperature"]),
                "imp_0_4k": int(sa_stats["imp_0_4k"]),
                "imp_total": int(sa_stats["imp_total"]),
                "last_imp": int(sa_stats["last_imp"]),
                "empty_layer_rejects": int(sa_stats["empty_layer_rejects"]),
                "js_init": float(d_init["exact_value"]),
                "js_reopt": float(d_reopt["exact_value"]),
                "delta_js": float(d_reopt["exact_value"] - d_init["exact_value"]),
                "v5_init_rel_err": float(sa_stats.get("v5_vs_py_init_rel_err", 0.0)),
                "v5_reopt_rel_err": float(sa_stats.get("v5_vs_py_reopt_rel_err", 0.0)),
                "post_mvar_35": float(met_p["mvar_35"]),
                "reopt_mvar_35": float(met_r["mvar_35"]),
                "delta_mvar_35": d_m35,
                "post_mvar_18": float(met_p["mvar_18"]),
                "reopt_mvar_18": float(met_r["mvar_18"]),
                "delta_mvar_18": d_m18,
                "post_x25d": float(met_p["x25d"]),
                "reopt_x25d": float(met_r["x25d"]),
                "post_mvar_020h_min": float(met_p["mvar_band_020h_min"]),
                "reopt_mvar_020h_min": float(met_r["mvar_band_020h_min"]),
                "post_pz": int(met_p["penetration_inclusive"]),
                "reopt_pz": int(met_r["penetration_inclusive"]),
                "delta_pz": d_pz,
                "pz_regressed": bool(d_pz > 0),
                "kkt_u_max": float(wf_r["kkt_u"]["max_residual"]),
                "invariant_4p_passed": bool(inv_r["passed"]),
                "sa_seconds": float(sa_stats["sa_seconds"]),
                "layer_heights_json": json.dumps(h_r),
            }
            rows.append(row)
            diag_rows.append({
                "dataset": ds_key, "method": method, "t0_mode": mode_label,
                "raw_b_int_init": float(d_init["raw_b_int"]),
                "raw_b_int_reopt": float(d_reopt["raw_b_int"]),
                "t_pillar_delta": float(d_reopt["t_pillar"] - d_init["t_pillar"]),
                "t_quad_delta": float(d_reopt["t_quad"] - d_init["t_quad"]),
                "t_pen_delta": float(d_reopt["t_pen"] - d_init["t_pen"]),
                "t_canopy_delta": float(d_reopt["t_canopy"] - d_init["t_canopy"]),
                "t_xing_delta": float(d_reopt["t_xing"] - d_init["t_xing"]),
            })
            print(
                f"  [pre_gate] {ds_key}/{method}/{mode_label}: T0={row['start_t0']:.2f} "
                f"dJs={row['delta_js']:+.2f} dM35={d_m35:+.4f} M35={row['reopt_mvar_35']:.4f} "
                f"dM18={d_m18:+.4f} dP={d_pz:+d} sa={row['sa_seconds']:.2f}s inv4={row['invariant_4p_passed']} "
                f"backend={row['sa_backend']}",
                flush=True,
            )

        del obj, prep_meta, shared_xy, vis_cache
        gc.collect()

    cols = _union_columns(rows)
    _assert_no_forbidden_cols(cols, "pre_gate_results.csv")
    _atomic_write_csv(pg_dir / "pre_gate_results.csv", cols, rows)
    _atomic_write_csv(pg_dir / "pre_gate_opt_diag_only.csv", _union_columns(diag_rows), diag_rows)

    # Honest selection rule: if warm_5pct drops MVAR@35° below heuristic on ANY of the 4 T0>=10 datasets -> heuristic!
    by_key = {(r["dataset"], r["method"], r["t0_mode"]): r for r in rows}
    warm_drops: list[dict[str, Any]] = []
    comparisons: list[dict[str, Any]] = []
    for ds_key, method in PRE_GATE_T0_GE10_CASES:
        rh = by_key[(ds_key, method, "heuristic")]
        rw = by_key[(ds_key, method, "warm_5pct")]
        diff = float(rw["reopt_mvar_35"]) - float(rh["reopt_mvar_35"])
        entry = {
            "dataset": ds_key, "method": method,
            "heuristic_t0": float(rh["start_t0"]),
            "warm_5pct_t0": float(rw["start_t0"]),
            "heuristic_mvar_35": float(rh["reopt_mvar_35"]),
            "warm_5pct_mvar_35": float(rw["reopt_mvar_35"]),
            "warm_minus_heur_mvar_35": diff,
            "heuristic_dJs": float(rh["delta_js"]),
            "warm_5pct_dJs": float(rw["delta_js"]),
            "heuristic_dP": int(rh["delta_pz"]),
            "warm_5pct_dP": int(rw["delta_pz"]),
        }
        comparisons.append(entry)
        if diff < 0.0:
            warm_drops.append(entry)

    winning_mode = "heuristic" if warm_drops else "warm_5pct"
    winning_temp = "heuristic" if winning_mode == "heuristic" else "adaptive_rw"
    winning_acc = 0.20 if winning_mode == "heuristic" else 0.05

    guard_entries = []
    for ds_key, method in PRE_GATE_GUARD_CASES:
        for mode_label, _, _ in PRE_GATE_T0_MODES:
            rg = by_key[(ds_key, method, mode_label)]
            guard_entries.append({
                "dataset": ds_key, "method": method, "t0_mode": mode_label,
                "post_pz": int(rg["post_pz"]), "reopt_pz": int(rg["reopt_pz"]),
                "delta_pz": int(rg["delta_pz"]), "pz_regressed": bool(rg["pz_regressed"]),
                "post_mvar_35": float(rg["post_mvar_35"]), "reopt_mvar_35": float(rg["reopt_mvar_35"]),
                "delta_mvar_35": float(rg["delta_mvar_35"]),
            })

    summary = {
        "experiment_id": EXPERIMENT_ID,
        "phase": "pre_gate",
        "elapsed_seconds": time.perf_counter() - t0,
        "compact_search_dll_sha256": search_sha,
        "co_unfold_kernel_dll_sha256": kernel_sha,
        "git": _git_info(),
        "winning_t0_mode": winning_mode,
        "winning_temp_mode": winning_temp,
        "winning_target_acc": winning_acc,
        "selection_rule": "If warm_5pct drops reopt_mvar_35 below heuristic on ANY of the 4 T0>=10 datasets, select heuristic; else warm_5pct.",
        "warm_5pct_drops_count": len(warm_drops),
        "warm_5pct_drops": warm_drops,
        "t0_ge10_comparisons": comparisons,
        "pz_guard_check": guard_entries,
        "all_inv4_passed": all(bool(r["invariant_4p_passed"]) for r in rows),
        "memory_after": memory_snapshot(),
    }
    _atomic_write_json(pg_dir / "pre_gate_summary.json", summary)
    print(
        f"[pre_gate] DONE in {summary['elapsed_seconds']:.1f}s -> winner={winning_mode} "
        f"(warm_drops={len(warm_drops)}, all_inv4={summary['all_inv4_passed']})",
        flush=True,
    )
    return 0


# ===========================================================================
# Mode 2: Full Final Benchmark (visnotes_fixed_height_final_01)
# ===========================================================================

def _run_stage1_layout(
    ds_info: dict[str, Any],
    method: str,
    seed: int,
    *,
    z_budget: int,
    t_outer: int,
    search_lib: Path,
    kernel_lib: Path,
) -> tuple[dict[str, Any], float, dict[str, Any]]:
    raw_data = ds_info["raw_data"]
    unit_data = ds_info["unit_data"]
    k_ref = ds_info["k_ref"]
    delta_vis = ds_info["delta_ref"]

    t0 = time.perf_counter()
    if method == "greedy_firstfit":
        ds_pack = {
            "unit_data": unit_data,
            "overlaps": ds_info["overlaps"],
            "delta_vis": delta_vis,
            "k_ref": k_ref,
        }
        layout, elap, meta = run_greedy_firstfit(ds_pack, search_lib)
        return layout, elap, meta

    if method == "blind_goldilocks_2d":
        cfg = GoldilocksCoLayoutConfig(
            mode="free", tau=math.inf, t_outer=t_outer,
            z_budget_final=z_budget, seed=seed,
            library_path=str(kernel_lib), skip_final_eval=True,
        )
        layout, rep = solve_blind_goldilocks_2d(
            raw_data, cfg, k_ref=k_ref, delta_vis=delta_vis,
            skip_final_eval=True, crossing_table_fn=_fast_crossing_table_for_stage1,
        )
    elif method == "proposed_fixedxy":
        cfg = GoldilocksCoLayoutConfig(
            mode="fixed", tau=0.0, seed=seed,
            z_budget_final=z_budget,
            library_path=str(kernel_lib), skip_final_eval=True,
        )
        layout, rep = solve_goldilocks_co_layout(
            raw_data, cfg, k_ref=k_ref, delta_vis=delta_vis,
            skip_final_eval=True, crossing_table_fn=_fast_crossing_table_for_stage1,
        )
    elif method == "proposed_anchored_025":
        cfg = GoldilocksCoLayoutConfig(
            mode="anchored", tau=0.25, t_outer=t_outer,
            z_budget_final=z_budget, seed=seed,
            library_path=str(kernel_lib), skip_final_eval=True,
        )
        layout, rep = solve_goldilocks_co_layout(
            raw_data, cfg, k_ref=k_ref, delta_vis=delta_vis,
            skip_final_eval=True, crossing_table_fn=_fast_crossing_table_for_stage1,
        )
    elif method == "proposed_free":
        cfg = GoldilocksCoLayoutConfig(
            mode="free", tau=math.inf, t_outer=t_outer,
            z_budget_final=z_budget, seed=seed,
            library_path=str(kernel_lib), skip_final_eval=True,
        )
        layout, rep = solve_goldilocks_co_layout(
            raw_data, cfg, k_ref=k_ref, delta_vis=delta_vis,
            skip_final_eval=True, crossing_table_fn=_fast_crossing_table_for_stage1,
        )
    else:
        raise ValueError(f"Unsupported method: {method}")

    if "initial_nodes" not in layout or not isinstance(layout["initial_nodes"], list):
        layout["initial_nodes"] = _make_initial_nodes_list(unit_data)
    elap = time.perf_counter() - t0
    meta = {
        "stage1_wall_seconds": elap,
        "rep_elapsed_seconds": float(rep.get("elapsed_seconds", elap)) if isinstance(rep, dict) else elap,
    }
    return layout, elap, meta


def _sync_tab2_fixed_coord_10ds(out_dir: Path, search_lib: Path) -> dict[str, Any]:
    """Sync Tab. 2 10 fixed-coordinate datasets (zero forbidden cols) + v5 parity check."""
    canopy_csv = CANOPY_BENCH_DIR / "main_comparison.csv"
    scale_csv = SCALE1K_BENCH_DIR / "main_comparison.csv"
    canopy_manifest = json.loads((CANOPY_BENCH_DIR / "manifest.json").read_text(encoding="utf-8-sig"))
    scale_manifest = json.loads((SCALE1K_BENCH_DIR / "manifest.json").read_text(encoding="utf-8-sig"))

    canopy_rows = _load_csv_rows(canopy_csv)
    scale_rows = _load_csv_rows(scale_csv)
    idx_c = {(r["dataset"], r["method"]): r for r in canopy_rows}
    idx_s = {(r["dataset"], r["method"]): r for r in scale_rows}

    out_rows: list[dict[str, Any]] = []
    parity_checks: list[dict[str, Any]] = []
    for ds_key in MEDIUM_TAB2_ORDER + LARGE_TAB2_ORDER:
        is_med = ds_key in MEDIUM_TAB2_ORDER
        src_name = "visnotes_canopy_bench_01" if is_med else "visnotes_scale_1k_bench_01"
        src_dir = CANOPY_BENCH_DIR if is_med else SCALE1K_BENCH_DIR
        src_man = canopy_manifest if is_med else scale_manifest
        src_idx = idx_c if is_med else idx_s
        ds_meta = src_man["datasets"][ds_key]
        gr = src_idx[(ds_key, "greedy_firstfit")]
        pr = src_idx[(ds_key, "proposed_full")]

        # Verify v5 eval parity on saved proposed_full/seed-0 layout (0 overlap violations)
        lpath = src_dir / "cases" / ds_key / "proposed_full" / "seed-0" / "layout.json"
        mpath = src_dir / "cases" / ds_key / "proposed_full" / "seed-0" / "metrics.json"
        v5_ok = False
        v5_rel_err = None
        ov_viol = None
        if lpath.is_file():
            ldata = json.loads(lpath.read_text(encoding="utf-8-sig"))
            z = extract_layers(ldata)
            ov = extract_overlaps_independent(ldata)
            ov_viol = sum(1 for a, b in ov if z[a] == z[b])
            if mpath.is_file():
                s1_params = src_man["stage1_params"]
                mdata = json.loads(mpath.read_text(encoding="utf-8-sig"))
                z_step = float(
                    ldata.get("z_spacing", {}).get("z_step_ratio")
                    or mdata.get("z_step_ratio", 0.02)
                )
                prob = prepare_problem(ldata, reg=DEFAULT_REG, overlaps=ov)
                cap_k = int(z.max()) + 1
                cfg = Config(
                    method="anneal", objective="hybrid",
                    alpha=float(s1_params["alpha"]), gamma=float(s1_params["gamma"]),
                    reg=DEFAULT_REG, layer_cap=cap_k,
                    penetration_mode="inclusive",
                    proj_weight=0.0,
                    canopy_weight=float(s1_params["canopy_weight"]),
                    canopy_mu=float(s1_params["canopy_mu"]),
                    canopy_eta=float(s1_params["canopy_eta"]),
                    canopy_kappa_min=float(s1_params["canopy_kappa_min"]),
                    z_step_ratio=z_step, z_align=False,
                )
                obj = RecalibratedObjective(
                    prob, cfg, pillar_scale=1.0, proj_cap=cap_k, canopy_cap=cap_k,
                    native_library=search_lib,
                )
                d_py = obj.decompose(z)
                runner = CompactSearchV5(obj, library_path=search_lib)
                d_v5 = runner.eval_terms(z, cap=cap_k)
                diff = abs(float(d_v5["total"]) - float(d_py["exact_value"]))
                v5_rel_err = diff / max(1.0, abs(float(d_py["exact_value"])))
                v5_ok = bool(ov_viol == 0 and (v5_rel_err <= 1e-12 or diff <= 1e-9))
                del obj, runner
        parity_checks.append({
            "dataset": ds_key, "source_exp": src_name,
            "layout_exists": lpath.is_file(),
            "overlap_violations": ov_viol,
            "v5_eval_parity_ok": v5_ok,
            "v5_vs_py_rel_err": v5_rel_err,
        })

        out_rows.append({
            "dataset": ds_key,
            "tier": "medium" if is_med else "large",
            "source_experiment": src_name,
            "source_git_commit": src_man["provenance"]["git_commit"],
            "source_dll_sha256": src_man["provenance"]["native_library_sha256"],
            "vertex_count": int(ds_meta["vertex_count"]),
            "hyperedge_count": int(ds_meta["hyperedge_count"]),
            "qu_K": float(gr["K"]),
            "prop_K": float(pr["K"]),
            "qu_sop50": float(gr["sop50_median"]),
            "prop_sop50_median": float(pr["sop50_median"]),
            "prop_sop50_iqr": float(pr["sop50_iqr"]),
            "qu_penetrations": float(gr["penetration_median"]),
            "prop_penetrations_median": float(pr["penetration_median"]),
            "qu_mvar": float(gr["mvar_median"]),
            "prop_mvar_median": float(pr["mvar_median"]),
            "prop_mvar_iqr": float(pr["mvar_iqr"]),
            "qu_search_seconds": float(gr["search_seconds_median"]),
            "prop_search_seconds_median": float(pr["search_seconds_median"]),
            "prop_z_solve_ms_median": float(pr["z_solve_ms_median"]),
            "v5_seed0_overlap_violations": "" if ov_viol is None else ov_viol,
            "v5_seed0_eval_parity_ok": v5_ok,
            "v5_seed0_rel_err": "" if v5_rel_err is None else v5_rel_err,
        })

    cols = _union_columns(out_rows)
    _assert_no_forbidden_cols(cols, "fixed_coord_10ds_summary.csv")
    _atomic_write_csv(out_dir / "fixed_coord_10ds_summary.csv", cols, out_rows)
    return {
        "n_datasets": len(out_rows),
        "canopy_commit": canopy_manifest["provenance"]["git_commit"],
        "scale1k_commit": scale_manifest["provenance"]["git_commit"],
        "canopy_dll_sha256": canopy_manifest["provenance"]["native_library_sha256"],
        "scale1k_dll_sha256": scale_manifest["provenance"]["native_library_sha256"],
        "parity_checks": parity_checks,
        "all_v5_parity_ok": all(p["v5_eval_parity_ok"] for p in parity_checks),
    }


def _rescore_ablation_and_pareto(
    out_dir: Path,
    *,
    shared_cache_map: dict[str, fe.SharedXYContextCache],
) -> dict[str, Any]:
    """Re-score existing 21 ablation + 18 tau-sweep layouts from goldilocks_bench_01 at H_ref + wf_best."""
    abl_rows: list[dict[str, Any]] = []
    abl_found = 0
    abl_missing: list[str] = []

    for ds_key in DEFAULT_ABLATION_DATASETS:
        ds_info = _dataset_input_info(ds_key)
        sh_xy = shared_cache_map.setdefault(ds_key, fe.SharedXYContextCache(max_entries=2))
        for var_key, var_label, _overrides in ABLATION_VARIANTS:
            case_tag = f"ablation_{var_key}"
            lpath = BENCH_DIR / "layouts" / ds_key / f"{case_tag}_seed0.json"
            if not lpath.is_file():
                abl_missing.append(_rel_path(lpath))
                continue
            abl_found += 1
            ldata = json.loads(lpath.read_text(encoding="utf-8-sig"))
            z = extract_layers(ldata)
            k_val = int(z.max()) + 1
            sc = fe.compute_s_factor(k_val, ds_info["h_ref"], ds_info["delta_ref"])
            s_val, d_eff, exp_h = float(sc["s_factor"]), float(sc["delta_eff"]), float(sc["expected_total_height_phys"])
            vis_cache = fe.Vis35Cache(max_band_entries=1, max_scalar_entries=16)

            met_u, wf_u, inv_u, h_u, ctx = _eval_with_wf(
                ldata, z, delta_ref=ds_info["delta_ref"], h_ref=ds_info["h_ref"],
                s_factor=s_val, delta_eff=d_eff, exp_h_phys=exp_h, fixed_k=k_val,
                height_mode="ablation_href_uniform", spacing_kind="uniform", wf_cfg=None,
                shared_xy_cache=sh_xy, vis_cache=vis_cache, layout_key=f"abl/{ds_key}/{var_key}",
            )
            met_w, wf_w, inv_w, h_w, _ = _eval_with_wf(
                ldata, z, delta_ref=ds_info["delta_ref"], h_ref=ds_info["h_ref"],
                s_factor=s_val, delta_eff=d_eff, exp_h_phys=exp_h, fixed_k=k_val,
                height_mode="ablation_href_wf_best", spacing_kind="wf_best", wf_cfg=WF_BEST_CFG,
                shared_xy_cache=sh_xy, vis_cache=vis_cache, layout_key=f"abl/{ds_key}/{var_key}",
            )
            disp = _compute_xy_disp_and_coverage(ds_info["unit_data"], ldata)
            abl_rows.append({
                "dataset": ds_key, "variant": var_key, "display_variant": var_label,
                "source_layout": _rel_path(lpath), "source_sha256": _sha256_file(lpath),
                "fixed_k": k_val, "s_factor": s_val, "delta_ref": ds_info["delta_ref"], "h_ref": ds_info["h_ref"],
                "x2d": int(ctx["x2d"]), "rms_disp": disp["rms_disp"], "max_disp": disp["max_disp"],
                **_extract_primary_met_fields(met_u, wf_u, inv_u, "unif"),
                **_extract_primary_met_fields(met_w, wf_w, inv_w, "wf_best"),
                "wf_best_layer_heights_json": json.dumps(h_w),
            })

    if abl_rows:
        cols = _union_columns(abl_rows)
        _assert_no_forbidden_cols(cols, "ablation_21_href.csv")
        _atomic_write_csv(out_dir / "ablation_21_href.csv", cols, abl_rows)

    tau_rows: list[dict[str, Any]] = []
    tau_found = 0
    tau_missing: list[str] = []
    for ds_key in DEFAULT_PARETO_DATASETS:
        ds_info = _dataset_input_info(ds_key)
        sh_xy = shared_cache_map.setdefault(ds_key, fe.SharedXYContextCache(max_entries=2))
        for tau_tag, tau_val, mode, _reuse in PARETO_POINTS:
            case_tag = f"pareto_{tau_tag}"
            lpath = BENCH_DIR / "layouts" / ds_key / f"{case_tag}_seed0.json"
            if not lpath.is_file():
                tau_missing.append(_rel_path(lpath))
                continue
            tau_found += 1
            ldata = json.loads(lpath.read_text(encoding="utf-8-sig"))
            z = extract_layers(ldata)
            k_val = int(z.max()) + 1
            sc = fe.compute_s_factor(k_val, ds_info["h_ref"], ds_info["delta_ref"])
            s_val, d_eff, exp_h = float(sc["s_factor"]), float(sc["delta_eff"]), float(sc["expected_total_height_phys"])
            vis_cache = fe.Vis35Cache(max_band_entries=1, max_scalar_entries=16)

            met_u, wf_u, inv_u, h_u, ctx = _eval_with_wf(
                ldata, z, delta_ref=ds_info["delta_ref"], h_ref=ds_info["h_ref"],
                s_factor=s_val, delta_eff=d_eff, exp_h_phys=exp_h, fixed_k=k_val,
                height_mode="pareto_tau_href_uniform", spacing_kind="uniform", wf_cfg=None,
                shared_xy_cache=sh_xy, vis_cache=vis_cache, layout_key=f"tau/{ds_key}/{tau_tag}",
            )
            met_w, wf_w, inv_w, h_w, _ = _eval_with_wf(
                ldata, z, delta_ref=ds_info["delta_ref"], h_ref=ds_info["h_ref"],
                s_factor=s_val, delta_eff=d_eff, exp_h_phys=exp_h, fixed_k=k_val,
                height_mode="pareto_tau_href_wf_best", spacing_kind="wf_best", wf_cfg=WF_BEST_CFG,
                shared_xy_cache=sh_xy, vis_cache=vis_cache, layout_key=f"tau/{ds_key}/{tau_tag}",
            )
            disp = _compute_xy_disp_and_coverage(ds_info["unit_data"], ldata)
            tau_rows.append({
                "dataset": ds_key, "tau_tag": tau_tag,
                "tau": "inf" if math.isinf(tau_val) else float(tau_val),
                "mode": mode,
                "source_layout": _rel_path(lpath), "source_sha256": _sha256_file(lpath),
                "fixed_k": k_val, "s_factor": s_val, "delta_ref": ds_info["delta_ref"], "h_ref": ds_info["h_ref"],
                "x2d": int(ctx["x2d"]), "rms_disp": disp["rms_disp"], "max_disp": disp["max_disp"],
                **_extract_primary_met_fields(met_u, wf_u, inv_u, "unif"),
                **_extract_primary_met_fields(met_w, wf_w, inv_w, "wf_best"),
                "wf_best_layer_heights_json": json.dumps(h_w),
            })

    if tau_rows:
        cols = _union_columns(tau_rows)
        _assert_no_forbidden_cols(cols, "pareto_tau_18_href.csv")
        _atomic_write_csv(out_dir / "pareto_tau_18_href.csv", cols, tau_rows)

    return {
        "ablation_found": abl_found,
        "ablation_expected": len(DEFAULT_ABLATION_DATASETS) * len(ABLATION_VARIANTS),
        "ablation_missing": abl_missing,
        "pareto_tau_found": tau_found,
        "pareto_tau_expected": len(DEFAULT_PARETO_DATASETS) * len(PARETO_POINTS),
        "pareto_tau_missing": tau_missing,
    }


def _median(vals: Sequence[float]) -> float:
    return float(np.median(np.asarray(vals, dtype=np.float64)))


def _iqr(vals: Sequence[float]) -> float:
    arr = np.asarray(vals, dtype=np.float64)
    q25, q75 = np.percentile(arr, [25.0, 75.0])
    return float(q75 - q25)


def run_final_benchmark(
    out_dir: Path,
    *,
    budget: int = DEFAULT_BUDGET,
    t_outer: int = 3,
    t0_mode: str = "auto",
    resume: bool = True,
    allow_dirty: bool = False,
    skip_aux: bool = False,
) -> int:
    started_utc = datetime.now(timezone.utc).isoformat()
    t_all0 = time.perf_counter()
    out_dir.mkdir(parents=True, exist_ok=True)
    stage1_dir = out_dir / "stage1_layouts"
    rep_dir = out_dir / "layouts"
    stage1_dir.mkdir(parents=True, exist_ok=True)
    rep_dir.mkdir(parents=True, exist_ok=True)

    git_state = _git_info()
    if git_state["git_dirty"] and not allow_dirty:
        raise RuntimeError(
            f"Refusing to run final benchmark on dirty repo: {git_state['git_dirty_files']}"
        )

    search_lib = DEFAULT_SEARCH_LIBRARY.resolve(strict=True)
    kernel_lib = DEFAULT_KERNEL_LIBRARY.resolve(strict=True)
    search_sha = _sha256_file(search_lib)
    kernel_sha = _sha256_file(kernel_lib)

    # Resolve winning T0 mode from pre-gate
    if t0_mode == "auto":
        pg_sum_p = out_dir / "pre_gate" / "pre_gate_summary.json"
        if not pg_sum_p.is_file():
            raise FileNotFoundError(f"Missing pre-gate summary {pg_sum_p}; run --mode pre_gate first.")
        pg_sum = json.loads(pg_sum_p.read_text(encoding="utf-8-sig"))
        sel_t0_mode = str(pg_sum["winning_t0_mode"])
        temp_mode = str(pg_sum["winning_temp_mode"])
        target_acc = float(pg_sum["winning_target_acc"])
    elif t0_mode == "heuristic":
        sel_t0_mode, temp_mode, target_acc = "heuristic", "heuristic", 0.20
    elif t0_mode == "warm_5pct":
        sel_t0_mode, temp_mode, target_acc = "warm_5pct", "adaptive_rw", 0.05
    else:
        raise ValueError(f"Invalid --t0-mode: {t0_mode}")

    per_run_csv = out_dir / "joint_final_per_run.csv"
    diag_csv = out_dir / "sa_opt_diagnostics_only.csv"
    existing_rows = _load_csv_rows(per_run_csv) if resume else []
    done_keys = {(r["dataset"], r["method"], int(r["seed"])) for r in existing_rows}
    all_rows: list[dict[str, Any]] = [dict(r) for r in existing_rows]
    existing_diag = _load_csv_rows(diag_csv) if resume else []
    all_diag: list[dict[str, Any]] = [dict(r) for r in existing_diag]

    # Pin DLL hashes across resumed runs
    for r in all_rows:
        if r.get("compact_search_dll_sha256") != search_sha or r.get("co_unfold_kernel_dll_sha256") != kernel_sha:
            raise RuntimeError("Resumed rows have mismatched DLL SHA-256! Use clean output directory.")

    print(
        f"[final] start commit={git_state['git_commit'][:12]} dirty={git_state['git_dirty']} "
        f"t0={sel_t0_mode} search_dll={search_sha[:12]} kernel_dll={kernel_sha[:12]} "
        f"resumed_rows={len(all_rows)} mem={memory_snapshot()}",
        flush=True,
    )

    stage1_total_sec = 0.0
    sa_total_sec = 0.0
    eval_total_sec = 0.0
    inputs_sha: dict[str, str] = {}
    exported_layouts: list[str] = []

    with prevent_windows_sleep():
        for spec in DATASET_SPECS:
            ds_key = spec.key
            ds_info = _dataset_input_info(ds_key)
            inputs_sha[ds_key] = ds_info["input_sha256"]
            seeds = list(spec.default_seeds)
            shared_xy = fe.SharedXYContextCache(max_entries=2)
            print(
                f"\n[dataset] {ds_key} (K_ref={ds_info['k_ref']}, H_ref={ds_info['h_ref']:.4f}, "
                f"seeds={seeds}, mem={memory_snapshot()})",
                flush=True,
            )

            jobs: list[tuple[str, int]] = [("greedy_firstfit", 0)]
            for m in PROPOSED_METHODS:
                for s in seeds:
                    jobs.append((m, s))

            for ji, (method, seed) in enumerate(jobs, start=1):
                if (ds_key, method, seed) in done_keys:
                    continue

                s1_path = stage1_dir / ds_key / f"{method}_seed{seed}.json"
                if s1_path.is_file():
                    layout = json.loads(s1_path.read_text(encoding="utf-8-sig"))
                    s1_elap = 0.0
                    s1_reused = True
                else:
                    layout, s1_elap, _s1_meta = _run_stage1_layout(
                        ds_info, method, seed,
                        z_budget=budget, t_outer=t_outer,
                        search_lib=search_lib, kernel_lib=kernel_lib,
                    )
                    _atomic_write_json(s1_path, layout, indent=None)
                    s1_reused = False
                    stage1_total_sec += s1_elap

                z_init = extract_layers(layout)
                fixed_k = int(z_init.max()) + 1
                ov_init = extract_overlaps_independent(layout)
                ov_viol_init = sum(1 for a, b in ov_init if z_init[a] == z_init[b])
                if ov_viol_init != 0:
                    raise RuntimeError(f"Stage 1 overlap violation on {ds_key}/{method}/s{seed}: {ov_viol_init}")

                sc = fe.compute_s_factor(fixed_k, ds_info["h_ref"], ds_info["delta_ref"])
                s_val = float(sc["s_factor"])
                d_eff = float(sc["delta_eff"])
                exp_h = float(sc["expected_total_height_phys"])
                disp = _compute_xy_disp_and_coverage(ds_info["unit_data"], layout)
                vis_cache = fe.Vis35Cache(max_band_entries=1, max_scalar_entries=16)

                t_ev0 = time.perf_counter()
                met_p, wf_p, inv_p, h_p, ctx_p = _eval_with_wf(
                    layout, z_init, delta_ref=ds_info["delta_ref"], h_ref=ds_info["h_ref"],
                    s_factor=s_val, delta_eff=d_eff, exp_h_phys=exp_h, fixed_k=fixed_k,
                    height_mode="final_posthoc_wf_best", spacing_kind="wf_best", wf_cfg=WF_BEST_CFG,
                    shared_xy_cache=shared_xy, vis_cache=vis_cache,
                    layout_key=f"{ds_key}/{method}/s{seed}/post",
                )
                x2d_val = int(ctx_p["x2d"])

                # Optional uniform H_ref on seed 0 for baseline comparison
                unif_fields: dict[str, Any] = {}
                h_unif_s0: list[float] | None = None
                if seed == 0:
                    met_u, wf_u, inv_u, h_unif_s0, _ = _eval_with_wf(
                        layout, z_init, delta_ref=ds_info["delta_ref"], h_ref=ds_info["h_ref"],
                        s_factor=s_val, delta_eff=d_eff, exp_h_phys=exp_h, fixed_k=fixed_k,
                        height_mode="final_href_uniform", spacing_kind="uniform", wf_cfg=None,
                        shared_xy_cache=shared_xy, vis_cache=vis_cache,
                        layout_key=f"{ds_key}/{method}/s{seed}/unif",
                    )
                    unif_fields = {
                        "post_unif_mvar_35": float(met_u["mvar_35"]),
                        "post_unif_mvar_18": float(met_u["mvar_18"]),
                        "post_unif_x25d": float(met_u["x25d"]),
                        "post_unif_mvar_020h_min": float(met_u["mvar_band_020h_min"]),
                    }
                ev_dt = time.perf_counter() - t_ev0
                eval_total_sec += ev_dt

                # Stage 2 two-elevation fixed-K SA (proposed methods only; greedy stays raw baseline)
                sa_fields: dict[str, Any] = {}
                reopt_fields: dict[str, Any] = {}
                z_final = z_init
                h_final = h_p
                wf_final = wf_p
                if method == "greedy_firstfit":
                    reopt_fields = _extract_primary_met_fields(met_p, wf_p, inv_p, "reopt")
                    sa_fields = {
                        "sa_applied": False, "sa_backend": "none", "t0_mode": "none",
                        "start_t0": "", "js_init": "", "js_reopt": "", "delta_js": "",
                        "imp_0_4k": "", "imp_total": "", "last_imp": "",
                        "empty_layer_rejects": 0, "sa_seconds": 0.0,
                        "v5_init_rel_err": 0.0, "v5_reopt_rel_err": 0.0,
                        "delta_mvar_35_sa": 0.0, "delta_mvar_18_sa": 0.0, "delta_pz_sa": 0,
                        "pz_regressed_sa": False,
                    }
                else:
                    obj, _prep_meta = _build_two_elevation_objective(
                        layout, fixed_k=fixed_k, delta_eff=d_eff, s_factor=s_val,
                        seed=seed + SA_SEED_OFFSET, budget=budget, search_lib_path=search_lib,
                    )
                    z_reopt, sa_stats, d_init, d_reopt = _run_two_elev_sa_v5_with_fallback(
                        obj, z_init, budget=budget, seed=seed + SA_SEED_OFFSET,
                        temp_mode=temp_mode, target_acc=target_acc,
                        search_lib_path=search_lib, check_python_parity=True,
                    )
                    sa_total_sec += float(sa_stats["sa_seconds"])
                    del obj, _prep_meta

                    t_ev1 = time.perf_counter()
                    met_r, wf_r, inv_r, h_r, _ = _eval_with_wf(
                        layout, z_reopt, delta_ref=ds_info["delta_ref"], h_ref=ds_info["h_ref"],
                        s_factor=s_val, delta_eff=d_eff, exp_h_phys=exp_h, fixed_k=fixed_k,
                        height_mode=f"final_two_elev_{sel_t0_mode}_wf_best", spacing_kind="wf_best",
                        wf_cfg=WF_BEST_CFG, shared_xy_cache=shared_xy, vis_cache=vis_cache,
                        layout_key=f"{ds_key}/{method}/s{seed}/reopt",
                    )
                    ev_r_dt = time.perf_counter() - t_ev1
                    eval_total_sec += ev_r_dt
                    ev_dt += ev_r_dt

                    z_final, h_final, wf_final = z_reopt, h_r, wf_r
                    reopt_fields = _extract_primary_met_fields(met_r, wf_r, inv_r, "reopt")
                    d_pz = int(met_r["penetration_inclusive"]) - int(met_p["penetration_inclusive"])
                    sa_fields = {
                        "sa_applied": True,
                        "sa_backend": sa_stats["sa_backend"],
                        "t0_mode": sel_t0_mode,
                        "start_t0": float(sa_stats["start_temperature"]),
                        "js_init": float(d_init["exact_value"]),
                        "js_reopt": float(d_reopt["exact_value"]),
                        "delta_js": float(d_reopt["exact_value"] - d_init["exact_value"]),
                        "imp_0_4k": int(sa_stats["imp_0_4k"]),
                        "imp_total": int(sa_stats["imp_total"]),
                        "last_imp": int(sa_stats["last_imp"]),
                        "empty_layer_rejects": int(sa_stats["empty_layer_rejects"]),
                        "sa_seconds": float(sa_stats["sa_seconds"]),
                        "v5_init_rel_err": float(sa_stats.get("v5_vs_py_init_rel_err", 0.0)),
                        "v5_reopt_rel_err": float(sa_stats.get("v5_vs_py_reopt_rel_err", 0.0)),
                        "delta_mvar_35_sa": float(met_r["mvar_35"]) - float(met_p["mvar_35"]),
                        "delta_mvar_18_sa": float(met_r["mvar_18"]) - float(met_p["mvar_18"]),
                        "delta_pz_sa": d_pz,
                        "pz_regressed_sa": bool(d_pz > 0),
                    }
                    all_diag.append({
                        "dataset": ds_key, "method": method, "seed": seed,
                        "raw_b_int_init": float(d_init["raw_b_int"]),
                        "raw_b_int_reopt": float(d_reopt["raw_b_int"]),
                        "t_pillar_delta": float(d_reopt["t_pillar"] - d_init["t_pillar"]),
                        "t_quad_delta": float(d_reopt["t_quad"] - d_init["t_quad"]),
                        "t_pen_delta": float(d_reopt["t_pen"] - d_init["t_pen"]),
                        "t_canopy_delta": float(d_reopt["t_canopy"] - d_init["t_canopy"]),
                        "t_xing_delta": float(d_reopt["t_xing"] - d_init["t_xing"]),
                    })

                # Save representative layout JSONs (seed 0) with embedded layer_heights!
                if seed == 0 and ds_key in REP_EXPORT_DATASETS:
                    out_ds_dir = rep_dir / ds_key
                    if method == "greedy_firstfit":
                        # Export both H_greedy uniform (for teaser panel a) and H_ref wf_best
                        lp_g = out_ds_dir / "greedy_firstfit_seed0__H_greedy__uniform.json"
                        h_g = (np.arange(fixed_k, dtype=np.float64) * 1.0).tolist()
                        _export_layout_json(
                            layout, z_init, h_g, lp_g,
                            meta={"dataset": ds_key, "method": method, "seed": 0, "height_tag": "H_greedy_uniform"},
                            delta_ref=ds_info["delta_ref"], k_ref=ds_info["k_ref"],
                            h_ref=float(max(0, fixed_k - 1)) * ds_info["delta_ref"],
                            s_factor=1.0, delta_eff=ds_info["delta_ref"], mode_tag="greedy_H_greedy_uniform",
                        )
                        exported_layouts.append(_rel_path(lp_g))

                        lp_gw = out_ds_dir / "greedy_firstfit_seed0__H_ref__wf_best.json"
                        _export_layout_json(
                            layout, z_init, h_p, lp_gw,
                            meta={"dataset": ds_key, "method": method, "seed": 0, "height_tag": "H_ref_wf_best"},
                            delta_ref=ds_info["delta_ref"], k_ref=ds_info["k_ref"],
                            h_ref=ds_info["h_ref"], s_factor=s_val, delta_eff=d_eff,
                            mode_tag="greedy_H_ref_wf_best", wf_result=wf_p,
                        )
                        exported_layouts.append(_rel_path(lp_gw))
                    else:
                        lp_r = out_ds_dir / f"{method}_seed0__H_ref__two_elev_wf_best.json"
                        _export_layout_json(
                            layout, z_final, h_final, lp_r,
                            meta={
                                "dataset": ds_key, "method": method, "seed": 0,
                                "height_tag": "H_ref_two_elev_wf_best", "t0_mode": sel_t0_mode,
                                "reopt_mvar_35": reopt_fields["reopt_mvar_35"],
                                "reopt_mvar_18": reopt_fields["reopt_mvar_18"],
                                "reopt_x25d": reopt_fields["reopt_x25d"],
                                "reopt_mvar_band_020h_min": reopt_fields["reopt_mvar_band_020h_min"],
                                "reopt_pz": reopt_fields["reopt_penetration_inclusive"],
                                "x2d": x2d_val,
                            },
                            delta_ref=ds_info["delta_ref"], k_ref=ds_info["k_ref"],
                            h_ref=ds_info["h_ref"], s_factor=s_val, delta_eff=d_eff,
                            mode_tag=f"{method}_H_ref_two_elev_wf_best", wf_result=wf_final,
                        )
                        exported_layouts.append(_rel_path(lp_r))
                        if h_unif_s0 is not None and method in ("proposed_fixedxy", "proposed_free"):
                            lp_u = out_ds_dir / f"{method}_seed0__H_ref__uniform.json"
                            _export_layout_json(
                                layout, z_init, h_unif_s0, lp_u,
                                meta={"dataset": ds_key, "method": method, "seed": 0, "height_tag": "H_ref_uniform"},
                                delta_ref=ds_info["delta_ref"], k_ref=ds_info["k_ref"],
                                h_ref=ds_info["h_ref"], s_factor=s_val, delta_eff=d_eff,
                                mode_tag=f"{method}_H_ref_uniform",
                            )
                            exported_layouts.append(_rel_path(lp_u))

                row: dict[str, Any] = {
                    "dataset": ds_key,
                    "display_name": ds_info["display_name"],
                    "tier": ds_info["tier"],
                    "method": method,
                    "seed": seed,
                    "git_commit": git_state["git_commit"],
                    "git_dirty": git_state["git_dirty"],
                    "compact_search_dll_sha256": search_sha,
                    "co_unfold_kernel_dll_sha256": kernel_sha,
                    "input_sha256": ds_info["input_sha256"],
                    "k_ref": ds_info["k_ref"],
                    "delta_ref": ds_info["delta_ref"],
                    "h_ref": ds_info["h_ref"],
                    "fixed_k": fixed_k,
                    "used_layers": int(len(np.unique(z_final))),
                    "empty_layer_count": fixed_k - int(len(np.unique(z_final))),
                    "s_factor": s_val,
                    "delta_eff": d_eff,
                    "x2d": x2d_val,
                    "rms_disp": disp["rms_disp"],
                    "max_disp": disp["max_disp"],
                    "stage1_seconds": s1_elap,
                    "stage1_reused": s1_reused,
                    "eval_seconds": ev_dt,
                    **_extract_primary_met_fields(met_p, wf_p, inv_p, "post"),
                    **unif_fields,
                    **sa_fields,
                    **reopt_fields,
                    "post_wf_best_layer_heights_json": json.dumps(h_p),
                    "final_wf_best_layer_heights_json": json.dumps(h_final),
                }
                all_rows.append(row)
                done_keys.add((ds_key, method, seed))

                pcols = _union_columns(all_rows)
                _assert_no_forbidden_cols(pcols, "joint_final_per_run.csv")
                _atomic_write_csv(per_run_csv, pcols, all_rows)
                if all_diag:
                    _atomic_write_csv(diag_csv, _union_columns(all_diag), all_diag)

                print(
                    f"  [{ji:2d}/{len(jobs)}] {ds_key}/{method}/s{seed}: K={fixed_k} s={s_val:.2f} "
                    f"x2d={x2d_val} postM35={met_p['mvar_35']:.4f} finM35={reopt_fields['reopt_mvar_35']:.4f} "
                    f"finM18={reopt_fields['reopt_mvar_18']:.4f} finP={reopt_fields['reopt_penetration_inclusive']} "
                    f"s1={s1_elap:.1f}s sa={sa_fields['sa_seconds']:.1f}s ev={ev_dt:.1f}s",
                    flush=True,
                )
                del vis_cache, ctx_p
                if ds_info["tier"] == "scale1k":
                    gc.collect()

            shared_xy.clear()
            del shared_xy
            gc.collect()

        # Auxiliary: 21 ablation + 18 tau-sweep + Tab. 2 10-dataset sync
        aux_summary: dict[str, Any] = {}
        if not skip_aux:
            print("\n[aux] re-scoring 21 ablation + 18 tau-sweep layouts at H_ref + wf_best", flush=True)
            aux_summary["ablation_and_tau"] = _rescore_ablation_and_pareto(out_dir, shared_cache_map={})
            print(
                f"  ablation={aux_summary['ablation_and_tau']['ablation_found']}/"
                f"{aux_summary['ablation_and_tau']['ablation_expected']} "
                f"tau={aux_summary['ablation_and_tau']['pareto_tau_found']}/"
                f"{aux_summary['ablation_and_tau']['pareto_tau_expected']}",
                flush=True,
            )
            print("[aux] syncing Tab. 2 fixed-coordinate 10 datasets + v5 parity checks", flush=True)
            aux_summary["tab2_fixed_coord_10ds"] = _sync_tab2_fixed_coord_10ds(out_dir, search_lib)
            print(
                f"  tab2={aux_summary['tab2_fixed_coord_10ds']['n_datasets']} "
                f"all_v5_parity={aux_summary['tab2_fixed_coord_10ds']['all_v5_parity_ok']}",
                flush=True,
            )

    # Aggregation: joint_final_agg.csv, mode_selected_36seeds.csv, blind2d_reversal_summary.csv
    idx: dict[tuple[str, str, int], dict[str, Any]] = {
        (r["dataset"], r["method"], int(r["seed"])): r for r in all_rows
    }

    agg_rows: list[dict[str, Any]] = []
    for spec in DATASET_SPECS:
        ds_key = spec.key
        for method in ALL_METHODS:
            seeds = [0] if method == "greedy_firstfit" else list(spec.default_seeds)
            grp = [idx[(ds_key, method, s)] for s in seeds if (ds_key, method, s) in idx]
            if not grp:
                continue
            ks = [float(r["fixed_k"]) for r in grp]
            ss = [float(r["s_factor"]) for r in grp]
            x2ds = [float(r["x2d"]) for r in grp]
            pm35 = [float(r["post_mvar_35"]) for r in grp]
            rm35 = [float(r["reopt_mvar_35"]) for r in grp]
            rm18 = [float(r["reopt_mvar_18"]) for r in grp]
            rcvr = [float(r["reopt_cvr80_35"]) for r in grp]
            rsop = [float(r["reopt_sop50_35"]) for r in grp]
            rx25 = [float(r["reopt_x25d"]) for r in grp]
            rbmin = [float(r["reopt_mvar_band_020h_min"]) for r in grp]
            rpz = [float(r["reopt_penetration_inclusive"]) for r in grp]
            rms_d = [float(r["rms_disp"]) for r in grp]
            agg_rows.append({
                "dataset": ds_key,
                "display_name": grp[0]["display_name"],
                "tier": grp[0]["tier"],
                "method": method,
                "n_seeds": len(grp),
                "k_median": _median(ks), "k_iqr": _iqr(ks), "k_min": min(ks), "k_max": max(ks),
                "s_median": _median(ss), "s_iqr": _iqr(ss),
                "x2d_mean": float(np.mean(x2ds)), "x2d_median": _median(x2ds),
                "rms_disp_median": _median(rms_d),
                "post_mvar_35_median": _median(pm35), "post_mvar_35_mean": float(np.mean(pm35)),
                "reopt_mvar_35_median": _median(rm35), "reopt_mvar_35_iqr": _iqr(rm35),
                "reopt_mvar_35_mean": float(np.mean(rm35)),
                "reopt_mvar_18_median": _median(rm18), "reopt_mvar_18_iqr": _iqr(rm18),
                "reopt_cvr80_35_median": _median(rcvr),
                "reopt_sop50_35_median": _median(rsop),
                "reopt_x25d_median": _median(rx25), "reopt_x25d_mean": float(np.mean(rx25)),
                "reopt_mvar_020h_min_median": _median(rbmin),
                "reopt_pz_median": _median(rpz),
            })
    _assert_no_forbidden_cols(_union_columns(agg_rows), "joint_final_agg.csv")
    _atomic_write_csv(out_dir / "joint_final_agg.csv", _union_columns(agg_rows), agg_rows)

    # Zero-threshold (K, X_2D) Pareto selection rule across all 36 seeds
    sel_rows: list[dict[str, Any]] = []
    oracle_match_reopt = 0
    oracle_match_post = 0
    picked_free_cnt = 0
    sel_beats_greedy_m35 = 0
    sel_beats_blind_m35 = 0
    sel_beats_blind_post_m35 = 0
    sel_beats_greedy_x25d = 0
    for spec in DATASET_SPECS:
        ds_key = spec.key
        gr = idx[(ds_key, "greedy_firstfit", 0)]
        for s in spec.default_seeds:
            fx = idx[(ds_key, "proposed_fixedxy", s)]
            fr = idx[(ds_key, "proposed_free", s)]
            bl = idx[(ds_key, "blind_goldilocks_2d", s)]

            pick_free = (int(fr["fixed_k"]) < int(fx["fixed_k"])) and (int(fr["x2d"]) < int(fx["x2d"]))
            sel = fr if pick_free else fx
            oracle_reopt_free = float(fr["reopt_mvar_35"]) > float(fx["reopt_mvar_35"])
            oracle_post_free = float(fr["post_mvar_35"]) > float(fx["post_mvar_35"])
            match_reopt = (pick_free == oracle_reopt_free)
            match_post = (pick_free == oracle_post_free)
            if pick_free:
                picked_free_cnt += 1
            if match_reopt:
                oracle_match_reopt += 1
            if match_post:
                oracle_match_post += 1
            if float(sel["reopt_mvar_35"]) > float(gr["reopt_mvar_35"]):
                sel_beats_greedy_m35 += 1
            if float(sel["reopt_mvar_35"]) > float(bl["reopt_mvar_35"]):
                sel_beats_blind_m35 += 1
            if float(sel["post_mvar_35"]) > float(bl["post_mvar_35"]):
                sel_beats_blind_post_m35 += 1
            if float(sel["reopt_x25d"]) < float(gr["reopt_x25d"]):
                sel_beats_greedy_x25d += 1

            sel_rows.append({
                "dataset": ds_key, "seed": s,
                "k_fx": int(fx["fixed_k"]), "k_free": int(fr["fixed_k"]),
                "k_blind": int(bl["fixed_k"]), "k_greedy": int(gr["fixed_k"]),
                "x2d_fx": int(fx["x2d"]), "x2d_free": int(fr["x2d"]), "x2d_blind": int(bl["x2d"]),
                "picked_free": pick_free,
                "selected_method": "proposed_free" if pick_free else "proposed_fixedxy",
                "k_sel": int(sel["fixed_k"]),
                "x2d_sel": int(sel["x2d"]),
                "reopt_mvar_35_sel": float(sel["reopt_mvar_35"]),
                "reopt_mvar_35_fx": float(fx["reopt_mvar_35"]),
                "reopt_mvar_35_free": float(fr["reopt_mvar_35"]),
                "reopt_mvar_35_blind": float(bl["reopt_mvar_35"]),
                "reopt_mvar_35_greedy": float(gr["reopt_mvar_35"]),
                "post_mvar_35_sel": float(sel["post_mvar_35"]),
                "post_mvar_35_blind": float(bl["post_mvar_35"]),
                "reopt_mvar_18_sel": float(sel["reopt_mvar_18"]),
                "reopt_mvar_18_blind": float(bl["reopt_mvar_18"]),
                "reopt_x25d_sel": float(sel["reopt_x25d"]),
                "reopt_x25d_greedy": float(gr["reopt_x25d"]),
                "reopt_mvar_020h_min_sel": float(sel["reopt_mvar_band_020h_min"]),
                "reopt_pz_sel": int(sel["reopt_penetration_inclusive"]),
                "oracle_reopt_free": oracle_reopt_free,
                "oracle_post_free": oracle_post_free,
                "matches_oracle_reopt": match_reopt,
                "matches_oracle_post": match_post,
                "beats_greedy_mvar35": float(sel["reopt_mvar_35"]) > float(gr["reopt_mvar_35"]),
                "beats_blind_mvar35": float(sel["reopt_mvar_35"]) > float(bl["reopt_mvar_35"]),
                "beats_greedy_x25d": float(sel["reopt_x25d"]) < float(gr["reopt_x25d"]),
                "delta_sel_minus_blind_mvar35": float(sel["reopt_mvar_35"]) - float(bl["reopt_mvar_35"]),
                "delta_sel_minus_greedy_mvar35": float(sel["reopt_mvar_35"]) - float(gr["reopt_mvar_35"]),
            })

    _assert_no_forbidden_cols(_union_columns(sel_rows), "mode_selected_36seeds.csv")
    _atomic_write_csv(out_dir / "mode_selected_36seeds.csv", _union_columns(sel_rows), sel_rows)

    # Blind-2D @ H_ref reversal summary per dataset
    rev_rows: list[dict[str, Any]] = []
    for spec in DATASET_SPECS:
        ds_key = spec.key
        grp_s = [r for r in sel_rows if r["dataset"] == ds_key]
        gr = idx[(ds_key, "greedy_firstfit", 0)]
        rev_rows.append({
            "dataset": ds_key,
            "n_seeds": len(grp_s),
            "k_greedy": int(gr["fixed_k"]),
            "k_blind_med": _median([float(r["k_blind"]) for r in grp_s]),
            "k_sel_med": _median([float(r["k_sel"]) for r in grp_s]),
            "blind_post_mvar35_med": _median([float(r["post_mvar_35_blind"]) for r in grp_s]),
            "sel_post_mvar35_med": _median([float(r["post_mvar_35_sel"]) for r in grp_s]),
            "blind_reopt_mvar35_med": _median([float(r["reopt_mvar_35_blind"]) for r in grp_s]),
            "sel_reopt_mvar35_med": _median([float(r["reopt_mvar_35_sel"]) for r in grp_s]),
            "greedy_mvar35": float(gr["reopt_mvar_35"]),
            "sel_minus_blind_reopt_med": _median([float(r["delta_sel_minus_blind_mvar35"]) for r in grp_s]),
            "sel_beats_blind_count": sum(1 for r in grp_s if r["beats_blind_mvar35"]),
            "sel_beats_greedy_count": sum(1 for r in grp_s if r["beats_greedy_mvar35"]),
            "picked_free_count": sum(1 for r in grp_s if r["picked_free"]),
            "oracle_reopt_match_count": sum(1 for r in grp_s if r["matches_oracle_reopt"]),
            "oracle_post_match_count": sum(1 for r in grp_s if r["matches_oracle_post"]),
        })
    _assert_no_forbidden_cols(_union_columns(rev_rows), "blind2d_reversal_summary.csv")
    _atomic_write_csv(out_dir / "blind2d_reversal_summary.csv", _union_columns(rev_rows), rev_rows)

    all_inv4_ok = all(
        str(r["post_invariant_4p_passed"]).lower() == "true"
        and str(r["reopt_invariant_4p_passed"]).lower() == "true"
        for r in all_rows
    )
    all_ov_zero = all(
        int(r["post_overlap_violations"]) == 0 and int(r["reopt_overlap_violations"]) == 0
        for r in all_rows
    )
    max_kkt_u = max(
        max(float(r["post_kkt_u_max"]), float(r["reopt_kkt_u_max"]))
        for r in all_rows
    )
    max_kkt_dh = max(
        max(float(r["post_kkt_dh_max"]), float(r["reopt_kkt_dh_max"]))
        for r in all_rows
    )
    total_wall = time.perf_counter() - t_all0

    manifest = {
        "experiment_id": EXPERIMENT_ID,
        "started_utc": started_utc,
        "finished_utc": datetime.now(timezone.utc).isoformat(),
        "total_elapsed_seconds": total_wall,
        "timing_breakdown_seconds": {
            "session_stage1_wall_seconds": stage1_total_sec,
            "session_sa_two_elev_seconds": sa_total_sec,
            "session_eval_fast_seconds": eval_total_sec,
            "sum_all_rows_stage1_seconds": sum(float(r.get("stage1_seconds", 0.0)) for r in all_rows),
            "sum_all_rows_sa_seconds": sum(float(r.get("sa_seconds", 0.0)) for r in all_rows),
            "sum_all_rows_eval_seconds": sum(float(r.get("eval_seconds", 0.0)) for r in all_rows),
        },
        **git_state,
        "compact_search_library": _rel_path(search_lib),
        "compact_search_sha256": search_sha,
        "co_unfold_kernel_library": _rel_path(kernel_lib),
        "co_unfold_kernel_sha256": kernel_sha,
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
            "memory_end": memory_snapshot(),
        },
        "parameters": {
            "budget": int(budget),
            "t_outer": int(t_outer),
            "wf_best_cfg": list(WF_BEST_CFG),
            "alpha_max": DEFAULT_ALPHA_MAX,
            "two_elev_lambda_c": TWO_ELEV_LAMBDA_C,
            "two_elev_eta": TWO_ELEV_ETA,
            "gamma_scale_s": True,
            "lambda_x": DEFAULT_LAMBDA_X,
            "move_weights": list(REBAL_MOVE_WEIGHTS),
            "p_def": REBAL_P_DEF,
            "selected_t0_mode": sel_t0_mode,
            "temp_mode": temp_mode,
            "target_acc": target_acc,
            "w_vis": DEFAULT_W_VIS,
            "full_width_band": True,
            "include_5dv_band": False,
        },
        "inputs_sha256": inputs_sha,
        "counts": {
            "total_joint_rows": len(all_rows),
            "expected_joint_rows": 8 + 4 * 36,
            "mode_selected_rows": len(sel_rows),
            "picked_free": picked_free_cnt,
            "oracle_match_reopt": oracle_match_reopt,
            "oracle_match_post": oracle_match_post,
            "sel_beats_greedy_mvar35": sel_beats_greedy_m35,
            "sel_beats_blind_mvar35": sel_beats_blind_m35,
            "sel_beats_blind_post_mvar35": sel_beats_blind_post_m35,
            "sel_beats_greedy_x25d": sel_beats_greedy_x25d,
            "sa_backend_counts": {
                b: sum(1 for r in all_rows if r.get("sa_backend") == b)
                for b in sorted({str(r.get("sa_backend")) for r in all_rows})
            },
            "exported_rep_layouts": len(exported_layouts),
        },
        "audit_summary": {
            "all_invariant_4p_passed": all_inv4_ok,
            "all_overlap_violations_zero": all_ov_zero,
            "max_kkt_u": max_kkt_u,
            "max_kkt_dh": max_kkt_dh,
            "max_v5_init_rel_err": max(float(r.get("v5_init_rel_err", 0.0)) for r in all_rows),
            "max_v5_reopt_rel_err": max(float(r.get("v5_reopt_rel_err", 0.0)) for r in all_rows),
            "pz_regressed_sa_count": sum(1 for r in all_rows if str(r.get("pz_regressed_sa")).lower() == "true"),
        },
        "aux": aux_summary,
        "exported_layouts": exported_layouts,
    }
    _atomic_write_json(out_dir / "manifest.json", manifest)
    print(
        f"\n[final] COMPLETE in {total_wall:.1f}s "
        f"(s1={stage1_total_sec:.1f}s, sa={sa_total_sec:.1f}s, ev={eval_total_sec:.1f}s) | "
        f"rows={len(all_rows)}/152 | picked_free={picked_free_cnt}/36 | "
        f"oracle_reopt={oracle_match_reopt}/36 | oracle_post={oracle_match_post}/36 | "
        f"vs_blind={sel_beats_blind_m35}/36 | vs_greedy={sel_beats_greedy_m35}/36 | "
        f"inv4={all_inv4_ok} | kkt_u={max_kkt_u:.2e}",
        flush=True,
    )
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="visnotes_fixed_height_final_01 benchmark runner")
    parser.add_argument("--mode", choices=("pre_gate", "final"), required=True)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--budget", type=int, default=DEFAULT_BUDGET)
    parser.add_argument("--t-outer", type=int, default=3)
    parser.add_argument("--t0-mode", choices=("auto", "heuristic", "warm_5pct"), default="auto")
    parser.add_argument("--seed", type=int, default=0, help="Seed for pre_gate mode.")
    parser.add_argument("--resume", action="store_true", default=True)
    parser.add_argument("--no-resume", dest="resume", action="store_false")
    parser.add_argument("--allow-dirty", action="store_true")
    parser.add_argument("--skip-aux", action="store_true")
    args = parser.parse_args(argv)

    out_dir = args.out_dir.resolve()
    if args.mode == "pre_gate":
        return run_pre_gate(out_dir, budget=args.budget, seed=args.seed)
    return run_final_benchmark(
        out_dir,
        budget=args.budget,
        t_outer=args.t_outer,
        t0_mode=args.t0_mode,
        resume=args.resume,
        allow_dirty=args.allow_dirty,
        skip_aux=args.skip_aux,
    )


if __name__ == "__main__":
    raise SystemExit(main())
