#!/usr/bin/env python3
"""Exp A runner for visnotes_fixed_height_gap_01 (post-hoc fixed-height & gap redistribution).

Strictly reads ONLY seed0 layouts from results/experiments/visnotes_goldilocks_bench_01/layouts/
(verified single commit db66102b; never mixes rev6_final_01/stage1_cache).
Evaluates 8 public datasets x 4 methods x 6 height regimes x 3 reference heights
(H_ref, H_greedy, H_floor), a WF hyperparameter grid (beta_pil x beta_reg) with
explicit eval_tier provenance, and a continuous s-factor sweep.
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

from experiments.visnotes_fixed_height_gap_01.fixed_height_core import (
    BENCH_COMMIT,
    BENCH_DATASETS,
    BENCH_DIR,
    BENCH_METHODS,
    DEFAULT_ALPHA_MAX,
    DEFAULT_ALPHA_MIN,
    DEFAULT_BETA_PIL_GRID,
    DEFAULT_BETA_REG_GRID,
    audit_invariant_4_prime,
    build_layout_context,
    compute_congestion_at_delta_eff,
    compute_height_references,
    compute_s_factor,
    evaluate_gap_layout_metrics,
    solve_normalized_water_filling,
)
from experiments.visnotes_visibility import canonical_z_step, extract_layers

EXPERIMENT_ID = "visnotes_fixed_height_gap_01"
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / EXPERIMENT_ID

# Representative WF grid corners evaluated with full MVAR@35/CVR80/SOP50 metrics.
FULL_EVAL_WF_POINTS: frozenset[tuple[float, float]] = frozenset(
    {
        (0.0, 0.0),
        (0.25, 0.0),
        (0.25, 1.0),
        (1.0, 0.5),
        (2.0, 2.0),
    }
)

BASE_SWEEP_GRID: tuple[float, ...] = (
    0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0,
)

PER_CASE_COLUMNS: tuple[str, ...] = (
    "dataset",
    "method",
    "seed",
    "height_regime",
    "ref_kind",
    "source_spacing_mode",
    "beta_pil",
    "beta_reg",
    "k_ref",
    "num_layers",
    "used_layers",
    "empty_layer_count",
    "delta_ref",
    "H_ref",
    "H_greedy",
    "H_floor",
    "expected_total_height_phys",
    "actual_total_height_phys",
    "s_factor",
    "delta_eff_mean",
    "u_min",
    "u_max",
    "gap_min",
    "gap_max",
    "gap_ratio_max_min",
    "at_lo_count",
    "at_hi_count",
    "kkt_u_max_residual",
    "kkt_dh_max_residual",
    "omega_asym_total",
    "occlusion_nonzero_gaps",
    "max_norm_occ",
    "window_crossing_total",
    "crossing_nonzero_gaps",
    "max_norm_xing",
    "mvar_35",
    "mvar_worst_35",
    "mvar_aw_35",
    "cvr80_35",
    "sop50_35",
    "sop50_ratio_35",
    "sop50_worst_az_35",
    "mvar_18",
    "mvar_worst_18",
    "mvar_aw_18",
    "cvr80_18",
    "sop50_18",
    "sop50_ratio_18",
    "band_5dv",
    "mvar_band_5dv",
    "mvar_band_5dv_weighted",
    "mvar_band_5dv_densest",
    "mvar_band_5dv_windows",
    "band_020h",
    "mvar_band_020h",
    "mvar_band_020h_weighted",
    "mvar_band_020h_densest",
    "mvar_band_020h_windows",
    "x2d",
    "x25d",
    "x25d_w5",
    "x25d_band_5dv",
    "x25d_band_020h",
    "b_int",
    "b_unit_h",
    "b_phys",
    "pillar_ink_length_35",
    "contour_ink_length_35",
    "ink_ratio_35",
    "projected_mean_pillar_len",
    "median_face_area",
    "sqrt_medA_over_dz_cot35",
    "penetration_inclusive",
    "penetration_strict",
    "penetration_boundary",
    "overlap_violation_count",
    "height_order_violation_count",
    "invariant_4p_passed",
    "invariant_4p_violations",
    "layout_json_path",
    "eval_seconds",
)

WF_GRID_COLUMNS: tuple[str, ...] = (
    "dataset",
    "method",
    "seed",
    "ref_kind",
    "num_layers",
    "s_factor",
    "delta_eff",
    "beta_pil",
    "beta_reg",
    "eval_tier",
    "u_min",
    "u_max",
    "gap_min",
    "gap_max",
    "gap_ratio_max_min",
    "at_lo_count",
    "at_hi_count",
    "objective_u",
    "objective_dh",
    "kkt_u_max_residual",
    "kkt_dh_max_residual",
    "b_int",
    "b_unit_h",
    "b_phys",
    "ink_ratio_35",
    "projected_mean_pillar_len",
    "mvar_35",
    "mvar_aw_35",
    "cvr80_35",
    "sop50_35",
    "sop50_ratio_35",
)

SWEEP_COLUMNS: tuple[str, ...] = (
    "dataset",
    "method",
    "seed",
    "spacing_kind",
    "s_factor",
    "s_tag",
    "delta_ref",
    "delta_eff_mean",
    "total_height_phys",
    "num_layers",
    "mvar_35",
    "mvar_aw_35",
    "cvr80_35",
    "sop50_35",
    "sop50_ratio_35",
    "mvar_18",
    "cvr80_18",
    "sop50_18",
    "mvar_band_5dv",
    "mvar_band_020h",
    "x25d",
    "x25d_w5",
    "x25d_band_5dv",
    "x25d_band_020h",
    "b_int",
    "b_unit_h",
    "b_phys",
    "ink_ratio_35",
    "projected_mean_pillar_len",
    "sqrt_medA_over_dz_cot35",
    "penetration_inclusive",
)


def _sha256_file(path: Path) -> str:
    h = sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def _atomic_write_csv(path: Path, columns: tuple[str, ...], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(columns), extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    os.replace(tmp, path)


def _git_info() -> dict[str, Any]:
    try:
        commit = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=str(ROOT), text=True, stderr=subprocess.DEVNULL
        ).strip()
        branch = subprocess.check_output(
            ["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=str(ROOT), text=True, stderr=subprocess.DEVNULL
        ).strip()
        status = subprocess.check_output(
            ["git", "status", "--short"], cwd=str(ROOT), text=True, stderr=subprocess.DEVNULL
        ).splitlines()
        dirty_files = [ln for ln in status if ln.strip()]
        return {
            "git_commit": commit,
            "git_branch": branch,
            "git_dirty": bool(dirty_files),
            "git_dirty_files": dirty_files,
        }
    except Exception as exc:  # pragma: no cover - fallback when git unavailable
        return {
            "git_commit": "unknown",
            "git_branch": "unknown",
            "git_dirty": None,
            "git_dirty_files": [str(exc)],
        }


def _rel_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT)).replace("\\", "/")
    except ValueError:
        return str(path.resolve()).replace("\\", "/")


def _verify_bench_manifest(bench_dir: Path) -> dict[str, Any]:
    manifest_path = bench_dir / "manifest.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Bench manifest not found: {manifest_path}")
    bench_manifest = json.loads(manifest_path.read_text(encoding="utf-8-sig"))
    bench_commit = str(bench_manifest.get("git_commit", ""))
    if not bench_commit.startswith(BENCH_COMMIT[:8]):
        raise RuntimeError(
            f"Single-commit guard failed: expected bench commit {BENCH_COMMIT[:8]}, got {bench_commit!r}."
        )
    return {
        "manifest_path": _rel_path(manifest_path),
        "manifest_sha256": _sha256_file(manifest_path),
        "bench_git_commit": bench_commit,
        "bench_git_dirty": bench_manifest.get("git_dirty"),
    }


def _build_output_layout(
    src_data: dict[str, Any],
    *,
    height_mode: str,
    ref_kind: str,
    delta_ref: float,
    k_ref: int,
    s_factor: float,
    delta_eff: float,
    layer_heights: list[float],
    expected_total_height_phys: float,
    inv_audit: dict[str, Any],
    wf_result: dict[str, Any] | None = None,
    cong_stats: dict[str, Any] | None = None,
    source_layout_path: str,
    source_spacing_mode: str,
) -> dict[str, Any]:
    """Build layout JSON preserving z_step_ratio=delta_ref and updating layer_heights + height_mode."""
    out = dict(src_data)
    out["layer_heights"] = [float(h) for h in layer_heights]
    out["height_mode"] = height_mode

    src_zsp = src_data.get("z_spacing")
    z_sp = dict(src_zsp) if isinstance(src_zsp, dict) else {}
    z_sp["mode"] = height_mode
    z_sp["height_mode"] = height_mode
    z_sp["ref_kind"] = ref_kind
    z_sp["source_spacing_mode"] = source_spacing_mode
    z_sp["z_step_ratio"] = float(delta_ref)  # Preserved canonical reference step
    z_sp["k_ref"] = int(k_ref)
    z_sp["s_factor"] = float(s_factor)
    z_sp["delta_eff"] = float(delta_eff)
    z_sp["expected_total_height_phys"] = float(expected_total_height_phys)
    z_sp["actual_total_height_phys"] = float(inv_audit["actual_total_height"])
    z_sp["total_height"] = float(inv_audit["actual_total_height_unit"])
    z_sp["source_layout_path"] = source_layout_path
    if wf_result is not None:
        z_sp.update(
            {
                "u": list(wf_result["u"]),
                "delta_h": list(wf_result["delta_h"]),
                "delta_min": float(wf_result["alpha_min"]),
                "delta_max": float(wf_result["alpha_max"]),
                "beta_pil": float(wf_result["beta_pil"]),
                "beta_reg": float(wf_result["beta_reg"]),
                "nu_u": float(wf_result["nu_u"]),
                "nu_dh": float(wf_result["nu_dh"]),
                "objective_u": float(wf_result["objective_u"]),
                "objective_dh": float(wf_result["objective_dh"]),
                "kkt_residual": dict(wf_result["kkt_u"]),
                "kkt_residual_dh": dict(wf_result["kkt_dh"]),
                "at_lo_count": int(wf_result["at_lo_count"]),
                "at_hi_count": int(wf_result["at_hi_count"]),
            }
        )
    if cong_stats is not None:
        z_sp.update(
            {
                "congestion": list(cong_stats["congestion"]),
                "pillars": list(cong_stats["pillars"]),
                "occlusion_density": list(cong_stats["occlusion_density"]),
                "piercing_density": list(cong_stats["piercing_density"]),
                "layer_density": list(cong_stats["layer_density"]),
                "crossing_density": list(cong_stats["crossing_density"]),
                "omega_asym_total": float(cong_stats["omega_asym_total"]),
                "window_crossing_total": float(cong_stats["window_crossing_total"]),
            }
        )
    z_sp["invariant_4_prime"] = dict(inv_audit)
    out["z_spacing"] = z_sp
    return out


def _build_sweep_points(
    s_ref: float,
    s_greedy: float,
    s_floor: float,
) -> list[tuple[float, str]]:
    """Construct deduplicated sorted sweep points covering [min(s*, 1.0), max(s*, 1.0)]."""
    named: list[tuple[float, str]] = [
        (float(s_ref), "s_ref"),
        (float(s_greedy), "s_greedy"),
        (float(s_floor), "s_floor"),
        (1.0, "1x"),
    ]
    lo = min(s for s, _ in named)
    hi = max(s for s, _ in named)
    candidates: list[tuple[float, str]] = list(named)
    for g in BASE_SWEEP_GRID:
        if lo - 1e-6 <= g <= hi + 1e-6:
            candidates.append((float(g), f"{g:g}x"))
    candidates.sort(key=lambda item: (item[0], 0 if item[1] in ("s_ref", "s_greedy", "s_floor") else 1))
    merged: list[tuple[float, str]] = []
    for s_val, tag in candidates:
        if not merged or abs(s_val - merged[-1][0]) > 1e-4:
            merged.append((s_val, tag))
        elif tag in ("s_ref", "s_greedy", "s_floor"):
            prev_s, prev_tag = merged[-1]
            if tag not in prev_tag:
                merged[-1] = (prev_s, f"{prev_tag}+{tag}")
    return merged


def _make_per_case_row(
    *,
    dataset: str,
    method: str,
    height_regime: str,
    ref_kind: str,
    source_spacing_mode: str,
    beta_pil: float | None,
    beta_reg: float | None,
    k_ref: int,
    refs: dict[str, float],
    metrics: dict[str, Any],
    inv_audit: dict[str, Any],
    wf_result: dict[str, Any] | None,
    cong_stats: dict[str, Any] | None,
    layout_json_path: str,
    eval_seconds: float,
) -> dict[str, Any]:
    return {
        "dataset": dataset,
        "method": method,
        "seed": 0,
        "height_regime": height_regime,
        "ref_kind": ref_kind,
        "source_spacing_mode": source_spacing_mode,
        "beta_pil": "" if beta_pil is None else float(beta_pil),
        "beta_reg": "" if beta_reg is None else float(beta_reg),
        "k_ref": int(k_ref),
        "num_layers": int(metrics["num_layers"]),
        "used_layers": int(metrics["used_layers"]),
        "empty_layer_count": int(metrics["empty_layer_count"]),
        "delta_ref": float(refs["delta_ref"]),
        "H_ref": float(refs["H_ref"]),
        "H_greedy": float(refs["H_greedy"]),
        "H_floor": float(refs["H_floor"]),
        "expected_total_height_phys": float(inv_audit["expected_total_height"]),
        "actual_total_height_phys": float(inv_audit["actual_total_height"]),
        "s_factor": float(inv_audit["s_factor"]),
        "delta_eff_mean": float(metrics["delta_eff_mean"]),
        "u_min": float(inv_audit["u_min"]),
        "u_max": float(inv_audit["u_max"]),
        "gap_min": float(inv_audit["gap_min"]),
        "gap_max": float(inv_audit["gap_max"]),
        "gap_ratio_max_min": float(inv_audit["gap_ratio_max_min"]),
        "at_lo_count": "" if wf_result is None else int(wf_result["at_lo_count"]),
        "at_hi_count": "" if wf_result is None else int(wf_result["at_hi_count"]),
        "kkt_u_max_residual": "" if inv_audit["kkt_u_max_residual"] is None else float(inv_audit["kkt_u_max_residual"]),
        "kkt_dh_max_residual": "" if inv_audit["kkt_dh_max_residual"] is None else float(inv_audit["kkt_dh_max_residual"]),
        "omega_asym_total": "" if cong_stats is None else float(cong_stats["omega_asym_total"]),
        "occlusion_nonzero_gaps": "" if cong_stats is None else int(cong_stats["occlusion_nonzero_gaps"]),
        "max_norm_occ": "" if cong_stats is None else float(cong_stats["max_norm_occ"]),
        "window_crossing_total": "" if cong_stats is None else float(cong_stats["window_crossing_total"]),
        "crossing_nonzero_gaps": "" if cong_stats is None else int(cong_stats["crossing_nonzero_gaps"]),
        "max_norm_xing": "" if cong_stats is None else float(cong_stats["max_norm_xing"]),
        **{k: metrics[k] for k in (
            "mvar_35", "mvar_worst_35", "mvar_aw_35", "cvr80_35", "sop50_35", "sop50_ratio_35", "sop50_worst_az_35",
            "mvar_18", "mvar_worst_18", "mvar_aw_18", "cvr80_18", "sop50_18", "sop50_ratio_18",
            "band_5dv", "mvar_band_5dv", "mvar_band_5dv_weighted", "mvar_band_5dv_densest", "mvar_band_5dv_windows",
            "band_020h", "mvar_band_020h", "mvar_band_020h_weighted", "mvar_band_020h_densest", "mvar_band_020h_windows",
            "x2d", "x25d", "x25d_w5", "x25d_band_5dv", "x25d_band_020h",
            "b_int", "b_unit_h", "b_phys", "pillar_ink_length_35", "contour_ink_length_35", "ink_ratio_35",
            "projected_mean_pillar_len", "median_face_area", "sqrt_medA_over_dz_cot35",
            "penetration_inclusive", "penetration_strict", "penetration_boundary",
            "overlap_violation_count", "height_order_violation_count",
        )},
        "invariant_4p_passed": bool(inv_audit["passed"]),
        "invariant_4p_violations": "; ".join(inv_audit["violations"]),
        "layout_json_path": layout_json_path,
        "eval_seconds": float(eval_seconds),
    }


def run_dataset(
    dataset: str,
    *,
    bench_dir: Path,
    out_dir: Path,
    skip_sweep: bool = False,
    skip_wf_grid: bool = False,
    skip_band_in_sweep: bool = False,
) -> dict[str, Any]:
    ds_t0 = time.perf_counter()
    ds_dir = bench_dir / "layouts" / dataset
    if not ds_dir.is_dir():
        raise FileNotFoundError(f"Dataset layout dir missing: {ds_dir}")

    loaded: dict[str, dict[str, Any]] = {}
    input_hashes: dict[str, str] = {}
    input_rel_paths: dict[str, str] = {}
    method_ks: dict[str, int] = {}
    k_ref: int | None = None

    for method in BENCH_METHODS:
        p = ds_dir / f"{method}_seed0.json"
        if not p.is_file():
            raise FileNotFoundError(f"Missing required seed0 layout: {p}")
        data = json.loads(p.read_text(encoding="utf-8-sig"))
        z = extract_layers(data)
        k_val = int(z.max()) + 1 if len(z) else 0
        loaded[method] = data
        input_hashes[method] = _sha256_file(p)
        input_rel_paths[method] = _rel_path(p)
        method_ks[method] = k_val
        zsp = data.get("z_spacing", {})
        if isinstance(zsp, dict) and zsp.get("k_ref") is not None:
            k_cur = int(zsp["k_ref"])
            if k_ref is None:
                k_ref = k_cur
            elif k_ref != k_cur:
                raise RuntimeError(f"Inconsistent k_ref in {dataset}: {k_ref} vs {k_cur} ({method}).")

    if k_ref is None:
        raise RuntimeError(f"Could not determine k_ref for dataset {dataset}.")
    refs = compute_height_references(k_ref, method_ks)
    delta_ref = refs["delta_ref"]
    h_ref = refs["H_ref"]

    # Validate source z_step_ratio matches canonical_z_step(k_ref).
    for method, data in loaded.items():
        zsp = data.get("z_spacing", {})
        if isinstance(zsp, dict) and zsp.get("z_step_ratio") is not None:
            obs = float(zsp["z_step_ratio"])
            if not math.isclose(obs, delta_ref, rel_tol=1e-9, abs_tol=1e-12):
                raise RuntimeError(
                    f"Source z_step_ratio mismatch for {dataset}/{method}: {obs} != {delta_ref}"
                )

    per_case_rows: list[dict[str, Any]] = []
    wf_grid_rows: list[dict[str, Any]] = []
    sweep_rows: list[dict[str, Any]] = []
    audits: list[dict[str, Any]] = []
    layouts_out_dir = out_dir / "layouts_a" / dataset
    layouts_out_dir.mkdir(parents=True, exist_ok=True)

    for method in BENCH_METHODS:
        data = loaded[method]
        z = extract_layers(data)
        k_val = method_ks[method]
        src_zsp = data.get("z_spacing", {}) if isinstance(data.get("z_spacing"), dict) else {}
        src_mode = str(src_zsp.get("mode", "uniform"))
        ctx = build_layout_context(data, z, delta_ref=delta_ref)
        ref_pz = int(ctx["pen_info"]["inclusive"])
        cong_cache: dict[float, dict[str, Any]] = {}
        metrics_cache: dict[tuple[float, ...], dict[str, Any]] = {}

        def _heights_key(heights_seq: list[float]) -> tuple[float, ...]:
            return tuple(round(float(v), 12) for v in heights_seq)

        def get_metrics_full(heights_seq: list[float]) -> tuple[dict[str, Any], float]:
            hk = _heights_key(heights_seq)
            if hk in metrics_cache:
                return metrics_cache[hk], 0.0
            t_m = time.perf_counter()
            m_val = evaluate_gap_layout_metrics(
                data, z, heights_seq, delta_ref=delta_ref, h_ref=h_ref, ctx=ctx,
            )
            dt_m = time.perf_counter() - t_m
            metrics_cache[hk] = m_val
            return m_val, dt_m

        def get_congestion(d_eff: float, *, allow_saved_1x: bool = False) -> dict[str, Any]:
            if allow_saved_1x and math.isclose(d_eff, delta_ref, rel_tol=1e-9, abs_tol=1e-12):
                saved_c = src_zsp.get("congestion")
                saved_p = src_zsp.get("pillars")
                if (
                    isinstance(saved_c, list)
                    and isinstance(saved_p, list)
                    and len(saved_c) == max(0, k_val - 1)
                    and len(saved_p) == max(0, k_val - 1)
                ):
                    occ_d = src_zsp.get("occlusion_density", [])
                    xing_d = src_zsp.get("crossing_density", [])
                    return {
                        "num_layers": k_val,
                        "delta_eff": float(d_eff),
                        "pillars": [int(round(v)) for v in saved_p],
                        "congestion": [float(v) for v in saved_c],
                        "occlusion_raw": [],
                        "occlusion_density": [float(v) for v in occ_d],
                        "occlusion_nonzero_gaps": sum(1 for v in occ_d if float(v) > 0.0),
                        "omega_asym_total": float(src_zsp.get("omega_asym_total", 0.0)),
                        "piercing_raw": [],
                        "piercing_density": [float(v) for v in src_zsp.get("piercing_density", [])],
                        "layer_density_raw": [],
                        "layer_density": [float(v) for v in src_zsp.get("layer_density", [])],
                        "crossing_raw": [],
                        "crossing_density": [float(v) for v in xing_d],
                        "crossing_nonzero_gaps": sum(1 for v in xing_d if float(v) > 0.0),
                        "window_crossing_total": float(src_zsp.get("window_crossing_total", 0.0)),
                        "max_norm_occ": max((float(v) for v in occ_d), default=0.0),
                        "max_norm_xing": max((float(v) for v in xing_d), default=0.0),
                        "crossing_table_seconds": 0.0,
                        "elapsed_seconds": 0.0,
                    }
            key = round(float(d_eff), 12)
            if key not in cong_cache:
                cong_cache[key] = compute_congestion_at_delta_eff(
                    data, z, delta_eff=float(d_eff), num_layers=k_val,
                )
            return cong_cache[key]

        def record_regime(
            *,
            height_regime: str,
            ref_kind: str,
            s_factor: float,
            delta_eff: float,
            expected_h_phys: float,
            heights: list[float],
            wf_res: dict[str, Any] | None = None,
            cong_st: dict[str, Any] | None = None,
            beta_pil: float | None = None,
            beta_reg: float | None = None,
        ) -> dict[str, Any]:
            metrics, elapsed = get_metrics_full(heights)
            inv_audit = audit_invariant_4_prime(
                height_mode=height_regime,
                layers=z,
                layer_heights=heights,
                delta_ref=delta_ref,
                expected_total_height_phys=expected_h_phys,
                s_factor=s_factor,
                overlap_violation_count=metrics["overlap_violation_count"],
                penetration_inclusive=metrics["penetration_inclusive"],
                reference_penetration_inclusive=ref_pz,
                b_int=metrics["b_int"],
                b_unit_h=metrics["b_unit_h"],
                b_phys=metrics["b_phys"],
                wf_result=wf_res,
            )
            out_path = layouts_out_dir / f"{method}__{height_regime}__{ref_kind}.json"
            out_rel = _rel_path(out_path)
            payload = _build_output_layout(
                data,
                height_mode=height_regime,
                ref_kind=ref_kind,
                delta_ref=delta_ref,
                k_ref=k_ref,
                s_factor=s_factor,
                delta_eff=delta_eff,
                layer_heights=heights,
                expected_total_height_phys=expected_h_phys,
                inv_audit=inv_audit,
                wf_result=wf_res,
                cong_stats=cong_st,
                source_layout_path=input_rel_paths[method],
                source_spacing_mode=src_mode,
            )
            _atomic_write_text(out_path, json.dumps(payload, ensure_ascii=False))
            audits.append(
                {
                    "dataset": dataset,
                    "method": method,
                    "height_regime": height_regime,
                    "ref_kind": ref_kind,
                    **inv_audit,
                }
            )
            per_case_rows.append(
                _make_per_case_row(
                    dataset=dataset,
                    method=method,
                    height_regime=height_regime,
                    ref_kind=ref_kind,
                    source_spacing_mode=src_mode,
                    beta_pil=beta_pil,
                    beta_reg=beta_reg,
                    k_ref=k_ref,
                    refs=refs,
                    metrics=metrics,
                    inv_audit=inv_audit,
                    wf_result=wf_res,
                    cong_stats=cong_st,
                    layout_json_path=out_rel,
                    eval_seconds=elapsed,
                )
            )
            return metrics

        native_h_phys = float(max(0, k_val - 1)) * delta_ref
        # (1) fixed_step_uniform
        h_unif_1x = np.arange(k_val, dtype=np.float64).tolist()
        record_regime(
            height_regime="fixed_step_uniform",
            ref_kind="native",
            s_factor=1.0,
            delta_eff=delta_ref,
            expected_h_phys=native_h_phys,
            heights=h_unif_1x,
        )

        # (2) within_stack_adaptive (preserves saved bench_01 layer_heights verbatim)
        saved_lh = data.get("layer_heights")
        if isinstance(saved_lh, list) and len(saved_lh) >= k_val:
            h_adapt_saved = [float(v) for v in saved_lh[:k_val]]
        else:
            h_adapt_saved = list(h_unif_1x)
        record_regime(
            height_regime="within_stack_adaptive",
            ref_kind="native",
            s_factor=1.0,
            delta_eff=delta_ref,
            expected_h_phys=native_h_phys,
            heights=h_adapt_saved,
            beta_pil=None if src_zsp.get("beta_pil") is None else float(src_zsp["beta_pil"]),
            beta_reg=None if src_zsp.get("beta_reg") is None else float(src_zsp["beta_reg"]),
        )

        # (3) viewer_fallback_step (canonical_z_step(K))
        d_fb = float(canonical_z_step(k_val))
        s_fb = float(d_fb / delta_ref) if k_val >= 2 else 1.0
        h_fb = (np.arange(k_val, dtype=np.float64) * s_fb).tolist()
        exp_fb_phys = float(max(0, k_val - 1)) * d_fb if k_val >= 2 else 0.0
        record_regime(
            height_regime="viewer_fallback_step",
            ref_kind="viewer_fallback",
            s_factor=s_fb,
            delta_eff=d_fb if k_val >= 2 else delta_ref,
            expected_h_phys=exp_fb_phys,
            heights=h_fb,
        )

        # Precompute congestion at 1x for normalized_fh_wf_1x (and reused for sweep).
        cong_1x = get_congestion(delta_ref, allow_saved_1x=True)
        wf_1x_unit = solve_normalized_water_filling(
            cong_1x["congestion"],
            cong_1x["pillars"],
            s_factor=1.0,
            alpha_min=DEFAULT_ALPHA_MIN,
            alpha_max=DEFAULT_ALPHA_MAX,
            beta_pil=0.25,
            beta_reg=0.0,
        )

        # (4)-(6) Cross-layout fixed-height regimes across H_ref, H_greedy, H_floor
        for ref_kind in ("H_ref", "H_greedy", "H_floor"):
            tgt_h = float(refs[ref_kind])
            sc = compute_s_factor(k_val, tgt_h, delta_ref)
            s_val = float(sc["s_factor"])
            d_eff = float(sc["delta_eff"])
            exp_h = float(sc["expected_total_height_phys"])

            # (4) cross_layout_fixed_height_uniform
            h_unif_s = (np.arange(k_val, dtype=np.float64) * s_val).tolist()
            record_regime(
                height_regime="cross_layout_fixed_height_uniform",
                ref_kind=ref_kind,
                s_factor=s_val,
                delta_eff=d_eff,
                expected_h_phys=exp_h,
                heights=h_unif_s,
            )

            # (5) normalized_fh_wf_1x (uses delta_ref congestion, normalized u scaled by s)
            wf_1x_s = solve_normalized_water_filling(
                cong_1x["congestion"],
                cong_1x["pillars"],
                s_factor=s_val,
                alpha_min=DEFAULT_ALPHA_MIN,
                alpha_max=DEFAULT_ALPHA_MAX,
                beta_pil=0.25,
                beta_reg=0.0,
            )
            record_regime(
                height_regime="normalized_fh_wf_1x",
                ref_kind=ref_kind,
                s_factor=s_val,
                delta_eff=d_eff,
                expected_h_phys=exp_h,
                heights=wf_1x_s["layer_heights"],
                wf_res=wf_1x_s,
                cong_st=cong_1x,
                beta_pil=0.25,
                beta_reg=0.0,
            )

            # (6) normalized_fh_wf_deff (rebuilds congestion & crossing table at delta_eff)
            cong_deff = get_congestion(d_eff, allow_saved_1x=False)
            wf_deff = solve_normalized_water_filling(
                cong_deff["congestion"],
                cong_deff["pillars"],
                s_factor=s_val,
                alpha_min=DEFAULT_ALPHA_MIN,
                alpha_max=DEFAULT_ALPHA_MAX,
                beta_pil=0.25,
                beta_reg=0.0,
            )
            rep_metrics = record_regime(
                height_regime="normalized_fh_wf_deff",
                ref_kind=ref_kind,
                s_factor=s_val,
                delta_eff=d_eff,
                expected_h_phys=exp_h,
                heights=wf_deff["layer_heights"],
                wf_res=wf_deff,
                cong_st=cong_deff,
                beta_pil=0.25,
                beta_reg=0.0,
            )

            # WF hyperparameter grid: fast_probe for all 20 pts, full MVAR/CVR80/SOP50 on 5 rep pts.
            if not skip_wf_grid:
                contour_ink_35 = float(ctx["contour_ink_by_elev"][ctx["elevation_primary"]])
                cos35 = math.cos(math.radians(ctx["elevation_primary"]))
                n_shared = int(ctx["n_shared_pillars"])
                b_int = float(ctx["b_int"])
                for bp in DEFAULT_BETA_PIL_GRID:
                    for br in DEFAULT_BETA_REG_GRID:
                        is_rep = (float(bp), float(br)) in FULL_EVAL_WF_POINTS
                        if (float(bp), float(br)) == (0.25, 0.0):
                            wf_g = wf_deff
                            m_g = {
                                "b_unit_h": rep_metrics["b_unit_h"],
                                "b_phys": rep_metrics["b_phys"],
                                "ink_ratio_35": rep_metrics["ink_ratio_35"],
                                "projected_mean_pillar_len": rep_metrics["projected_mean_pillar_len"],
                                "mvar_35": rep_metrics["mvar_35"],
                                "mvar_aw_35": rep_metrics["mvar_aw_35"],
                                "cvr80_35": rep_metrics["cvr80_35"],
                                "sop50_35": rep_metrics["sop50_35"],
                                "sop50_ratio_35": rep_metrics["sop50_ratio_35"],
                            }
                            tier = "full_primary"
                        else:
                            wf_g = solve_normalized_water_filling(
                                cong_deff["congestion"],
                                cong_deff["pillars"],
                                s_factor=s_val,
                                alpha_min=DEFAULT_ALPHA_MIN,
                                alpha_max=DEFAULT_ALPHA_MAX,
                                beta_pil=float(bp),
                                beta_reg=float(br),
                            )
                            if is_rep:
                                hk_g = _heights_key(wf_g["layer_heights"])
                                if hk_g in metrics_cache:
                                    full_g = metrics_cache[hk_g]
                                else:
                                    full_g = evaluate_gap_layout_metrics(
                                        data,
                                        z,
                                        wf_g["layer_heights"],
                                        delta_ref=delta_ref,
                                        h_ref=h_ref,
                                        ctx=ctx,
                                        include_secondary_elev=False,
                                        include_band_metrics=False,
                                        include_crossings=False,
                                    )
                                m_g = {
                                    "b_unit_h": full_g["b_unit_h"],
                                    "b_phys": full_g["b_phys"],
                                    "ink_ratio_35": full_g["ink_ratio_35"],
                                    "projected_mean_pillar_len": full_g["projected_mean_pillar_len"],
                                    "mvar_35": full_g["mvar_35"],
                                    "mvar_aw_35": full_g["mvar_aw_35"],
                                    "cvr80_35": full_g["cvr80_35"],
                                    "sop50_35": full_g["sop50_35"],
                                    "sop50_ratio_35": full_g["sop50_ratio_35"],
                                }
                                tier = "full_vis35"
                            else:
                                # Fast probe: exact pillar/ink/KKT metrics from gap_pillars dot dh.
                                dh_arr = np.asarray(wf_g["delta_h"], dtype=np.float64)
                                b_unit_h = float(np.dot(ctx["gap_pillars"].astype(np.float64), dh_arr))
                                b_phys = b_unit_h * delta_ref
                                p_ink = b_phys * cos35
                                ink_r = (p_ink / contour_ink_35) if contour_ink_35 > 0.0 else 0.0
                                proj_m = (p_ink / n_shared) if n_shared > 0 else 0.0
                                m_g = {
                                    "b_unit_h": b_unit_h,
                                    "b_phys": b_phys,
                                    "ink_ratio_35": ink_r,
                                    "projected_mean_pillar_len": proj_m,
                                    "mvar_35": "",
                                    "mvar_aw_35": "",
                                    "cvr80_35": "",
                                    "sop50_35": "",
                                    "sop50_ratio_35": "",
                                }
                                tier = "fast_probe"
                        wf_grid_rows.append(
                            {
                                "dataset": dataset,
                                "method": method,
                                "seed": 0,
                                "ref_kind": ref_kind,
                                "num_layers": k_val,
                                "s_factor": s_val,
                                "delta_eff": d_eff,
                                "beta_pil": float(bp),
                                "beta_reg": float(br),
                                "eval_tier": tier,
                                "u_min": float(wf_g["u_min"]),
                                "u_max": float(wf_g["u_max"]),
                                "gap_min": float(wf_g["gap_min"]),
                                "gap_max": float(wf_g["gap_max"]),
                                "gap_ratio_max_min": float(wf_g["gap_ratio_max_min"]),
                                "at_lo_count": int(wf_g["at_lo_count"]),
                                "at_hi_count": int(wf_g["at_hi_count"]),
                                "objective_u": float(wf_g["objective_u"]),
                                "objective_dh": float(wf_g["objective_dh"]),
                                "kkt_u_max_residual": float(wf_g["kkt_u"]["max_residual"]),
                                "kkt_dh_max_residual": float(wf_g["kkt_dh"]["max_residual"]),
                                "b_int": b_int,
                                **m_g,
                            }
                        )

        # Continuous s sweep (uniform & normalized_wf_1x)
        if not skip_sweep:
            s_ref = float(compute_s_factor(k_val, refs["H_ref"], delta_ref)["s_factor"])
            s_greedy = float(compute_s_factor(k_val, refs["H_greedy"], delta_ref)["s_factor"])
            s_floor = float(compute_s_factor(k_val, refs["H_floor"], delta_ref)["s_factor"])
            sweep_pts = _build_sweep_points(s_ref, s_greedy, s_floor)
            h_wf_unit = np.asarray(wf_1x_unit["layer_heights_unit_u"], dtype=np.float64)
            h_unif_unit = np.arange(k_val, dtype=np.float64)
            for s_val, s_tag in sweep_pts:
                for sp_kind, h_base in (("uniform", h_unif_unit), ("normalized_wf_1x", h_wf_unit)):
                    h_s = (h_base * float(s_val)).tolist()
                    hk_s = _heights_key(h_s)
                    if hk_s in metrics_cache:
                        sm = metrics_cache[hk_s]
                    elif not skip_band_in_sweep:
                        sm, _ = get_metrics_full(h_s)
                    else:
                        sm = evaluate_gap_layout_metrics(
                            data,
                            z,
                            h_s,
                            delta_ref=delta_ref,
                            h_ref=h_ref,
                            ctx=ctx,
                            include_secondary_elev=True,
                            include_band_metrics=False,
                            include_crossings=True,
                        )
                    sweep_rows.append(
                        {
                            "dataset": dataset,
                            "method": method,
                            "seed": 0,
                            "spacing_kind": sp_kind,
                            "s_factor": float(s_val),
                            "s_tag": s_tag,
                            "delta_ref": delta_ref,
                            "delta_eff_mean": float(sm["delta_eff_mean"]),
                            "total_height_phys": float(sm["total_height_phys"]),
                            "num_layers": k_val,
                            "mvar_35": sm["mvar_35"],
                            "mvar_aw_35": sm["mvar_aw_35"],
                            "cvr80_35": sm["cvr80_35"],
                            "sop50_35": sm["sop50_35"],
                            "sop50_ratio_35": sm["sop50_ratio_35"],
                            "mvar_18": sm["mvar_18"],
                            "cvr80_18": sm["cvr80_18"],
                            "sop50_18": sm["sop50_18"],
                            "mvar_band_5dv": sm["mvar_band_5dv"],
                            "mvar_band_020h": sm["mvar_band_020h"],
                            "x25d": sm["x25d"],
                            "x25d_w5": sm["x25d_w5"],
                            "x25d_band_5dv": sm["x25d_band_5dv"],
                            "x25d_band_020h": sm["x25d_band_020h"],
                            "b_int": sm["b_int"],
                            "b_unit_h": sm["b_unit_h"],
                            "b_phys": sm["b_phys"],
                            "ink_ratio_35": sm["ink_ratio_35"],
                            "projected_mean_pillar_len": sm["projected_mean_pillar_len"],
                            "sqrt_medA_over_dz_cot35": sm["sqrt_medA_over_dz_cot35"],
                            "penetration_inclusive": sm["penetration_inclusive"],
                        }
                    )

    return {
        "dataset": dataset,
        "k_ref": k_ref,
        "refs": refs,
        "method_ks": method_ks,
        "input_paths": input_rel_paths,
        "input_sha256": input_hashes,
        "per_case_rows": per_case_rows,
        "wf_grid_rows": wf_grid_rows,
        "sweep_rows": sweep_rows,
        "audits": audits,
        "elapsed_seconds": time.perf_counter() - ds_t0,
    }


def _load_existing_csv(path: Path) -> list[dict[str, Any]]:
    if not path.is_file():
        return []
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run Exp A (post-hoc fixed-height & normalized gap redistribution) on goldilocks_bench_01 seed0."
    )
    parser.add_argument("--bench-dir", type=Path, default=BENCH_DIR)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument(
        "--datasets",
        nargs="+",
        choices=BENCH_DATASETS,
        default=list(BENCH_DATASETS),
        help="Subset of public 8 datasets to run.",
    )
    parser.add_argument("--resume", action="store_true", help="Skip datasets already present in exp_a_per_case.csv.")
    parser.add_argument("--skip-sweep", action="store_true", help="Skip continuous s-sweep CSV generation.")
    parser.add_argument("--skip-wf-grid", action="store_true", help="Skip beta_pil x beta_reg WF grid CSV.")
    parser.add_argument("--skip-band-in-sweep", action="store_true", help="Skip band MVAR in continuous sweep for speed.")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    started_utc = datetime.now(timezone.utc).isoformat()
    t0 = time.perf_counter()
    args = _parse_args(argv)

    bench_dir = args.bench_dir.resolve()
    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    bench_prov = _verify_bench_manifest(bench_dir)

    per_case_path = out_dir / "exp_a_per_case.csv"
    wf_grid_path = out_dir / "exp_a_wf_grid.csv"
    sweep_path = out_dir / "exp_a_sweep.csv"
    audit_path = out_dir / "exp_a_audit.json"
    manifest_path = out_dir / "manifest.json"

    if args.resume:
        all_per_case = _load_existing_csv(per_case_path)
        all_wf_grid = _load_existing_csv(wf_grid_path)
        all_sweep = _load_existing_csv(sweep_path)
        existing_audit = json.loads(audit_path.read_text(encoding="utf-8")) if audit_path.is_file() else {}
        all_audits: list[dict[str, Any]] = list(existing_audit.get("records", []))
        done_datasets = {row["dataset"] for row in all_per_case if row.get("dataset")}
    else:
        all_per_case = []
        all_wf_grid = []
        all_sweep = []
        all_audits = []
        done_datasets = set()

    existing_manifest = json.loads(manifest_path.read_text(encoding="utf-8")) if (args.resume and manifest_path.is_file()) else {}
    ds_meta: dict[str, Any] = dict(existing_manifest.get("datasets", {}))
    timings: dict[str, float] = dict(existing_manifest.get("timings_seconds", {}))

    for ds in args.datasets:
        if args.resume and ds in done_datasets:
            print(f"[exp_a] skip completed dataset={ds}", flush=True)
            continue
        print(f"[exp_a] start dataset={ds}", flush=True)
        res = run_dataset(
            ds,
            bench_dir=bench_dir,
            out_dir=out_dir,
            skip_sweep=args.skip_sweep,
            skip_wf_grid=args.skip_wf_grid,
            skip_band_in_sweep=args.skip_band_in_sweep,
        )
        # Drop any partial stale rows for this dataset before appending.
        all_per_case = [r for r in all_per_case if r.get("dataset") != ds] + res["per_case_rows"]
        all_wf_grid = [r for r in all_wf_grid if r.get("dataset") != ds] + res["wf_grid_rows"]
        all_sweep = [r for r in all_sweep if r.get("dataset") != ds] + res["sweep_rows"]
        all_audits = [r for r in all_audits if r.get("dataset") != ds] + res["audits"]
        ds_meta[ds] = {
            "k_ref": res["k_ref"],
            "refs": res["refs"],
            "method_ks": res["method_ks"],
            "input_paths": res["input_paths"],
            "input_sha256": res["input_sha256"],
        }
        timings[ds] = float(res["elapsed_seconds"])

        # Atomic incremental checkpoint per dataset so --resume is crash-safe.
        _atomic_write_csv(per_case_path, PER_CASE_COLUMNS, all_per_case)
        if all_wf_grid:
            _atomic_write_csv(wf_grid_path, WF_GRID_COLUMNS, all_wf_grid)
        if all_sweep:
            _atomic_write_csv(sweep_path, SWEEP_COLUMNS, all_sweep)
        n_pass = sum(1 for a in all_audits if a.get("passed"))
        _atomic_write_text(
            audit_path,
            json.dumps(
                {
                    "experiment_id": EXPERIMENT_ID,
                    "total_checked": len(all_audits),
                    "total_passed": n_pass,
                    "total_failed": len(all_audits) - n_pass,
                    "records": all_audits,
                },
                ensure_ascii=False,
                indent=2,
            ),
        )
        print(
            f"[exp_a] done dataset={ds} rows={len(res['per_case_rows'])} "
            f"wf_grid={len(res['wf_grid_rows'])} sweep={len(res['sweep_rows'])} "
            f"elapsed={res['elapsed_seconds']:.2f}s",
            flush=True,
        )

    git = _git_info()
    n_pass = sum(1 for a in all_audits if a.get("passed"))
    manifest = {
        "experiment_id": EXPERIMENT_ID,
        "phase": "exp_a",
        "started_utc": started_utc,
        "finished_utc": datetime.now(timezone.utc).isoformat(),
        "total_elapsed_seconds": time.perf_counter() - t0,
        "source_benchmark": bench_prov,
        **git,
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "shapely": shapely.__version__,
            "geos": shapely.geos_version_string,
            "thread_limits": THREAD_LIMITS,
        },
        "command": sys.argv,
        "parameters": {
            "datasets_requested": list(args.datasets),
            "methods": list(BENCH_METHODS),
            "seed": 0,
            "alpha_min": DEFAULT_ALPHA_MIN,
            "alpha_max": DEFAULT_ALPHA_MAX,
            "beta_pil_grid": list(DEFAULT_BETA_PIL_GRID),
            "beta_reg_grid": list(DEFAULT_BETA_REG_GRID),
            "wf_grid_full_eval_points": [list(pt) for pt in sorted(FULL_EVAL_WF_POINTS)],
            "wf_grid_design": (
                "Full MVAR@35/CVR80/SOP50/MVAR_aw on 5 representative (beta_pil, beta_reg) points; "
                "exact normalized WF + KKT + B_int/B_phys/inkRat fast_probe on remaining 15 points."
            ),
            "h_floor_definition": "max(0, max_method_K - 1) * canonical_z_step(k_ref) (ensures s >= 1.0 for all methods)",
            "skip_sweep": bool(args.skip_sweep),
            "skip_wf_grid": bool(args.skip_wf_grid),
            "skip_band_in_sweep": bool(args.skip_band_in_sweep),
        },
        "audit_summary": {
            "total_checked": len(all_audits),
            "total_passed": n_pass,
            "total_failed": len(all_audits) - n_pass,
        },
        "counts": {
            "per_case_rows": len(all_per_case),
            "wf_grid_rows": len(all_wf_grid),
            "sweep_rows": len(all_sweep),
        },
        "timings_seconds": timings,
        "datasets": ds_meta,
    }
    _atomic_write_text(manifest_path, json.dumps(manifest, ensure_ascii=False, indent=2))
    print(
        f"[exp_a] complete checked={len(all_audits)} passed={n_pass} "
        f"failed={len(all_audits) - n_pass} elapsed={manifest['total_elapsed_seconds']:.2f}s",
        flush=True,
    )
    return 0 if n_pass == len(all_audits) else 1


if __name__ == "__main__":
    raise SystemExit(main())
