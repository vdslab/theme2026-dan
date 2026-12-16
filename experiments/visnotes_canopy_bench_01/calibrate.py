#!/usr/bin/env python3
"""Phase 2 calibration and 2x2 pilot for Canopy-Free + Adaptive Z-Spacing (visnotes_canopy_bench_01).

Runs systematically on the 3 representative public benchmarks:
  - dblp_tvcg        (DBLP-TVCG 2015-2017, |V|=1008, |E|=429, |C|=973, omega=10)
  - marseille_fixed  (Marseilles High School 2013, |V|=137, |E|=126, |C|=2243, omega=34)
  - dblp_tpami_2020  (DBLP-TPAMI 2013-2020, |V|=2054, |E|=947, |C|=21127, omega=45)

Single-threaded BLAS is enforced before importing numerical libraries.
"""

from __future__ import annotations

import argparse
import copy
from datetime import datetime, timezone
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import random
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

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.clique_core_shell import (
    CliqueCoreShellConfig,
    clique_core_shell_layering,
    coerce_canopy_table,
)
from experiments.visnotes_visibility import (
    compare_uniform_vs_adaptive,
    compute_gap_congestion,
    evaluate_visibility,
    extract_overlaps_independent,
    solve_adaptive_z_spacing,
    solve_water_filling,
)
from native.compact_search import DEFAULT_LIBRARY
from solve_layers_compact import (
    MOVES,
    Config,
    NativeSearchV4,
    Objective,
    compact,
    extract_overlaps_strtree,
    finish_stage,
    initial_coloring,
    solve,
)
from solve_layers_tree import prepare_problem

PUBLIC_DATASETS: dict[str, dict[str, Any]] = {
    "dblp_tpami": {
        "display_name": "DBLP-TPAMI (2013-2015)",
        "path": ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami.json",
    },
    "dblp_tor_2020": {
        "display_name": "DBLP-TOR (2013-2020)",
        "path": ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tor_2020.json",
    },
    "dblp_tvcg": {
        "display_name": "DBLP-TVCG (2015-2017)",
        "path": ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tvcg.json",
    },
    "marseille_fixed": {
        "display_name": "Marseilles High School (2013)",
        "path": ROOT / "experiments" / "visnotes_revision_01" / "data" / "marseille_fixed.json",
    },
    "dblp_thms_2023": {
        "display_name": "DBLP-THMS+ (2013-2023)",
        "path": ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_thms_2023.json",
    },
    "dblp_tpami_2020": {
        "display_name": "DBLP-TPAMI (2013-2020)",
        "path": ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami_2020.json",
    },
}

REP3_DATASETS: tuple[str, ...] = ("dblp_tvcg", "marseille_fixed", "dblp_tpami_2020")
OUT_DIR = ROOT / "results" / "experiments" / "visnotes_canopy_bench_01" / "calibration"


def load_dataset(name: str) -> dict[str, Any]:
    path = PUBLIC_DATASETS[name]["path"]
    raw = path.read_bytes()
    data = json.loads(raw.decode("utf-8-sig"))
    overlaps = extract_overlaps_strtree(data)
    indep_overlaps = extract_overlaps_independent(data)
    assert tuple(overlaps) == tuple(indep_overlaps), f"Overlap mismatch on {name}"
    problem = prepare_problem(data, reg=1e-5, overlaps=overlaps)
    dsatur_init = initial_coloring(problem, "dsatur")
    cap = int(dsatur_init.max()) + 1
    return {
        "name": name,
        "display_name": PUBLIC_DATASETS[name]["display_name"],
        "path": str(path.relative_to(ROOT).as_posix()),
        "sha256": sha256(raw).hexdigest(),
        "data": data,
        "overlaps": overlaps,
        "problem": problem,
        "dsatur_init": dsatur_init,
        "cap": cap,
    }


def make_cached_objective(
    ds: dict[str, Any],
    cache: dict[tuple[str, float], tuple[Objective, float]],
    cfg: Config,
) -> tuple[Objective, float]:
    """Build or clone Objective reusing the precomputed native canopy table for (dataset, mu)."""
    key = (ds["name"], float(cfg.canopy_mu))
    if key not in cache:
        t0 = time.perf_counter()
        base_cfg = Config(
            method="anneal",
            objective="hybrid",
            alpha=cfg.alpha,
            gamma=cfg.gamma,
            canopy_weight=1.0,
            canopy_mu=cfg.canopy_mu,
            canopy_eta=0.0,
            canopy_kappa_min=cfg.canopy_kappa_min,
            guided_prob=0.5,
            max_iterations=100,
        )
        base_obj = Objective(
            ds["problem"],
            base_cfg,
            canopy_cap=ds["cap"],
            native_library=DEFAULT_LIBRARY,
        )
        t_build = time.perf_counter() - t0
        cache[key] = (base_obj, t_build)

    base_obj, t_build = cache[key]
    obj = copy.copy(base_obj)
    obj.config = cfg
    obj.canopy_weight = float(cfg.canopy_weight)
    obj.canopy_eta = float(cfg.canopy_eta)
    obj.quadratic_factor = 2.0 * ds["problem"].scale * cfg.alpha
    return obj, t_build


def run_canopy_sa_fast(
    ds: dict[str, Any],
    obj: Objective,
    cfg: Config,
    initial_layers: np.ndarray,
    *,
    cap: int | None = None,
) -> dict[str, Any]:
    """Run NativeSearchV4 directly on a prepared Objective + initial_layers."""
    use_cap = ds["cap"] if cap is None else int(cap)
    init = compact(np.asarray(initial_layers, dtype=np.int64))
    assert int(init.max()) + 1 <= use_cap, f"Initial layers exceed cap {use_cap}"
    native = NativeSearchV4(obj, MOVES, DEFAULT_LIBRARY)
    rng = random.Random(cfg.seed)
    started_at = time.perf_counter()
    init_metrics = obj.metrics(init)
    init_val = obj.reported_value(init_metrics)
    best, stats, value, timed_out = native.run(
        init,
        use_cap,
        cfg.max_iterations,
        0,
        rng,
        started_at,
        None,
        is_warm_start=False,
    )
    layers, stage = finish_stage(
        obj, init, best, value, use_cap, cfg.max_iterations, None, stats, timed_out,
    )
    search_sec = time.perf_counter() - started_at
    return {
        "layers": layers,
        "initial_j_vis": float(init_val),
        "final_j_vis": float(stage["optimized_value"]),
        "metrics": stage["metrics"],
        "trajectory": stage["trajectory"],
        "moves": stage["moves"],
        "guided_moves": stage.get("guided_moves", {}),
        "search_seconds": float(search_sec),
        "iterations": int(stage["iterations"]),
    }


def summarize_vis(vis: dict[str, Any]) -> dict[str, Any]:
    return {
        "K": int(vis["used_layer_count"]),
        "mvar": round(float(vis["mvar"]), 6),
        "mvar_worst": round(float(vis["mvar_worst"]), 6),
        "mvar_aw": round(float(vis["mvar_area_weighted"]), 6),
        "sop50": int(vis["sop50"]),
        "sop50_worst": int(vis["sop50_worst"]),
        "b_phys": round(float(vis["b_phys"]), 3),
        "b_uniform": round(float(vis["b_uniform"]), 3),
        "penetration": int(vis["penetration_count"]),
        "overlap_violations": int(vis["overlap_violation_count"]),
        "total_height": round(float(vis["total_height"]), 6),
    }


def run_baselines(datasets: dict[str, dict[str, Any]], max_iter: int = 20000) -> dict[str, Any]:
    print("\n=== [Stage A] Baselines (Greedy-FirstFit & Legacy-4Dir proj35_4dir_w10) ===", flush=True)
    out: dict[str, Any] = {}
    for name, ds in datasets.items():
        out[name] = {}
        # 1. Greedy-FirstFit (input order, deterministic)
        cfg_g = Config(
            method="greedy-input",
            objective="hybrid",
            alpha=0.25,
            gamma=0.25,
            z_align=False,
            optimize_free_edges=False,
        )
        _, rep_g = solve(ds["data"], cfg_g, overlaps=ds["overlaps"], backend="native", native_library=DEFAULT_LIBRARY)
        layers_g = np.array(rep_g["stages"][-1]["layers"], dtype=np.int64)
        vis_g = evaluate_visibility(ds["data"], layers_g, None, overlaps=ds["overlaps"])
        out[name]["greedy_firstfit"] = {
            **summarize_vis(vis_g),
            "search_seconds": round(float(rep_g["search_seconds"]), 4),
        }

        # 2. Legacy-4Dir (proj35_4dir_w10, seed=0, 20000 iters)
        cfg_l = Config(
            method="anneal",
            objective="hybrid",
            alpha=0.25,
            gamma=0.25,
            z_align=True,
            proj_mode="4dir",
            proj_weight=1.0,
            max_iterations=max_iter,
            seed=0,
        )
        _, rep_l = solve(ds["data"], cfg_l, overlaps=ds["overlaps"], backend="native", native_library=DEFAULT_LIBRARY)
        layers_l = np.array(rep_l["stages"][-1]["layers"], dtype=np.int64)
        vis_l = evaluate_visibility(ds["data"], layers_l, None, overlaps=ds["overlaps"])
        out[name]["legacy_4dir"] = {
            **summarize_vis(vis_l),
            "preprocessing_seconds": round(float(rep_l["preprocessing_seconds"]), 4),
            "search_seconds": round(float(rep_l["search_seconds"]), 4),
        }
        print(
            f"  {name:16s} | Greedy: K={vis_g['used_layer_count']:2d} MVAR={vis_g['mvar']:.5f} SOP50={vis_g['sop50']:3d} B={vis_g['b_phys']:7.1f} P={vis_g['penetration_count']:4d}"
            f" | Legacy-4Dir: K={vis_l['used_layer_count']:2d} MVAR={vis_l['mvar']:.5f} SOP50={vis_l['sop50']:3d} B={vis_l['b_phys']:7.1f} P={vis_l['penetration_count']:4d} ({rep_l['search_seconds']:.2f}s)",
            flush=True,
        )
    return out


def run_stage1_sweep(
    datasets: dict[str, dict[str, Any]],
    obj_cache: dict[tuple[str, float], tuple[Objective, float]],
    baselines: dict[str, Any],
    max_iter: int = 10000,
) -> tuple[dict[str, Any], dict[str, np.ndarray]]:
    print(f"\n=== [Stage B] Stage-1 Canopy-Free Parameter Sweep (iters={max_iter}, seed=0) ===", flush=True)
    # Candidate grid: structured one-factor-at-a-time + promising combinations
    configs_to_test: list[dict[str, Any]] = [
        # Lambda sweep (at mu=0.5, eta=0.0, gamma=0.25, p_def=0.5)
        {"tag": "lam0.5_mu0.5_e0_g0.25_p0.5", "lam": 0.5, "mu": 0.5, "eta": 0.0, "gamma": 0.25, "p_def": 0.50},
        {"tag": "lam1.0_mu0.5_e0_g0.25_p0.5", "lam": 1.0, "mu": 0.5, "eta": 0.0, "gamma": 0.25, "p_def": 0.50},
        {"tag": "lam2.0_mu0.5_e0_g0.25_p0.5", "lam": 2.0, "mu": 0.5, "eta": 0.0, "gamma": 0.25, "p_def": 0.50},
        {"tag": "lam4.0_mu0.5_e0_g0.25_p0.5", "lam": 4.0, "mu": 0.5, "eta": 0.0, "gamma": 0.25, "p_def": 0.50},
        {"tag": "lam8.0_mu0.5_e0_g0.25_p0.5", "lam": 8.0, "mu": 0.5, "eta": 0.0, "gamma": 0.25, "p_def": 0.50},
        # Mu sweep (at lam=2.0 and lam=4.0)
        {"tag": "lam2.0_mu0.0_e0_g0.25_p0.5", "lam": 2.0, "mu": 0.0, "eta": 0.0, "gamma": 0.25, "p_def": 0.50},
        {"tag": "lam2.0_mu0.25_e0_g0.25_p0.5", "lam": 2.0, "mu": 0.25, "eta": 0.0, "gamma": 0.25, "p_def": 0.50},
        {"tag": "lam2.0_mu1.0_e0_g0.25_p0.5", "lam": 2.0, "mu": 1.0, "eta": 0.0, "gamma": 0.25, "p_def": 0.50},
        {"tag": "lam4.0_mu1.0_e0_g0.25_p0.5", "lam": 4.0, "mu": 1.0, "eta": 0.0, "gamma": 0.25, "p_def": 0.50},
        # Eta=1.0 check (quadratic severity)
        {"tag": "lam2.0_mu0.5_e1_g0.25_p0.5", "lam": 2.0, "mu": 0.5, "eta": 1.0, "gamma": 0.25, "p_def": 0.50},
        {"tag": "lam4.0_mu0.5_e1_g0.25_p0.5", "lam": 4.0, "mu": 0.5, "eta": 1.0, "gamma": 0.25, "p_def": 0.50},
        # Gamma check (penetration control)
        {"tag": "lam2.0_mu0.5_e0_g0.50_p0.5", "lam": 2.0, "mu": 0.5, "eta": 0.0, "gamma": 0.50, "p_def": 0.50},
        {"tag": "lam4.0_mu0.5_e0_g0.50_p0.5", "lam": 4.0, "mu": 0.5, "eta": 0.0, "gamma": 0.50, "p_def": 0.50},
        # Guided prob p_def sweep (at lam=2.0, mu=0.5, e=0, g=0.25)
        {"tag": "lam2.0_mu0.5_e0_g0.25_p0.0", "lam": 2.0, "mu": 0.5, "eta": 0.0, "gamma": 0.25, "p_def": 0.00},
        {"tag": "lam2.0_mu0.5_e0_g0.25_p0.3", "lam": 2.0, "mu": 0.5, "eta": 0.0, "gamma": 0.25, "p_def": 0.30},
        {"tag": "lam2.0_mu0.5_e0_g0.25_p0.7", "lam": 2.0, "mu": 0.5, "eta": 0.0, "gamma": 0.25, "p_def": 0.70},
    ]

    results: dict[str, list[dict[str, Any]]] = {}
    saved_layers: dict[str, np.ndarray] = {}

    for name, ds in datasets.items():
        print(f"\n--- Dataset: {name} (Legacy MVAR={baselines[name]['legacy_4dir']['mvar']:.5f}, SOP50={baselines[name]['legacy_4dir']['sop50']}, B={baselines[name]['legacy_4dir']['b_phys']}, P={baselines[name]['legacy_4dir']['penetration']}) ---", flush=True)
        rows = []
        ccs_cache: dict[tuple[float, float, float, float], tuple[np.ndarray, dict[str, Any]]] = {}
        for spec in configs_to_test:
            cfg = Config(
                method="anneal",
                objective="hybrid",
                alpha=0.25,
                gamma=spec["gamma"],
                canopy_weight=spec["lam"],
                canopy_mu=spec["mu"],
                canopy_eta=spec["eta"],
                guided_prob=spec["p_def"],
                max_iterations=max_iter,
                seed=0,
            )
            obj, t_table = make_cached_objective(ds, obj_cache, cfg)
            ccs_key = (spec["lam"], spec["mu"], spec["eta"], spec["gamma"])
            if ccs_key not in ccs_cache:
                coerced = coerce_canopy_table(obj, ds["problem"], mu=spec["mu"], eta=spec["eta"])
                ccs_cfg = CliqueCoreShellConfig(
                    alpha=0.25,
                    gamma=spec["gamma"],
                    lam=spec["lam"],
                    mu=spec["mu"],
                    eta=spec["eta"],
                    layer_cap=ds["cap"],
                )
                init_l, ccs_stats = clique_core_shell_layering(
                    ds["problem"], ccs_cfg, canopy_table=coerced,
                )
                ccs_cache[ccs_key] = (init_l, ccs_stats)
            init_l, ccs_stats = ccs_cache[ccs_key]
            # If CCS used slightly more layers than ds["cap"], allow cap = max(ds["cap"], int(init_l.max())+1)
            use_cap = max(ds["cap"], int(init_l.max()) + 1)
            if use_cap > obj.canopy_cap:
                obj._ensure_canopy_cap(use_cap)
            res = run_canopy_sa_fast(ds, obj, cfg, init_l, cap=use_cap)
            vis = evaluate_visibility(ds["data"], res["layers"], None, overlaps=ds["overlaps"])
            leg = baselines[name]["legacy_4dir"]
            dmvar = vis["mvar"] - leg["mvar"]
            dsop = vis["sop50"] - leg["sop50"]
            db = vis["b_phys"] - leg["b_phys"]
            dp = vis["penetration_count"] - leg["penetration"]
            row = {
                **spec,
                "table_seconds": round(t_table, 3),
                "ccs_seconds": round(float(ccs_stats["elapsed_seconds"]), 3),
                "search_seconds": round(res["search_seconds"], 3),
                "init_j_vis": round(res["initial_j_vis"], 3),
                "final_j_vis": round(res["final_j_vis"], 3),
                "canopy_penalty": round(float(res["metrics"].get("canopy_penalty", 0.0)), 3),
                **summarize_vis(vis),
                "vs_legacy_mvar": round(dmvar, 6),
                "vs_legacy_sop50": int(dsop),
                "vs_legacy_b": round(db, 1),
                "vs_legacy_p": int(dp),
            }
            rows.append(row)
            saved_layers[f"{name}::{spec['tag']}"] = res["layers"]
            print(
                f"  {spec['tag']:28s} | K={vis['used_layer_count']:2d} MVAR={vis['mvar']:.5f}({dmvar:+.5f}) "
                f"SOP50={vis['sop50']:3d}({dsop:+4d}) B={vis['b_phys']:6.0f}({db:+6.0f}) P={vis['penetration_count']:4d}({dp:+4d}) "
                f"J={res['final_j_vis']:8.1f} t={res['search_seconds']:.2f}s",
                flush=True,
            )
        results[name] = rows
    return results, saved_layers


def run_stage2_sweep(
    datasets: dict[str, dict[str, Any]],
    saved_layers: dict[str, np.ndarray],
    stage1_tag: str,
) -> dict[str, Any]:
    print(f"\n=== [Stage C] Stage-2 Adaptive Z-Spacing Deep Calibration (base={stage1_tag}) ===", flush=True)
    out: dict[str, Any] = {}

    weight_presets = [
        ("w_def_5_3_2", (0.5, 0.3, 0.2)),
        ("w_occ_8_1_1", (0.8, 0.1, 0.1)),
        ("w_occ_10_0_0", (1.0, 0.0, 0.0)),
        ("w_dens_2_2_6", (0.2, 0.2, 0.6)),
        ("w_dens_0_0_10", (0.0, 0.0, 1.0)),
        ("w_pierce_3_5_2", (0.3, 0.5, 0.2)),
    ]
    beta_grid = [
        # (beta_pil, beta_reg, dmin, dmax)
        (0.25, 0.0, 0.45, 2.25),
        (0.50, 0.0, 0.45, 2.25),
        (1.00, 0.0, 0.45, 2.25),
        (2.00, 0.0, 0.45, 2.25),
        (4.00, 0.0, 0.45, 2.25),
        (0.25, 0.5, 0.45, 2.25),
        (0.50, 0.5, 0.45, 2.25),
        (1.00, 0.5, 0.45, 2.25),
        (2.00, 0.5, 0.45, 2.25),
        (1.00, 1.0, 0.45, 2.25),
        (2.00, 1.0, 0.45, 2.25),
        (4.00, 1.0, 0.45, 2.25),
        (1.00, 2.0, 0.45, 2.25),
        (2.00, 2.0, 0.45, 2.25),
        (0.50, 0.5, 0.65, 1.60),
        (1.00, 0.5, 0.65, 1.60),
        (2.00, 0.5, 0.65, 1.60),
        (1.00, 1.0, 0.65, 1.60),
        (2.00, 1.0, 0.65, 1.60),
    ]

    for name, ds in datasets.items():
        layers = saved_layers[f"{name}::{stage1_tag}"]
        k_count = int(layers.max()) + 1
        base_vis = evaluate_visibility(ds["data"], layers, None, overlaps=ds["overlaps"])
        gap_stats_area = compute_gap_congestion(ds["data"], layers, num_layers=k_count, density_mode="area")
        gap_stats_cnt = compute_gap_congestion(ds["data"], layers, num_layers=k_count, density_mode="count")

        T = gap_stats_area["pillars"].astype(np.float64)
        O = gap_stats_area["occlusion_density"]
        P = gap_stats_area["piercing_density"]
        D_area = gap_stats_area["layer_density"]
        D_cnt = gap_stats_cnt["layer_density"]

        def _corr(x: np.ndarray, y: np.ndarray) -> float:
            if len(x) < 2 or np.std(x) < 1e-12 or np.std(y) < 1e-12:
                return 0.0
            return float(np.corrcoef(x, y)[0, 1])

        corr_info = {
            "corr_T_O": round(_corr(T, O), 4),
            "corr_T_P": round(_corr(T, P), 4),
            "corr_T_Darea": round(_corr(T, D_area), 4),
            "corr_T_Dcnt": round(_corr(T, D_cnt), 4),
            "T_min_max": [int(T.min()), int(T.max())],
            "O_min_max": [round(float(O.min()), 3), round(float(O.max()), 3)],
            "Darea_min_max": [round(float(D_area.min()), 3), round(float(D_area.max()), 3)],
        }
        print(
            f"\n--- Stage-2 Dataset: {name} (K={k_count}, Uniform MVAR={base_vis['mvar']:.5f}, SOP50={base_vis['sop50']}, B={base_vis['b_phys']:.1f}) ---",
            flush=True,
        )
        print(f"  Gap correlations: {corr_info}", flush=True)

        rows = []
        # Test beta_grid with default weights (0.5, 0.3, 0.2) and area density
        for bp, br, dmin, dmax in beta_grid:
            C = gap_stats_area["congestion"]
            wf = solve_water_filling(C, T, delta_min=dmin, delta_max=dmax, beta_pil=bp, beta_reg=br)
            vis = evaluate_visibility(ds["data"], layers, wf["layer_heights"], overlaps=ds["overlaps"])
            row = {
                "preset": "w_def_5_3_2",
                "density_mode": "area",
                "beta_pil": bp,
                "beta_reg": br,
                "delta_min": dmin,
                "delta_max": dmax,
                "dh_min": round(float(min(wf["delta_h"])), 4),
                "dh_max": round(float(max(wf["delta_h"])), 4),
                "kkt_res": float(wf["kkt_residual"]["max_residual"]),
                "mvar": round(float(vis["mvar"]), 6),
                "dmvar": round(float(vis["mvar"] - base_vis["mvar"]), 6),
                "mvar_worst": round(float(vis["mvar_worst"]), 6),
                "dmvar_worst": round(float(vis["mvar_worst"] - base_vis["mvar_worst"]), 6),
                "sop50": int(vis["sop50"]),
                "dsop50": int(vis["sop50"] - base_vis["sop50"]),
                "b_phys": round(float(vis["b_phys"]), 2),
                "db_phys": round(float(vis["b_phys"] - base_vis["b_phys"]), 2),
                "db_phys_pct": round(100.0 * (vis["b_phys"] - base_vis["b_phys"]) / max(1.0, base_vis["b_phys"]), 2),
            }
            rows.append(row)
            print(
                f"  w_def bp={bp:4.2f} br={br:4.2f} [{dmin:.2f},{dmax:.2f}] dh=[{row['dh_min']:.2f},{row['dh_max']:.2f}] "
                f"| dMVAR={row['dmvar']:+.5f} dMVARw={row['dmvar_worst']:+.5f} dSOP50={row['dsop50']:+3d} dB={row['db_phys']:+7.1f}({row['db_phys_pct']:+5.1f}%)",
                flush=True,
            )

        # Also test weight presets & count density at a few representative (bp, br)
        for preset_name, (wo, wp, wd) in weight_presets[1:]:
            for dmode, D_vec in (("area", D_area), ("count", D_cnt)):
                C = 1e-3 + wo * O + wp * P + wd * D_vec
                for bp, br in ((0.5, 0.5), (1.0, 0.5), (2.0, 1.0)):
                    wf = solve_water_filling(C, T, delta_min=0.45, delta_max=2.25, beta_pil=bp, beta_reg=br)
                    vis = evaluate_visibility(ds["data"], layers, wf["layer_heights"], overlaps=ds["overlaps"])
                    row = {
                        "preset": preset_name,
                        "density_mode": dmode,
                        "beta_pil": bp,
                        "beta_reg": br,
                        "delta_min": 0.45,
                        "delta_max": 2.25,
                        "dh_min": round(float(min(wf["delta_h"])), 4),
                        "dh_max": round(float(max(wf["delta_h"])), 4),
                        "kkt_res": float(wf["kkt_residual"]["max_residual"]),
                        "mvar": round(float(vis["mvar"]), 6),
                        "dmvar": round(float(vis["mvar"] - base_vis["mvar"]), 6),
                        "mvar_worst": round(float(vis["mvar_worst"]), 6),
                        "dmvar_worst": round(float(vis["mvar_worst"] - base_vis["mvar_worst"]), 6),
                        "sop50": int(vis["sop50"]),
                        "dsop50": int(vis["sop50"] - base_vis["sop50"]),
                        "b_phys": round(float(vis["b_phys"]), 2),
                        "db_phys": round(float(vis["b_phys"] - base_vis["b_phys"]), 2),
                        "db_phys_pct": round(100.0 * (vis["b_phys"] - base_vis["b_phys"]) / max(1.0, base_vis["b_phys"]), 2),
                    }
                    rows.append(row)
                    if row["dmvar"] >= -0.0005 and row["db_phys"] <= 0.0:
                        print(
                            f"  [WIN] {preset_name:14s}({dmode:5s}) bp={bp:.1f} br={br:.1f} dh=[{row['dh_min']:.2f},{row['dh_max']:.2f}] "
                            f"| dMVAR={row['dmvar']:+.5f} dMVARw={row['dmvar_worst']:+.5f} dSOP50={row['dsop50']:+3d} dB={row['db_phys']:+7.1f}({row['db_phys_pct']:+5.1f}%)",
                            flush=True,
                        )
        out[name] = {
            "uniform_base": summarize_vis(base_vis),
            "gap_profile": {
                **corr_info,
                "T": T.tolist(),
                "O": [round(float(x), 4) for x in O.tolist()],
                "P": [round(float(x), 4) for x in P.tolist()],
                "D_area": [round(float(x), 4) for x in D_area.tolist()],
                "D_cnt": [round(float(x), 4) for x in D_cnt.tolist()],
            },
            "sweep": rows,
        }
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description="Phase 2 calibration script.")
    parser.add_argument("--stage1-iters", type=int, default=10000)
    parser.add_argument("--baseline-iters", type=int, default=20000)
    parser.add_argument("--stage2-base-tag", type=str, default="lam2.0_mu0.5_e0_g0.25_p0.5")
    args = parser.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    started = time.perf_counter()
    print(f"Loading representative 3 datasets: {REP3_DATASETS}", flush=True)
    datasets = {name: load_dataset(name) for name in REP3_DATASETS}
    obj_cache: dict[tuple[str, float], tuple[Objective, float]] = {}

    baselines = run_baselines(datasets, max_iter=args.baseline_iters)
    stage1, saved_layers = run_stage1_sweep(datasets, obj_cache, baselines, max_iter=args.stage1_iters)
    stage2 = run_stage2_sweep(datasets, saved_layers, args.stage2_base_tag)

    payload = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_seconds": round(time.perf_counter() - started, 2),
        "datasets": {
            name: {
                "display_name": ds["display_name"],
                "path": ds["path"],
                "sha256": ds["sha256"],
                "cap": ds["cap"],
                "vertex_count": len(ds["data"]["nodes"]),
                "hyperedge_count": len(ds["data"]["hyperedges"]),
                "overlap_count": len(ds["overlaps"]),
            }
            for name, ds in datasets.items()
        },
        "baselines": baselines,
        "stage1_sweep": stage1,
        "stage2_sweep": stage2,
    }
    out_path = OUT_DIR / "calibration_sweep_01.json"
    out_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nSaved calibration summary to {out_path} ({payload['elapsed_seconds']:.1f}s total)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
