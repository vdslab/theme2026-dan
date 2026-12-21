#!/usr/bin/env python3
"""Phase 2 2x2 Constructive x Search pilot and 12/23 Gate verification.

Evaluates on representative 3 public benchmarks (dblp_tvcg, marseille_fixed, dblp_tpami_2020)
with 3 seeds (0, 1, 2) and 20,000 SA iterations:
  - Greedy-FirstFit (deterministic)
  - Legacy-4Dir (proj35_4dir_w10, 3 seeds)
  - 2x2 matrix under calibrated Canopy-Free J_vis (alpha=0.25, gamma=0.25, lam=4.0, mu=0.5, eta=1.0):
      (DSATUR vs Clique-Core & Shell) x (Uniform SA p_def=0.0 vs Guided SA p_def=0.50)
  - Stage-2 Adaptive Z-Spacing (w=(0.5,0.3,0.2), beta_pil=0.50, beta_reg=0.50) on ccs_guided -> Proposed-Full
"""

from __future__ import annotations

from datetime import datetime, timezone
import json
import os
from pathlib import Path
from statistics import median
import sys
import time
from typing import Any

os.environ.update({
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "BLIS_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
})

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.clique_core_shell import (
    CliqueCoreShellConfig,
    clique_core_shell_layering,
    coerce_canopy_table,
)
from experiments.visnotes_canopy_bench_01.calibrate import (
    OUT_DIR,
    REP3_DATASETS,
    load_dataset,
    make_cached_objective,
    run_canopy_sa_fast,
    summarize_vis,
)
from experiments.visnotes_visibility import (
    attach_z_spacing_to_layout,
    evaluate_visibility,
    solve_adaptive_z_spacing,
)
from native.compact_search import DEFAULT_LIBRARY
from solve_layers_compact import Config, solve

STAGE1_PARAMS = {
    "alpha": 0.25,
    "gamma": 0.25,
    "canopy_weight": 4.0,
    "canopy_mu": 0.5,
    "canopy_eta": 1.0,
    "guided_prob": 0.50,
    "max_iterations": 20000,
}

STAGE2_PARAMS = {
    "w_occ": 0.5,
    "w_pierce": 0.3,
    "w_dens": 0.2,
    "beta_pil": 0.50,
    "beta_reg": 0.50,
    "delta_min": 0.45,
    "delta_max": 2.25,
    "mu": 0.5,
    "eta": 1.0,
    "density_mode": "area",
}

SEEDS = (0, 1, 2)
MILESTONES = (0, 500, 1000, 2000, 5000, 10000, 20000)


def sample_trajectory_at_milestones(trajectory: list[dict[str, Any]], milestones=MILESTONES) -> dict[str, Any]:
    """Extract best optimized_value and elapsed_seconds at each iteration milestone."""
    by_iter: dict[int, tuple[float, float]] = {}
    cur_best = float("inf")
    cur_sec = 0.0
    m_idx = 0
    for pt in trajectory:
        it = int(pt["iteration"])
        val = float(pt["optimized_value"])
        sec = float(pt["elapsed_seconds"])
        while m_idx < len(milestones) and milestones[m_idx] < it:
            by_iter[milestones[m_idx]] = (cur_best, cur_sec)
            m_idx += 1
        if val < cur_best:
            cur_best = val
        cur_sec = sec
        while m_idx < len(milestones) and milestones[m_idx] == it:
            by_iter[milestones[m_idx]] = (cur_best, cur_sec)
            m_idx += 1
    while m_idx < len(milestones):
        by_iter[milestones[m_idx]] = (cur_best, cur_sec)
        m_idx += 1
    return {
        str(m): {"j_vis": round(by_iter[m][0], 4), "elapsed_seconds": round(by_iter[m][1], 4)}
        for m in milestones
    }


def agg_runs(runs: list[dict[str, Any]], keys: tuple[str, ...]) -> dict[str, Any]:
    out = {}
    for k in keys:
        vals = [float(r[k]) for r in runs]
        q25, q50, q75 = np.percentile(vals, [25, 50, 75])
        out[k] = {
            "median": round(float(q50), 6),
            "iqr": round(float(q75 - q25), 6),
            "min": round(float(min(vals)), 6),
            "max": round(float(max(vals)), 6),
        }
    return out


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    started = time.perf_counter()
    datasets = {name: load_dataset(name) for name in REP3_DATASETS}
    obj_cache = {}
    summary: dict[str, Any] = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "stage1_params": STAGE1_PARAMS,
        "stage2_params": STAGE2_PARAMS,
        "seeds": list(SEEDS),
        "datasets": {},
    }

    for name, ds in datasets.items():
        print(f"\n================ Dataset: {name} ================", flush=True)
        ds_rec: dict[str, Any] = {}

        # 1. Greedy-FirstFit
        cfg_g = Config(method="greedy-input", objective="hybrid", alpha=0.25, gamma=0.25, z_align=False, optimize_free_edges=False)
        _, rep_g = solve(ds["data"], cfg_g, overlaps=ds["overlaps"], backend="native", native_library=DEFAULT_LIBRARY)
        layers_g = np.array(rep_g["stages"][-1]["layers"], dtype=np.int64)
        vis_g = evaluate_visibility(ds["data"], layers_g, None, overlaps=ds["overlaps"])
        ds_rec["greedy_firstfit"] = summarize_vis(vis_g)
        print(f"  Greedy:      K={vis_g['used_layer_count']:2d} MVAR={vis_g['mvar']:.5f} SOP50={vis_g['sop50']:3d} B={vis_g['b_phys']:6.1f} P={vis_g['penetration_count']:4d}", flush=True)

        # 2. Legacy-4Dir (3 seeds)
        leg_runs = []
        for seed in SEEDS:
            cfg_l = Config(
                method="anneal", objective="hybrid", alpha=0.25, gamma=0.25,
                z_align=True, proj_mode="4dir", proj_weight=1.0,
                max_iterations=STAGE1_PARAMS["max_iterations"], seed=seed,
            )
            _, rep_l = solve(ds["data"], cfg_l, overlaps=ds["overlaps"], backend="native", native_library=DEFAULT_LIBRARY)
            layers_l = np.array(rep_l["stages"][-1]["layers"], dtype=np.int64)
            vis_l = evaluate_visibility(ds["data"], layers_l, None, overlaps=ds["overlaps"])
            leg_runs.append({
                "seed": seed,
                "search_seconds": round(float(rep_l["search_seconds"]), 4),
                **summarize_vis(vis_l),
            })
        ds_rec["legacy_4dir"] = {
            "runs": leg_runs,
            "agg": agg_runs(leg_runs, ("mvar", "mvar_worst", "sop50", "b_phys", "penetration", "search_seconds")),
        }
        la = ds_rec["legacy_4dir"]["agg"]
        print(
            f"  Legacy-4Dir: K={leg_runs[0]['K']:2d} MVAR={la['mvar']['median']:.5f} SOP50={la['sop50']['median']:5.1f} "
            f"B={la['b_phys']['median']:6.1f} P={la['penetration']['median']:5.1f} t={la['search_seconds']['median']:.2f}s",
            flush=True,
        )

        # Prepare Canopy Objective + Initializers (DSATUR and Clique-Core & Shell)
        base_cfg = Config(
            method="anneal", objective="hybrid",
            alpha=STAGE1_PARAMS["alpha"], gamma=STAGE1_PARAMS["gamma"],
            canopy_weight=STAGE1_PARAMS["canopy_weight"],
            canopy_mu=STAGE1_PARAMS["canopy_mu"],
            canopy_eta=STAGE1_PARAMS["canopy_eta"],
            guided_prob=STAGE1_PARAMS["guided_prob"],
            max_iterations=STAGE1_PARAMS["max_iterations"],
            seed=0,
        )
        base_obj, t_table = make_cached_objective(ds, obj_cache, base_cfg)

        # DSATUR initial evaluation under J_vis
        dsatur_l = ds["dsatur_init"]
        dsatur_m = base_obj.metrics(dsatur_l)
        dsatur_j = float(base_obj.reported_value(dsatur_m))
        dsatur_vis = evaluate_visibility(ds["data"], dsatur_l, None, overlaps=ds["overlaps"])

        # Clique-Core & Shell initial evaluation under J_vis
        coerced = coerce_canopy_table(base_obj, ds["problem"], mu=STAGE1_PARAMS["canopy_mu"], eta=STAGE1_PARAMS["canopy_eta"])
        ccs_cfg = CliqueCoreShellConfig(
            alpha=STAGE1_PARAMS["alpha"], gamma=STAGE1_PARAMS["gamma"],
            lam=STAGE1_PARAMS["canopy_weight"], mu=STAGE1_PARAMS["canopy_mu"], eta=STAGE1_PARAMS["canopy_eta"],
            layer_cap=ds["cap"],
        )
        ccs_l, ccs_stats = clique_core_shell_layering(ds["problem"], ccs_cfg, canopy_table=coerced)
        use_cap = max(ds["cap"], int(ccs_l.max()) + 1)
        if use_cap > base_obj.canopy_cap:
            base_obj._ensure_canopy_cap(use_cap)
        ccs_m = base_obj.metrics(ccs_l)
        ccs_j = float(base_obj.reported_value(ccs_m))
        ccs_vis = evaluate_visibility(ds["data"], ccs_l, None, overlaps=ds["overlaps"])

        ds_rec["init_comparison"] = {
            "table_build_seconds": round(t_table, 4),
            "dsatur": {
                "j_vis": round(dsatur_j, 4),
                "canopy_penalty": round(float(dsatur_m.get("canopy_penalty", 0.0)), 4),
                **summarize_vis(dsatur_vis),
            },
            "ccs": {
                "j_vis": round(ccs_j, 4),
                "canopy_penalty": round(float(ccs_m.get("canopy_penalty", 0.0)), 4),
                "ccs_seconds": round(float(ccs_stats["elapsed_seconds"]), 4),
                "q_star": int(ccs_stats["q_star"]),
                "core_cost_before": round(float(ccs_stats["core_cost_before"]), 4),
                "core_cost_after": round(float(ccs_stats["core_cost_after"]), 4),
                **summarize_vis(ccs_vis),
            },
            "j_vis_reduction_pct": round(100.0 * (dsatur_j - ccs_j) / max(1e-9, dsatur_j), 2),
        }
        print(
            f"  Init DSATUR: J={dsatur_j:9.2f} Omega={dsatur_m.get('canopy_penalty',0):8.2f} MVAR={dsatur_vis['mvar']:.5f} SOP50={dsatur_vis['sop50']:3d} B={dsatur_vis['b_phys']:6.1f}",
            flush=True,
        )
        print(
            f"  Init CCS:    J={ccs_j:9.2f} ({ds_rec['init_comparison']['j_vis_reduction_pct']:+5.1f}%) "
            f"Omega={ccs_m.get('canopy_penalty',0):8.2f} MVAR={ccs_vis['mvar']:.5f} SOP50={ccs_vis['sop50']:3d} B={ccs_vis['b_phys']:6.1f} (t={ccs_stats['elapsed_seconds']:.2f}s)",
            flush=True,
        )

        # 3. 2x2 Matrix (3 seeds each)
        cells = [
            ("dsatur_uniform", dsatur_l, 0.0),
            ("dsatur_guided", dsatur_l, STAGE1_PARAMS["guided_prob"]),
            ("ccs_uniform", ccs_l, 0.0),
            ("ccs_guided", ccs_l, STAGE1_PARAMS["guided_prob"]),
        ]
        ds_rec["matrix_2x2"] = {}
        full_runs = []

        for cell_name, init_layers, p_def in cells:
            cell_runs = []
            for seed in SEEDS:
                cfg = Config(
                    method="anneal", objective="hybrid",
                    alpha=STAGE1_PARAMS["alpha"], gamma=STAGE1_PARAMS["gamma"],
                    canopy_weight=STAGE1_PARAMS["canopy_weight"],
                    canopy_mu=STAGE1_PARAMS["canopy_mu"],
                    canopy_eta=STAGE1_PARAMS["canopy_eta"],
                    guided_prob=p_def,
                    max_iterations=STAGE1_PARAMS["max_iterations"],
                    seed=seed,
                )
                obj, _ = make_cached_objective(ds, obj_cache, cfg)
                if use_cap > obj.canopy_cap:
                    obj._ensure_canopy_cap(use_cap)
                res = run_canopy_sa_fast(ds, obj, cfg, init_layers, cap=use_cap)
                vis = evaluate_visibility(ds["data"], res["layers"], None, overlaps=ds["overlaps"])
                m_trace = sample_trajectory_at_milestones(res["trajectory"])
                run_rec = {
                    "seed": seed,
                    "initial_j_vis": round(res["initial_j_vis"], 4),
                    "final_j_vis": round(res["final_j_vis"], 4),
                    "canopy_penalty": round(float(res["metrics"].get("canopy_penalty", 0.0)), 4),
                    "search_seconds": round(res["search_seconds"], 4),
                    "milestones": m_trace,
                    "guided_moves": res["guided_moves"],
                    **summarize_vis(vis),
                }
                cell_runs.append(run_rec)

                # If this is ccs_guided (Proposed-Stage1), also run Stage-2 Adaptive Z-Spacing -> Proposed-Full
                if cell_name == "ccs_guided":
                    spacing = solve_adaptive_z_spacing(ds["data"], res["layers"], **STAGE2_PARAMS)
                    vis_full = evaluate_visibility(ds["data"], res["layers"], spacing["layer_heights"], overlaps=ds["overlaps"])
                    full_runs.append({
                        "seed": seed,
                        "kkt_max_residual": float(spacing["kkt_residual"]["max_residual"]),
                        "z_solve_seconds": round(float(spacing["solve_seconds"]), 6),
                        "z_total_seconds": round(float(spacing["total_seconds"]), 4),
                        "dh_min": round(float(min(spacing["delta_h"])), 4),
                        "dh_max": round(float(max(spacing["delta_h"])), 4),
                        "d_mvar_vs_stage1": round(float(vis_full["mvar"] - vis["mvar"]), 6),
                        "d_mvar_worst_vs_stage1": round(float(vis_full["mvar_worst"] - vis["mvar_worst"]), 6),
                        "d_sop50_vs_stage1": int(vis_full["sop50"] - vis["sop50"]),
                        "d_b_phys_vs_stage1": round(float(vis_full["b_phys"] - vis["b_phys"]), 3),
                        **summarize_vis(vis_full),
                    })
                    if seed == 0:
                        # Save pilot layout JSON with adaptive Z spacing for viewer verification
                        layout_obj = {
                            "nodes": ds["data"]["nodes"],
                            "hyperedges": [
                                {**edge, "layer": int(lv)}
                                for edge, lv in zip(ds["data"]["hyperedges"], res["layers"].tolist(), strict=True)
                            ],
                            "overlaps": [list(p) for p in ds["overlaps"]],
                        }
                        full_layout = attach_z_spacing_to_layout(layout_obj, spacing, mode="adaptive")
                        lpath = OUT_DIR / f"pilot_full_{name}_seed0.json"
                        lpath.write_text(json.dumps(full_layout, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

            agg = agg_runs(cell_runs, ("initial_j_vis", "final_j_vis", "mvar", "mvar_worst", "sop50", "b_phys", "penetration", "search_seconds"))
            # Also aggregate milestones (median J_vis at each milestone)
            m_agg = {}
            for m in MILESTONES:
                ms = str(m)
                m_agg[ms] = {
                    "j_vis_median": round(float(median([r["milestones"][ms]["j_vis"] for r in cell_runs])), 3),
                    "sec_median": round(float(median([r["milestones"][ms]["elapsed_seconds"] for r in cell_runs])), 4),
                }
            ds_rec["matrix_2x2"][cell_name] = {"runs": cell_runs, "agg": agg, "milestones_median": m_agg}
            print(
                f"  {cell_name:15s}: J0={agg['initial_j_vis']['median']:8.1f} -> J2k={m_agg['2000']['j_vis_median']:8.1f} "
                f"-> J20k={agg['final_j_vis']['median']:8.1f} | MVAR={agg['mvar']['median']:.5f} SOP50={agg['sop50']['median']:5.1f} "
                f"B={agg['b_phys']['median']:6.1f} P={agg['penetration']['median']:5.1f} t={agg['search_seconds']['median']:.2f}s",
                flush=True,
            )

        full_agg = agg_runs(
            full_runs,
            ("mvar", "mvar_worst", "sop50", "b_phys", "penetration", "d_mvar_vs_stage1", "d_mvar_worst_vs_stage1", "d_b_phys_vs_stage1"),
        )
        ds_rec["proposed_full"] = {"runs": full_runs, "agg": full_agg}
        print(
            f"  Proposed-Full:   MVAR={full_agg['mvar']['median']:.5f} (vs Stage1 {full_agg['d_mvar_vs_stage1']['median']:+.5f}, "
            f"vs Legacy {full_agg['mvar']['median'] - la['mvar']['median']:+.5f}) "
            f"SOP50={full_agg['sop50']['median']:5.1f} (vs Legacy {full_agg['sop50']['median'] - la['sop50']['median']:+.1f}) "
            f"B_phys={full_agg['b_phys']['median']:6.1f} (vs Stage1 {full_agg['d_b_phys_vs_stage1']['median']:+.1f}) "
            f"KKT_max={max(r['kkt_max_residual'] for r in full_runs):.2e}",
            flush=True,
        )
        summary["datasets"][name] = ds_rec

    summary["elapsed_seconds"] = round(time.perf_counter() - started, 2)
    out_path = OUT_DIR / "pilot_2x2_01.json"
    out_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nSaved {out_path} ({summary['elapsed_seconds']:.1f}s total)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
