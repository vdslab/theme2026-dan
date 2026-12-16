#!/usr/bin/env python3
"""Diagnostic script: exact finite-difference sensitivity of MVAR/SOP50 to delta_h_k,
and comparison of top Stage-1 candidates at 20,000 iterations on the 3 representative datasets.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
import sys
import time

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
    compute_gap_congestion,
    evaluate_visibility,
    extract_normalized_faces,
    solve_water_filling,
)
from solve_layers_compact import Config


def compute_local_overlap_gap_signals(ds: dict, layers: np.ndarray, k_count: int) -> dict[str, np.ndarray]:
    """Compute candidate local gap congestion signals to compare against exact dMVAR/d(delta_h_k)."""
    n_gaps = k_count - 1
    # 1) Exact XY-overlapping pairs (C edges): pairs that overlap at delta_h=0.
    # For each (u, v) in C with z_u > z_v, widening gap k in [z_v, z_u-1] directly separates them!
    faces = extract_normalized_faces(ds["data"])
    area_by_edge = np.zeros(len(layers), dtype=np.float64)
    for eid, _, area in faces:
        area_by_edge[eid] = area

    xy_span_inv1 = np.zeros(n_gaps, dtype=np.float64)
    xy_span_inv2 = np.zeros(n_gaps, dtype=np.float64)
    xy_adj = np.zeros(n_gaps, dtype=np.float64)
    xy_canopy_inv2 = np.zeros(n_gaps, dtype=np.float64)

    for a, b in ds["overlaps"]:
        za, zb = int(layers[a]), int(layers[b])
        if za == zb:
            continue
        lo, hi = (za, zb) if za < zb else (zb, za)
        up, dn = (b, a) if za < zb else (a, b)
        d = hi - lo
        # Weight by how much larger upper is or 1.0
        w_sz = 1.0 + max(0.0, 1.0 - area_by_edge[dn] / max(1e-12, area_by_edge[up]))
        xy_span_inv1[lo:hi] += 1.0 / d
        xy_span_inv2[lo:hi] += 1.0 / (d * d)
        xy_canopy_inv2[lo:hi] += w_sz / (d * d)
        if d == 1:
            xy_adj[lo] += 1.0

    def norm(v: np.ndarray) -> np.ndarray:
        m = float(v.mean())
        return (v / m) if m > 0 else np.zeros_like(v)

    return {
        "xy_span_inv1": norm(xy_span_inv1),
        "xy_span_inv2": norm(xy_span_inv2),
        "xy_canopy_inv2": norm(xy_canopy_inv2),
        "xy_adj": norm(xy_adj),
    }


def main() -> int:
    datasets = {name: load_dataset(name) for name in REP3_DATASETS}
    obj_cache = {}
    # Load baselines from calibration_sweep_01.json
    prev = json.loads((OUT_DIR / "calibration_sweep_01.json").read_text(encoding="utf-8"))
    baselines = prev["baselines"]

    print("=== [1] Top Stage-1 Candidates at 20,000 iterations (seed=0) ===", flush=True)
    candidates = [
        {"tag": "lam2.0_mu0.5_e0_g0.25_p0.5", "lam": 2.0, "mu": 0.5, "eta": 0.0, "gamma": 0.25, "p_def": 0.50},
        {"tag": "lam3.0_mu0.5_e1_g0.35_p0.5", "lam": 3.0, "mu": 0.5, "eta": 1.0, "gamma": 0.35, "p_def": 0.50},
        {"tag": "lam4.0_mu0.5_e1_g0.25_p0.5", "lam": 4.0, "mu": 0.5, "eta": 1.0, "gamma": 0.25, "p_def": 0.50},
        {"tag": "lam4.0_mu0.5_e1_g0.50_p0.5", "lam": 4.0, "mu": 0.5, "eta": 1.0, "gamma": 0.50, "p_def": 0.50},
        {"tag": "lam4.0_mu0.5_e1_g0.25_p0.4", "lam": 4.0, "mu": 0.5, "eta": 1.0, "gamma": 0.25, "p_def": 0.40},
    ]

    best_layers = {}
    stage1_20k = {}
    for name, ds in datasets.items():
        leg = baselines[name]["legacy_4dir"]
        print(f"\n--- {name} (Legacy MVAR={leg['mvar']:.5f}, SOP50={leg['sop50']}, B={leg['b_phys']}, P={leg['penetration']}) ---", flush=True)
        stage1_20k[name] = []
        for spec in candidates:
            cfg = Config(
                method="anneal",
                objective="hybrid",
                alpha=0.25,
                gamma=spec["gamma"],
                canopy_weight=spec["lam"],
                canopy_mu=spec["mu"],
                canopy_eta=spec["eta"],
                guided_prob=spec["p_def"],
                max_iterations=20000,
                seed=0,
            )
            obj, _ = make_cached_objective(ds, obj_cache, cfg)
            coerced = coerce_canopy_table(obj, ds["problem"], mu=spec["mu"], eta=spec["eta"])
            ccs_cfg = CliqueCoreShellConfig(
                alpha=0.25, gamma=spec["gamma"], lam=spec["lam"], mu=spec["mu"], eta=spec["eta"],
                layer_cap=ds["cap"],
            )
            init_l, ccs_stats = clique_core_shell_layering(ds["problem"], ccs_cfg, canopy_table=coerced)
            use_cap = max(ds["cap"], int(init_l.max()) + 1)
            if use_cap > obj.canopy_cap:
                obj._ensure_canopy_cap(use_cap)
            res = run_canopy_sa_fast(ds, obj, cfg, init_l, cap=use_cap)
            vis = evaluate_visibility(ds["data"], res["layers"], None, overlaps=ds["overlaps"])
            row = {
                **spec,
                **summarize_vis(vis),
                "init_j_vis": round(res["initial_j_vis"], 2),
                "final_j_vis": round(res["final_j_vis"], 2),
                "search_seconds": round(res["search_seconds"], 3),
                "vs_legacy_mvar": round(vis["mvar"] - leg["mvar"], 6),
                "vs_legacy_sop50": int(vis["sop50"] - leg["sop50"]),
                "vs_legacy_b": round(vis["b_phys"] - leg["b_phys"], 1),
                "vs_legacy_p": int(vis["penetration_count"] - leg["penetration"]),
            }
            stage1_20k[name].append(row)
            if spec["tag"] == "lam4.0_mu0.5_e1_g0.25_p0.5":
                best_layers[name] = res["layers"]
            print(
                f"  {spec['tag']:28s} | MVAR={vis['mvar']:.5f}({row['vs_legacy_mvar']:+.5f}) "
                f"SOP50={vis['sop50']:3d}({row['vs_legacy_sop50']:+4d}) B={vis['b_phys']:6.0f}({row['vs_legacy_b']:+6.0f}) "
                f"P={vis['penetration_count']:4d}({row['vs_legacy_p']:+4d}) J={res['final_j_vis']:8.1f} t={res['search_seconds']:.2f}s",
                flush=True,
            )

    print("\n=== [2] Stage-2 Physics Diagnostic: Exact dMVAR/d(dh_k) vs Gap Signals ===", flush=True)
    diag_out = {}
    for name, ds in datasets.items():
        layers = best_layers[name]
        k_count = int(layers.max()) + 1
        n_gaps = k_count - 1
        base_vis = evaluate_visibility(ds["data"], layers, None, overlaps=ds["overlaps"])
        gap_stats = compute_gap_congestion(ds["data"], layers, num_layers=k_count, mu=0.5, eta=1.0)
        local_sigs = compute_local_overlap_gap_signals(ds, layers, k_count)

        # Compute exact dMVAR / d(delta_h_k) under fixed total height (zero-sum perturbation)
        # by perturbing delta_h_k by +eps and all other gaps by -eps/(n_gaps-1).
        eps = 0.25
        grad_mvar = np.zeros(n_gaps, dtype=np.float64)
        grad_sop50 = np.zeros(n_gaps, dtype=np.float64)
        # For large K=46, evaluate every gap (only 45 calls, ~15s on TPAMI-2020? Wait: on TVCG K=10 -> 9 calls, Marseilles K=34 -> 33 calls, TPAMI K=46 -> skip or sample 15 gaps)
        gap_indices = list(range(n_gaps)) if n_gaps <= 35 else list(range(0, n_gaps, 3))
        for k in gap_indices:
            dh = np.ones(n_gaps, dtype=np.float64)
            dh[:] -= eps / (n_gaps - 1)
            dh[k] += eps + eps / (n_gaps - 1)
            heights = np.concatenate(([0.0], np.cumsum(dh)))
            v = evaluate_visibility(ds["data"], layers, heights, overlaps=ds["overlaps"])
            grad_mvar[k] = (v["mvar"] - base_vis["mvar"]) / eps
            grad_sop50[k] = (v["sop50"] - base_vis["sop50"]) / eps

        idx = np.array(gap_indices)
        T = gap_stats["pillars"].astype(np.float64)
        signals = {
            "T_pillars": T,
            "O_current": gap_stats["occlusion_density"],
            "P_pierce": gap_stats["piercing_density"],
            "D_area": gap_stats["layer_density"],
            "C_default": gap_stats["congestion"],
            **local_sigs,
        }
        corrs = {}
        for sname, svec in signals.items():
            a = grad_mvar[idx]
            b = svec[idx]
            if np.std(a) < 1e-12 or np.std(b) < 1e-12:
                corrs[sname] = 0.0
            else:
                corrs[sname] = round(float(np.corrcoef(a, b)[0, 1]), 4)

        print(f"\n--- {name} (K={k_count}, base MVAR={base_vis['mvar']:.5f}, SOP50={base_vis['sop50']}, B={base_vis['b_phys']:.1f}) ---", flush=True)
        print(f"  Corr(grad_MVAR, signal): {corrs}", flush=True)
        if n_gaps <= 12:
            print("  k |  grad_MVAR |    T | O_cur | D_area | xy_inv2 | xy_adj", flush=True)
            for k in range(n_gaps):
                print(
                    f"  {k:1d} | {grad_mvar[k]:+10.5f} | {T[k]:4.0f} | {signals['O_current'][k]:5.2f} | "
                    f"{signals['D_area'][k]:6.2f} | {signals['xy_span_inv2'][k]:7.2f} | {signals['xy_adj'][k]:6.2f}",
                    flush=True,
                )

        # Test water-filling with candidate congestion signals!
        print("  Testing Water-Filling with alternative C_k definitions:", flush=True)
        alt_results = []
        test_cs = [
            ("C_default(0.5O+0.3P+0.2D)", gap_stats["congestion"]),
            ("C_xy_inv2(0.5+0.3P+0.2D)", 1e-3 + 0.5 * local_sigs["xy_span_inv2"] + 0.3 * gap_stats["piercing_density"] + 0.2 * gap_stats["layer_density"]),
            ("C_xy_inv2_pure", 1e-3 + local_sigs["xy_span_inv2"]),
            ("C_xy_adj_mix(0.6adj+0.2O+0.2P)", 1e-3 + 0.6 * local_sigs["xy_adj"] + 0.2 * gap_stats["occlusion_density"] + 0.2 * gap_stats["piercing_density"]),
            ("C_xy_canopy_inv2", 1e-3 + local_sigs["xy_canopy_inv2"]),
            ("C_oracle_pos_grad", 1e-3 + np.maximum(0.0, grad_mvar - grad_mvar.min() + 1e-4) if n_gaps <= 35 else gap_stats["congestion"]),
        ]
        for cname, cvec in test_cs:
            if cname == "C_oracle_pos_grad" and n_gaps > 35:
                continue
            for bp, br in ((0.0, 0.5), (0.25, 0.5), (0.5, 0.5), (1.0, 0.5), (1.0, 1.0)):
                wf = solve_water_filling(cvec, T, delta_min=0.45, delta_max=2.25, beta_pil=bp, beta_reg=br)
                vis = evaluate_visibility(ds["data"], layers, wf["layer_heights"], overlaps=ds["overlaps"])
                r = {
                    "cname": cname,
                    "bp": bp,
                    "br": br,
                    "dmvar": round(vis["mvar"] - base_vis["mvar"], 6),
                    "dmvar_w": round(vis["mvar_worst"] - base_vis["mvar_worst"], 6),
                    "dsop50": int(vis["sop50"] - base_vis["sop50"]),
                    "db": round(vis["b_phys"] - base_vis["b_phys"], 2),
                    "db_pct": round(100.0 * (vis["b_phys"] - base_vis["b_phys"]) / max(1.0, base_vis["b_phys"]), 2),
                    "dh_range": [round(min(wf["delta_h"]), 3), round(max(wf["delta_h"]), 3)],
                }
                alt_results.append(r)
                if bp in (0.0, 0.5, 1.0) and br == 0.5:
                    print(
                        f"    {cname:32s} bp={bp:.2f} br={br:.2f} dh={r['dh_range']} | "
                        f"dMVAR={r['dmvar']:+.5f} dMVARw={r['dmvar_w']:+.5f} dSOP50={r['dsop50']:+3d} dB={r['db']:+7.1f}({r['db_pct']:+5.1f}%)",
                        flush=True,
                    )
        diag_out[name] = {
            "base": summarize_vis(base_vis),
            "corrs": corrs,
            "grad_mvar": [round(float(x), 6) for x in grad_mvar.tolist()],
            "alt_results": alt_results,
        }

    out_path = OUT_DIR / "diag_stage2_01.json"
    out_path.write_text(
        json.dumps({"stage1_20k": stage1_20k, "stage2_diag": diag_out}, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    print(f"\nSaved {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
