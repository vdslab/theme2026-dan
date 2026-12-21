#!/usr/bin/env python3
"""Phase 1A diagnostic: Fixed-Step WYSIWYG scale, J_vis vs MVAR, and Adaptive Z beta_reg sensitivity.

Evaluates on public benchmarks under the unified fixed step delta_vis(K_ref):
  1. Initial face validity/simplicity audit across all 6 public benchmarks.
  2. DSATUR vs CCS initial + Guided SA convergence (0, 5k, 10k, 20k) on canonical_z_step(K_ref).
  3. Stage-2 Water-Filling beta_reg sensitivity in {0.05, 0.15, 0.30, 0.50} on canonical_z_step(K_ref).
"""

from __future__ import annotations

import json
import os
from pathlib import Path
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

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.clique_core_shell import (
    CliqueCoreShellConfig,
    clique_core_shell_layering,
    coerce_canopy_table,
)
from experiments.visnotes_visibility import (
    canonical_z_step,
    evaluate_mental_map,
    evaluate_visibility,
    evaluate_z_slice_window_visibility,
    solve_adaptive_z_spacing,
)
from native.compact_search import DEFAULT_LIBRARY
from solve_layers_compact import Config, Objective, extract_overlaps_strtree, initial_coloring, solve
from solve_layers_tree import prepare_problem

PUBLIC_DATASETS: tuple[tuple[str, str, Path], ...] = (
    ("dblp_tpami", "DBLP-TPAMI '13-'15", ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami.json"),
    ("dblp_tor_2020", "DBLP-TOR '13-'20", ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tor_2020.json"),
    ("dblp_tvcg", "DBLP-TVCG '15-'17", ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tvcg.json"),
    ("dblp_thms_2023", "DBLP-THMS+ '13-'23", ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_thms_2023.json"),
    ("marseille_fixed", "Marseilles '13", ROOT / "experiments" / "visnotes_revision_01" / "data" / "marseille_fixed.json"),
    ("dblp_tpami_2020", "DBLP-TPAMI '13-'20", ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami_2020.json"),
)

OUT_DIR = ROOT / "results" / "experiments" / "visnotes_z_driven_xy_01" / "phase1a_diag"


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    summary: dict[str, Any] = {"datasets": {}}

    for name, label, path in PUBLIC_DATASETS:
        data = json.loads(path.read_bytes().decode("utf-8-sig"))
        mm = evaluate_mental_map(data, data)
        overlaps = extract_overlaps_strtree(data)
        problem = prepare_problem(data, reg=1e-5, overlaps=overlaps)
        k_ref = int(initial_coloring(problem, "dsatur").max()) + 1
        delta_vis = canonical_z_step(k_ref)
        w0_overlaps = sum(1 for i, j in overlaps if problem.weights[i, j] == 0.0)

        rec: dict[str, Any] = {
            "label": label,
            "num_nodes": len(data["nodes"]),
            "num_edges": len(data["hyperedges"]),
            "valid_ref_faces": mm["valid_ref_face_count"],
            "initial_invalid_or_degenerate_faces": mm["initial_invalid_or_degenerate_face_count"],
            "total_overlaps": len(overlaps),
            "nonsharing_overlaps": w0_overlaps,
            "k_ref": k_ref,
            "delta_vis": delta_vis,
            "convergence": [],
            "beta_reg_sensitivity": [],
        }
        print(
            f"=== {name} ({label}): K_ref={k_ref}, delta_vis={delta_vis:.4f}, "
            f"|C|={len(overlaps)}, |C_W0|={w0_overlaps} ({100.0*w0_overlaps/max(1,len(overlaps)):.1f}%), "
            f"valid_ref={mm['valid_ref_face_count']}, init_invalid={mm['initial_invalid_or_degenerate_face_count']} ===",
            flush=True,
        )

        if name in ("dblp_tvcg", "marseille_fixed", "dblp_tpami_2020"):
            budgets = (0, 5000, 10000, 20000) if name != "dblp_tpami_2020" else (0, 10000, 20000)
            best_ccs_out = None
            best_ccs_vis = None
            for init_mode in ("dsatur", "ccs"):
                ext_init = None
                if init_mode == "ccs":
                    base_cfg = Config(
                        method="anneal", objective="hybrid", alpha=0.25, gamma=0.25,
                        canopy_weight=4.0, canopy_mu=0.5, canopy_eta=1.0,
                        z_step_ratio=delta_vis, guided_prob=0.50, max_iterations=0,
                        seed=0, layer_cap=k_ref,
                    )
                    obj = Objective(problem, base_cfg, canopy_cap=k_ref, native_library=DEFAULT_LIBRARY)
                    ctbl = coerce_canopy_table(obj, problem, mu=0.5, eta=1.0)
                    ccfg = CliqueCoreShellConfig(
                        alpha=0.25, gamma=0.25, lam=4.0, mu=0.5, eta=1.0,
                        layer_cap=k_ref, z_step_ratio=delta_vis,
                    )
                    ext_init, _ = clique_core_shell_layering(problem, ccfg, canopy_table=ctbl)
                for budget in budgets:
                    t0 = time.perf_counter()
                    cfg = Config(
                        method="anneal",
                        objective="hybrid",
                        alpha=0.25,
                        gamma=0.25,
                        canopy_weight=4.0,
                        canopy_mu=0.5,
                        canopy_eta=1.0,
                        z_step_ratio=delta_vis,
                        guided_prob=0.50,
                        max_iterations=budget,
                        seed=0,
                        layer_cap=k_ref,
                    )
                    out, rep = solve(data, cfg, initial_layers=ext_init)
                    elapsed = time.perf_counter() - t0
                    vis = evaluate_visibility(out, z_step_ratio=delta_vis, overlaps=overlaps)
                    zsw = evaluate_z_slice_window_visibility(out, z_step_ratio=delta_vis, window_size=5)
                    row = {
                        "init_mode": init_mode,
                        "budget": budget,
                        "j_vis": float(rep["optimized_value"]),
                        "mvar": float(vis["mvar"]),
                        "cvr80": float(vis["cvr80"]),
                        "sop50": int(vis["sop50"]),
                        "sop50_worst": int(vis["sop50_worst"]),
                        "mvar_w5": float(zsw["mvar_w"]),
                        "cvr80_w5": float(zsw["cvr80_w"]),
                        "penetration_count": int(vis["penetration_count"]),
                        "b_phys": float(vis["b_phys"]),
                        "elapsed_sec": float(elapsed),
                    }
                    rec["convergence"].append(row)
                    print(
                        f"  [{init_mode:6s} it={budget:5d}] J={row['j_vis']:8.2f} "
                        f"MVAR={row['mvar']:.4f} CVR80={row['cvr80']:.4f} "
                        f"SOP50={row['sop50']:3d} SOPw={row['sop50_worst']:3d} "
                        f"MVARw5={row['mvar_w5']:.4f} P={row['penetration_count']:3d} "
                        f"B={row['b_phys']:6.1f} ({elapsed:.2f}s)",
                        flush=True,
                    )
                    if init_mode == "ccs" and budget == budgets[-1]:
                        best_ccs_out = out
                        best_ccs_vis = vis

            if best_ccs_out is not None and best_ccs_vis is not None:
                for breg in (0.05, 0.15, 0.30, 0.50):
                    sp = solve_adaptive_z_spacing(
                        best_ccs_out,
                        beta_pil=0.50,
                        beta_reg=breg,
                        mu=0.5,
                        eta=1.0,
                        z_step_ratio=delta_vis,
                    )
                    avis = evaluate_visibility(
                        best_ccs_out,
                        layer_heights=sp["layer_heights"],
                        z_step_ratio=delta_vis,
                        overlaps=overlaps,
                    )
                    azsw = evaluate_z_slice_window_visibility(
                        best_ccs_out,
                        layer_heights=sp["layer_heights"],
                        z_step_ratio=delta_vis,
                        window_size=5,
                    )
                    dh = sp["delta_h"]
                    srow = {
                        "beta_reg": breg,
                        "dh_min": float(min(dh)) if dh else 1.0,
                        "dh_max": float(max(dh)) if dh else 1.0,
                        "kkt_max_residual": float(sp["kkt_residual"]["max_residual"]),
                        "mvar": float(avis["mvar"]),
                        "delta_mvar": float(avis["mvar"] - best_ccs_vis["mvar"]),
                        "cvr80": float(avis["cvr80"]),
                        "delta_cvr80": float(avis["cvr80"] - best_ccs_vis["cvr80"]),
                        "sop50": int(avis["sop50"]),
                        "delta_sop50": int(avis["sop50"] - best_ccs_vis["sop50"]),
                        "mvar_w5": float(azsw["mvar_w"]),
                        "b_phys": float(avis["b_phys"]),
                        "delta_b_phys": float(avis["b_phys"] - best_ccs_vis["b_phys"]),
                    }
                    rec["beta_reg_sensitivity"].append(srow)
                    print(
                        f"    [AdaptZ breg={breg:.2f}] dh=[{srow['dh_min']:.3f},{srow['dh_max']:.3f}] "
                        f"MVAR={srow['mvar']:.4f}({srow['delta_mvar']:+.4f}) "
                        f"CVR80={srow['cvr80']:.4f}({srow['delta_cvr80']:+.4f}) "
                        f"SOP50={srow['sop50']}({srow['delta_sop50']:+d}) "
                        f"MVARw5={srow['mvar_w5']:.4f} B={srow['b_phys']:.1f}({srow['delta_b_phys']:+.1f})",
                        flush=True,
                    )

        summary["datasets"][name] = rec

    out_path = OUT_DIR / "phase1a_diag_summary.json"
    out_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"Saved Phase 1A diagnostic summary to {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
