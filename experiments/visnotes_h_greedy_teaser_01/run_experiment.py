#!/usr/bin/env python3
"""Re-run DBLP-TPAMI '13--'20 (proposed_free, seeds 0-4) at H = H_greedy = 0.950.

Purpose:
  Match panel (b)/(c) total physical height exactly to Qu et al. (2017)'s
  native greedy height (K=58, delta_ref=1/60, H_greedy=0.950) instead of
  the earlier H_ref=0.750 cap, reusing the identical Stage 1 layouts,
  two-elevation C++17 compact_search_v5 SA, and dimensionless water-filling
  adaptive spacing parameters from ``visnotes_fixed_height_final_01``.

Reads ``results/experiments/visnotes_fixed_height_final_01/`` strictly read-only
and writes all new outputs under ``results/experiments/visnotes_h_greedy_teaser_01/``.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import platform
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

# Force single-threaded BLAS before importing numpy/scipy
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_fixed_height_final_01 import fast_eval as fe  # noqa: E402
from experiments.visnotes_fixed_height_final_01 import run_final_bench as rfb  # noqa: E402
from experiments.visnotes_visibility import evaluate_visibility, extract_layers  # noqa: E402

EXPERIMENT_ID = "visnotes_h_greedy_teaser_01"
DATASET = "dblp_tpami_2020"
SEEDS = (0, 1, 2, 3, 4)
TARGET_ACC = 0.20
SOURCE_FINAL01 = ROOT / "results/experiments/visnotes_fixed_height_final_01"
OUT_DIR = ROOT / "results/experiments" / EXPERIMENT_ID


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _git_info() -> dict[str, Any]:
    def _cmd(args: list[str]) -> str:
        return subprocess.check_output(args, cwd=str(ROOT), text=True, stderr=subprocess.DEVNULL).strip()

    try:
        branch = _cmd(["git", "rev-parse", "--abbrev-ref", "HEAD"])
        commit = _cmd(["git", "rev-parse", "HEAD"])
        dirty_lines = [
            ln for ln in _cmd(["git", "status", "--porcelain"]).splitlines()
            if ln.strip() and EXPERIMENT_ID not in ln
        ]
        return {"branch": branch, "commit": commit, "dirty": bool(dirty_lines), "dirty_files": dirty_lines}
    except Exception as exc:
        return {"branch": "unknown", "commit": "unknown", "dirty": True, "error": str(exc)}


def _export_layout(
    src_layout: dict[str, Any],
    layers: np.ndarray,
    heights: list[float],
    out_path: Path,
    *,
    meta: dict[str, Any],
    delta_ref: float,
    h_target: float,
    s_factor: float,
    delta_eff: float,
    k_ref: int,
    mode_tag: str,
    wf_result: dict[str, Any] | None = None,
) -> None:
    rfb._export_layout_json(
        src_layout,
        layers,
        heights,
        out_path,
        meta=meta,
        delta_ref=delta_ref,
        k_ref=k_ref,
        h_ref=h_target,
        s_factor=s_factor,
        delta_eff=delta_eff,
        mode_tag=mode_tag,
        wf_result=wf_result,
    )


def _render_comparison_png(
    greedy_layout: dict[str, Any],
    ours_075_layout: dict[str, Any],
    ours_095_layout: dict[str, Any],
    rows_summary: dict[str, tuple[int, float, float, float]],
    delta_ref: float,
    out_png: Path,
) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection, PolyCollection
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.patches import Polygon as MplPolygon
    from experiments.visnotes_goldilocks_bench_01 import render_bench_visuals as rbv
    from experiments.visnotes_visibility import projection_matrix

    cmap = LinearSegmentedColormap.from_list("layer_soft_multi", ["#4f8f7d", "#a3a86b", "#d4a25e", "#c97b5d"])
    az, el = 45.0, 18.0
    unit_rect = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], dtype=np.float64)

    def proj(xy: np.ndarray, h: np.ndarray | float) -> np.ndarray:
        c = np.asarray(xy, dtype=np.float64) - 0.5
        a, b, d, e, z_step = projection_matrix(az, el, delta_ref)
        return np.column_stack([a * c[:, 0] + b * c[:, 1], d * c[:, 0] + e * c[:, 1] + np.asarray(h, dtype=np.float64) * z_step])

    h_max = max(float(d["layer_heights"][-1]) for d in (greedy_layout, ours_075_layout, ours_095_layout))
    pts = np.vstack([proj(unit_rect, 0.0), proj(unit_rect, h_max)])
    xmin, xmax = float(pts[:, 0].min()), float(pts[:, 0].max())
    ymin, ymax = float(pts[:, 1].min()), float(pts[:, 1].max())
    dx, dy = xmax - xmin, ymax - ymin
    xlim = (xmin - 0.03 * dx, xmax + 0.03 * dx)
    ylim = (ymin - 0.03 * dy, ymax + 0.03 * dy)

    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.8), dpi=180)
    fig.patch.set_facecolor("#ffffff")
    specs = [
        ("qu", greedy_layout, "(a) Qu et al. (2017)"),
        ("h075", ours_075_layout, "(b) Previous Ours (H = 0.750)"),
        ("h095", ours_095_layout, "(c) New Ours (H = 0.950 = Qu)"),
    ]
    for ax, (key, data, title) in zip(axes, specs, strict=True):
        xy, node_idx, rings = rbv.extract_clean_rings(data)
        layers = extract_layers(data)
        hs = np.asarray(data["layer_heights"], dtype=np.float64)
        k_count = len(hs)

        base = proj(unit_rect, 0.0)
        ax.add_patch(MplPolygon(base, closed=True, facecolor="#f4f7fa", edgecolor="#cbd5e1", linewidth=0.6, zorder=1.0))

        recs = []
        for e_idx, _, pts_r in rings:
            lv = int(layers[e_idx])
            hv = float(hs[lv])
            fp = rbv.fillet_polygon_ring(pts_r, frac=0.14)
            pr = proj(fp, hv)
            recs.append((lv, -float(pr[:, 1].mean()), e_idx, pr, hv))
        recs.sort(key=lambda r: (r[0], r[1], r[2]))

        faces_by_lv: dict[int, list] = {}
        for lv, _, _, pr, hv in recs:
            r, g, b, _ = cmap(float(np.clip(hv / h_max, 0.0, 1.0)))
            faces_by_lv.setdefault(lv, []).append((pr, (r, g, b, 0.13), (r * 0.58, g * 0.58, b * 0.58, 0.56)))

        segs_by_lv: dict[int, list] = {}
        pillars = rbv.extract_shared_vertex_pillars(data, node_idx, layers) if k_count >= 2 else []
        for v_idx, lvs, _ in pillars:
            vx, vy = float(xy[v_idx, 0]), float(xy[v_idx, 1])
            dk = -float(proj(np.array([[vx, vy]]), 0.0)[0, 1])
            for a_lv, b_lv in zip(lvs[:-1], lvs[1:]):
                p0 = proj(np.array([[vx, vy]]), float(hs[a_lv]))[0]
                p1 = proj(np.array([[vx, vy]]), float(hs[b_lv]))[0]
                segs_by_lv.setdefault(a_lv, []).append((dk, np.vstack([p0, p1])))

        span = 2.2 / max(1, k_count)
        for lv in range(k_count):
            z0 = 3.0 + lv * span
            fs = faces_by_lv.get(lv)
            if fs:
                ax.add_collection(PolyCollection([f[0] for f in fs], facecolors=[f[1] for f in fs], edgecolors=[f[2] for f in fs], linewidths=0.25, zorder=z0))
            sg = segs_by_lv.get(lv)
            if sg:
                sg.sort(key=lambda it: it[0])
                ax.add_collection(LineCollection([s[1] for s in sg], colors="#475569", linewidths=0.26, alpha=0.28, zorder=z0 + 0.7 * span))

        ax.set_xlim(*xlim)
        ax.set_ylim(*ylim)
        ax.set_aspect("equal", adjustable="box")
        ax.set_axis_off()
        kc, hp, m35, cvr = rows_summary[key]
        ax.set_title(f"{title}\nK = {kc}, H = {hp:.3f}\nMVAR@35° = {m35:.3f}, CVR80 = {cvr:.3f}", fontsize=8.5, y=-0.16, color="#0f172a")

    plt.subplots_adjust(left=0.02, right=0.98, top=0.96, bottom=0.19, wspace=0.06)
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=180, facecolor="#ffffff")
    plt.close(fig)


def main() -> None:
    t0 = time.perf_counter()
    started_utc = datetime.now(timezone.utc).isoformat()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    layout_out_dir = OUT_DIR / "layouts" / DATASET
    layout_out_dir.mkdir(parents=True, exist_ok=True)

    search_lib = ROOT / "native/build/compact_search.dll"
    if not search_lib.exists():
        raise FileNotFoundError(f"Missing native search DLL: {search_lib}")
    search_sha = _sha256(search_lib)

    # Read Qu greedy native height from final_01 (exact same baseline!).
    greedy_path = SOURCE_FINAL01 / "layouts" / DATASET / "greedy_firstfit_seed0__H_greedy__uniform.json"
    greedy_data = json.loads(greedy_path.read_text(encoding="utf-8-sig"))
    z_greedy = extract_layers(greedy_data)
    k_greedy = int(z_greedy.max()) + 1
    delta_ref = float(greedy_data["z_spacing"]["delta_ref"])
    h_greedy = float(greedy_data["z_spacing"]["total_height_phys"])
    k_ref_orig = int(greedy_data["fixed_height_meta"]["k_ref"])

    print(f"[{EXPERIMENT_ID}] Dataset={DATASET} | Qu K={k_greedy}, delta_ref={delta_ref:.8f}, H_greedy={h_greedy:.6f}", flush=True)
    assert abs(h_greedy - (k_greedy - 1) * delta_ref) < 1e-12

    # Load previous H_ref=0.750 seed 0 layout for direct before/after comparison
    prev_h075_path = SOURCE_FINAL01 / "layouts" / DATASET / "proposed_free_seed0__H_ref__two_elev_wf_best.json"
    prev_h075_data = json.loads(prev_h075_path.read_text(encoding="utf-8-sig"))

    # Evaluate Qu directly for exact parity
    q_vis35 = evaluate_visibility(greedy_data, layer_heights=greedy_data["layer_heights"], elevation=35.0, z_step_ratio=delta_ref)
    q_vis18 = evaluate_visibility(greedy_data, layer_heights=greedy_data["layer_heights"], elevation=18.0, z_step_ratio=delta_ref)
    print(f"  [Qu] K={k_greedy}, H={h_greedy:.4f}, MVAR@35={q_vis35['mvar']:.4f}, CVR80={q_vis35['cvr80']:.4f}, MVAR@18={q_vis18['mvar']:.4f}", flush=True)

    # Read previous H_ref=0.750 rows from final_01 CSV for comparison
    prev_rows: dict[int, dict[str, str]] = {}
    with (SOURCE_FINAL01 / "joint_final_per_run.csv").open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["dataset"] == DATASET and r["method"] == "proposed_free":
                prev_rows[int(r["seed"])] = r

    shared_xy_cache: dict[str, Any] = {}
    rows: list[dict[str, Any]] = []
    exported_files: list[str] = []
    input_hashes: dict[str, str] = {str(greedy_path.relative_to(ROOT)): _sha256(greedy_path)}

    seed0_new_layout: dict[str, Any] | None = None
    seed0_summary: tuple[int, float, float, float] | None = None

    for seed in SEEDS:
        s1_path = SOURCE_FINAL01 / "stage1_layouts" / DATASET / f"proposed_free_seed{seed}.json"
        input_hashes[str(s1_path.relative_to(ROOT))] = _sha256(s1_path)
        layout = json.loads(s1_path.read_text(encoding="utf-8-sig"))
        z_init = extract_layers(layout)
        fixed_k = int(z_init.max()) + 1
        sc = fe.compute_s_factor(fixed_k, h_greedy, delta_ref)
        s_val = float(sc["s_factor"])
        d_eff = float(sc["delta_eff"])

        print(f"\n  [seed {seed}] K={fixed_k}, H_target={h_greedy:.4f}, s={s_val:.4f}, delta_eff={d_eff:.6f}", flush=True)
        shared_xy = fe.SharedXYContextCache()
        vis_cache = fe.Vis35Cache()

        # Post-Stage-1 uniform @ H_greedy
        met_unif, _wf_u, inv_u, h_unif, _ = rfb._eval_with_wf(
            layout, z_init, delta_ref=delta_ref, h_ref=h_greedy, s_factor=s_val, delta_eff=d_eff,
            exp_h_phys=h_greedy, fixed_k=fixed_k, height_mode="h_greedy_post_uniform",
            spacing_kind="uniform", wf_cfg=None, shared_xy_cache=shared_xy, vis_cache=vis_cache,
            layout_key=f"{DATASET}_free_s{seed}_hg_post_u",
        )
        # Post-Stage-1 WF @ H_greedy
        met_post, wf_post, inv_p, h_post, _ = rfb._eval_with_wf(
            layout, z_init, delta_ref=delta_ref, h_ref=h_greedy, s_factor=s_val, delta_eff=d_eff,
            exp_h_phys=h_greedy, fixed_k=fixed_k, height_mode="h_greedy_post_wf_best",
            spacing_kind="wf_best", wf_cfg=rfb.WF_BEST_CFG, shared_xy_cache=shared_xy, vis_cache=vis_cache,
            layout_key=f"{DATASET}_free_s{seed}_hg_post_wf",
        )

        # Build two-elevation SA objective at H_greedy (exact same params as final_01)
        t_sa0 = time.perf_counter()
        obj, _ = rfb._build_two_elevation_objective(
            layout, fixed_k=fixed_k, delta_eff=d_eff, s_factor=s_val,
            seed=seed, budget=rfb.DEFAULT_BUDGET, search_lib_path=search_lib,
        )
        z_reopt, sa_stats, _d_init, _d_reopt = rfb._run_two_elev_sa_v5_with_fallback(
            obj, z_init, budget=rfb.DEFAULT_BUDGET, seed=seed,
            temp_mode="heuristic", target_acc=TARGET_ACC,
            search_lib_path=search_lib, check_python_parity=True,
        )
        sa_seconds = time.perf_counter() - t_sa0

        # Final WF @ H_greedy
        met_final, wf_final, inv_f, h_final, _ = rfb._eval_with_wf(
            layout, z_reopt, delta_ref=delta_ref, h_ref=h_greedy, s_factor=s_val, delta_eff=d_eff,
            exp_h_phys=h_greedy, fixed_k=fixed_k, height_mode="h_greedy_reopt_wf_best",
            spacing_kind="wf_best", wf_cfg=rfb.WF_BEST_CFG, shared_xy_cache=shared_xy, vis_cache=vis_cache,
            layout_key=f"{DATASET}_free_s{seed}_hg_reopt_wf",
        )

        # Official evaluate_visibility check for strict parity
        ev35 = evaluate_visibility(layout, layers=z_reopt, layer_heights=h_final, elevation=35.0, z_step_ratio=delta_ref)
        m35_diff = abs(float(ev35["mvar"]) - float(met_final["mvar_35"]))
        cvr_diff = abs(float(ev35["cvr80"]) - float(met_final["cvr80_35"]))
        assert m35_diff <= 1e-12, f"mvar_35 mismatch: {m35_diff}"
        assert cvr_diff <= 1e-12, f"cvr80 mismatch: {cvr_diff}"

        # Assert feasibility
        assert int(inv_f["empty_layer_count"]) == 0
        assert int(met_final["overlap_violation_count"]) == 0
        assert int(inv_f["height_order_violation_count"]) == 0
        assert bool(inv_f["passed"])

        # Export layout JSON
        out_lp = layout_out_dir / f"proposed_free_seed{seed}__H_greedy__two_elev_wf_best.json"
        meta = {
            "experiment_id": EXPERIMENT_ID,
            "dataset": DATASET,
            "method": "proposed_free",
            "seed": seed,
            "height_tag": "H_greedy_two_elev_wf_best",
            "t0_mode": "heuristic",
            "reopt_mvar_35": float(met_final["mvar_35"]),
            "reopt_cvr80_35": float(met_final["cvr80_35"]),
            "reopt_mvar_18": float(met_final["mvar_18"]),
            "reopt_sop50_35": int(met_final["sop50_35"]),
            "reopt_x25d": float(met_final["x25d"]),
            "reopt_pz": int(met_final["penetration_inclusive"]),
            "x2d": int(prev_rows[seed]["x2d"]),
        }
        _export_layout(
            layout, z_reopt, h_final, out_lp, meta=meta,
            delta_ref=delta_ref, h_target=h_greedy, s_factor=s_val, delta_eff=d_eff,
            k_ref=k_greedy, mode_tag="proposed_free_H_greedy_two_elev_wf_best", wf_result=wf_final,
        )
        exported_files.append(str(out_lp.relative_to(ROOT)))

        if seed == 0:
            out_lp_u = layout_out_dir / "proposed_free_seed0__H_greedy__uniform.json"
            _export_layout(
                layout, z_init, h_unif, out_lp_u,
                meta={"experiment_id": EXPERIMENT_ID, "dataset": DATASET, "method": "proposed_free", "seed": 0, "height_tag": "H_greedy_uniform"},
                delta_ref=delta_ref, h_target=h_greedy, s_factor=s_val, delta_eff=d_eff,
                k_ref=k_greedy, mode_tag="proposed_free_H_greedy_uniform",
            )
            exported_files.append(str(out_lp_u.relative_to(ROOT)))
            seed0_new_layout = json.loads(out_lp.read_text(encoding="utf-8-sig"))
            seed0_summary = (fixed_k, h_greedy, float(met_final["mvar_35"]), float(met_final["cvr80_35"]))

        pr = prev_rows[seed]
        row = {
            "dataset": DATASET,
            "method": "proposed_free",
            "seed": seed,
            "fixed_k": fixed_k,
            "h_target": h_greedy,
            "s_factor": s_val,
            "sa_backend": sa_stats["sa_backend"],
            "sa_seconds": round(sa_seconds, 4),
            "v5_init_rel_err": float(sa_stats["v5_vs_py_init_rel_err"]),
            "v5_reopt_rel_err": float(sa_stats["v5_vs_py_reopt_rel_err"]),
            "post_unif_mvar_35": float(met_unif["mvar_35"]),
            "post_unif_cvr80_35": float(met_unif["cvr80_35"]),
            "post_wf_mvar_35": float(met_post["mvar_35"]),
            "post_wf_cvr80_35": float(met_post["cvr80_35"]),
            "reopt_wf_mvar_35": float(met_final["mvar_35"]),
            "reopt_wf_cvr80_35": float(met_final["cvr80_35"]),
            "reopt_wf_mvar_18": float(met_final["mvar_18"]),
            "reopt_wf_sop50_35": int(met_final["sop50_35"]),
            "reopt_wf_x25d": float(met_final["x25d"]),
            "reopt_wf_pz": int(met_final["penetration_inclusive"]),
            "gap_ratio_max_min": float(wf_final["gap_ratio_max_min"]),
            "kkt_u_max": float(wf_final["kkt_u"]["max_residual"]),
            "kkt_dh_max": float(wf_final["kkt_dh"]["max_residual"]),
            "overlap_violations": int(met_final["overlap_violation_count"]),
            "empty_layers": int(inv_f["empty_layer_count"]),
            "height_order_violations": int(inv_f["height_order_violation_count"]),
            "invariant_passed": bool(inv_f["passed"]),
            "prev_h075_mvar_35": float(pr["reopt_mvar_35"]),
            "prev_h075_cvr80_35": float(pr["reopt_cvr80_35"]),
            "prev_h075_x25d": float(pr["reopt_x25d"]),
            "prev_h075_pz": int(pr["reopt_penetration_inclusive"]),
            "delta_mvar35_vs_h075": float(met_final["mvar_35"]) - float(pr["reopt_mvar_35"]),
            "delta_mvar35_vs_qu": float(met_final["mvar_35"]) - float(q_vis35["mvar"]),
            "eval_parity_mvar35_diff": m35_diff,
            "eval_parity_cvr80_diff": cvr_diff,
        }
        rows.append(row)
        print(
            f"    -> MVAR@35={row['reopt_wf_mvar_35']:.4f} (vs H=0.750: {row['delta_mvar35_vs_h075']:+.4f}, vs Qu: {row['delta_mvar35_vs_qu']:+.4f}) | "
            f"CVR80={row['reopt_wf_cvr80_35']:.4f} | X2.5D={row['reopt_wf_x25d']:.0f} | P={row['reopt_wf_pz']} | "
            f"SA={sa_seconds:.2f}s ({sa_stats['sa_backend']})",
            flush=True,
        )

    # Save CSV
    csv_path = OUT_DIR / "summary.csv"
    cols = list(rows[0].keys())
    with csv_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)

    # Visual comparison PNG (seed 0)
    assert seed0_new_layout is not None and seed0_summary is not None
    rows_sum_vis = {
        "qu": (k_greedy, h_greedy, float(q_vis35["mvar"]), float(q_vis35["cvr80"])),
        "h075": (int(prev_rows[0]["fixed_k"]), 0.750, float(prev_rows[0]["reopt_mvar_35"]), float(prev_rows[0]["reopt_cvr80_35"])),
        "h095": seed0_summary,
    }
    png_path = OUT_DIR / "figures/comparison_h_greedy_0950.png"
    _render_comparison_png(greedy_data, prev_h075_data, seed0_new_layout, rows_sum_vis, delta_ref, png_path)

    # Manifest
    elapsed = time.perf_counter() - t0
    manifest = {
        "experiment_id": EXPERIMENT_ID,
        "started_utc": started_utc,
        "finished_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_seconds": round(elapsed, 3),
        "git": _git_info(),
        "command": " ".join(sys.argv),
        "environment": {
            "python_executable": sys.executable,
            "python": platform.python_version(),
            "platform": platform.platform(),
        },
        "dll_path": str(search_lib.relative_to(ROOT)),
        "dll_sha256": search_sha,
        "parameters": {
            "dataset": DATASET,
            "seeds": list(SEEDS),
            "h_target": h_greedy,
            "k_greedy": k_greedy,
            "k_ref_orig": k_ref_orig,
            "delta_ref": delta_ref,
            "budget": rfb.DEFAULT_BUDGET,
            "wf_best_cfg": list(rfb.WF_BEST_CFG),
            "alpha_max": rfb.DEFAULT_ALPHA_MAX,
            "two_elev_lambda_c": rfb.TWO_ELEV_LAMBDA_C,
            "two_elev_eta": rfb.TWO_ELEV_ETA,
            "temp_mode": "heuristic",
            "target_acc": TARGET_ACC,
            "move_weights": list(rfb.REBAL_MOVE_WEIGHTS),
            "p_def": rfb.REBAL_P_DEF,
        },
        "qu_baseline": {
            "k": k_greedy,
            "h_phys": h_greedy,
            "mvar_35": float(q_vis35["mvar"]),
            "cvr80_35": float(q_vis35["cvr80"]),
            "mvar_18": float(q_vis18["mvar"]),
        },
        "medians_5seeds": {
            "mvar_35_h095": float(np.median([r["reopt_wf_mvar_35"] for r in rows])),
            "mvar_35_h075": float(np.median([r["prev_h075_mvar_35"] for r in rows])),
            "cvr80_35_h095": float(np.median([r["reopt_wf_cvr80_35"] for r in rows])),
            "cvr80_35_h075": float(np.median([r["prev_h075_cvr80_35"] for r in rows])),
            "x25d_h095": float(np.median([r["reopt_wf_x25d"] for r in rows])),
            "pz_h095": float(np.median([r["reopt_wf_pz"] for r in rows])),
        },
        "inputs_sha256": input_hashes,
        "exported_layouts": exported_files,
        "comparison_figure": str(png_path.relative_to(ROOT)),
        "all_invariants_passed": all(r["invariant_passed"] for r in rows),
    }
    (OUT_DIR / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n[{EXPERIMENT_ID}] DONE in {elapsed:.1f}s | med MVAR@35: H=0.750 {manifest['medians_5seeds']['mvar_35_h075']:.4f} -> H=0.950 {manifest['medians_5seeds']['mvar_35_h095']:.4f} (Qu: {q_vis35['mvar']:.4f})", flush=True)


if __name__ == "__main__":
    main()
