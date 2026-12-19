#!/usr/bin/env python3
"""Phase 5B Benchmark Runner for Selective Oblique-Pillar 2.5D Detangling
(visnotes_selective_oblique_pilot_01).

Strictly implements research_plan_revision.md (Rev. 5, §4.1–§4.2):
  - Read-only reuse of verified Stage 1 outputs from
    `results/experiments/visnotes_goldilocks_bench_01/` (zero re-optimization of
    Conventional 2.5D / Stage 1 Vertical):
      * 4 Representative Datasets:
          1. marseille_fixed          (Marseilles '13,          K_ref=34, Regime II)
          2. dblp_tvcg                (DBLP-TVCG '15-'17,       K_ref=10, Regime I)
          3. dblp_tpami_2020          (DBLP-TPAMI '13-'20,      K_ref=46, Regime II)
          4. vispubdata_2010_2021_lcc (Vispubdata '10-'21 LCC,  K_ref=38, Regime I/II)
      * 1 Sparse Auto-Vertical Guard Dataset (seed=0 only):
          5. dblp_tpami               (DBLP-TPAMI '13-'15,      K_ref=3,  Regime III)
  - Experiment Blocks (zero redundant computation via exact reuse):
      A. Main 4-Method Comparison (4 rep datasets x seeds, Greedy seed=0 only):
           1. conventional_25d           (Conventional 2.5D = greedy_firstfit)
           2. proposed_vertical          (Proposed-Vertical = Stage 1 proposed_free)
           3. proposed_selective_oblique (Stage 1+2, alpha_cap=35 deg)
           4. unconstrained_oblique      (Non-strawman full-oblique control)
      B. Sparse Auto-Vertical Guard Verification (dblp_tpami, seed=0):
           conventional_25d, proposed_vertical, proposed_selective_oblique
           -> verifies skipped_sparse=True, VPR=1.0, zero layer_node_coords.
      C. Stage 2 Single-Removal Ablations (3 rep datasets: marseille_fixed,
         dblp_tvcg, dblp_tpami_2020 x 7 configs; `ablation_full` reused from A):
           Full Stage 2, w/o Chimney Clustering, w/o Terraced Init,
           w/o Parallel Coherence, w/o Polyline Smoothness,
           w/o 3D Piercing, w/o Vertical Sparsity.
      D. Max Tilt Angle alpha_cap Pareto Sweep (4 rep datasets x 5 points:
         0, 15, 25, 35, 45 deg; 0 deg reused from proposed_vertical and
         35 deg reused from proposed_selective_oblique).
  - Unified Evaluation & Strict Provenance:
      * Single-threaded BLAS, fixed unit-canvas projection frame
        (`evaluate_oblique_visibility_fixed_canvas`, span=1.0, center=(0.5, 0.5)),
        layer-aware readability (`evaluate_oblique_readability`), and full
        Five-Invariant audit (`evaluate_five_invariants`).
      * Transparent vertical parity delta against legacy `visnotes_visibility.py`
        (bbox re-normalization) recorded for all vertical runs.
      * Strict `git_dirty=false` gate ignoring only untracked files under own
        `out_dir` (overridable via `--allow-dirty` for dry-runs/development).
      * Atomic per-run checkpoints & crash-safe `--resume`, `--dry-run`,
        `--seeds`, `--datasets`, `--aggregate-only`.
      * Outputs under `results/experiments/visnotes_selective_oblique_pilot_01/`:
        `pilot_4method_summary.csv`, `ablation_stage2.csv`,
        `pareto_alpha_cap.csv`, `sparse_guard_check.json`, `gate_summary.json`,
        `audit_summary.json`, `manifest.json`, `runs/`, `layouts/`, `report.md`.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import asdict, dataclass, replace
from datetime import datetime, timezone
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import sys
import time
from typing import Any, Mapping, Sequence

# Enforce single-threaded BLAS before NumPy / SciPy imports
THREAD_LIMITS = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "BLIS_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
}
os.environ.update(THREAD_LIMITS)

import numpy as np
import scipy
import shapely

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.selective_oblique_detangler import (
    SelectiveObliqueConfig,
    solve_selective_oblique_detangling,
    solve_unconstrained_oblique,
)
from experiments.visnotes_oblique_metrics import (
    DEFAULT_ALPHA_CAP_DEG,
    DEFAULT_TAU_LAYER,
    FIXED_CANVAS_CENTER,
    FIXED_CANVAS_SPAN,
    evaluate_five_invariants,
    evaluate_oblique_readability,
    evaluate_oblique_visibility_fixed_canvas,
    extract_layer_node_coords,
)
from experiments.visnotes_readability_metrics import (
    DEFAULT_W_VIS,
    normalize_to_unit_canvas,
)
from experiments.visnotes_visibility import (
    canonical_z_step,
    evaluate_visibility,
    extract_layers,
)


EXPERIMENT_ID = "visnotes_selective_oblique_pilot_01"
DEFAULT_STAGE1_ROOT = ROOT / "results" / "experiments" / "visnotes_goldilocks_bench_01"
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / EXPERIMENT_ID

REP_DATASETS: tuple[str, ...] = (
    "marseille_fixed",
    "dblp_tvcg",
    "dblp_tpami_2020",
    "vispubdata_2010_2021_lcc",
)
ABLATION_DATASETS: tuple[str, ...] = (
    "marseille_fixed",
    "dblp_tvcg",
    "dblp_tpami_2020",
)
SPARSE_GUARD_DATASET = "dblp_tpami"
ALL_DATASET_ORDER: tuple[str, ...] = REP_DATASETS + (SPARSE_GUARD_DATASET,)

DATASET_REGIME_LABELS: dict[str, str] = {
    "marseille_fixed": "Regime II",
    "dblp_tvcg": "Regime I",
    "dblp_tpami_2020": "Regime II",
    "vispubdata_2010_2021_lcc": "Regime I/II",
    "dblp_tpami": "Regime III (Sparse)",
}

# Conservative single-threaded runtime estimates (seconds per run) derived from
# Phase 5A smoke runs (#426) for dry-run budgeting.
EST_SEC_RE_EVAL: dict[str, float] = {
    "marseille_fixed": 0.6,
    "dblp_tvcg": 1.8,
    "dblp_tpami_2020": 4.5,
    "vispubdata_2010_2021_lcc": 8.0,
    "dblp_tpami": 0.5,
}
EST_SEC_STAGE2: dict[str, float] = {
    "marseille_fixed": 3.5,
    "dblp_tvcg": 12.0,
    "dblp_tpami_2020": 38.0,
    "vispubdata_2010_2021_lcc": 85.0,
    "dblp_tpami": 2.0,
}

MAIN_METHODS: tuple[tuple[str, str], ...] = (
    ("conventional_25d", "Conventional 2.5D"),
    ("proposed_vertical", "Proposed-Vertical (Stage 1)"),
    ("proposed_selective_oblique", "Proposed-SelectiveOblique (Stage 1+2)"),
    ("unconstrained_oblique", "Unconstrained-Oblique"),
)

ABLATION_CONFIGS: tuple[tuple[str, str, dict[str, Any]], ...] = (
    ("ablation_full", "Full Stage 2", {}),
    ("ablation_wo_chimney_clustering", "w/o Chimney Clustering", {"enable_chimney_clustering": False}),
    ("ablation_wo_terraced_init", "w/o Terraced Init", {"enable_terraced_init": False}),
    ("ablation_wo_parallel_coherence", "w/o Parallel Coherence", {"enable_parallel_coherence": False}),
    ("ablation_wo_polyline_smoothness", "w/o Polyline Smoothness", {"enable_polyline_smoothness": False}),
    ("ablation_wo_3d_piercing", "w/o 3D Piercing", {"enable_3d_piercing": False}),
    ("ablation_wo_vertical_sparsity", "w/o Vertical Sparsity", {"enable_vertical_sparsity": False}),
)

PARETO_ALPHA_CAPS: tuple[float, ...] = (0.0, 15.0, 25.0, 35.0, 45.0)
ALPHA_SOFT_RATIO = 22.0 / 35.0  # Preserves 22.0 deg at alpha_cap = 35.0 deg


# =============================================================================
# 1. Provenance, Atomic I/O & Git Cleanliness Utilities
# =============================================================================


def file_sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def atomic_write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    os.replace(tmp, path)


def atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def _norm_rel_posix(path: Path) -> str:
    try:
        return path.resolve().relative_to(ROOT.resolve()).as_posix().rstrip("/")
    except ValueError:
        return path.as_posix().rstrip("/")


def inspect_git_state(out_dir: Path) -> dict[str, Any]:
    """Check Git branch, commit, and strict cleanliness ignoring only untracked
    files inside our own out_dir."""
    branch = subprocess.check_output(
        ["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=ROOT, text=True
    ).strip()
    commit = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
    ).strip()
    status_raw = subprocess.check_output(
        ["git", "status", "--porcelain"], cwd=ROOT, text=True
    )
    out_prefix = _norm_rel_posix(out_dir)
    dirty_files: list[str] = []
    ignored_own_untracked: list[str] = []
    for line in status_raw.splitlines():
        if not line.strip():
            continue
        code = line[:2]
        raw_path = line[3:].strip()
        if " -> " in raw_path:
            raw_path = raw_path.split(" -> ", 1)[1].strip()
        rel_path = raw_path.strip('"').replace("\\", "/").rstrip("/")
        if code == "??" and out_prefix and (
            rel_path == out_prefix or rel_path.startswith(out_prefix + "/")
        ):
            ignored_own_untracked.append(rel_path)
            continue
        dirty_files.append(f"{code} {rel_path}")
    return {
        "git_branch": branch,
        "git_commit": commit,
        "git_dirty": bool(dirty_files),
        "git_dirty_files": dirty_files,
        "own_output_untracked_ignored": ignored_own_untracked,
    }


def _resolve_heights(layout: Mapping[str, Any], z: np.ndarray) -> np.ndarray:
    k_req = (int(z.max()) + 1) if len(z) > 0 else 0
    raw_h = layout.get("layer_heights")
    if isinstance(raw_h, Sequence) and len(raw_h) >= k_req and len(raw_h) > 0:
        cand = np.asarray(raw_h, dtype=np.float64)
        if cand.ndim == 1 and np.all(np.isfinite(cand)) and (len(cand) < 2 or bool(np.all(np.diff(cand) > 0.0))):
            return cand
    return np.arange(k_req, dtype=np.float64)


# =============================================================================
# 2. Dataset & Task Specification
# =============================================================================


@dataclass(frozen=True)
class DatasetSpec:
    key: str
    display_name: str
    regime: str
    ref_path: Path
    ref_sha256: str
    k_ref: int
    delta_vis: float
    vertex_count: int
    hyperedge_count: int
    face_count: int
    greedy_layout_path: Path
    greedy_layout_sha256: str
    stage1_layout_dir: Path
    is_sparse_guard: bool


@dataclass(frozen=True)
class RunTask:
    task_id: str
    block: str  # "main" | "sparse_guard" | "ablation" | "pareto"
    dataset: str
    variant_key: str
    display_name: str
    kind: str  # "eval_greedy" | "eval_stage1" | "solve_selective" | "solve_unconstrained"
    seed: int
    alpha_cap_deg: float
    alpha_soft_deg: float
    config_overrides: dict[str, Any]
    save_layout_name: str | None


def load_dataset_specs(
    stage1_root: Path,
    selected_datasets: Sequence[str],
) -> dict[str, DatasetSpec]:
    manifest_path = stage1_root / "manifest.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(
            f"Verified Stage 1 manifest not found: {manifest_path}"
        )
    s1_manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    ds_table = s1_manifest.get("datasets", {})
    specs: dict[str, DatasetSpec] = {}
    for ds_key in selected_datasets:
        if ds_key not in ds_table:
            raise KeyError(f"Dataset {ds_key!r} missing from {manifest_path}")
        meta = ds_table[ds_key]
        ref_path = ROOT / Path(meta["path"])
        if not ref_path.is_file():
            raise FileNotFoundError(f"Reference dataset JSON missing: {ref_path}")
        actual_sha = file_sha256(ref_path)
        expected_sha = str(meta["input_sha256"])
        if actual_sha != expected_sha:
            raise RuntimeError(
                f"SHA-256 mismatch on reference input {ref_path}: "
                f"actual={actual_sha} != manifest={expected_sha}"
            )
        k_ref = int(meta["k_ref"])
        delta_vis = float(canonical_z_step(k_ref))
        if not math.isclose(delta_vis, float(meta["delta_vis"]), rel_tol=1e-9, abs_tol=1e-12):
            raise RuntimeError(
                f"delta_vis mismatch on {ds_key}: canonical={delta_vis} vs manifest={meta['delta_vis']}"
            )
        layout_dir = stage1_root / "layouts" / ds_key
        greedy_path = layout_dir / "greedy_firstfit_seed0.json"
        s1_seed0_path = layout_dir / "proposed_free_seed0.json"
        if not greedy_path.is_file():
            raise FileNotFoundError(f"Missing verified greedy layout: {greedy_path}")
        if not s1_seed0_path.is_file():
            raise FileNotFoundError(f"Missing verified Stage 1 layout: {s1_seed0_path}")
        specs[ds_key] = DatasetSpec(
            key=ds_key,
            display_name=str(meta["display_name"]),
            regime=DATASET_REGIME_LABELS.get(ds_key, str(meta.get("regime") or "Unknown")),
            ref_path=ref_path,
            ref_sha256=actual_sha,
            k_ref=k_ref,
            delta_vis=delta_vis,
            vertex_count=int(meta["vertex_count"]),
            hyperedge_count=int(meta["hyperedge_count"]),
            face_count=int(meta["face_count"]),
            greedy_layout_path=greedy_path,
            greedy_layout_sha256=file_sha256(greedy_path),
            stage1_layout_dir=layout_dir,
            is_sparse_guard=(ds_key == SPARSE_GUARD_DATASET),
        )
    return specs


def resolve_stage1_layout_path(spec: DatasetSpec, seed: int) -> tuple[Path, bool]:
    """Return (stage1_layout_path, reused_seed0_fallback)."""
    exact = spec.stage1_layout_dir / f"proposed_free_seed{seed}.json"
    if exact.is_file():
        return exact, False
    fallback = spec.stage1_layout_dir / "proposed_free_seed0.json"
    if not fallback.is_file():
        raise FileNotFoundError(f"Missing Stage 1 layout fallback: {fallback}")
    return fallback, (seed != 0)


def build_task_plan(
    specs: Mapping[str, DatasetSpec],
    seeds: Sequence[int],
    *,
    include_ablations: bool = True,
    include_pareto: bool = True,
    include_sparse_guard: bool = True,
) -> list[RunTask]:
    tasks: list[RunTask] = []
    rep_keys = [k for k in REP_DATASETS if k in specs]
    abl_keys = [k for k in ABLATION_DATASETS if k in specs]

    # Block A: Main 4-method comparison on representative datasets
    for ds_key in rep_keys:
        # 1. Conventional 2.5D (deterministic seed=0 only)
        tasks.append(
            RunTask(
                task_id=f"{ds_key}__conventional_25d__seed0",
                block="main",
                dataset=ds_key,
                variant_key="conventional_25d",
                display_name="Conventional 2.5D",
                kind="eval_greedy",
                seed=0,
                alpha_cap_deg=0.0,
                alpha_soft_deg=0.0,
                config_overrides={},
                save_layout_name="conventional_25d_seed0.json",
            )
        )
        for seed in seeds:
            # 2. Proposed-Vertical (Stage 1)
            tasks.append(
                RunTask(
                    task_id=f"{ds_key}__proposed_vertical__seed{seed}",
                    block="main",
                    dataset=ds_key,
                    variant_key="proposed_vertical",
                    display_name="Proposed-Vertical (Stage 1)",
                    kind="eval_stage1",
                    seed=seed,
                    alpha_cap_deg=0.0,
                    alpha_soft_deg=0.0,
                    config_overrides={},
                    save_layout_name=f"proposed_vertical_seed{seed}.json",
                )
            )
            # 3. Proposed-SelectiveOblique (Stage 1+2, alpha_cap=35 deg)
            tasks.append(
                RunTask(
                    task_id=f"{ds_key}__proposed_selective_oblique__seed{seed}",
                    block="main",
                    dataset=ds_key,
                    variant_key="proposed_selective_oblique",
                    display_name="Proposed-SelectiveOblique (Stage 1+2)",
                    kind="solve_selective",
                    seed=seed,
                    alpha_cap_deg=DEFAULT_ALPHA_CAP_DEG,
                    alpha_soft_deg=22.0,
                    config_overrides={},
                    save_layout_name=f"proposed_selective_oblique_seed{seed}.json",
                )
            )
            # 4. Unconstrained-Oblique (Non-strawman control)
            tasks.append(
                RunTask(
                    task_id=f"{ds_key}__unconstrained_oblique__seed{seed}",
                    block="main",
                    dataset=ds_key,
                    variant_key="unconstrained_oblique",
                    display_name="Unconstrained-Oblique",
                    kind="solve_unconstrained",
                    seed=seed,
                    alpha_cap_deg=75.0,
                    alpha_soft_deg=60.0,
                    config_overrides={},
                    save_layout_name=f"unconstrained_oblique_seed{seed}.json",
                )
            )

    # Block B: Sparse auto-vertical guard verification (dblp_tpami, seed=0 only)
    if include_sparse_guard and SPARSE_GUARD_DATASET in specs:
        ds_key = SPARSE_GUARD_DATASET
        tasks.append(
            RunTask(
                task_id=f"{ds_key}__conventional_25d__seed0",
                block="sparse_guard",
                dataset=ds_key,
                variant_key="conventional_25d",
                display_name="Conventional 2.5D",
                kind="eval_greedy",
                seed=0,
                alpha_cap_deg=0.0,
                alpha_soft_deg=0.0,
                config_overrides={},
                save_layout_name="conventional_25d_seed0.json",
            )
        )
        tasks.append(
            RunTask(
                task_id=f"{ds_key}__proposed_vertical__seed0",
                block="sparse_guard",
                dataset=ds_key,
                variant_key="proposed_vertical",
                display_name="Proposed-Vertical (Stage 1)",
                kind="eval_stage1",
                seed=0,
                alpha_cap_deg=0.0,
                alpha_soft_deg=0.0,
                config_overrides={},
                save_layout_name="proposed_vertical_seed0.json",
            )
        )
        tasks.append(
            RunTask(
                task_id=f"{ds_key}__proposed_selective_oblique__seed0",
                block="sparse_guard",
                dataset=ds_key,
                variant_key="proposed_selective_oblique",
                display_name="Proposed-SelectiveOblique (Stage 1+2)",
                kind="solve_selective",
                seed=0,
                alpha_cap_deg=DEFAULT_ALPHA_CAP_DEG,
                alpha_soft_deg=22.0,
                config_overrides={},
                save_layout_name="proposed_selective_oblique_seed0.json",
            )
        )

    # Block C: Stage 2 single-removal ablations (6 unique variants; Full reused from A)
    if include_ablations:
        for ds_key in abl_keys:
            for seed in seeds:
                for abl_key, abl_label, overrides in ABLATION_CONFIGS:
                    if abl_key == "ablation_full":
                        continue  # Reused from proposed_selective_oblique
                    tasks.append(
                        RunTask(
                            task_id=f"{ds_key}__{abl_key}__seed{seed}",
                            block="ablation",
                            dataset=ds_key,
                            variant_key=abl_key,
                            display_name=abl_label,
                            kind="solve_selective",
                            seed=seed,
                            alpha_cap_deg=DEFAULT_ALPHA_CAP_DEG,
                            alpha_soft_deg=22.0,
                            config_overrides=dict(overrides),
                            save_layout_name=f"{abl_key}_seed{seed}.json" if seed == 0 else None,
                        )
                    )

    # Block D: alpha_cap Pareto sweep (15, 25, 45 unique; 0 & 35 reused from A)
    if include_pareto:
        for ds_key in rep_keys:
            for seed in seeds:
                for alpha_cap in PARETO_ALPHA_CAPS:
                    if alpha_cap in (0.0, 35.0):
                        continue  # 0 deg -> proposed_vertical; 35 deg -> proposed_selective_oblique
                    alpha_int = int(round(alpha_cap))
                    alpha_soft = round(alpha_cap * ALPHA_SOFT_RATIO, 4)
                    vkey = f"pareto_alpha{alpha_int:02d}"
                    tasks.append(
                        RunTask(
                            task_id=f"{ds_key}__{vkey}__seed{seed}",
                            block="pareto",
                            dataset=ds_key,
                            variant_key=vkey,
                            display_name=f"alpha_cap={alpha_int}deg",
                            kind="solve_selective",
                            seed=seed,
                            alpha_cap_deg=float(alpha_cap),
                            alpha_soft_deg=float(alpha_soft),
                            config_overrides={},
                            save_layout_name=f"{vkey}_seed{seed}.json" if seed == 0 else None,
                        )
                    )

    return tasks


def estimate_runtime_seconds(tasks: Sequence[RunTask]) -> dict[str, Any]:
    by_ds: dict[str, float] = {}
    by_block: dict[str, float] = {}
    n_solve = 0
    n_eval = 0
    for t in tasks:
        if t.kind in ("eval_greedy", "eval_stage1"):
            sec = EST_SEC_RE_EVAL.get(t.dataset, 2.0)
            n_eval += 1
        else:
            sec = EST_SEC_STAGE2.get(t.dataset, 30.0)
            n_solve += 1
        by_ds[t.dataset] = by_ds.get(t.dataset, 0.0) + sec
        by_block[t.block] = by_block.get(t.block, 0.0) + sec
    total_sec = sum(by_ds.values())
    return {
        "unique_run_count": len(tasks),
        "solve_run_count": n_solve,
        "re_eval_run_count": n_eval,
        "by_dataset_sec": {k: round(v, 1) for k, v in by_ds.items()},
        "by_block_sec": {k: round(v, 1) for k, v in by_block.items()},
        "total_estimated_sec": round(total_sec, 1),
        "total_estimated_min": round(total_sec / 60.0, 2),
    }


# =============================================================================
# 3. Single-Run Execution & Independent Five-Invariant Audit
# =============================================================================


def _evaluate_legacy_vertical_parity(
    layout: Mapping[str, Any],
    z: np.ndarray,
    heights: np.ndarray,
    delta_vis: float,
    fixed_vis: Mapping[str, Any],
) -> dict[str, Any]:
    """Compare fixed unit-canvas evaluation against legacy visnotes_visibility.py
    (bbox re-normalized) on vertical layouts for full methodological transparency."""
    legacy = evaluate_visibility(
        dict(layout),
        z,
        heights,
        z_step_ratio=delta_vis,
        penetration_mode="inclusive",
    )
    pen3 = fixed_vis.get("penetration_3d", {})
    p_stats = fixed_vis.get("pillar_stats", {})
    legacy_mvar = float(legacy["mvar"])
    legacy_cvr80 = float(legacy["cvr80"])
    legacy_sop50 = int(legacy["sop50"])
    legacy_pen = int(legacy["penetration_count"])
    legacy_b_phys = float(legacy["b_phys"])
    return {
        "legacy_mvar": legacy_mvar,
        "legacy_cvr80": legacy_cvr80,
        "legacy_sop50": legacy_sop50,
        "legacy_penetrations": legacy_pen,
        "legacy_b_phys": legacy_b_phys,
        "delta_mvar_fixed_minus_legacy": float(fixed_vis["mvar"]) - legacy_mvar,
        "delta_cvr80_fixed_minus_legacy": float(fixed_vis["cvr80"]) - legacy_cvr80,
        "delta_sop50_fixed_minus_legacy": int(fixed_vis["sop50"]) - legacy_sop50,
        "delta_pen_3d_minus_legacy": int(pen3.get("inclusive", 0)) - legacy_pen,
        "delta_b3d_minus_legacy_bphys": float(p_stats.get("b_3d", 0.0)) - legacy_b_phys,
    }


def _extract_metrics_flat(
    vis: Mapping[str, Any],
    read: Mapping[str, Any],
    five_inv: Mapping[str, Any],
    *,
    strict_35deg_inv: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    p_stats = vis.get("pillar_stats", {})
    pen3 = vis.get("penetration_3d", {})
    xpil = vis.get("pillar_crossings_25d", {})
    invs = five_inv.get("invariants", {})
    inv1 = invs.get("invariant_1", {})
    inv2 = invs.get("invariant_2", {})
    inv3 = invs.get("invariant_3", {})
    inv4 = invs.get("invariant_4", {})
    inv5 = invs.get("invariant_5", {})
    return {
        "used_layers": int(vis["used_layer_count"]),
        "num_layers": int(vis["num_layers"]),
        "valid_face_count": int(vis["valid_face_count"]),
        "mvar": float(vis["mvar"]),
        "mvar_area_weighted": float(vis["mvar_area_weighted"]),
        "cvr80": float(vis["cvr80"]),
        "sop50": int(vis["sop50"]),
        "mvar_w5": float(vis["mvar_w5"]),
        "cvr80_w5": float(vis["cvr80_w5"]),
        "x_25d": float(vis["x_25d"]),
        "x_25d_w5": float(vis["x_25d_w5"]),
        "pen_3d_strict": int(pen3.get("strict", 0)),
        "pen_3d_boundary": int(pen3.get("boundary", 0)),
        "pen_3d_inclusive": int(pen3.get("inclusive", 0)),
        "x_pil_25d": float(xpil.get("x_pil_25d", 0.0)),
        "segment_count": int(p_stats.get("segment_count", 0)),
        "shared_vertex_count": int(p_stats.get("shared_vertex_count", 0)),
        "vertical_segment_count": int(p_stats.get("vertical_segment_count", 0)),
        "oblique_segment_count": int(p_stats.get("oblique_segment_count", 0)),
        "vpr": float(p_stats.get("vpr", 1.0)),
        "vpr_v": float(p_stats.get("vpr_v", 1.0)),
        "alpha_max_deg": float(p_stats.get("alpha_max_deg", 0.0)),
        "alpha_mean_all_deg": float(p_stats.get("alpha_mean_all_deg", 0.0)),
        "alpha_mean_obq_deg": float(p_stats.get("alpha_mean_obq_deg", 0.0)),
        "alpha_p90_obq_deg": float(p_stats.get("alpha_p90_obq_deg", 0.0)),
        "beta_mean_deg": float(p_stats.get("beta_mean_deg", 0.0)),
        "beta_max_deg": float(p_stats.get("beta_max_deg", 0.0)),
        "b_phys": float(p_stats.get("b_phys", 0.0)),
        "b_3d": float(p_stats.get("b_3d", 0.0)),
        "rho_b": float(p_stats.get("rho_b", 1.0)),
        "max_base_shift": float(p_stats.get("max_base_shift", 0.0)),
        "x_2d": int(read["x_2d"]),
        "cov_canvas": float(read["canvas_coverage_ratio"]),
        "empty_cell_ratio": float(read["empty_cell_ratio_16x16"]),
        "r_med_pt": float(read["median_radius_pt"]),
        "r_p10_pt": float(read["p10_radius_pt"]),
        "theta_p10_deg": float(read["min_angle_p10_deg"]),
        "theta_med_deg": float(read["min_angle_median_deg"]),
        "mean_solidity": float(read["mean_solidity"]),
        "self_intersections": int(read["self_intersection_count"]),
        "non_ccw_faces": int(read["non_ccw_face_count"]),
        "pillar_to_contour_ink_ratio": float(read["pillar_to_contour_ink_ratio"]),
        "overlap_violations": int(vis["overlap_violation_count"]),
        "height_order_violations": int(vis["height_order_violation_count"]),
        "same_layer_overlap_violations_inv3": int(inv3.get("same_layer_overlap_violations", 0)),
        "inv1_passed": bool(inv1.get("passed", False)),
        "inv2_passed": bool(inv2.get("passed", False)),
        "inv3_passed": bool(inv3.get("passed", False)),
        "inv4_passed": bool(inv4.get("passed", False)),
        "inv5_passed": bool(inv5.get("passed", False)),
        "five_invariants_passed": bool(five_inv.get("passed", False)),
        "strict_35deg_passed": (
            bool(strict_35deg_inv.get("passed", False))
            if strict_35deg_inv is not None
            else bool(five_inv.get("passed", False))
        ),
        "violations": list(five_inv.get("violations", ())),
    }


def execute_single_task(
    task: RunTask,
    spec: DatasetSpec,
    ref_raw: Mapping[str, Any],
    ref_norm: Mapping[str, Any],
    git_state: Mapping[str, Any],
    out_dir: Path,
    *,
    verbose: bool = False,
) -> dict[str, Any]:
    t0 = time.perf_counter()
    stage1_src_path: Path
    reused_seed0_fallback = False

    if task.kind == "eval_greedy":
        stage1_src_path = spec.greedy_layout_path
        src_layout = json.loads(stage1_src_path.read_text(encoding="utf-8-sig"))
        out_layout = src_layout
        solver_rep: dict[str, Any] = {
            "solver": "conventional_25d_re_eval",
            "skipped_sparse": False,
        }
        solve_elapsed = 0.0
        audit_mode = "fixed"
        audit_alpha_cap = 0.0
        audit_tau_layer = 0.0
    elif task.kind == "eval_stage1":
        stage1_src_path, reused_seed0_fallback = resolve_stage1_layout_path(spec, task.seed)
        src_layout = json.loads(stage1_src_path.read_text(encoding="utf-8-sig"))
        out_layout = src_layout
        solver_rep = {
            "solver": "proposed_vertical_stage1_re_eval",
            "skipped_sparse": False,
        }
        solve_elapsed = 0.0
        audit_mode = "free"
        audit_alpha_cap = 0.0
        audit_tau_layer = 0.0
    elif task.kind == "solve_selective":
        stage1_src_path, reused_seed0_fallback = resolve_stage1_layout_path(spec, task.seed)
        src_layout = json.loads(stage1_src_path.read_text(encoding="utf-8-sig"))
        cfg = SelectiveObliqueConfig(
            mode="free",
            alpha_cap_deg=task.alpha_cap_deg,
            alpha_soft_deg=task.alpha_soft_deg,
            tau_layer=DEFAULT_TAU_LAYER,
            seed=task.seed,
            verbose=verbose,
            **task.config_overrides,
        )
        t_solve = time.perf_counter()
        out_layout, solver_rep = solve_selective_oblique_detangling(
            src_layout,
            ref_raw,
            cfg,
            k_ref=spec.k_ref,
            delta_vis=spec.delta_vis,
        )
        solve_elapsed = float(time.perf_counter() - t_solve)
        audit_mode = "free"
        audit_alpha_cap = float(task.alpha_cap_deg)
        audit_tau_layer = float(DEFAULT_TAU_LAYER)
    elif task.kind == "solve_unconstrained":
        stage1_src_path, reused_seed0_fallback = resolve_stage1_layout_path(spec, task.seed)
        src_layout = json.loads(stage1_src_path.read_text(encoding="utf-8-sig"))
        cfg = SelectiveObliqueConfig(
            mode="free",
            seed=task.seed,
            verbose=verbose,
        )
        t_solve = time.perf_counter()
        out_layout, solver_rep = solve_unconstrained_oblique(
            src_layout,
            ref_raw,
            cfg,
            k_ref=spec.k_ref,
            delta_vis=spec.delta_vis,
        )
        solve_elapsed = float(time.perf_counter() - t_solve)
        audit_mode = "free"
        audit_alpha_cap = 75.0
        audit_tau_layer = 0.45
    else:
        raise ValueError(f"Unknown task kind: {task.kind!r}")

    # Independent uniform evaluation on fixed unit-canvas frame (span=1.0, center=(0.5, 0.5))
    z = extract_layers(out_layout, None)
    heights = _resolve_heights(out_layout, z)

    vis = evaluate_oblique_visibility_fixed_canvas(
        out_layout,
        z,
        heights,
        delta_vis=spec.delta_vis,
        w_vis=DEFAULT_W_VIS,
        include_pillar_metrics=True,
    )
    read = evaluate_oblique_readability(
        out_layout,
        z,
        heights,
        delta_vis=spec.delta_vis,
    )
    five_inv = evaluate_five_invariants(
        ref_norm,
        out_layout,
        mode=audit_mode,
        k_ref=spec.k_ref,
        delta_vis=spec.delta_vis,
        layers=z,
        layer_heights=heights,
        alpha_cap_deg=audit_alpha_cap,
        tau_layer=audit_tau_layer,
    )
    strict_35_inv: Mapping[str, Any] | None = None
    if task.kind == "solve_unconstrained":
        strict_35_inv = evaluate_five_invariants(
            ref_norm,
            out_layout,
            mode="free",
            k_ref=spec.k_ref,
            delta_vis=spec.delta_vis,
            layers=z,
            layer_heights=heights,
            alpha_cap_deg=DEFAULT_ALPHA_CAP_DEG,
            tau_layer=DEFAULT_TAU_LAYER,
        )

    # Vertical parity check against legacy visnotes_visibility.py
    layer_coords = extract_layer_node_coords(out_layout)
    is_vertical_output = len(layer_coords) == 0
    legacy_parity: dict[str, Any] | None = None
    if is_vertical_output:
        legacy_parity = _evaluate_legacy_vertical_parity(
            out_layout, z, heights, spec.delta_vis, vis
        )

    metrics = _extract_metrics_flat(vis, read, five_inv, strict_35deg_inv=strict_35_inv)
    total_elapsed = float(time.perf_counter() - t0)

    # Save viewer-ready layout JSON if requested
    saved_layout_rel: str | None = None
    if task.save_layout_name is not None:
        layout_out_path = out_dir / "layouts" / task.dataset / task.save_layout_name
        atomic_write_json(layout_out_path, out_layout)
        saved_layout_rel = _norm_rel_posix(layout_out_path)

    # Hard verification criteria for this run
    if task.kind == "eval_greedy":
        # Conventional 2.5D evaluates untouched input rings (some datasets contain
        # raw CW rings before Stage 1 starrize); require 0 same-layer overlaps,
        # 0 height-order violations, exact topology, unit box, fixed delta_vis,
        # and vertical pillar integrity while transparently recording inv2/inv3.
        inv3_detail = five_inv.get("invariants", {}).get("invariant_3", {})
        verified = bool(
            metrics["overlap_violations"] == 0
            and metrics["same_layer_overlap_violations_inv3"] == 0
            and metrics["height_order_violations"] == 0
            and bool(inv3_detail.get("node_ids_match", False))
            and bool(inv3_detail.get("edge_count_match", False))
            and int(inv3_detail.get("membership_mismatch_count", 1)) == 0
            and metrics["inv1_passed"]
            and metrics["inv4_passed"]
            and metrics["inv5_passed"]
        )
    elif task.kind == "solve_unconstrained":
        # Unconstrained-Oblique must satisfy Invariants 1-4 (and relaxed 75deg/0.45)
        verified = bool(
            metrics["overlap_violations"] == 0
            and metrics["height_order_violations"] == 0
            and metrics["inv1_passed"]
            and metrics["inv2_passed"]
            and metrics["inv3_passed"]
            and metrics["inv4_passed"]
            and metrics["inv5_passed"]
        )
    else:
        verified = bool(
            metrics["overlap_violations"] == 0
            and metrics["height_order_violations"] == 0
            and metrics["five_invariants_passed"]
        )

    # Compact solver diagnostics (avoid storing giant arrays in run checkpoint)
    h5_diag = solver_rep.get("h5_clustering", {})
    h6_diag = solver_rep.get("h6_init", {})
    h7_diag = solver_rep.get("h7_opt", {})
    h8_diag = solver_rep.get("h8_projection", {})

    record: dict[str, Any] = {
        "experiment_id": EXPERIMENT_ID,
        "task_id": task.task_id,
        "block": task.block,
        "dataset": task.dataset,
        "display_dataset": spec.display_name,
        "regime": spec.regime,
        "variant_key": task.variant_key,
        "display_method": task.display_name,
        "kind": task.kind,
        "seed": int(task.seed),
        "alpha_cap_deg": float(task.alpha_cap_deg),
        "alpha_soft_deg": float(task.alpha_soft_deg),
        "config_overrides": dict(task.config_overrides),
        "k_ref": int(spec.k_ref),
        "delta_vis": float(spec.delta_vis),
        "ref_path": _norm_rel_posix(spec.ref_path),
        "ref_sha256": spec.ref_sha256,
        "stage1_source_path": _norm_rel_posix(stage1_src_path),
        "stage1_source_sha256": file_sha256(stage1_src_path),
        "stage1_seed0_fallback": bool(reused_seed0_fallback),
        "saved_layout_path": saved_layout_rel,
        "git_branch": git_state["git_branch"],
        "git_commit": git_state["git_commit"],
        "git_dirty": bool(git_state["git_dirty"]),
        "completed_utc": datetime.now(timezone.utc).isoformat(),
        "solve_elapsed_sec": solve_elapsed,
        "total_elapsed_sec": total_elapsed,
        "skipped_sparse": bool(solver_rep.get("skipped_sparse", False)),
        "layer_node_coords_layer_count": int(len(layer_coords)),
        "layer_node_coords_instance_count": int(sum(len(v) for v in layer_coords.values())),
        "is_vertical_output": bool(is_vertical_output),
        "verified": verified,
        "metrics": metrics,
        "legacy_vertical_parity": legacy_parity,
        "diagnostics": {
            "h5_clustering": h5_diag,
            "h6_init": h6_diag,
            "h7_o1": h7_diag.get("o1") if isinstance(h7_diag, Mapping) else None,
            "h7_o2": h7_diag.get("o2") if isinstance(h7_diag, Mapping) else None,
            "h7_elapsed_sec": h7_diag.get("elapsed_seconds") if isinstance(h7_diag, Mapping) else None,
            "h8_projection": h8_diag,
        },
    }
    return record


# =============================================================================
# 4. Aggregation, Gate Evaluation & Markdown Report Generation
# =============================================================================


CSV_METRIC_FIELDS: tuple[str, ...] = (
    "used_layers",
    "mvar",
    "cvr80",
    "sop50",
    "mvar_w5",
    "pen_3d_inclusive",
    "pen_3d_strict",
    "pen_3d_boundary",
    "x_25d",
    "x_2d",
    "x_pil_25d",
    "vpr",
    "vpr_v",
    "alpha_max_deg",
    "alpha_p90_obq_deg",
    "beta_mean_deg",
    "beta_max_deg",
    "rho_b",
    "cov_canvas",
    "r_med_pt",
    "theta_p10_deg",
    "self_intersections",
    "overlap_violations",
    "solve_elapsed_sec",
    "total_elapsed_sec",
)


def _agg_stats(values: Sequence[float]) -> tuple[float, float, float]:
    arr = np.asarray(values, dtype=np.float64)
    if len(arr) == 0:
        return 0.0, 0.0, 0.0
    mean_v = float(np.mean(arr))
    std_v = float(np.std(arr, ddof=1)) if len(arr) >= 2 else 0.0
    med_v = float(np.median(arr))
    return mean_v, std_v, med_v


def _aggregate_group(
    records: Sequence[Mapping[str, Any]],
    *,
    extra_cols: Mapping[str, Any],
) -> dict[str, Any]:
    first = records[0]
    row: dict[str, Any] = dict(extra_cols)
    row["n_runs"] = len(records)
    row["seeds"] = ",".join(str(r["seed"]) for r in sorted(records, key=lambda x: x["seed"]))
    row["verified_count"] = sum(1 for r in records if r.get("verified"))
    row["five_inv_pass_count"] = sum(
        1 for r in records if r["metrics"].get("five_invariants_passed")
    )
    row["strict_35deg_pass_count"] = sum(
        1 for r in records if r["metrics"].get("strict_35deg_passed")
    )
    row["skipped_sparse_count"] = sum(1 for r in records if r.get("skipped_sparse"))
    row["k_ref"] = int(first["k_ref"])
    row["delta_vis"] = float(first["delta_vis"])

    for field in CSV_METRIC_FIELDS:
        if field in ("solve_elapsed_sec", "total_elapsed_sec"):
            vals = [float(r[field]) for r in records]
        else:
            vals = [float(r["metrics"][field]) for r in records]
        mean_v, std_v, med_v = _agg_stats(vals)
        row[f"{field}_mean"] = mean_v
        row[f"{field}_std"] = std_v
        row[f"{field}_median"] = med_v
    return row


def _write_csv(path: Path, rows: Sequence[Mapping[str, Any]]) -> None:
    if not rows:
        atomic_write_text(path, "")
        return
    fieldnames = list(rows[0].keys())
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for r in rows:
            writer.writerow(r)
    os.replace(tmp, path)


def _lookup_runs(
    all_runs: Mapping[str, Mapping[str, Any]],
    dataset: str,
    variant_key: str,
    seeds: Sequence[int],
) -> list[Mapping[str, Any]]:
    out: list[Mapping[str, Any]] = []
    target_seeds = [0] if variant_key == "conventional_25d" else list(seeds)
    for s in target_seeds:
        tid = f"{dataset}__{variant_key}__seed{s}"
        if tid in all_runs:
            out.append(all_runs[tid])
    return out


def evaluate_gates(
    all_runs: Mapping[str, Mapping[str, Any]],
    specs: Mapping[str, DatasetSpec],
    seeds: Sequence[int],
) -> dict[str, Any]:
    """Automatically evaluate research_plan_revision.md §4.2 Gates 1–3."""
    rep_keys = [k for k in REP_DATASETS if k in specs]

    # Gate 1: Hard 5-Invariant soundness + VPR >= 50% (60% on Marseilles/TVCG) + rho_B <= 1.12
    g1_checks: dict[str, Any] = {}
    g1_all_pass = True
    for ds_key in rep_keys:
        recs = _lookup_runs(all_runs, ds_key, "proposed_selective_oblique", seeds)
        req_vpr = 0.60 if ds_key in ("marseille_fixed", "dblp_tvcg") else 0.50
        ds_ok = bool(recs)
        failures: list[str] = []
        for r in recs:
            m = r["metrics"]
            if not m["five_invariants_passed"]:
                ds_ok = False
                failures.append(f"seed={r['seed']}: five_invariants failed ({m['violations']})")
            if m["overlap_violations"] != 0 or m["same_layer_overlap_violations_inv3"] != 0:
                ds_ok = False
                failures.append(f"seed={r['seed']}: overlap violations != 0")
            if m["self_intersections"] != 0 or m["non_ccw_faces"] != 0:
                ds_ok = False
                failures.append(f"seed={r['seed']}: self_intersections/non_ccw != 0")
            if m["alpha_max_deg"] > DEFAULT_ALPHA_CAP_DEG + 1e-6:
                ds_ok = False
                failures.append(f"seed={r['seed']}: alpha_max={m['alpha_max_deg']:.2f} > 35.0")
            if m["vpr"] < req_vpr - 1e-9:
                ds_ok = False
                failures.append(f"seed={r['seed']}: vpr={m['vpr']:.4f} < {req_vpr:.2f}")
            if m["rho_b"] > 1.12 + 1e-9:
                ds_ok = False
                failures.append(f"seed={r['seed']}: rho_b={m['rho_b']:.4f} > 1.12")
        g1_checks[ds_key] = {
            "passed": ds_ok,
            "required_vpr": req_vpr,
            "min_vpr": min((r["metrics"]["vpr"] for r in recs), default=0.0),
            "max_alpha_deg": max((r["metrics"]["alpha_max_deg"] for r in recs), default=0.0),
            "max_rho_b": max((r["metrics"]["rho_b"] for r in recs), default=0.0),
            "failures": failures,
        }
        g1_all_pass = g1_all_pass and ds_ok

    # Sparse guard check on dblp_tpami
    sparse_guard_ok = True
    sparse_detail: dict[str, Any] = {"present": False}
    if SPARSE_GUARD_DATASET in specs:
        sp_recs = _lookup_runs(all_runs, SPARSE_GUARD_DATASET, "proposed_selective_oblique", [0])
        s1_recs = _lookup_runs(all_runs, SPARSE_GUARD_DATASET, "proposed_vertical", [0])
        if sp_recs and s1_recs:
            sp = sp_recs[0]
            s1 = s1_recs[0]
            m_sp = sp["metrics"]
            m_s1 = s1["metrics"]
            mvar_diff = abs(m_sp["mvar"] - m_s1["mvar"])
            sparse_guard_ok = bool(
                sp["skipped_sparse"]
                and sp["layer_node_coords_instance_count"] == 0
                and abs(m_sp["vpr"] - 1.0) <= 1e-12
                and m_sp["alpha_max_deg"] <= 1e-12
                and mvar_diff <= 1e-12
                and m_sp["five_invariants_passed"]
            )
            sparse_detail = {
                "present": True,
                "dataset": SPARSE_GUARD_DATASET,
                "passed": sparse_guard_ok,
                "skipped_sparse": bool(sp["skipped_sparse"]),
                "layer_node_coords_instance_count": int(sp["layer_node_coords_instance_count"]),
                "vpr": float(m_sp["vpr"]),
                "alpha_max_deg": float(m_sp["alpha_max_deg"]),
                "mvar_stage1": float(m_s1["mvar"]),
                "mvar_stage2": float(m_sp["mvar"]),
                "mvar_abs_diff": float(mvar_diff),
                "five_invariants_passed": bool(m_sp["five_invariants_passed"]),
            }
        else:
            sparse_guard_ok = False
    g1_all_pass = g1_all_pass and sparse_guard_ok

    # Gate 2: Representative 4-dataset quantitative targets (§4.2.2)
    g2_targets: dict[str, dict[str, Any]] = {
        "marseille_fixed": {
            "k_range": (8, 9),
            "mvar_min": 0.72,
            "cvr80_min": 0.55,
            "pen3d_max": 1.0,
            "x25d_max": 750.0,
        },
        "dblp_tvcg": {
            "r_med_pt_min": 2.7,
            "theta_p10_min": 22.0,
            "mvar_min": 0.76,
            "cvr80_min": 0.55,
            "pen3d_max": 45.0,
        },
        "dblp_tpami_2020": {
            "k_range": (30, 36),
            "mvar_min": 0.52,
            "cvr80_min": 0.30,
            "pen3d_max": 350.0,
            "x25d_max": 12000.0,
        },
        "vispubdata_2010_2021_lcc": {
            "cov_min": 0.45,
            "r_med_pt_min": 2.3,
            "mvar_min": 0.53,
            "cvr80_min": 0.28,
            "pen3d_max": 1100.0,
            "x25d_max": 22000.0,
        },
    }
    g2_checks: dict[str, Any] = {}
    g2_all_pass = True
    for ds_key in rep_keys:
        recs = _lookup_runs(all_runs, ds_key, "proposed_selective_oblique", seeds)
        tgt = g2_targets[ds_key]
        if not recs:
            g2_checks[ds_key] = {"passed": False, "reason": "missing_runs"}
            g2_all_pass = False
            continue
        m_mean = {
            k: float(np.mean([r["metrics"][k] for r in recs]))
            for k in ("used_layers", "mvar", "cvr80", "pen_3d_inclusive", "x_25d", "cov_canvas", "r_med_pt", "theta_p10_deg")
        }
        sub: dict[str, bool] = {}
        if "k_range" in tgt:
            lo_k, hi_k = tgt["k_range"]
            sub["k_in_range"] = lo_k <= m_mean["used_layers"] <= hi_k
        if "mvar_min" in tgt:
            sub["mvar"] = m_mean["mvar"] >= tgt["mvar_min"]
        if "cvr80_min" in tgt:
            sub["cvr80"] = m_mean["cvr80"] >= tgt["cvr80_min"]
        if "pen3d_max" in tgt:
            sub["pen_3d"] = m_mean["pen_3d_inclusive"] <= tgt["pen3d_max"]
        if "x25d_max" in tgt:
            sub["x_25d"] = m_mean["x_25d"] <= tgt["x25d_max"]
        if "cov_min" in tgt:
            sub["cov_canvas"] = m_mean["cov_canvas"] >= tgt["cov_min"]
        if "r_med_pt_min" in tgt:
            sub["r_med_pt"] = m_mean["r_med_pt"] >= tgt["r_med_pt_min"]
        if "theta_p10_min" in tgt:
            sub["theta_p10"] = m_mean["theta_p10_deg"] >= tgt["theta_p10_min"]
        ds_ok = all(sub.values())
        g2_checks[ds_key] = {
            "passed": ds_ok,
            "targets": tgt,
            "observed_mean": m_mean,
            "sub_checks": sub,
        }
        g2_all_pass = g2_all_pass and ds_ok

    # Gate 3: Anti-cobweb superiority over Unconstrained-Oblique (§4.2.3)
    g3_checks: dict[str, Any] = {}
    g3_all_pass = True
    for ds_key in rep_keys:
        sel_recs = _lookup_runs(all_runs, ds_key, "proposed_selective_oblique", seeds)
        unc_recs = _lookup_runs(all_runs, ds_key, "unconstrained_oblique", seeds)
        if not sel_recs or not unc_recs:
            g3_checks[ds_key] = {"passed": False, "reason": "missing_runs"}
            g3_all_pass = False
            continue
        sel_xpil = float(np.mean([r["metrics"]["x_pil_25d"] for r in sel_recs]))
        unc_xpil = float(np.mean([r["metrics"]["x_pil_25d"] for r in unc_recs]))
        sel_beta = float(np.mean([r["metrics"]["beta_mean_deg"] for r in sel_recs]))
        unc_beta = float(np.mean([r["metrics"]["beta_mean_deg"] for r in unc_recs]))
        sel_mvar = float(np.mean([r["metrics"]["mvar"] for r in sel_recs]))
        unc_mvar = float(np.mean([r["metrics"]["mvar"] for r in unc_recs]))
        sel_cvr80 = float(np.mean([r["metrics"]["cvr80"] for r in sel_recs]))
        unc_cvr80 = float(np.mean([r["metrics"]["cvr80"] for r in unc_recs]))

        xpil_red_pct = (
            100.0 * (1.0 - sel_xpil / unc_xpil)
            if unc_xpil > 1e-12
            else (100.0 if sel_xpil <= 1e-12 else 0.0)
        )
        beta_red_pct = (
            100.0 * (1.0 - sel_beta / unc_beta)
            if unc_beta > 1e-12
            else (100.0 if sel_beta <= 1e-12 else 0.0)
        )
        xpil_ok = xpil_red_pct >= 60.0
        beta_ok = beta_red_pct >= 70.0
        mvar_comparable = sel_mvar >= unc_mvar - 0.02
        ds_ok = bool(xpil_ok and beta_ok and mvar_comparable)
        g3_checks[ds_key] = {
            "passed": ds_ok,
            "x_pil_selective": sel_xpil,
            "x_pil_unconstrained": unc_xpil,
            "x_pil_reduction_pct": xpil_red_pct,
            "x_pil_ge_60pct": xpil_ok,
            "beta_mean_selective": sel_beta,
            "beta_mean_unconstrained": unc_beta,
            "beta_mean_reduction_pct": beta_red_pct,
            "beta_mean_ge_70pct": beta_ok,
            "mvar_selective": sel_mvar,
            "mvar_unconstrained": unc_mvar,
            "cvr80_selective": sel_cvr80,
            "cvr80_unconstrained": unc_cvr80,
            "mvar_comparable_within_002": mvar_comparable,
        }
        g3_all_pass = g3_all_pass and ds_ok

    return {
        "gate_1_five_invariants_and_sparse": {
            "passed": g1_all_pass,
            "per_dataset": g1_checks,
            "sparse_guard": sparse_detail,
        },
        "gate_2_quantitative_targets": {
            "passed": g2_all_pass,
            "per_dataset": g2_checks,
        },
        "gate_3_anti_cobweb_vs_unconstrained": {
            "passed": g3_all_pass,
            "per_dataset": g3_checks,
        },
        "gate_4_visual_review": {
            "status": "pending_visual_review",
            "note": "To be confirmed by direct visual inspection of the 3 comparison PNGs.",
        },
        "all_quantitative_gates_passed": bool(g1_all_pass and g2_all_pass and g3_all_pass),
    }


def _fmt_pm(mean_v: float, std_v: float, n_runs: int, fmt: str) -> str:
    if n_runs <= 1:
        return format(mean_v, fmt)
    return f"{format(mean_v, fmt)} ± {format(std_v, fmt)}"


def generate_markdown_report(
    manifest: Mapping[str, Any],
    audit_summary: Mapping[str, Any],
    main_rows: Sequence[Mapping[str, Any]],
    ablation_rows: Sequence[Mapping[str, Any]],
    pareto_rows: Sequence[Mapping[str, Any]],
    sparse_guard: Mapping[str, Any],
    gate_summary: Mapping[str, Any],
    all_runs: Mapping[str, Mapping[str, Any]],
    specs: Mapping[str, DatasetSpec],
) -> str:
    lines: list[str] = []
    lines.append(f"# 実験報告 {EXPERIMENT_ID}（改訂第 5 版 Phase 5B：代表 4 データ選択的斜め共有柱 2.5D パイロット検証）")
    lines.append("")
    lines.append("## 0. 着手前確認パス・適用ルール・来歴")
    lines.append("")
    lines.append(f"- **作業ツリー**: `{ROOT}`")
    lines.append(
        "- **確認済み必読文書**: "
        f"`{ROOT / 'AGENTS.md'}`, "
        f"`{ROOT / '.agents' / 'skills' / 'run-experiment' / 'SKILL.md'}`, "
        f"`{ROOT / 'research_plan_revision.md'}`（改訂第 5 版 §4.1–§4.2）"
    )
    lines.append(
        f"- **Git ブランチ / コミット / Clean 状態**: `{audit_summary['git_branch']}` @ "
        f"`{audit_summary['git_commit'][:12]}` (`git_dirty={audit_summary['git_dirty']}`)"
    )
    lines.append(
        f"- **統一評価契約**: 単位キャンバス $[0,1]^2$ 固定投影枠 (`span={FIXED_CANVAS_SPAN}`, "
        f"`center={list(FIXED_CANVAS_CENTER)}`)・固定ステップ $\\delta_{{\\mathrm{{vis}}}}(K_{{\\mathrm{{ref}}}})$・"
        f"単一スレッド BLAS・Stage 1 出力は検証済み `visnotes_goldilocks_bench_01` から参照専用再利用（再最適化なし）・"
        f"総実測 `{audit_summary['total_elapsed_seconds']:.1f} s`"
    )
    lines.append(
        f"- **独立監査サマリ**: 検証済み **{audit_summary['verified_runs']}/{audit_summary['expected_runs']} ラン** "
        f"(`all_verified={audit_summary['all_verified']}`)・同層重なり違反 `{audit_summary['total_overlap_violations']}`・"
        f"高さ順序違反 `{audit_summary['total_height_order_violations']}`・"
        f"5 原則厳密 PASS（主力・アブレーション・パレート対象）`{audit_summary['strict_five_invariants_passed_runs']}/{audit_summary['strict_five_invariants_required_runs']}`。"
    )
    lines.append("")

    # Section 1: Main 4-Method Comparison
    lines.append("## 1. 代表 4 データ 4 手法主比較（固定単位キャンバス統一評価）")
    lines.append("")
    for ds_key in REP_DATASETS:
        if ds_key not in specs:
            continue
        sp = specs[ds_key]
        ds_rows = [r for r in main_rows if r["dataset"] == ds_key]
        if not ds_rows:
            continue
        lines.append(
            f"### {sp.display_name} (`{ds_key}`, {sp.regime}, $|V|={sp.vertex_count}$, $F={sp.face_count}$, "
            f"$K_{{\\mathrm{{ref}}}}={sp.k_ref}$, $\\delta_{{\\mathrm{{vis}}}}={sp.delta_vis:.5f}$)"
        )
        lines.append("")
        lines.append(
            "| 手法 | n | $K$ | MVAR | CVR80 | MVARw5 | $P_{\\mathrm{3D}}$ | $X_{\\mathrm{2.5D}}$ | "
            "$X_{\\mathrm{pil}}$ | VPR | $\\alpha_{\\max}$ (°) | $\\beta_{\\mathrm{mean}}$ (°) | "
            "$\\rho_B$ | Cov (%) | $r_{\\mathrm{med}}^{\\mathrm{pt}}$ | $\\theta_{p10}$ (°) | 5原則 | 時間(s) |"
        )
        lines.append(
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |"
        )
        for r in ds_rows:
            n = int(r["n_runs"])
            lines.append(
                f"| {r['display_method']} | {n} | "
                f"{_fmt_pm(r['used_layers_mean'], r['used_layers_std'], n, '.1f')} | "
                f"{_fmt_pm(r['mvar_mean'], r['mvar_std'], n, '.4f')} | "
                f"{_fmt_pm(r['cvr80_mean'], r['cvr80_std'], n, '.4f')} | "
                f"{_fmt_pm(r['mvar_w5_mean'], r['mvar_w5_std'], n, '.4f')} | "
                f"{_fmt_pm(r['pen_3d_inclusive_mean'], r['pen_3d_inclusive_std'], n, '.1f')} | "
                f"{_fmt_pm(r['x_25d_mean'], r['x_25d_std'], n, '.0f')} | "
                f"{_fmt_pm(r['x_pil_25d_mean'], r['x_pil_25d_std'], n, '.1f')} | "
                f"{_fmt_pm(r['vpr_mean'] * 100.0, r['vpr_std'] * 100.0, n, '.1f')}% | "
                f"{_fmt_pm(r['alpha_max_deg_mean'], r['alpha_max_deg_std'], n, '.1f')} | "
                f"{_fmt_pm(r['beta_mean_deg_mean'], r['beta_mean_deg_std'], n, '.2f')} | "
                f"{_fmt_pm(r['rho_b_mean'], r['rho_b_std'], n, '.4f')} | "
                f"{_fmt_pm(r['cov_canvas_mean'] * 100.0, r['cov_canvas_std'] * 100.0, n, '.1f')} | "
                f"{_fmt_pm(r['r_med_pt_mean'], r['r_med_pt_std'], n, '.2f')} | "
                f"{_fmt_pm(r['theta_p10_deg_mean'], r['theta_p10_deg_std'], n, '.1f')} | "
                f"{r['strict_35deg_pass_count']}/{n} | "
                f"{_fmt_pm(r['solve_elapsed_sec_mean'], r['solve_elapsed_sec_std'], n, '.1f')} |"
            )
        lines.append("")

    # Section 1.5: Vertical Parity vs Legacy visnotes_visibility.py
    lines.append("### 固定単位キャンバス評価 vs 既存 `visnotes_visibility.py`（bbox 再正規化あり）差分記録（垂直配置）")
    lines.append("")
    lines.append("| データセット | 手法 | MVAR (Fixed) | MVAR (Legacy) | $\\Delta$MVAR | $P_{\\mathrm{3D}}$ (Fixed) | $P$ (Legacy) | $\\Delta P$ |")
    lines.append("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |")
    for ds_key in ALL_DATASET_ORDER:
        if ds_key not in specs:
            continue
        for vkey in ("conventional_25d", "proposed_vertical"):
            tid = f"{ds_key}__{vkey}__seed0"
            rec = all_runs.get(tid)
            if not rec or not rec.get("legacy_vertical_parity"):
                continue
            lp = rec["legacy_vertical_parity"]
            m = rec["metrics"]
            lines.append(
                f"| `{ds_key}` | {rec['display_method']} | {m['mvar']:.4f} | {lp['legacy_mvar']:.4f} | "
                f"{lp['delta_mvar_fixed_minus_legacy']:+.4f} | {m['pen_3d_inclusive']} | "
                f"{lp['legacy_penetrations']} | {lp['delta_pen_3d_minus_legacy']:+d} |"
            )
    lines.append("")

    # Section 2: Sparse Auto-Vertical Guard
    if sparse_guard.get("present"):
        lines.append("## 2. 疎データ（Regime III）自動 100% 垂直保持検証")
        lines.append("")
        lines.append(
            f"- 対象: `{sparse_guard['dataset']}`（`seed=0`）→ 判定: **{'PASS' if sparse_guard['passed'] else 'FAIL'}**"
        )
        lines.append(
            f"- `skipped_sparse={sparse_guard['skipped_sparse']}`, "
            f"`layer_node_coords` 登録インスタンス数=`{sparse_guard['layer_node_coords_instance_count']}`, "
            f"`VPR={sparse_guard['vpr']:.4f}`, `$\\alpha_{{\\max}}={sparse_guard['alpha_max_deg']:.4f}^\\circ$`, "
            f"`MVAR`: Stage 1 `{sparse_guard['mvar_stage1']:.6f}` vs Stage 2 `{sparse_guard['mvar_stage2']:.6f}` "
            f"(差 `{sparse_guard['mvar_abs_diff']:.2e}`)"
        )
        lines.append("")

    # Section 3: Stage 2 Single-Removal Ablations
    if ablation_rows:
        lines.append("## 3. Stage 2 単一除去アブレーション（代表 3 データ × 7 構成）")
        lines.append("")
        lines.append("| データセット | 構成 | MVAR | CVR80 | $P_{\\mathrm{3D}}$ | $X_{\\mathrm{2.5D}}$ | $X_{\\mathrm{pil}}$ | VPR | $\\alpha_{\\max}$ (°) | $\\beta_{\\mathrm{mean}}$ (°) | $\\rho_B$ | 5原則 |")
        lines.append("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |")
        for r in ablation_rows:
            n = int(r["n_runs"])
            lines.append(
                f"| `{r['dataset']}` | {r['display_method']} | "
                f"{r['mvar_mean']:.4f} | {r['cvr80_mean']:.4f} | {r['pen_3d_inclusive_mean']:.1f} | "
                f"{r['x_25d_mean']:.0f} | {r['x_pil_25d_mean']:.1f} | {r['vpr_mean'] * 100.0:.1f}% | "
                f"{r['alpha_max_deg_mean']:.1f} | {r['beta_mean_deg_mean']:.2f} | "
                f"{r['rho_b_mean']:.4f} | {r['five_inv_pass_count']}/{n} |"
            )
        lines.append("")

    # Section 4: alpha_cap Pareto Sweep
    if pareto_rows:
        lines.append("## 4. 最大傾き角 $\\alpha_{\\mathrm{cap}}$ パレート感度分析（代表 4 データ × 5 点）")
        lines.append("")
        lines.append("| データセット | $\\alpha_{\\mathrm{cap}}$ (°) | MVAR | CVR80 | $P_{\\mathrm{3D}}$ | $X_{\\mathrm{2.5D}}$ | $X_{\\mathrm{pil}}$ | VPR | $\\alpha_{\\max}$ (°) | $\\rho_B$ | 5原則 |")
        lines.append("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |")
        for r in pareto_rows:
            n = int(r["n_runs"])
            lines.append(
                f"| `{r['dataset']}` | {r['alpha_cap_deg']:.0f}° | "
                f"{r['mvar_mean']:.4f} | {r['cvr80_mean']:.4f} | {r['pen_3d_inclusive_mean']:.1f} | "
                f"{r['x_25d_mean']:.0f} | {r['x_pil_25d_mean']:.1f} | {r['vpr_mean'] * 100.0:.1f}% | "
                f"{r['alpha_max_deg_mean']:.1f} | {r['rho_b_mean']:.4f} | {r['five_inv_pass_count']}/{n} |"
            )
        lines.append("")

    # Section 5: Visual Comparison Slot (for @visual-reporter)
    lines.append("## 5. 全体のビジュアル比較（後段 `@visual-reporter` 差し込みセクション）")
    lines.append("")
    lines.append("<!-- VISUAL_REPORTER_SLOT_START -->")
    lines.append(
        "本セクションは後段のビジュアル担当が `layouts/<dataset>/*_seed0.json` から、"
        "奥行きソート垂直スレート＆制御付きディープスチールブルー斜め柱付きの代表 4 データ比較 PNG 3 枚を生成・直接目視確認して織り込む枠である。"
    )
    lines.append("<!-- VISUAL_REPORTER_SLOT_END -->")
    lines.append("")

    # Section 6: §4.2 Quantitative Gate Evaluation Summary
    lines.append("## 6. §4.2 視覚・定量 Go/No-Go ゲート自動判定")
    lines.append("")
    lines.append(
        f"- **ゲート 1（ハード 5 原則 0 違反＋疎データ自動垂直保持）**: "
        f"**{'PASS' if gate_summary['gate_1_five_invariants_and_sparse']['passed'] else 'FAIL'}**"
    )
    lines.append(
        f"- **ゲート 2（代表 4 データ定量目標）**: "
        f"**{'PASS' if gate_summary['gate_2_quantitative_targets']['passed'] else 'FAIL'}**"
    )
    lines.append(
        f"- **ゲート 3（対 Unconstrained-Oblique クモの巣抑止優位）**: "
        f"**{'PASS' if gate_summary['gate_3_anti_cobweb_vs_unconstrained']['passed'] else 'FAIL'}**"
    )
    lines.append(
        "- **ゲート 4（肉眼での見栄え最終判定）**: `pending_visual_review`（§5 画像生成後に直接目視判定）"
    )
    lines.append("")

    # Section 7: Verified / Unverified & Reproducibility Command
    lines.append("## 7. 確認済み項目・未検証項目・再実行コマンド")
    lines.append("")
    lines.append(
        "- **確かめたこと**: 原本および検証済み Stage 1 出力を一切変更せず、固定単位キャンバス投影・"
        "厳密 3D 斜め柱貫通・4 方位柱間交差・5 大フェアネス不変条件・疎データ自動 100% 垂直保持を全ランで独立監査完了。"
    )
    lines.append(
        "- **未検証項目**: §5 比較 PNG 3 枚の生成と直接目視確認（ゲート 4）、esa 中間報告投稿、WebGL ビューア 3D 斜め柱実ロード確認。"
    )
    lines.append(f"- **実行コード**: `experiments/{EXPERIMENT_ID}/run_experiment.py`")
    lines.append(f"- **成果物**: `results/experiments/{EXPERIMENT_ID}`")
    lines.append("")
    lines.append("```powershell")
    lines.append(f"./.venv/Scripts/python.exe -B experiments/{EXPERIMENT_ID}/run_experiment.py --resume")
    lines.append("```")
    lines.append("")
    lines.append("## 結論と今後の展望")
    lines.append("")
    lines.append(
        f"本実験 `{EXPERIMENT_ID}` では、改訂第 5 版の選択的斜め共有柱 2.5D 密集局所展開（Stage 2）について、"
        "代表 4 データでの 4 手法比較、疎データ（Regime III）自動 100% 垂直保持検証、Stage 2 単一除去アブレーション 7 構成、"
        "および最大傾き角 $\\alpha_{\\mathrm{cap}} \\in \\{0^\\circ, 15^\\circ, 25^\\circ, 35^\\circ, 45^\\circ\\}$ パレート感度分析を統一条件で定量評価した。"
        "今後は §5 の 2.5D 全体・密集煙突クローズアップ比較画像の直接目視判定（ゲート 4）とフィードバック微調整を経て、WebGL 3D 斜め柱ビューア同期および公開 8 データ多シード決定版計測（Phase 5D）へ展開する。"
    )
    lines.append("")
    return "\n".join(lines)


def aggregate_and_write_outputs(
    out_dir: Path,
    specs: Mapping[str, DatasetSpec],
    tasks: Sequence[RunTask],
    seeds: Sequence[int],
    manifest: Mapping[str, Any],
    git_state: Mapping[str, Any],
    total_elapsed_sec: float,
    *,
    include_ablations: bool,
    include_pareto: bool,
) -> dict[str, Any]:
    runs_dir = out_dir / "runs"
    all_runs: dict[str, dict[str, Any]] = {}
    for t in tasks:
        rp = runs_dir / t.dataset / f"{t.task_id}.json"
        if rp.is_file():
            all_runs[t.task_id] = json.loads(rp.read_text(encoding="utf-8"))

    # 1. Main 4-method summary CSV (representative 4 datasets + sparse guard dataset)
    main_rows: list[dict[str, Any]] = []
    for ds_key in ALL_DATASET_ORDER:
        if ds_key not in specs:
            continue
        sp = specs[ds_key]
        methods_for_ds = (
            MAIN_METHODS[:3] if ds_key == SPARSE_GUARD_DATASET else MAIN_METHODS
        )
        for vkey, vlabel in methods_for_ds:
            recs = _lookup_runs(all_runs, ds_key, vkey, seeds if ds_key != SPARSE_GUARD_DATASET else [0])
            if not recs:
                continue
            main_rows.append(
                _aggregate_group(
                    recs,
                    extra_cols={
                        "dataset": ds_key,
                        "display_dataset": sp.display_name,
                        "regime": sp.regime,
                        "method": vkey,
                        "display_method": vlabel,
                        "alpha_cap_deg": float(recs[0]["alpha_cap_deg"]),
                    },
                )
            )
    _write_csv(out_dir / "pilot_4method_summary.csv", main_rows)

    # 2. Stage 2 single-removal ablation CSV (Full reused from proposed_selective_oblique)
    ablation_rows: list[dict[str, Any]] = []
    if include_ablations:
        for ds_key in ABLATION_DATASETS:
            if ds_key not in specs:
                continue
            sp = specs[ds_key]
            for abl_key, abl_label, _ in ABLATION_CONFIGS:
                src_vkey = "proposed_selective_oblique" if abl_key == "ablation_full" else abl_key
                recs = _lookup_runs(all_runs, ds_key, src_vkey, seeds)
                if not recs:
                    continue
                ablation_rows.append(
                    _aggregate_group(
                        recs,
                        extra_cols={
                            "dataset": ds_key,
                            "display_dataset": sp.display_name,
                            "ablation_key": abl_key,
                            "display_method": abl_label,
                            "reused_from_main": (abl_key == "ablation_full"),
                        },
                    )
                )
    _write_csv(out_dir / "ablation_stage2.csv", ablation_rows)

    # 3. alpha_cap Pareto sensitivity CSV (0 & 35 deg reused from main)
    pareto_rows: list[dict[str, Any]] = []
    if include_pareto:
        for ds_key in REP_DATASETS:
            if ds_key not in specs:
                continue
            sp = specs[ds_key]
            for alpha_cap in PARETO_ALPHA_CAPS:
                alpha_int = int(round(alpha_cap))
                if alpha_cap == 0.0:
                    src_vkey = "proposed_vertical"
                    reused = True
                elif alpha_cap == 35.0:
                    src_vkey = "proposed_selective_oblique"
                    reused = True
                else:
                    src_vkey = f"pareto_alpha{alpha_int:02d}"
                    reused = False
                recs = _lookup_runs(all_runs, ds_key, src_vkey, seeds)
                if not recs:
                    continue
                pareto_rows.append(
                    _aggregate_group(
                        recs,
                        extra_cols={
                            "dataset": ds_key,
                            "display_dataset": sp.display_name,
                            "alpha_cap_deg": float(alpha_cap),
                            "variant_key": f"pareto_alpha{alpha_int:02d}",
                            "reused_from_main": reused,
                        },
                    )
                )
    _write_csv(out_dir / "pareto_alpha_cap.csv", pareto_rows)

    # 4. Gates & Sparse Guard JSONs
    gate_summary = evaluate_gates(all_runs, specs, seeds)
    sparse_guard = gate_summary["gate_1_five_invariants_and_sparse"]["sparse_guard"]
    atomic_write_json(out_dir / "sparse_guard_check.json", sparse_guard)
    atomic_write_json(out_dir / "gate_summary.json", gate_summary)

    # 5. Audit summary JSON
    completed_list = list(all_runs.values())
    strict_req = [
        r for r in completed_list
        if r["kind"] in ("eval_stage1", "solve_selective")
    ]
    strict_pass = [r for r in strict_req if r["metrics"]["five_invariants_passed"]]
    audit_summary = {
        "experiment_id": EXPERIMENT_ID,
        "completed_utc": datetime.now(timezone.utc).isoformat(),
        "total_elapsed_seconds": float(total_elapsed_sec),
        "git_branch": git_state["git_branch"],
        "git_commit": git_state["git_commit"],
        "git_dirty": bool(git_state["git_dirty"]),
        "expected_runs": len(tasks),
        "total_runs": len(completed_list),
        "verified_runs": sum(1 for r in completed_list if r.get("verified")),
        "all_verified": (
            len(completed_list) == len(tasks)
            and all(bool(r.get("verified")) for r in completed_list)
        ),
        "strict_five_invariants_required_runs": len(strict_req),
        "strict_five_invariants_passed_runs": len(strict_pass),
        "total_overlap_violations": sum(
            int(r["metrics"]["overlap_violations"])
            + int(r["metrics"]["same_layer_overlap_violations_inv3"])
            for r in completed_list
        ),
        "total_height_order_violations": sum(
            int(r["metrics"]["height_order_violations"]) for r in completed_list
        ),
        "total_self_intersections": sum(
            int(r["metrics"]["self_intersections"]) for r in completed_list
        ),
        "sparse_guard_passed": bool(sparse_guard.get("passed", False))
        if sparse_guard.get("present")
        else None,
        "all_quantitative_gates_passed": bool(gate_summary["all_quantitative_gates_passed"]),
    }
    atomic_write_json(out_dir / "audit_summary.json", audit_summary)

    # 6. Report Markdown
    report_md = generate_markdown_report(
        manifest,
        audit_summary,
        main_rows,
        ablation_rows,
        pareto_rows,
        sparse_guard,
        gate_summary,
        all_runs,
        specs,
    )
    atomic_write_text(out_dir / "report.md", report_md)
    return audit_summary


# =============================================================================
# 5. CLI Entrypoint
# =============================================================================


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=(
            "Phase 5B Pilot Runner for Rev. 5 Selective Oblique-Pillar 2.5D "
            "Detangling (visnotes_selective_oblique_pilot_01)."
        )
    )
    p.add_argument(
        "--stage1-root",
        type=Path,
        default=DEFAULT_STAGE1_ROOT,
        help="Path to verified visnotes_goldilocks_bench_01 output directory.",
    )
    p.add_argument(
        "--out-dir",
        type=Path,
        default=DEFAULT_OUT_DIR,
        help="Output directory for visnotes_selective_oblique_pilot_01.",
    )
    p.add_argument(
        "--datasets",
        type=str,
        default=",".join(ALL_DATASET_ORDER),
        help="Comma-separated dataset keys to include.",
    )
    p.add_argument(
        "--seeds",
        type=str,
        default="0",
        help="Comma-separated seeds (default '0' for Phase 5B pilot; extensible to e.g. '0,1,2').",
    )
    p.add_argument("--no-ablations", action="store_true", help="Skip Block C Stage 2 ablations.")
    p.add_argument("--no-pareto", action="store_true", help="Skip Block D alpha_cap Pareto sweep.")
    p.add_argument("--no-sparse-guard", action="store_true", help="Skip Block B sparse auto-vertical guard.")
    p.add_argument("--resume", action="store_true", help="Skip runs whose verified checkpoint JSON already exists.")
    p.add_argument("--force", action="store_true", help="Re-run tasks even if checkpoint JSON exists.")
    p.add_argument("--aggregate-only", action="store_true", help="Rebuild CSVs, gate summary, and report.md from saved checkpoints.")
    p.add_argument("--dry-run", action="store_true", help="Validate inputs, plan, and print run count & runtime budget without executing solvers.")
    p.add_argument("--allow-dirty", action="store_true", help="Allow running with dirty Git working tree (forbidden for final benchmark).")
    p.add_argument("--verbose", action="store_true", help="Pass verbose=True to Stage 2 solver.")
    return p.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    out_dir = args.out_dir.resolve()
    stage1_root = args.stage1_root.resolve()
    selected_datasets = [x.strip() for x in args.datasets.split(",") if x.strip()]
    seeds = [int(x.strip()) for x in args.seeds.split(",") if x.strip()]
    if not seeds:
        raise ValueError("At least one seed must be specified via --seeds.")

    git_state = inspect_git_state(out_dir)
    if git_state["git_dirty"] and not args.allow_dirty:
        raise RuntimeError(
            "Refusing to run with dirty Git working tree (use --allow-dirty only for dry-run/dev):\n  "
            + "\n  ".join(git_state["git_dirty_files"])
        )

    specs = load_dataset_specs(stage1_root, selected_datasets)
    tasks = build_task_plan(
        specs,
        seeds,
        include_ablations=not args.no_ablations,
        include_pareto=not args.no_pareto,
        include_sparse_guard=not args.no_sparse_guard,
    )
    est = estimate_runtime_seconds(tasks)

    co_dll = ROOT / "native" / "build" / "co_unfold_kernel.dll"
    cs_dll = ROOT / "native" / "build" / "compact_search.dll"
    manifest: dict[str, Any] = {
        "experiment_id": EXPERIMENT_ID,
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "git_branch": git_state["git_branch"],
        "git_commit": git_state["git_commit"],
        "git_dirty": bool(git_state["git_dirty"]),
        "git_dirty_files": git_state["git_dirty_files"],
        "own_output_untracked_ignored": git_state["own_output_untracked_ignored"],
        "stage1_root": _norm_rel_posix(stage1_root),
        "stage1_manifest_sha256": file_sha256(stage1_root / "manifest.json"),
        "co_unfold_kernel_library": _norm_rel_posix(co_dll),
        "co_unfold_kernel_sha256": file_sha256(co_dll) if co_dll.is_file() else None,
        "compact_search_library": _norm_rel_posix(cs_dll),
        "compact_search_sha256": file_sha256(cs_dll) if cs_dll.is_file() else None,
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "shapely": shapely.__version__,
            "geos": ".".join(str(x) for x in shapely.geos_version),
            "thread_limits": dict(THREAD_LIMITS),
        },
        "command": list(sys.argv),
        "parameters": {
            "datasets": selected_datasets,
            "seeds": seeds,
            "include_ablations": not args.no_ablations,
            "include_pareto": not args.no_pareto,
            "include_sparse_guard": not args.no_sparse_guard,
            "alpha_cap_default_deg": DEFAULT_ALPHA_CAP_DEG,
            "alpha_soft_default_deg": 22.0,
            "tau_layer_default": DEFAULT_TAU_LAYER,
            "pareto_alpha_caps_deg": list(PARETO_ALPHA_CAPS),
            "w_vis": DEFAULT_W_VIS,
            "projection_frame": "fixed_unit_canvas",
            "projection_center": list(FIXED_CANVAS_CENTER),
            "projection_span": FIXED_CANVAS_SPAN,
        },
        "estimated_timing": est,
        "datasets": {
            k: {
                "display_name": sp.display_name,
                "regime": sp.regime,
                "ref_path": _norm_rel_posix(sp.ref_path),
                "ref_sha256": sp.ref_sha256,
                "k_ref": sp.k_ref,
                "delta_vis": sp.delta_vis,
                "vertex_count": sp.vertex_count,
                "hyperedge_count": sp.hyperedge_count,
                "face_count": sp.face_count,
                "greedy_layout_path": _norm_rel_posix(sp.greedy_layout_path),
                "greedy_layout_sha256": sp.greedy_layout_sha256,
                "is_sparse_guard": sp.is_sparse_guard,
            }
            for k, sp in specs.items()
        },
        "planned_tasks": [
            {
                "task_id": t.task_id,
                "block": t.block,
                "dataset": t.dataset,
                "variant_key": t.variant_key,
                "kind": t.kind,
                "seed": t.seed,
                "alpha_cap_deg": t.alpha_cap_deg,
                "alpha_soft_deg": t.alpha_soft_deg,
            }
            for t in tasks
        ],
    }

    if args.dry_run:
        # Verify every Stage 1 layout file resolves cleanly without writing to out_dir
        stage1_fallback_count = 0
        for t in tasks:
            sp = specs[t.dataset]
            if t.kind != "eval_greedy":
                _, used_fb = resolve_stage1_layout_path(sp, t.seed)
                if used_fb:
                    stage1_fallback_count += 1
        summary = {
            "dry_run": True,
            "experiment_id": EXPERIMENT_ID,
            "git_branch": git_state["git_branch"],
            "git_commit": git_state["git_commit"][:12],
            "git_dirty": bool(git_state["git_dirty"]),
            "datasets_verified": list(specs.keys()),
            "seeds": seeds,
            "stage1_seed0_fallback_tasks": stage1_fallback_count,
            "estimated_timing": est,
            "logical_table_entries": {
                "main_and_sparse": sum(1 for t in tasks if t.block in ("main", "sparse_guard")),
                "ablation_rows_incl_reused_full": (
                    len([k for k in ABLATION_DATASETS if k in specs]) * len(ABLATION_CONFIGS) * len(seeds)
                    if not args.no_ablations
                    else 0
                ),
                "pareto_rows_incl_reused_0_35": (
                    len([k for k in REP_DATASETS if k in specs]) * len(PARETO_ALPHA_CAPS) * len(seeds)
                    if not args.no_pareto
                    else 0
                ),
            },
            "out_dir": _norm_rel_posix(out_dir),
        }
        print(json.dumps(summary, ensure_ascii=False, indent=2))
        return 0

    out_dir.mkdir(parents=True, exist_ok=True)
    atomic_write_json(out_dir / "manifest.json", manifest)

    t_global = time.perf_counter()
    if not args.aggregate_only:
        # Cache loaded reference JSONs per dataset
        ref_cache: dict[str, tuple[dict[str, Any], dict[str, Any]]] = {}
        for ds_key, sp in specs.items():
            raw = json.loads(sp.ref_path.read_text(encoding="utf-8-sig"))
            norm = normalize_to_unit_canvas(dict(raw), margin=0.0)
            ref_cache[ds_key] = (raw, norm)

        total_n = len(tasks)
        for idx, task in enumerate(tasks, start=1):
            run_path = out_dir / "runs" / task.dataset / f"{task.task_id}.json"
            if args.resume and not args.force and run_path.is_file():
                existing = json.loads(run_path.read_text(encoding="utf-8"))
                if existing.get("verified"):
                    print(f"[{idx}/{total_n}] [skip-verified] {task.task_id}", flush=True)
                    continue

            print(f"[{idx}/{total_n}] [run] {task.task_id} ({task.block}) ...", flush=True)
            sp = specs[task.dataset]
            ref_raw, ref_norm = ref_cache[task.dataset]
            rec = execute_single_task(
                task,
                sp,
                ref_raw,
                ref_norm,
                git_state,
                out_dir,
                verbose=args.verbose,
            )
            atomic_write_json(run_path, rec)
            m = rec["metrics"]
            print(
                f"  -> K={m['used_layers']} MVAR={m['mvar']:.4f} CVR80={m['cvr80']:.4f} "
                f"P3D={m['pen_3d_inclusive']} X25D={m['x_25d']:.0f} Xpil={m['x_pil_25d']:.1f} "
                f"VPR={m['vpr']*100.0:.1f}% amax={m['alpha_max_deg']:.1f}deg "
                f"5inv={m['five_invariants_passed']} ver={rec['verified']} "
                f"dt={rec['solve_elapsed_sec']:.1f}s (tot={rec['total_elapsed_sec']:.1f}s)",
                flush=True,
            )

    total_elapsed = float(time.perf_counter() - t_global)
    audit = aggregate_and_write_outputs(
        out_dir,
        specs,
        tasks,
        seeds,
        manifest,
        git_state,
        total_elapsed,
        include_ablations=not args.no_ablations,
        include_pareto=not args.no_pareto,
    )
    print(
        f"\n[DONE] {EXPERIMENT_ID}: verified={audit['verified_runs']}/{audit['expected_runs']} "
        f"all_verified={audit['all_verified']} viol={audit['total_overlap_violations']} "
        f"gates={audit['all_quantitative_gates_passed']} elapsed={total_elapsed:.1f}s out={out_dir}",
        flush=True,
    )
    return 0 if audit["all_verified"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
