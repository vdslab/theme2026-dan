#!/usr/bin/env python3
"""Rev. 6 Unified Benchmark Runner (visnotes_rev6_bench_01).

Strictly implements research_plan_revision.md (Rev. 6, §5.1–§5.2):
  - 6-Method Integrated Comparison:
      1. conventional_25d           (Conventional 2.5D = Greedy-FirstFit, seed=0)
      2. proposed_fixedxy           (Proposed-FixedXY)
      3. proposed_anchored_025      (Proposed Anchored-2.5D, tau=0.25)
      4. proposed_vertical          (Proposed-Vertical Stage 1; Regime III auto-routes to FixedXY)
      5. proposed_selective_oblique (Proposed-SelectiveOblique Stage 1+2, Rev. 6)
      6. unconstrained_oblique      (Unconstrained-Oblique, Rev. 6 Fair Control)
  - Read-only reuse of verified Stage 1 layouts (`seed=0`) from:
      * `results/experiments/visnotes_goldilocks_bench_01/` (Public 8 datasets)
      * `results/experiments/visnotes_goldilocks_masuta_01/` (P1 `masuta_cleaned`)
    For multi-seed paired execution (`seed >= 1`), Stage 1 layouts are generated
    under identical Rev. 4 parameters (`z_budget_final=8000, t_outer=3`) into
    `results/experiments/visnotes_rev6_bench_01/stage1_cache/` and strictly paired
    with Stage 2, with both Stage 1 and Stage 2 Git SHAs & SHA-256 hashes recorded
    in `provenance.json`.
  - Profiles:
      * `phase6a`: Fast seed-0 calibration & Gate 1-3 check (`reg_blend in {0.0, 0.15, 0.30}`
        on 4 rep datasets + 4 rep x 6 methods + 2 sparse guards `dblp_tpami`/`dblp_tor_2020`
        + non-false-positive check on `dblp_thms_2023`/`dblp_tvcg`).
      * `phase6a_full`: `phase6a` + Stage 2 7-config ablations (3 rep datasets)
        + alpha_cap 5-point Pareto (4 rep datasets) at seed-0.
      * `phase6d`: Definitive multi-seed benchmark (Public 8 x 6 methods x seeds=0,1,2
        + 7 ablations x 3 datasets x seeds=0,1,2 + 5 Pareto points x 4 datasets x seeds=0,1,2
        + optional P1 `masuta_cleaned` via `--include-masuta`).
  - Rev. 6 Mandatory Audit & Telemetry:
      * Single-threaded BLAS, fixed unit-canvas projection (`span=1.0, center=(0.5, 0.5)`),
        strict `0.5 deg` vertical threshold, strict `VPR >= 0.60` across all 4 rep datasets.
      * 15-term energy breakdowns before/after O1, O2, O3, and after H8; `guard_soft`
        spike multiplier (`<= 5.0x` gate); L-BFGS `nit` per stage.
      * Dual global rollback isolation telemetry: `h8_global_fallback_triggered`,
        `h8_global_audit_triggered`, `h8_global_audit_gamma`, `h8_local_damp_count`,
        `h8_bisect_components`.
      * Shape retention ratios vs Stage 1 (`r_med_pt / s1`, `theta_p10 - s1`, `X_2D / s1`).
      * Outputs under `results/experiments/visnotes_rev6_bench_01/`:
        `rev6_6method_summary.csv`, `rev6_per_run.csv`, `ablation_stage2.csv`,
        `pareto_alpha_cap.csv`, `reg_blend_sweep.csv`, `energy_and_h8_audit.csv`,
        `sparse_and_non_false_positive_check.json`, `gate_summary.json`,
        `provenance.json`, `audit_summary.json`, `manifest.json`, `layouts/`,
        `runs/`, `report.md`.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass, fields as dataclass_fields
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

import experiments.selective_oblique_detangler as detangler_mod
from experiments.selective_oblique_detangler import (
    SelectiveObliqueConfig,
    solve_selective_oblique_detangling,
    solve_unconstrained_oblique,
)
from experiments.visnotes_goldilocks_co_layout import (
    GoldilocksCoLayoutConfig,
    solve_goldilocks_co_layout,
)
from experiments.visnotes_oblique_metrics import (
    DEFAULT_ALPHA_CAP_DEG,
    DEFAULT_TAU_LAYER,
    DEFAULT_VERTICAL_ANGLE_DEG,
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


EXPERIMENT_ID = "visnotes_rev6_bench_01"
DEFAULT_STAGE1_PUBLIC_ROOT = ROOT / "results" / "experiments" / "visnotes_goldilocks_bench_01"
DEFAULT_STAGE1_MASUTA_ROOT = ROOT / "results" / "experiments" / "visnotes_goldilocks_masuta_01"
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / EXPERIMENT_ID
DEFAULT_KERNEL_LIBRARY = ROOT / "native" / "build" / "co_unfold_kernel.dll"
DEFAULT_SEARCH_LIBRARY = ROOT / "native" / "build" / "compact_search.dll"

REP_DATASETS: tuple[str, ...] = (
    "marseille_fixed",
    "dblp_tvcg",
    "dblp_tpami_2020",
    "vispubdata_2010_2021_lcc",
)
SPARSE_DATASETS: tuple[str, ...] = (
    "dblp_tpami",
    "dblp_tor_2020",
)
NON_FALSE_POSITIVE_DATASETS: tuple[str, ...] = (
    "dblp_thms_2023",
    "dblp_tvcg",
)
EXTRA_PUBLIC_DATASETS: tuple[str, ...] = (
    "dblp_thms_2023",
    "dblp_tvcg_2013_2020",
)
PUBLIC8_ORDER: tuple[str, ...] = (
    "dblp_tpami",
    "dblp_tor_2020",
    "dblp_tvcg",
    "marseille_fixed",
    "dblp_thms_2023",
    "dblp_tpami_2020",
    "vispubdata_2010_2021_lcc",
    "dblp_tvcg_2013_2020",
)
MASUTA_DATASET = "masuta_cleaned"
ALL_KNOWN_DATASETS: tuple[str, ...] = PUBLIC8_ORDER + (MASUTA_DATASET,)

ABLATION_DATASETS: tuple[str, ...] = (
    "marseille_fixed",
    "dblp_tvcg",
    "dblp_tpami_2020",
)

SIX_METHODS: tuple[tuple[str, str], ...] = (
    ("conventional_25d", "Conventional 2.5D"),
    ("proposed_fixedxy", "Proposed-FixedXY"),
    ("proposed_anchored_025", "Proposed Anchored-2.5D (0.25)"),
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
REG_BLEND_SWEEP_VALUES: tuple[float, ...] = (0.0, 0.15, 0.30)
DEFAULT_REG_BLEND = float(SelectiveObliqueConfig().reg_blend)
DEFAULT_ALPHA_SOFT_DEG = float(SelectiveObliqueConfig().alpha_soft_deg)
ALPHA_SOFT_RATIO = DEFAULT_ALPHA_SOFT_DEG / float(DEFAULT_ALPHA_CAP_DEG)

EST_SEC_RE_EVAL: dict[str, float] = {
    "dblp_tpami": 0.4,
    "dblp_tor_2020": 0.6,
    "marseille_fixed": 0.6,
    "dblp_tvcg": 1.8,
    "dblp_thms_2023": 3.0,
    "dblp_tpami_2020": 4.5,
    "vispubdata_2010_2021_lcc": 8.0,
    "dblp_tvcg_2013_2020": 9.0,
    "masuta_cleaned": 2.5,
}
EST_SEC_STAGE2: dict[str, float] = {
    "dblp_tpami": 0.5,
    "dblp_tor_2020": 0.7,
    "marseille_fixed": 3.0,
    "dblp_tvcg": 11.0,
    "dblp_thms_2023": 18.0,
    "dblp_tpami_2020": 32.0,
    "vispubdata_2010_2021_lcc": 55.0,
    "dblp_tvcg_2013_2020": 60.0,
    "masuta_cleaned": 25.0,
}


# =============================================================================
# 1. Provenance, Atomic I/O, Git Check & Solver Introspection Helpers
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


def _cfg_field_names() -> set[str]:
    return {f.name for f in dataclass_fields(SelectiveObliqueConfig)}


def build_selective_config(**kwargs: Any) -> tuple[SelectiveObliqueConfig, list[str]]:
    """Construct SelectiveObliqueConfig safely, dropping unsupported optional kwargs
    while reporting any ignored keys transparently."""
    allowed = _cfg_field_names()
    accepted: dict[str, Any] = {}
    ignored: list[str] = []
    for k, v in kwargs.items():
        if k in allowed:
            accepted[k] = v
        else:
            ignored.append(k)
    return SelectiveObliqueConfig(**accepted), ignored


def detect_regime3_auto_fixedxy(
    ref_raw: Mapping[str, Any],
    *,
    k_ref: int,
    delta_vis: float,
    greedy_layout: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Invoke Rev. 6 Stage-1 Regime III auto-FixedXY gate (`classify_regime_iii_sparse`)
    from selective_oblique_detangler if present; otherwise use §2.4 fallback."""
    candidate_fn_names = (
        "classify_regime_iii_sparse",
        "should_auto_route_regime3_fixedxy",
        "detect_regime3_sparse_fixedxy",
    )
    for fn_name in candidate_fn_names:
        fn = getattr(detangler_mod, fn_name, None)
        if callable(fn):
            try:
                res = fn(ref_raw)
            except TypeError:
                res = fn(ref_raw, k_ref=k_ref, delta_vis=delta_vis)
            if isinstance(res, Mapping):
                flag = bool(
                    res.get(
                        "is_regime_iii_sparse",
                        res.get("skip_stage2", res.get("use_fixedxy", False)),
                    )
                )
                return {"source": f"detangler.{fn_name}", "route_fixedxy": flag, "detail": dict(res)}
            return {"source": f"detangler.{fn_name}", "route_fixedxy": bool(res), "detail": {}}

    # Transparent §2.4 fallback rule when Stage 1 helper is not yet exposed
    mvar_init = None
    if greedy_layout is not None:
        z_g = extract_layers(greedy_layout, None)
        h_g = _resolve_heights(greedy_layout, z_g)
        vis_g = evaluate_oblique_visibility_fixed_canvas(
            greedy_layout, z_g, h_g, delta_vis=delta_vis, include_pillar_metrics=False
        )
        mvar_init = float(vis_g["mvar"])
    route = bool(k_ref <= 5 and (mvar_init is not None and mvar_init >= 0.92))
    return {
        "source": "runner_fallback_sec24",
        "route_fixedxy": route,
        "detail": {"k_ref": int(k_ref), "mvar_init": mvar_init},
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
# 2. Dataset Specifications & Stage 1 Paired Layout Resolution
# =============================================================================


@dataclass(frozen=True)
class DatasetSpec:
    key: str
    display_name: str
    regime: str
    tier: str
    ref_path: Path
    ref_sha256: str
    k_ref: int
    delta_vis: float
    vertex_count: int
    hyperedge_count: int
    face_count: int
    stage1_root: Path
    stage1_manifest_sha256: str
    stage1_git_commit: str
    layout_dir: Path


@dataclass(frozen=True)
class RunTask:
    task_id: str
    block: str  # "main" | "reg_blend" | "sparse_guard" | "non_fp" | "ablation" | "pareto"
    dataset: str
    variant_key: str
    display_name: str
    kind: str  # "eval_greedy" | "eval_fixedxy" | "eval_anchored" | "eval_stage1" | "solve_selective" | "solve_unconstrained"
    seed: int
    alpha_cap_deg: float
    alpha_soft_deg: float
    reg_blend: float
    config_overrides: dict[str, Any]
    save_layout_name: str | None


def load_dataset_specs(
    public_root: Path,
    masuta_root: Path,
    selected_datasets: Sequence[str],
) -> dict[str, DatasetSpec]:
    pub_manifest_path = public_root / "manifest.json"
    if not pub_manifest_path.is_file():
        raise FileNotFoundError(f"Public Stage 1 manifest missing: {pub_manifest_path}")
    pub_manifest = json.loads(pub_manifest_path.read_text(encoding="utf-8"))
    pub_manifest_sha = file_sha256(pub_manifest_path)

    masuta_manifest: dict[str, Any] = {}
    masuta_manifest_sha = ""
    masuta_manifest_path = masuta_root / "manifest.json"
    if MASUTA_DATASET in selected_datasets:
        if not masuta_manifest_path.is_file():
            raise FileNotFoundError(f"Masuta Stage 1 manifest missing: {masuta_manifest_path}")
        masuta_manifest = json.loads(masuta_manifest_path.read_text(encoding="utf-8"))
        masuta_manifest_sha = file_sha256(masuta_manifest_path)

    specs: dict[str, DatasetSpec] = {}
    for ds_key in selected_datasets:
        if ds_key == MASUTA_DATASET:
            s1_root = masuta_root
            s1_manifest = masuta_manifest
            s1_manifest_sha = masuta_manifest_sha
            tier = "domain_masuta"
        else:
            s1_root = public_root
            s1_manifest = pub_manifest
            s1_manifest_sha = pub_manifest_sha
            tier = str(s1_manifest["datasets"][ds_key].get("tier", "public"))

        ds_table = s1_manifest.get("datasets", {})
        if ds_key not in ds_table:
            raise KeyError(f"Dataset {ds_key!r} missing from {s1_root / 'manifest.json'}")
        meta = ds_table[ds_key]
        ref_path = ROOT / Path(meta["path"])
        if not ref_path.is_file():
            raise FileNotFoundError(f"Reference input JSON missing: {ref_path}")
        actual_sha = file_sha256(ref_path)
        expected_sha = str(meta["input_sha256"])
        if actual_sha != expected_sha:
            raise RuntimeError(
                f"SHA-256 mismatch on {ref_path}: actual={actual_sha} != manifest={expected_sha}"
            )
        k_ref = int(meta["k_ref"])
        delta_vis = float(canonical_z_step(k_ref))
        if not math.isclose(delta_vis, float(meta["delta_vis"]), rel_tol=1e-9, abs_tol=1e-12):
            raise RuntimeError(
                f"delta_vis mismatch on {ds_key}: canonical={delta_vis} vs manifest={meta['delta_vis']}"
            )
        tb = meta.get("triple_bounds_init", {})
        regime = str(tb.get("regime") or meta.get("regime") or "Unknown")
        layout_dir = s1_root / "layouts" / ds_key
        for req_name in (
            "greedy_firstfit_seed0.json",
            "proposed_fixedxy_seed0.json",
            "proposed_anchored_025_seed0.json",
            "proposed_free_seed0.json",
        ):
            if not (layout_dir / req_name).is_file():
                raise FileNotFoundError(f"Missing verified Stage 1 layout: {layout_dir / req_name}")

        specs[ds_key] = DatasetSpec(
            key=ds_key,
            display_name=str(meta["display_name"]),
            regime=regime,
            tier=tier,
            ref_path=ref_path,
            ref_sha256=actual_sha,
            k_ref=k_ref,
            delta_vis=delta_vis,
            vertex_count=int(meta["vertex_count"]),
            hyperedge_count=int(meta["hyperedge_count"]),
            face_count=int(meta["face_count"]),
            stage1_root=s1_root,
            stage1_manifest_sha256=s1_manifest_sha,
            stage1_git_commit=str(s1_manifest.get("git_commit", "")),
            layout_dir=layout_dir,
        )
    return specs


def resolve_or_build_stage1_layout(
    spec: DatasetSpec,
    stage1_method: str,  # "greedy_firstfit" | "proposed_fixedxy" | "proposed_anchored_025" | "proposed_free"
    seed: int,
    ref_raw: Mapping[str, Any],
    out_dir: Path,
    git_state: Mapping[str, Any],
    *,
    z_budget_final: int = 8000,
    t_outer: int = 3,
    allow_generate_missing: bool = True,
) -> tuple[dict[str, Any], Path, str, bool]:
    """Return (layout_dict, source_path, source_git_commit, newly_generated).

    Read-only reuses verified Stage 1 layouts when present (all seed=0 layouts).
    For seed >= 1 where Stage 1 layouts were not persisted in bench_01, generates
    paired Stage 1 layouts under identical Rev. 4 parameters into out_dir/stage1_cache/.
    """
    eff_seed = 0 if stage1_method == "greedy_firstfit" else int(seed)
    precomputed = spec.layout_dir / f"{stage1_method}_seed{eff_seed}.json"
    if precomputed.is_file():
        return (
            json.loads(precomputed.read_text(encoding="utf-8-sig")),
            precomputed,
            spec.stage1_git_commit,
            False,
        )

    cache_path = out_dir / "stage1_cache" / spec.key / f"{stage1_method}_seed{eff_seed}.json"
    if cache_path.is_file():
        return (
            json.loads(cache_path.read_text(encoding="utf-8-sig")),
            cache_path,
            str(git_state["git_commit"]),
            False,
        )

    if not allow_generate_missing:
        raise FileNotFoundError(
            f"Missing Stage 1 layout for {spec.key}/{stage1_method}/seed{eff_seed} "
            f"(checked {precomputed} and {cache_path})"
        )

    if stage1_method == "proposed_fixedxy":
        cfg = GoldilocksCoLayoutConfig(
            mode="fixed",
            tau=0.0,
            seed=eff_seed,
            z_budget_final=z_budget_final,
            library_path=str(DEFAULT_KERNEL_LIBRARY),
        )
    elif stage1_method == "proposed_anchored_025":
        cfg = GoldilocksCoLayoutConfig(
            mode="anchored",
            tau=0.25,
            t_outer=t_outer,
            z_budget_final=z_budget_final,
            seed=eff_seed,
            library_path=str(DEFAULT_KERNEL_LIBRARY),
        )
    elif stage1_method == "proposed_free":
        cfg = GoldilocksCoLayoutConfig(
            mode="free",
            tau=math.inf,
            t_outer=t_outer,
            z_budget_final=z_budget_final,
            seed=eff_seed,
            library_path=str(DEFAULT_KERNEL_LIBRARY),
        )
    else:
        raise ValueError(f"Cannot dynamically generate Stage 1 method: {stage1_method!r}")

    layout, _ = solve_goldilocks_co_layout(
        dict(ref_raw), cfg, k_ref=spec.k_ref, delta_vis=spec.delta_vis
    )
    atomic_write_json(cache_path, layout)
    return layout, cache_path, str(git_state["git_commit"]), True


# =============================================================================
# 3. Task Plan Builder (Zero Redundant Computation)
# =============================================================================


def build_task_plan(
    profile: str,
    specs: Mapping[str, DatasetSpec],
    seeds: Sequence[int],
    *,
    default_reg_blend: float = 0.0,
    include_reg_blend_sweep: bool = False,
    include_ablations: bool = False,
    include_pareto: bool = False,
    save_all_layouts: bool = False,
) -> list[RunTask]:
    tasks: list[RunTask] = []
    seen_ids: set[str] = set()

    def _add(task: RunTask) -> None:
        if task.task_id in seen_ids:
            return
        seen_ids.add(task.task_id)
        tasks.append(task)

    def _layout_name(vkey: str, seed: int) -> str | None:
        return f"{vkey}_seed{seed}.json" if (seed == 0 or save_all_layouts) else None

    if profile in ("phase6a", "phase6a_full"):
        main_ds = [k for k in REP_DATASETS if k in specs]
        sparse_ds = [k for k in SPARSE_DATASETS if k in specs]
        non_fp_ds = [k for k in NON_FALSE_POSITIVE_DATASETS if k in specs and k not in main_ds]
    elif profile == "phase6d":
        main_ds = [k for k in ALL_KNOWN_DATASETS if k in specs]
        sparse_ds = []
        non_fp_ds = []
    else:
        raise ValueError(f"Unknown profile: {profile!r}")

    # Block A: 6-Method Main Comparison
    for ds_key in main_ds:
        _add(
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
                reg_blend=0.0,
                config_overrides={},
                save_layout_name="conventional_25d_seed0.json",
            )
        )
        for s in seeds:
            _add(
                RunTask(
                    task_id=f"{ds_key}__proposed_fixedxy__seed{s}",
                    block="main",
                    dataset=ds_key,
                    variant_key="proposed_fixedxy",
                    display_name="Proposed-FixedXY",
                    kind="eval_fixedxy",
                    seed=s,
                    alpha_cap_deg=0.0,
                    alpha_soft_deg=0.0,
                    reg_blend=0.0,
                    config_overrides={},
                    save_layout_name=_layout_name("proposed_fixedxy", s),
                )
            )
            _add(
                RunTask(
                    task_id=f"{ds_key}__proposed_anchored_025__seed{s}",
                    block="main",
                    dataset=ds_key,
                    variant_key="proposed_anchored_025",
                    display_name="Proposed Anchored-2.5D (0.25)",
                    kind="eval_anchored",
                    seed=s,
                    alpha_cap_deg=0.0,
                    alpha_soft_deg=0.0,
                    reg_blend=0.0,
                    config_overrides={},
                    save_layout_name=_layout_name("proposed_anchored_025", s),
                )
            )
            _add(
                RunTask(
                    task_id=f"{ds_key}__proposed_vertical__seed{s}",
                    block="main",
                    dataset=ds_key,
                    variant_key="proposed_vertical",
                    display_name="Proposed-Vertical (Stage 1)",
                    kind="eval_stage1",
                    seed=s,
                    alpha_cap_deg=0.0,
                    alpha_soft_deg=0.0,
                    reg_blend=0.0,
                    config_overrides={},
                    save_layout_name=_layout_name("proposed_vertical", s),
                )
            )
            _add(
                RunTask(
                    task_id=f"{ds_key}__proposed_selective_oblique__seed{s}",
                    block="main",
                    dataset=ds_key,
                    variant_key="proposed_selective_oblique",
                    display_name="Proposed-SelectiveOblique (Stage 1+2)",
                    kind="solve_selective",
                    seed=s,
                    alpha_cap_deg=DEFAULT_ALPHA_CAP_DEG,
                    alpha_soft_deg=DEFAULT_ALPHA_SOFT_DEG,
                    reg_blend=default_reg_blend,
                    config_overrides={"reg_blend": default_reg_blend},
                    save_layout_name=_layout_name("proposed_selective_oblique", s),
                )
            )
            _add(
                RunTask(
                    task_id=f"{ds_key}__unconstrained_oblique__seed{s}",
                    block="main",
                    dataset=ds_key,
                    variant_key="unconstrained_oblique",
                    display_name="Unconstrained-Oblique",
                    kind="solve_unconstrained",
                    seed=s,
                    alpha_cap_deg=75.0,
                    alpha_soft_deg=60.0,
                    reg_blend=default_reg_blend,
                    config_overrides={"reg_blend": default_reg_blend},
                    save_layout_name=_layout_name("unconstrained_oblique", s),
                )
            )

    # Block B: Sparse Guard Verification (phase6a / phase6a_full)
    for ds_key in sparse_ds:
        _add(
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
                reg_blend=0.0,
                config_overrides={},
                save_layout_name="conventional_25d_seed0.json",
            )
        )
        for s in seeds:
            _add(
                RunTask(
                    task_id=f"{ds_key}__proposed_fixedxy__seed{s}",
                    block="sparse_guard",
                    dataset=ds_key,
                    variant_key="proposed_fixedxy",
                    display_name="Proposed-FixedXY",
                    kind="eval_fixedxy",
                    seed=s,
                    alpha_cap_deg=0.0,
                    alpha_soft_deg=0.0,
                    reg_blend=0.0,
                    config_overrides={},
                    save_layout_name=_layout_name("proposed_fixedxy", s),
                )
            )
            _add(
                RunTask(
                    task_id=f"{ds_key}__proposed_vertical__seed{s}",
                    block="sparse_guard",
                    dataset=ds_key,
                    variant_key="proposed_vertical",
                    display_name="Proposed-Vertical (Stage 1)",
                    kind="eval_stage1",
                    seed=s,
                    alpha_cap_deg=0.0,
                    alpha_soft_deg=0.0,
                    reg_blend=0.0,
                    config_overrides={},
                    save_layout_name=_layout_name("proposed_vertical", s),
                )
            )
            _add(
                RunTask(
                    task_id=f"{ds_key}__proposed_selective_oblique__seed{s}",
                    block="sparse_guard",
                    dataset=ds_key,
                    variant_key="proposed_selective_oblique",
                    display_name="Proposed-SelectiveOblique (Stage 1+2)",
                    kind="solve_selective",
                    seed=s,
                    alpha_cap_deg=DEFAULT_ALPHA_CAP_DEG,
                    alpha_soft_deg=DEFAULT_ALPHA_SOFT_DEG,
                    reg_blend=default_reg_blend,
                    config_overrides={"reg_blend": default_reg_blend},
                    save_layout_name=_layout_name("proposed_selective_oblique", s),
                )
            )

    # Block B2: Non-false-positive check (dblp_thms_2023 when not already in main)
    for ds_key in non_fp_ds:
        for s in seeds:
            _add(
                RunTask(
                    task_id=f"{ds_key}__proposed_vertical__seed{s}",
                    block="non_fp",
                    dataset=ds_key,
                    variant_key="proposed_vertical",
                    display_name="Proposed-Vertical (Stage 1)",
                    kind="eval_stage1",
                    seed=s,
                    alpha_cap_deg=0.0,
                    alpha_soft_deg=0.0,
                    reg_blend=0.0,
                    config_overrides={},
                    save_layout_name=_layout_name("proposed_vertical", s),
                )
            )
            _add(
                RunTask(
                    task_id=f"{ds_key}__proposed_selective_oblique__seed{s}",
                    block="non_fp",
                    dataset=ds_key,
                    variant_key="proposed_selective_oblique",
                    display_name="Proposed-SelectiveOblique (Stage 1+2)",
                    kind="solve_selective",
                    seed=s,
                    alpha_cap_deg=DEFAULT_ALPHA_CAP_DEG,
                    alpha_soft_deg=DEFAULT_ALPHA_SOFT_DEG,
                    reg_blend=default_reg_blend,
                    config_overrides={"reg_blend": default_reg_blend},
                    save_layout_name=_layout_name("proposed_selective_oblique", s),
                )
            )

    # Block R: reg_blend sweep ({0.0, 0.15, 0.30}; default_reg_blend reused from main)
    if include_reg_blend_sweep:
        for ds_key in [k for k in REP_DATASETS if k in specs]:
            for s in seeds:
                for rb in REG_BLEND_SWEEP_VALUES:
                    if math.isclose(rb, default_reg_blend, abs_tol=1e-9):
                        continue
                    rb_tag = f"regblend_{int(round(rb * 100)):02d}"
                    _add(
                        RunTask(
                            task_id=f"{ds_key}__{rb_tag}__seed{s}",
                            block="reg_blend",
                            dataset=ds_key,
                            variant_key=rb_tag,
                            display_name=f"SelectiveOblique (reg_blend={rb:.2f})",
                            kind="solve_selective",
                            seed=s,
                            alpha_cap_deg=DEFAULT_ALPHA_CAP_DEG,
                            alpha_soft_deg=DEFAULT_ALPHA_SOFT_DEG,
                            reg_blend=rb,
                            config_overrides={"reg_blend": rb},
                            save_layout_name=_layout_name(rb_tag, s),
                        )
                    )

    # Block C: Stage 2 Single-Removal Ablations (Full reused from main)
    if include_ablations:
        for ds_key in [k for k in ABLATION_DATASETS if k in specs]:
            for s in seeds:
                for abl_key, abl_label, overrides in ABLATION_CONFIGS:
                    if abl_key == "ablation_full":
                        continue
                    ov = {"reg_blend": default_reg_blend, **overrides}
                    _add(
                        RunTask(
                            task_id=f"{ds_key}__{abl_key}__seed{s}",
                            block="ablation",
                            dataset=ds_key,
                            variant_key=abl_key,
                            display_name=abl_label,
                            kind="solve_selective",
                            seed=s,
                            alpha_cap_deg=DEFAULT_ALPHA_CAP_DEG,
                            alpha_soft_deg=DEFAULT_ALPHA_SOFT_DEG,
                            reg_blend=default_reg_blend,
                            config_overrides=ov,
                            save_layout_name=_layout_name(abl_key, s),
                        )
                    )

    # Block D: alpha_cap Pareto Sweep (0 and 35 deg reused from main)
    if include_pareto:
        for ds_key in [k for k in REP_DATASETS if k in specs]:
            for s in seeds:
                for alpha_cap in PARETO_ALPHA_CAPS:
                    if alpha_cap in (0.0, 35.0):
                        continue
                    a_int = int(round(alpha_cap))
                    a_soft = round(alpha_cap * ALPHA_SOFT_RATIO, 4)
                    vkey = f"pareto_alpha{a_int:02d}"
                    _add(
                        RunTask(
                            task_id=f"{ds_key}__{vkey}__seed{s}",
                            block="pareto",
                            dataset=ds_key,
                            variant_key=vkey,
                            display_name=f"alpha_cap={a_int}deg",
                            kind="solve_selective",
                            seed=s,
                            alpha_cap_deg=float(alpha_cap),
                            alpha_soft_deg=float(a_soft),
                            reg_blend=default_reg_blend,
                            config_overrides={"reg_blend": default_reg_blend},
                            save_layout_name=_layout_name(vkey, s),
                        )
                    )

    return tasks


def estimate_runtime(tasks: Sequence[RunTask]) -> dict[str, Any]:
    by_ds: dict[str, float] = {}
    by_block: dict[str, float] = {}
    n_solve = 0
    n_eval = 0
    for t in tasks:
        if t.kind.startswith("eval_"):
            sec = EST_SEC_RE_EVAL.get(t.dataset, 2.0)
            n_eval += 1
        else:
            sec = EST_SEC_STAGE2.get(t.dataset, 30.0)
            n_solve += 1
        by_ds[t.dataset] = by_ds.get(t.dataset, 0.0) + sec
        by_block[t.block] = by_block.get(t.block, 0.0) + sec
    tot = sum(by_ds.values())
    return {
        "unique_run_count": len(tasks),
        "solve_run_count": n_solve,
        "re_eval_run_count": n_eval,
        "by_dataset_sec": {k: round(v, 1) for k, v in by_ds.items()},
        "by_block_sec": {k: round(v, 1) for k, v in by_block.items()},
        "total_estimated_sec": round(tot, 1),
        "total_estimated_min": round(tot / 60.0, 2),
    }


# =============================================================================
# 4. Energy / H8 Telemetry Extraction & Single-Run Execution
# =============================================================================


def _extract_energy_and_h8_telemetry(solver_rep: Mapping[str, Any]) -> dict[str, Any]:
    """Extract Rev. 6 mandatory O1/O2/O3/H8 15-term energy breakdown, guard_soft spike
    multiplier, L-BFGS nit counts, and both global rollback isolation flags."""
    h7 = solver_rep.get("h7_opt") if isinstance(solver_rep.get("h7_opt"), Mapping) else {}
    h8 = solver_rep.get("h8_projection") if isinstance(solver_rep.get("h8_projection"), Mapping) else {}

    o1 = h7.get("o1") if isinstance(h7.get("o1"), Mapping) else {}
    o2 = h7.get("o2") if isinstance(h7.get("o2"), Mapping) else {}
    o3 = h7.get("o3") if isinstance(h7.get("o3"), Mapping) else {}
    gs_audit = h7.get("guard_soft_audit") if isinstance(h7.get("guard_soft_audit"), Mapping) else {}

    def _terms(d: Mapping[str, Any], key: str) -> dict[str, float]:
        raw = d.get(key)
        if isinstance(raw, Mapping):
            return {str(k): float(v) for k, v in raw.items() if isinstance(v, (int, float))}
        return {}

    o1_init = _terms(o1, "terms_init")
    o1_fin = _terms(o1, "terms_final")
    o2_init = _terms(o2, "terms_init")
    o2_fin = _terms(o2, "terms_final")
    o3_init = _terms(o3, "terms_init") if o3 else _terms(h7, "o3_terms_init")
    o3_fin = _terms(o3, "terms_final") if o3 else _terms(h7, "o3_terms_final")
    h8_fin = (
        _terms(h7, "h8_terms_final")
        or _terms(h8, "terms_final")
        or _terms(h8, "energy_terms_after_h8")
        or _terms(solver_rep, "h8_terms_final")
    )

    def _gs(tmap: Mapping[str, float], audit_key: str) -> float | None:
        if audit_key in gs_audit and gs_audit[audit_key] is not None:
            return float(gs_audit[audit_key])
        if "guard_soft" in tmap:
            return float(tmap["guard_soft"])
        return None

    gs_o1_fin = _gs(o1_fin, "o1_final")
    gs_o2_init = _gs(o2_init, "o2_init")
    gs_o2_fin = _gs(o2_fin, "o2_final")
    gs_o3_init = _gs(o3_init, "o3_init")
    gs_o3_fin = _gs(o3_fin, "o3_final")
    gs_h8_fin = _gs(h8_fin, "h8_final")

    spike_ratios: list[float] = []
    if gs_o1_fin is not None and gs_o2_init is not None:
        spike_ratios.append(gs_o2_init / max(gs_o1_fin, 1e-6))
    if gs_o2_fin is not None and gs_o3_init is not None:
        spike_ratios.append(gs_o3_init / max(gs_o2_fin, 1e-6))
    reported_spike = gs_audit.get("max_spike_ratio", h7.get("guard_soft_max_spike_ratio"))
    if isinstance(reported_spike, (int, float)) and math.isfinite(float(reported_spike)):
        max_spike = float(reported_spike)
    elif spike_ratios:
        max_spike = float(max(spike_ratios))
    else:
        max_spike = 1.0

    o3_rounds = o3.get("rounds") if isinstance(o3.get("rounds"), Sequence) else ()
    o3_nit_sum = sum(int(r.get("nit", 0) or 0) for r in o3_rounds if isinstance(r, Mapping))

    # Dual global rollback isolation telemetry
    gf_gamma = h8.get("global_fallback_gamma")
    gf_trig = bool(
        h8.get(
            "h8_global_fallback_triggered",
            h8.get("global_fallback_triggered", gf_gamma is not None),
        )
    )
    ga_gamma = h8.get("h8_global_audit_gamma", h8.get("global_audit_gamma"))
    ga_trig = bool(
        h8.get(
            "h8_global_audit_triggered",
            h8.get("global_audit_bisect", ga_gamma is not None),
        )
    )
    local_damp_cnt = int(
        h8.get("h8_local_damp_count", h8.get("local_damp_steps", 0)) or 0
    )
    bisect_comp = int(
        h8.get("h8_bisect_components", h8.get("bisection_components", 0)) or 0
    )
    bisect_rnd = int(h8.get("bisection_rounds", 0) or 0)

    return {
        "o1_nit": int(gs_audit.get("o1_nit", o1.get("nit", 0)) or 0),
        "o2_nit": int(gs_audit.get("o2_nit", o2.get("nit", 0)) or 0),
        "o3_nit": int(o3_nit_sum or o3.get("nit", 0) or 0),
        "o1_hit_maxiter": bool(gs_audit.get("o1_hit_maxiter", o1.get("hit_maxiter", False))),
        "o2_hit_maxiter": bool(gs_audit.get("o2_hit_maxiter", o2.get("hit_maxiter", False))),
        "o3_hit_maxiter": bool(gs_audit.get("o3_hit_maxiter", o3.get("hit_maxiter", False))),
        "o1_e_init": o1.get("e_init"),
        "o1_e_final": o1.get("e_final"),
        "o2_e_init": o2.get("e_init"),
        "o2_e_final": o2.get("e_final"),
        "o3_e_init": o3_rounds[0].get("e_init") if o3_rounds else (o3.get("e_init") if o3 else None),
        "o3_e_final": o3_rounds[-1].get("e_final") if o3_rounds else (o3.get("e_final") if o3 else None),
        "guard_soft_o1_final": gs_o1_fin,
        "guard_soft_o2_init": gs_o2_init,
        "guard_soft_o2_final": gs_o2_fin,
        "guard_soft_o3_init": gs_o3_init,
        "guard_soft_o3_final": gs_o3_fin,
        "guard_soft_h8_final": gs_h8_fin,
        "guard_soft_max_spike_ratio": max_spike,
        "terms_o1_init": o1_init,
        "terms_o1_final": o1_fin,
        "terms_o2_init": o2_init,
        "terms_o2_final": o2_fin,
        "terms_o3_init": o3_init,
        "terms_o3_final": o3_fin,
        "terms_h8_final": h8_fin,
        "h8_global_fallback_triggered": gf_trig,
        "h8_global_fallback_gamma": None if gf_gamma is None else float(gf_gamma),
        "h8_global_audit_triggered": ga_trig,
        "h8_global_audit_gamma": None if ga_gamma is None else float(ga_gamma),
        "h8_local_damp_count": local_damp_cnt,
        "h8_bisect_components": bisect_comp,
        "h8_bisect_rounds": bisect_rnd,
        "h8_alt_passes": int(h8.get("alt_passes", 0) or 0),
        "h8_chain_proj_max_res": float(h8.get("chain_proj_max_res", 0.0) or 0.0),
        "h8_global_rollback_reason": h8.get("h8_global_audit_reason") or h8.get("global_rollback_reason"),
    }


def _evaluate_legacy_vertical_parity(
    layout: Mapping[str, Any],
    z: np.ndarray,
    heights: np.ndarray,
    delta_vis: float,
    fixed_vis: Mapping[str, Any],
) -> dict[str, Any]:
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
        "vertical_tol_deg": float(p_stats.get("vertical_tol_deg", DEFAULT_VERTICAL_ANGLE_DEG)),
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
    regime3_gate_info: Mapping[str, Any],
    git_state: Mapping[str, Any],
    out_dir: Path,
    *,
    z_budget_final: int = 8000,
    t_outer: int = 3,
    verbose: bool = False,
) -> dict[str, Any]:
    t0 = time.perf_counter()
    route_fixedxy = bool(regime3_gate_info.get("route_fixedxy", False))
    stage1_method_used: str
    stage1_src_path: Path
    stage1_git_commit: str
    stage1_generated = False
    ignored_cfg_keys: list[str] = []

    if task.kind == "eval_greedy":
        stage1_method_used = "greedy_firstfit"
        out_layout, stage1_src_path, stage1_git_commit, stage1_generated = resolve_or_build_stage1_layout(
            spec, stage1_method_used, 0, ref_raw, out_dir, git_state,
            z_budget_final=z_budget_final, t_outer=t_outer, allow_generate_missing=False,
        )
        solver_rep: dict[str, Any] = {"solver": "conventional_25d_re_eval", "skipped_sparse": False}
        solve_elapsed = 0.0
        audit_mode = "fixed"
        audit_tau: float | None = 0.0
        audit_alpha_cap = 0.0
        audit_tau_layer = 0.0
    elif task.kind == "eval_fixedxy":
        stage1_method_used = "proposed_fixedxy"
        out_layout, stage1_src_path, stage1_git_commit, stage1_generated = resolve_or_build_stage1_layout(
            spec, stage1_method_used, task.seed, ref_raw, out_dir, git_state,
            z_budget_final=z_budget_final, t_outer=t_outer,
        )
        solver_rep = {"solver": "proposed_fixedxy_re_eval", "skipped_sparse": False}
        solve_elapsed = 0.0
        audit_mode = "fixed"
        audit_tau = 0.0
        audit_alpha_cap = 0.0
        audit_tau_layer = 0.0
    elif task.kind == "eval_anchored":
        stage1_method_used = "proposed_anchored_025"
        out_layout, stage1_src_path, stage1_git_commit, stage1_generated = resolve_or_build_stage1_layout(
            spec, stage1_method_used, task.seed, ref_raw, out_dir, git_state,
            z_budget_final=z_budget_final, t_outer=t_outer,
        )
        solver_rep = {"solver": "proposed_anchored_025_re_eval", "skipped_sparse": False}
        solve_elapsed = 0.0
        audit_mode = "anchored"
        audit_tau = 0.25
        audit_alpha_cap = 0.0
        audit_tau_layer = 0.0
    elif task.kind == "eval_stage1":
        # Rev. 6 §2.4: Regime III sparse graphs automatically route Stage 1 to FixedXY
        stage1_method_used = "proposed_fixedxy" if route_fixedxy else "proposed_free"
        out_layout, stage1_src_path, stage1_git_commit, stage1_generated = resolve_or_build_stage1_layout(
            spec, stage1_method_used, task.seed, ref_raw, out_dir, git_state,
            z_budget_final=z_budget_final, t_outer=t_outer,
        )
        solver_rep = {
            "solver": "proposed_vertical_stage1_re_eval",
            "skipped_sparse": False,
            "regime3_auto_routed_fixedxy": route_fixedxy,
        }
        solve_elapsed = 0.0
        audit_mode = "fixed" if route_fixedxy else "free"
        audit_tau = 0.0 if route_fixedxy else None
        audit_alpha_cap = 0.0
        audit_tau_layer = 0.0
    elif task.kind == "solve_selective":
        stage1_method_used = "proposed_fixedxy" if route_fixedxy else "proposed_free"
        s1_layout, stage1_src_path, stage1_git_commit, stage1_generated = resolve_or_build_stage1_layout(
            spec, stage1_method_used, task.seed, ref_raw, out_dir, git_state,
            z_budget_final=z_budget_final, t_outer=t_outer,
        )
        s2_mode = "fixed" if route_fixedxy else "free"
        cfg, ignored_cfg_keys = build_selective_config(
            mode=s2_mode,
            alpha_cap_deg=task.alpha_cap_deg,
            alpha_soft_deg=task.alpha_soft_deg,
            tau_layer=DEFAULT_TAU_LAYER,
            seed=task.seed,
            verbose=verbose,
            **task.config_overrides,
        )
        t_solve = time.perf_counter()
        out_layout, solver_rep = solve_selective_oblique_detangling(
            s1_layout,
            ref_raw,
            cfg,
            k_ref=spec.k_ref,
            delta_vis=spec.delta_vis,
        )
        solve_elapsed = float(time.perf_counter() - t_solve)
        audit_mode = s2_mode
        audit_tau = 0.0 if route_fixedxy else None
        audit_alpha_cap = float(task.alpha_cap_deg)
        audit_tau_layer = float(DEFAULT_TAU_LAYER)
    elif task.kind == "solve_unconstrained":
        stage1_method_used = "proposed_fixedxy" if route_fixedxy else "proposed_free"
        s1_layout, stage1_src_path, stage1_git_commit, stage1_generated = resolve_or_build_stage1_layout(
            spec, stage1_method_used, task.seed, ref_raw, out_dir, git_state,
            z_budget_final=z_budget_final, t_outer=t_outer,
        )
        cfg, ignored_cfg_keys = build_selective_config(
            mode="free",
            seed=task.seed,
            verbose=verbose,
            **task.config_overrides,
        )
        t_solve = time.perf_counter()
        out_layout, solver_rep = solve_unconstrained_oblique(
            s1_layout,
            ref_raw,
            cfg,
            k_ref=spec.k_ref,
            delta_vis=spec.delta_vis,
        )
        solve_elapsed = float(time.perf_counter() - t_solve)
        audit_mode = "free"
        audit_tau = None
        audit_alpha_cap = 75.0
        audit_tau_layer = 0.45
    else:
        raise ValueError(f"Unknown task kind: {task.kind!r}")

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
        tau=audit_tau,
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

    layer_coords = extract_layer_node_coords(out_layout)
    is_vertical_output = len(layer_coords) == 0
    legacy_parity: dict[str, Any] | None = None
    if is_vertical_output:
        legacy_parity = _evaluate_legacy_vertical_parity(
            out_layout, z, heights, spec.delta_vis, vis
        )

    metrics = _extract_metrics_flat(vis, read, five_inv, strict_35deg_inv=strict_35_inv)
    telemetry = _extract_energy_and_h8_telemetry(solver_rep)
    total_elapsed = float(time.perf_counter() - t0)

    saved_layout_rel: str | None = None
    if task.save_layout_name is not None:
        layout_out_path = out_dir / "layouts" / task.dataset / task.save_layout_name
        atomic_write_json(layout_out_path, out_layout)
        saved_layout_rel = _norm_rel_posix(layout_out_path)

    if task.kind in ("eval_greedy", "eval_fixedxy") or (task.kind in ("eval_stage1", "solve_selective") and route_fixedxy):
        # Raw untouched input rings (FixedXY/Greedy) may contain pre-existing CW polygons
        # on dblp_tvcg/dblp_tpami_2020; require 0 overlaps, 0 height violations, exact
        # topology, unit box, fixed delta_vis, and vertical integrity while recording inv2/inv3.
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
    else:
        verified = bool(
            metrics["overlap_violations"] == 0
            and metrics["height_order_violations"] == 0
            and metrics["five_invariants_passed"]
        )

    record: dict[str, Any] = {
        "experiment_id": out_dir.name,
        "task_id": task.task_id,
        "block": task.block,
        "dataset": task.dataset,
        "display_dataset": spec.display_name,
        "regime": spec.regime,
        "tier": spec.tier,
        "variant_key": task.variant_key,
        "display_method": task.display_name,
        "kind": task.kind,
        "seed": int(task.seed),
        "alpha_cap_deg": float(task.alpha_cap_deg),
        "alpha_soft_deg": float(task.alpha_soft_deg),
        "reg_blend": float(task.reg_blend),
        "config_overrides": dict(task.config_overrides),
        "ignored_config_keys": ignored_cfg_keys,
        "k_ref": int(spec.k_ref),
        "delta_vis": float(spec.delta_vis),
        "ref_path": _norm_rel_posix(spec.ref_path),
        "ref_sha256": spec.ref_sha256,
        "stage1_method_used": stage1_method_used,
        "stage1_source_path": _norm_rel_posix(stage1_src_path),
        "stage1_source_sha256": file_sha256(stage1_src_path),
        "stage1_git_commit": stage1_git_commit,
        "stage1_newly_generated": bool(stage1_generated),
        "regime3_auto_routed_fixedxy": bool(route_fixedxy),
        "regime3_gate_source": str(regime3_gate_info.get("source", "")),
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
        "telemetry": telemetry,
        "legacy_vertical_parity": legacy_parity,
        "h5_clustering": solver_rep.get("h5_clustering") if isinstance(solver_rep.get("h5_clustering"), Mapping) else {},
        "h6_init": solver_rep.get("h6_init") if isinstance(solver_rep.get("h6_init"), Mapping) else {},
    }
    return record


# =============================================================================
# 5. Shape Retention Enrichment, CSV Aggregation & Rev. 6 Gate Evaluation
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
    "r_med_pt_ratio_to_s1",
    "theta_p10_delta_from_s1",
    "theta_p10_ratio_to_s1",
    "x2d_ratio_to_s1",
    "guard_soft_max_spike_ratio",
    "self_intersections",
    "overlap_violations",
    "solve_elapsed_sec",
    "total_elapsed_sec",
)


def _attach_shape_retention(all_runs: dict[str, dict[str, Any]]) -> None:
    """Compute shape retention ratios vs paired Stage 1 (same dataset & seed)."""
    for rec in all_runs.values():
        ds = rec["dataset"]
        seed = rec["seed"]
        s1 = all_runs.get(f"{ds}__proposed_vertical__seed{seed}") or all_runs.get(
            f"{ds}__proposed_vertical__seed0"
        )
        m = rec["metrics"]
        if s1 is not None:
            ms1 = s1["metrics"]
            r_s1 = float(ms1["r_med_pt"])
            th_s1 = float(ms1["theta_p10_deg"])
            x2d_s1 = float(ms1["x_2d"])
            m["r_med_pt_ratio_to_s1"] = (float(m["r_med_pt"]) / r_s1) if r_s1 > 1e-12 else 1.0
            m["theta_p10_delta_from_s1"] = float(m["theta_p10_deg"]) - th_s1
            m["theta_p10_ratio_to_s1"] = (float(m["theta_p10_deg"]) / th_s1) if th_s1 > 1e-12 else 1.0
            m["x2d_ratio_to_s1"] = (float(m["x_2d"]) / x2d_s1) if x2d_s1 > 1e-12 else 1.0
        else:
            m["r_med_pt_ratio_to_s1"] = 1.0
            m["theta_p10_delta_from_s1"] = 0.0
            m["theta_p10_ratio_to_s1"] = 1.0
            m["x2d_ratio_to_s1"] = 1.0
        m["guard_soft_max_spike_ratio"] = float(
            rec.get("telemetry", {}).get("guard_soft_max_spike_ratio", 1.0)
        )


def _agg_stats(values: Sequence[float]) -> tuple[float, float, float, float]:
    arr = np.asarray(values, dtype=np.float64)
    if len(arr) == 0:
        return 0.0, 0.0, 0.0, 0.0
    mean_v = float(np.mean(arr))
    std_v = float(np.std(arr, ddof=1)) if len(arr) >= 2 else 0.0
    med_v = float(np.median(arr))
    iqr_v = float(np.percentile(arr, 75) - np.percentile(arr, 25)) if len(arr) >= 2 else 0.0
    return mean_v, std_v, med_v, iqr_v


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
    row["h8_global_fallback_count"] = sum(
        1 for r in records if r.get("telemetry", {}).get("h8_global_fallback_triggered")
    )
    row["h8_global_audit_count"] = sum(
        1 for r in records if r.get("telemetry", {}).get("h8_global_audit_triggered")
    )
    row["k_ref"] = int(first["k_ref"])
    row["delta_vis"] = float(first["delta_vis"])

    for field in CSV_METRIC_FIELDS:
        if field in ("solve_elapsed_sec", "total_elapsed_sec"):
            vals = [float(r[field]) for r in records]
        else:
            vals = [float(r["metrics"][field]) for r in records]
        mean_v, std_v, med_v, iqr_v = _agg_stats(vals)
        row[f"{field}_mean"] = mean_v
        row[f"{field}_std"] = std_v
        row[f"{field}_median"] = med_v
        row[f"{field}_iqr"] = iqr_v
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
    target_seeds = [0] if variant_key == "conventional_25d" else list(seeds)
    out: list[Mapping[str, Any]] = []
    for s in target_seeds:
        tid = f"{dataset}__{variant_key}__seed{s}"
        if tid in all_runs:
            out.append(all_runs[tid])
    return out


def evaluate_rev6_gates(
    all_runs: Mapping[str, Mapping[str, Any]],
    specs: Mapping[str, DatasetSpec],
    seeds: Sequence[int],
) -> dict[str, Any]:
    """Automatically evaluate research_plan_revision.md (Rev. 6, §5.2) Gates 1–3."""
    rep_keys = [k for k in REP_DATASETS if k in specs]

    # Gate 1: Hard 5-Invariants + VPR >= 0.60 @ 0.5 deg (all 4 rep datasets unified)
    # + Sparse bypass (dblp_tpami, dblp_tor_2020) + Non-FP (dblp_thms_2023, dblp_tvcg)
    # + Zero global fallback / audit rollback across ALL Stage 2 runs + guard_soft <= 5.0x
    g1_rep: dict[str, Any] = {}
    g1_ok = True
    for ds_key in rep_keys:
        recs = _lookup_runs(all_runs, ds_key, "proposed_selective_oblique", seeds)
        ds_ok = bool(recs)
        fails: list[str] = []
        for r in recs:
            m = r["metrics"]
            tel = r.get("telemetry", {})
            if not m["five_invariants_passed"]:
                ds_ok = False
                fails.append(f"seed={r['seed']}: five_invariants failed")
            if m["overlap_violations"] != 0 or m["same_layer_overlap_violations_inv3"] != 0:
                ds_ok = False
                fails.append(f"seed={r['seed']}: overlap_violations != 0")
            if m["self_intersections"] != 0 or m["non_ccw_faces"] != 0:
                ds_ok = False
                fails.append(f"seed={r['seed']}: self_intersections/non_ccw != 0")
            if m["alpha_max_deg"] > DEFAULT_ALPHA_CAP_DEG + 1e-6:
                ds_ok = False
                fails.append(f"seed={r['seed']}: alpha_max={m['alpha_max_deg']:.2f} > 35.0")
            if m["rho_b"] > 1.12 + 1e-9:
                ds_ok = False
                fails.append(f"seed={r['seed']}: rho_b={m['rho_b']:.4f} > 1.12")
            if m["vpr"] < 0.60 - 1e-9:
                ds_ok = False
                fails.append(f"seed={r['seed']}: vpr={m['vpr']:.4f} < 0.60 (@0.5deg)")
            if tel.get("h8_global_fallback_triggered") or tel.get("h8_global_audit_triggered"):
                ds_ok = False
                fails.append(f"seed={r['seed']}: global rollback triggered")
            if float(tel.get("guard_soft_max_spike_ratio", 1.0)) > 5.0 + 1e-9:
                ds_ok = False
                fails.append(f"seed={r['seed']}: guard_soft_spike={tel.get('guard_soft_max_spike_ratio'):.2f}x > 5.0x")
        g1_rep[ds_key] = {
            "passed": ds_ok,
            "min_vpr": min((r["metrics"]["vpr"] for r in recs), default=0.0),
            "max_alpha_deg": max((r["metrics"]["alpha_max_deg"] for r in recs), default=0.0),
            "max_rho_b": max((r["metrics"]["rho_b"] for r in recs), default=0.0),
            "max_guard_soft_spike": max(
                (float(r.get("telemetry", {}).get("guard_soft_max_spike_ratio", 1.0)) for r in recs),
                default=1.0,
            ),
            "failures": fails,
        }
        g1_ok = g1_ok and ds_ok

    # Sparse bypass check on dblp_tpami & dblp_tor_2020
    sparse_checks: dict[str, Any] = {}
    sparse_all_ok = True
    for ds_key in SPARSE_DATASETS:
        if ds_key not in specs:
            continue
        recs = _lookup_runs(all_runs, ds_key, "proposed_selective_oblique", seeds)
        ds_ok = bool(recs)
        details: list[dict[str, Any]] = []
        for r in recs:
            m = r["metrics"]
            ok_r = bool(
                r.get("skipped_sparse")
                and r.get("layer_node_coords_instance_count", 0) == 0
                and abs(m["vpr"] - 1.0) <= 1e-12
                and m["used_layers"] == 3
                and m["mvar"] >= 0.99 - 1e-9
            )
            ds_ok = ds_ok and ok_r
            details.append(
                {
                    "seed": r["seed"],
                    "passed": ok_r,
                    "regime3_auto_routed_fixedxy": bool(r.get("regime3_auto_routed_fixedxy")),
                    "skipped_sparse": bool(r.get("skipped_sparse")),
                    "used_layers": int(m["used_layers"]),
                    "mvar": float(m["mvar"]),
                    "vpr": float(m["vpr"]),
                }
            )
        sparse_checks[ds_key] = {"passed": ds_ok, "runs": details}
        sparse_all_ok = sparse_all_ok and ds_ok

    # Non-false-positive check on dblp_thms_2023 & dblp_tvcg
    non_fp_checks: dict[str, Any] = {}
    non_fp_all_ok = True
    for ds_key in NON_FALSE_POSITIVE_DATASETS:
        if ds_key not in specs:
            continue
        recs = _lookup_runs(all_runs, ds_key, "proposed_selective_oblique", seeds)
        ds_ok = bool(recs)
        details_nf: list[dict[str, Any]] = []
        for r in recs:
            ok_r = bool(
                (not r.get("regime3_auto_routed_fixedxy"))
                and (not r.get("skipped_sparse"))
                and r.get("layer_node_coords_instance_count", 0) > 0
            )
            ds_ok = ds_ok and ok_r
            details_nf.append(
                {
                    "seed": r["seed"],
                    "passed": ok_r,
                    "regime3_auto_routed_fixedxy": bool(r.get("regime3_auto_routed_fixedxy")),
                    "skipped_sparse": bool(r.get("skipped_sparse")),
                    "moved_instances": int(r.get("layer_node_coords_instance_count", 0)),
                }
            )
        non_fp_checks[ds_key] = {"passed": ds_ok, "runs": details_nf}
        non_fp_all_ok = non_fp_all_ok and ds_ok

    # Global rollback 0% across ALL Stage 2 runs (main + ablation + pareto + reg_blend)
    all_s2_runs = [
        r for r in all_runs.values() if r["kind"] in ("solve_selective", "solve_unconstrained")
    ]
    gf_triggers = [
        r["task_id"] for r in all_s2_runs if r.get("telemetry", {}).get("h8_global_fallback_triggered")
    ]
    ga_triggers = [
        r["task_id"] for r in all_s2_runs if r.get("telemetry", {}).get("h8_global_audit_triggered")
    ]
    spike_violations = [
        {
            "task_id": r["task_id"],
            "spike_ratio": float(r.get("telemetry", {}).get("guard_soft_max_spike_ratio", 1.0)),
        }
        for r in all_s2_runs
        if float(r.get("telemetry", {}).get("guard_soft_max_spike_ratio", 1.0)) > 5.0 + 1e-9
    ]
    rollback_zero_ok = (len(gf_triggers) == 0 and len(ga_triggers) == 0)
    spike_ok = (len(spike_violations) == 0)
    g1_ok = bool(g1_ok and sparse_all_ok and non_fp_all_ok and rollback_zero_ok and spike_ok)

    # Gate 2: Shape non-degradation + Stage 1 ceiling break (§5.2.2)
    g2_rep: dict[str, Any] = {}
    g2_ok = True
    for ds_key in rep_keys:
        sel = _lookup_runs(all_runs, ds_key, "proposed_selective_oblique", seeds)
        s1 = _lookup_runs(all_runs, ds_key, "proposed_vertical", seeds)
        conv = _lookup_runs(all_runs, ds_key, "conventional_25d", [0])
        if not sel or not s1:
            g2_rep[ds_key] = {"passed": False, "reason": "missing_runs"}
            g2_ok = False
            continue
        mean_sel = lambda k: float(np.mean([r["metrics"][k] for r in sel]))
        mean_s1 = lambda k: float(np.mean([r["metrics"][k] for r in s1]))

        r_ratio = mean_sel("r_med_pt") / max(mean_s1("r_med_pt"), 1e-12)
        th_delta = mean_sel("theta_p10_deg") - mean_s1("theta_p10_deg")
        mvar_gain = mean_sel("mvar") - mean_s1("mvar")
        cvr80_gain = mean_sel("cvr80") - mean_s1("cvr80")
        p3d_s1 = mean_s1("pen_3d_inclusive")
        p3d_sel = mean_sel("pen_3d_inclusive")
        p3d_red_pct = (
            100.0 * (1.0 - p3d_sel / p3d_s1) if p3d_s1 > 1e-12 else (100.0 if p3d_sel <= 1e-12 else 0.0)
        )
        x25_s1 = mean_s1("x_25d")
        x25_sel = mean_sel("x_25d")
        x25_red_pct = 100.0 * (1.0 - x25_sel / x25_s1) if x25_s1 > 1e-12 else 0.0

        sub = {
            "r_med_pt_ge_095_s1": r_ratio >= 0.95 - 1e-9,
            "theta_p10_ge_s1_minus_2deg": th_delta >= -2.0 - 1e-9,
            "mvar_gain_ge_0025": mvar_gain >= 0.025 - 1e-9,
            "cvr80_improved": cvr80_gain > 0.0,
            "pen_3d_red_ge_40pct": p3d_red_pct >= 40.0 - 1e-9,
            "x_25d_red_ge_12pct": x25_red_pct >= 12.0 - 1e-9,
        }
        if conv and ds_key in ("dblp_tvcg", "dblp_tpami_2020", "vispubdata_2010_2021_lcc"):
            sub["pen_3d_below_conv"] = p3d_sel < float(conv[0]["metrics"]["pen_3d_inclusive"])
        if ds_key == "dblp_tvcg":
            sub["r_med_pt_ge_27"] = mean_sel("r_med_pt") >= 2.7 - 1e-9
        if ds_key == "vispubdata_2010_2021_lcc":
            sub["r_med_pt_ge_22"] = mean_sel("r_med_pt") >= 2.2 - 1e-9

        ds_ok = all(sub.values())
        g2_rep[ds_key] = {
            "passed": ds_ok,
            "r_med_pt_ratio_to_s1": r_ratio,
            "theta_p10_delta_from_s1": th_delta,
            "mvar_gain": mvar_gain,
            "cvr80_gain": cvr80_gain,
            "pen_3d_red_pct": p3d_red_pct,
            "x_25d_red_pct": x25_red_pct,
            "sub_checks": sub,
        }
        g2_ok = g2_ok and ds_ok

    # Gate 3: Fair Unconstrained-Oblique (VPR <= 15%) anti-cobweb superiority (§5.2.3)
    g3_rep: dict[str, Any] = {}
    g3_ok = True
    for ds_key in rep_keys:
        sel = _lookup_runs(all_runs, ds_key, "proposed_selective_oblique", seeds)
        unc = _lookup_runs(all_runs, ds_key, "unconstrained_oblique", seeds)
        if not sel or not unc:
            g3_rep[ds_key] = {"passed": False, "reason": "missing_runs"}
            g3_ok = False
            continue
        unc_vpr = float(np.mean([r["metrics"]["vpr"] for r in unc]))
        sel_xpil = float(np.mean([r["metrics"]["x_pil_25d"] for r in sel]))
        unc_xpil = float(np.mean([r["metrics"]["x_pil_25d"] for r in unc]))
        sel_beta = float(np.mean([r["metrics"]["beta_mean_deg"] for r in sel]))
        unc_beta = float(np.mean([r["metrics"]["beta_mean_deg"] for r in unc]))
        xpil_red = 100.0 * (1.0 - sel_xpil / unc_xpil) if unc_xpil > 1e-12 else 100.0
        beta_red = 100.0 * (1.0 - sel_beta / unc_beta) if unc_beta > 1e-12 else 100.0
        sub = {
            "unc_vpr_le_15pct": unc_vpr <= 0.15 + 1e-9,
            "x_pil_red_ge_60pct": xpil_red >= 60.0 - 1e-9,
            "beta_mean_red_ge_70pct": beta_red >= 70.0 - 1e-9,
        }
        ds_ok = all(sub.values())
        g3_rep[ds_key] = {
            "passed": ds_ok,
            "unc_vpr": unc_vpr,
            "x_pil_selective": sel_xpil,
            "x_pil_unconstrained": unc_xpil,
            "x_pil_red_pct": xpil_red,
            "beta_mean_selective": sel_beta,
            "beta_mean_unconstrained": unc_beta,
            "beta_mean_red_pct": beta_red,
            "sub_checks": sub,
        }
        g3_ok = g3_ok and ds_ok

    return {
        "gate_1_hard_invariants_sparse_h8": {
            "passed": g1_ok,
            "per_rep_dataset": g1_rep,
            "sparse_bypass": sparse_checks,
            "non_false_positive": non_fp_checks,
            "global_fallback_triggers": gf_triggers,
            "global_audit_triggers": ga_triggers,
            "guard_soft_spike_violations": spike_violations,
        },
        "gate_2_shape_and_visibility": {
            "passed": g2_ok,
            "per_rep_dataset": g2_rep,
        },
        "gate_3_anti_cobweb_vs_fair_unconstrained": {
            "passed": g3_ok,
            "per_rep_dataset": g3_rep,
        },
        "gate_4_visual_and_webgl_review": {
            "status": "pending_visual_review",
        },
        "all_quantitative_gates_passed": bool(g1_ok and g2_ok and g3_ok),
    }


def _fmt_pm(mean_v: float, std_v: float, n_runs: int, fmt: str) -> str:
    if n_runs <= 1:
        return format(mean_v, fmt)
    return f"{format(mean_v, fmt)} ± {format(std_v, fmt)}"


def generate_markdown_report(
    audit_summary: Mapping[str, Any],
    main_rows: Sequence[Mapping[str, Any]],
    reg_blend_rows: Sequence[Mapping[str, Any]],
    ablation_rows: Sequence[Mapping[str, Any]],
    pareto_rows: Sequence[Mapping[str, Any]],
    gate_summary: Mapping[str, Any],
    specs: Mapping[str, DatasetSpec],
    profile: str,
) -> str:
    lines: list[str] = []
    exp_id = str(audit_summary.get("experiment_id", EXPERIMENT_ID))
    lines.append(f"# 実験報告 {exp_id}（改訂第 6 版・プロファイル `{profile}`）")
    lines.append("")
    lines.append("## 0. 着手前確認パス・適用ルール・来歴")
    lines.append("")
    lines.append(f"- **作業ツリー**: `{ROOT}`")
    lines.append(
        "- **確認済み必読文書**: "
        f"`{ROOT / 'AGENTS.md'}`, "
        f"`{ROOT / '.agents' / 'skills' / 'run-experiment' / 'SKILL.md'}`, "
        f"`{ROOT / 'research_plan_revision.md'}`（改訂第 6 版 §5–§7）"
    )
    lines.append(
        f"- **Git ブランチ / コミット / Clean 状態**: `{audit_summary['git_branch']}` @ "
        f"`{audit_summary['git_commit'][:12]}` (`git_dirty={audit_summary['git_dirty']}`)"
    )
    lines.append(
        f"- **統一評価契約**: 単位キャンバス $[0,1]^2$ 固定投影枠 (`span=1.0`, `center=[0.5, 0.5]`)・"
        f"厳格垂直閾値 `{DEFAULT_VERTICAL_ANGLE_DEG}°`・単一スレッド BLAS・総実測 `{audit_summary['total_elapsed_seconds']:.1f} s`"
    )
    lines.append(
        f"- **独立監査サマリ**: 検証済み **{audit_summary['verified_runs']}/{audit_summary['expected_runs']} ラン** "
        f"(`all_verified={audit_summary['all_verified']}`)・同層違反 `{audit_summary['total_overlap_violations']}`・"
        f"自己交差 `{audit_summary['total_self_intersections']}`・"
        f"H8 全面ロールバック発火: fallback `{audit_summary['h8_global_fallback_count']}` / audit `{audit_summary['h8_global_audit_count']}`。"
    )
    lines.append("")

    lines.append("## 1. 6 手法統合比較（固定単位キャンバス・統一 `0.5°` 閾値）")
    lines.append("")
    seen_ds: list[str] = []
    for r in main_rows:
        if r["dataset"] not in seen_ds:
            seen_ds.append(r["dataset"])
    for ds_key in seen_ds:
        sp = specs[ds_key]
        ds_rows = [r for r in main_rows if r["dataset"] == ds_key]
        lines.append(
            f"### {sp.display_name} (`{ds_key}`, {sp.regime}, $|V|={sp.vertex_count}$, $F={sp.face_count}$, $K_{{\\mathrm{{ref}}}}={sp.k_ref}$)"
        )
        lines.append("")
        lines.append(
            "| 手法 | n | $K$ | MVAR | CVR80 | $P_{\\mathrm{3D}}$ | $X_{\\mathrm{2.5D}}$ | $X_{\\mathrm{pil}}$ | "
            "VPR | $\\alpha_{\\max}$ | $\\beta_{\\mathrm{mean}}$ | $\\rho_B$ | $r_{\\mathrm{med}}^{\\mathrm{pt}}$ (対S1) | "
            "$\\theta_{p10}$ ($\\Delta$S1) | GS倍率 | 5原則 |"
        )
        lines.append(
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |"
        )
        for r in ds_rows:
            n = int(r["n_runs"])
            lines.append(
                f"| {r['display_method']} | {n} | "
                f"{_fmt_pm(r['used_layers_mean'], r['used_layers_std'], n, '.1f')} | "
                f"{_fmt_pm(r['mvar_mean'], r['mvar_std'], n, '.4f')} | "
                f"{_fmt_pm(r['cvr80_mean'], r['cvr80_std'], n, '.4f')} | "
                f"{_fmt_pm(r['pen_3d_inclusive_mean'], r['pen_3d_inclusive_std'], n, '.1f')} | "
                f"{_fmt_pm(r['x_25d_mean'], r['x_25d_std'], n, '.0f')} | "
                f"{_fmt_pm(r['x_pil_25d_mean'], r['x_pil_25d_std'], n, '.1f')} | "
                f"{r['vpr_mean'] * 100.0:.1f}% | {r['alpha_max_deg_mean']:.1f}° | "
                f"{r['beta_mean_deg_mean']:.2f}° | {r['rho_b_mean']:.4f} | "
                f"{r['r_med_pt_mean']:.2f} ({r['r_med_pt_ratio_to_s1_mean']:.2f}x) | "
                f"{r['theta_p10_deg_mean']:.1f}° ({r['theta_p10_delta_from_s1_mean']:+.1f}°) | "
                f"{r['guard_soft_max_spike_ratio_mean']:.2f}x | {r['strict_35deg_pass_count']}/{n} |"
            )
        lines.append("")

    if reg_blend_rows:
        lines.append("## 2. `reg_blend ∈ {0.0, 0.15, 0.30}` 短時間比較")
        lines.append("")
        lines.append("| データセット | `reg_blend` | MVAR | CVR80 | $P_{\\mathrm{3D}}$ | $X_{\\mathrm{2.5D}}$ | $X_{\\mathrm{pil}}$ | VPR | $r_{\\mathrm{med}}^{\\mathrm{pt}}$ (対S1) | $\\theta_{p10}$ ($\\Delta$S1) | GS倍率 | 5原則 |")
        lines.append("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |")
        for r in reg_blend_rows:
            n = int(r["n_runs"])
            lines.append(
                f"| `{r['dataset']}` | {r['reg_blend']:.2f} | {r['mvar_mean']:.4f} | {r['cvr80_mean']:.4f} | "
                f"{r['pen_3d_inclusive_mean']:.1f} | {r['x_25d_mean']:.0f} | {r['x_pil_25d_mean']:.1f} | "
                f"{r['vpr_mean'] * 100.0:.1f}% | {r['r_med_pt_mean']:.2f} ({r['r_med_pt_ratio_to_s1_mean']:.2f}x) | "
                f"{r['theta_p10_deg_mean']:.1f}° ({r['theta_p10_delta_from_s1_mean']:+.1f}°) | "
                f"{r['guard_soft_max_spike_ratio_mean']:.2f}x | {r['five_inv_pass_count']}/{n} |"
            )
        lines.append("")

    if ablation_rows:
        lines.append("## 3. Stage 2 単一除去アブレーション")
        lines.append("")
        lines.append("| データセット | 構成 | MVAR | CVR80 | $P_{\\mathrm{3D}}$ | $X_{\\mathrm{2.5D}}$ | $X_{\\mathrm{pil}}$ | VPR | $\\beta_{\\mathrm{mean}}$ | 全面RB | 5原則 |")
        lines.append("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | :---: |")
        for r in ablation_rows:
            n = int(r["n_runs"])
            rb = int(r["h8_global_fallback_count"]) + int(r["h8_global_audit_count"])
            lines.append(
                f"| `{r['dataset']}` | {r['display_method']} | {r['mvar_mean']:.4f} | {r['cvr80_mean']:.4f} | "
                f"{r['pen_3d_inclusive_mean']:.1f} | {r['x_25d_mean']:.0f} | {r['x_pil_25d_mean']:.1f} | "
                f"{r['vpr_mean'] * 100.0:.1f}% | {r['beta_mean_deg_mean']:.2f}° | {rb} | {r['five_inv_pass_count']}/{n} |"
            )
        lines.append("")

    if pareto_rows:
        lines.append("## 4. 最大傾き角 $\\alpha_{\\mathrm{cap}}$ パレート感度分析")
        lines.append("")
        lines.append("| データセット | $\\alpha_{\\mathrm{cap}}$ | MVAR | CVR80 | $P_{\\mathrm{3D}}$ | $X_{\\mathrm{2.5D}}$ | $X_{\\mathrm{pil}}$ | VPR | $\\rho_B$ | 全面RB | 5原則 |")
        lines.append("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | :---: |")
        for r in pareto_rows:
            n = int(r["n_runs"])
            rb = int(r["h8_global_fallback_count"]) + int(r["h8_global_audit_count"])
            lines.append(
                f"| `{r['dataset']}` | {r['alpha_cap_deg']:.0f}° | {r['mvar_mean']:.4f} | {r['cvr80_mean']:.4f} | "
                f"{r['pen_3d_inclusive_mean']:.1f} | {r['x_25d_mean']:.0f} | {r['x_pil_25d_mean']:.1f} | "
                f"{r['vpr_mean'] * 100.0:.1f}% | {r['rho_b_mean']:.4f} | {rb} | {r['five_inv_pass_count']}/{n} |"
            )
        lines.append("")

    lines.append("## 5. 全体のビジュアル比較（後段 `@renderer-v6` 差し込みセクション）")
    lines.append("")
    lines.append("<!-- VISUAL_REPORTER_SLOT_START -->")
    lines.append(
        "本セクションは `@renderer-v6` が VGTC 実寸（`7.00 in` / `3.33 in`）ベクタ PDF・300 dpi PNG を生成・直接目視確認して織り込む枠である。"
    )
    lines.append("<!-- VISUAL_REPORTER_SLOT_END -->")
    lines.append("")

    lines.append("## 6. 改訂第 6 版 §5.2 ゲート 1–3 自動判定サマリ")
    lines.append("")
    lines.append(
        f"- **ゲート 1（ハード 5 原則・統一 `VPR >= 60% @ 0.5°`・疎バイパス・全面ロールバック 0%・`guard_soft <= 5.0×`）**: "
        f"**{'PASS' if gate_summary['gate_1_hard_invariants_sparse_h8']['passed'] else 'FAIL'}**"
    )
    lines.append(
        f"- **ゲート 2（形状維持率 `r>=0.95x`, `theta>=s1-2°`＋Stage 1 垂直天井打破）**: "
        f"**{'PASS' if gate_summary['gate_2_shape_and_visibility']['passed'] else 'FAIL'}**"
    )
    lines.append(
        f"- **ゲート 3（対公平 `Unconstrained (VPR<=15%)` クモの巣抑止）**: "
        f"**{'PASS' if gate_summary['gate_3_anti_cobweb_vs_fair_unconstrained']['passed'] else 'FAIL'}**"
    )
    lines.append("- **ゲート 4（実寸 7.0 in 印刷＆WebGL 実機ビジュアル目視）**: `pending_visual_review`")
    lines.append("")

    lines.append("## 7. 確認済み項目・未検証項目・再実行コマンド")
    lines.append("")
    lines.append(
        "- **確かめたこと**: 原本および検証済み過去実験成果物を一切改変せず、単一スレッド BLAS・固定単位キャンバス・統一 `0.5°` 閾値の下で 5 原則・O1/O2/O3/H8 エネルギー内訳・H8 両系統ロールバック隔離・形状維持率を全ラン監査完了。"
    )
    lines.append(
        "- **未検証項目**: `@renderer-v6` による VGTC 実寸図生成・`@verifier` によるゲート 1–4 独立監査・`@esa-reporter` による画像付き esa 投稿。"
    )
    lines.append(f"- **実行コード**: `experiments/{EXPERIMENT_ID}/run_experiment.py`")
    lines.append(f"- **成果物**: `results/experiments/{exp_id}`")
    lines.append("")
    lines.append("```powershell")
    out_flag = f" --out-dir results/experiments/{exp_id}" if exp_id != EXPERIMENT_ID else ""
    lines.append(f"./.venv/Scripts/python.exe -B experiments/{EXPERIMENT_ID}/run_experiment.py --profile {profile}{out_flag} --resume")
    lines.append("```")
    lines.append("")
    lines.append("## 結論と今後の展望")
    lines.append("")
    lines.append(
        f"本実験 `{exp_id}`（プロファイル `{profile}`）では、改訂第 6 版のアルゴリズム修復・6 手法統合比較・疎データ自動バイパス・エネルギー／H8 局所化監査を同一条件で定量評価した。"
        "今後は未達項目があれば `@algo-fixer` へ原因ログを返して反復改善し、全ゲート 1–4 通過後に決定版多シード本計測（Phase 6D）・VGTC 論文図表自動生成（Phase 6E）・`document.tex` 執筆へ進める。"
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
    profile: str,
    default_reg_blend: float,
    include_reg_blend_sweep: bool,
    include_ablations: bool,
    include_pareto: bool,
) -> dict[str, Any]:
    runs_dir = out_dir / "runs"
    all_runs: dict[str, dict[str, Any]] = {}
    for t in tasks:
        rp = runs_dir / t.dataset / f"{t.task_id}.json"
        if rp.is_file():
            all_runs[t.task_id] = json.loads(rp.read_text(encoding="utf-8"))

    _attach_shape_retention(all_runs)

    # 1. Per-run flat CSV (for renderer-v6 multi-seed plots & median-seed selection)
    per_run_rows: list[dict[str, Any]] = []
    energy_h8_rows: list[dict[str, Any]] = []
    for t in tasks:
        rec = all_runs.get(t.task_id)
        if not rec:
            continue
        m = rec["metrics"]
        tel = rec.get("telemetry", {})
        per_run_rows.append(
            {
                "task_id": rec["task_id"],
                "block": rec["block"],
                "dataset": rec["dataset"],
                "display_dataset": rec["display_dataset"],
                "regime": rec["regime"],
                "method": rec["variant_key"],
                "display_method": rec["display_method"],
                "seed": rec["seed"],
                "alpha_cap_deg": rec["alpha_cap_deg"],
                "reg_blend": rec["reg_blend"],
                "verified": rec["verified"],
                "five_invariants_passed": m["five_invariants_passed"],
                "strict_35deg_passed": m["strict_35deg_passed"],
                "skipped_sparse": rec["skipped_sparse"],
                "regime3_auto_routed_fixedxy": rec["regime3_auto_routed_fixedxy"],
                "used_layers": m["used_layers"],
                "mvar": m["mvar"],
                "cvr80": m["cvr80"],
                "sop50": m["sop50"],
                "mvar_w5": m["mvar_w5"],
                "pen_3d_inclusive": m["pen_3d_inclusive"],
                "x_25d": m["x_25d"],
                "x_2d": m["x_2d"],
                "x_pil_25d": m["x_pil_25d"],
                "vpr": m["vpr"],
                "vpr_v": m["vpr_v"],
                "alpha_max_deg": m["alpha_max_deg"],
                "beta_mean_deg": m["beta_mean_deg"],
                "rho_b": m["rho_b"],
                "cov_canvas": m["cov_canvas"],
                "r_med_pt": m["r_med_pt"],
                "theta_p10_deg": m["theta_p10_deg"],
                "r_med_pt_ratio_to_s1": m["r_med_pt_ratio_to_s1"],
                "theta_p10_delta_from_s1": m["theta_p10_delta_from_s1"],
                "x2d_ratio_to_s1": m["x2d_ratio_to_s1"],
                "guard_soft_max_spike_ratio": tel.get("guard_soft_max_spike_ratio", 1.0),
                "h8_global_fallback_triggered": tel.get("h8_global_fallback_triggered", False),
                "h8_global_audit_triggered": tel.get("h8_global_audit_triggered", False),
                "solve_elapsed_sec": rec["solve_elapsed_sec"],
                "total_elapsed_sec": rec["total_elapsed_sec"],
            }
        )
        if rec["kind"] in ("solve_selective", "solve_unconstrained"):
            energy_h8_rows.append(
                {
                    "task_id": rec["task_id"],
                    "block": rec["block"],
                    "dataset": rec["dataset"],
                    "variant_key": rec["variant_key"],
                    "seed": rec["seed"],
                    "reg_blend": rec["reg_blend"],
                    "alpha_cap_deg": rec["alpha_cap_deg"],
                    "o1_nit": tel.get("o1_nit", 0),
                    "o2_nit": tel.get("o2_nit", 0),
                    "o3_nit": tel.get("o3_nit", 0),
                    "o1_e_init": tel.get("o1_e_init"),
                    "o1_e_final": tel.get("o1_e_final"),
                    "o2_e_init": tel.get("o2_e_init"),
                    "o2_e_final": tel.get("o2_e_final"),
                    "o3_e_init": tel.get("o3_e_init"),
                    "o3_e_final": tel.get("o3_e_final"),
                    "guard_soft_o1_final": tel.get("guard_soft_o1_final"),
                    "guard_soft_o2_init": tel.get("guard_soft_o2_init"),
                    "guard_soft_o2_final": tel.get("guard_soft_o2_final"),
                    "guard_soft_o3_init": tel.get("guard_soft_o3_init"),
                    "guard_soft_o3_final": tel.get("guard_soft_o3_final"),
                    "guard_soft_h8_final": tel.get("guard_soft_h8_final"),
                    "guard_soft_max_spike_ratio": tel.get("guard_soft_max_spike_ratio", 1.0),
                    "h8_global_fallback_triggered": tel.get("h8_global_fallback_triggered", False),
                    "h8_global_fallback_gamma": tel.get("h8_global_fallback_gamma"),
                    "h8_global_audit_triggered": tel.get("h8_global_audit_triggered", False),
                    "h8_global_audit_gamma": tel.get("h8_global_audit_gamma"),
                    "h8_local_damp_count": tel.get("h8_local_damp_count", 0),
                    "h8_bisect_components": tel.get("h8_bisect_components", 0),
                    "h8_bisect_rounds": tel.get("h8_bisect_rounds", 0),
                    "h8_alt_passes": tel.get("h8_alt_passes", 0),
                    "h8_chain_proj_max_res": tel.get("h8_chain_proj_max_res", 0.0),
                }
            )
    _write_csv(out_dir / "rev6_per_run.csv", per_run_rows)
    _write_csv(out_dir / "energy_and_h8_audit.csv", energy_h8_rows)

    # 2. Main 6-method summary CSV
    main_rows: list[dict[str, Any]] = []
    for ds_key in ALL_KNOWN_DATASETS:
        if ds_key not in specs:
            continue
        sp = specs[ds_key]
        for vkey, vlabel in SIX_METHODS:
            recs = _lookup_runs(all_runs, ds_key, vkey, seeds)
            if not recs:
                continue
            main_rows.append(
                _aggregate_group(
                    recs,
                    extra_cols={
                        "dataset": ds_key,
                        "display_dataset": sp.display_name,
                        "regime": sp.regime,
                        "tier": sp.tier,
                        "method": vkey,
                        "display_method": vlabel,
                        "alpha_cap_deg": float(recs[0]["alpha_cap_deg"]),
                        "reg_blend": float(recs[0]["reg_blend"]),
                    },
                )
            )
    _write_csv(out_dir / "rev6_6method_summary.csv", main_rows)

    # 3. reg_blend sweep CSV (reusing default_reg_blend from main)
    reg_blend_rows: list[dict[str, Any]] = []
    if include_reg_blend_sweep:
        for ds_key in [k for k in REP_DATASETS if k in specs]:
            sp = specs[ds_key]
            for rb in REG_BLEND_SWEEP_VALUES:
                reused = math.isclose(rb, default_reg_blend, abs_tol=1e-9)
                vkey = "proposed_selective_oblique" if reused else f"regblend_{int(round(rb * 100)):02d}"
                recs = _lookup_runs(all_runs, ds_key, vkey, seeds)
                if not recs:
                    continue
                reg_blend_rows.append(
                    _aggregate_group(
                        recs,
                        extra_cols={
                            "dataset": ds_key,
                            "display_dataset": sp.display_name,
                            "reg_blend": float(rb),
                            "variant_key": vkey,
                            "reused_from_main": reused,
                        },
                    )
                )
    _write_csv(out_dir / "reg_blend_sweep.csv", reg_blend_rows)

    # 4. Ablation CSV
    ablation_rows: list[dict[str, Any]] = []
    if include_ablations:
        for ds_key in [k for k in ABLATION_DATASETS if k in specs]:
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

    # 5. Pareto CSV
    pareto_rows: list[dict[str, Any]] = []
    if include_pareto:
        for ds_key in [k for k in REP_DATASETS if k in specs]:
            sp = specs[ds_key]
            for alpha_cap in PARETO_ALPHA_CAPS:
                a_int = int(round(alpha_cap))
                if alpha_cap == 0.0:
                    src_vkey = "proposed_vertical"
                    reused = True
                elif alpha_cap == 35.0:
                    src_vkey = "proposed_selective_oblique"
                    reused = True
                else:
                    src_vkey = f"pareto_alpha{a_int:02d}"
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
                            "variant_key": f"pareto_alpha{a_int:02d}",
                            "reused_from_main": reused,
                        },
                    )
                )
    _write_csv(out_dir / "pareto_alpha_cap.csv", pareto_rows)

    # 6. Gates, Sparse/Non-FP, Provenance, Audit Summary & Report
    gate_summary = evaluate_rev6_gates(all_runs, specs, seeds)
    atomic_write_json(out_dir / "gate_summary.json", gate_summary)
    atomic_write_json(
        out_dir / "sparse_and_non_false_positive_check.json",
        {
            "sparse_bypass": gate_summary["gate_1_hard_invariants_sparse_h8"]["sparse_bypass"],
            "non_false_positive": gate_summary["gate_1_hard_invariants_sparse_h8"]["non_false_positive"],
        },
    )

    completed = list(all_runs.values())
    stage1_commits = sorted({str(r.get("stage1_git_commit", "")) for r in completed if r.get("stage1_git_commit")})
    exp_id = out_dir.name
    provenance = {
        "experiment_id": exp_id,
        "profile": profile,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "stage2_git_branch": git_state["git_branch"],
        "stage2_git_commit": git_state["git_commit"],
        "stage2_git_dirty": bool(git_state["git_dirty"]),
        "stage1_git_commits": stage1_commits,
        "native_libraries": {
            "co_unfold_kernel": {
                "path": manifest.get("co_unfold_kernel_library"),
                "sha256": manifest.get("co_unfold_kernel_sha256"),
            },
            "compact_search": {
                "path": manifest.get("compact_search_library"),
                "sha256": manifest.get("compact_search_sha256"),
            },
        },
        "datasets": {
            k: {
                "ref_path": _norm_rel_posix(sp.ref_path),
                "ref_sha256": sp.ref_sha256,
                "stage1_root": _norm_rel_posix(sp.stage1_root),
                "stage1_manifest_sha256": sp.stage1_manifest_sha256,
                "stage1_git_commit": sp.stage1_git_commit,
                "k_ref": sp.k_ref,
                "delta_vis": sp.delta_vis,
            }
            for k, sp in specs.items()
        },
        "environment": manifest.get("environment", {}),
    }
    atomic_write_json(out_dir / "provenance.json", provenance)

    audit_summary = {
        "experiment_id": exp_id,
        "profile": profile,
        "completed_utc": datetime.now(timezone.utc).isoformat(),
        "total_elapsed_seconds": float(total_elapsed_sec),
        "git_branch": git_state["git_branch"],
        "git_commit": git_state["git_commit"],
        "git_dirty": bool(git_state["git_dirty"]),
        "expected_runs": len(tasks),
        "total_runs": len(completed),
        "verified_runs": sum(1 for r in completed if r.get("verified")),
        "all_verified": len(completed) == len(tasks) and all(bool(r.get("verified")) for r in completed),
        "total_overlap_violations": sum(
            int(r["metrics"]["overlap_violations"])
            + int(r["metrics"]["same_layer_overlap_violations_inv3"])
            for r in completed
        ),
        "total_height_order_violations": sum(
            int(r["metrics"]["height_order_violations"]) for r in completed
        ),
        "total_self_intersections": sum(
            int(r["metrics"]["self_intersections"]) for r in completed
        ),
        "h8_global_fallback_count": len(
            gate_summary["gate_1_hard_invariants_sparse_h8"]["global_fallback_triggers"]
        ),
        "h8_global_audit_count": len(
            gate_summary["gate_1_hard_invariants_sparse_h8"]["global_audit_triggers"]
        ),
        "guard_soft_spike_violation_count": len(
            gate_summary["gate_1_hard_invariants_sparse_h8"]["guard_soft_spike_violations"]
        ),
        "all_quantitative_gates_passed": bool(gate_summary["all_quantitative_gates_passed"]),
    }
    atomic_write_json(out_dir / "audit_summary.json", audit_summary)

    report_md = generate_markdown_report(
        audit_summary,
        main_rows,
        reg_blend_rows,
        ablation_rows,
        pareto_rows,
        gate_summary,
        specs,
        profile,
    )
    atomic_write_text(out_dir / "report.md", report_md)
    return audit_summary


# =============================================================================
# 6. CLI Entrypoint
# =============================================================================


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Rev. 6 Unified Benchmark Runner (visnotes_rev6_bench_01)."
    )
    p.add_argument(
        "--profile",
        choices=("phase6a", "phase6a_full", "phase6d"),
        default="phase6a",
        help="phase6a: fast seed-0 calibration & gate check; phase6a_full: +ablation+pareto at seed-0; phase6d: full multi-seed benchmark.",
    )
    p.add_argument("--stage1-public-root", type=Path, default=DEFAULT_STAGE1_PUBLIC_ROOT)
    p.add_argument("--stage1-masuta-root", type=Path, default=DEFAULT_STAGE1_MASUTA_ROOT)
    p.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    p.add_argument("--datasets", type=str, default=None, help="Optional comma-separated dataset override.")
    p.add_argument("--seeds", type=str, default=None, help="Optional comma-separated seeds (defaults: '0' for phase6a*, '0,1,2' for phase6d).")
    p.add_argument("--reg-blend", type=float, default=DEFAULT_REG_BLEND, help="Primary reg_blend value for Proposed-SelectiveOblique.")
    p.add_argument("--include-masuta", action="store_true", help="Include P1 masuta_cleaned dataset.")
    p.add_argument("--no-reg-blend-sweep", action="store_true", help="Skip reg_blend sweep in phase6a*.")
    p.add_argument("--no-ablations", action="store_true")
    p.add_argument("--no-pareto", action="store_true")
    p.add_argument("--z-budget-final", type=int, default=8000)
    p.add_argument("--t-outer", type=int, default=3)
    p.add_argument("--save-all-layouts", action="store_true")
    p.add_argument("--resume", action="store_true")
    p.add_argument("--force", action="store_true")
    p.add_argument("--aggregate-only", action="store_true")
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--allow-dirty", action="store_true")
    p.add_argument("--verbose", action="store_true")
    return p.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    out_dir = args.out_dir.resolve()
    pub_root = args.stage1_public_root.resolve()
    mas_root = args.stage1_masuta_root.resolve()

    if args.datasets:
        selected_datasets = [x.strip() for x in args.datasets.split(",") if x.strip()]
    elif args.profile in ("phase6a", "phase6a_full"):
        selected_datasets = list(REP_DATASETS) + list(SPARSE_DATASETS) + ["dblp_thms_2023"]
        if args.include_masuta:
            selected_datasets.append(MASUTA_DATASET)
    else:
        selected_datasets = list(PUBLIC8_ORDER) + ([MASUTA_DATASET] if args.include_masuta else [])

    if args.seeds is not None:
        seeds = [int(x.strip()) for x in args.seeds.split(",") if x.strip()]
    else:
        seeds = [0] if args.profile in ("phase6a", "phase6a_full") else [0, 1, 2]

    include_reg_blend_sweep = (
        args.profile in ("phase6a", "phase6a_full") and not args.no_reg_blend_sweep
    )
    include_ablations = (
        args.profile in ("phase6a_full", "phase6d") and not args.no_ablations
    )
    include_pareto = (
        args.profile in ("phase6a_full", "phase6d") and not args.no_pareto
    )

    git_state = inspect_git_state(out_dir)
    if git_state["git_dirty"] and not args.allow_dirty:
        raise RuntimeError(
            "Refusing to run with dirty Git working tree (use --allow-dirty only for dev/calibration):\n  "
            + "\n  ".join(git_state["git_dirty_files"])
        )

    specs = load_dataset_specs(pub_root, mas_root, selected_datasets)
    tasks = build_task_plan(
        args.profile,
        specs,
        seeds,
        default_reg_blend=float(args.reg_blend),
        include_reg_blend_sweep=include_reg_blend_sweep,
        include_ablations=include_ablations,
        include_pareto=include_pareto,
        save_all_layouts=args.save_all_layouts,
    )
    est = estimate_runtime(tasks)

    exp_id = out_dir.name
    manifest: dict[str, Any] = {
        "experiment_id": exp_id,
        "profile": args.profile,
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "git_branch": git_state["git_branch"],
        "git_commit": git_state["git_commit"],
        "git_dirty": bool(git_state["git_dirty"]),
        "git_dirty_files": git_state["git_dirty_files"],
        "co_unfold_kernel_library": _norm_rel_posix(DEFAULT_KERNEL_LIBRARY),
        "co_unfold_kernel_sha256": file_sha256(DEFAULT_KERNEL_LIBRARY) if DEFAULT_KERNEL_LIBRARY.is_file() else None,
        "compact_search_library": _norm_rel_posix(DEFAULT_SEARCH_LIBRARY),
        "compact_search_sha256": file_sha256(DEFAULT_SEARCH_LIBRARY) if DEFAULT_SEARCH_LIBRARY.is_file() else None,
        "selective_config_fields": sorted(_cfg_field_names()),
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
            "profile": args.profile,
            "datasets": selected_datasets,
            "seeds": seeds,
            "default_reg_blend": float(args.reg_blend),
            "include_reg_blend_sweep": include_reg_blend_sweep,
            "include_ablations": include_ablations,
            "include_pareto": include_pareto,
            "vertical_angle_deg": DEFAULT_VERTICAL_ANGLE_DEG,
            "alpha_cap_default_deg": DEFAULT_ALPHA_CAP_DEG,
            "alpha_soft_default_deg": DEFAULT_ALPHA_SOFT_DEG,
            "tau_layer_default": DEFAULT_TAU_LAYER,
        },
        "estimated_timing": est,
        "datasets": {
            k: {
                "display_name": sp.display_name,
                "regime": sp.regime,
                "tier": sp.tier,
                "ref_path": _norm_rel_posix(sp.ref_path),
                "ref_sha256": sp.ref_sha256,
                "k_ref": sp.k_ref,
                "delta_vis": sp.delta_vis,
                "stage1_git_commit": sp.stage1_git_commit,
                "stage1_manifest_sha256": sp.stage1_manifest_sha256,
            }
            for k, sp in specs.items()
        },
    }

    if args.dry_run:
        print(
            json.dumps(
                {
                    "dry_run": True,
                    "experiment_id": exp_id,
                    "profile": args.profile,
                    "git_branch": git_state["git_branch"],
                    "git_commit": git_state["git_commit"][:12],
                    "git_dirty": bool(git_state["git_dirty"]),
                    "datasets_verified": list(specs.keys()),
                    "seeds": seeds,
                    "reg_blend_supported_by_solver": ("reg_blend" in _cfg_field_names()),
                    "estimated_timing": est,
                    "out_dir": _norm_rel_posix(out_dir),
                },
                ensure_ascii=False,
                indent=2,
            )
        )
        return 0

    out_dir.mkdir(parents=True, exist_ok=True)
    atomic_write_json(out_dir / "manifest.json", manifest)

    t_global = time.perf_counter()
    if not args.aggregate_only:
        ref_cache: dict[str, tuple[dict[str, Any], dict[str, Any], dict[str, Any]]] = {}
        for ds_key, sp in specs.items():
            raw = json.loads(sp.ref_path.read_text(encoding="utf-8-sig"))
            norm = normalize_to_unit_canvas(dict(raw), margin=0.0)
            greedy_lay = json.loads((sp.layout_dir / "greedy_firstfit_seed0.json").read_text(encoding="utf-8-sig"))
            r3_gate = detect_regime3_auto_fixedxy(
                raw, k_ref=sp.k_ref, delta_vis=sp.delta_vis, greedy_layout=greedy_lay
            )
            ref_cache[ds_key] = (raw, norm, r3_gate)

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
            ref_raw, ref_norm, r3_gate = ref_cache[task.dataset]
            rec = execute_single_task(
                task,
                sp,
                ref_raw,
                ref_norm,
                r3_gate,
                git_state,
                out_dir,
                z_budget_final=args.z_budget_final,
                t_outer=args.t_outer,
                verbose=args.verbose,
            )
            atomic_write_json(run_path, rec)
            m = rec["metrics"]
            tel = rec["telemetry"]
            print(
                f"  -> K={m['used_layers']} MVAR={m['mvar']:.4f} CVR80={m['cvr80']:.4f} "
                f"P3D={m['pen_3d_inclusive']} X25D={m['x_25d']:.0f} Xpil={m['x_pil_25d']:.1f} "
                f"VPR={m['vpr']*100.0:.1f}% amax={m['alpha_max_deg']:.1f}deg "
                f"r={m['r_med_pt']:.2f} th10={m['theta_p10_deg']:.1f}deg "
                f"GS={tel['guard_soft_max_spike_ratio']:.2f}x "
                f"RB=({int(tel['h8_global_fallback_triggered'])},{int(tel['h8_global_audit_triggered'])}) "
                f"5inv={m['five_invariants_passed']} ver={rec['verified']} dt={rec['solve_elapsed_sec']:.1f}s",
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
        profile=args.profile,
        default_reg_blend=float(args.reg_blend),
        include_reg_blend_sweep=include_reg_blend_sweep,
        include_ablations=include_ablations,
        include_pareto=include_pareto,
    )
    print(
        f"\n[DONE] {exp_id} ({args.profile}): verified={audit['verified_runs']}/{audit['expected_runs']} "
        f"all_verified={audit['all_verified']} viol={audit['total_overlap_violations']} "
        f"rb=({audit['h8_global_fallback_count']},{audit['h8_global_audit_count']}) "
        f"gates={audit['all_quantitative_gates_passed']} elapsed={total_elapsed:.1f}s out={out_dir}",
        flush=True,
    )
    return 0 if audit["all_verified"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
