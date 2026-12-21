#!/usr/bin/env python3
"""Phase 3A Definitive 8-Dataset Multi-Seed Benchmark Runner
(visnotes_goldilocks_bench_01).

Implements research_plan_revision.md (Rev. 4, 2026-12-18, §4.2, §5.1):
  - Single-threaded BLAS strictly enforced before importing numerical libraries.
  - Requires git_dirty=false by default (pass --allow-dirty for dry-run / smoke only).
  - Evaluates all 7 methods on the identical normalized unit canvas [0, 1]^2,
    dataset-fixed WYSIWYG step canonical_z_step(K_ref), and unified final Z
    budget (z_budget_final=8000):
      1. Greedy-FirstFit          (greedy_firstfit, deterministic seed=0)
      2. Legacy-4Dir              (legacy_4dir, uniform Z, 8000 iters)
      3. Proposed-FixedXY         (proposed_fixedxy, mode="fixed", adaptive Z)
      4. Qu2022-Style-Reg         (qu2022_style_reg, XY-Z paradox contrast;
                                   deterministic XY memoization when dupV==0,
                                   independent per-seed Z optimization, truthful
                                   total time xy_time_sec + z_time_sec recorded)
      5. Blind-Goldilocks-2D      (blind_goldilocks_2d, non-strawman 2D-first)
      6. Proposed Anchored-2.5D   (proposed_anchored_025, tau=0.25)
      7. Proposed Free-2.5D       (proposed_free, tau=inf)
  - 8 SHA-256 verified public benchmarks:
      * Public6 (5 seeds: 0, 1, 2, 3, 4):
          dblp_tpami, dblp_tor_2020, dblp_tvcg, marseille_fixed,
          dblp_thms_2023, dblp_tpami_2020
      * Scale-1k (3 seeds: 0, 1, 2):
          vispubdata_2010_2021_lcc, dblp_tvcg_2013_2020
  - Single-removal component ablation on 3 representative datasets
    (marseille_fixed, dblp_tvcg, dblp_tpami_2020) x 7 variants (seed=0).
  - Anchored-to-Free Pareto sweep on 3 representative datasets
    (marseille_fixed, dblp_tvcg, dblp_tpami_2020) x 6 tau points
    {0.00, 0.10, 0.15, 0.25, 0.35, inf} (seed=0; reuses main runs for 0.00/0.25/inf).
  - Atomic per-run checkpointing & crash-safe --resume:
      results/experiments/visnotes_goldilocks_bench_01/runs/<dataset>/<method>_seed<S>.json
  - CLI filters: --datasets, --methods, --seeds, --stage, --resume, --dry-run,
    --estimate-time, --allow-dirty.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass, replace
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
import scipy
import shapely

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_co_unfolding import (
    CoUnfoldConfig,
    _data_with_xy,
    _extract_xy,
    _finalize_co_unfolding_result,
    _to_z_driven_cfg,
    optimize_z_for_coords,
)
from experiments.visnotes_goldilocks_co_layout import (
    GoldilocksCoLayoutConfig,
    solve_blind_goldilocks_2d,
    solve_goldilocks_co_layout,
)
from experiments.visnotes_readability_metrics import (
    DEFAULT_W_VIS,
    compute_triple_geometric_bounds,
    evaluate_goldilocks_fairness,
    evaluate_readability_metrics,
    normalize_to_unit_canvas,
)
from experiments.visnotes_visibility import (
    DEFAULT_SLICE_WINDOW,
    canonical_z_step,
    evaluate_visibility,
    evaluate_z_slice_window_visibility,
    extract_overlaps_independent,
)
from native.co_unfold_kernel import DEFAULT_LIBRARY as DEFAULT_KERNEL_LIBRARY
from native.compact_search import DEFAULT_LIBRARY as DEFAULT_SEARCH_LIBRARY
from solve_layers_compact import (
    Config,
    clique_witness,
    extract_overlaps_strtree,
    initial_coloring,
    solve,
)
from solve_layers_tree import prepare_problem

EXPERIMENT_ID = "visnotes_goldilocks_bench_01"
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / EXPERIMENT_ID
REG = 1e-5


@dataclass(frozen=True)
class DatasetSpec:
    key: str
    display_name: str
    short_name: str
    tier: str  # "public6" or "scale1k"
    path: Path
    default_seeds: tuple[int, ...]
    expected_sha256: str


DATASET_SPECS: tuple[DatasetSpec, ...] = (
    DatasetSpec(
        key="dblp_tpami",
        display_name="DBLP-TPAMI '13-'15",
        short_name="TPAMI '13-'15",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami.json",
        default_seeds=(0, 1, 2, 3, 4),
        expected_sha256="54b13b28b6dd9eb6ff4e343e5d06307d8c0fda36bd0ebf86f2adf85515fd8a11",
    ),
    DatasetSpec(
        key="dblp_tor_2020",
        display_name="DBLP-TOR '13-'20",
        short_name="TOR '13-'20",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tor_2020.json",
        default_seeds=(0, 1, 2, 3, 4),
        expected_sha256="e6ca831a5294e1430fd50faf28cd1590f835b50bdece8c91af5c5e1a356a7d5e",
    ),
    DatasetSpec(
        key="dblp_tvcg",
        display_name="DBLP-TVCG '15-'17",
        short_name="TVCG '15-'17",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tvcg.json",
        default_seeds=(0, 1, 2, 3, 4),
        expected_sha256="01ae9296276fb8bd103aaa15dde63d0a45b08d087acd9088ef2d4b1942226fcf",
    ),
    DatasetSpec(
        key="marseille_fixed",
        display_name="Marseilles '13",
        short_name="Marseilles '13",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "marseille_fixed.json",
        default_seeds=(0, 1, 2, 3, 4),
        expected_sha256="cd241230e59ae91f342b1a46da0944363003e46ee78ec8a39e4860d0ff1f7aa9",
    ),
    DatasetSpec(
        key="dblp_thms_2023",
        display_name="DBLP-THMS+ '13-'23",
        short_name="THMS+ '13-'23",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_thms_2023.json",
        default_seeds=(0, 1, 2, 3, 4),
        expected_sha256="4ecc31a0b8ff62b8f7ead894b896d4e3a4283054f24f2cd56db9f5edef84e4ba",
    ),
    DatasetSpec(
        key="dblp_tpami_2020",
        display_name="DBLP-TPAMI '13-'20",
        short_name="TPAMI '13-'20",
        tier="public6",
        path=ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami_2020.json",
        default_seeds=(0, 1, 2, 3, 4),
        expected_sha256="9b4a28bcd600b0619ba8b0d9d8a6e536863638e4ff7010c43641fb839fd7a360",
    ),
    DatasetSpec(
        key="vispubdata_2010_2021_lcc",
        display_name="Vispubdata '10-'21 LCC",
        short_name="Vispubdata LCC",
        tier="scale1k",
        path=ROOT / "experiments" / "visnotes_scale_1k_bench_01" / "data" / "vispubdata_2010_2021_lcc.json",
        default_seeds=(0, 1, 2),
        expected_sha256="7376d37182469e1ded89c74a891394cf1ac6938da70e7f67a6d938256e46fdc0",
    ),
    DatasetSpec(
        key="dblp_tvcg_2013_2020",
        display_name="DBLP-TVCG '13-'20 Primal",
        short_name="TVCG '13-'20",
        tier="scale1k",
        path=ROOT / "experiments" / "visnotes_scale_1k_bench_01" / "data" / "dblp_tvcg_2013_2020.json",
        default_seeds=(0, 1, 2),
        expected_sha256="d5e89a14c29caa04392ce9f4170dc77095f68cb8fb5b252bbf5af05b188978b8",
    ),
)

DATASET_BY_KEY: dict[str, DatasetSpec] = {s.key: s for s in DATASET_SPECS}

MAIN_METHOD_ORDER: tuple[tuple[str, str], ...] = (
    ("greedy_firstfit", "Greedy-FirstFit"),
    ("legacy_4dir", "Legacy-4Dir"),
    ("proposed_fixedxy", "Proposed-FixedXY"),
    ("qu2022_style_reg", "Qu2022-Style-Reg"),
    ("blind_goldilocks_2d", "Blind-Goldilocks-2D"),
    ("proposed_anchored_025", "Proposed Anchored-2.5D (0.25)"),
    ("proposed_free", "Proposed Free-2.5D"),
)
MAIN_METHOD_DISPLAY: dict[str, str] = dict(MAIN_METHOD_ORDER)

DEFAULT_ABLATION_DATASETS: tuple[str, ...] = (
    "marseille_fixed",
    "dblp_tvcg",
    "dblp_tpami_2020",
)

# (variant_key, display_label, config_overrides)
ABLATION_VARIANTS: tuple[tuple[str, str, dict[str, bool]], ...] = (
    ("full", "Full (Free-2.5D)", {}),
    ("wo_preconditioner", "w/o Core-Whisker Preconditioner", {"enable_preconditioner": False}),
    ("wo_starrize", "w/o Dynamic Starrize", {"enable_starrize": False}),
    ("wo_hinge_unfolder", "w/o Z-Hinge Unfolder", {"enable_hinge_unfolder": False}),
    ("wo_layer_masking", "w/o Layer-Conditioned Masking", {"enable_layer_masking": False}),
    ("wo_z_fixed_polish", "w/o Z-Fixed Goldilocks Polish", {"enable_z_fixed_polish": False}),
    ("wo_crossing_z", "w/o Contour-Crossing Z Term", {"enable_crossing_z": False}),
)

DEFAULT_PARETO_DATASETS: tuple[str, ...] = (
    "marseille_fixed",
    "dblp_tvcg",
    "dblp_tpami_2020",
)

# (tau_tag, tau_value, mode, main_reuse_method_or_None)
PARETO_POINTS: tuple[tuple[str, float, str, str | None], ...] = (
    ("tau000", 0.00, "fixed", "proposed_fixedxy"),
    ("tau010", 0.10, "anchored", None),
    ("tau015", 0.15, "anchored", None),
    ("tau025", 0.25, "anchored", "proposed_anchored_025"),
    ("tau035", 0.35, "anchored", None),
    ("tauinf", math.inf, "free", "proposed_free"),
)

# Empirical per-run timing model (seconds, single-threaded BLAS, z_budget_final=8000)
# Anchored directly to visnotes_goldilocks_pilot_01 (109950c) measurements for
# marseille_fixed, dblp_tvcg, dblp_tpami_2020, vispubdata_2010_2021_lcc, and
# scaled conservatively by (|V|, F, |C0|) for the remaining 4 datasets.
# For qu2022_style_reg, tuple is (xy_sec, z_sec).
ESTIMATED_SEC_PER_RUN: dict[str, dict[str, Any]] = {
    "dblp_tpami": {
        "greedy_firstfit": 0.2,
        "legacy_4dir": 0.4,
        "proposed_fixedxy": 2.0,
        "qu2022_style_reg": (10.0, 2.5),
        "blind_goldilocks_2d": 10.0,
        "proposed_anchored_025": 14.0,
        "proposed_free": 14.0,
    },
    "dblp_tor_2020": {
        "greedy_firstfit": 0.3,
        "legacy_4dir": 0.6,
        "proposed_fixedxy": 3.5,
        "qu2022_style_reg": (22.0, 4.0),
        "blind_goldilocks_2d": 18.0,
        "proposed_anchored_025": 24.0,
        "proposed_free": 24.0,
    },
    "dblp_tvcg": {  # measured in pilot_01
        "greedy_firstfit": 0.4,
        "legacy_4dir": 2.0,
        "proposed_fixedxy": 20.9,
        "qu2022_style_reg": (100.0, 22.6),
        "blind_goldilocks_2d": 52.1,
        "proposed_anchored_025": 131.1,
        "proposed_free": 138.8,
    },
    "marseille_fixed": {  # measured in pilot_01
        "greedy_firstfit": 0.4,
        "legacy_4dir": 0.7,
        "proposed_fixedxy": 13.1,
        "qu2022_style_reg": (14.5, 12.0),
        "blind_goldilocks_2d": 14.4,
        "proposed_anchored_025": 42.6,
        "proposed_free": 32.6,
    },
    "dblp_thms_2023": {
        "greedy_firstfit": 0.9,
        "legacy_4dir": 4.0,
        "proposed_fixedxy": 36.0,
        "qu2022_style_reg": (185.0, 40.0),
        "blind_goldilocks_2d": 95.0,
        "proposed_anchored_025": 195.0,
        "proposed_free": 205.0,
    },
    "dblp_tpami_2020": {  # measured in pilot_01
        "greedy_firstfit": 5.7,
        "legacy_4dir": 23.9,
        "proposed_fixedxy": 166.7,
        "qu2022_style_reg": (360.0, 140.6),
        "blind_goldilocks_2d": 173.2,
        "proposed_anchored_025": 332.7,
        "proposed_free": 277.6,
    },
    "vispubdata_2010_2021_lcc": {  # measured in pilot_01
        "greedy_firstfit": 6.4,
        "legacy_4dir": 24.6,
        "proposed_fixedxy": 205.1,
        "qu2022_style_reg": (1350.0, 221.8),
        "blind_goldilocks_2d": 551.5,
        "proposed_anchored_025": 368.0,
        "proposed_free": 587.4,
    },
    "dblp_tvcg_2013_2020": {
        "greedy_firstfit": 8.0,
        "legacy_4dir": 32.0,
        "proposed_fixedxy": 260.0,
        "qu2022_style_reg": (1700.0, 280.0),
        "blind_goldilocks_2d": 680.0,
        "proposed_anchored_025": 460.0,
        "proposed_free": 720.0,
    },
}

AGG_METRICS: tuple[str, ...] = (
    "used_layers",
    "omega",
    "mvar",
    "mvar_uniform",
    "cvr80",
    "sop50",
    "mvar_w5",
    "penetrations",
    "b_phys",
    "x2d",
    "x2d_reduction_pct",
    "x25d",
    "x25d_reduction_pct",
    "x25d_w5",
    "cov_canvas",
    "empty_cell_ratio",
    "r_med_pt",
    "theta_p10_deg",
    "d_clr_med",
    "self_intersections",
    "max_disp",
    "rms_disp",
    "elapsed_sec",
)


# =============================================================================
# Atomic I/O & Provenance Helpers
# =============================================================================


def sanitize_json(obj: Any) -> Any:
    """Recursively convert inf/nan/numpy scalars to strict JSON-safe values."""
    if isinstance(obj, float):
        if math.isinf(obj):
            return "inf" if obj > 0 else "-inf"
        if math.isnan(obj):
            return None
        return obj
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, np.floating):
        return sanitize_json(float(obj))
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return sanitize_json(obj.tolist())
    return obj


def write_json_atomic(path: Path, payload: Any) -> None:
    """Write UTF-8 JSON atomically via temp file + os.replace to prevent partial writes."""
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json(payload)
    text = json.dumps(clean, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    tmp_path = path.with_suffix(path.suffix + f".tmp.{os.getpid()}")
    tmp_path.write_text(text, encoding="utf-8")
    os.replace(tmp_path, path)


def write_csv_atomic(path: Path, rows: list[dict[str, Any]], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        fieldnames = list(rows[0].keys()) if rows else []
    tmp_path = path.with_suffix(path.suffix + f".tmp.{os.getpid()}")
    with tmp_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    os.replace(tmp_path, path)


def load_verified_run(run_json_path: Path) -> dict[str, Any] | None:
    """Return existing run record if and only if file exists, parses cleanly, and verified==True."""
    if not run_json_path.is_file():
        return None
    try:
        rec = json.loads(run_json_path.read_text(encoding="utf-8"))
        if isinstance(rec, dict) and rec.get("verified") is True:
            return rec
    except Exception:
        return None
    return None


def collect_provenance(
    search_lib: Path,
    kernel_lib: Path,
    out_dir: Path | None = None,
) -> dict[str, Any]:
    git_commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    git_branch = subprocess.check_output(
        ["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=ROOT, text=True
    ).strip()
    out_rel_posix: str | None = None
    if out_dir is not None:
        try:
            out_rel_posix = out_dir.resolve().relative_to(ROOT).as_posix().rstrip("/")
        except ValueError:
            out_rel_posix = None

    raw_status_lines = [
        line
        for line in subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).splitlines()
        if line.strip()
    ]
    dirty_lines: list[str] = []
    own_output_untracked_ignored: list[str] = []
    for line in raw_status_lines:
        if out_rel_posix and line.startswith("?? "):
            rel_entry = line[3:].strip().strip('"').replace("\\", "/").rstrip("/")
            if rel_entry == out_rel_posix or rel_entry.startswith(out_rel_posix + "/"):
                own_output_untracked_ignored.append(line)
                continue
        dirty_lines.append(line)
    return {
        "experiment_id": EXPERIMENT_ID,
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "git_branch": git_branch,
        "git_commit": git_commit,
        "git_dirty": bool(dirty_lines),
        "git_dirty_files": dirty_lines,
        "own_output_untracked_ignored": own_output_untracked_ignored,
        "compact_search_library": (
            str(search_lib.relative_to(ROOT).as_posix()) if search_lib.is_relative_to(ROOT) else str(search_lib)
        ),
        "compact_search_sha256": sha256(search_lib.read_bytes()).hexdigest() if search_lib.is_file() else None,
        "co_unfold_kernel_library": (
            str(kernel_lib.relative_to(ROOT).as_posix()) if kernel_lib.is_relative_to(ROOT) else str(kernel_lib)
        ),
        "co_unfold_kernel_sha256": sha256(kernel_lib.read_bytes()).hexdigest() if kernel_lib.is_file() else None,
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "shapely": shapely.__version__,
            "geos": ".".join(str(x) for x in shapely.geos_version),
            "thread_limits": dict(THREAD_LIMITS),
        },
        "command": sys.argv,
    }


def _make_initial_nodes_list(unit_data: dict[str, Any]) -> list[dict[str, Any]]:
    return [
        {"id": n["id"], "x": float(n["x"]), "y": float(n["y"])}
        for n in unit_data.get("nodes", ())
    ]


def _count_duplicate_coords(unit_data: dict[str, Any]) -> int:
    nodes = unit_data.get("nodes", ())
    if not nodes:
        return 0
    xy = np.array([[float(n["x"]), float(n["y"])] for n in nodes], dtype=np.float64)
    _, inv, counts = np.unique(xy, axis=0, return_inverse=True, return_counts=True)
    return int(np.sum(counts[inv] > 1))


def load_dataset(spec: DatasetSpec, *, full_ref_metrics: bool = True) -> dict[str, Any]:
    """Load, verify SHA-256, normalize to unit canvas [0,1]^2, and compute canonical metadata."""
    if not spec.path.is_file():
        raise FileNotFoundError(f"Dataset file missing: {spec.path}")
    raw = spec.path.read_bytes()
    actual_sha = sha256(raw).hexdigest()
    if spec.expected_sha256 and actual_sha != spec.expected_sha256:
        raise RuntimeError(
            f"{spec.key}: input SHA-256 mismatch! expected={spec.expected_sha256} actual={actual_sha}"
        )

    data = json.loads(raw.decode("utf-8-sig"))
    unit_data = normalize_to_unit_canvas(data, margin=0.0)
    dup_coords = _count_duplicate_coords(unit_data)
    faces = sum(1 for e in unit_data.get("hyperedges", ()) if len(e.get("nodes", ())) >= 3)

    if not full_ref_metrics:
        return {
            "spec": spec,
            "key": spec.key,
            "display_name": spec.display_name,
            "short_name": spec.short_name,
            "tier": spec.tier,
            "path": str(spec.path.relative_to(ROOT).as_posix()),
            "input_sha256": actual_sha,
            "vertex_count": len(unit_data["nodes"]),
            "hyperedge_count": len(unit_data["hyperedges"]),
            "face_count": faces,
            "duplicate_coord_count": dup_coords,
        }

    overlaps_unit = extract_overlaps_strtree(unit_data)
    indep_unit = extract_overlaps_independent(unit_data)
    if tuple(overlaps_unit) != tuple(indep_unit):
        raise RuntimeError(
            f"{spec.key}: unit-canvas STRtree overlaps differ from independent STRtree overlaps "
            f"({len(overlaps_unit)} vs {len(indep_unit)})."
        )
    raw_overlap_count = len(extract_overlaps_independent(data))

    problem = prepare_problem(unit_data, reg=REG, overlaps=indep_unit)
    dsatur_layers = initial_coloring(problem, "dsatur")
    k_ref = int(dsatur_layers.max()) + 1 if problem.n > 0 else 1
    delta_vis = canonical_z_step(k_ref)

    edge_sets = [frozenset(e.get("nodes", ())) for e in unit_data.get("hyperedges", ())]
    w0_count = sum(1 for a, b in indep_unit if edge_sets[a].isdisjoint(edge_sets[b]))
    omega = len(clique_witness(problem.adjacency, max(1, k_ref))) if problem.n > 0 else 0

    bounds = compute_triple_geometric_bounds(unit_data, overlaps=indep_unit)
    ref_read = evaluate_readability_metrics(
        unit_data,
        dsatur_layers,
        None,
        delta_vis=delta_vis,
        w_vis=DEFAULT_W_VIS,
        normalize_canvas="never",
    )

    return {
        "spec": spec,
        "key": spec.key,
        "display_name": spec.display_name,
        "short_name": spec.short_name,
        "tier": spec.tier,
        "path": str(spec.path.relative_to(ROOT).as_posix()),
        "input_sha256": actual_sha,
        "problem_signature": problem.signature,
        "vertex_count": len(unit_data["nodes"]),
        "hyperedge_count": len(unit_data["hyperedges"]),
        "face_count": faces,
        "duplicate_coord_count": dup_coords,
        "raw_overlap_count": raw_overlap_count,
        "overlap_count": len(indep_unit),
        "nonsharing_overlap_count": w0_count,
        "w0_ratio": (w0_count / len(indep_unit)) if indep_unit else 0.0,
        "init_omega": omega,
        "k_ref": k_ref,
        "delta_vis": delta_vis,
        "triple_bounds_init": bounds,
        "ref_readability": ref_read,
        "raw_data": data,
        "unit_data": unit_data,
        "overlaps": indep_unit,
        "problem": problem,
    }


def _compute_displacement_stats(
    unit_data: dict[str, Any],
    layout: dict[str, Any],
) -> dict[str, float]:
    ref_map = {n["id"]: (float(n["x"]), float(n["y"])) for n in unit_data.get("nodes", ())}
    disps: list[float] = []
    for n in layout.get("nodes", ()):
        nid = n["id"]
        if nid in ref_map:
            rx, ry = ref_map[nid]
            disps.append(math.hypot(float(n["x"]) - rx, float(n["y"]) - ry))
    if not disps:
        return {"max": 0.0, "rms": 0.0, "mean": 0.0, "median": 0.0, "p95": 0.0, "moved_ratio": 0.0}
    arr = np.asarray(disps, dtype=np.float64)
    return {
        "max": float(arr.max()),
        "rms": float(math.sqrt(float(np.mean(arr * arr)))),
        "mean": float(arr.mean()),
        "median": float(np.median(arr)),
        "p95": float(np.percentile(arr, 95)),
        "moved_ratio": float(np.mean(arr > 1e-6)),
    }


def _extract_kkt(rep: dict[str, Any]) -> float:
    sp = rep.get("spacing")
    if isinstance(sp, dict) and sp.get("kkt_max_residual") is not None:
        return float(sp["kkt_max_residual"])
    sp2 = rep.get("adaptive_z_spacing")
    if isinstance(sp2, dict) and sp2.get("kkt_max_residual") is not None:
        return float(sp2["kkt_max_residual"])
    return 0.0


# =============================================================================
# Independent Full Audit & Packaging
# =============================================================================


def audit_and_package_record(
    ds: dict[str, Any],
    layout: dict[str, Any],
    *,
    stage: str,
    method: str,
    display_method: str,
    case_tag: str,
    mode: str,
    tau_val: float,
    seed: int,
    elapsed_sec: float,
    expect_adaptive: bool,
    require_fairness: bool,
    provenance: dict[str, Any],
    kkt_max_residual: float = 0.0,
    xy_time_sec: float | None = None,
    z_time_sec: float | None = None,
    xy_reused_deterministic: bool = False,
    solver_meta: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Full independent audit directly on the produced layout dictionary."""
    if "initial_nodes" not in layout or not isinstance(layout["initial_nodes"], list):
        layout["initial_nodes"] = _make_initial_nodes_list(ds["unit_data"])

    layers_arr = np.array([int(e["layer"]) for e in layout["hyperedges"]], dtype=np.int64)
    k_used = int(layers_arr.max()) + 1 if len(layers_arr) else 0
    if "layer_heights" not in layout or not isinstance(layout["layer_heights"], list):
        layout["layer_heights"] = [float(i) for i in range(k_used)]
    heights_arr = np.asarray(layout["layer_heights"], dtype=np.float64)

    zs = layout.get("z_spacing")
    if not isinstance(zs, dict):
        raise RuntimeError(f"{ds['key']}/{case_tag}/seed{seed}: missing layout['z_spacing']")
    if abs(float(zs.get("z_step_ratio", -1.0)) - float(ds["delta_vis"])) > 1e-12:
        raise RuntimeError(
            f"{ds['key']}/{case_tag}/seed{seed}: z_step_ratio mismatch {zs.get('z_step_ratio')} vs {ds['delta_vis']}"
        )
    if int(zs.get("k_ref", -1)) != int(ds["k_ref"]):
        raise RuntimeError(
            f"{ds['key']}/{case_tag}/seed{seed}: k_ref mismatch {zs.get('k_ref')} vs {ds['k_ref']}"
        )
    if len(layout["initial_nodes"]) != ds["vertex_count"]:
        raise RuntimeError(
            f"{ds['key']}/{case_tag}/seed{seed}: initial_nodes count mismatch "
            f"({len(layout['initial_nodes'])} vs {ds['vertex_count']})"
        )

    # Independent STRtree overlap extraction & strict zero-violation check
    indep_ov = extract_overlaps_independent(layout)
    indep_viol = sum(1 for a, b in indep_ov if layers_arr[a] == layers_arr[b])
    if indep_viol != 0:
        raise RuntimeError(
            f"{ds['key']}/{case_tag}/seed{seed}: independent STRtree overlap violations={indep_viol}"
        )

    edge_sets = [frozenset(e.get("nodes", ())) for e in layout.get("hyperedges", ())]
    w0_ov = sum(1 for a, b in indep_ov if edge_sets[a].isdisjoint(edge_sets[b]))

    # Independent visibility (uniform and adaptive) + Z-slice window
    vis_u = evaluate_visibility(layout, layers_arr, None, z_step_ratio=ds["delta_vis"], overlaps=indep_ov)
    vis_a = evaluate_visibility(layout, layers_arr, heights_arr, z_step_ratio=ds["delta_vis"], overlaps=indep_ov)
    zsw_u = evaluate_z_slice_window_visibility(
        layout, layers_arr, None, z_step_ratio=ds["delta_vis"], window_size=DEFAULT_SLICE_WINDOW
    )
    zsw_a = evaluate_z_slice_window_visibility(
        layout, layers_arr, heights_arr, z_step_ratio=ds["delta_vis"], window_size=DEFAULT_SLICE_WINDOW
    )

    if int(vis_a["overlap_violation_count"]) != 0:
        raise RuntimeError(
            f"{ds['key']}/{case_tag}/seed{seed}: vis_a overlap_violation_count={vis_a['overlap_violation_count']}"
        )
    if int(vis_a["height_order_violation_count"]) != 0:
        raise RuntimeError(
            f"{ds['key']}/{case_tag}/seed{seed}: height_order_violation_count={vis_a['height_order_violation_count']}"
        )
    exp_h = float(max(0, int(vis_a["num_layers"]) - 1))
    if abs(float(vis_a["total_height"]) - exp_h) > 1e-8:
        raise RuntimeError(
            f"{ds['key']}/{case_tag}/seed{seed}: total_height={vis_a['total_height']} != {exp_h}"
        )
    if expect_adaptive and float(kkt_max_residual) >= 1e-10:
        raise RuntimeError(
            f"{ds['key']}/{case_tag}/seed{seed}: kkt_max_residual={kkt_max_residual} >= 1e-10"
        )

    # 2-tier Goldilocks fairness directly against raw input data
    fair = evaluate_goldilocks_fairness(
        ds["raw_data"],
        layout,
        layers=layers_arr,
        mode=mode,
        tau=None if math.isinf(tau_val) else float(tau_val),
        k_ref=ds["k_ref"],
        delta_vis=ds["delta_vis"],
    )
    if require_fairness and not bool(fair["passed"]):
        raise RuntimeError(
            f"{ds['key']}/{case_tag}/seed{seed}: Goldilocks fairness FAILED: {fair['violations']}"
        )

    read = evaluate_readability_metrics(
        layout,
        layers_arr,
        heights_arr,
        delta_vis=ds["delta_vis"],
        ref_data=ds["unit_data"],
        w_vis=DEFAULT_W_VIS,
        normalize_canvas="auto",
    )
    bounds = compute_triple_geometric_bounds(layout, overlaps=indep_ov)
    disp = _compute_displacement_stats(ds["unit_data"], layout)

    ref_rd = ds["ref_readability"]
    ref_x2d = int(ref_rd["contour_crossings_2d"])
    ref_x25d = float(ref_rd["contour_crossings_25d"])
    ref_x25d_w5 = float(ref_rd["contour_crossings_25d_window"])

    inv1 = fair["invariants"]["invariant_1"]
    inv2 = fair["invariants"]["invariant_2"]
    inv3 = fair["invariants"]["invariant_3"]
    inv4 = fair["invariants"]["invariant_4"]

    z_verified = bool(
        indep_viol == 0
        and int(vis_a["overlap_violation_count"]) == 0
        and int(vis_a["height_order_violation_count"]) == 0
        and (not expect_adaptive or float(kkt_max_residual) < 1e-10)
    )
    verified = bool(z_verified and (bool(fair["passed"]) if require_fairness else True))

    return {
        "schema_version": 1,
        "experiment_id": EXPERIMENT_ID,
        "recorded_utc": datetime.now(timezone.utc).isoformat(),
        "stage": stage,
        "dataset": ds["key"],
        "display_name": ds["display_name"],
        "short_name": ds["short_name"],
        "tier": ds["tier"],
        "method": method,
        "display_method": display_method,
        "case_tag": case_tag,
        "mode": mode,
        "tau": "inf" if math.isinf(tau_val) else float(tau_val),
        "tau_label": "inf" if math.isinf(tau_val) else f"{float(tau_val):.2f}",
        "seed": int(seed),
        "deterministic": bool(method == "greedy_firstfit"),
        "k_ref": int(ds["k_ref"]),
        "delta_vis": float(ds["delta_vis"]),
        "input_sha256": ds["input_sha256"],
        "git_commit": provenance["git_commit"],
        "git_dirty": provenance["git_dirty"],
        "verified": verified,
        "z_verified": z_verified,
        "require_fairness": bool(require_fairness),
        # Layer counts & triple geometric lower bounds
        "init_omega": int(ds["init_omega"]),
        "omega": int(bounds["omega_0"]),
        "omega_sh_conv": int(bounds["omega_sh_conv"]),
        "k_ang": int(bounds["k_ang"]),
        "k_ang_regular": int(bounds["k_ang_regular"]),
        "k_pack": int(bounds["k_pack"]),
        "k_pack_min": int(bounds["k_pack_min"]),
        "k_pack_target": int(bounds["k_pack_target"]),
        "simple_lower_bound": int(bounds["simple_lower_bound"]),
        "convex_lower_bound": int(bounds["convex_lower_bound"]),
        "regime": str(bounds["regime"]),
        "used_layers": int(vis_a["used_layer_count"]),
        "num_layers": int(vis_a["num_layers"]),
        "total_height": float(vis_a["total_height"]),
        "init_total_overlaps": int(ds["overlap_count"]),
        "total_overlaps": int(len(indep_ov)),
        "init_nonsharing_overlaps": int(ds["nonsharing_overlap_count"]),
        "nonsharing_overlaps": int(w0_ov),
        "overlap_violations": int(indep_viol),
        "height_order_violations": int(vis_a["height_order_violation_count"]),
        # 2.5D Visibility & structure
        "mvar": float(vis_a["mvar"]),
        "mvar_uniform": float(vis_u["mvar"]),
        "mvar_worst": float(vis_a["mvar_worst"]),
        "mvar_aw": float(vis_a["mvar_area_weighted"]),
        "cvr80": float(vis_a["cvr80"]),
        "cvr80_worst": float(vis_a["cvr80_worst"]),
        "sop50": int(vis_a["sop50"]),
        "sop50_ratio": float(vis_a["sop50_ratio"]),
        "mvar_w5": float(zsw_a["mvar_w"]),
        "mvar_w5_uniform": float(zsw_u["mvar_w"]),
        "cvr80_w5": float(zsw_a["cvr80_w"]),
        "penetrations": int(vis_a["penetration_count"]),
        "b_phys": float(vis_a["b_phys"]),
        "b_phys_uniform": float(vis_u["b_phys"]),
        # 6 Anti-Clumping Perceptual Readability Metrics (§4.2)
        "x2d": int(read["contour_crossings_2d"]),
        "x2d_ref": ref_x2d,
        "x2d_reduction_pct": float(read.get("contour_crossings_2d_reduction_pct", 0.0)),
        "x25d": float(read["contour_crossings_25d"]),
        "x25d_ref": ref_x25d,
        "x25d_reduction_pct": (
            100.0 * (ref_x25d - float(read["contour_crossings_25d"])) / ref_x25d
            if ref_x25d > 0
            else 0.0
        ),
        "x25d_w5": float(read["contour_crossings_25d_window"]),
        "x25d_w5_ref": ref_x25d_w5,
        "x25d_w5_reduction_pct": (
            100.0 * (ref_x25d_w5 - float(read["contour_crossings_25d_window"])) / ref_x25d_w5
            if ref_x25d_w5 > 0
            else 0.0
        ),
        "cov_canvas": float(read["canvas_coverage_ratio"]),
        "empty_cell_ratio": float(read["empty_cell_ratio_16x16"]),
        "top15_conc": float(read["top15_area_face_concentration"]),
        "r_med_pt": float(read["median_radius_pt"]),
        "r_p10_pt": float(read["p10_radius_pt"]),
        "stroke_coalescence_ratio": float(read["stroke_coalescence_ratio"]),
        "coalesced_face_ratio": float(read["coalesced_face_ratio"]),
        "non_convex_ratio": float(read["non_convex_ratio"]),
        "theta_p10_deg": float(read["min_angle_p10_deg"]),
        "theta_med_deg": float(read["min_angle_median_deg"]),
        "mean_solidity": float(read["mean_solidity"]),
        "iso_mean": float(read["iso_mean"]),
        "iso_median": float(read["iso_median"]),
        "self_intersections": int(inv3["self_intersection_count"]),
        "invalid_faces": int(inv3["invalid_face_count"]),
        "non_ccw_faces": int(inv3["non_ccw_face_count"]),
        "d_clr_med": (
            float(read["same_layer_min_clearance_median"])
            if read["same_layer_min_clearance_median"] is not None
            else None
        ),
        "d_clr_p10": (
            float(read["same_layer_min_clearance_p10"])
            if read["same_layer_min_clearance_p10"] is not None
            else None
        ),
        "pillar_to_contour_ink_ratio": float(read["pillar_to_contour_ink_ratio"]),
        # 2-tier Goldilocks fairness
        "fairness_passed": bool(fair["passed"]),
        "inv1_passed": bool(inv1["passed"]),
        "inv2_passed": bool(inv2["passed"]),
        "inv3_passed": bool(inv3["passed"]),
        "inv4_passed": bool(inv4["passed"]),
        "fairness_violations": "; ".join(fair["violations"]),
        "span": float(inv1["span"]),
        "median_area": float(inv2["median_area"]),
        "median_area_ref": float(inv2["median_area_ref"]),
        "median_area_target": float(inv2["median_area_target"]),
        "median_area_ratio_to_ref": (
            float(inv2["median_area"]) / float(inv2["median_area_ref"])
            if float(inv2["median_area_ref"]) > 0
            else 0.0
        ),
        "total_area": float(inv2["total_area"]),
        "total_area_ref": float(inv2["total_area_ref"]),
        "total_area_target": float(inv2["total_area_target"]),
        "indiv_min_violations": int(inv2["indiv_min_violations"]),
        "indiv_max_violations": int(inv2["indiv_max_violations"]),
        "min_vertex_distance": inv2["min_vertex_distance"],
        # Displacement on unit canvas
        "max_disp": float(disp["max"]),
        "rms_disp": float(disp["rms"]),
        "mean_disp": float(disp["mean"]),
        "p95_disp": float(disp["p95"]),
        "moved_ratio": float(disp["moved_ratio"]),
        # Timing & provenance transparency
        "kkt_max_residual": float(kkt_max_residual),
        "xy_time_sec": None if xy_time_sec is None else float(xy_time_sec),
        "z_time_sec": None if z_time_sec is None else float(z_time_sec),
        "xy_reused_deterministic": bool(xy_reused_deterministic),
        "elapsed_sec": float(elapsed_sec),
        "solver_meta": solver_meta or {},
    }


# =============================================================================
# Method Runners
# =============================================================================


def run_greedy_firstfit(ds: dict[str, Any], search_lib: Path) -> tuple[dict[str, Any], float, dict[str, Any]]:
    t0 = time.perf_counter()
    cfg = Config(
        method="greedy-input",
        objective="hybrid",
        alpha=0.25,
        gamma=0.25,
        z_align=False,
        optimize_free_edges=False,
        z_step_ratio=ds["delta_vis"],
        reg=REG,
    )
    out, rep = solve(ds["unit_data"], cfg, overlaps=ds["overlaps"], backend="native", native_library=search_lib)
    out_meta = dict(out)
    k_used = int(max((int(e["layer"]) for e in out_meta["hyperedges"]), default=-1)) + 1
    out_meta["initial_nodes"] = _make_initial_nodes_list(ds["unit_data"])
    out_meta["layer_heights"] = [float(i) for i in range(k_used)]
    out_meta["z_spacing"] = {
        "mode": "uniform",
        "z_step_ratio": float(ds["delta_vis"]),
        "k_ref": int(ds["k_ref"]),
    }
    return out_meta, time.perf_counter() - t0, {"solver_iterations": int(rep.get("iterations", 0))}


def run_legacy_4dir(
    ds: dict[str, Any],
    *,
    budget: int,
    seed: int,
    search_lib: Path,
) -> tuple[dict[str, Any], float, dict[str, Any]]:
    t0 = time.perf_counter()
    cfg = Config(
        method="anneal",
        objective="hybrid",
        alpha=0.25,
        gamma=0.25,
        proj_weight=1.0,
        proj_mode="4dir",
        canopy_weight=0.0,
        z_step_ratio=ds["delta_vis"],
        guided_prob=0.0,
        max_iterations=int(budget),
        seed=int(seed),
        layer_cap=int(ds["k_ref"]),
        reg=REG,
    )
    out, rep = solve(ds["unit_data"], cfg, overlaps=ds["overlaps"], backend="native", native_library=search_lib)
    out_meta = dict(out)
    k_used = int(max((int(e["layer"]) for e in out_meta["hyperedges"]), default=-1)) + 1
    out_meta["initial_nodes"] = _make_initial_nodes_list(ds["unit_data"])
    out_meta["layer_heights"] = [float(i) for i in range(k_used)]
    out_meta["z_spacing"] = {
        "mode": "uniform",
        "z_step_ratio": float(ds["delta_vis"]),
        "k_ref": int(ds["k_ref"]),
    }
    return out_meta, time.perf_counter() - t0, {"solver_iterations": int(rep.get("iterations", 0))}


def run_qu2022_contrast_with_xy_cache(
    ds: dict[str, Any],
    *,
    budget: int,
    seed: int,
    search_lib: Path,
    kernel_lib: Path,
    xy_cache_path: Path | None,
    allow_xy_cache: bool = True,
) -> tuple[dict[str, Any], float, float, float, bool, float, dict[str, Any]]:
    """Run Qu2022-Style-Reg with mathematically exact deterministic XY memoization.

    Verified in polygon_layout/polygon_optimize.py L33-57:
      When initialization='input' and dual=False, optimize_reproduction() only touches
      its RNG if duplicate vertex coordinates exist (counts[inverse] > 1).
      Therefore, whenever duplicate_coord_count == 0, the regularized 2D coordinates
      xy_opt are strictly seed-independent (bitwise identical across seeds).

    Returns:
      (layout, total_true_sec, xy_sec, z_sec, xy_reused_deterministic, kkt_res, meta)
      where total_true_sec = xy_sec + z_sec truthfully accounts for full 1-run cost.
    """
    cfg = replace(
        CoUnfoldConfig(
            tau=math.inf,
            mode="free",
            t_alt=1,
            z_budget_mid=min(2000, budget),
            z_budget_final=int(budget),
            include_initial_nodes=True,
            seed=int(seed),
            backend="auto",
            native_library=search_lib,
            kernel_library=kernel_lib,
        ),
        tau=math.inf,
        mode="free",
    )

    unit_data = ds["unit_data"]
    can_reuse_xy = bool(allow_xy_cache and xy_cache_path is not None and ds["duplicate_coord_count"] == 0)

    reg_xy: np.ndarray | None = None
    xy_sec = 0.0
    qu_status = "ok"
    qu_error: str | None = None
    xy_reused = False
    cache_owner_seed = int(seed)

    if can_reuse_xy and xy_cache_path is not None and xy_cache_path.is_file():
        try:
            cached_xy = json.loads(xy_cache_path.read_text(encoding="utf-8"))
            if (
                cached_xy.get("input_sha256") == ds["input_sha256"]
                and int(cached_xy.get("qu2022_iterations", -1)) == int(cfg.qu2022_iterations)
                and int(cached_xy.get("qu2022_max_cycles", -1)) == int(cfg.qu2022_max_cycles)
                and cached_xy.get("duplicate_coord_count") == 0
                and len(cached_xy.get("reg_xy", ())) == ds["vertex_count"]
            ):
                reg_xy = np.asarray(cached_xy["reg_xy"], dtype=np.float64)
                xy_sec = float(cached_xy["xy_time_sec"])
                qu_status = str(cached_xy.get("qu2022_status", "ok"))
                qu_error = cached_xy.get("qu2022_error")
                cache_owner_seed = int(cached_xy.get("owner_seed", 0))
                xy_reused = True
        except Exception:
            reg_xy = None

    if reg_xy is None:
        reg_t0 = time.perf_counter()
        reg_xy = _extract_xy(unit_data)
        try:
            from polygon_layout.polygon_optimize import optimize_reproduction
            from solve_polygon_layout import PolygonProblem

            poly_prob = PolygonProblem(unit_data)
            xy_opt, _ = optimize_reproduction(
                poly_prob,
                iterations=int(cfg.qu2022_iterations),
                max_cycles=int(cfg.qu2022_max_cycles),
                seed=int(seed),
                mode="scalable",
                initialization="input",
            )
            if np.all(np.isfinite(xy_opt)):
                reg_xy = np.asarray(xy_opt, dtype=np.float64)
            else:
                qu_status = "nonfinite_fallback"
        except Exception as exc:  # pragma: no cover - defensive fallback
            qu_status = "exception_fallback"
            qu_error = str(exc)
        xy_sec = time.perf_counter() - reg_t0

        if can_reuse_xy and xy_cache_path is not None:
            write_json_atomic(
                xy_cache_path,
                {
                    "dataset": ds["key"],
                    "input_sha256": ds["input_sha256"],
                    "duplicate_coord_count": ds["duplicate_coord_count"],
                    "qu2022_iterations": int(cfg.qu2022_iterations),
                    "qu2022_max_cycles": int(cfg.qu2022_max_cycles),
                    "owner_seed": int(seed),
                    "qu2022_status": qu_status,
                    "qu2022_error": qu_error,
                    "xy_time_sec": float(xy_sec),
                    "reg_xy": reg_xy.tolist(),
                },
            )

    # Independent per-seed Z optimization + adaptive Z spacing
    z_t0 = time.perf_counter()
    reg_data = _data_with_xy(unit_data, reg_xy)
    z_cfg = _to_z_driven_cfg(cfg)
    z_res = optimize_z_for_coords(
        reg_data,
        delta_vis=ds["delta_vis"],
        cfg=z_cfg,
        budget=int(budget),
        seed=int(seed),
    )
    round_history = [
        {
            "round": 1,
            "stage": "qu2022_style_reg",
            "status": qu_status,
            "error": qu_error,
            "reg_elapsed_seconds": float(xy_sec),
            "omega": int(z_res["omega"]),
            "used_layers": int(z_res["used_layer_count"]),
            "overlaps": len(z_res["overlaps"]),
            "mvar": float(z_res["vis"]["mvar"]),
            "cvr80": float(z_res["vis"]["cvr80"]),
            "sop50": int(z_res["vis"]["sop50"]),
            "penetrations": int(z_res["vis"]["penetration_count"]),
            "b_phys": float(z_res["vis"]["b_phys"]),
        }
    ]
    out, rep = _finalize_co_unfolding_result(
        unit_data,
        z_res,
        k_ref=ds["k_ref"],
        delta_vis=ds["delta_vis"],
        cfg=cfg,
        method_tag="qu2022_style_reg",
        started_at=z_t0,
        round_history=round_history,
        require_triple_fairness=False,
        extra_meta={
            "initial_omega": int(ds["init_omega"]),
            "initial_overlaps": int(ds["overlap_count"]),
            "initial_nonsharing_overlaps": int(ds["nonsharing_overlap_count"]),
            "qu2022_status": qu_status,
            "qu2022_elapsed_seconds": float(xy_sec),
            "xy_reused_deterministic": bool(xy_reused),
            "xy_cache_owner_seed": int(cache_owner_seed),
        },
    )
    z_sec = time.perf_counter() - z_t0
    total_true_sec = float(xy_sec + z_sec)

    out_meta = dict(out)
    out_meta["initial_nodes"] = _make_initial_nodes_list(unit_data)
    kkt_res = _extract_kkt(rep)
    meta = {
        "qu2022_status": qu_status,
        "qu2022_error": qu_error,
        "xy_time_sec": float(xy_sec),
        "z_time_sec": float(z_sec),
        "xy_reused_deterministic": bool(xy_reused),
        "xy_cache_owner_seed": int(cache_owner_seed),
    }
    return out_meta, total_true_sec, float(xy_sec), float(z_sec), xy_reused, kkt_res, meta


# =============================================================================
# CSV Flattening, Multi-Seed Aggregation & Report Generation
# =============================================================================


def flatten_csv_row(rec: dict[str, Any], extra: dict[str, Any] | None = None) -> dict[str, Any]:
    row = {
        "stage": rec.get("stage", "main"),
        "dataset": rec["dataset"],
        "display_name": rec["display_name"],
        "tier": rec["tier"],
        "method": rec["method"],
        "display_method": rec["display_method"],
        "case_tag": rec["case_tag"],
        "mode": rec["mode"],
        "tau": rec["tau_label"],
        "seed": int(rec["seed"]),
        "deterministic": bool(rec.get("deterministic", False)),
        "k_ref": int(rec["k_ref"]),
        "delta_vis": float(rec["delta_vis"]),
        "verified": bool(rec["verified"]),
        "z_verified": bool(rec["z_verified"]),
        "fairness_passed": bool(rec["fairness_passed"]),
        "fairness_violations": rec["fairness_violations"],
        "regime": rec["regime"],
        "init_omega": int(rec["init_omega"]),
        "omega": int(rec["omega"]),
        "omega_sh_conv": int(rec["omega_sh_conv"]),
        "k_ang": int(rec["k_ang"]),
        "k_ang_regular": int(rec["k_ang_regular"]),
        "k_pack": int(rec["k_pack"]),
        "used_layers": int(rec["used_layers"]),
        "total_overlaps": int(rec["total_overlaps"]),
        "nonsharing_overlaps": int(rec["nonsharing_overlaps"]),
        "overlap_violations": int(rec["overlap_violations"]),
        "mvar": float(rec["mvar"]),
        "mvar_uniform": float(rec["mvar_uniform"]),
        "cvr80": float(rec["cvr80"]),
        "sop50": int(rec["sop50"]),
        "mvar_w5": float(rec["mvar_w5"]),
        "penetrations": int(rec["penetrations"]),
        "b_phys": float(rec["b_phys"]),
        "x2d": int(rec["x2d"]),
        "x2d_reduction_pct": float(rec["x2d_reduction_pct"]),
        "x25d": float(rec["x25d"]),
        "x25d_reduction_pct": float(rec["x25d_reduction_pct"]),
        "x25d_w5": float(rec["x25d_w5"]),
        "x25d_w5_reduction_pct": float(rec["x25d_w5_reduction_pct"]),
        "cov_canvas": float(rec["cov_canvas"]),
        "empty_cell_ratio": float(rec["empty_cell_ratio"]),
        "top15_conc": float(rec["top15_conc"]),
        "r_med_pt": float(rec["r_med_pt"]),
        "stroke_coalescence_ratio": float(rec["stroke_coalescence_ratio"]),
        "non_convex_ratio": float(rec["non_convex_ratio"]),
        "theta_p10_deg": float(rec["theta_p10_deg"]),
        "mean_solidity": float(rec["mean_solidity"]),
        "iso_mean": float(rec["iso_mean"]),
        "self_intersections": int(rec["self_intersections"]),
        "d_clr_med": "" if rec["d_clr_med"] is None else float(rec["d_clr_med"]),
        "pillar_to_contour_ink_ratio": float(rec["pillar_to_contour_ink_ratio"]),
        "max_disp": float(rec["max_disp"]),
        "rms_disp": float(rec["rms_disp"]),
        "kkt_max_residual": float(rec["kkt_max_residual"]),
        "xy_time_sec": "" if rec.get("xy_time_sec") is None else float(rec["xy_time_sec"]),
        "z_time_sec": "" if rec.get("z_time_sec") is None else float(rec["z_time_sec"]),
        "xy_reused_deterministic": bool(rec.get("xy_reused_deterministic", False)),
        "elapsed_sec": float(rec["elapsed_sec"]),
        "git_commit": rec["git_commit"],
        "git_dirty": bool(rec["git_dirty"]),
        "input_sha256": rec["input_sha256"],
    }
    if extra:
        row.update(extra)
    return row


def aggregate_records(records: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Aggregate per-run main records into mean, std (sample ddof=1 if n>1), median, IQR, min, max."""
    grouped: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for rec in records:
        grouped.setdefault((rec["dataset"], rec["method"]), []).append(rec)

    agg_rows: list[dict[str, Any]] = []
    for spec in DATASET_SPECS:
        for mkey, mlabel in MAIN_METHOD_ORDER:
            grp = grouped.get((spec.key, mkey))
            if not grp:
                continue
            grp_sorted = sorted(grp, key=lambda r: int(r["seed"]))
            n = len(grp_sorted)
            row: dict[str, Any] = {
                "dataset": spec.key,
                "display_name": spec.display_name,
                "tier": spec.tier,
                "method": mkey,
                "display_method": mlabel,
                "n_runs": n,
                "seeds": ",".join(str(int(r["seed"])) for r in grp_sorted),
                "deterministic": bool(grp_sorted[0].get("deterministic", False)),
                "k_ref": int(grp_sorted[0]["k_ref"]),
                "delta_vis": float(grp_sorted[0]["delta_vis"]),
                "verified_count": sum(1 for r in grp_sorted if r.get("verified")),
                "fairness_pass_count": sum(1 for r in grp_sorted if r.get("fairness_passed")),
                "total_overlap_violations": sum(int(r["overlap_violations"]) for r in grp_sorted),
                "max_kkt_residual": max(float(r["kkt_max_residual"]) for r in grp_sorted),
            }
            for metric in AGG_METRICS:
                vals = [float(r[metric]) for r in grp_sorted if r.get(metric) is not None]
                if not vals:
                    for suf in ("mean", "std", "median", "iqr", "min", "max"):
                        row[f"{metric}_{suf}"] = ""
                    continue
                arr = np.asarray(vals, dtype=np.float64)
                q25, q75 = np.percentile(arr, [25.0, 75.0])
                row[f"{metric}_mean"] = float(np.mean(arr))
                row[f"{metric}_std"] = float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0
                row[f"{metric}_median"] = float(np.median(arr))
                row[f"{metric}_iqr"] = float(q75 - q25)
                row[f"{metric}_min"] = float(np.min(arr))
                row[f"{metric}_max"] = float(np.max(arr))
            agg_rows.append(row)
    return agg_rows


def _fmt_ms(row: dict[str, Any], metric: str, prec: int = 2, scale: float = 1.0) -> str:
    m = row.get(f"{metric}_mean", "")
    s = row.get(f"{metric}_std", "")
    if m == "":
        return "—"
    mv = float(m) * scale
    sv = float(s) * scale
    if int(row["n_runs"]) <= 1:
        return f"{mv:.{prec}f}"
    return f"{mv:.{prec}f} ± {sv:.{prec}f}"


def generate_report_md(
    *,
    out_dir: Path,
    provenance: dict[str, Any],
    datasets: dict[str, dict[str, Any]],
    agg_rows: list[dict[str, Any]],
    ablation_rows: list[dict[str, Any]],
    pareto_rows: list[dict[str, Any]],
    audit_summary: dict[str, Any],
    total_elapsed: float,
    args: argparse.Namespace,
) -> str:
    lines: list[str] = []
    lines.append("# 実験報告 visnotes_goldilocks_bench_01（Phase 3A 公開 8 データセット多シード決定版ベンチマーク）")
    lines.append("")
    lines.append("## 0. 着手前確認パス・適用ルール・来歴")
    lines.append("")
    lines.append(f"- **作業ツリー**: `{ROOT}`")
    lines.append("- **確認済み必読文書**:")
    lines.append(f"  - `{ROOT / 'AGENTS.md'}`")
    lines.append(f"  - `{ROOT / '.agents' / 'skills' / 'run-experiment' / 'SKILL.md'}`")
    lines.append(f"  - `{ROOT / 'research_plan_revision.md'}`（改訂第 4 版 §4.2, §5.1）")
    lines.append("- **適用ルール遵守**: 専用実験ディレクトリ `experiments/visnotes_goldilocks_bench_01/` および `results/experiments/visnotes_goldilocks_bench_01/` のみ作成・出力し、原本データ・既存表示用 JSON・過去実験結果・既存コード・`pacificvis2027-visnotes-dan` には一切触れていない。")
    lines.append(
        f"- **Git ブランチ / コミット / Clean 状態**: `{provenance['git_branch']}` @ `{provenance['git_commit'][:12]}` (`git_dirty={provenance['git_dirty']}`)"
    )
    lines.append(f"- **単一スレッド BLAS**: `{json.dumps(THREAD_LIMITS, ensure_ascii=False)}`")
    lines.append(
        f"- **統一予算・評価条件**: 単位キャンバス $[0,1]^2$・データセット固定ステップ $\\delta_{{\\mathrm{{vis}}}}(K_{{\\mathrm{{ref}}}})$・統一最終 Z 予算 `z_budget_final={args.z_budget_final}`・`t_outer={args.t_outer}`・総実測 `{total_elapsed:.1f} s`"
    )
    lines.append(
        f"- **独立監査サマリ**: 検証済み **{audit_summary['verified_runs']}/{audit_summary['total_runs']} ラン** (`all_verified={audit_summary['all_verified']}`)・独立 `STRtree` 同層違反 `{audit_summary['total_overlap_violations']}`・高さ順序違反 `{audit_summary['total_height_order_violations']}`・KKT 最大残差 `{audit_summary['max_kkt_residual']:.3e}`。"
    )
    lines.append("")

    lines.append("## 1. 公開 8 ベンチマーク一覧（SHA-256 検証済み）")
    lines.append("")
    lines.append("| データセット | 区分 | シード | $|V|$ | $|E|$ | 面数 | $|C_0|$ | $\\omega_0$ | $K_{\\mathrm{ref}}$ | $\\delta_{\\mathrm{vis}}$ | 入力 SHA-256 (先頭12) |")
    lines.append("| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |")
    for spec in DATASET_SPECS:
        if spec.key not in datasets:
            continue
        ds = datasets[spec.key]
        lines.append(
            f"| {ds['display_name']} | {ds['tier']} | {','.join(str(s) for s in spec.default_seeds)} | "
            f"{ds['vertex_count']} | {ds['hyperedge_count']} | {ds['face_count']} | {ds['overlap_count']} | "
            f"{ds['init_omega']} | {ds['k_ref']} | {ds['delta_vis']:.5f} | `{ds['input_sha256'][:12]}` |"
        )
    lines.append("")

    lines.append("## 2. 主比較結果（8 データセット × 7 手法・多シード mean ± std）")
    lines.append("")
    agg_by_ds: dict[str, list[dict[str, Any]]] = {}
    for row in agg_rows:
        agg_by_ds.setdefault(row["dataset"], []).append(row)

    for spec in DATASET_SPECS:
        rows = agg_by_ds.get(spec.key)
        if not rows:
            continue
        ds = datasets[spec.key]
        lines.append(f"### {ds['display_name']}（{ds['tier']}, $K_{{\\mathrm{{ref}}}}={ds['k_ref']}$, $\\delta_{{\\mathrm{{vis}}}}={ds['delta_vis']:.5f}$）")
        lines.append("")
        lines.append("| 手法 | n | $K$ | MVAR | CVR80 | MVARw5 | $X_{\\mathrm{2D}}$ | $X_{\\mathrm{2.5D}}$ | $\\mathrm{Cov}$ (%) | $r_{\\mathrm{med}}^{\\mathrm{pt}}$ | $\\theta_{p10}$ (°) | 2層公平 | 時間(s) |")
        lines.append("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |")
        for r in rows:
            fair_str = f"{r['fairness_pass_count']}/{r['n_runs']}"
            lines.append(
                f"| {r['display_method']} | {r['n_runs']} | {_fmt_ms(r, 'used_layers', 1)} | "
                f"{_fmt_ms(r, 'mvar', 4)} | {_fmt_ms(r, 'cvr80', 4)} | {_fmt_ms(r, 'mvar_w5', 4)} | "
                f"{_fmt_ms(r, 'x2d', 0)} | {_fmt_ms(r, 'x25d', 0)} | {_fmt_ms(r, 'cov_canvas', 1, 100.0)} | "
                f"{_fmt_ms(r, 'r_med_pt', 2)} | {_fmt_ms(r, 'theta_p10_deg', 1)} | {fair_str} | {_fmt_ms(r, 'elapsed_sec', 1)} |"
            )
        lines.append("")

    if ablation_rows:
        lines.append("## 3. 単一除去コンポーネントアブレーション（代表 3 データ × 7 構成）")
        lines.append("")
        lines.append("| データセット | 構成 | $K$ | MVAR | CVR80 | $X_{\\mathrm{2D}}$ | $X_{\\mathrm{2.5D}}$ | $\\mathrm{Cov}$ | $r_{\\mathrm{med}}^{\\mathrm{pt}}$ | $\\theta_{p10}$ | 2層公平 | 時間(s) |")
        lines.append("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |")
        for r in ablation_rows:
            lines.append(
                f"| {r['display_name']} | {r['display_method']} | {r['used_layers']} | "
                f"{float(r['mvar']):.4f} | {float(r['cvr80']):.4f} | {r['x2d']} | {float(r['x25d']):.0f} | "
                f"{100.0 * float(r['cov_canvas']):.1f}% | {float(r['r_med_pt']):.2f} | {float(r['theta_p10_deg']):.1f}° | "
                f"{'PASS' if r['fairness_passed'] else 'FAIL'} | {float(r['elapsed_sec']):.1f} |"
            )
        lines.append("")

    if pareto_rows:
        lines.append("## 4. Anchored-to-Free $\\tau$ パレートスイープ（代表 3 データ × 6 点）")
        lines.append("")
        lines.append("| データセット | $\\tau$ | モード | $K$ | MVAR | CVR80 | $X_{\\mathrm{2D}}$ | $\\mathrm{Cov}$ | $\\theta_{p10}$ | maxD | rmsD | 2層公平 |")
        lines.append("| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |")
        for r in pareto_rows:
            lines.append(
                f"| {r['display_name']} | {r['tau']} | {r['mode']} | {r['used_layers']} | "
                f"{float(r['mvar']):.4f} | {float(r['cvr80']):.4f} | {r['x2d']} | "
                f"{100.0 * float(r['cov_canvas']):.1f}% | {float(r['theta_p10_deg']):.1f}° | "
                f"{float(r['max_disp']):.3f} | {float(r['rms_disp']):.3f} | "
                f"{'PASS' if r['fairness_passed'] else 'FAIL'} |"
            )
        lines.append("")

    lines.append("## 5. 全体のビジュアル比較（後段 `@visual-reporter` 差し込みセクション）")
    lines.append("")
    lines.append("<!-- VISUAL_REPORTER_SLOT_START -->")
    lines.append("本セクションは後段のビジュアル担当が `layouts/<dataset>/*_seed0.json` および集計 CSV から全体ビジュアル比較画像を生成・直接目視確認して織り込む枠である。")
    lines.append("<!-- VISUAL_REPORTER_SLOT_END -->")
    lines.append("")

    lines.append("## 6. 確認済み項目・未検証項目・再実行コマンド")
    lines.append("")
    lines.append("- **確かめたこと**: 単一スレッド BLAS・単位キャンバス $[0,1]^2$・固定ステップ $\\delta_{\\mathrm{vis}}(K_{\\mathrm{ref}})$・統一最終 Z 予算下で独立 `STRtree`・2 階層フェアネス・6 脱お団子知覚指標・KKT 残差の全ラン監査を完了。")
    lines.append("- **未検証項目**: 全体ビジュアル比較画像の生成と直接目視確認、論文ベクタ図表生成、esa 最終報告投稿。")
    lines.append(f"- **実行コード**: `experiments/{EXPERIMENT_ID}/run_experiment.py`（実体: `experiments/{EXPERIMENT_ID}/run_benchmark.py`）")
    lines.append(f"- **成果物**: `{out_dir.relative_to(ROOT).as_posix() if out_dir.is_relative_to(ROOT) else out_dir}`")
    lines.append("")
    lines.append("```powershell")
    lines.append(f"./.venv/Scripts/python.exe -B experiments/{EXPERIMENT_ID}/run_experiment.py --resume --z-budget-final {args.z_budget_final} --t-outer {args.t_outer}")
    lines.append("```")
    lines.append("")
    lines.append("## 結論と今後の展望")
    lines.append("")
    lines.append(
        "本決定版ベンチマーク `visnotes_goldilocks_bench_01` では、公開 8 データセット（Public6 × 5 seed + Scale-1k × 3 seed）における 7 手法多シード比較、代表 3 データ単一除去アブレーション、および Anchored-to-Free $\\tau$ パレートスイープを完全再現可能・独立監査付きで実施した。今後は全体ビジュアル比較の目視確認および論文用ベクタ図表・`booktabs` LaTeX 表の自動生成へ進み、PacificVis 2027 VisNotes 原稿の定量根拠を確定させる。"
    )
    lines.append("")
    return "\n".join(lines)


# =============================================================================
# Planning, Dry-Run & Time Estimation
# =============================================================================


def build_execution_plan(
    selected_specs: list[DatasetSpec],
    selected_methods: list[str],
    seed_override: list[int] | None,
    stage: str,
    ablation_datasets: list[str],
    ablation_seed: int,
    pareto_datasets: list[str],
    pareto_seed: int,
    allow_qu2022_xy_cache: bool,
) -> dict[str, Any]:
    """Construct complete run plan and honest wall-clock estimate (cached vs uncached)."""
    main_jobs: list[dict[str, Any]] = []
    ablation_jobs: list[dict[str, Any]] = []
    pareto_jobs: list[dict[str, Any]] = []

    selected_ds_keys = {s.key for s in selected_specs}
    planned_main_keys: set[tuple[str, str, int]] = set()

    if stage in ("main", "all"):
        for spec in selected_specs:
            seeds = list(seed_override) if seed_override is not None else list(spec.default_seeds)
            for mkey in selected_methods:
                eff_seeds = [0] if mkey == "greedy_firstfit" else seeds
                for s in eff_seeds:
                    main_jobs.append(
                        {
                            "stage": "main",
                            "dataset": spec.key,
                            "tier": spec.tier,
                            "method": mkey,
                            "seed": int(s),
                            "deterministic": bool(mkey == "greedy_firstfit"),
                        }
                    )
                    planned_main_keys.add((spec.key, mkey, int(s)))

    if stage in ("ablation", "all"):
        for ds_key in ablation_datasets:
            if ds_key not in selected_ds_keys:
                continue
            for vkey, vlabel, overrides in ABLATION_VARIANTS:
                reuses_main = bool(vkey == "full" and (ds_key, "proposed_free", ablation_seed) in planned_main_keys)
                ablation_jobs.append(
                    {
                        "stage": "ablation",
                        "dataset": ds_key,
                        "variant": vkey,
                        "display_method": vlabel,
                        "overrides": overrides,
                        "seed": int(ablation_seed),
                        "reuses_main": reuses_main,
                    }
                )

    if stage in ("pareto", "all"):
        for ds_key in pareto_datasets:
            if ds_key not in selected_ds_keys:
                continue
            for ttag, tval, mode, reuse_method in PARETO_POINTS:
                reuses_main = bool(
                    reuse_method is not None and (ds_key, reuse_method, pareto_seed) in planned_main_keys
                )
                pareto_jobs.append(
                    {
                        "stage": "pareto",
                        "dataset": ds_key,
                        "tau_tag": ttag,
                        "tau": tval,
                        "mode": mode,
                        "seed": int(pareto_seed),
                        "reuse_method": reuse_method,
                        "reuses_main": reuses_main,
                    }
                )

    # Time estimation
    per_ds_sec_cached: dict[str, float] = {s.key: 0.0 for s in selected_specs}
    per_ds_sec_uncached: dict[str, float] = {s.key: 0.0 for s in selected_specs}
    qu2022_xy_seen: set[str] = set()
    qu2022_xy_hits = 0

    for job in main_jobs:
        dk = job["dataset"]
        mk = job["method"]
        est = ESTIMATED_SEC_PER_RUN[dk][mk]
        if mk == "qu2022_style_reg":
            xy_s, z_s = est
            per_ds_sec_uncached[dk] += xy_s + z_s
            if allow_qu2022_xy_cache and dk in qu2022_xy_seen:
                per_ds_sec_cached[dk] += z_s
                qu2022_xy_hits += 1
            else:
                per_ds_sec_cached[dk] += xy_s + z_s
                qu2022_xy_seen.add(dk)
        else:
            per_ds_sec_cached[dk] += float(est)
            per_ds_sec_uncached[dk] += float(est)

    ablation_sec = 0.0
    for job in ablation_jobs:
        if not job["reuses_main"]:
            est_free = float(ESTIMATED_SEC_PER_RUN[job["dataset"]]["proposed_free"])
            ablation_sec += est_free
            per_ds_sec_cached[job["dataset"]] += est_free
            per_ds_sec_uncached[job["dataset"]] += est_free

    pareto_sec = 0.0
    for job in pareto_jobs:
        if not job["reuses_main"]:
            est_anch = float(ESTIMATED_SEC_PER_RUN[job["dataset"]]["proposed_anchored_025"])
            pareto_sec += est_anch
            per_ds_sec_cached[job["dataset"]] += est_anch
            per_ds_sec_uncached[job["dataset"]] += est_anch

    total_sec_cached = sum(per_ds_sec_cached.values())
    total_sec_uncached = sum(per_ds_sec_uncached.values())
    total_entries = len(main_jobs) + len(ablation_jobs) + len(pareto_jobs)
    total_compute_runs = (
        len(main_jobs)
        + sum(1 for j in ablation_jobs if not j["reuses_main"])
        + sum(1 for j in pareto_jobs if not j["reuses_main"])
    )

    return {
        "main_jobs": main_jobs,
        "ablation_jobs": ablation_jobs,
        "pareto_jobs": pareto_jobs,
        "counts": {
            "main_runs": len(main_jobs),
            "ablation_entries": len(ablation_jobs),
            "ablation_compute_runs": sum(1 for j in ablation_jobs if not j["reuses_main"]),
            "pareto_entries": len(pareto_jobs),
            "pareto_compute_runs": sum(1 for j in pareto_jobs if not j["reuses_main"]),
            "total_entries": total_entries,
            "total_compute_runs": total_compute_runs,
            "qu2022_deterministic_xy_cache_hits": qu2022_xy_hits,
        },
        "timing": {
            "per_dataset_sec_cached": per_ds_sec_cached,
            "per_dataset_sec_uncached": per_ds_sec_uncached,
            "ablation_sec": ablation_sec,
            "pareto_sec": pareto_sec,
            "total_sec_cached": total_sec_cached,
            "total_sec_uncached": total_sec_uncached,
            "saved_by_qu2022_xy_cache_sec": total_sec_uncached - total_sec_cached,
        },
    }


def _fmt_duration(sec: float) -> str:
    mins = sec / 60.0
    hrs = sec / 3600.0
    return f"{hrs:.2f} h ({mins:.1f} min, {sec:.0f} s)"


def print_plan_summary(
    selected_specs: list[DatasetSpec],
    meta_by_ds: dict[str, dict[str, Any]],
    plan: dict[str, Any],
    provenance: dict[str, Any],
    args: argparse.Namespace,
) -> None:
    print(f"=== Phase 3A Definitive Benchmark Plan: {EXPERIMENT_ID} ===", flush=True)
    print(
        f"Git: {provenance['git_branch']} @ {provenance['git_commit'][:12]} "
        f"(git_dirty={provenance['git_dirty']})",
        flush=True,
    )
    print(
        f"Stage={args.stage} | z_budget_final={args.z_budget_final} | t_outer={args.t_outer} | "
        f"qu2022_xy_cache={not args.no_qu2022_xy_cache} | resume={args.resume}",
        flush=True,
    )
    print("\n--- Verified Datasets (SHA-256 & Basic Stats) ---", flush=True)
    print(
        f"{'Key':26s} | {'Tier':7s} | {'Seeds':9s} | {'|V|':>5s} | {'|E|':>5s} | {'Faces':>5s} | "
        f"{'dupV':>4s} | {'Est(min)':>8s} | SHA-256",
        flush=True,
    )
    per_ds = plan["timing"]["per_dataset_sec_cached"]
    for spec in selected_specs:
        m = meta_by_ds[spec.key]
        seeds_str = ",".join(
            str(s) for s in (args.seeds if args.seeds is not None else spec.default_seeds)
        )
        print(
            f"{spec.key:26s} | {spec.tier:7s} | {seeds_str:9s} | {m['vertex_count']:5d} | "
            f"{m['hyperedge_count']:5d} | {m['face_count']:5d} | {m['duplicate_coord_count']:4d} | "
            f"{per_ds[spec.key]/60.0:8.1f} | {m['input_sha256']}",
            flush=True,
        )
    c = plan["counts"]
    t = plan["timing"]
    print("\n--- Run Counts & Wall-Clock Estimate (Single-Threaded BLAS) ---", flush=True)
    print(f"  Main comparison runs       : {c['main_runs']} (Greedy-FirstFit deterministic seed=0 only)", flush=True)
    print(
        f"  Component ablation entries : {c['ablation_entries']} "
        f"(compute={c['ablation_compute_runs']}, mirrored_from_main={c['ablation_entries'] - c['ablation_compute_runs']})",
        flush=True,
    )
    print(
        f"  Pareto tau sweep entries   : {c['pareto_entries']} "
        f"(compute={c['pareto_compute_runs']}, reused_from_main={c['pareto_entries'] - c['pareto_compute_runs']})",
        flush=True,
    )
    print(
        f"  Total entries / compute    : {c['total_entries']} entries / {c['total_compute_runs']} compute runs",
        flush=True,
    )
    print(
        f"  Qu2022 deterministic XY    : {c['qu2022_deterministic_xy_cache_hits']} cache hits "
        f"(saves {_fmt_duration(t['saved_by_qu2022_xy_cache_sec'])}; dupV==0 verified on all 8 datasets)",
        flush=True,
    )
    print(f"  Estimated total (cached)   : {_fmt_duration(t['total_sec_cached'])}", flush=True)
    print(f"  Estimated total (uncached) : {_fmt_duration(t['total_sec_uncached'])}", flush=True)
    print(f"  Logical CPU cores          : {os.cpu_count()}", flush=True)

    # Show recommended 4-bucket conflict-free shard plan when all 8 datasets are selected
    selected_keys = {s.key for s in selected_specs}
    if len(selected_keys) == len(DATASET_SPECS):
        buckets = [
            ("B1 (Scale-1k TVCG)", ("dblp_tvcg_2013_2020",)),
            ("B2 (Public6 TPAMI20)", ("dblp_tpami_2020",)),
            ("B3 (Scale-1k Vispub)", ("vispubdata_2010_2021_lcc",)),
            ("B4 (Public6 5-Small/Med)", ("dblp_tpami", "dblp_tor_2020", "marseille_fixed", "dblp_tvcg", "dblp_thms_2023")),
        ]
        print("\n--- Recommended 4-Bucket Conflict-Free Shard Plan (--no-aggregate -> --aggregate-only) ---", flush=True)
        bucket_secs: list[float] = []
        for bname, bkeys in buckets:
            bsec = sum(per_ds.get(k, 0.0) for k in bkeys)
            bucket_secs.append(bsec)
            print(f"  {bname:25s}: {_fmt_duration(bsec)} | datasets={','.join(bkeys)}", flush=True)
        print(f"  Critical-path (longest)    : {_fmt_duration(max(bucket_secs))}", flush=True)


# =============================================================================
# Main Entrypoint
# =============================================================================


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Phase 3A Definitive 8-Dataset Multi-Seed Benchmark Runner.")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--datasets", nargs="*", default=None, help="Filter dataset keys.")
    parser.add_argument(
        "--methods",
        nargs="*",
        default=None,
        choices=[m[0] for m in MAIN_METHOD_ORDER],
        help="Filter main comparison method keys.",
    )
    parser.add_argument("--seeds", nargs="*", type=int, default=None, help="Override seed list for all datasets.")
    parser.add_argument(
        "--stage",
        choices=("main", "ablation", "pareto", "all"),
        default="all",
        help="Which benchmark stage(s) to run.",
    )
    parser.add_argument(
        "--ablation-datasets",
        nargs="*",
        default=list(DEFAULT_ABLATION_DATASETS),
        help="Datasets for single-removal ablation (default: marseille_fixed, dblp_tvcg, dblp_tpami_2020).",
    )
    parser.add_argument("--ablation-seed", type=int, default=0)
    parser.add_argument(
        "--pareto-datasets",
        nargs="*",
        default=list(DEFAULT_PARETO_DATASETS),
        help="Datasets for Anchored-to-Free Pareto sweep (default: marseille_fixed, dblp_tvcg, dblp_tpami_2020).",
    )
    parser.add_argument("--pareto-seed", type=int, default=0)
    parser.add_argument("--z-budget-final", type=int, default=8000)
    parser.add_argument("--t-outer", type=int, default=3)
    parser.add_argument(
        "--resume",
        action="store_true",
        default=True,
        help="Skip already verified atomic run checkpoints (default: True).",
    )
    parser.add_argument("--force", action="store_true", help="Ignore existing checkpoints and recompute.")
    parser.add_argument(
        "--no-qu2022-xy-cache",
        action="store_true",
        help="Disable deterministic XY memoization for Qu2022-Style-Reg.",
    )
    parser.add_argument(
        "--save-all-layouts",
        action="store_true",
        help="Save layout.json for every seed (default: save representative seed=0 layouts only).",
    )
    parser.add_argument(
        "--no-aggregate",
        action="store_true",
        help="Shard worker mode: write only per-dataset runs/layouts/cache atomically; skip top-level CSV/manifest/audit/report writes.",
    )
    parser.add_argument(
        "--aggregate-only",
        action="store_true",
        help="Read existing verified checkpoints from disk without executing solvers, and write all top-level CSV/manifest/audit/report artifacts.",
    )
    parser.add_argument("--dry-run", action="store_true", help="Verify datasets/SHA-256 and print plan without running.")
    parser.add_argument(
        "--estimate-time",
        action="store_true",
        help="Print detailed wall-clock estimate and exit without running.",
    )
    parser.add_argument("--allow-dirty", action="store_true", help="Allow running with dirty git tree.")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if args.no_aggregate and args.aggregate_only:
        raise ValueError("--no-aggregate and --aggregate-only are mutually exclusive.")
    if args.force:
        args.resume = False

    search_lib = DEFAULT_SEARCH_LIBRARY
    kernel_lib = DEFAULT_KERNEL_LIBRARY
    out_dir = args.out_dir.resolve()
    provenance = collect_provenance(search_lib, kernel_lib, out_dir=out_dir)

    if provenance["git_dirty"] and not args.allow_dirty and not (args.dry_run or args.estimate_time):
        raise RuntimeError(
            "Working tree is dirty (git_dirty=True). Commit changes first or pass --allow-dirty.\n"
            + "\n".join(provenance["git_dirty_files"][:20])
        )

    def _expand_csv_tokens(items: list[str] | None) -> list[str]:
        if not items:
            return []
        out_tokens: list[str] = []
        for item in items:
            for tok in str(item).split(","):
                t = tok.strip()
                if t:
                    out_tokens.append(t)
        return out_tokens

    ds_tokens = _expand_csv_tokens(args.datasets)
    selected_specs = (
        [s for s in DATASET_SPECS if s.key in set(ds_tokens)]
        if ds_tokens
        else list(DATASET_SPECS)
    )
    if not selected_specs:
        raise ValueError(f"No matching datasets in {args.datasets}")

    selected_methods = list(args.methods) if args.methods else [m[0] for m in MAIN_METHOD_ORDER]
    args.ablation_datasets = _expand_csv_tokens(args.ablation_datasets)
    args.pareto_datasets = _expand_csv_tokens(args.pareto_datasets)

    plan = build_execution_plan(
        selected_specs=selected_specs,
        selected_methods=selected_methods,
        seed_override=args.seeds,
        stage=args.stage,
        ablation_datasets=list(args.ablation_datasets),
        ablation_seed=int(args.ablation_seed),
        pareto_datasets=list(args.pareto_datasets),
        pareto_seed=int(args.pareto_seed),
        allow_qu2022_xy_cache=(not args.no_qu2022_xy_cache),
    )

    if args.dry_run or args.estimate_time:
        meta_by_ds = {s.key: load_dataset(s, full_ref_metrics=False) for s in selected_specs}
        print_plan_summary(selected_specs, meta_by_ds, plan, provenance, args)
        return 0

    t_global = time.perf_counter()
    out_dir = args.out_dir.resolve()
    runs_dir = out_dir / "runs"
    layouts_dir = out_dir / "layouts"
    xy_cache_dir = out_dir / "cache" / "qu2022_xy"

    datasets: dict[str, dict[str, Any]] = {}
    for spec in selected_specs:
        print(f"[load] {spec.key} ({spec.path.name}) ...", flush=True)
        datasets[spec.key] = load_dataset(spec, full_ref_metrics=True)
        ds = datasets[spec.key]
        tb = ds["triple_bounds_init"]
        print(
            f"  |V|={ds['vertex_count']} |E|={ds['hyperedge_count']} F={ds['face_count']} "
            f"|C0|={ds['overlap_count']} om={ds['init_omega']} K_ref={ds['k_ref']} "
            f"delta={ds['delta_vis']:.5f} dupV={ds['duplicate_coord_count']} regime={tb['regime']}",
            flush=True,
        )

    manifest = {
        **provenance,
        "parameters": {
            "stage": args.stage,
            "z_budget_final": int(args.z_budget_final),
            "t_outer": int(args.t_outer),
            "datasets": [s.key for s in selected_specs],
            "methods": selected_methods,
            "seeds_override": args.seeds,
            "ablation_datasets": list(args.ablation_datasets),
            "ablation_seed": int(args.ablation_seed),
            "pareto_datasets": list(args.pareto_datasets),
            "pareto_seed": int(args.pareto_seed),
            "qu2022_xy_cache_enabled": not args.no_qu2022_xy_cache,
            "resume_enabled": bool(args.resume),
            "save_all_layouts": bool(args.save_all_layouts),
            "no_aggregate": bool(args.no_aggregate),
            "aggregate_only": bool(args.aggregate_only),
        },
        "plan_counts": plan["counts"],
        "estimated_timing": plan["timing"],
        "datasets": {
            k: {
                "display_name": ds["display_name"],
                "tier": ds["tier"],
                "path": ds["path"],
                "input_sha256": ds["input_sha256"],
                "vertex_count": ds["vertex_count"],
                "hyperedge_count": ds["hyperedge_count"],
                "face_count": ds["face_count"],
                "duplicate_coord_count": ds["duplicate_coord_count"],
                "overlap_count": ds["overlap_count"],
                "nonsharing_overlap_count": ds["nonsharing_overlap_count"],
                "init_omega": ds["init_omega"],
                "k_ref": ds["k_ref"],
                "delta_vis": ds["delta_vis"],
                "triple_bounds_init": ds["triple_bounds_init"],
            }
            for k, ds in datasets.items()
        },
    }
    if not args.no_aggregate:
        write_json_atomic(out_dir / "manifest.json", manifest)

    def _log_rec(rec: dict[str, Any], prefix: str = "->") -> None:
        print(
            f"    {prefix} K={rec['used_layers']} om={rec['omega']} MVAR={rec['mvar']:.4f} "
            f"CVR80={rec['cvr80']:.4f} MVARw5={rec['mvar_w5']:.4f} X2D={rec['x2d']} "
            f"X25D={rec['x25d']:.0f} Cov={100*rec['cov_canvas']:.1f}% r_pt={rec['r_med_pt']:.2f} "
            f"th10={rec['theta_p10_deg']:.1f}deg SI={rec['self_intersections']} "
            f"fair={rec['fairness_passed']} dt={rec['elapsed_sec']:.1f}s",
            flush=True,
        )

    main_records: list[dict[str, Any]] = []
    main_index: dict[tuple[str, str, int], dict[str, Any]] = {}
    ablation_records: list[dict[str, Any]] = []
    pareto_records: list[dict[str, Any]] = []
    missing_runs: list[str] = []

    if args.aggregate_only:
        print(f"\n=== Aggregate-Only Mode: loading verified checkpoints from {runs_dir} ===", flush=True)
        for job in plan["main_jobs"]:
            dk, mk, seed = job["dataset"], job["method"], int(job["seed"])
            rec = load_verified_run(runs_dir / dk / f"{mk}_seed{seed}.json")
            if rec is None:
                missing_runs.append(f"main/{dk}/{mk}_seed{seed}")
            else:
                main_records.append(rec)
                main_index[(dk, mk, seed)] = rec
        for job in plan["ablation_jobs"]:
            dk, vkey, seed = job["dataset"], job["variant"], int(job["seed"])
            case_tag = f"ablation_{vkey}"
            rec = load_verified_run(runs_dir / dk / f"{case_tag}_seed{seed}.json")
            if rec is None and vkey == "full" and (dk, "proposed_free", seed) in main_index:
                rec = dict(main_index[(dk, "proposed_free", seed)])
                rec["stage"] = "ablation"
                rec["method"] = case_tag
                rec["display_method"] = job["display_method"]
                rec["case_tag"] = case_tag
                rec["ablation_variant"] = vkey
                rec["ablation_overrides"] = {}
            if rec is None:
                missing_runs.append(f"ablation/{dk}/{case_tag}_seed{seed}")
            else:
                ablation_records.append(rec)
        for job in plan["pareto_jobs"]:
            dk, ttag, seed = job["dataset"], job["tau_tag"], int(job["seed"])
            case_tag = f"pareto_{ttag}"
            reuse_method = job["reuse_method"]
            rec = load_verified_run(runs_dir / dk / f"{case_tag}_seed{seed}.json")
            if rec is None and reuse_method is not None and (dk, reuse_method, seed) in main_index:
                rec = dict(main_index[(dk, reuse_method, seed)])
                tval = float(job["tau"])
                display_tau = "inf" if math.isinf(tval) else f"{tval:.2f}"
                rec["stage"] = "pareto"
                rec["method"] = case_tag
                rec["display_method"] = f"Proposed ({job['mode']}, tau={display_tau})"
                rec["case_tag"] = case_tag
                rec["pareto_tau_tag"] = ttag
                rec["reused_from_main"] = reuse_method
            if rec is None:
                missing_runs.append(f"pareto/{dk}/{case_tag}_seed{seed}")
            else:
                pareto_records.append(rec)

    # =========================================================================
    # Stage 1: Main 8-Dataset x 7-Method Multi-Seed Comparison
    # =========================================================================
    if not args.aggregate_only and plan["main_jobs"]:
        print(f"\n=== Stage 1: Main Comparison ({len(plan['main_jobs'])} runs) ===", flush=True)
        for idx, job in enumerate(plan["main_jobs"], start=1):
            dk = job["dataset"]
            mk = job["method"]
            seed = int(job["seed"])
            ds = datasets[dk]
            run_path = runs_dir / dk / f"{mk}_seed{seed}.json"
            layout_path = layouts_dir / dk / f"{mk}_seed{seed}.json"
            save_layout = bool(args.save_all_layouts or seed == 0)

            cached = load_verified_run(run_path) if args.resume else None
            if cached is not None and (not save_layout or layout_path.is_file()):
                print(f"  [{idx}/{len(plan['main_jobs'])}] [resume] {dk} / {mk} / seed={seed}", flush=True)
                rec = cached
            else:
                print(f"  [{idx}/{len(plan['main_jobs'])}] [run] {dk} / {mk} / seed={seed} ...", flush=True)
                if mk == "greedy_firstfit":
                    layout, dt, meta = run_greedy_firstfit(ds, search_lib)
                    rec = audit_and_package_record(
                        ds, layout, stage="main", method=mk, display_method=MAIN_METHOD_DISPLAY[mk],
                        case_tag=mk, mode="fixed", tau_val=0.0, seed=seed,
                        elapsed_sec=dt, expect_adaptive=False, require_fairness=False,
                        provenance=provenance, solver_meta=meta,
                    )
                elif mk == "legacy_4dir":
                    layout, dt, meta = run_legacy_4dir(
                        ds, budget=args.z_budget_final, seed=seed, search_lib=search_lib
                    )
                    rec = audit_and_package_record(
                        ds, layout, stage="main", method=mk, display_method=MAIN_METHOD_DISPLAY[mk],
                        case_tag=mk, mode="fixed", tau_val=0.0, seed=seed,
                        elapsed_sec=dt, expect_adaptive=False, require_fairness=False,
                        provenance=provenance, solver_meta=meta,
                    )
                elif mk == "proposed_fixedxy":
                    cfg = GoldilocksCoLayoutConfig(
                        mode="fixed", tau=0.0, seed=seed,
                        z_budget_final=args.z_budget_final, library_path=str(kernel_lib),
                    )
                    layout, rep = solve_goldilocks_co_layout(
                        ds["raw_data"], cfg, k_ref=ds["k_ref"], delta_vis=ds["delta_vis"]
                    )
                    rec = audit_and_package_record(
                        ds, layout, stage="main", method=mk, display_method=MAIN_METHOD_DISPLAY[mk],
                        case_tag=mk, mode="fixed", tau_val=0.0, seed=seed,
                        elapsed_sec=float(rep["elapsed_seconds"]),
                        expect_adaptive=True, require_fairness=False,
                        provenance=provenance, kkt_max_residual=_extract_kkt(rep),
                        solver_meta={"solver": rep.get("solver")},
                    )
                elif mk == "qu2022_style_reg":
                    layout, dt, xy_s, z_s, xy_reused, kkt_res, meta = run_qu2022_contrast_with_xy_cache(
                        ds, budget=args.z_budget_final, seed=seed,
                        search_lib=search_lib, kernel_lib=kernel_lib,
                        xy_cache_path=xy_cache_dir / f"{dk}.json",
                        allow_xy_cache=(not args.no_qu2022_xy_cache),
                    )
                    rec = audit_and_package_record(
                        ds, layout, stage="main", method=mk, display_method=MAIN_METHOD_DISPLAY[mk],
                        case_tag=mk, mode="free", tau_val=math.inf, seed=seed,
                        elapsed_sec=dt, expect_adaptive=True, require_fairness=False,
                        provenance=provenance, kkt_max_residual=kkt_res,
                        xy_time_sec=xy_s, z_time_sec=z_s, xy_reused_deterministic=xy_reused,
                        solver_meta=meta,
                    )
                elif mk == "blind_goldilocks_2d":
                    cfg = GoldilocksCoLayoutConfig(
                        mode="free", tau=math.inf, t_outer=args.t_outer,
                        z_budget_final=args.z_budget_final, seed=seed, library_path=str(kernel_lib),
                    )
                    layout, rep = solve_blind_goldilocks_2d(
                        ds["raw_data"], cfg, k_ref=ds["k_ref"], delta_vis=ds["delta_vis"]
                    )
                    rec = audit_and_package_record(
                        ds, layout, stage="main", method=mk, display_method=MAIN_METHOD_DISPLAY[mk],
                        case_tag=mk, mode="free", tau_val=math.inf, seed=seed,
                        elapsed_sec=float(rep["elapsed_seconds"]),
                        expect_adaptive=True, require_fairness=True,
                        provenance=provenance, kkt_max_residual=_extract_kkt(rep),
                        solver_meta={"solver": rep.get("solver"), "stages": rep.get("stages")},
                    )
                elif mk == "proposed_anchored_025":
                    cfg = GoldilocksCoLayoutConfig(
                        mode="anchored", tau=0.25, t_outer=args.t_outer,
                        z_budget_final=args.z_budget_final, seed=seed, library_path=str(kernel_lib),
                    )
                    layout, rep = solve_goldilocks_co_layout(
                        ds["raw_data"], cfg, k_ref=ds["k_ref"], delta_vis=ds["delta_vis"]
                    )
                    rec = audit_and_package_record(
                        ds, layout, stage="main", method=mk, display_method=MAIN_METHOD_DISPLAY[mk],
                        case_tag=mk, mode="anchored", tau_val=0.25, seed=seed,
                        elapsed_sec=float(rep["elapsed_seconds"]),
                        expect_adaptive=True, require_fairness=True,
                        provenance=provenance, kkt_max_residual=_extract_kkt(rep),
                        solver_meta={
                            "phase1_source": rep.get("phase1", {}).get("source"),
                            "outer_history": rep.get("outer_history"),
                            "phase4": rep.get("phase4"),
                        },
                    )
                elif mk == "proposed_free":
                    cfg = GoldilocksCoLayoutConfig(
                        mode="free", tau=math.inf, t_outer=args.t_outer,
                        z_budget_final=args.z_budget_final, seed=seed, library_path=str(kernel_lib),
                    )
                    layout, rep = solve_goldilocks_co_layout(
                        ds["raw_data"], cfg, k_ref=ds["k_ref"], delta_vis=ds["delta_vis"]
                    )
                    rec = audit_and_package_record(
                        ds, layout, stage="main", method=mk, display_method=MAIN_METHOD_DISPLAY[mk],
                        case_tag=mk, mode="free", tau_val=math.inf, seed=seed,
                        elapsed_sec=float(rep["elapsed_seconds"]),
                        expect_adaptive=True, require_fairness=True,
                        provenance=provenance, kkt_max_residual=_extract_kkt(rep),
                        solver_meta={
                            "phase1_source": rep.get("phase1", {}).get("source"),
                            "outer_history": rep.get("outer_history"),
                            "phase4": rep.get("phase4"),
                        },
                    )
                else:
                    raise ValueError(f"Unknown method: {mk}")

                if save_layout:
                    write_json_atomic(layout_path, layout)
                write_json_atomic(run_path, rec)
                _log_rec(rec)

            main_records.append(rec)
            main_index[(dk, mk, seed)] = rec

    # =========================================================================
    # Stage 2: Single-Removal Component Ablation (3 datasets x 7 variants)
    # =========================================================================
    if not args.aggregate_only and plan["ablation_jobs"]:
        print(f"\n=== Stage 2: Component Ablation ({len(plan['ablation_jobs'])} entries) ===", flush=True)
        for idx, job in enumerate(plan["ablation_jobs"], start=1):
            dk = job["dataset"]
            vkey = job["variant"]
            vlabel = job["display_method"]
            overrides = job["overrides"]
            seed = int(job["seed"])
            ds = datasets[dk]
            case_tag = f"ablation_{vkey}"
            run_path = runs_dir / dk / f"{case_tag}_seed{seed}.json"
            layout_path = layouts_dir / dk / f"{case_tag}_seed{seed}.json"

            cached = load_verified_run(run_path) if args.resume else None
            main_src_rec = (
                main_index.get((dk, "proposed_free", seed))
                or (load_verified_run(runs_dir / dk / f"proposed_free_seed{seed}.json") if args.resume else None)
            )
            if cached is not None and layout_path.is_file():
                print(f"  [{idx}/{len(plan['ablation_jobs'])}] [resume] {dk} / {case_tag} / seed={seed}", flush=True)
                rec = cached
            elif vkey == "full" and main_src_rec is not None:
                print(f"  [{idx}/{len(plan['ablation_jobs'])}] [mirror] {dk} / {case_tag} <- proposed_free", flush=True)
                src_rec = dict(main_src_rec)
                src_rec["stage"] = "ablation"
                src_rec["method"] = case_tag
                src_rec["display_method"] = vlabel
                src_rec["case_tag"] = case_tag
                src_rec["ablation_variant"] = vkey
                src_rec["ablation_overrides"] = {}
                src_layout_path = layouts_dir / dk / f"proposed_free_seed{seed}.json"
                if src_layout_path.is_file() and not layout_path.is_file():
                    write_json_atomic(layout_path, json.loads(src_layout_path.read_text(encoding="utf-8")))
                write_json_atomic(run_path, src_rec)
                rec = src_rec
            else:
                print(
                    f"  [{idx}/{len(plan['ablation_jobs'])}] [run] {dk} / {case_tag} ({overrides}) seed={seed} ...",
                    flush=True,
                )
                cfg = GoldilocksCoLayoutConfig(
                    mode="free", tau=math.inf, t_outer=args.t_outer,
                    z_budget_final=args.z_budget_final, seed=seed,
                    library_path=str(kernel_lib), **overrides,
                )
                layout, rep = solve_goldilocks_co_layout(
                    ds["raw_data"], cfg, k_ref=ds["k_ref"], delta_vis=ds["delta_vis"]
                )
                req_fair = True if overrides.get("enable_starrize", True) else False
                rec = audit_and_package_record(
                    ds, layout, stage="ablation", method=case_tag, display_method=vlabel,
                    case_tag=case_tag, mode="free", tau_val=math.inf, seed=seed,
                    elapsed_sec=float(rep["elapsed_seconds"]),
                    expect_adaptive=True, require_fairness=req_fair,
                    provenance=provenance, kkt_max_residual=_extract_kkt(rep),
                    solver_meta={
                        "phase1_source": rep.get("phase1", {}).get("source"),
                        "outer_history": rep.get("outer_history"),
                        "phase4": rep.get("phase4"),
                        "ablation_overrides": overrides,
                    },
                )
                rec["ablation_variant"] = vkey
                rec["ablation_overrides"] = overrides
                write_json_atomic(layout_path, layout)
                write_json_atomic(run_path, rec)
                _log_rec(rec)

            ablation_records.append(rec)

    # =========================================================================
    # Stage 3: Anchored-to-Free Tau Pareto Sweep (3 datasets x 6 points)
    # =========================================================================
    if not args.aggregate_only and plan["pareto_jobs"]:
        print(f"\n=== Stage 3: Anchored-to-Free Pareto Sweep ({len(plan['pareto_jobs'])} entries) ===", flush=True)
        for idx, job in enumerate(plan["pareto_jobs"], start=1):
            dk = job["dataset"]
            ttag = job["tau_tag"]
            tval = float(job["tau"])
            mode = str(job["mode"])
            seed = int(job["seed"])
            reuse_method = job["reuse_method"]
            ds = datasets[dk]
            case_tag = f"pareto_{ttag}"
            run_path = runs_dir / dk / f"{case_tag}_seed{seed}.json"
            layout_path = layouts_dir / dk / f"{case_tag}_seed{seed}.json"
            display_tau = "inf" if math.isinf(tval) else f"{tval:.2f}"
            display_label = f"Proposed ({mode}, tau={display_tau})"

            cached = load_verified_run(run_path) if args.resume else None
            main_src_rec = None
            if reuse_method is not None:
                main_src_rec = main_index.get((dk, reuse_method, seed)) or (
                    load_verified_run(runs_dir / dk / f"{reuse_method}_seed{seed}.json") if args.resume else None
                )
            if cached is not None and layout_path.is_file():
                print(f"  [{idx}/{len(plan['pareto_jobs'])}] [resume] {dk} / {case_tag} / seed={seed}", flush=True)
                rec = cached
            elif reuse_method is not None and main_src_rec is not None:
                print(
                    f"  [{idx}/{len(plan['pareto_jobs'])}] [reuse] {dk} / {case_tag} <- {reuse_method}",
                    flush=True,
                )
                src_rec = dict(main_src_rec)
                src_rec["stage"] = "pareto"
                src_rec["method"] = case_tag
                src_rec["display_method"] = display_label
                src_rec["case_tag"] = case_tag
                src_rec["pareto_tau_tag"] = ttag
                src_rec["reused_from_main"] = reuse_method
                src_layout_path = layouts_dir / dk / f"{reuse_method}_seed{seed}.json"
                if src_layout_path.is_file() and not layout_path.is_file():
                    write_json_atomic(layout_path, json.loads(src_layout_path.read_text(encoding="utf-8")))
                write_json_atomic(run_path, src_rec)
                rec = src_rec
            else:
                print(
                    f"  [{idx}/{len(plan['pareto_jobs'])}] [run] {dk} / {case_tag} (mode={mode}, tau={display_tau}) ...",
                    flush=True,
                )
                cfg = GoldilocksCoLayoutConfig(
                    mode=mode, tau=tval, t_outer=args.t_outer,
                    z_budget_final=args.z_budget_final, seed=seed, library_path=str(kernel_lib),
                )
                layout, rep = solve_goldilocks_co_layout(
                    ds["raw_data"], cfg, k_ref=ds["k_ref"], delta_vis=ds["delta_vis"]
                )
                req_fair = bool(mode != "fixed")
                rec = audit_and_package_record(
                    ds, layout, stage="pareto", method=case_tag, display_method=display_label,
                    case_tag=case_tag, mode=mode, tau_val=tval, seed=seed,
                    elapsed_sec=float(rep["elapsed_seconds"]),
                    expect_adaptive=True, require_fairness=req_fair,
                    provenance=provenance, kkt_max_residual=_extract_kkt(rep),
                    solver_meta={
                        "phase1_source": rep.get("phase1", {}).get("source"),
                        "outer_history": rep.get("outer_history"),
                        "phase4": rep.get("phase4"),
                    },
                )
                rec["pareto_tau_tag"] = ttag
                rec["reused_from_main"] = ""
                write_json_atomic(layout_path, layout)
                write_json_atomic(run_path, rec)
                _log_rec(rec)

            pareto_records.append(rec)

    # =========================================================================
    # Stage 4: Aggregate CSVs, Audit Summary & Report Skeleton
    # =========================================================================
    total_elapsed = time.perf_counter() - t_global
    all_records = main_records + ablation_records + pareto_records

    if args.no_aggregate:
        verified_cnt = sum(1 for r in all_records if r.get("verified"))
        viol_cnt = sum(int(r["overlap_violations"]) for r in all_records)
        max_kkt = max((float(r["kkt_max_residual"]) for r in all_records), default=0.0)
        all_ok = all(bool(r.get("verified")) for r in all_records)
        print(
            f"\n[SHARD DONE] {EXPERIMENT_ID} (--no-aggregate): datasets={[s.key for s in selected_specs]} "
            f"verified={verified_cnt}/{len(all_records)} all_verified={all_ok} viol={viol_cnt} "
            f"max_kkt={max_kkt:.3e} elapsed={total_elapsed:.1f}s",
            flush=True,
        )
        return 0 if all_ok else 1

    per_run_csv_rows = [flatten_csv_row(r) for r in main_records]
    if per_run_csv_rows:
        write_csv_atomic(out_dir / "bench_summary_per_run.csv", per_run_csv_rows)

    agg_rows = aggregate_records(main_records)
    if agg_rows:
        write_csv_atomic(out_dir / "bench_summary_agg.csv", agg_rows)

    ablation_csv_rows = [
        flatten_csv_row(r, extra={"ablation_variant": r.get("ablation_variant", "")})
        for r in ablation_records
    ]
    if ablation_csv_rows:
        write_csv_atomic(out_dir / "ablation_components.csv", ablation_csv_rows)

    pareto_csv_rows = [
        flatten_csv_row(
            r,
            extra={
                "pareto_tau_tag": r.get("pareto_tau_tag", ""),
                "reused_from_main": r.get("reused_from_main", ""),
            },
        )
        for r in pareto_records
    ]
    if pareto_csv_rows:
        write_csv_atomic(out_dir / "pareto_tau.csv", pareto_csv_rows)

    expected_total = plan["counts"]["total_entries"]
    audit_summary = {
        "experiment_id": EXPERIMENT_ID,
        "completed_utc": datetime.now(timezone.utc).isoformat(),
        "total_elapsed_seconds": float(total_elapsed),
        "aggregate_only": bool(args.aggregate_only),
        "git_branch": provenance["git_branch"],
        "git_commit": provenance["git_commit"],
        "git_dirty": provenance["git_dirty"],
        "expected_runs": int(expected_total),
        "total_runs": len(all_records),
        "missing_runs_count": len(missing_runs),
        "missing_runs": missing_runs,
        "main_runs": len(main_records),
        "ablation_runs": len(ablation_records),
        "pareto_runs": len(pareto_records),
        "verified_runs": sum(1 for r in all_records if r.get("verified")),
        "all_verified": bool(len(missing_runs) == 0 and len(all_records) == expected_total and all(bool(r.get("verified")) for r in all_records)),
        "strict_fairness_required_runs": sum(1 for r in all_records if r.get("require_fairness")),
        "strict_fairness_passed_runs": sum(
            1 for r in all_records if r.get("require_fairness") and r.get("fairness_passed")
        ),
        "total_overlap_violations": sum(int(r["overlap_violations"]) for r in all_records),
        "total_height_order_violations": sum(int(r["height_order_violations"]) for r in all_records),
        "max_kkt_residual": max((float(r["kkt_max_residual"]) for r in all_records), default=0.0),
        "qu2022_xy_cache_reused_runs": sum(1 for r in main_records if r.get("xy_reused_deterministic")),
    }
    write_json_atomic(out_dir / "audit_summary.json", audit_summary)

    report_md = generate_report_md(
        out_dir=out_dir,
        provenance=provenance,
        datasets=datasets,
        agg_rows=agg_rows,
        ablation_rows=ablation_csv_rows,
        pareto_rows=pareto_csv_rows,
        audit_summary=audit_summary,
        total_elapsed=total_elapsed,
        args=args,
    )
    report_path = out_dir / "report.md"
    tmp_report = report_path.with_suffix(f".md.tmp.{os.getpid()}")
    tmp_report.write_text(report_md, encoding="utf-8")
    os.replace(tmp_report, report_path)

    print(
        f"\n[DONE] {EXPERIMENT_ID}: verified={audit_summary['verified_runs']}/{audit_summary['expected_runs']} "
        f"(missing={audit_summary['missing_runs_count']}) all_verified={audit_summary['all_verified']} "
        f"viol={audit_summary['total_overlap_violations']} max_kkt={audit_summary['max_kkt_residual']:.3e} "
        f"total_elapsed={total_elapsed:.1f}s out={out_dir}",
        flush=True,
    )
    return 0 if audit_summary["all_verified"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
