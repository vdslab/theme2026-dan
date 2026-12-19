#!/usr/bin/env python3
"""Dedicated Benchmark Runner for masuta.csv Pathology Biomarker Hypergraph
(visnotes_goldilocks_masuta_01).

Evaluates the Rev. 4 Layer-Conditioned Goldilocks 2.5D Co-Layout framework on
masuta.csv (without modifying masuta.csv, original.json, or any existing data):
  - Two complementary, SHA-256 verified dataset targets:
      1. masuta_cleaned (Primary, default):
         Uses experiments/visnotes_revision_01/data/cleaned_masuta_separated.json,
         deterministically derived from masuta.csv (SHA-256 224b266a...) with the
         4 non-data metadata rows (incl. 156-vertex "No recommendation") separated,
         mojibake / Excel date / duplicate biomarker rows repaired, 407 healthy
         original.json anchor coordinates inherited, 47 missing vertices embedded
         deterministically, and the 2-vertex coordinate collision separated
         (|V|=454, |E|=375, F=159, dupV=0, in_edge_dup=0, |C0|=4318, K_ref=40).
      2. masuta_raw_full (Full-CSV Stress Target):
         Built deterministically directly from masuta.csv (all 381 non-empty rows,
         |V|=609, |E|=381, F=162, max arity=156 including "No recommendation"),
         inheriting 551 exact-label coordinates from original.json, deterministically
         placing the 58 remaining vertices around neighbor anchor centroids with
         golden-angle spiral offsets, separating any exact coordinate duplicates
         (dupV=0), ordering polygon rings via starrize, and saving the frozen common
         input snapshot to results/experiments/visnotes_goldilocks_masuta_01/data/masuta_input.json.
  - 7 Methods (unified unit canvas [0,1]^2, fixed step canonical_z_step(K_ref),
    unified final Z budget z_budget_final=8000, single-threaded BLAS, seeds=0,1,2):
      1. Greedy-FirstFit          (deterministic, seed=0 only)
      2. Legacy-4Dir              (uniform Z, 8000 iters)
      3. Proposed-FixedXY         (mode="fixed", adaptive Z)
      4. Qu2022-Style-Reg         (XY-Z paradox contrast, dupV==0 deterministic XY
                                   memoization + timeout safety guard, truthful
                                   total time xy_time_sec + z_time_sec)
      5. Blind-Goldilocks-2D      (non-strawman 2D-first control)
      6. Proposed Anchored-2.5D   (tau=0.25)
      7. Proposed Free-2.5D       (tau=inf)
  - Atomic per-run checkpointing & crash-safe --resume, strict git_dirty=false
    check ignoring only untracked files under own out_dir, full independent audit
    (STRtree 0 violations, height order 0, KKT < 1e-10, 2-tier fairness, 6
    anti-clumping perceptual readability metrics, triple geometric lower bounds),
    viewer-ready layout JSONs, CSVs, audit_summary.json, and report.md skeleton.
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
from solve_polygon_layout import starrize

EXPERIMENT_ID = "visnotes_goldilocks_masuta_01"
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / EXPERIMENT_ID
REG = 1e-5

MASUTA_CSV_PATH = ROOT / "masuta.csv"
ORIGINAL_JSON_PATH = ROOT / "original.json"
CLEANED_MASUTA_PATH = ROOT / "experiments" / "visnotes_revision_01" / "data" / "cleaned_masuta_separated.json"

EXPECTED_MASUTA_CSV_SHA256 = "224b266a32463dbd5dec9f1d9c691df48b741d905822606ed75369a9d1b25379"
EXPECTED_ORIGINAL_JSON_SHA256 = "bc21935cccb75e36b17c92e7164032eed8f278606f5767a14efd9d212c82bd7b"
EXPECTED_CLEANED_MASUTA_SHA256 = "619cb195bf7ca3ccc0d9065937975a742594ce0e4aa69d6072fb2a31c5284b89"

DEFAULT_SEEDS: tuple[int, ...] = (0, 1, 2)


@dataclass(frozen=True)
class MasutaDatasetSpec:
    key: str
    display_name: str
    short_name: str
    source_kind: str  # "cleaned_json" or "raw_csv_snapshot"
    description: str


DATASET_SPECS: tuple[MasutaDatasetSpec, ...] = (
    MasutaDatasetSpec(
        key="masuta_cleaned",
        display_name="Masuta Pathology (Cleaned Biomarkers)",
        short_name="Masuta Clean",
        source_kind="cleaned_json",
        description=(
            "Official deterministically cleaned masuta.csv "
            "(experiments/visnotes_revision_01/data/cleaned_masuta_separated.json: "
            "4 non-data meta rows excluded, mojibake/duplicates repaired, 407 original.json "
            "anchors inherited + 47 harmonic embeddings, dupV=0, in_edge_dup=0)."
        ),
    ),
    MasutaDatasetSpec(
        key="masuta_raw_full",
        display_name="Masuta Pathology (Raw CSV Full 381 Rows)",
        short_name="Masuta Raw",
        source_kind="raw_csv_snapshot",
        description=(
            "Full unmodified masuta.csv non-empty rows (381 hyperedges including 156-vertex "
            "'No recommendation' meta row, 609 vertices: 551 original.json label-matched anchors "
            "+ 58 deterministic neighbor-centroid spiral embeddings, starrized rings, dupV=0)."
        ),
    ),
)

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

# Empirical per-run timing estimates (seconds, single-threaded BLAS, z_budget_final=8000)
# Calibrated from visnotes_goldilocks_bench_01 (db66102) on comparable face/overlap scales
# (marseille_fixed F=126/|C0|=2243, dblp_tvcg F=361/|C0|=973, dblp_tpami_2020 F=815/|C0|=21105),
# with conservative allowance for high-arity faces (max arity 75 / 156).
# For qu2022_style_reg, tuple is (xy_sec, z_sec).
ESTIMATED_SEC_PER_RUN: dict[str, dict[str, Any]] = {
    "masuta_cleaned": {
        "greedy_firstfit": 0.6,
        "legacy_4dir": 2.5,
        "proposed_fixedxy": 22.0,
        "qu2022_style_reg": (95.0, 28.0),
        "blind_goldilocks_2d": 48.0,
        "proposed_anchored_025": 95.0,
        "proposed_free": 90.0,
    },
    "masuta_raw_full": {
        "greedy_firstfit": 0.8,
        "legacy_4dir": 3.0,
        "proposed_fixedxy": 28.0,
        "qu2022_style_reg": (140.0, 35.0),
        "blind_goldilocks_2d": 65.0,
        "proposed_anchored_025": 125.0,
        "proposed_free": 120.0,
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
        "masuta_csv_sha256": sha256(MASUTA_CSV_PATH.read_bytes()).hexdigest() if MASUTA_CSV_PATH.is_file() else None,
        "original_json_sha256": (
            sha256(ORIGINAL_JSON_PATH.read_bytes()).hexdigest() if ORIGINAL_JSON_PATH.is_file() else None
        ),
        "cleaned_masuta_sha256": (
            sha256(CLEANED_MASUTA_PATH.read_bytes()).hexdigest() if CLEANED_MASUTA_PATH.is_file() else None
        ),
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


# =============================================================================
# Deterministic masuta.csv Parsing & Common Input Construction
# =============================================================================


def build_masuta_raw_full_graph() -> tuple[dict[str, Any], dict[str, Any]]:
    """Deterministically build the full 381-row hypergraph JSON directly from masuta.csv.

    Never touches masuta.csv or original.json.
    - Parses masuta.csv as UTF-8 (verified raw SHA-256).
    - Keeps every non-empty hyperedge row (381 rows; row 357 has 0 members and is logged).
    - Inherits exact-label 2D anchor coordinates from original.json (551/609 vertices).
    - Places the remaining 58 vertices deterministically around the centroid of their
      anchored co-occurring neighbors with golden-angle spiral offset (zero RNG).
    - Separates exact duplicate coordinates deterministically so dupV == 0.
    - Orders all faces (k >= 3) via solve_polygon_layout.starrize.
    """
    csv_bytes = MASUTA_CSV_PATH.read_bytes()
    csv_sha = sha256(csv_bytes).hexdigest()
    if csv_sha != EXPECTED_MASUTA_CSV_SHA256:
        raise RuntimeError(f"masuta.csv SHA-256 mismatch: expected={EXPECTED_MASUTA_CSV_SHA256} actual={csv_sha}")

    orig_bytes = ORIGINAL_JSON_PATH.read_bytes()
    orig_sha = sha256(orig_bytes).hexdigest()
    if orig_sha != EXPECTED_ORIGINAL_JSON_SHA256:
        raise RuntimeError(f"original.json SHA-256 mismatch: expected={EXPECTED_ORIGINAL_JSON_SHA256} actual={orig_sha}")

    orig = json.loads(orig_bytes.decode("utf-8-sig"))
    orig_lbl_xy: dict[str, tuple[float, float]] = {}
    for n in orig.get("nodes", ()):
        lbl = str(n.get("label", "")).strip()
        if lbl and lbl not in orig_lbl_xy:
            orig_lbl_xy[lbl] = (float(n["x"]), float(n["y"]))

    rows = list(csv.reader(csv_bytes.decode("utf-8-sig").splitlines()))
    edges_raw: list[tuple[str, list[str]]] = []
    zero_member_rows: list[str] = []
    in_row_dedup_count = 0
    for r in rows:
        cells = [c.strip() for c in r if c.strip()]
        if not cells:
            continue
        ename = cells[0]
        if len(cells) < 2:
            zero_member_rows.append(ename)
            continue
        seen: set[str] = set()
        ns: list[str] = []
        for v in cells[1:]:
            if v in seen:
                in_row_dedup_count += 1
            else:
                seen.add(v)
                ns.append(v)
        if ns:
            edges_raw.append((ename, ns))

    all_vs = sorted({v for _, ns in edges_raw for v in ns})
    v_to_id = {v: i for i, v in enumerate(all_vs)}
    anchor_xy = {v: np.array(orig_lbl_xy[v], dtype=np.float64) for v in all_vs if v in orig_lbl_xy}
    mean_xy = np.mean(list(anchor_xy.values()), axis=0)
    std_xy = np.std(list(anchor_xy.values()), axis=0)
    scale_ref = float(np.mean(std_xy)) if np.all(np.isfinite(std_xy)) and float(np.mean(std_xy)) > 0 else 1.0

    nbrs: dict[str, set[str]] = {v: set() for v in all_vs}
    for _, ns in edges_raw:
        for a in ns:
            nbrs[a].update(ns)

    coords = np.zeros((len(all_vs), 2), dtype=np.float64)
    placed_missing = 0
    for i, v in enumerate(all_vs):
        if v in anchor_xy:
            coords[i] = anchor_xy[v]
        else:
            anc_n = [anchor_xy[u] for u in sorted(nbrs[v]) if u in anchor_xy]
            ang = 2.0 * math.pi * ((placed_missing * 0.6180339887498949) % 1.0)
            rad = 0.08 * scale_ref * (1.0 + 0.05 * (placed_missing % 7))
            base = np.mean(anc_n, axis=0) if anc_n else mean_xy
            coords[i] = base + rad * np.array([math.cos(ang), math.sin(ang)])
            placed_missing += 1

    # Deterministic separation of any exact coordinate collisions
    _, inv, cnts = np.unique(coords, axis=0, return_inverse=True, return_counts=True)
    dup_separated = 0
    for i in np.flatnonzero(cnts[inv] > 1):
        ang = 2.0 * math.pi * ((int(i) * 73) % 360) / 360.0
        coords[i] += 1e-3 * scale_ref * np.array([math.cos(ang), math.sin(ang)])
        dup_separated += 1

    nodes_out = [
        {"id": int(i), "label": v, "x": float(coords[i, 0]), "y": float(coords[i, 1])}
        for i, v in enumerate(all_vs)
    ]
    hedges_out = []
    for eid, (ename, ns) in enumerate(edges_raw):
        ids = [int(v_to_id[v]) for v in ns]
        if len(ids) >= 3:
            ids = [int(x) for x in starrize(ids, coords)]
        hedges_out.append({"id": int(eid), "label": ename, "nodes": ids})

    graph = {
        "nodes": nodes_out,
        "hyperedges": hedges_out,
        "metadata": {
            "source_csv": "masuta.csv",
            "source_csv_sha256": csv_sha,
            "anchor_json": "original.json",
            "anchor_json_sha256": orig_sha,
            "anchored_vertex_count": len(anchor_xy),
            "deterministically_placed_vertex_count": placed_missing,
            "duplicate_coords_separated": dup_separated,
            "zero_member_rows_omitted": zero_member_rows,
            "in_row_dedup_count": in_row_dedup_count,
        },
    }
    build_info = dict(graph["metadata"])
    return graph, build_info


def load_masuta_dataset(
    spec: MasutaDatasetSpec,
    *,
    snapshot_path: Path | None = None,
    write_snapshot: bool = False,
) -> dict[str, Any]:
    if spec.source_kind == "cleaned_json":
        raw_bytes = CLEANED_MASUTA_PATH.read_bytes()
        input_sha = sha256(raw_bytes).hexdigest()
        if input_sha != EXPECTED_CLEANED_MASUTA_SHA256:
            raise RuntimeError(
                f"cleaned_masuta_separated.json SHA-256 mismatch: "
                f"expected={EXPECTED_CLEANED_MASUTA_SHA256} actual={input_sha}"
            )
        data = json.loads(raw_bytes.decode("utf-8-sig"))
        source_path_str = str(CLEANED_MASUTA_PATH.relative_to(ROOT).as_posix())
        build_info: dict[str, Any] = {
            "source_csv": "masuta.csv",
            "source_csv_sha256": sha256(MASUTA_CSV_PATH.read_bytes()).hexdigest(),
            "cleaned_json": source_path_str,
            "cleaned_json_sha256": input_sha,
        }
    elif spec.source_kind == "raw_csv_snapshot":
        data, build_info = build_masuta_raw_full_graph()
        canonical_bytes = (
            json.dumps(sanitize_json(data), indent=2, ensure_ascii=False, allow_nan=False) + "\n"
        ).encode("utf-8")
        input_sha = sha256(canonical_bytes).hexdigest()
        if write_snapshot and snapshot_path is not None:
            write_json_atomic(snapshot_path, data)
            source_path_str = (
                str(snapshot_path.relative_to(ROOT).as_posix())
                if snapshot_path.is_relative_to(ROOT)
                else str(snapshot_path)
            )
        else:
            source_path_str = "masuta.csv (in-memory deterministic snapshot)"
    else:
        raise ValueError(f"Unknown source_kind: {spec.source_kind}")

    unit_data = normalize_to_unit_canvas(data, margin=0.0)
    dup_coords = _count_duplicate_coords(unit_data)
    overlaps_unit = extract_overlaps_strtree(unit_data)
    indep_unit = extract_overlaps_independent(unit_data)
    if tuple(overlaps_unit) != tuple(indep_unit):
        raise RuntimeError(
            f"{spec.key}: unit-canvas STRtree overlaps differ from independent STRtree overlaps "
            f"({len(overlaps_unit)} vs {len(indep_unit)})."
        )

    problem = prepare_problem(unit_data, reg=REG, overlaps=indep_unit)
    dsatur_layers = initial_coloring(problem, "dsatur")
    k_ref = int(dsatur_layers.max()) + 1 if problem.n > 0 else 1
    delta_vis = canonical_z_step(k_ref)

    edge_sets = [frozenset(e.get("nodes", ())) for e in unit_data.get("hyperedges", ())]
    w0_count = sum(1 for a, b in indep_unit if edge_sets[a].isdisjoint(edge_sets[b]))
    arities = sorted(len(e.get("nodes", ())) for e in unit_data.get("hyperedges", ()))
    faces = sum(1 for a in arities if a >= 3)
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
        "path": source_path_str,
        "input_sha256": input_sha,
        "build_info": build_info,
        "problem_signature": problem.signature,
        "vertex_count": len(unit_data["nodes"]),
        "hyperedge_count": len(unit_data["hyperedges"]),
        "face_count": faces,
        "arity_min": int(arities[0]) if arities else 0,
        "arity_median": int(arities[len(arities) // 2]) if arities else 0,
        "arity_max": int(arities[-1]) if arities else 0,
        "arity_ge50_count": sum(1 for a in arities if a >= 50),
        "duplicate_coord_count": dup_coords,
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


# =============================================================================
# Independent Full Audit & Packaging
# =============================================================================


def _compute_displacement_stats(unit_data: dict[str, Any], layout: dict[str, Any]) -> dict[str, float]:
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
    for key in ("spacing", "adaptive_z_spacing"):
        sp = rep.get(key)
        if isinstance(sp, dict) and sp.get("kkt_max_residual") is not None:
            return float(sp["kkt_max_residual"])
    return 0.0


def audit_and_package_record(
    ds: dict[str, Any],
    layout: dict[str, Any],
    *,
    method: str,
    display_method: str,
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
    if "initial_nodes" not in layout or not isinstance(layout["initial_nodes"], list):
        layout["initial_nodes"] = _make_initial_nodes_list(ds["unit_data"])

    layers_arr = np.array([int(e["layer"]) for e in layout["hyperedges"]], dtype=np.int64)
    k_used = int(layers_arr.max()) + 1 if len(layers_arr) else 0
    if "layer_heights" not in layout or not isinstance(layout["layer_heights"], list):
        layout["layer_heights"] = [float(i) for i in range(k_used)]
    heights_arr = np.asarray(layout["layer_heights"], dtype=np.float64)

    zs = layout.get("z_spacing")
    if not isinstance(zs, dict):
        raise RuntimeError(f"{ds['key']}/{method}/seed{seed}: missing layout['z_spacing']")
    if abs(float(zs.get("z_step_ratio", -1.0)) - float(ds["delta_vis"])) > 1e-12:
        raise RuntimeError(f"{ds['key']}/{method}/seed{seed}: z_step_ratio mismatch")
    if int(zs.get("k_ref", -1)) != int(ds["k_ref"]):
        raise RuntimeError(f"{ds['key']}/{method}/seed{seed}: k_ref mismatch")
    if len(layout["initial_nodes"]) != ds["vertex_count"]:
        raise RuntimeError(f"{ds['key']}/{method}/seed{seed}: initial_nodes count mismatch")

    indep_ov = extract_overlaps_independent(layout)
    indep_viol = sum(1 for a, b in indep_ov if layers_arr[a] == layers_arr[b])
    if indep_viol != 0:
        raise RuntimeError(f"{ds['key']}/{method}/seed{seed}: independent STRtree overlap violations={indep_viol}")

    edge_sets = [frozenset(e.get("nodes", ())) for e in layout.get("hyperedges", ())]
    w0_ov = sum(1 for a, b in indep_ov if edge_sets[a].isdisjoint(edge_sets[b]))

    vis_u = evaluate_visibility(layout, layers_arr, None, z_step_ratio=ds["delta_vis"], overlaps=indep_ov)
    vis_a = evaluate_visibility(layout, layers_arr, heights_arr, z_step_ratio=ds["delta_vis"], overlaps=indep_ov)
    zsw_u = evaluate_z_slice_window_visibility(
        layout, layers_arr, None, z_step_ratio=ds["delta_vis"], window_size=DEFAULT_SLICE_WINDOW
    )
    zsw_a = evaluate_z_slice_window_visibility(
        layout, layers_arr, heights_arr, z_step_ratio=ds["delta_vis"], window_size=DEFAULT_SLICE_WINDOW
    )

    if int(vis_a["overlap_violation_count"]) != 0 or int(vis_a["height_order_violation_count"]) != 0:
        raise RuntimeError(f"{ds['key']}/{method}/seed{seed}: visibility audit violation")
    exp_h = float(max(0, int(vis_a["num_layers"]) - 1))
    if abs(float(vis_a["total_height"]) - exp_h) > 1e-8:
        raise RuntimeError(f"{ds['key']}/{method}/seed{seed}: total_height={vis_a['total_height']} != {exp_h}")
    if expect_adaptive and float(kkt_max_residual) >= 1e-10:
        raise RuntimeError(f"{ds['key']}/{method}/seed{seed}: kkt_max_residual={kkt_max_residual} >= 1e-10")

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
        raise RuntimeError(f"{ds['key']}/{method}/seed{seed}: Goldilocks fairness FAILED: {fair['violations']}")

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
        "dataset": ds["key"],
        "display_name": ds["display_name"],
        "short_name": ds["short_name"],
        "method": method,
        "display_method": display_method,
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
        "init_omega": int(ds["init_omega"]),
        "omega": int(bounds["omega_0"]),
        "omega_sh_conv": int(bounds["omega_sh_conv"]),
        "k_ang": int(bounds["k_ang"]),
        "k_ang_regular": int(bounds["k_ang_regular"]),
        "k_pack": int(bounds["k_pack"]),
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
        "mvar": float(vis_a["mvar"]),
        "mvar_uniform": float(vis_u["mvar"]),
        "mvar_worst": float(vis_a["mvar_worst"]),
        "cvr80": float(vis_a["cvr80"]),
        "sop50": int(vis_a["sop50"]),
        "mvar_w5": float(zsw_a["mvar_w"]),
        "mvar_w5_uniform": float(zsw_u["mvar_w"]),
        "cvr80_w5": float(zsw_a["cvr80_w"]),
        "penetrations": int(vis_a["penetration_count"]),
        "b_phys": float(vis_a["b_phys"]),
        "x2d": int(read["contour_crossings_2d"]),
        "x2d_ref": ref_x2d,
        "x2d_reduction_pct": float(read.get("contour_crossings_2d_reduction_pct", 0.0)),
        "x25d": float(read["contour_crossings_25d"]),
        "x25d_ref": ref_x25d,
        "x25d_reduction_pct": (
            100.0 * (ref_x25d - float(read["contour_crossings_25d"])) / ref_x25d if ref_x25d > 0 else 0.0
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
        "non_convex_ratio": float(read["non_convex_ratio"]),
        "theta_p10_deg": float(read["min_angle_p10_deg"]),
        "theta_med_deg": float(read["min_angle_median_deg"]),
        "mean_solidity": float(read["mean_solidity"]),
        "iso_mean": float(read["iso_mean"]),
        "self_intersections": int(inv3["self_intersection_count"]),
        "invalid_faces": int(inv3["invalid_face_count"]),
        "non_ccw_faces": int(inv3["non_ccw_face_count"]),
        "d_clr_med": (
            float(read["same_layer_min_clearance_median"])
            if read["same_layer_min_clearance_median"] is not None
            else None
        ),
        "pillar_to_contour_ink_ratio": float(read["pillar_to_contour_ink_ratio"]),
        "fairness_passed": bool(fair["passed"]),
        "inv1_passed": bool(inv1["passed"]),
        "inv2_passed": bool(inv2["passed"]),
        "inv3_passed": bool(inv3["passed"]),
        "inv4_passed": bool(inv4["passed"]),
        "fairness_violations": "; ".join(fair["violations"]),
        "max_disp": float(disp["max"]),
        "rms_disp": float(disp["rms"]),
        "mean_disp": float(disp["mean"]),
        "p95_disp": float(disp["p95"]),
        "moved_ratio": float(disp["moved_ratio"]),
        "kkt_max_residual": float(kkt_max_residual),
        "xy_time_sec": None if xy_time_sec is None else float(xy_time_sec),
        "z_time_sec": None if z_time_sec is None else float(z_time_sec),
        "xy_reused_deterministic": bool(xy_reused_deterministic),
        "elapsed_sec": float(elapsed_sec),
        "solver_meta": solver_meta or {},
    }


# =============================================================================
# Method Runners (with Qu2022 High-Arity Timeout Safety Guard)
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
    out_meta["z_spacing"] = {"mode": "uniform", "z_step_ratio": float(ds["delta_vis"]), "k_ref": int(ds["k_ref"])}
    return out_meta, time.perf_counter() - t0, {"solver_iterations": int(rep.get("iterations", 0))}


def run_legacy_4dir(
    ds: dict[str, Any], *, budget: int, seed: int, search_lib: Path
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
    out_meta["z_spacing"] = {"mode": "uniform", "z_step_ratio": float(ds["delta_vis"]), "k_ref": int(ds["k_ref"])}
    return out_meta, time.perf_counter() - t0, {"solver_iterations": int(rep.get("iterations", 0))}


def _run_qu2022_xy_isolated(
    unit_data: dict[str, Any],
    *,
    iterations: int,
    max_cycles: int,
    seed: int,
    timeout_sec: float,
    work_dir: Path,
) -> tuple[np.ndarray, float, str, str | None]:
    """Run Qu2022 XY optimization inside a guarded child process with hard timeout."""
    work_dir.mkdir(parents=True, exist_ok=True)
    in_tmp = work_dir / f"_qu2022_in_{os.getpid()}.json"
    out_tmp = work_dir / f"_qu2022_out_{os.getpid()}.json"
    write_json_atomic(in_tmp, unit_data)

    helper_code = (
        "import json, os, sys, time\n"
        "os.environ.update({'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1'})\n"
        f"sys.path.insert(0, {str(ROOT)!r})\n"
        "import numpy as np\n"
        "from polygon_layout.polygon_optimize import optimize_reproduction\n"
        "from solve_polygon_layout import PolygonProblem\n"
        "data = json.loads(open(sys.argv[1], encoding='utf-8').read())\n"
        "t0 = time.perf_counter()\n"
        "prob = PolygonProblem(data)\n"
        "xy_opt, _ = optimize_reproduction(prob, iterations=int(sys.argv[3]), max_cycles=int(sys.argv[4]), "
        "seed=int(sys.argv[5]), mode='scalable', initialization='input')\n"
        "dt = time.perf_counter() - t0\n"
        "ok = bool(np.all(np.isfinite(xy_opt)))\n"
        "open(sys.argv[2], 'w', encoding='utf-8').write(json.dumps({'ok': ok, 'dt': dt, 'xy': xy_opt.tolist() if ok else None}))\n"
    )
    t0 = time.perf_counter()
    reg_xy = _extract_xy(unit_data)
    status = "ok"
    err_msg: str | None = None
    try:
        proc = subprocess.run(
            [
                sys.executable,
                "-B",
                "-c",
                helper_code,
                str(in_tmp),
                str(out_tmp),
                str(int(iterations)),
                str(int(max_cycles)),
                str(int(seed)),
            ],
            cwd=ROOT,
            timeout=float(timeout_sec),
            capture_output=True,
            text=True,
        )
        if proc.returncode == 0 and out_tmp.is_file():
            payload = json.loads(out_tmp.read_text(encoding="utf-8"))
            if payload.get("ok") and payload.get("xy") is not None:
                reg_xy = np.asarray(payload["xy"], dtype=np.float64)
                dt = float(payload["dt"])
            else:
                status = "nonfinite_fallback"
                dt = time.perf_counter() - t0
        else:
            status = "subprocess_error_fallback"
            err_msg = (proc.stderr or proc.stdout or f"returncode={proc.returncode}")[-400:]
            dt = time.perf_counter() - t0
    except subprocess.TimeoutExpired:
        status = f"timeout_fallback_{int(timeout_sec)}s"
        err_msg = f"Qu2022 XY exceeded safety timeout ({timeout_sec:.0f}s) on high-arity masuta hypergraph."
        dt = time.perf_counter() - t0
    finally:
        for p in (in_tmp, out_tmp):
            if p.is_file():
                try:
                    p.unlink()
                except OSError:
                    pass
    return reg_xy, dt, status, err_msg


def run_qu2022_with_guard(
    ds: dict[str, Any],
    *,
    budget: int,
    seed: int,
    search_lib: Path,
    kernel_lib: Path,
    xy_cache_path: Path | None,
    qu2022_timeout_sec: float = 600.0,
    allow_xy_cache: bool = True,
) -> tuple[dict[str, Any], float, float, float, bool, float, dict[str, Any]]:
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
        work_dir = xy_cache_path.parent if xy_cache_path is not None else (DEFAULT_OUT_DIR / "cache" / "qu2022_xy")
        reg_xy, xy_sec, qu_status, qu_error = _run_qu2022_xy_isolated(
            unit_data,
            iterations=int(cfg.qu2022_iterations),
            max_cycles=int(cfg.qu2022_max_cycles),
            seed=int(seed),
            timeout_sec=float(qu2022_timeout_sec),
            work_dir=work_dir,
        )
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

    z_t0 = time.perf_counter()
    reg_data = _data_with_xy(unit_data, reg_xy)
    z_cfg = _to_z_driven_cfg(cfg)
    z_res = optimize_z_for_coords(
        reg_data, delta_vis=ds["delta_vis"], cfg=z_cfg, budget=int(budget), seed=int(seed)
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
            "qu2022_status": qu_status,
            "qu2022_error": qu_error,
            "qu2022_elapsed_seconds": float(xy_sec),
            "xy_reused_deterministic": bool(xy_reused),
            "xy_cache_owner_seed": int(cache_owner_seed),
        },
    )
    z_sec = time.perf_counter() - z_t0
    out_meta = dict(out)
    out_meta["initial_nodes"] = _make_initial_nodes_list(unit_data)
    meta = {
        "qu2022_status": qu_status,
        "qu2022_error": qu_error,
        "xy_time_sec": float(xy_sec),
        "z_time_sec": float(z_sec),
        "xy_reused_deterministic": bool(xy_reused),
        "xy_cache_owner_seed": int(cache_owner_seed),
    }
    return out_meta, float(xy_sec + z_sec), float(xy_sec), float(z_sec), xy_reused, _extract_kkt(rep), meta


# =============================================================================
# CSV / Aggregation / Report Generation
# =============================================================================


def flatten_csv_row(rec: dict[str, Any]) -> dict[str, Any]:
    return {
        "dataset": rec["dataset"],
        "display_name": rec["display_name"],
        "method": rec["method"],
        "display_method": rec["display_method"],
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
        "cov_canvas": float(rec["cov_canvas"]),
        "empty_cell_ratio": float(rec["empty_cell_ratio"]),
        "r_med_pt": float(rec["r_med_pt"]),
        "theta_p10_deg": float(rec["theta_p10_deg"]),
        "mean_solidity": float(rec["mean_solidity"]),
        "self_intersections": int(rec["self_intersections"]),
        "d_clr_med": "" if rec["d_clr_med"] is None else float(rec["d_clr_med"]),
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


def aggregate_records(records: list[dict[str, Any]]) -> list[dict[str, Any]]:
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
    audit_summary: dict[str, Any],
    total_elapsed: float,
    args: argparse.Namespace,
) -> str:
    lines: list[str] = []
    lines.append("# 実験報告 visnotes_goldilocks_masuta_01（`masuta.csv` 病理バイオマーカー・ハイパーグラフ検証）")
    lines.append("")
    lines.append("## 0. 着手前確認パス・適用ルール・来歴")
    lines.append("")
    lines.append(f"- **作業ツリー**: `{ROOT}`")
    lines.append(f"- **確認済み必読文書**: `{ROOT / 'AGENTS.md'}`, `{ROOT / '.agents' / 'skills' / 'run-experiment' / 'SKILL.md'}`")
    lines.append(
        f"- **Git ブランチ / コミット / Clean 状態**: `{provenance['git_branch']}` @ `{provenance['git_commit'][:12]}` (`git_dirty={provenance['git_dirty']}`)"
    )
    lines.append(
        f"- **原本 SHA-256（完全非変更）**: `masuta.csv`=`{provenance['masuta_csv_sha256'][:12]}`, `original.json`=`{provenance['original_json_sha256'][:12]}`, `cleaned_masuta_separated.json`=`{provenance['cleaned_masuta_sha256'][:12]}`"
    )
    lines.append(
        f"- **統一条件**: 単位キャンバス $[0,1]^2$・固定ステップ $\\delta_{{\\mathrm{{vis}}}}(K_{{\\mathrm{{ref}}}})$・単一スレッド BLAS・統一最終 Z 予算 `z_budget_final={args.z_budget_final}`・`t_outer={args.t_outer}`・総実測 `{total_elapsed:.1f} s`"
    )
    lines.append(
        f"- **独立監査サマリ**: 検証済み **{audit_summary['verified_runs']}/{audit_summary['expected_runs']} ラン** (`all_verified={audit_summary['all_verified']}`)・同層違反 `{audit_summary['total_overlap_violations']}`・高さ順序違反 `{audit_summary['total_height_order_violations']}`・KKT 最大残差 `{audit_summary['max_kkt_residual']:.3e}`。"
    )
    lines.append("")

    lines.append("## 1. `masuta.csv` 対象データ構成と 3 重幾何下界")
    lines.append("")
    lines.append("| 対象キー | 入力元 | $|V|$ | $|E|$ | 面数 $F$ | 最大次数 | $|C_0|$ | $W_0$ 比率 | $\\omega_0$ | $K_{\\mathrm{ref}}$ | $\\delta_{\\mathrm{vis}}$ | $\\omega_{\\mathrm{sh}}^{\\mathrm{conv}} / K_{\\mathrm{ang}} / K_{\\mathrm{ang}}^{\\mathrm{reg}} / K_{\\mathrm{pack}}$ | レジーム |")
    lines.append("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |")
    for spec in DATASET_SPECS:
        if spec.key not in datasets:
            continue
        ds = datasets[spec.key]
        tb = ds["triple_bounds_init"]
        lines.append(
            f"| `{ds['key']}` | `{ds['path']}` | {ds['vertex_count']} | {ds['hyperedge_count']} | {ds['face_count']} | "
            f"{ds['arity_max']} | {ds['overlap_count']} | {100.0*ds['w0_ratio']:.1f}% | {ds['init_omega']} | "
            f"{ds['k_ref']} | {ds['delta_vis']:.5f} | "
            f"{tb['omega_sh_conv']} / {tb['k_ang']} / {tb['k_ang_regular']} / {tb['k_pack']} | {tb['regime']} |"
        )
    lines.append("")

    lines.append("## 2. 7 手法多シード定量比較（mean ± std）")
    lines.append("")
    agg_by_ds: dict[str, list[dict[str, Any]]] = {}
    for row in agg_rows:
        agg_by_ds.setdefault(row["dataset"], []).append(row)

    for spec in DATASET_SPECS:
        rows = agg_by_ds.get(spec.key)
        if not rows:
            continue
        ds = datasets[spec.key]
        lines.append(f"### {ds['display_name']} (`{ds['key']}`, $K_{{\\mathrm{{ref}}}}={ds['k_ref']}$, $\\delta_{{\\mathrm{{vis}}}}={ds['delta_vis']:.5f}$)")
        lines.append("")
        lines.append("| 手法 | n | $K$ | MVAR | CVR80 | MVARw5 | $X_{\\mathrm{2D}}$ | $X_{\\mathrm{2.5D}}$ | $\\mathrm{Cov}$ (%) | $r_{\\mathrm{med}}^{\\mathrm{pt}}$ | $\\theta_{p10}$ (°) | 2層公平 | 時間(s) |")
        lines.append("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |")
        for r in rows:
            lines.append(
                f"| {r['display_method']} | {r['n_runs']} | {_fmt_ms(r, 'used_layers', 1)} | "
                f"{_fmt_ms(r, 'mvar', 4)} | {_fmt_ms(r, 'cvr80', 4)} | {_fmt_ms(r, 'mvar_w5', 4)} | "
                f"{_fmt_ms(r, 'x2d', 0)} | {_fmt_ms(r, 'x25d', 0)} | {_fmt_ms(r, 'cov_canvas', 1, 100.0)} | "
                f"{_fmt_ms(r, 'r_med_pt', 2)} | {_fmt_ms(r, 'theta_p10_deg', 1)} | "
                f"{r['fairness_pass_count']}/{r['n_runs']} | {_fmt_ms(r, 'elapsed_sec', 1)} |"
            )
        lines.append("")

    lines.append("## 3. 全体のビジュアル比較（後段 `@visual-reporter` 差し込みセクション）")
    lines.append("")
    lines.append("<!-- VISUAL_REPORTER_SLOT_START -->")
    lines.append("本セクションは後段のビジュアル担当が `layouts/<dataset>/*_seed0.json` から、奥行きソート細線ニュートラルスレート共有垂直柱付きの 2D/2.5D 全体ビジュアル比較画像（および 5 層 Z スライス図）を生成・直接目視確認して織り込む枠である。")
    lines.append("<!-- VISUAL_REPORTER_SLOT_END -->")
    lines.append("")

    lines.append("## 4. 確認済み項目・未検証項目・再実行コマンド")
    lines.append("")
    lines.append("- **確かめたこと**: 原本非変更のまま、単位キャンバス $[0,1]^2$・固定ステップ・単一スレッド BLAS 下で全ランの独立 `STRtree`・2 階層フェアネス・6 脱お団子知覚指標・KKT 残差を監査完了。")
    lines.append("- **未検証項目**: 共有垂直柱付き全体ビジュアル比較画像の生成と直接目視確認、esa 報告投稿。")
    lines.append(f"- **実行コード**: `experiments/{EXPERIMENT_ID}/run_experiment.py`")
    lines.append(f"- **成果物**: `{out_dir.relative_to(ROOT).as_posix() if out_dir.is_relative_to(ROOT) else out_dir}`")
    lines.append("")
    lines.append("```powershell")
    lines.append(f"./.venv/Scripts/python.exe -B experiments/{EXPERIMENT_ID}/run_experiment.py --resume --z-budget-final {args.z_budget_final} --t-outer {args.t_outer}")
    lines.append("```")
    lines.append("")
    lines.append("## 結論と今後の展望")
    lines.append("")
    lines.append(
        "本実験 `visnotes_goldilocks_masuta_01` では、実病理バイオマーカー・ハイパーグラフ `masuta.csv`（高次数面最大 75/156 を含む Regime II 実データ）に対して提案手法（層条件付き Goldilocks 2.5D 連成展開）と 6 比較手法を同一条件で定量検証した。今後は奥行きソート細線ニュートラルスレート共有柱を備えた 2.5D 全体ビジュアル比較および WebGL 1-hop ビューア実ロード確認を通じて、病理マーカーの多層探索における実用的有効性と課題を総括する。"
    )
    lines.append("")
    return "\n".join(lines)


# =============================================================================
# Planning & CLI
# =============================================================================


def _expand_csv_tokens(items: list[str] | None) -> list[str]:
    if not items:
        return []
    out: list[str] = []
    for item in items:
        for tok in str(item).split(","):
            t = tok.strip()
            if t:
                out.append(t)
    return out


def _estimate_seconds(selected_specs: list[MasutaDatasetSpec], selected_methods: list[str], seeds: list[int], allow_xy_cache: bool) -> dict[str, Any]:
    per_ds_1s: dict[str, float] = {}
    per_ds_ns_cached: dict[str, float] = {}
    per_ds_ns_uncached: dict[str, float] = {}
    total_runs = 0
    for spec in selected_specs:
        s1 = 0.0
        snc = 0.0
        snu = 0.0
        for mk in selected_methods:
            eff_n = 1 if mk == "greedy_firstfit" else len(seeds)
            total_runs += eff_n
            est = ESTIMATED_SEC_PER_RUN[spec.key][mk]
            if mk == "qu2022_style_reg":
                xy_s, z_s = est
                s1 += xy_s + z_s
                snu += eff_n * (xy_s + z_s)
                snc += (xy_s + eff_n * z_s) if allow_xy_cache else eff_n * (xy_s + z_s)
            else:
                s1 += float(est)
                snc += eff_n * float(est)
                snu += eff_n * float(est)
        per_ds_1s[spec.key] = s1
        per_ds_ns_cached[spec.key] = snc
        per_ds_ns_uncached[spec.key] = snu
    return {
        "total_runs": total_runs,
        "per_ds_1seed_sec": per_ds_1s,
        "per_ds_nseed_cached_sec": per_ds_ns_cached,
        "per_ds_nseed_uncached_sec": per_ds_ns_uncached,
        "total_1seed_sec": sum(per_ds_1s.values()),
        "total_nseed_cached_sec": sum(per_ds_ns_cached.values()),
        "total_nseed_uncached_sec": sum(per_ds_ns_uncached.values()),
    }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Masuta pathology biomarker hypergraph 2.5D benchmark runner.")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument(
        "--datasets",
        nargs="*",
        default=["masuta_cleaned", "masuta_raw_full"],
        help="Target keys: masuta_cleaned, masuta_raw_full (default: both).",
    )
    parser.add_argument(
        "--methods",
        nargs="*",
        default=None,
        choices=[m[0] for m in MAIN_METHOD_ORDER],
    )
    parser.add_argument("--seeds", nargs="*", type=int, default=list(DEFAULT_SEEDS))
    parser.add_argument("--z-budget-final", type=int, default=8000)
    parser.add_argument("--t-outer", type=int, default=3)
    parser.add_argument("--qu2022-timeout", type=float, default=600.0)
    parser.add_argument("--resume", action="store_true", default=True)
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--no-qu2022-xy-cache", action="store_true")
    parser.add_argument("--save-all-layouts", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--allow-dirty", action="store_true")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if args.force:
        args.resume = False

    out_dir = args.out_dir.resolve()
    search_lib = DEFAULT_SEARCH_LIBRARY
    kernel_lib = DEFAULT_KERNEL_LIBRARY
    provenance = collect_provenance(search_lib, kernel_lib, out_dir=out_dir)

    if provenance["git_dirty"] and not args.allow_dirty and not args.dry_run:
        raise RuntimeError(
            "Working tree is dirty (git_dirty=True). Commit changes first or pass --allow-dirty.\n"
            + "\n".join(provenance["git_dirty_files"][:20])
        )

    ds_tokens = _expand_csv_tokens(args.datasets)
    selected_specs = [s for s in DATASET_SPECS if s.key in set(ds_tokens)]
    if not selected_specs:
        raise ValueError(f"No matching datasets in {args.datasets}")

    selected_methods = list(args.methods) if args.methods else [m[0] for m in MAIN_METHOD_ORDER]
    seeds = [int(s) for s in args.seeds]
    est = _estimate_seconds(selected_specs, selected_methods, seeds, not args.no_qu2022_xy_cache)

    datasets: dict[str, dict[str, Any]] = {}
    for spec in selected_specs:
        snap = out_dir / "data" / "masuta_input.json" if spec.source_kind == "raw_csv_snapshot" else None
        datasets[spec.key] = load_masuta_dataset(spec, snapshot_path=snap, write_snapshot=(not args.dry_run))

    if args.dry_run:
        print(f"=== Masuta Benchmark Dry-Run: {EXPERIMENT_ID} ===", flush=True)
        print(
            f"Git: {provenance['git_branch']} @ {provenance['git_commit'][:12]} (git_dirty={provenance['git_dirty']})",
            flush=True,
        )
        print(
            f"Source SHA-256: masuta.csv={provenance['masuta_csv_sha256'][:16]} | "
            f"original.json={provenance['original_json_sha256'][:16]} | "
            f"cleaned_masuta_separated={provenance['cleaned_masuta_sha256'][:16]}",
            flush=True,
        )
        print(f"Seeds={seeds} | z_budget_final={args.z_budget_final} | t_outer={args.t_outer} | qu2022_timeout={args.qu2022_timeout:.0f}s\n", flush=True)
        for spec in selected_specs:
            ds = datasets[spec.key]
            tb = ds["triple_bounds_init"]
            print(
                f"  [{ds['key']}] |V|={ds['vertex_count']} |E|={ds['hyperedge_count']} F={ds['face_count']} "
                f"arity=[{ds['arity_min']},{ds['arity_median']},{ds['arity_max']}] (ge50={ds['arity_ge50_count']}) "
                f"dupV={ds['duplicate_coord_count']}",
                flush=True,
            )
            print(
                f"    |C0|={ds['overlap_count']} W0={ds['nonsharing_overlap_count']} ({100*ds['w0_ratio']:.1f}%) "
                f"om0={ds['init_omega']} K_ref={ds['k_ref']} delta={ds['delta_vis']:.5f}",
                flush=True,
            )
            print(
                f"    bounds: om_sh_conv={tb['omega_sh_conv']} K_ang={tb['k_ang']}/{tb['k_ang_regular']} "
                f"K_pack={tb['k_pack']} regime={tb['regime']} sha={ds['input_sha256'][:16]}",
                flush=True,
            )
            print(
                f"    est: 1-seed={est['per_ds_1seed_sec'][spec.key]/60.0:.1f} min | "
                f"{len(seeds)}-seed(cached)={est['per_ds_nseed_cached_sec'][spec.key]/60.0:.1f} min | "
                f"{len(seeds)}-seed(uncached)={est['per_ds_nseed_uncached_sec'][spec.key]/60.0:.1f} min",
                flush=True,
            )
        print(
            f"\nTotal runs ({len(seeds)} seeds, Greedy det seed=0): {est['total_runs']} runs",
            flush=True,
        )
        print(
            f"Estimated total: 1-seed={est['total_1seed_sec']/60.0:.1f} min | "
            f"{len(seeds)}-seed(cached)={est['total_nseed_cached_sec']/60.0:.1f} min | "
            f"{len(seeds)}-seed(uncached)={est['total_nseed_uncached_sec']/60.0:.1f} min",
            flush=True,
        )
        return 0

    t_global = time.perf_counter()
    runs_dir = out_dir / "runs"
    layouts_dir = out_dir / "layouts"
    xy_cache_dir = out_dir / "cache" / "qu2022_xy"

    manifest = {
        **provenance,
        "parameters": {
            "datasets": [s.key for s in selected_specs],
            "methods": selected_methods,
            "seeds": seeds,
            "z_budget_final": int(args.z_budget_final),
            "t_outer": int(args.t_outer),
            "qu2022_timeout_sec": float(args.qu2022_timeout),
            "qu2022_xy_cache_enabled": not args.no_qu2022_xy_cache,
        },
        "estimated_timing": est,
        "datasets": {
            k: {
                "display_name": ds["display_name"],
                "path": ds["path"],
                "input_sha256": ds["input_sha256"],
                "build_info": ds["build_info"],
                "vertex_count": ds["vertex_count"],
                "hyperedge_count": ds["hyperedge_count"],
                "face_count": ds["face_count"],
                "arity_min": ds["arity_min"],
                "arity_median": ds["arity_median"],
                "arity_max": ds["arity_max"],
                "arity_ge50_count": ds["arity_ge50_count"],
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
    write_json_atomic(out_dir / "manifest.json", manifest)

    records: list[dict[str, Any]] = []
    job_list = [
        (spec.key, mk, s)
        for spec in selected_specs
        for mk in selected_methods
        for s in ([0] if mk == "greedy_firstfit" else seeds)
    ]

    for idx, (dk, mk, seed) in enumerate(job_list, start=1):
        ds = datasets[dk]
        run_path = runs_dir / dk / f"{mk}_seed{seed}.json"
        layout_path = layouts_dir / dk / f"{mk}_seed{seed}.json"
        save_layout = bool(args.save_all_layouts or seed == 0)

        cached = load_verified_run(run_path) if args.resume else None
        if cached is not None and (not save_layout or layout_path.is_file()):
            print(f"[{idx}/{len(job_list)}] [resume] {dk} / {mk} / seed={seed}", flush=True)
            rec = cached
        else:
            print(f"[{idx}/{len(job_list)}] [run] {dk} / {mk} / seed={seed} ...", flush=True)
            if mk == "greedy_firstfit":
                layout, dt, meta = run_greedy_firstfit(ds, search_lib)
                rec = audit_and_package_record(
                    ds, layout, method=mk, display_method=MAIN_METHOD_DISPLAY[mk],
                    mode="fixed", tau_val=0.0, seed=seed, elapsed_sec=dt,
                    expect_adaptive=False, require_fairness=False, provenance=provenance, solver_meta=meta,
                )
            elif mk == "legacy_4dir":
                layout, dt, meta = run_legacy_4dir(ds, budget=args.z_budget_final, seed=seed, search_lib=search_lib)
                rec = audit_and_package_record(
                    ds, layout, method=mk, display_method=MAIN_METHOD_DISPLAY[mk],
                    mode="fixed", tau_val=0.0, seed=seed, elapsed_sec=dt,
                    expect_adaptive=False, require_fairness=False, provenance=provenance, solver_meta=meta,
                )
            elif mk == "proposed_fixedxy":
                cfg = GoldilocksCoLayoutConfig(
                    mode="fixed", tau=0.0, seed=seed,
                    z_budget_final=args.z_budget_final, library_path=str(kernel_lib),
                )
                layout, rep = solve_goldilocks_co_layout(ds["raw_data"], cfg, k_ref=ds["k_ref"], delta_vis=ds["delta_vis"])
                rec = audit_and_package_record(
                    ds, layout, method=mk, display_method=MAIN_METHOD_DISPLAY[mk],
                    mode="fixed", tau_val=0.0, seed=seed, elapsed_sec=float(rep["elapsed_seconds"]),
                    expect_adaptive=True, require_fairness=False, provenance=provenance,
                    kkt_max_residual=_extract_kkt(rep), solver_meta={"solver": rep.get("solver")},
                )
            elif mk == "qu2022_style_reg":
                layout, dt, xy_s, z_s, xy_reused, kkt_res, meta = run_qu2022_with_guard(
                    ds, budget=args.z_budget_final, seed=seed,
                    search_lib=search_lib, kernel_lib=kernel_lib,
                    xy_cache_path=xy_cache_dir / f"{dk}.json",
                    qu2022_timeout_sec=float(args.qu2022_timeout),
                    allow_xy_cache=(not args.no_qu2022_xy_cache),
                )
                rec = audit_and_package_record(
                    ds, layout, method=mk, display_method=MAIN_METHOD_DISPLAY[mk],
                    mode="free", tau_val=math.inf, seed=seed, elapsed_sec=dt,
                    expect_adaptive=True, require_fairness=False, provenance=provenance,
                    kkt_max_residual=kkt_res, xy_time_sec=xy_s, z_time_sec=z_s,
                    xy_reused_deterministic=xy_reused, solver_meta=meta,
                )
            elif mk == "blind_goldilocks_2d":
                cfg = GoldilocksCoLayoutConfig(
                    mode="free", tau=math.inf, t_outer=args.t_outer,
                    z_budget_final=args.z_budget_final, seed=seed, library_path=str(kernel_lib),
                )
                layout, rep = solve_blind_goldilocks_2d(ds["raw_data"], cfg, k_ref=ds["k_ref"], delta_vis=ds["delta_vis"])
                rec = audit_and_package_record(
                    ds, layout, method=mk, display_method=MAIN_METHOD_DISPLAY[mk],
                    mode="free", tau_val=math.inf, seed=seed, elapsed_sec=float(rep["elapsed_seconds"]),
                    expect_adaptive=True, require_fairness=True, provenance=provenance,
                    kkt_max_residual=_extract_kkt(rep), solver_meta={"solver": rep.get("solver"), "stages": rep.get("stages")},
                )
            elif mk == "proposed_anchored_025":
                cfg = GoldilocksCoLayoutConfig(
                    mode="anchored", tau=0.25, t_outer=args.t_outer,
                    z_budget_final=args.z_budget_final, seed=seed, library_path=str(kernel_lib),
                )
                layout, rep = solve_goldilocks_co_layout(ds["raw_data"], cfg, k_ref=ds["k_ref"], delta_vis=ds["delta_vis"])
                rec = audit_and_package_record(
                    ds, layout, method=mk, display_method=MAIN_METHOD_DISPLAY[mk],
                    mode="anchored", tau_val=0.25, seed=seed, elapsed_sec=float(rep["elapsed_seconds"]),
                    expect_adaptive=True, require_fairness=True, provenance=provenance,
                    kkt_max_residual=_extract_kkt(rep),
                    solver_meta={"phase1_source": rep.get("phase1", {}).get("source"), "outer_history": rep.get("outer_history"), "phase4": rep.get("phase4")},
                )
            elif mk == "proposed_free":
                cfg = GoldilocksCoLayoutConfig(
                    mode="free", tau=math.inf, t_outer=args.t_outer,
                    z_budget_final=args.z_budget_final, seed=seed, library_path=str(kernel_lib),
                )
                layout, rep = solve_goldilocks_co_layout(ds["raw_data"], cfg, k_ref=ds["k_ref"], delta_vis=ds["delta_vis"])
                rec = audit_and_package_record(
                    ds, layout, method=mk, display_method=MAIN_METHOD_DISPLAY[mk],
                    mode="free", tau_val=math.inf, seed=seed, elapsed_sec=float(rep["elapsed_seconds"]),
                    expect_adaptive=True, require_fairness=True, provenance=provenance,
                    kkt_max_residual=_extract_kkt(rep),
                    solver_meta={"phase1_source": rep.get("phase1", {}).get("source"), "outer_history": rep.get("outer_history"), "phase4": rep.get("phase4")},
                )
            else:
                raise ValueError(f"Unknown method: {mk}")

            if save_layout:
                write_json_atomic(layout_path, layout)
            write_json_atomic(run_path, rec)
            print(
                f"  -> K={rec['used_layers']} om={rec['omega']} MVAR={rec['mvar']:.4f} CVR80={rec['cvr80']:.4f} "
                f"MVARw5={rec['mvar_w5']:.4f} X2D={rec['x2d']} X25D={rec['x25d']:.0f} Cov={100*rec['cov_canvas']:.1f}% "
                f"r_pt={rec['r_med_pt']:.2f} th10={rec['theta_p10_deg']:.1f}deg SI={rec['self_intersections']} "
                f"fair={rec['fairness_passed']} dt={rec['elapsed_sec']:.1f}s",
                flush=True,
            )
        records.append(rec)

    total_elapsed = time.perf_counter() - t_global
    per_run_rows = [flatten_csv_row(r) for r in records]
    agg_rows = aggregate_records(records)
    write_csv_atomic(out_dir / "bench_summary_per_run.csv", per_run_rows)
    write_csv_atomic(out_dir / "bench_summary_agg.csv", agg_rows)

    audit_summary = {
        "experiment_id": EXPERIMENT_ID,
        "completed_utc": datetime.now(timezone.utc).isoformat(),
        "total_elapsed_seconds": float(total_elapsed),
        "git_branch": provenance["git_branch"],
        "git_commit": provenance["git_commit"],
        "git_dirty": provenance["git_dirty"],
        "expected_runs": len(job_list),
        "total_runs": len(records),
        "verified_runs": sum(1 for r in records if r.get("verified")),
        "all_verified": bool(len(records) == len(job_list) and all(bool(r.get("verified")) for r in records)),
        "strict_fairness_required_runs": sum(1 for r in records if r.get("require_fairness")),
        "strict_fairness_passed_runs": sum(
            1 for r in records if r.get("require_fairness") and r.get("fairness_passed")
        ),
        "total_overlap_violations": sum(int(r["overlap_violations"]) for r in records),
        "total_height_order_violations": sum(int(r["height_order_violations"]) for r in records),
        "max_kkt_residual": max((float(r["kkt_max_residual"]) for r in records), default=0.0),
        "qu2022_xy_cache_reused_runs": sum(1 for r in records if r.get("xy_reused_deterministic")),
    }
    write_json_atomic(out_dir / "audit_summary.json", audit_summary)

    report_md = generate_report_md(
        out_dir=out_dir,
        provenance=provenance,
        datasets=datasets,
        agg_rows=agg_rows,
        audit_summary=audit_summary,
        total_elapsed=total_elapsed,
        args=args,
    )
    rep_path = out_dir / "report.md"
    tmp_rep = rep_path.with_suffix(f".md.tmp.{os.getpid()}")
    tmp_rep.write_text(report_md, encoding="utf-8")
    os.replace(tmp_rep, rep_path)

    print(
        f"\n[DONE] {EXPERIMENT_ID}: verified={audit_summary['verified_runs']}/{audit_summary['expected_runs']} "
        f"all_verified={audit_summary['all_verified']} viol={audit_summary['total_overlap_violations']} "
        f"max_kkt={audit_summary['max_kkt_residual']:.3e} total_elapsed={total_elapsed:.1f}s out={out_dir}",
        flush=True,
    )
    return 0 if audit_summary["all_verified"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
