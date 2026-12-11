#!/usr/bin/env python3
"""Phase 3 Unified Benchmark, Ablation, Pareto Sweep, and Scaling Runner for `free_xy_coopt_01`.

Implements the full experimental suite required by `run-experiment` skill and Phase 3:
  - 10 real datasets:
      * 5 public DBLP: `dblp_tpami`, `dblp_tor_2020`, `dblp_tvcg`, `dblp_thms_2023`, `dblp_tpami_2020`
      * 2 dense: `marseille_fixed`, `cleaned_masuta_separated`
      * 3 organ (with MILP lower-bound comparison): `organ_hematolymphoid`, `organ_urologic`, `organ_gynecologic`
  - 4 deterministic synthetic scaling datasets: `synth_e40`, `synth_e80`, `synth_e160`, `synth_e320`
  - Baselines & Co-Opt v2 methods:
      * `B1_sfdp_greedy` (`sfdp` bipartite 2D + starrize -> greedy first-fit Z)
      * `B2_published` (input XY -> C1 `proj35_4dir_w10`)
      * `B2_scratch_paper` (`solve_polygon_layout.py --mode paper` -> C1, time-capped)
      * `B2_scratch_scalable` (`solve_polygon_layout.py --mode scalable` -> C1, time-capped)
      * `B3_L0_c2` / `B3_L1_mono` (reference re-eval from `visnotes_xy_constraint_study_01/levels/` or `local_repair` -> C1)
      * `CoOpt_v2_ModeB` (mu=0, multilevel init, native C++17 kernel)
      * `CoOpt_v2_ModeA_mid` / `CoOpt_v2_ModeA_low` (+ Pareto mu sweep on selected datasets)
  - 5 ablations on `marseille_fixed` & `dblp_tvcg`:
      * `ablation_no_multilevel` (`free_init=False`)
      * `ablation_no_selective_0sh` (`w_sep=0.0`, `w_coh=0.0`)
      * `ablation_no_4dir_xy` (`w_proj=0.0`)
      * `ablation_no_fi_barrier` (`w_fi=0.0`)
      * `ablation_no_z_warmstart` (fresh Z solve only across all outer cycles)

All completed layouts are independently verified via `evaluate_layout_unified` and
an independent Shapely `STRtree` geometric & membership check (`all_valid == True`,
`overlap_violation_count == 0`). Never overwrites original data or past results.
"""

from __future__ import annotations

import argparse
from collections import Counter
from contextlib import contextmanager
import copy
import csv
from dataclasses import asdict
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time

THREAD_LIMITS = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "BLIS_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
}
os.environ.update(THREAD_LIMITS)

import numpy as np
import shapely
from shapely.geometry import Polygon
from shapely.strtree import STRtree

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.free_xy_coopt_01 import coopt_v2 as coopt_v2_mod
from experiments.free_xy_coopt_01.coopt_v2 import (
    CooptV2Config,
    _repair_any_invalid_faces,
    get_preset,
    resolve_native_library as resolve_compact_dll,
    run_coopt_v2,
    safe_starrize,
)
from experiments.free_xy_coopt_01.metrics_and_bounds import (
    compute_area_tolerance,
    compute_coord_tolerance,
    compute_xy_scales,
    compute_xy_span_raw,
    detect_pinched_or_degenerate_ring,
    evaluate_layout_unified,
    sha256_file,
    simple_ring_non_crossing,
)
from experiments.visnotes_c2_repair_01.local_repair import RepairConfig, repair_local_shapes
from native.coopt_25d import load_coopt_library, resolve_coopt_library
from polygon_layout.polygon_paper import find_sfdp, hu_layout
from solve_layers_compact import (
    Config as LayerConfig,
    extract_overlaps_strtree,
    solve as solve_layers_compact,
)
from solve_polygon_layout import PolygonProblem, assert_preserved

DATA_DIR = ROOT / "experiments" / "visnotes_revision_01" / "data"
OLD_LEVELS_ROOT = ROOT / "results" / "experiments" / "visnotes_xy_constraint_study_01" / "levels"
MILP_SUMMARY_PATH = ROOT / "results" / "experiments" / "visnotes_milp_probe_01" / "summary.json"
DEFAULT_OUT_ROOT = ROOT / "results" / "experiments" / "free_xy_coopt_01" / "benchmark"

PUBLIC_DATASETS = (
    "dblp_tpami",
    "dblp_tor_2020",
    "dblp_tvcg",
    "dblp_thms_2023",
    "dblp_tpami_2020",
)
DENSE_DATASETS = ("marseille_fixed", "cleaned_masuta_separated")
ORGAN_DATASETS = ("organ_hematolymphoid", "organ_urologic", "organ_gynecologic")
REAL_DATASETS = PUBLIC_DATASETS + DENSE_DATASETS + ORGAN_DATASETS
SYNTH_SIZES = (40, 80, 160, 320)
SYNTH_DATASETS = tuple(f"synth_e{e}" for e in SYNTH_SIZES)

MAIN_METHODS = (
    "B1_sfdp_greedy",
    "B2_published",
    "B2_scratch_paper",
    "B2_scratch_scalable",
    "B3_L0_c2",
    "B3_L1_mono",
    "CoOpt_v2_ModeB",
    "CoOpt_v2_ModeA_mid",
    "CoOpt_v2_ModeA_low",
)

PARETO_METHODS = (
    "CoOpt_v2_ModeA_high",
    "CoOpt_v2_ModeA_mu6",
    "CoOpt_v2_ModeA_mid",
    "CoOpt_v2_ModeA_mu1",
    "CoOpt_v2_ModeA_low",
    "CoOpt_v2_ModeA_mu005",
    "CoOpt_v2_ModeB",
)
PARETO_DATASETS = ("marseille_fixed", "dblp_tvcg", "dblp_tpami")

ABLATION_METHODS = (
    "ablation_no_multilevel",
    "ablation_no_selective_0sh",
    "ablation_no_4dir_xy",
    "ablation_no_fi_barrier",
    "ablation_no_z_warmstart",
)
ABLATION_DATASETS = ("marseille_fixed", "dblp_tvcg")


# ---------------------------------------------------------------------------
# Helpers: Git / Input Stripping / Synthetic Scaling / MILP Reference
# ---------------------------------------------------------------------------

def current_git_commit() -> str:
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "HEAD"],
            cwd=str(ROOT),
            stderr=subprocess.DEVNULL,
            text=True,
        ).strip()
    except Exception:
        return "unknown"


def current_git_dirty() -> bool:
    try:
        out = subprocess.check_output(
            ["git", "status", "--porcelain"],
            cwd=str(ROOT),
            stderr=subprocess.DEVNULL,
            text=True,
        ).strip()
        return bool(out)
    except Exception:
        return False


_ABS_PATH_PATTERN = re.compile(r"(?:worktrees|(?<![A-Za-z])[A-Za-z]:[/\\])")


def to_repo_rel_posix(
    path: Path | str | None,
    *,
    base: Path = ROOT,
    fallback_base: Path | None = None,
) -> str | None:
    """Convert a filesystem path into a portable repo-relative POSIX path without drive letters."""
    if path is None:
        return None
    raw = str(path)
    if not raw:
        return raw
    p = Path(raw)
    try:
        return p.resolve().relative_to(base.resolve()).as_posix()
    except ValueError:
        pass
    if fallback_base is not None:
        try:
            return p.resolve().relative_to(fallback_base.resolve()).as_posix()
        except ValueError:
            pass
    parts = p.parts
    for marker in (".venv", "venv"):
        if marker in parts:
            idx = parts.index(marker)
            return Path(*parts[idx:]).as_posix()
    return p.name


def _sanitize_cmd_for_log(cmd: list[str], *, fallback_base: Path | None = None) -> list[str]:
    out: list[str] = []
    for tok in cmd:
        if isinstance(tok, str) and not tok.startswith(("http://", "https://")) and _ABS_PATH_PATTERN.search(tok):
            out.append(to_repo_rel_posix(tok, fallback_base=fallback_base) or tok)
        else:
            out.append(tok)
    return out


def _sanitize_json_paths(obj, *, fallback_base: Path | None = None):
    if isinstance(obj, dict):
        return {k: _sanitize_json_paths(v, fallback_base=fallback_base) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_sanitize_json_paths(v, fallback_base=fallback_base) for v in obj]
    if isinstance(obj, str):
        if not obj.startswith(("http://", "https://")) and _ABS_PATH_PATTERN.search(obj):
            return to_repo_rel_posix(obj, fallback_base=fallback_base) or obj
    return obj


def strip_to_clean_input(data: dict) -> dict:
    return {
        "nodes": [dict(n) for n in data["nodes"]],
        "hyperedges": [
            {k: copy.deepcopy(v) for k, v in edge.items() if k != "layer"}
            for edge in data["hyperedges"]
        ],
    }


def sha256_json_obj(obj: dict) -> str:
    raw = json.dumps(obj, sort_keys=True, ensure_ascii=False).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


def generate_synthetic_scaling_dataset(target_edges: int, seed: int = 0) -> dict:
    """Deterministically generate a valid clustered 2.5D polygon hypergraph with `target_edges` edges.

    Produces a realistic mixture of shared-vertex community clusters and 0-shared
    overlapping polygons (~15% binary edges, ~85% 3-to-5-vertex polygons), with
    every face guaranteed simple and non-self-crossing via angular ordering.
    """
    rng = np.random.default_rng(10_000 + int(target_edges) * 37 + int(seed))
    n_clusters = max(4, int(round(math.sqrt(target_edges / 2.2))))
    nodes: list[dict] = []
    cluster_nodes: list[list[int]] = []

    grid_cols = max(2, int(math.ceil(math.sqrt(n_clusters))))
    cluster_centers = []
    nid = 0
    for c_idx in range(n_clusters):
        gx = c_idx % grid_cols
        gy = c_idx // grid_cols
        cx = gx * 2.6 + float(rng.uniform(-0.25, 0.25))
        cy = gy * 2.6 + float(rng.uniform(-0.25, 0.25))
        cluster_centers.append((cx, cy))
        k_nodes = 10 + (c_idx % 3)
        c_list: list[int] = []
        for j in range(k_nodes):
            ang = 2.0 * math.pi * j / k_nodes + float(rng.uniform(-0.14, 0.14))
            rad = float(rng.uniform(0.55, 1.35))
            x = cx + rad * math.cos(ang)
            y = cy + rad * math.sin(ang)
            nodes.append({"id": f"n{nid}", "x": round(x, 6), "y": round(y, 6)})
            c_list.append(nid)
            nid += 1
        cluster_nodes.append(c_list)

    xy_arr = np.array([[n["x"], n["y"]] for n in nodes], dtype=float)

    def _order_ccw(v_indices: list[int]) -> list[str]:
        pts = xy_arr[v_indices]
        ctr = np.mean(pts, axis=0)
        angs = np.arctan2(pts[:, 1] - ctr[1], pts[:, 0] - ctr[0])
        order = np.argsort(angs, kind="mergesort")
        return [nodes[v_indices[i]]["id"] for i in order]

    def _is_non_degen_face(v_indices: list[int]) -> bool:
        pts = xy_arr[[nodes_idx_map[nid_s] for nid_s in _order_ccw(v_indices)]]
        if len(pts) < 3:
            return True
        area = 0.5 * abs(float(np.sum(pts[:, 0] * np.roll(pts[:, 1], -1) - pts[:, 1] * np.roll(pts[:, 0], -1))))
        if area <= 1e-4:
            return False
        return simple_ring_non_crossing(pts)

    nodes_idx_map = {n["id"]: idx for idx, n in enumerate(nodes)}
    hyperedges: list[dict] = []
    seen_sets: set[frozenset[int]] = set()
    e_idx = 0
    attempts = 0
    max_attempts = target_edges * 30

    while len(hyperedges) < target_edges and attempts < max_attempts:
        attempts += 1
        want_binary = (e_idx % 7 == 6)
        k = 2 if want_binary else int(rng.choice([3, 4, 4, 5]))
        # 75% intra-cluster (shared clusters), 25% cross-cluster / overlapping 0-shared
        if rng.random() < 0.75:
            c_idx = int(rng.integers(0, n_clusters))
            pool = cluster_nodes[c_idx]
            if len(pool) < k:
                continue
            chosen = rng.choice(pool, size=k, replace=False).tolist()
        else:
            c1 = int(rng.integers(0, n_clusters))
            c2 = (c1 + int(rng.integers(1, max(2, min(4, n_clusters))))) % n_clusters
            pool = cluster_nodes[c1] + cluster_nodes[c2]
            chosen = rng.choice(pool, size=k, replace=False).tolist()

        fset = frozenset(chosen)
        if fset in seen_sets:
            continue
        if k >= 3 and not _is_non_degen_face(chosen):
            continue
        seen_sets.add(fset)
        ordered_ids = [nodes[i]["id"] for i in chosen] if k == 2 else _order_ccw(chosen)
        hyperedges.append({"id": f"e{e_idx}", "nodes": ordered_ids})
        e_idx += 1

    return {"nodes": nodes, "hyperedges": hyperedges}


def resolve_or_create_input(
    dataset: str,
    out_root: Path,
    *,
    seed: int = 0,
) -> tuple[Path, dict, str]:
    if dataset in REAL_DATASETS:
        p = DATA_DIR / f"{dataset}.json"
        if not p.is_file():
            raise FileNotFoundError(f"Missing real dataset file: {p}")
        raw = json.loads(p.read_text(encoding="utf-8-sig"))
        return p, strip_to_clean_input(raw), sha256_file(p)

    if dataset.startswith("synth_e"):
        target_edges = int(dataset.removeprefix("synth_e"))
        inputs_dir = out_root / "_inputs"
        inputs_dir.mkdir(parents=True, exist_ok=True)
        p = inputs_dir / f"{dataset}.json"
        payload = generate_synthetic_scaling_dataset(target_edges=target_edges, seed=0)
        raw_text = json.dumps(payload, indent=2, ensure_ascii=False) + "\n"
        if not p.is_file() or p.read_text(encoding="utf-8") != raw_text:
            p.write_text(raw_text, encoding="utf-8")
        return p, strip_to_clean_input(payload), sha256_file(p)

    raise ValueError(f"Unknown dataset: {dataset!r}")


def load_milp_reference_bounds() -> dict[str, dict]:
    if not MILP_SUMMARY_PATH.is_file():
        return {}
    raw = json.loads(MILP_SUMMARY_PATH.read_text(encoding="utf-8-sig"))
    out: dict[str, dict] = {}
    for row in raw.get("rows", []):
        ds = str(row.get("dataset", ""))
        if not ds.startswith("organ_"):
            continue
        cond = str(row.get("condition", ""))
        entry = out.setdefault(
            ds,
            {
                "clique_lb": row.get("clique_lb"),
                "E": row.get("E"),
                "V": row.get("V"),
                "conditions": {},
            },
        )
        m = row.get("milp_metrics", {})
        entry["conditions"][cond] = {
            "lower_bound": row.get("lower_bound"),
            "milp_primal_ub": row.get("milp_primal_ub"),
            "solver_relative_gap": row.get("solver_relative_gap"),
            "used_layer_count": m.get("used_layer_count"),
            "pillar_length": m.get("pillar_length"),
            "pillar_penetration_count": m.get("pillar_penetration_count"),
            "proj35_4dir_mean_fp": m.get("proj35_4dir_mean_fp"),
            "elapsed_seconds": row.get("elapsed_seconds"),
        }
        # Prefer enh_cgl_g025_incl for primary K/B lower-bound comparison
        if cond == "enh_cgl_g025_incl":
            entry["primary_condition"] = cond
            entry["milp_K"] = m.get("used_layer_count")
            entry["milp_B"] = m.get("pillar_length")
            entry["milp_obj_lb"] = row.get("lower_bound")
            entry["milp_obj_ub"] = row.get("milp_primal_ub")
        elif cond == "enh_cgl_g025_proj4":
            entry["milp_proj4_K"] = m.get("used_layer_count")
            entry["milp_proj4_B"] = m.get("pillar_length")
            entry["milp_proj4_fp"] = m.get("proj35_4dir_mean_fp")
    return out


# ---------------------------------------------------------------------------
# Independent STRtree Verification
# ---------------------------------------------------------------------------

def independent_strtree_verify(layout: dict, ref_clean: dict) -> dict:
    """Independent Shapely STRtree verification of zero same-layer overlaps, valid faces, and preservation."""
    assert_preserved(ref_clean, strip_to_clean_input(layout))

    nodes = layout.get("nodes", [])
    edges = layout.get("hyperedges", [])
    nodes_by_id = {n["id"]: n for n in nodes}
    span = compute_xy_span_raw(layout)
    area_tol = compute_area_tolerance(layout, span=span)
    coord_tol = compute_coord_tolerance(layout, span=span)

    by_layer: dict[int, list[tuple[int, Polygon]]] = {}
    invalid_faces = 0
    pinched_faces = 0
    face_count = 0

    for ei, edge in enumerate(edges):
        if "layer" not in edge:
            raise ValueError(f"Edge {edge.get('id', ei)} missing 'layer'")
        raw_nodes = edge.get("nodes", [])
        if len(set(raw_nodes)) < 3:
            continue
        face_count += 1
        pinched, _ = detect_pinched_or_degenerate_ring(nodes_by_id, edge, coord_eps=coord_tol)
        if pinched:
            pinched_faces += 1
        pts = np.asarray(
            [(float(nodes_by_id[nid]["x"]), float(nodes_by_id[nid]["y"])) for nid in raw_nodes],
            dtype=float,
        )
        poly = Polygon(pts)
        p_area = float(poly.area) if (poly.is_valid and not poly.is_empty) else 0.0
        if pinched or (not poly.is_valid) or poly.is_empty or p_area <= area_tol or not simple_ring_non_crossing(pts):
            invalid_faces += 1
        if poly.is_valid and not poly.is_empty and p_area > area_tol:
            by_layer.setdefault(int(edge["layer"]), []).append((ei, poly))

    violations: list[tuple[int, int, int, float]] = []
    for layer, items in by_layer.items():
        if len(items) < 2:
            continue
        polys = np.asarray([p for _, p in items], dtype=object)
        left, right = STRtree(polys).query(polys, predicate="intersects")
        keep = left < right
        left, right = left[keep], right[keep]
        if len(left):
            areas = shapely.area(shapely.intersection(polys[left], polys[right]))
            for idx in np.flatnonzero(areas > area_tol):
                a = int(left[idx])
                b = int(right[idx])
                violations.append((layer, items[a][0], items[b][0], float(areas[idx])))

    passed = (invalid_faces == 0) and (pinched_faces == 0) and (len(violations) == 0)
    return {
        "passed": bool(passed),
        "face_count": int(face_count),
        "invalid_faces": int(invalid_faces),
        "pinched_faces": int(pinched_faces),
        "overlap_violation_count": int(len(violations)),
        "sample_violations": violations[:5],
        "area_tolerance": float(area_tol),
        "coord_tolerance": float(coord_tol),
    }


# ---------------------------------------------------------------------------
# Baseline Solvers (B1, B2, B3) & Co-Opt v2 / Ablations
# ---------------------------------------------------------------------------

def _greedy_first_fit_z(n_edges: int, overlaps: tuple[tuple[int, int], ...] | list[tuple[int, int]]) -> list[int]:
    adj: list[set[int]] = [set() for _ in range(n_edges)]
    for a, b in overlaps:
        if a != b:
            adj[a].add(b)
            adj[b].add(a)
    layers = [-1] * n_edges
    for u in range(n_edges):
        used = {layers[v] for v in adj[u] if layers[v] >= 0}
        c = 0
        while c in used:
            c += 1
        layers[u] = c
    return layers


def _make_c1_layer_config(seed: int, n_faces: int, z_budget_override: float | None = None) -> LayerConfig:
    if z_budget_override is not None:
        tb = float(z_budget_override)
    elif n_faces > 500:
        tb = 4.0
    elif n_faces > 150:
        tb = 3.0
    else:
        tb = 2.0
    iters = 8000 if n_faces > 500 else 15000
    return LayerConfig(
        method="anneal",
        objective="hybrid",
        alpha=0.25,
        gamma=0.25,
        penetration_mode="inclusive",
        proj_mode="4dir",
        proj_weight=1.0,
        z_align=True,
        reg=1e-5,
        seed=seed,
        max_iterations=iters,
        time_budget=tb,
    )


def _extract_overlaps_with_area_tol(payload: dict) -> tuple[tuple[int, int], ...]:
    """Extract overlapping face pairs using the unified span-normalized area tolerance."""
    nodes_by_id = {n["id"]: n for n in payload["nodes"]}
    area_tol = compute_area_tolerance(payload)
    polys: list[Polygon] = []
    eids: list[int] = []
    for ei, edge in enumerate(payload["hyperedges"]):
        if len(set(edge["nodes"])) < 3:
            continue
        p = Polygon([(float(nodes_by_id[u]["x"]), float(nodes_by_id[u]["y"])) for u in edge["nodes"]])
        if not p.is_valid:
            p = p.buffer(0)
        if p is not None and not p.is_empty and p.area > area_tol:
            polys.append(p)
            eids.append(ei)
    if len(polys) < 2:
        return ()
    arr = np.asarray(polys, dtype=object)
    left, right = STRtree(arr).query(arr, predicate="intersects")
    keep = left < right
    left, right = left[keep], right[keep]
    if not len(left):
        return ()
    areas = shapely.area(shapely.intersection(arr[left], arr[right]))
    hits = np.flatnonzero(areas > area_tol)
    pairs = sorted({(min(eids[int(left[k])], eids[int(right[k])]), max(eids[int(left[k])], eids[int(right[k])])) for k in hits})
    return tuple(pairs)


def _solve_b1_sfdp_greedy(
    clean_input: dict,
    *,
    seed: int,
) -> tuple[dict, dict]:
    prob = PolygonProblem(clean_input)
    t0 = time.perf_counter()
    xy_init_method = "hu-bipartite"
    fallback_note = None
    try:
        sfdp_exe = find_sfdp()
        xy_all, hu_meta = hu_layout(prob, seed=seed, representation="bipartite", executable=sfdp_exe)
        xy = np.asarray(xy_all[: prob.n], dtype=float)
    except Exception as exc:
        xy_init_method = "circular_fallback"
        fallback_note = f"sfdp failed: {exc}"
        angles = np.linspace(0.0, 2.0 * math.pi, prob.n, endpoint=False)
        xy = np.column_stack([np.cos(angles), np.sin(angles)])

    # Ensure simple non-crossing rings for every >=3-edge via safe_starrize + micro-repair if needed
    members = [m.copy() for m in prob.members]
    span = max(float(np.ptp(xy[:, 0])), float(np.ptp(xy[:, 1])), 1e-6) if len(xy) >= 2 else 1.0
    center = 0.5 * (xy.min(axis=0) + xy.max(axis=0)) if len(xy) else np.zeros(2)
    xy_norm = (xy - center) / span
    for fi in prob.faces:
        members[fi] = safe_starrize(members[fi], xy_norm, min_area=1e-12)
    xy_norm, members = _repair_any_invalid_faces(xy_norm, members, prob.faces, d_min=1.5e-3)
    xy_final = center + span * xy_norm
    xy_elapsed = time.perf_counter() - t0

    id_list = prob.ids
    xy_payload = {
        "nodes": [
            {**dict(n), "x": float(xy_final[i, 0]), "y": float(xy_final[i, 1])}
            for i, n in enumerate(clean_input["nodes"])
        ],
        "hyperedges": [
            {**dict(e), "nodes": [id_list[int(v)] for v in mem]}
            for e, mem in zip(clean_input["hyperedges"], members)
        ],
    }

    tz0 = time.perf_counter()
    overlaps = _extract_overlaps_with_area_tol(xy_payload)
    layers = _greedy_first_fit_z(len(xy_payload["hyperedges"]), overlaps)
    z_elapsed = time.perf_counter() - tz0

    final_layout = {
        "nodes": xy_payload["nodes"],
        "hyperedges": [
            {**e, "layer": int(l)} for e, l in zip(xy_payload["hyperedges"], layers)
        ],
    }
    meta = {
        "xy_init_used": xy_init_method,
        "fallback_note": fallback_note,
        "timing_s": {
            "init_s": 0.0,
            "xy_stage_s": round(xy_elapsed, 4),
            "z_stage_s": round(z_elapsed, 4),
            "solve_s": round(xy_elapsed + z_elapsed, 4),
        },
        "stop_reason": "completed",
    }
    return final_layout, meta


def _solve_b2_published(
    clean_input: dict,
    *,
    seed: int,
    compact_dll: Path | None,
) -> tuple[dict, dict]:
    n_faces = sum(1 for e in clean_input["hyperedges"] if len(set(e["nodes"])) >= 3)
    z_cfg = _make_c1_layer_config(seed=seed, n_faces=n_faces)
    backend = "native" if compact_dll is not None else "python"
    t0 = time.perf_counter()
    layout, report = solve_layers_compact(
        clean_input,
        z_cfg,
        backend=backend,
        native_library=compact_dll,
    )
    z_elapsed = time.perf_counter() - t0
    meta = {
        "xy_init_used": "input_published",
        "compact_backend": report.get("backend", backend),
        "timing_s": {
            "init_s": 0.0,
            "xy_stage_s": 0.0,
            "z_stage_s": round(z_elapsed, 4),
            "solve_s": round(z_elapsed, 4),
        },
        "stop_reason": report.get("stop_reason", "completed"),
        "z_iterations": report.get("iterations"),
    }
    return layout, meta


def _solve_b2_scratch(
    clean_input_path: Path,
    clean_input: dict,
    case_dir: Path,
    *,
    out_root: Path,
    mode: str,
    seed: int,
    compact_dll: Path | None,
    scratch_timeout_s: float,
) -> tuple[dict | None, dict]:
    n_faces = sum(1 for e in clean_input["hyperedges"] if len(set(e["nodes"])) >= 3)
    if n_faces <= 150:
        xy_iters, xy_cycles = 160, 2
    elif n_faces <= 400:
        xy_iters, xy_cycles = 100, 2
    else:
        xy_iters, xy_cycles = 60, 1

    try:
        sfdp_exe = find_sfdp()
        xy_init = "hu-clique" if mode == "paper" else "hu-bipartite"
    except Exception:
        sfdp_exe = None
        xy_init = "circular"

    xy_out = case_dir / "xy_layout.json"
    xy_rep = case_dir / "xy_report.json"
    xy_svg = case_dir / "xy_preview.svg"
    xy_html = case_dir / "xy_all_faces.html"
    cmd = [
        sys.executable,
        "-B",
        str(ROOT / "solve_polygon_layout.py"),
        str(clean_input_path),
        str(xy_out),
        "--mode",
        mode,
        "--initialization",
        xy_init,
        "--iterations",
        str(xy_iters),
        "--max-cycles",
        str(xy_cycles),
        "--seed",
        str(seed),
        "--report",
        str(xy_rep),
        "--preview",
        str(xy_svg),
        "--quality-preview",
        str(xy_html),
    ]
    if sfdp_exe and xy_init.startswith("hu-"):
        cmd.extend(["--sfdp", sfdp_exe])
    portable_cmd = _sanitize_cmd_for_log(cmd, fallback_base=out_root)

    env = os.environ.copy()
    env.update(THREAD_LIMITS)
    t0 = time.perf_counter()
    try:
        proc = subprocess.run(
            cmd,
            cwd=str(ROOT),
            env=env,
            capture_output=True,
            text=True,
            timeout=float(scratch_timeout_s),
        )
        xy_elapsed = time.perf_counter() - t0
    except subprocess.TimeoutExpired as exc:
        xy_elapsed = time.perf_counter() - t0
        (case_dir / "xy_stage.log").write_text(
            f"$ {' '.join(portable_cmd)}\n# TIMEOUT after {xy_elapsed:.2f}s (limit={scratch_timeout_s}s)\n",
            encoding="utf-8",
        )
        return None, {
            "status": "timeout",
            "error": f"solve_polygon_layout.py ({mode}) timed out after {scratch_timeout_s:.1f}s",
            "xy_init_used": xy_init,
            "commands": [portable_cmd],
            "timing_s": {
                "init_s": 0.0,
                "xy_stage_s": round(xy_elapsed, 4),
                "z_stage_s": 0.0,
                "solve_s": round(xy_elapsed, 4),
            },
            "stop_reason": "timeout",
        }

    (case_dir / "xy_stage.log").write_text(
        f"$ {' '.join(portable_cmd)}\n# exit={proc.returncode} elapsed_s={xy_elapsed:.3f}\n\n"
        f"--- STDOUT ---\n{proc.stdout}\n--- STDERR ---\n{proc.stderr}\n",
        encoding="utf-8",
    )
    if xy_rep.is_file():
        try:
            rep_obj = json.loads(xy_rep.read_text(encoding="utf-8-sig"))
            sanitized_rep = _sanitize_json_paths(rep_obj, fallback_base=out_root)
            xy_rep.write_text(
                json.dumps(sanitized_rep, indent=2, ensure_ascii=False) + "\n",
                encoding="utf-8",
            )
        except Exception:
            pass

    if proc.returncode != 0 or not xy_out.is_file():
        err_msg = (proc.stderr or proc.stdout or "").strip()[:400]
        return None, {
            "status": "failed",
            "error": f"solve_polygon_layout.py ({mode}) failed (exit={proc.returncode}): {err_msg}",
            "xy_init_used": xy_init,
            "commands": [portable_cmd],
            "timing_s": {
                "init_s": 0.0,
                "xy_stage_s": round(xy_elapsed, 4),
                "z_stage_s": 0.0,
                "solve_s": round(xy_elapsed, 4),
            },
            "stop_reason": f"exit_{proc.returncode}",
        }

    xy_payload = json.loads(xy_out.read_text(encoding="utf-8-sig"))
    z_cfg = _make_c1_layer_config(seed=seed, n_faces=n_faces)
    backend = "native" if compact_dll is not None else "python"
    tz0 = time.perf_counter()
    final_layout, z_report = solve_layers_compact(
        xy_payload,
        z_cfg,
        backend=backend,
        native_library=compact_dll,
    )
    z_elapsed = time.perf_counter() - tz0
    return final_layout, {
        "status": "ok",
        "xy_init_used": xy_init,
        "compact_backend": z_report.get("backend", backend),
        "commands": [portable_cmd],
        "timing_s": {
            "init_s": 0.0,
            "xy_stage_s": round(xy_elapsed, 4),
            "z_stage_s": round(z_elapsed, 4),
            "solve_s": round(xy_elapsed + z_elapsed, 4),
        },
        "stop_reason": z_report.get("stop_reason", "completed"),
        "z_iterations": z_report.get("iterations"),
    }


def _solve_b3_level(
    dataset: str,
    clean_input: dict,
    *,
    method_id: str,
    seed: int,
    compact_dll: Path | None,
) -> tuple[dict, dict]:
    level_dir_name = "L0_c2_fixed" if method_id == "B3_L0_c2" else "L1_mono_r10"
    ref_layout_path = OLD_LEVELS_ROOT / dataset / level_dir_name / "layout.json"
    if seed == 0 and ref_layout_path.is_file():
        ref_layout = json.loads(ref_layout_path.read_text(encoding="utf-8-sig"))
        ref_report_path = OLD_LEVELS_ROOT / dataset / level_dir_name / "report.json"
        ref_timing = {}
        if ref_report_path.is_file():
            try:
                rr = json.loads(ref_report_path.read_text(encoding="utf-8-sig"))
                if "timing" in rr:
                    ref_timing = rr["timing"]
                elif "repair" in rr:
                    ref_timing = {"xy_stage_s": rr["repair"].get("elapsed_seconds", 0.0)}
            except Exception:
                pass
        xy_ref_s = float(ref_timing.get("xy_stage_s", ref_timing.get("total_xy_seconds", 0.0)) or 0.0)
        z_ref_s = float(ref_timing.get("solver_seconds", 0.0) or 0.0)
        return ref_layout, {
            "source_mode": "reference_re_eval",
            "reference_layout_path": to_repo_rel_posix(ref_layout_path),
            "reference_layout_sha256": sha256_file(ref_layout_path),
            "timing_s": {
                "init_s": 0.0,
                "xy_stage_s": round(xy_ref_s, 4),
                "z_stage_s": round(z_ref_s, 4),
                "solve_s": round(xy_ref_s + z_ref_s, 4),
            },
            "stop_reason": "reference_loaded",
        }

    # Execute local_repair + C1 Z-solver
    n_faces = sum(1 for e in clean_input["hyperedges"] if len(set(e["nodes"])) >= 3)
    max_disp = None if method_id == "B3_L0_c2" else 0.10
    rcfg = RepairConfig(
        max_sweeps=6,
        time_budget=8.0,
        shape_tolerance=0.0,
        max_displacement_frac=max_disp,
    )
    t0 = time.perf_counter()
    repaired, repair_rep = repair_local_shapes(clean_input, rcfg)
    xy_elapsed = time.perf_counter() - t0

    z_cfg = _make_c1_layer_config(seed=seed, n_faces=n_faces)
    backend = "native" if compact_dll is not None else "python"
    tz0 = time.perf_counter()
    final_layout, z_report = solve_layers_compact(
        repaired,
        z_cfg,
        backend=backend,
        native_library=compact_dll,
    )
    z_elapsed = time.perf_counter() - tz0
    return final_layout, {
        "source_mode": "local_repair_executed",
        "repair_moves": repair_rep.get("accepted_moves"),
        "compact_backend": z_report.get("backend", backend),
        "timing_s": {
            "init_s": 0.0,
            "xy_stage_s": round(xy_elapsed, 4),
            "z_stage_s": round(z_elapsed, 4),
            "solve_s": round(xy_elapsed + z_elapsed, 4),
        },
        "stop_reason": z_report.get("stop_reason", "completed"),
    }


@contextmanager
def _disable_z_warmstart_ctx(enabled: bool):
    """Temporarily disable Z warm-start inside `coopt_v2` without editing `coopt_v2.py`."""
    if not enabled:
        yield
        return
    orig_solve = coopt_v2_mod._solve_z_with_warm_start
    orig_cand = coopt_v2_mod._run_z_warm_start_candidate

    def _fresh_only_solve(data, overlaps, prev_layers, z_cfg, native_library):
        return orig_solve(data, overlaps, None, z_cfg, native_library)

    def _no_warm_cand(*args, **kwargs):
        return None

    coopt_v2_mod._solve_z_with_warm_start = _fresh_only_solve
    coopt_v2_mod._run_z_warm_start_candidate = _no_warm_cand
    try:
        yield
    finally:
        coopt_v2_mod._solve_z_with_warm_start = orig_solve
        coopt_v2_mod._run_z_warm_start_candidate = orig_cand


def _build_coopt_config(method_id: str, *, seed: int, n_faces: int) -> tuple[CooptV2Config, bool]:
    """Return `(CooptV2Config, disable_z_warmstart)` for any Co-Opt v2 variant or ablation."""
    final_z_budget = 4.0 if n_faces <= 500 else 2.0
    final_z_iters = 15000 if n_faces <= 500 else 5000

    if method_id == "CoOpt_v2_ModeB":
        base = get_preset("mode_b_free_25d")
        return CooptV2Config(
            **{
                **asdict(base),
                "level_id": method_id,
                "seed": seed,
                "backend": "native",
                "final_z_budget": final_z_budget,
                "final_z_iters": final_z_iters,
            }
        ), False

    if method_id == "CoOpt_v2_ModeA_high":
        base = get_preset("mode_a_mu_high")
        return CooptV2Config(
            **{
                **asdict(base),
                "level_id": method_id,
                "seed": seed,
                "backend": "native",
                "final_z_budget": final_z_budget,
                "final_z_iters": final_z_iters,
            }
        ), False

    if method_id == "CoOpt_v2_ModeA_mu6":
        base = get_preset("mode_a_mu_mid")
        return CooptV2Config(
            **{
                **asdict(base),
                "level_id": method_id,
                "mu": 6.0,
                "max_disp_frac": 0.14,
                "seed": seed,
                "backend": "native",
                "final_z_budget": final_z_budget,
                "final_z_iters": final_z_iters,
            }
        ), False

    if method_id == "CoOpt_v2_ModeA_mid":
        base = get_preset("mode_a_mu_mid")
        return CooptV2Config(
            **{
                **asdict(base),
                "level_id": method_id,
                "seed": seed,
                "backend": "native",
                "final_z_budget": final_z_budget,
                "final_z_iters": final_z_iters,
            }
        ), False

    if method_id == "CoOpt_v2_ModeA_mu1":
        base = get_preset("mode_a_mu_mid")
        return CooptV2Config(
            **{
                **asdict(base),
                "level_id": method_id,
                "mu": 1.0,
                "max_disp_frac": 0.30,
                "seed": seed,
                "backend": "native",
                "final_z_budget": final_z_budget,
                "final_z_iters": final_z_iters,
            }
        ), False

    if method_id == "CoOpt_v2_ModeA_low":
        base = get_preset("mode_a_mu_low")
        return CooptV2Config(
            **{
                **asdict(base),
                "level_id": method_id,
                "seed": seed,
                "backend": "native",
                "final_z_budget": final_z_budget,
                "final_z_iters": final_z_iters,
            }
        ), False

    if method_id == "CoOpt_v2_ModeA_mu005":
        base = get_preset("mode_a_mu_low")
        return CooptV2Config(
            **{
                **asdict(base),
                "level_id": method_id,
                "mu": 0.05,
                "max_disp_frac": None,
                "seed": seed,
                "backend": "native",
                "final_z_budget": final_z_budget,
                "final_z_iters": final_z_iters,
            }
        ), False

    # 5 Ablations built on `mode_b_free_25d`
    base_b = get_preset("mode_b_free_25d")
    overrides: dict = {
        "level_id": method_id,
        "seed": seed,
        "backend": "native",
        "final_z_budget": final_z_budget,
        "final_z_iters": final_z_iters,
    }
    disable_warmstart = False
    if method_id == "ablation_no_multilevel":
        overrides["free_init"] = False
    elif method_id == "ablation_no_selective_0sh":
        overrides["w_sep"] = 0.0
        overrides["w_coh"] = 0.0
    elif method_id == "ablation_no_4dir_xy":
        overrides["w_proj"] = 0.0
    elif method_id == "ablation_no_fi_barrier":
        overrides["w_fi"] = 0.0
    elif method_id == "ablation_no_z_warmstart":
        disable_warmstart = True
    else:
        raise ValueError(f"Unknown Co-Opt v2 method/ablation: {method_id!r}")

    return CooptV2Config(**{**asdict(base_b), **overrides}), disable_warmstart


def _solve_coopt_method(
    clean_input: dict,
    *,
    method_id: str,
    seed: int,
    compact_dll: Path | None,
    coopt_dll: Path | None,
) -> tuple[dict, dict]:
    n_faces = sum(1 for e in clean_input["hyperedges"] if len(set(e["nodes"])) >= 3)
    cfg, disable_ws = _build_coopt_config(method_id, seed=seed, n_faces=n_faces)

    with _disable_z_warmstart_ctx(disable_ws):
        layout, report = run_coopt_v2(
            clean_input,
            clean_input,
            cfg,
            backend="native",
            native_library=compact_dll,
            coopt_library=coopt_dll,
            unified_eval="off",
        )
    tm = report["timing"]
    meta = {
        "coopt_settings": report["settings"],
        "xy_backend_used": report.get("xy_backend_used"),
        "final_z_source": report.get("final_z_source"),
        "init_selected": (report.get("init_selection") or {}).get("selected", "input"),
        "outer_cycles_completed": max(0, len(report.get("outer_history", [])) - 1),
        "disable_z_warmstart": disable_ws,
        "timing_s": {
            "init_s": round(float(tm.get("init_seconds", 0.0)), 4),
            "xy_stage_s": round(float(tm.get("xy_opt_seconds", 0.0)), 4),
            "z_stage_s": round(float(tm.get("inter_z_seconds", 0.0) + tm.get("final_z_seconds", 0.0)), 4),
            "solve_s": round(float(tm.get("solve_seconds", 0.0)), 4),
        },
        "stop_reason": "completed",
    }
    return layout, meta


# ---------------------------------------------------------------------------
# Case Execution & Unified Evaluation
# ---------------------------------------------------------------------------

def run_single_benchmark_case(
    dataset: str,
    method_id: str,
    seed: int,
    *,
    group_tag: str = "",
    out_root: Path,
    compact_dll: Path | None,
    coopt_dll: Path | None,
    milp_refs: dict[str, dict],
    scratch_timeout_s: float,
    overwrite: bool,
    skip_existing: bool,
) -> dict:
    case_dir = out_root / dataset / method_id / f"seed-{seed}"
    case_summary_path = case_dir / "case_summary.json"
    if skip_existing and case_summary_path.is_file():
        try:
            existing = json.loads(case_summary_path.read_text(encoding="utf-8-sig"))
            if existing.get("status") in ("ok", "timeout", "failed"):
                if group_tag and not existing.get("group_tag"):
                    existing["group_tag"] = group_tag
                return existing
        except Exception:
            pass

    if case_dir.exists() and any(case_dir.iterdir()):
        if not overwrite and not skip_existing:
            raise FileExistsError(f"Case dir already exists: {case_dir} (pass --overwrite or --skip-existing)")
        shutil.rmtree(case_dir)
    case_dir.mkdir(parents=True, exist_ok=True)

    input_path, clean_input, input_sha = resolve_or_create_input(dataset, out_root, seed=seed)
    clean_input_path = case_dir / "input_clean.json"
    clean_input_path.write_text(json.dumps(clean_input, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    ref_scales = compute_xy_scales(clean_input)
    t_case_start = time.perf_counter()
    layout: dict | None = None
    solver_meta: dict = {}

    try:
        if method_id == "B1_sfdp_greedy":
            layout, solver_meta = _solve_b1_sfdp_greedy(clean_input, seed=seed)
        elif method_id == "B2_published":
            layout, solver_meta = _solve_b2_published(clean_input, seed=seed, compact_dll=compact_dll)
        elif method_id in ("B2_scratch_paper", "B2_scratch_scalable"):
            mode = "paper" if method_id == "B2_scratch_paper" else "scalable"
            layout, solver_meta = _solve_b2_scratch(
                clean_input_path,
                clean_input,
                case_dir,
                out_root=out_root,
                mode=mode,
                seed=seed,
                compact_dll=compact_dll,
                scratch_timeout_s=scratch_timeout_s,
            )
        elif method_id in ("B3_L0_c2", "B3_L1_mono"):
            layout, solver_meta = _solve_b3_level(
                dataset,
                clean_input,
                method_id=method_id,
                seed=seed,
                compact_dll=compact_dll,
            )
        elif method_id.startswith("CoOpt_v2_") or method_id.startswith("ablation_"):
            layout, solver_meta = _solve_coopt_method(
                clean_input,
                method_id=method_id,
                seed=seed,
                compact_dll=compact_dll,
                coopt_dll=coopt_dll,
            )
        else:
            raise ValueError(f"Unsupported method_id: {method_id!r}")
    except Exception as exc:
        layout = None
        solver_meta = {
            "status": "failed",
            "error": f"{type(exc).__name__}: {exc}",
            "stop_reason": "exception",
        }

    solver_meta = _sanitize_json_paths(solver_meta, fallback_base=out_root)
    rel_input_path = to_repo_rel_posix(input_path, fallback_base=out_root)

    if layout is None:
        total_elapsed = time.perf_counter() - t_case_start
        raw_tm = dict(solver_meta.get("timing_s", {}))
        xy_s = float(raw_tm.get("xy_stage_s", 0.0) or 0.0)
        z_s = float(raw_tm.get("z_stage_s", 0.0) or 0.0)
        init_s = float(raw_tm.get("init_s", 0.0) or 0.0)
        solve_s = float(raw_tm.get("solve_s", init_s + xy_s + z_s) or 0.0)
        if solve_s <= 0.0 and total_elapsed > 0.0:
            solve_s = total_elapsed
        case_summary = {
            "dataset": dataset,
            "method_id": method_id,
            "seed": seed,
            "group_tag": group_tag,
            "status": solver_meta.get("status", "failed"),
            "error": solver_meta.get("error", "Solver produced no layout"),
            "stop_reason": solver_meta.get("stop_reason", "failed"),
            "git_commit": current_git_commit(),
            "input_path": rel_input_path,
            "input_sha256": input_sha,
            "timing_s": {
                "init_s": round(init_s, 4),
                "xy_stage_s": round(xy_s, 4),
                "z_stage_s": round(z_s, 4),
                "solve_s": round(solve_s, 4),
                "eval_s": 0.0,
                "total_s": round(total_elapsed, 4),
            },
            "solver_meta": solver_meta,
            "milp_reference": milp_refs.get(dataset),
        }
        case_summary_path.write_text(
            json.dumps(case_summary, indent=2, ensure_ascii=False) + "\n",
            encoding="utf-8",
        )
        return case_summary

    layout_path = case_dir / "layout.json"
    layout_path.write_text(
        json.dumps(layout, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )

    t_eval0 = time.perf_counter()
    eval_res = evaluate_layout_unified(
        layout,
        ref_payload=clean_input,
        dataset_name=dataset,
        method_id=method_id,
        fixed_z_step_world=ref_scales["z_step_world_core_q5_95"] if method_id == "B2_published" else None,
        fixed_norm_scale=ref_scales["core_span_q5_95"] if method_id == "B2_published" else None,
        fixed_center=ref_scales["core_center_q5_95"] if method_id == "B2_published" else None,
    )
    indep_verif = independent_strtree_verify(layout, clean_input)
    eval_elapsed = time.perf_counter() - t_eval0
    total_elapsed = time.perf_counter() - t_case_start

    all_ok = bool(eval_res["verification"]["all_valid"] and indep_verif["passed"])
    status = "ok" if all_ok else "invalid_layout"

    # Compute MILP gap for organ datasets
    milp_ref = milp_refs.get(dataset)
    milp_gap = None
    if milp_ref is not None:
        m3 = eval_res["metrics_3d"]
        milp_k = milp_ref.get("milp_K")
        milp_b = milp_ref.get("milp_B")
        clq_lb = milp_ref.get("clique_lb")
        milp_gap = {
            "clique_lb": clq_lb,
            "milp_K": milp_k,
            "milp_B": milp_b,
            "delta_K_vs_milp_K": (int(m3["K"]) - int(milp_k)) if milp_k is not None else None,
            "delta_K_vs_clique_lb": (int(m3["K"]) - int(clq_lb)) if clq_lb is not None else None,
            "delta_B_vs_milp_B": (float(m3["B"]) - float(milp_b)) if milp_b is not None else None,
        }

    raw_tm = dict(solver_meta.get("timing_s", {}))
    init_s = float(raw_tm.get("init_s", 0.0) or 0.0)
    xy_s = float(raw_tm.get("xy_stage_s", 0.0) or 0.0)
    z_s = float(raw_tm.get("z_stage_s", 0.0) or 0.0)
    solve_s = float(raw_tm["solve_s"]) if raw_tm.get("solve_s") is not None else (init_s + xy_s + z_s)
    timing_block = {
        "init_s": round(init_s, 4),
        "xy_stage_s": round(xy_s, 4),
        "z_stage_s": round(z_s, 4),
        "solve_s": round(solve_s, 4),
        "eval_s": round(eval_elapsed, 4),
        "total_s": round(total_elapsed, 4),
    }

    case_summary = {
        "dataset": dataset,
        "method_id": method_id,
        "seed": seed,
        "group_tag": group_tag,
        "status": status,
        "stop_reason": solver_meta.get("stop_reason", "completed"),
        "git_commit": current_git_commit(),
        "input_path": rel_input_path,
        "input_sha256": input_sha,
        "output_layout_path": to_repo_rel_posix(layout_path, fallback_base=out_root),
        "output_sha256": sha256_file(layout_path),
        "timing_s": timing_block,
        "solver_meta": solver_meta,
        "independent_verification": indep_verif,
        "milp_reference": milp_ref,
        "milp_gap": milp_gap,
        "evaluation": eval_res,
    }
    case_summary_path.write_text(
        json.dumps(case_summary, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return case_summary


# ---------------------------------------------------------------------------
# Case Matrix Planning
# ---------------------------------------------------------------------------

def build_case_plan(mode: str, *, seeds: list[int], datasets_filter: list[str] | None, methods_filter: list[str] | None) -> list[tuple[str, str, int, str]]:
    """Return list of `(dataset, method_id, seed, group_tag)`."""
    plan: list[tuple[str, str, int, str]] = []
    if mode == "smoke":
        plan = [
            ("organ_hematolymphoid", "B1_sfdp_greedy", 0, "main"),
            ("organ_hematolymphoid", "B2_published", 0, "main"),
            ("organ_hematolymphoid", "CoOpt_v2_ModeB", 0, "main"),
            ("organ_hematolymphoid", "CoOpt_v2_ModeA_mid", 0, "pareto"),
            ("organ_hematolymphoid", "ablation_no_multilevel", 0, "ablation"),
            ("synth_e40", "CoOpt_v2_ModeB", 0, "scaling"),
        ]
    elif mode == "full":
        small_multi = set(ORGAN_DATASETS)
        stochastic_multi = {"B1_sfdp_greedy", "CoOpt_v2_ModeB", "CoOpt_v2_ModeA_mid", "CoOpt_v2_ModeA_low"}
        # 1. Real datasets (10) x Main methods (9)
        for ds in REAL_DATASETS:
            ds_seeds = seeds if (ds in small_multi and len(seeds) > 1) else [seeds[0]]
            for m_id in MAIN_METHODS:
                m_seeds = ds_seeds if (m_id in stochastic_multi and ds in small_multi) else [ds_seeds[0]]
                for sd in m_seeds:
                    plan.append((ds, m_id, sd, "main"))

        # 2. Synthetic scaling series (4 sizes x 5 representative methods)
        scaling_methods = ("B1_sfdp_greedy", "B2_published", "B2_scratch_scalable", "CoOpt_v2_ModeA_mid", "CoOpt_v2_ModeB")
        for ds in SYNTH_DATASETS:
            for m_id in scaling_methods:
                plan.append((ds, m_id, seeds[0], "scaling"))

        # 3. Pareto mu-sweep extra points on selected datasets
        seen_keys = {(d, m, s) for d, m, s, _ in plan}
        for ds in PARETO_DATASETS:
            for m_id in PARETO_METHODS:
                if (ds, m_id, seeds[0]) not in seen_keys:
                    plan.append((ds, m_id, seeds[0], "pareto"))
                    seen_keys.add((ds, m_id, seeds[0]))

        # 4. 5 Ablations on marseille_fixed & dblp_tvcg
        for ds in ABLATION_DATASETS:
            for m_id in ABLATION_METHODS:
                if (ds, m_id, seeds[0]) not in seen_keys:
                    plan.append((ds, m_id, seeds[0], "ablation"))
                    seen_keys.add((ds, m_id, seeds[0]))
    elif mode == "custom":
        d_list = datasets_filter or list(REAL_DATASETS)
        m_list = methods_filter or list(MAIN_METHODS)
        for ds in d_list:
            for m_id in m_list:
                for sd in seeds:
                    plan.append((ds, m_id, sd, "custom"))
    else:
        raise ValueError(f"Unsupported mode: {mode!r}")

    if datasets_filter:
        dset = set(datasets_filter)
        plan = [item for item in plan if item[0] in dset]
    if methods_filter:
        mset = set(methods_filter)
        plan = [item for item in plan if item[1] in mset]
    return plan


def OLD_LEVELS_ROOT_DATASETS() -> set[str]:
    return {"marseille_fixed", "cleaned_masuta_separated", "dblp_tvcg", "dblp_tpami_2020"}


# ---------------------------------------------------------------------------
# Summary & Manifest Writers
# ---------------------------------------------------------------------------

def _extract_flat_row(c: dict) -> dict:
    tm = c.get("timing_s", {})
    sm = c.get("solver_meta", {})
    init_s = tm.get("init_s")
    xy_s = tm.get("xy_stage_s")
    z_s = tm.get("z_stage_s")
    solve_s = tm.get("solve_s")
    if solve_s is None and (xy_s is not None or z_s is not None or init_s is not None):
        solve_s = round(float(init_s or 0.0) + float(xy_s or 0.0) + float(z_s or 0.0), 4)
    base = {
        "dataset": c["dataset"],
        "method_id": c["method_id"],
        "seed": c["seed"],
        "group_tag": c.get("group_tag", ""),
        "status": c["status"],
        "stop_reason": c.get("stop_reason", ""),
        "xy_backend_used": sm.get("xy_backend_used", ""),
        "solve_s": solve_s,
        "eval_s": tm.get("eval_s"),
        "total_s": tm.get("total_s"),
        "init_s": init_s,
        "xy_stage_s": xy_s,
        "z_stage_s": z_s,
        "error": c.get("error", ""),
    }
    if "evaluation" not in c:
        return base
    ev = c["evaluation"]
    m3 = ev["metrics_3d"]
    m2 = ev["metrics_2d_shape"]
    mm = ev["metrics_mental_map"]
    bd = ev["bounds_diagnosis"]
    bs = bd["summary"]
    iv = c.get("independent_verification", {})
    mg = c.get("milp_gap") or {}
    base.update({
        "V": bd["graph_counts"]["node_count"],
        "E": bd["graph_counts"]["hyperedge_count"],
        "faces": bd["graph_counts"]["face_hyperedge_count"],
        "K": m3["K"],
        "B": m3["B"],
        "P_inclusive": m3["P_inclusive"],
        "P_strict": m3["P_strict"],
        "overlaps_total": m3["overlaps_total"],
        "overlaps_0_shared": m3["overlaps_0_shared"],
        "overlaps_ge1_shared": m3["overlaps_ge1_shared"],
        "xy_omega_ge1": bs.get("xy_omega_ge1"),
        "xy_dsatur_K_ge1": bs.get("xy_dsatur_K_ge1"),
        "topo_omega_ge3": bs.get("topo_omega_ge3"),
        "bundle_lower_bound": bs.get("bundle_lower_bound"),
        "combined_topo_lower_bound": bs.get("combined_topo_lower_bound"),
        "proj4_span_mean_fp": m3["proj4_span_mean_fp"],
        "proj4_median_edge_mean_fp": m3["proj4_median_edge_mean_fp"],
        "proj4_core_q5_95_mean_fp": m3["proj4_core_q5_95_mean_fp"],
        "proj4_span_mean_tp": m3["proj4_span_mean_tp"],
        "regularity_mean": m2["regularity_mean"],
        "concave_faces": m2["concave_faces"],
        "false_inclusion_contains": m2["false_inclusion_contains"],
        "false_inclusion_covers": m2["false_inclusion_covers"],
        "knn5_preservation": mm.get("knn5_preservation"),
        "knn10_preservation": mm.get("knn10_preservation"),
        "mean_disp_norm": mm.get("mean_disp_norm"),
        "max_disp_norm": mm.get("max_disp_norm"),
        "procrustes_residual": mm.get("procrustes_residual"),
        "all_valid": ev["verification"]["all_valid"],
        "overlap_violation_count": iv.get("overlap_violation_count"),
        "invalid_faces": iv.get("invalid_faces"),
        "pinched_faces": iv.get("pinched_faces"),
        "milp_K": mg.get("milp_K"),
        "milp_B": mg.get("milp_B"),
        "delta_K_vs_milp_K": mg.get("delta_K_vs_milp_K"),
    })
    return base


def _aggregate_dataset_method_rows(flat_rows: list[dict]) -> list[dict]:
    """Aggregate metrics per `(dataset, method_id)` using median across OK seeds."""
    grouped: dict[tuple[str, str], list[dict]] = {}
    order: list[tuple[str, str]] = []
    for r in flat_rows:
        key = (r["dataset"], r["method_id"])
        if key not in grouped:
            grouped[key] = []
            order.append(key)
        grouped[key].append(r)

    timing_keys = ("solve_s", "eval_s", "total_s", "init_s", "xy_stage_s", "z_stage_s")
    metric_keys = (
        "K", "B", "P_inclusive", "overlaps_total", "overlaps_0_shared",
        "proj4_span_mean_fp", "proj4_median_edge_mean_fp", "proj4_core_q5_95_mean_fp",
        "false_inclusion_covers", "regularity_mean", "knn5_preservation", "mean_disp_norm",
    )
    out: list[dict] = []
    for key in order:
        ds, m_id = key
        rows = grouped[key]
        ok_rows = [r for r in rows if r.get("status") == "ok"]
        timeout_cnt = sum(1 for r in rows if r.get("status") == "timeout")
        failed_cnt = sum(1 for r in rows if r.get("status") not in ("ok", "timeout"))
        src = ok_rows if ok_rows else rows
        entry: dict = {
            "dataset": ds,
            "method_id": m_id,
            "seeds_total": len(rows),
            "seeds_ok": len(ok_rows),
            "seeds_timeout": timeout_cnt,
            "seeds_failed": failed_cnt,
            "status": "ok" if ok_rows else rows[0].get("status", "failed"),
        }
        for tk in timing_keys:
            vals = [float(r[tk]) for r in src if r.get(tk) is not None]
            entry[tk] = round(float(np.median(vals)), 4) if vals else None
        for mk in metric_keys:
            vals = [float(r[mk]) for r in ok_rows if r.get(mk) is not None]
            entry[mk] = round(float(np.median(vals)), 4) if vals else None
        out.append(entry)
    return out


def _fmt_sec(val: float | None) -> str:
    return f"{float(val):.2f}" if val is not None else "—"


def write_outputs(
    *,
    out_root: Path,
    cases: list[dict],
    manifest: dict,
) -> None:
    out_root.mkdir(parents=True, exist_ok=True)
    flat_rows = [_extract_flat_row(c) for c in cases]
    aggregated_rows = _aggregate_dataset_method_rows(flat_rows)
    ok_cases = [r for r in flat_rows if r["status"] == "ok"]
    viol_cases = [
        r for r in ok_cases
        if (r.get("overlap_violation_count") or 0) != 0
        or (r.get("invalid_faces") or 0) != 0
        or (r.get("pinched_faces") or 0) != 0
        or not r.get("all_valid")
    ]

    summary_json = {
        "experiment_id": "free_xy_coopt_01_benchmark",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "manifest": manifest,
        "counts": {
            "total_cases": len(cases),
            "ok_cases": len(ok_cases),
            "timeout_cases": sum(1 for r in flat_rows if r["status"] == "timeout"),
            "failed_cases": sum(1 for r in flat_rows if r["status"] not in ("ok", "timeout")),
            "all_valid_and_zero_violation": len(viol_cases) == 0,
            "violation_cases": len(viol_cases),
        },
        "aggregated_rows": aggregated_rows,
        "flat_rows": flat_rows,
        "cases": cases,
    }
    (out_root / "benchmark_summary.json").write_text(
        json.dumps(summary_json, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )

    csv_cols = [
        "dataset", "method_id", "seed", "group_tag", "status", "stop_reason", "xy_backend_used",
        "V", "E", "faces", "solve_s", "eval_s", "total_s", "init_s", "xy_stage_s", "z_stage_s",
        "K", "B", "P_inclusive", "P_strict", "overlaps_total", "overlaps_0_shared",
        "xy_omega_ge1", "topo_omega_ge3", "bundle_lower_bound", "combined_topo_lower_bound",
        "proj4_span_mean_fp", "proj4_median_edge_mean_fp", "proj4_core_q5_95_mean_fp",
        "regularity_mean", "concave_faces", "false_inclusion_contains", "false_inclusion_covers",
        "knn5_preservation", "knn10_preservation", "mean_disp_norm", "max_disp_norm",
        "procrustes_residual", "all_valid", "overlap_violation_count", "invalid_faces", "pinched_faces",
        "milp_K", "milp_B", "delta_K_vs_milp_K", "error",
    ]
    with (out_root / "benchmark_summary.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=csv_cols, extrasaction="ignore")
        w.writeheader()
        for r in flat_rows:
            w.writerow(r)

    md_lines = [
        "# Phase 3 Unified Benchmark Summary (`free_xy_coopt_01`)",
        "",
        f"- Generated UTC: `{summary_json['generated_utc']}`",
        f"- Git commit: `{manifest['git_commit']}`",
        f"- Total cases: `{len(cases)}` (OK: `{len(ok_cases)}`, Timeout: `{summary_json['counts']['timeout_cases']}`, Failed: `{summary_json['counts']['failed_cases']}`)",
        f"- `STRtree` violations / invalid / pinched across all OK cases: `{len(viol_cases)}`",
        "",
        "## Aggregated Summary by `(dataset, method)` (Median across OK seeds)",
        "",
        "| Dataset | Method | OK/All | solve_s | eval_s | total_s | init/xy/z(s) | K | B | P(z) | 0-Sh | 4D-FP(Core) | FI(Cov) | Reg | kNN5 |",
        "| --- | --- | :---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for a in aggregated_rows:
        bd_s = f"{_fmt_sec(a.get('init_s'))}/{_fmt_sec(a.get('xy_stage_s'))}/{_fmt_sec(a.get('z_stage_s'))}"
        if a["seeds_ok"] == 0:
            md_lines.append(
                f"| `{a['dataset']}` | `{a['method_id']}` | 0/{a['seeds_total']} | "
                f"{_fmt_sec(a.get('solve_s'))} | {_fmt_sec(a.get('eval_s'))} | {_fmt_sec(a.get('total_s'))} | "
                f"{bd_s} | — | — | — | — | — | — | — | — |"
            )
            continue
        knn_s = f"{a['knn5_preservation']:.3f}" if a.get("knn5_preservation") is not None else "—"
        md_lines.append(
            f"| `{a['dataset']}` | `{a['method_id']}` | {a['seeds_ok']}/{a['seeds_total']} | "
            f"{_fmt_sec(a.get('solve_s'))} | {_fmt_sec(a.get('eval_s'))} | {_fmt_sec(a.get('total_s'))} | {bd_s} | "
            f"{a['K']:.1f} | {a['B']:.0f} | {a['P_inclusive']:.1f} | {a['overlaps_0_shared']:.1f} | "
            f"{a['proj4_core_q5_95_mean_fp']:.2f} | {a['false_inclusion_covers']:.1f} | "
            f"{a['regularity_mean']:.3f} | {knn_s} |"
        )

    md_lines.extend([
        "",
        "## Per-Case Results",
        "",
        "| Dataset | Method | Seed | Status | solve_s | eval_s | total_s | init/xy/z(s) | K | B | P(z) | 0-Sh | 4D-FP(Span/Med/Core) | FI(Cov) | Reg | kNN5 | Valid |",
        "| --- | --- | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | :---: |",
    ])
    for r in flat_rows:
        bd_s = f"{_fmt_sec(r.get('init_s'))}/{_fmt_sec(r.get('xy_stage_s'))}/{_fmt_sec(r.get('z_stage_s'))}"
        if r["status"] != "ok":
            md_lines.append(
                f"| `{r['dataset']}` | `{r['method_id']}` | {r['seed']} | {r['status']} | "
                f"{_fmt_sec(r.get('solve_s'))} | {_fmt_sec(r.get('eval_s'))} | {_fmt_sec(r.get('total_s'))} | {bd_s} | "
                f"— | — | — | — | — | — | — | — | {r.get('error', '')[:45]} |"
            )
            continue
        fp_str = f"{r['proj4_span_mean_fp']}/{r['proj4_median_edge_mean_fp']}/{r['proj4_core_q5_95_mean_fp']}"
        knn_s = f"{r['knn5_preservation']:.3f}" if r.get("knn5_preservation") is not None else "—"
        is_valid = bool(
            r["all_valid"]
            and (r["overlap_violation_count"] == 0)
            and ((r.get("invalid_faces") or 0) == 0)
            and ((r.get("pinched_faces") or 0) == 0)
        )
        md_lines.append(
            f"| `{r['dataset']}` | `{r['method_id']}` | {r['seed']} | ok | "
            f"{_fmt_sec(r.get('solve_s'))} | {_fmt_sec(r.get('eval_s'))} | {_fmt_sec(r.get('total_s'))} | {bd_s} | "
            f"{r['K']} | {r['B']:.0f} | {r['P_inclusive']} | {r['overlaps_0_shared']} | {fp_str} | "
            f"{r['false_inclusion_covers']} | {r['regularity_mean']:.3f} | {knn_s} | "
            f"{'PASS' if is_valid else 'FAIL'} |"
        )
    (out_root / "benchmark_summary.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")
    (out_root / "manifest.json").write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mode", choices=("full", "smoke", "custom"), default="full")
    p.add_argument("--datasets", nargs="+", default=None)
    p.add_argument("--methods", nargs="+", default=None)
    p.add_argument("--seeds", nargs="+", type=int, default=[0])
    p.add_argument("--output-root", "--output-dir", dest="output_root", type=Path, default=DEFAULT_OUT_ROOT)
    p.add_argument("--scratch-timeout", type=float, default=25.0)
    p.add_argument("--time-budget-total", type=float, default=3600.0)
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--skip-existing", action="store_true")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    t_all0 = time.perf_counter()

    compact_dll = resolve_compact_dll()
    coopt_dll = resolve_coopt_library()
    if coopt_dll is None:
        load_coopt_library(auto_build=True)
        coopt_dll = resolve_coopt_library()

    milp_refs = load_milp_reference_bounds()
    plan = build_case_plan(
        args.mode,
        seeds=args.seeds,
        datasets_filter=args.datasets,
        methods_filter=args.methods,
    )

    input_hashes: dict[str, str] = {}
    for ds in sorted({d for d, _, _, _ in plan}):
        _, _, sha = resolve_or_create_input(ds, args.output_root)
        input_hashes[ds] = sha

    cases: list[dict] = []
    budget_exceeded = False
    for idx, (ds, method_id, seed, group_tag) in enumerate(plan, 1):
        elapsed_so_far = time.perf_counter() - t_all0
        if elapsed_so_far > args.time_budget_total:
            budget_exceeded = True
            print(
                f"[benchmark] Global budget reached ({elapsed_so_far:.1f}s > {args.time_budget_total:.1f}s); stopping at {idx-1}/{len(plan)}.",
                flush=True,
            )
            break

        print(f"[{idx}/{len(plan)}] {ds} | {method_id} | seed={seed} ({group_tag}) ...", flush=True)
        res = run_single_benchmark_case(
            ds,
            method_id,
            seed,
            group_tag=group_tag,
            out_root=args.output_root,
            compact_dll=compact_dll,
            coopt_dll=coopt_dll,
            milp_refs=milp_refs,
            scratch_timeout_s=args.scratch_timeout,
            overwrite=args.overwrite,
            skip_existing=args.skip_existing,
        )
        res["group_tag"] = group_tag
        cases.append(res)
        if res["status"] == "ok":
            m3 = res["evaluation"]["metrics_3d"]
            m2 = res["evaluation"]["metrics_2d_shape"]
            mm = res["evaluation"]["metrics_mental_map"]
            print(
                f"  -> OK solve={res['timing_s']['solve_s']:.2f}s eval={res['timing_s']['eval_s']:.2f}s "
                f"total={res['timing_s']['total_s']:.2f}s K={m3['K']} B={m3['B']:.0f} "
                f"P={m3['P_inclusive']} ov0={m3['overlaps_0_shared']} FP4(core)={m3['proj4_core_q5_95_mean_fp']:.1f} "
                f"FI={m2['false_inclusion_covers']} kNN5={mm.get('knn5_preservation')} viol={res['independent_verification']['overlap_violation_count']}",
                flush=True,
            )
        else:
            print(f"  -> {res['status'].upper()} ({res.get('error', '')[:120]})", flush=True)

    total_wall_s = time.perf_counter() - t_all0
    manifest = {
        "experiment_id": "free_xy_coopt_01_benchmark",
        "mode": args.mode,
        "git_commit": current_git_commit(),
        "git_dirty": current_git_dirty(),
        "python": to_repo_rel_posix(sys.executable),
        "compact_dll": to_repo_rel_posix(compact_dll) if compact_dll else None,
        "coopt_dll": to_repo_rel_posix(coopt_dll) if coopt_dll else None,
        "thread_limits": THREAD_LIMITS,
        "seeds": args.seeds,
        "scratch_timeout_s": args.scratch_timeout,
        "time_budget_total_s": args.time_budget_total,
        "planned_cases": len(plan),
        "executed_cases": len(cases),
        "stop_reason": "global_time_budget" if budget_exceeded else "completed",
        "total_wall_seconds": round(total_wall_s, 3),
        "input_sha256": input_hashes,
        "milp_summary_sha256": sha256_file(MILP_SUMMARY_PATH) if MILP_SUMMARY_PATH.is_file() else None,
    }
    write_outputs(out_root=args.output_root, cases=cases, manifest=manifest)
    print(f"[benchmark] Completed {len(cases)}/{len(plan)} cases in {total_wall_s:.2f}s -> {args.output_root}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
