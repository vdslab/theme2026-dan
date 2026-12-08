#!/usr/bin/env python3
"""Unified XY-constraint spectrum evaluation & visual comparison gallery builder.

Evaluates all available coordinate-constraint levels across 4 benchmark datasets:
  - cleaned_masuta_separated  (anonymized in all public plots & captures)
  - marseille_fixed
  - dblp_tpami_2020
  - dblp_tvcg

Discovers layouts under:
  - Reference baseline: `results/experiments/visnotes_final_bench_01/cases/<ds>/proj35_4dir_w10/seed-0/layout.json`
  - Constraint spectrum: `results/experiments/visnotes_xy_constraint_study_01/levels/<ds>/<level_id>/layout.json`

Computes 4 metric families per (dataset, level):
  1. 3D layered metrics: K, B, P(z) (inclusive & strict), |C|, |C_0-shared|,
     4-Dir Mean/Max FP and Mean TP (el=35 deg, az in {45,135,225,315}).
  2. 2D polygon shape metrics: mean/median/max regularity ratio, concave face count,
     <15 deg acute-angle face & corner counts, min-angle median/min,
     non-member false inclusion (`contains` & `covers`), min vertex distance, xy_span.
  3. Mental-map preservation (vs. raw_baseline): max/mean normalized XY displacement,
     k-NN preservation rate (k=5, 10), Procrustes disparity residual.
  4. Independent STRtree verification: same-layer overlap violations (must be 0),
     invalid/self-intersecting faces (must be 0), vertex & membership preservation.

Outputs:
  - results/experiments/visnotes_xy_constraint_study_01/spectrum_summary.{json,csv,md}
  - results/experiments/visnotes_xy_constraint_study_01/figures/
      1. spectrum_overview_masuta.png
      2. spectrum_1hop_masuta.png
      3. spectrum_overview_tpami_marseille.png
      4. spectrum_pareto_frontier.png (IEEE VGTC full-width 7.16")

Never overwrites original data, existing viewer JSONs, or past experiment outputs.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import csv
from datetime import datetime, timezone
import hashlib
from itertools import groupby
import json
import math
from pathlib import Path
import re
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as MplPolygon
import numpy as np
from PIL import Image
from scipy.spatial import cKDTree, procrustes
import shapely
from shapely import STRtree
from shapely.affinity import affine_transform
from shapely.geometry import Point, Polygon

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_c2_repair_01.local_repair import (
    interior_min_angle_degrees,
    simple_ring_non_crossing,
)
from experiments.visnotes_visual_refresh_01.build_overall_visual_comparison import capture_batch
from solve_polygon_layout import PolygonProblem, face_metrics, signed_area

BENCH_CASES_DIR = ROOT / "results" / "experiments" / "visnotes_final_bench_01" / "cases"
STUDY_DIR = ROOT / "results" / "experiments" / "visnotes_xy_constraint_study_01"
LEVELS_DIR = STUDY_DIR / "levels"
CAPTURE_SCRIPT = ROOT / "experiments" / "visnotes_revision_01" / "render" / "capture_viewer_screenshot.mjs"

AREA_TOLERANCE = 1e-9
PROJ_AREA_EPS = 1e-12
AZIMUTHS_4DIR = (45, 135, 225, 315)
PAD_NORM = 0.02

DATASETS: tuple[dict[str, object], ...] = (
    {"name": "cleaned_masuta_separated", "display": "Masuta-Sep (Anon.)", "anonymize": True},
    {"name": "marseille_fixed", "display": "Marseille", "anonymize": False},
    {"name": "dblp_tpami_2020", "display": "IEEE TPAMI-20", "anonymize": False},
    {"name": "dblp_tvcg", "display": "DBLP TVCG", "anonymize": False},
)

LEVEL_SPECS: tuple[dict[str, str], ...] = (
    {"id": "raw_baseline", "short": "Raw", "group": "Baseline", "label": "Raw Baseline"},
    {"id": "L0_c2_fixed", "short": "L0 (C2-Fix)", "group": "L0", "label": "L0: Fixed C2"},
    {"id": "L05_packed", "short": "L0.5 (Pack)", "group": "L0.5", "label": "L0.5: Rigid Pack"},
    {"id": "L1_mono_r03", "short": "L1 (r=0.03)", "group": "L1", "label": "L1: Mono C2+ (r=0.03)"},
    {"id": "L1_mono_r06", "short": "L1 (r=0.06)", "group": "L1", "label": "L1: Mono C2+ (r=0.06)"},
    {"id": "L1_mono_r10", "short": "L1 (r=0.10)", "group": "L1", "label": "L1: Mono C2+ (r=0.10)"},
    {"id": "L2_coopt_mu_high", "short": "L2 (μ-High)", "group": "L2", "label": "L2: Co-Opt (μ-High)"},
    {"id": "L2_coopt_mu_mid", "short": "L2 (μ-Mid)", "group": "L2", "label": "L2: Co-Opt (μ-Mid)"},
    {"id": "L2_coopt_mu_low", "short": "L2 (μ-Low)", "group": "L2", "label": "L2: Co-Opt (μ-Low)"},
    {"id": "L3_free_25d", "short": "L3 (Free 2.5D)", "group": "L3", "label": "L3: Free 2.5D Co-Design"},
)
LEVEL_META = {spec["id"]: spec for spec in LEVEL_SPECS}

OKABE_ITO_12 = [
    "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#6A3D9A",
    "#B2182B", "#1B9E77", "#7570B3", "#A6761D", "#33A02C",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def rel_path(path: Path) -> str:
    resolved = path.resolve()
    try:
        return resolved.relative_to(ROOT.resolve()).as_posix()
    except ValueError:
        return resolved.as_posix()


def natural_key(val: object) -> tuple:
    parts = re.split(r"(\d+)", str(val))
    return tuple(int(p) if p.isdigit() else p.lower() for p in parts)


def edge_ring_coords(nodes_by_id: dict, edge: dict) -> list[tuple[float, float]]:
    ring = [
        pt
        for pt, _ in groupby(
            (float(nodes_by_id[u]["x"]), float(nodes_by_id[u]["y"]))
            for u in edge["nodes"]
        )
    ]
    if len(ring) > 1 and ring[-1] == ring[0]:
        ring.pop()
    return ring


def all_interior_angles_degrees(pts: np.ndarray) -> np.ndarray:
    ring = pts
    if len(ring) < 3:
        return np.array([], dtype=np.float64)
    if signed_area(ring) < 0:
        ring = ring[::-1]
    prev_pts = np.roll(ring, 1, axis=0)
    next_pts = np.roll(ring, -1, axis=0)
    v_prev = prev_pts - ring
    v_next = next_pts - ring
    len_prev = np.linalg.norm(v_prev, axis=1)
    len_next = np.linalg.norm(v_next, axis=1)
    if np.min(len_prev) <= 1e-12 or np.min(len_next) <= 1e-12:
        return np.zeros(len(ring), dtype=np.float64)
    ang_next = np.arctan2(v_next[:, 1], v_next[:, 0])
    ang_prev = np.arctan2(v_prev[:, 1], v_prev[:, 0])
    interior = np.mod(ang_prev - ang_next, 2.0 * math.pi)
    interior = np.where(interior <= 1e-12, 2.0 * math.pi, interior)
    return np.degrees(interior)


def compute_knn_preservation(xy_ref: np.ndarray, xy_cur: np.ndarray, ks: tuple[int, ...] = (5, 10)) -> dict[str, float]:
    n = len(xy_ref)
    if n <= 1:
        return {f"knn{k}": 1.0 for k in ks}
    max_k = min(max(ks), n - 1)
    tree_ref = cKDTree(xy_ref)
    tree_cur = cKDTree(xy_cur)
    _, idx_ref = tree_ref.query(xy_ref, k=max_k + 1)
    _, idx_cur = tree_cur.query(xy_cur, k=max_k + 1)
    out = {}
    for k in ks:
        kk = min(k, n - 1)
        if kk <= 0:
            out[f"knn{k}"] = 1.0
            continue
        scores = []
        for i in range(n):
            ref_nb = [j for j in idx_ref[i] if j != i][:kk]
            cur_nb = set(j for j in idx_cur[i] if j != i)
            cur_nb_top = set([j for j in idx_cur[i] if j != i][:kk])
            scores.append(len(set(ref_nb) & cur_nb_top) / kk)
        out[f"knn{k}"] = round(float(np.mean(scores)), 4)
    return out


def compute_procrustes_residual(xy_ref: np.ndarray, xy_cur: np.ndarray) -> float:
    if len(xy_ref) < 3:
        return 0.0
    if float(np.ptp(xy_ref)) <= 1e-12 or float(np.ptp(xy_cur)) <= 1e-12:
        return 0.0
    _, _, disparity = procrustes(xy_ref, xy_cur)
    return round(float(disparity), 6)


def compute_4dir_fp_tp(payload: dict, elevation: float = 35.0) -> dict:
    """Exact 4-direction orthographic projection FP/TP separation (el=35 deg, z=0.01)."""
    nodes = payload["nodes"]
    edges = payload["hyperedges"]
    xy = {n["id"]: (float(n["x"]), float(n["y"])) for n in nodes}
    pts = np.asarray(list(xy.values()), dtype=float)
    center = (pts.max(axis=0) + pts.min(axis=0)) / 2.0
    span = float(max(np.ptp(pts, axis=0))) or 1.0
    norm_xy = {nid: ((x - center[0]) / span, (y - center[1]) / span) for nid, (x, y) in xy.items()}

    levels = [int(e["layer"]) for e in edges]
    bottom = min(levels) if levels else 0

    faces: list[tuple[int, Polygon]] = []
    member_sets: list[set] = []
    for idx, edge in enumerate(edges):
        mset = set(edge["nodes"])
        member_sets.append(mset)
        if len(mset) < 3:
            continue
        ring = [pt for pt, _ in groupby(norm_xy[nid] for nid in edge["nodes"])]
        if ring and ring[-1] == ring[0]:
            ring.pop()
        if len(set(ring)) < 3:
            continue
        poly = Polygon(ring)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly is not None and not poly.is_empty and poly.area > 0.0:
            faces.append((idx, poly))

    n_faces = len(faces)
    if n_faces < 2:
        return {"mean_fp": 0.0, "max_fp": 0, "mean_tp": 0.0, "per_dir": {}}

    a_idx, b_idx = np.triu_indices(n_faces, k=1)
    truth = np.array(
        [bool(member_sets[faces[i][0]] & member_sets[faces[j][0]]) for i, j in zip(a_idx, b_idx)],
        dtype=bool,
    )

    pitch = math.radians(elevation)
    z_step_proj = math.cos(pitch) * 0.01
    fps, tps = [], []
    per_dir = {}
    for az in AZIMUTHS_4DIR:
        yaw = math.radians(float(az))
        a = -math.sin(yaw)
        b = math.cos(yaw)
        d = -math.cos(yaw) * math.sin(pitch)
        e = -math.sin(yaw) * math.sin(pitch)
        projected = [
            affine_transform(poly, [a, b, d, e, 0.0, (levels[idx] - bottom) * z_step_proj])
            for idx, poly in faces
        ]
        shapes = np.asarray(projected, dtype=object)
        overlap = np.zeros((n_faces, n_faces), dtype=bool)
        left, right = STRtree(shapes).query(shapes, predicate="intersects")
        keep = left < right
        left, right = left[keep], right[keep]
        if len(left):
            inter = shapely.intersection(shapes[left], shapes[right])
            overlap[left, right] = shapely.area(inter) > PROJ_AREA_EPS
        hit = overlap[a_idx, b_idx]
        tp = int(np.count_nonzero(hit & truth))
        fp = int(np.count_nonzero(hit & ~truth))
        per_dir[f"az{az}"] = {"fp": fp, "tp": tp}
        fps.append(fp)
        tps.append(tp)

    return {
        "mean_fp": round(float(np.mean(fps)), 2),
        "max_fp": int(np.max(fps)),
        "mean_tp": round(float(np.mean(tps)), 2),
        "per_dir": per_dir,
    }


def evaluate_layout(
    dataset_name: str,
    level_id: str,
    layout_path: Path,
    ref_payload: dict,
) -> dict:
    """Compute all 3D, 2D shape, mental-map, and independent STRtree checks for one layout."""
    payload = json.loads(layout_path.read_text(encoding="utf-8-sig"))
    nodes = payload["nodes"]
    edges = payload["hyperedges"]
    nodes_by_id = {n["id"]: n for n in nodes}

    # --- Structural integrity vs reference ---
    ref_node_ids = [n["id"] for n in ref_payload["nodes"]]
    cur_node_ids = [n["id"] for n in nodes]
    node_ids_ok = set(ref_node_ids) == set(cur_node_ids) and len(ref_node_ids) == len(cur_node_ids)
    ref_edge_members = {e["id"]: frozenset(e["nodes"]) for e in ref_payload["hyperedges"]}
    cur_edge_members = {e["id"]: frozenset(e["nodes"]) for e in edges}
    memberships_ok = ref_edge_members == cur_edge_members

    # --- Coordinate arrays aligned by reference node order ---
    xy_ref = np.array([[float(n["x"]), float(n["y"])] for n in ref_payload["nodes"]], dtype=np.float64)
    xy_cur = np.array([[float(nodes_by_id[nid]["x"]), float(nodes_by_id[nid]["y"])] for nid in ref_node_ids], dtype=np.float64)

    ref_span = float(max(np.ptp(xy_ref[:, 0]), np.ptp(xy_ref[:, 1]))) or 1.0
    cur_span = float(max(np.ptp(xy_cur[:, 0]), np.ptp(xy_cur[:, 1]))) or 1.0

    # Min pairwise vertex distance via cKDTree
    if len(xy_cur) >= 2:
        dists, _ = cKDTree(xy_cur).query(xy_cur, k=2)
        min_vertex_dist = float(np.min(dists[:, 1]))
    else:
        min_vertex_dist = 0.0

    # --- Independent Shapely polygon build + validity / self-intersection check ---
    valid_faces: list[tuple[int, Polygon, set]] = []
    invalid_or_self_crossing = 0
    for idx, edge in enumerate(edges):
        mset = set(edge["nodes"])
        if len(mset) < 3:
            continue
        ring = edge_ring_coords(nodes_by_id, edge)
        if len(ring) < 3:
            invalid_or_self_crossing += 1
            continue
        pts_arr = np.asarray(ring, dtype=np.float64)
        poly = Polygon(ring)
        is_simple = bool(poly.is_valid and not poly.is_empty and poly.area > AREA_TOLERANCE and simple_ring_non_crossing(pts_arr))
        if not is_simple:
            invalid_or_self_crossing += 1
            repaired = poly.buffer(0)
            if repaired is not None and not repaired.is_empty and repaired.area > AREA_TOLERANCE:
                valid_faces.append((idx, repaired, mset))
        else:
            valid_faces.append((idx, poly, mset))

    # --- Independent STRtree overlaps (total, 0-shared, same-layer violations) ---
    levels = [int(e["layer"]) for e in edges]
    k_layers = len(set(levels))
    total_overlaps = 0
    zero_shared_overlaps = 0
    same_layer_violations = 0
    if len(valid_faces) >= 2:
        shapes = np.asarray([p for _, p, _ in valid_faces], dtype=object)
        left, right = STRtree(shapes).query(shapes, predicate="intersects")
        keep = left < right
        left, right = left[keep], right[keep]
        if len(left):
            areas = shapely.area(shapely.intersection(shapes[left], shapes[right]))
            hits = np.flatnonzero(areas > AREA_TOLERANCE)
            total_overlaps = int(len(hits))
            for k in hits:
                fi = valid_faces[int(left[k])]
                fj = valid_faces[int(right[k])]
                if not (fi[2] & fj[2]):
                    zero_shared_overlaps += 1
                if levels[fi[0]] == levels[fj[0]]:
                    same_layer_violations += 1

    # --- Pillar length B and Pillar Penetration P(z) via STRtree ---
    incident: dict[object, list[int]] = defaultdict(list)
    for idx, edge in enumerate(edges):
        for u in set(edge["nodes"]):
            incident[u].append(idx)

    pillar_length_b = 0
    p_inclusive = 0
    p_strict = 0
    face_tree = STRtree([p for _, p, _ in valid_faces]) if valid_faces else None
    for node in nodes:
        vid = node["id"]
        inc = incident.get(vid, [])
        if len(inc) < 2:
            continue
        zs = [levels[i] for i in inc]
        lo, hi = min(zs), max(zs)
        span = hi - lo
        pillar_length_b += span
        if span > 0 and face_tree is not None:
            inc_set = set(inc)
            for pos in face_tree.query(Point(float(node["x"]), float(node["y"])), predicate="within"):
                f_idx = valid_faces[int(pos)][0]
                if f_idx in inc_set:
                    continue
                fz = levels[f_idx]
                if lo <= fz <= hi:
                    p_inclusive += 1
                    if lo < fz < hi:
                        p_strict += 1

    # --- Non-member False Inclusion (both `contains` and `covers`) ---
    fi_contains = 0
    fi_covers = 0
    if valid_faces and nodes:
        pts_geom = [Point(float(n["x"]), float(n["y"])) for n in nodes]
        pt_tree = STRtree(pts_geom)
        polys_only = [p for _, p, _ in valid_faces]
        for pred_name in ("contains", "covers"):
            pairs = set()
            q = pt_tree.query(polys_only, predicate=pred_name)
            if q.size > 0:
                for p_idx, n_idx in q.T:
                    nid = nodes[int(n_idx)]["id"]
                    if nid not in valid_faces[int(p_idx)][2]:
                        pairs.add((valid_faces[int(p_idx)][0], nid))
            if pred_name == "contains":
                fi_contains = len(pairs)
            else:
                fi_covers = len(pairs)

    # --- 2D Shape Quality (regularity ratio, concavity, acute angles) ---
    prob = PolygonProblem(payload)
    fmetrics = face_metrics(prob, prob.initial, reorder=False)
    regs = [float(f["regularity_ratio"]) for f in fmetrics]
    concave_count = sum(1 for f in fmetrics if float(f["hull_deficit"]) > 1e-6)

    min_angles = []
    acute_lt15_faces = 0
    acute_lt15_corners = 0
    for f_idx in prob.faces:
        pts_face = prob.initial[prob.members[f_idx]]
        angs = all_interior_angles_degrees(pts_face)
        if len(angs):
            m_ang = float(np.min(angs))
            min_angles.append(m_ang)
            n_ac = int(np.count_nonzero(angs < 15.0))
            if n_ac > 0:
                acute_lt15_faces += 1
                acute_lt15_corners += n_ac

    # --- 4-Dir Projection FP/TP ---
    proj4 = compute_4dir_fp_tp(payload, elevation=35.0)

    # --- Mental-Map Preservation vs raw_baseline ---
    disp_vec = np.linalg.norm(xy_cur - xy_ref, axis=1) / ref_span
    knn = compute_knn_preservation(xy_ref, xy_cur, ks=(5, 10))
    proc_res = compute_procrustes_residual(xy_ref, xy_cur)

    meta = LEVEL_META.get(level_id, {"short": level_id, "group": level_id, "label": level_id})
    return {
        "dataset": dataset_name,
        "level_id": level_id,
        "level_short": meta["short"],
        "level_group": meta["group"],
        "level_label": meta["label"],
        "source_path": rel_path(layout_path),
        "source_sha256": sha256_file(layout_path),
        "metrics_3d": {
            "K": k_layers,
            "B": pillar_length_b,
            "P_inclusive": p_inclusive,
            "P_strict": p_strict,
            "overlaps_total": total_overlaps,
            "overlaps_0_shared": zero_shared_overlaps,
            "proj4_mean_fp": proj4["mean_fp"],
            "proj4_max_fp": proj4["max_fp"],
            "proj4_mean_tp": proj4["mean_tp"],
        },
        "metrics_2d_shape": {
            "face_count": len(fmetrics),
            "regularity_mean": round(float(np.mean(regs)), 4) if regs else 1.0,
            "regularity_median": round(float(np.median(regs)), 4) if regs else 1.0,
            "regularity_max": round(float(np.max(regs)), 4) if regs else 1.0,
            "concave_faces": concave_count,
            "acute_lt15_faces": acute_lt15_faces,
            "acute_lt15_corners": acute_lt15_corners,
            "min_angle_median_deg": round(float(np.median(min_angles)), 2) if min_angles else 0.0,
            "min_angle_min_deg": round(float(np.min(min_angles)), 2) if min_angles else 0.0,
            "false_inclusion_contains": fi_contains,
            "false_inclusion_covers": fi_covers,
            "min_vertex_distance": round(min_vertex_dist, 6),
            "xy_span": round(cur_span, 4),
        },
        "metrics_mental_map": {
            "max_disp_norm": round(float(np.max(disp_vec)), 5),
            "mean_disp_norm": round(float(np.mean(disp_vec)), 5),
            "p95_disp_norm": round(float(np.percentile(disp_vec, 95)), 5),
            "knn5_preservation": knn["knn5"],
            "knn10_preservation": knn["knn10"],
            "procrustes_residual": proc_res,
        },
        "verification": {
            "same_layer_overlap_violations": same_layer_violations,
            "invalid_or_self_intersecting_faces": invalid_or_self_crossing,
            "node_ids_preserved": node_ids_ok,
            "memberships_preserved": memberships_ok,
            "all_valid": bool(
                same_layer_violations == 0
                and invalid_or_self_crossing == 0
                and node_ids_ok
                and memberships_ok
            ),
        },
    }


def discover_and_evaluate(out_dir: Path) -> list[dict]:
    records: list[dict] = []
    for ds_spec in DATASETS:
        ds = str(ds_spec["name"])
        base_path = BENCH_CASES_DIR / ds / "proj35_4dir_w10" / "seed-0" / "layout.json"
        if not base_path.exists():
            raise FileNotFoundError(f"Missing baseline layout: {base_path}")
        ref_payload = json.loads(base_path.read_text(encoding="utf-8-sig"))

        # Always evaluate raw_baseline
        print(f"Evaluating {ds} / raw_baseline ...", flush=True)
        records.append(evaluate_layout(ds, "raw_baseline", base_path, ref_payload))

        # Discover all generated levels in canonical order, plus any extra dirs
        ds_dir = LEVELS_DIR / ds
        if not ds_dir.exists():
            continue
        known_ids = [s["id"] for s in LEVEL_SPECS if s["id"] != "raw_baseline"]
        extra_ids = sorted(
            p.name for p in ds_dir.iterdir()
            if p.is_dir() and p.name not in known_ids and (p / "layout.json").exists()
        )
        for lid in known_ids + extra_ids:
            lp = ds_dir / lid / "layout.json"
            if lp.exists():
                print(f"Evaluating {ds} / {lid} ...", flush=True)
                records.append(evaluate_layout(ds, lid, lp, ref_payload))
    return records


def write_summary_files(records: list[dict], out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    payload = {
        "experiment_id": "visnotes_xy_constraint_study_01",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "datasets": [d["name"] for d in DATASETS],
        "record_count": len(records),
        "records": records,
    }
    (out_dir / "spectrum_summary.json").write_text(
        json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    # Flat CSV
    csv_cols = [
        "dataset", "level_id", "level_short", "K", "B", "P_inclusive", "P_strict",
        "overlaps_total", "overlaps_0_shared", "proj4_mean_fp", "proj4_max_fp", "proj4_mean_tp",
        "regularity_mean", "regularity_max", "concave_faces", "acute_lt15_faces", "acute_lt15_corners",
        "min_angle_median_deg", "min_angle_min_deg", "false_inclusion_contains", "false_inclusion_covers",
        "min_vertex_distance", "xy_span", "max_disp_norm", "mean_disp_norm",
        "knn5_preservation", "knn10_preservation", "procrustes_residual",
        "same_layer_overlap_violations", "invalid_or_self_intersecting_faces", "all_valid",
    ]
    with (out_dir / "spectrum_summary.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=csv_cols)
        w.writeheader()
        for r in records:
            row = {
                "dataset": r["dataset"],
                "level_id": r["level_id"],
                "level_short": r["level_short"],
                **r["metrics_3d"],
                **{k: r["metrics_2d_shape"][k] for k in (
                    "regularity_mean", "regularity_max", "concave_faces", "acute_lt15_faces",
                    "acute_lt15_corners", "min_angle_median_deg", "min_angle_min_deg",
                    "false_inclusion_contains", "false_inclusion_covers", "min_vertex_distance", "xy_span",
                )},
                **{k: r["metrics_mental_map"][k] for k in (
                    "max_disp_norm", "mean_disp_norm", "knn5_preservation", "knn10_preservation", "procrustes_residual",
                )},
                "same_layer_overlap_violations": r["verification"]["same_layer_overlap_violations"],
                "invalid_or_self_intersecting_faces": r["verification"]["invalid_or_self_intersecting_faces"],
                "all_valid": r["verification"]["all_valid"],
            }
            w.writerow(row)

    # Markdown summary table
    lines = [
        "# XY Coordinate-Constraint Spectrum — Unified Pareto Comparison",
        "",
        f"- Generated (UTC): `{payload['generated_utc']}`",
        f"- Records evaluated: `{len(records)}`",
        "",
    ]
    by_ds: dict[str, list[dict]] = defaultdict(list)
    for r in records:
        by_ds[r["dataset"]].append(r)

    for ds_spec in DATASETS:
        ds = str(ds_spec["name"])
        rows = by_ds.get(ds, [])
        lines.append(f"## `{ds}` ({ds_spec['display']})")
        lines.append("")
        lines.append(
            "| Level | K | B | P(z) | 0-Sh Ov | 4-Dir FP (Mean/Max) | Mean TP | Reg (Mean/Max) | Concave | <15° Faces | MinAng (Med/Min) | FI (Cont/Cov) | MinDist | Disp (Mean/Max) | k-NN (5/10) | Procrustes | Valid |"
        )
        lines.append(
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |"
        )
        for r in rows:
            m3 = r["metrics_3d"]
            m2 = r["metrics_2d_shape"]
            mm = r["metrics_mental_map"]
            v = r["verification"]
            ok = "PASS" if v["all_valid"] else f"FAIL({v['same_layer_overlap_violations']}/{v['invalid_or_self_intersecting_faces']})"
            lines.append(
                f"| `{r['level_id']}` | {m3['K']} | {m3['B']:,} | {m3['P_inclusive']:,} | {m3['overlaps_0_shared']:,} | "
                f"{m3['proj4_mean_fp']:.1f}/{m3['proj4_max_fp']} | {m3['proj4_mean_tp']:.1f} | "
                f"{m2['regularity_mean']:.2f}/{m2['regularity_max']:.1f} | {m2['concave_faces']} | {m2['acute_lt15_faces']} | "
                f"{m2['min_angle_median_deg']:.1f}°/{m2['min_angle_min_deg']:.1f}° | "
                f"{m2['false_inclusion_contains']}/{m2['false_inclusion_covers']} | {m2['min_vertex_distance']:.4f} | "
                f"{mm['mean_disp_norm']:.3f}/{mm['max_disp_norm']:.3f} | {mm['knn5_preservation']:.3f}/{mm['knn10_preservation']:.3f} | "
                f"{mm['procrustes_residual']:.4f} | {ok} |"
            )
        lines.append("")

    (out_dir / "spectrum_summary.md").write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote spectrum_summary.{{json,csv,md}} in {rel_path(out_dir)}")


# =============================================================================
# 2. Three.js 2x DPR Captures (via sanctioned capture_viewer_screenshot.mjs)
# =============================================================================

def run_capture(
    layout_path: Path,
    out_png: Path,
    *,
    vertex: str | None = None,
    width: int = 760,
    height: int = 600,
    dpr: float = 2.0,
    anonymize: bool = False,
    az: float = 45.0,
    el: float = 35.0,
) -> Path:
    cmd = [
        "node",
        str(CAPTURE_SCRIPT),
        "--a", str(layout_path),
        "--single",
        "--out", str(out_png),
        "--vertex", "none" if vertex is None else str(vertex),
        "--theme", "light",
        "--style", "focus",
        "--az", str(az),
        "--el", str(el),
        "--width", str(width),
        "--height", str(height),
        "--dpr", str(dpr),
        "--chromeless",
    ]
    if vertex is not None:
        cmd.extend(["--focuszoom", "1"])
    if anonymize:
        cmd.append("--anonymize")
    out_png.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(cmd, cwd=str(ROOT), check=True)
    im = Image.open(out_png).convert("RGB")
    arr = np.asarray(im, dtype=np.float32)
    non_bg = float(np.mean(np.max(np.abs(arr - np.array([248.0, 250.0, 252.0])), axis=-1) > 8.0))
    if non_bg < 0.002:
        raise RuntimeError(f"Captured screenshot appears blank: {out_png}")
    return out_png


def pick_best_l1(rows_by_id: dict[str, dict]) -> dict | None:
    cands = [rows_by_id[k] for k in ("L1_mono_r10", "L1_mono_r06", "L1_mono_r03") if k in rows_by_id]
    if not cands:
        return None
    # Prefer valid layout with lowest K, then lowest P, then best regularity
    valid = [c for c in cands if c["verification"]["all_valid"]] or cands
    return min(valid, key=lambda c: (c["metrics_3d"]["K"], c["metrics_3d"]["P_inclusive"], c["metrics_2d_shape"]["regularity_mean"]))


def pick_representative_levels(rows_by_id: dict[str, dict], want_five: bool = True) -> list[dict]:
    """Pick clean progression Raw/L0 -> L0.5 -> L1(best) -> L2(mid) -> L3."""
    picked: list[dict] = []
    # Slot 1: L0 if present, else raw_baseline
    first = rows_by_id.get("L0_c2_fixed") or rows_by_id.get("raw_baseline")
    if first:
        picked.append(first)
    # Slot 2: L0.5 packed
    if want_five and "L05_packed" in rows_by_id:
        picked.append(rows_by_id["L05_packed"])
    # Slot 3: best L1
    best_l1 = pick_best_l1(rows_by_id)
    if best_l1:
        picked.append(best_l1)
    # Slot 4: L2 mid (or high/low fallback)
    l2 = rows_by_id.get("L2_coopt_mu_mid") or rows_by_id.get("L2_coopt_mu_low") or rows_by_id.get("L2_coopt_mu_high")
    if l2:
        picked.append(l2)
    # Slot 5: L3 free 2.5D
    if "L3_free_25d" in rows_by_id:
        picked.append(rows_by_id["L3_free_25d"])
    return picked


def draw_1hop_2d(ax, layout_path: Path, hub_id: int) -> dict:
    """Draw crisp 2D 1-hop planar view with viewer-matching 12-color edge-ID lock."""
    payload = json.loads(layout_path.read_text(encoding="utf-8-sig"))
    nodes_by_id = {n["id"]: n for n in payload["nodes"]}
    edges = payload["hyperedges"]

    focus_edges = [e for e in edges if hub_id in e["nodes"]]
    focus_sorted = sorted(focus_edges, key=lambda e: (-len(set(e["nodes"])), natural_key(e["id"])))
    focus_colors = {e["id"]: OKABE_ITO_12[i % len(OKABE_ITO_12)] for i, e in enumerate(focus_sorted)}
    focus_ids = set(focus_colors)
    nbr_verts = {u for e in focus_edges for u in e["nodes"]}

    all_xs = [float(n["x"]) for n in payload["nodes"]]
    all_ys = [float(n["y"]) for n in payload["nodes"]]
    xy_span = max(max(all_xs) - min(all_xs), max(all_ys) - min(all_ys)) or 1.0
    pad = PAD_NORM * xy_span

    fxs = [float(nodes_by_id[u]["x"]) for u in nbr_verts]
    fys = [float(nodes_by_id[u]["y"]) for u in nbr_verts]
    f_minx, f_maxx = min(fxs), max(fxs)
    f_miny, f_maxy = min(fys), max(fys)

    ctx_edges = []
    for e in edges:
        if e["id"] in focus_ids:
            continue
        if any(u in nbr_verts for u in e["nodes"]):
            ctx_edges.append(e)
            continue
        exs = [float(nodes_by_id[u]["x"]) for u in e["nodes"]]
        eys = [float(nodes_by_id[u]["y"]) for u in e["nodes"]]
        if max(exs) >= f_minx - pad and min(exs) <= f_maxx + pad and max(eys) >= f_miny - pad and min(eys) <= f_maxy + pad:
            ctx_edges.append(e)

    ax.set_facecolor("#f8fafc")
    for e in ctx_edges:
        pts = edge_ring_coords(nodes_by_id, e)
        if len(pts) >= 3:
            ax.add_patch(MplPolygon(pts, closed=True, facecolor="#94a3b8", edgecolor="none", alpha=0.07, zorder=2))
            ax.add_patch(MplPolygon(pts, closed=True, facecolor="none", edgecolor="#64748b", alpha=0.28, linewidth=0.55, zorder=2))
        elif len(pts) == 2:
            ax.plot([pts[0][0], pts[1][0]], [pts[0][1], pts[1][1]], color="#64748b", alpha=0.28, lw=0.7, zorder=2)

    for e in focus_sorted:
        col = focus_colors[e["id"]]
        pts = edge_ring_coords(nodes_by_id, e)
        if len(pts) >= 3:
            ax.add_patch(MplPolygon(pts, closed=True, facecolor=col, edgecolor="none", alpha=0.22, zorder=4))
            ax.add_patch(MplPolygon(pts, closed=True, facecolor="none", edgecolor=col, alpha=0.92, linewidth=1.2, zorder=5))
        elif len(pts) == 2:
            ax.plot([pts[0][0], pts[1][0]], [pts[0][1], pts[1][1]], color=col, alpha=0.95, lw=1.8, zorder=5)

    hx, hy = float(nodes_by_id[hub_id]["x"]), float(nodes_by_id[hub_id]["y"])
    ax.scatter([hx], [hy], s=54, c="#ffffff", zorder=8)
    ax.scatter([hx], [hy], s=30, c="#be123c", zorder=9)
    ax.scatter([hx], [hy], s=7, c="#ffffff", zorder=10)

    box_span = max(f_maxx - f_minx, f_maxy - f_miny, 1e-4)
    margin = box_span * 0.12
    cx, cy = 0.5 * (f_minx + f_maxx), 0.5 * (f_miny + f_maxy)
    half = 0.5 * box_span + margin
    ax.set_xlim(cx - half, cx + half)
    ax.set_ylim(cy - half, cy + half)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])

    flayers = [int(e["layer"]) for e in focus_edges]
    span = max(flayers) - min(flayers) if flayers else 0
    return {"degree": len(focus_edges), "span": span, "lo": min(flayers), "hi": max(flayers)}


# =============================================================================
# 3. Four Publication-Grade Gallery & Pareto Figures
# =============================================================================

def _badge(ax, text: str, bg: str) -> None:
    ax.text(
        0.025,
        0.96,
        text,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=7.8,
        fontweight="bold",
        color="#ffffff",
        bbox=dict(boxstyle="round,pad=0.24", facecolor=bg, edgecolor="none", alpha=0.92),
    )


def layout_counts(layout_path: Path) -> tuple[int, int]:
    payload = json.loads(layout_path.read_text(encoding="utf-8-sig"))
    return len(payload["nodes"]), len(payload["hyperedges"])


def build_masuta_1hop_figure(
    masuta_levels: list[dict],
    cap_dir: Path,
    fig_dir: Path,
    palette_badge: dict[str, str],
) -> Path:
    """Render Masuta-Sep V90 & V180 1-hop 2D+3D gallery with ?lang=en & ?anonymize=1."""
    hub_specs = [
        (90, "V_90 (High-degree hub)"),
        (180, "V_180 (Medium-degree hub)"),
    ]
    # Batch-capture all 3D shots with ?lang=en so right-side span brackets render in English ("span X")
    batch_specs = []
    for hid, _ in hub_specs:
        for rec in masuta_levels:
            shot = cap_dir / f"masuta_v{hid}_{rec['level_id']}.png"
            batch_specs.append(
                {
                    "id": f"masuta_v{hid}_{rec['level_id']}",
                    "version": "after",
                    "layout_a": ROOT / rec["source_path"],
                    "params": {
                        "theme": "light",
                        "style": "focus",
                        "vertex": str(hid),
                        "focuszoom": "1",
                        "chromeless": "1",
                        "cues": "1",
                        "az": "45",
                        "el": "35",
                        "anonymize": "1",
                        "lang": "en",
                    },
                    "width": 760,
                    "height": 600,
                    "dpr": 2,
                    "out": shot,
                }
            )
    capture_batch(batch_specs)

    n_c = len(masuta_levels)
    plt.rcParams.update({"font.family": "DejaVu Sans"})
    fig = plt.figure(figsize=(3.25 * n_c + 0.85, 11.4), dpi=220, facecolor="#ffffff")
    gs = fig.add_gridspec(4, n_c, height_ratios=[0.78, 1.0, 0.78, 1.0], wspace=0.055, hspace=0.22, left=0.055, right=0.985, top=0.91, bottom=0.04)
    fig.text(
        0.5, 0.975,
        "Masuta-Sep (Anonymized) — 1-Hop 2D + 3D Comparison Across XY-Constraint Levels",
        ha="center", va="top", fontsize=13.0, fontweight="bold", color="#0f172a",
    )
    row_labels = ["V_90\nPlanar 2D", "V_90\n2.5D Three.js", "V_180\nPlanar 2D", "V_180\n2.5D Three.js"]
    deg_by_hub: dict[int, int] = {}
    for h_i, (hid, _) in enumerate(hub_specs):
        r2d = h_i * 2
        r3d = h_i * 2 + 1
        for c_i, rec in enumerate(masuta_levels):
            lp = ROOT / rec["source_path"]
            bcol = palette_badge.get(rec["level_group"], "#0f766e")

            ax2 = fig.add_subplot(gs[r2d, c_i])
            hinfo = draw_1hop_2d(ax2, lp, hid)
            deg_by_hub[hid] = hinfo["degree"]
            for sp in ax2.spines.values():
                sp.set_edgecolor("#cbd5e1")
                sp.set_linewidth(0.9)
            if r2d == 0:
                ax2.set_title(f"{rec['level_short']}", fontsize=9.2, fontweight="bold", color="#0f172a", pad=5)
            ax2.set_xlabel(f"Span={hinfo['span']} (L{hinfo['lo']}–L{hinfo['hi']})", fontsize=7.6, color="#334155", labelpad=3)
            if c_i == 0:
                ax2.set_ylabel(row_labels[r2d], fontsize=8.5, fontweight="bold", color="#0f172a", labelpad=6)

            shot = cap_dir / f"masuta_v{hid}_{rec['level_id']}.png"
            ax3 = fig.add_subplot(gs[r3d, c_i])
            ax3.imshow(Image.open(shot).convert("RGB"))
            ax3.set_xticks([]); ax3.set_yticks([])
            for sp in ax3.spines.values():
                sp.set_edgecolor(bcol)
                sp.set_linewidth(1.25 if c_i >= 2 else 0.95)
            if c_i == 0:
                ax3.set_ylabel(row_labels[r3d], fontsize=8.5, fontweight="bold", color="#0f172a", labelpad=6)
            m3 = rec["metrics_3d"]
            m2 = rec["metrics_2d_shape"]
            ax3.set_xlabel(f"K={m3['K']} · Reg={m2['regularity_mean']:.2f} · P={m3['P_inclusive']:,}", fontsize=7.5, color="#334155", labelpad=3)

    fig.text(
        0.5, 0.942,
        f"Top pair: high-degree hub V_90 (deg = {deg_by_hub.get(90, 29)}) · Bottom pair: medium-degree hub V_180 (deg = {deg_by_hub.get(180, 7)}) · Matched Okabe-Ito 12-color edge-ID lock",
        ha="center", va="top", fontsize=8.8, color="#475569",
    )
    p2 = fig_dir / "spectrum_1hop_masuta.png"
    fig.savefig(p2, dpi=220, facecolor="#ffffff")
    plt.close(fig)
    return p2


def build_tpami_marseille_figure(
    by_ds: dict[str, dict[str, dict]],
    cap_dir: Path,
    fig_dir: Path,
    palette_badge: dict[str, str],
    reuse_captures: bool = False,
) -> Path:
    """Render IEEE TPAMI-20 & Marseille cross-dataset gallery with dynamically read V/E counts."""
    cross_specs = [
        ("dblp_tpami_2020", "IEEE TPAMI-20"),
        ("marseille_fixed", "Marseille"),
    ]
    row_picks = [pick_representative_levels(by_ds[ds], want_five=False) for ds, _ in cross_specs]
    max_cols = max(len(p) for p in row_picks)
    plt.rcParams.update({"font.family": "DejaVu Sans"})
    fig = plt.figure(figsize=(3.6 * max_cols + 0.6, 8.6), dpi=240, facecolor="#ffffff")
    gs = fig.add_gridspec(2, max_cols, wspace=0.055, hspace=0.22, left=0.02, right=0.98, top=0.885, bottom=0.06)
    fig.text(
        0.5, 0.968,
        "Cross-Dataset Generalization: IEEE TPAMI-20 & Marseille Across XY-Constraint Levels",
        ha="center", va="top", fontsize=13.0, fontweight="bold", color="#0f172a",
    )
    fig.text(
        0.5, 0.928,
        "Unselected 2× DPR Three.js overview (az = 45°, el = 35°) comparing Before/L0 vs. L1 Monotonic vs. L2/L3 2.5D Co-Optimization",
        ha="center", va="top", fontsize=8.8, color="#475569",
    )
    for r_i, ((ds, dname), picks) in enumerate(zip(cross_specs, row_picks)):
        nv, ne = layout_counts(ROOT / picks[0]["source_path"])
        dtitle = f"{dname} ({nv:,} V, {ne:,} E)"
        for c_i, rec in enumerate(picks):
            shot = cap_dir / f"{ds}_ov_{rec['level_id']}.png"
            if not (reuse_captures and shot.exists()):
                run_capture(ROOT / rec["source_path"], shot, vertex=None, width=740, height=600, dpr=2.0, anonymize=False)
            ax = fig.add_subplot(gs[r_i, c_i])
            ax.imshow(Image.open(shot).convert("RGB"))
            ax.set_xticks([]); ax.set_yticks([])
            bcol = palette_badge.get(rec["level_group"], "#0f766e")
            for sp in ax.spines.values():
                sp.set_edgecolor(bcol)
                sp.set_linewidth(1.3 if c_i >= 1 else 1.0)
            _badge(ax, rec["level_short"], bcol)
            ax.set_title(f"{dtitle} — {rec['level_short']}", fontsize=8.9, fontweight="bold", color="#0f172a", pad=5)
            m3 = rec["metrics_3d"]
            m2 = rec["metrics_2d_shape"]
            mm = rec["metrics_mental_map"]
            ax.set_xlabel(
                f"K={m3['K']} · B={m3['B']:,} · P={m3['P_inclusive']:,} · 4D-FP={m3['proj4_mean_fp']:.0f}\n"
                f"Reg={m2['regularity_mean']:.2f} · FI(cont)={m2['false_inclusion_contains']} · kNN10={mm['knn10_preservation']:.2f}",
                fontsize=7.6, color="#334155", labelpad=4,
            )
    p3 = fig_dir / "spectrum_overview_tpami_marseille.png"
    fig.savefig(p3, dpi=240, facecolor="#ffffff")
    plt.close(fig)
    return p3


def build_gallery_figures(records: list[dict], out_dir: Path) -> list[Path]:
    fig_dir = out_dir / "figures"
    cap_dir = out_dir / "captures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    cap_dir.mkdir(parents=True, exist_ok=True)

    by_ds: dict[str, dict[str, dict]] = defaultdict(dict)
    for r in records:
        by_ds[r["dataset"]][r["level_id"]] = r

    plt.rcParams.update({"font.family": "DejaVu Sans"})
    generated: list[Path] = []
    palette_badge = {"Baseline": "#64748b", "L0": "#475569", "L0.5": "#0284c7", "L1": "#d97706", "L2": "#0f766e", "L3": "#be123c"}

    # -------------------------------------------------------------------------
    # Figure 1: spectrum_overview_masuta.png (Raw/L0 vs L0.5 vs L1 vs L2 vs L3)
    # -------------------------------------------------------------------------
    masuta_levels = pick_representative_levels(by_ds["cleaned_masuta_separated"], want_five=True)
    mnv, mne = layout_counts(ROOT / masuta_levels[0]["source_path"])
    n_cols = len(masuta_levels)
    fig = plt.figure(figsize=(3.35 * n_cols + 0.5, 4.75), dpi=240, facecolor="#ffffff")
    gs = fig.add_gridspec(1, n_cols, wspace=0.055, left=0.015, right=0.985, top=0.80, bottom=0.145)
    fig.text(
        0.5, 0.96,
        "XY-Constraint Spectrum — Global Overview on Masuta-Sep (Anonymized, Unselected)",
        ha="center", va="top", fontsize=12.2, fontweight="bold", color="#0f172a",
    )
    fig.text(
        0.5, 0.895,
        f"Same hypergraph ({mnv:,} V, {mne:,} E), same C1 4-Dir Z-solver (proj35_4dir_w10, seed 0), identical 2× DPR Three.js viewpoint (az = 45°, el = 35°)",
        ha="center", va="top", fontsize=8.4, color="#475569",
    )
    for idx, rec in enumerate(masuta_levels):
        shot = cap_dir / f"masuta_ov_{rec['level_id']}.png"
        run_capture(ROOT / rec["source_path"], shot, vertex=None, width=720, height=620, dpr=2.0, anonymize=True)
        ax = fig.add_subplot(gs[0, idx])
        ax.imshow(Image.open(shot).convert("RGB"))
        ax.set_xticks([]); ax.set_yticks([])
        bcol = palette_badge.get(rec["level_group"], "#0f766e")
        for sp in ax.spines.values():
            sp.set_edgecolor(bcol)
            sp.set_linewidth(1.3 if idx >= 2 else 1.0)
        _badge(ax, rec["level_short"], bcol)
        m3 = rec["metrics_3d"]
        m2 = rec["metrics_2d_shape"]
        mm = rec["metrics_mental_map"]
        ax.set_title(f"({chr(97+idx)}) {rec['level_label']}", fontsize=9.0, fontweight="bold", color="#0f172a", pad=5)
        ax.set_xlabel(
            f"K={m3['K']} · B={m3['B']:,} · P={m3['P_inclusive']:,}\n"
            f"Reg={m2['regularity_mean']:.2f} · 4D-FP={m3['proj4_mean_fp']:.0f} · kNN10={mm['knn10_preservation']:.2f}",
            fontsize=7.6, color="#334155", labelpad=5,
        )
    p1 = fig_dir / "spectrum_overview_masuta.png"
    fig.savefig(p1, dpi=240, facecolor="#ffffff")
    plt.close(fig)
    generated.append(p1)

    # -------------------------------------------------------------------------
    # Figure 2: spectrum_1hop_masuta.png (V90 & V180, 2D + 3D, English UI)
    # -------------------------------------------------------------------------
    p2 = build_masuta_1hop_figure(masuta_levels, cap_dir, fig_dir, palette_badge)
    generated.append(p2)

    # -------------------------------------------------------------------------
    # Figure 3: spectrum_overview_tpami_marseille.png (TPAMI-20 & Marseille)
    # -------------------------------------------------------------------------
    p3 = build_tpami_marseille_figure(by_ds, cap_dir, fig_dir, palette_badge, reuse_captures=False)
    generated.append(p3)

    # -------------------------------------------------------------------------
    # Figure 4: spectrum_pareto_frontier.png (IEEE VGTC exact 7.16" full width)
    # -------------------------------------------------------------------------
    p4 = build_pareto_figure(by_ds, fig_dir)
    generated.append(p4)
    return generated


def build_pareto_figure(by_ds: dict[str, dict[str, dict]], fig_dir: Path) -> Path:
    plt.rcParams.update({"font.family": "DejaVu Sans"})
    fig = plt.figure(figsize=(7.16, 4.85), dpi=400, facecolor="#ffffff")
    gs = fig.add_gridspec(2, 2, wspace=0.28, hspace=0.50, left=0.088, right=0.98, top=0.835, bottom=0.115)
    fig.text(
        0.5, 0.972,
        "XY Mental-Map Preservation vs. 2.5D Layout Quality (Constraint Spectrum Pareto)",
        ha="center", va="top", fontsize=9.0, fontweight="bold", color="#0f172a",
    )

    ds_styles = {
        "cleaned_masuta_separated": {"color": "#be123c", "marker": "o", "label": "Masuta-Sep (Anon.)"},
        "marseille_fixed": {"color": "#0369a1", "marker": "s", "label": "Marseille"},
        "dblp_tpami_2020": {"color": "#0f766e", "marker": "^", "label": "IEEE TPAMI-20"},
        "dblp_tvcg": {"color": "#d97706", "marker": "D", "label": "DBLP TVCG"},
    }
    # Normalize 3D metrics against L0_c2_fixed (uniform 15s Z-budget) when present so solver budget is apples-to-apples
    panel_defs = [
        (0, 0, "(a) Layer Count K (% of L0)", lambda r, b: r["metrics_3d"]["K"] / max(b["metrics_3d"]["K"], 1) * 100.0, "K (% of L0)"),
        (0, 1, "(b) Mean Polygon Regularity Ratio", lambda r, b: r["metrics_2d_shape"]["regularity_mean"], "Mean Reg. (↓ better)"),
        (1, 0, "(c) Pillar Penetration P(z) (% of L0)", lambda r, b: (r["metrics_3d"]["P_inclusive"] / b["metrics_3d"]["P_inclusive"] * 100.0) if b["metrics_3d"]["P_inclusive"] > 0 else 0.0, "P(z) (% of L0)"),
        (1, 1, "(d) 4-Dir Mean FP (% of L0)", lambda r, b: (r["metrics_3d"]["proj4_mean_fp"] / b["metrics_3d"]["proj4_mean_fp"] * 100.0) if b["metrics_3d"]["proj4_mean_fp"] > 0 else 0.0, "4-Dir Mean FP (% of L0)"),
    ]

    for pr, pc, ptitle, yfn, ylabel in panel_defs:
        ax = fig.add_subplot(gs[pr, pc])
        ax.set_facecolor("#ffffff")
        ax.grid(True, linestyle="--", linewidth=0.45, alpha=0.45, color="#cbd5e1")
        for ds_spec in DATASETS:
            ds = str(ds_spec["name"])
            st = ds_styles[ds]
            ds_map = by_ds.get(ds, {})
            base = ds_map.get("L0_c2_fixed") or ds_map.get("raw_baseline")
            if not base:
                continue
            pts = []
            for spec in LEVEL_SPECS:
                lid = spec["id"]
                if lid == "raw_baseline" or lid not in ds_map:
                    continue
                rec = ds_map[lid]
                xval = rec["metrics_mental_map"]["knn10_preservation"] * 100.0
                yval = yfn(rec, base)
                pts.append((xval, yval, spec["short"], lid))
            if not pts:
                continue
            # Sort monotonically by descending k-NN preservation (left = strict, right = relaxed) to eliminate zigzag
            pts.sort(key=lambda p: -p[0])
            xs = [p[0] for p in pts]
            ys = [p[1] for p in pts]
            ax.plot(xs, ys, color=st["color"], linewidth=1.15, alpha=0.82, zorder=3)
            ax.scatter(xs, ys, color=st["color"], marker=st["marker"], s=20, edgecolors="#ffffff", linewidths=0.4, label=st["label"], zorder=4)
            if ds == "cleaned_masuta_separated":
                offsets = {
                    "L0_c2_fixed": (2, 5),
                    "L1_mono_r10": (2, 5),
                    "L2_coopt_mu_mid": (4, -10),
                    "L3_free_25d": (4, -3),
                }
                for xval, yval, sh, lid in pts:
                    if lid in offsets:
                        tag = "L0" if lid == "L0_c2_fixed" else ("L1" if lid.startswith("L1") else ("L2" if lid.startswith("L2") else "L3"))
                        ax.annotate(
                            tag, (xval, yval), xytext=offsets[lid], textcoords="offset points",
                            fontsize=6.5, fontweight="bold", color=st["color"],
                            bbox=dict(boxstyle="round,pad=0.08", facecolor="#ffffff", edgecolor="none", alpha=0.75),
                        )
        if yfn != panel_defs[1][3]:
            ax.axhline(100.0, color="#94a3b8", linestyle=":", linewidth=0.75, zorder=2)
        ymin, ymax = ax.get_ylim()
        span_y = max(ymax - ymin, 1.0)
        ax.set_ylim(ymin - span_y * 0.04, ymax + span_y * 0.16)
        ax.set_xlim(106.0, 5.0)  # Left = 100% preserved (strict), Right = free XY relaxation
        ax.set_title(ptitle, fontsize=8.2, fontweight="bold", color="#0f172a", pad=5)
        ax.set_xlabel("k-NN Preservation vs. Raw (k = 10, % ↑)", fontsize=7.2, color="#334155", labelpad=3)
        ax.set_ylabel(ylabel, fontsize=7.2, color="#334155")
        ax.tick_params(labelsize=6.7, colors="#334155")
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            ax.spines[sp].set_color("#94a3b8")
            ax.spines[sp].set_linewidth(0.75)

    handles, labels = fig.axes[0].get_legend_handles_labels()
    fig.legend(
        handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.922),
        ncol=4, frameon=False, fontsize=7.4, handletextpad=0.4, columnspacing=1.2,
    )
    fig.text(
        0.5, 0.015,
        "All levels L0–L3 share identical C1 4-Dir Z-solver budget (15 s, seed 0). Red callouts trace Masuta-Sep from strict L0 (left) to free L3 (right).",
        ha="center", va="bottom", fontsize=6.6, color="#64748b",
    )

    p4 = fig_dir / "spectrum_pareto_frontier.png"
    fig.savefig(p4, dpi=400, facecolor="#ffffff")
    fig.savefig(fig_dir / "spectrum_pareto_frontier.pdf", facecolor="#ffffff")
    plt.close(fig)
    return p4


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Evaluate XY-constraint spectrum & render comparison gallery.")
    parser.add_argument("--out-dir", type=Path, default=STUDY_DIR)
    parser.add_argument("--skip-figures", action="store_true", help="Compute summary tables only")
    parser.add_argument("--pareto-only", action="store_true", help="Re-render Pareto figure from saved spectrum_summary.json")
    parser.add_argument("--refresh-fixed-figs", action="store_true", help="Re-render tpami/marseille (dynamic counts) & masuta 1-hop (?lang=en)")
    args = parser.parse_args(argv)

    if args.pareto_only or args.refresh_fixed_figs:
        saved = json.loads((args.out_dir / "spectrum_summary.json").read_text(encoding="utf-8"))
        by_ds: dict[str, dict[str, dict]] = defaultdict(dict)
        for r in saved["records"]:
            by_ds[r["dataset"]][r["level_id"]] = r
        palette_badge = {"Baseline": "#64748b", "L0": "#475569", "L0.5": "#0284c7", "L1": "#d97706", "L2": "#0f766e", "L3": "#be123c"}
        if args.pareto_only:
            p4 = build_pareto_figure(by_ds, args.out_dir / "figures")
            print("Re-rendered:", rel_path(p4))
        if args.refresh_fixed_figs:
            masuta_levels = pick_representative_levels(by_ds["cleaned_masuta_separated"], want_five=True)
            p2 = build_masuta_1hop_figure(masuta_levels, args.out_dir / "captures", args.out_dir / "figures", palette_badge)
            p3 = build_tpami_marseille_figure(by_ds, args.out_dir / "captures", args.out_dir / "figures", palette_badge, reuse_captures=True)
            print("Re-rendered:", rel_path(p2))
            print("Re-rendered:", rel_path(p3))
        return 0

    records = discover_and_evaluate(args.out_dir)
    write_summary_files(records, args.out_dir)

    if not args.skip_figures:
        figs = build_gallery_figures(records, args.out_dir)
        print("Generated spectrum gallery figures:")
        for p in figs:
            print("  ", rel_path(p))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
