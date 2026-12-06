"""WP2: Quantitative & Visual Comparison of Polygon Shape Representations (S0-S4).

Compares shape rendering & repair strategies for 2.5D layered hypergraphs under
strict geometric safety checks (same-layer overlap = 0, new false vertex
inclusion = 0) and captures both 2D close-up galleries and real Three.js 2.5D
high-DPI renders via capture_viewer_screenshot.mjs.

Usage:
    python -B experiments/visnotes_visual_shape_study_01/run_shape_comparison.py
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as MplPolygon
import numpy as np
from shapely.geometry import Point, Polygon
from shapely.strtree import STRtree

ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = ROOT / "results" / "experiments" / "visnotes_visual_shape_study_01" / "run-02"
LAYOUTS_DIR = OUT_DIR / "layouts"
FIGURES_DIR = OUT_DIR / "figures"
CAPTURE_SCRIPT = ROOT / "experiments" / "visnotes_revision_01" / "render" / "capture_viewer_screenshot.mjs"

OVERLAP_AREA_EPS = 1e-9
CONTAINMENT_TOL = 1e-12

OKABE_ITO_12 = [
    "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#6A3D9A",
    "#B2182B", "#1B9E77", "#7570B3", "#A6761D", "#33A02C",
]

DATASETS = [
    {
        "name": "dblp_tvcg",
        "label": "DBLP TVCG (K=10)",
        "base": ROOT / "results/experiments/visnotes_final_bench_01/cases/dblp_tvcg/proj35_4dir_w10/seed-0/layout.json",
        "c2": ROOT / "results/experiments/visnotes_final_bench_01/cases/dblp_tvcg_c2_repaired/proj35_4dir_w10/seed-0/layout.json",
        "focus_vertex": 103,
        "anonymize_3d": False,
    },
    {
        "name": "cleaned_masuta_separated",
        "label": "Cleaned Masuta Sep. (K=40)",
        "base": ROOT / "results/experiments/visnotes_final_bench_01/cases/cleaned_masuta_separated/proj35_4dir_w10/seed-0/layout.json",
        "c2": ROOT / "results/experiments/visnotes_final_bench_01/cases/cleaned_masuta_separated_c2_repaired/proj35_4dir_w10/seed-0/layout.json",
        "focus_vertex": 90,
        "anonymize_3d": True,
    },
    {
        "name": "organ_gynecologic",
        "label": "Organ Gynecologic",
        "base": ROOT / "results/experiments/visnotes_final_bench_01/cases/organ_gynecologic/proj35_4dir_w10/seed-0/layout.json",
        "c2": None,
        "focus_vertex": 9,
        "anonymize_3d": True,
    },
    {
        "name": "organ_urologic",
        "label": "Organ Urologic",
        "base": ROOT / "results/experiments/visnotes_final_bench_01/cases/organ_urologic/proj35_4dir_w10/seed-0/layout.json",
        "c2": None,
        "focus_vertex": 11,
        "anonymize_3d": True,
    },
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def git_commit_short() -> str:
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, text=True
        ).strip()
    except Exception:
        return "unknown"


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def save_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False), encoding="utf-8")


def build_node_map(payload: dict[str, Any]) -> dict[Any, tuple[float, float]]:
    return {n["id"]: (float(n["x"]), float(n["y"])) for n in payload["nodes"]}


def xy_span_of(node_map: dict[Any, tuple[float, float]]) -> float:
    xs = [p[0] for p in node_map.values()]
    ys = [p[1] for p in node_map.values()]
    if not xs:
        return 1.0
    return max(max(xs) - min(xs), max(ys) - min(ys), 1e-9)


def clean_ring_coords(coords: list[tuple[float, float]]) -> list[tuple[float, float]]:
    out: list[tuple[float, float]] = []
    for pt in coords:
        if not out or (abs(pt[0] - out[-1][0]) > 1e-12 or abs(pt[1] - out[-1][1]) > 1e-12):
            out.append((float(pt[0]), float(pt[1])))
    if len(out) > 1 and abs(out[0][0] - out[-1][0]) <= 1e-12 and abs(out[0][1] - out[-1][1]) <= 1e-12:
        out.pop()
    return out


def edge_polygon_coords(edge: dict[str, Any], node_map: dict[Any, tuple[float, float]]) -> list[tuple[float, float]]:
    if "render_polygon" in edge and edge["render_polygon"] and len(edge["render_polygon"]) >= 3:
        return clean_ring_coords([(float(p[0]), float(p[1])) for p in edge["render_polygon"]])
    return clean_ring_coords([node_map[nid] for nid in edge["nodes"]])


def make_valid_polygon(coords: list[tuple[float, float]]) -> Polygon | None:
    ring = clean_ring_coords(coords)
    if len(ring) < 3:
        return None
    poly = Polygon(ring)
    if not poly.is_valid or poly.is_empty or poly.area <= OVERLAP_AREA_EPS:
        return None
    return poly


def polygon_interior_angles_deg(coords: list[tuple[float, float]]) -> list[float]:
    ring = clean_ring_coords(coords)
    n = len(ring)
    if n < 3:
        return []
    # Compute signed area to orient CCW
    area2 = sum(
        ring[i][0] * ring[(i + 1) % n][1] - ring[(i + 1) % n][0] * ring[i][1]
        for i in range(n)
    )
    if area2 < 0:
        ring = list(reversed(ring))
    angles = []
    for i in range(n):
        p_prev = ring[(i - 1) % n]
        p_curr = ring[i]
        p_next = ring[(i + 1) % n]
        v1 = (p_prev[0] - p_curr[0], p_prev[1] - p_curr[1])
        v2 = (p_next[0] - p_curr[0], p_next[1] - p_curr[1])
        l1 = math.hypot(*v1)
        l2 = math.hypot(*v2)
        if l1 <= 1e-12 or l2 <= 1e-12:
            continue
        dot = (v1[0] * v2[0] + v1[1] * v2[1]) / (l1 * l2)
        cross = (v1[0] * v2[1] - v1[1] * v2[0]) / (l1 * l2)
        # Interior angle for CCW polygon: turning from v2 (outgoing) to v1 (incoming)
        # Using atan2(-cross, dot) mapped to [0, 360)
        ang = math.degrees(math.atan2(-cross, dot))
        if ang < 0:
            ang += 360.0
        angles.append(ang)
    return angles


def regularity_ratio(poly: Polygon, n_vertices: int) -> float:
    if n_vertices < 3 or poly.area <= OVERLAP_AREA_EPS:
        return float("nan")
    perim = poly.length
    # Regular n-gon isoperimetric constant: P^2 / (4 * n * tan(pi/n) * A) >= 1
    ideal_factor = 4.0 * n_vertices * math.tan(math.pi / n_vertices)
    ratio = (perim * perim) / (ideal_factor * poly.area)
    return max(1.0, float(ratio))


def quadratic_bezier_fillet_ring(
    coords: list[tuple[float, float]],
    ratio: float,
    samples_per_corner: int = 4,
) -> list[tuple[float, float]]:
    """Round each corner of a polygon ring using quadratic Bezier fillets."""
    ring = clean_ring_coords(coords)
    n = len(ring)
    if n < 3 or ratio <= 1e-9:
        return ring
    r = min(0.45, max(0.0, ratio))
    out: list[tuple[float, float]] = []
    for i in range(n):
        p_prev = ring[(i - 1) % n]
        p_curr = ring[i]
        p_next = ring[(i + 1) % n]
        v_in = (p_prev[0] - p_curr[0], p_prev[1] - p_curr[1])
        v_out = (p_next[0] - p_curr[0], p_next[1] - p_curr[1])
        len_in = math.hypot(*v_in)
        len_out = math.hypot(*v_out)
        if len_in <= 1e-12 or len_out <= 1e-12:
            out.append(p_curr)
            continue
        # Symmetric cut distance bounded by r * shorter incident edge
        d = r * min(len_in, len_out)
        q0 = (p_curr[0] + v_in[0] * (d / len_in), p_curr[1] + v_in[1] * (d / len_in))
        q2 = (p_curr[0] + v_out[0] * (d / len_out), p_curr[1] + v_out[1] * (d / len_out))
        for k in range(samples_per_corner + 1):
            t = k / samples_per_corner
            omt = 1.0 - t
            bx = omt * omt * q0[0] + 2.0 * omt * t * p_curr[0] + t * t * q2[0]
            by = omt * omt * q0[1] + 2.0 * omt * t * p_curr[1] + t * t * q2[1]
            out.append((bx, by))
    return clean_ring_coords(out)


def buffered_envelope_ring(
    poly: Polygon,
    radius: float,
    quad_segs: int = 6,
) -> list[tuple[float, float]] | None:
    """Create a smooth BubbleSets-like rounded outer envelope via positive buffer."""
    if radius <= 1e-12:
        return clean_ring_coords(list(poly.exterior.coords))
    # Smooth outer buffer; simplify gently to keep Three.js triangulation fast & clean
    buf = poly.buffer(radius, join_style=1, quad_segs=quad_segs)
    if buf.is_empty or buf.geom_type != "Polygon" or not buf.is_valid:
        return None
    simplified = buf.simplify(radius * 0.04, preserve_topology=True)
    if simplified.is_empty or simplified.geom_type != "Polygon" or not simplified.is_valid:
        simplified = buf
    return clean_ring_coords(list(simplified.exterior.coords))


def count_nonmember_inclusions(
    poly: Polygon,
    member_ids: set[Any],
    node_points: list[tuple[Any, Point]],
    point_tree: STRtree,
    strict_cover: bool = False,
) -> set[Any]:
    included: set[Any] = set()
    for idx in point_tree.query(poly):
        nid, pt = node_points[int(idx)]
        if nid in member_ids:
            continue
        if strict_cover:
            if poly.covers(pt):
                included.add(nid)
        else:
            if poly.contains(pt):
                included.add(nid)
    return included


def build_safe_fillet_layout(
    payload: dict[str, Any],
    target_ratio: float = 0.22,
    samples_per_corner: int = 4,
    backtrack_steps: int = 8,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """S3: Visual-only Safe Clamped Corner Fillet.

    Guarantees per-face validity, zero new nonmember false inclusions, and zero
    same-layer visual area overlaps via binary/halving backtrack.
    """
    node_map = build_node_map(payload)
    node_points = [(nid, Point(xy[0], xy[1])) for nid, xy in node_map.items()]
    point_tree = STRtree([pt for _, pt in node_points])

    new_payload = json.loads(json.dumps(payload))
    edges = new_payload["hyperedges"]

    # Build initial raw polygons & baseline nonmember inclusions
    current_polys: list[Polygon | None] = []
    base_inclusions: list[set[Any]] = []
    member_sets: list[set[Any]] = []
    by_layer: dict[int, list[int]] = {}
    for idx, edge in enumerate(edges):
        mset = set(edge["nodes"])
        member_sets.append(mset)
        raw_coords = clean_ring_coords([node_map[nid] for nid in edge["nodes"]])
        poly = make_valid_polygon(raw_coords) if len(mset) >= 3 else None
        current_polys.append(poly)
        if poly is not None:
            base_inclusions.append(count_nonmember_inclusions(poly, mset, node_points, point_tree, strict_cover=True))
            by_layer.setdefault(int(round(edge["layer"])), []).append(idx)
        else:
            base_inclusions.append(set())

    applied_ratios: list[float] = []
    clamped_count = 0
    full_count = 0

    for idx, edge in enumerate(edges):
        orig_poly = current_polys[idx]
        if orig_poly is None:
            continue
        raw_coords = clean_ring_coords([node_map[nid] for nid in edge["nodes"]])
        layer = int(round(edge["layer"]))
        same_layer_others = [j for j in by_layer.get(layer, []) if j != idx and current_polys[j] is not None]

        chosen_ratio = 0.0
        chosen_ring: list[tuple[float, float]] | None = None
        chosen_poly: Polygon | None = None

        r = target_ratio
        for _ in range(backtrack_steps):
            cand_ring = quadratic_bezier_fillet_ring(raw_coords, r, samples_per_corner)
            cand_poly = make_valid_polygon(cand_ring)
            ok = cand_poly is not None
            if ok:
                # Guard 1: zero new nonmember inclusions (strict covers check with safety buffer)
                inc = count_nonmember_inclusions(cand_poly, member_sets[idx], node_points, point_tree, strict_cover=True)
                if not inc.issubset(base_inclusions[idx]):
                    ok = False
            if ok:
                # Guard 2: zero same-layer overlaps (strict tolerance 1e-11)
                for j in same_layer_others:
                    other = current_polys[j]
                    if other is not None and cand_poly.intersects(other):
                        if cand_poly.intersection(other).area > 1e-11:
                            ok = False
                            break
            if ok:
                chosen_ratio = r
                chosen_ring = cand_ring
                chosen_poly = cand_poly
                break
            r *= 0.5

        if chosen_ring is not None and chosen_poly is not None and chosen_ratio > 0:
            edge["render_polygon"] = [[float(x), float(y)] for x, y in chosen_ring]
            current_polys[idx] = chosen_poly
            applied_ratios.append(chosen_ratio)
            if abs(chosen_ratio - target_ratio) <= 1e-9:
                full_count += 1
            else:
                clamped_count += 1
        else:
            applied_ratios.append(0.0)
            clamped_count += 1

    meta = {
        "target_ratio": target_ratio,
        "faces_full_fillet": full_count,
        "faces_clamped_or_fallback": clamped_count,
        "mean_applied_ratio": float(np.mean(applied_ratios)) if applied_ratios else 0.0,
    }
    return new_payload, meta


def build_envelope_layout(
    payload: dict[str, Any],
    radius_frac: float = 0.014,
    safe_clamp: bool = True,
    backtrack_steps: int = 8,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """S4a (unconstrained) / S4b (safe-clamped) rounded outer envelope."""
    node_map = build_node_map(payload)
    span = xy_span_of(node_map)
    target_r = radius_frac * span
    node_points = [(nid, Point(xy[0], xy[1])) for nid, xy in node_map.items()]
    point_tree = STRtree([pt for _, pt in node_points])

    new_payload = json.loads(json.dumps(payload))
    edges = new_payload["hyperedges"]

    current_polys: list[Polygon | None] = []
    base_inclusions: list[set[Any]] = []
    member_sets: list[set[Any]] = []
    by_layer: dict[int, list[int]] = {}
    for idx, edge in enumerate(edges):
        mset = set(edge["nodes"])
        member_sets.append(mset)
        raw_coords = clean_ring_coords([node_map[nid] for nid in edge["nodes"]])
        poly = make_valid_polygon(raw_coords) if len(mset) >= 3 else None
        current_polys.append(poly)
        if poly is not None:
            base_inclusions.append(count_nonmember_inclusions(poly, mset, node_points, point_tree, strict_cover=True))
            by_layer.setdefault(int(round(edge["layer"])), []).append(idx)
        else:
            base_inclusions.append(set())

    applied_r_fracs: list[float] = []
    full_count = 0
    clamped_count = 0

    for idx, edge in enumerate(edges):
        orig_poly = current_polys[idx]
        if orig_poly is None:
            continue
        layer = int(round(edge["layer"]))
        same_layer_others = [j for j in by_layer.get(layer, []) if j != idx and current_polys[j] is not None]

        chosen_r = 0.0
        chosen_ring: list[tuple[float, float]] | None = None
        chosen_poly: Polygon | None = None

        r = target_r
        steps = backtrack_steps if safe_clamp else 1
        for _ in range(steps):
            cand_ring = buffered_envelope_ring(orig_poly, r, quad_segs=5)
            cand_poly = make_valid_polygon(cand_ring) if cand_ring is not None else None
            ok = cand_poly is not None
            if ok and safe_clamp:
                inc = count_nonmember_inclusions(cand_poly, member_sets[idx], node_points, point_tree, strict_cover=True)
                if not inc.issubset(base_inclusions[idx]):
                    ok = False
            if ok and safe_clamp:
                for j in same_layer_others:
                    other = current_polys[j]
                    if other is not None and cand_poly.intersects(other):
                        if cand_poly.intersection(other).area > 1e-11:
                            ok = False
                            break
            if ok:
                chosen_r = r
                chosen_ring = cand_ring
                chosen_poly = cand_poly
                break
            r *= 0.5

        if chosen_ring is not None and chosen_poly is not None and chosen_r > 0:
            edge["render_polygon"] = [[float(x), float(y)] for x, y in chosen_ring]
            current_polys[idx] = chosen_poly
            applied_r_fracs.append(chosen_r / span)
            if abs(chosen_r - target_r) <= 1e-12:
                full_count += 1
            else:
                clamped_count += 1
        else:
            applied_r_fracs.append(0.0)
            clamped_count += 1

    meta = {
        "target_radius_frac": radius_frac,
        "safe_clamp": safe_clamp,
        "faces_full_envelope": full_count,
        "faces_clamped_or_fallback": clamped_count,
        "mean_applied_radius_frac": float(np.mean(applied_r_fracs)) if applied_r_fracs else 0.0,
    }
    return new_payload, meta


def project_polygon_oblique(
    coords: list[tuple[float, float]],
    layer_z: float,
    az_deg: float,
    el_deg: float,
) -> Polygon | None:
    az = math.radians(az_deg)
    el = math.radians(el_deg)
    ca, sa = math.cos(az), math.sin(az)
    ce, se = math.cos(el), math.sin(el)
    # Orthographic camera basis matching standard oblique 2.5D projection
    # right = (-sin(az), cos(az), 0), up = (-cos(az)*sin(el), -sin(az)*sin(el), cos(el))
    proj = []
    for x, y in coords:
        u = -sa * x + ca * y
        v = -ca * se * x - sa * se * y + ce * layer_z
        proj.append((u, v))
    return make_valid_polygon(proj)


def evaluate_layout_geometry(
    payload: dict[str, Any],
    baseline_inclusions_by_id: dict[Any, set[Any]] | None = None,
) -> tuple[dict[str, Any], dict[Any, set[Any]]]:
    """Independent STRtree geometric & 4-dir projection audit for a candidate layout."""
    node_map = build_node_map(payload)
    span = xy_span_of(node_map)
    node_points = [(nid, Point(xy[0], xy[1])) for nid, xy in node_map.items()]
    point_tree = STRtree([pt for _, pt in node_points])

    edges = payload["hyperedges"]
    layers = [int(round(e["layer"])) for e in edges]
    max_h = max(layers) - min(layers) if layers else 0
    min_l = min(layers) if layers else 0
    # Match adaptive viewer Z step in data coordinate units
    if max_h <= 0:
        z_step_norm = 0.03
    elif max_h <= 15:
        z_step_norm = min(0.055, max(0.024, 0.48 / max_h))
    else:
        z_step_norm = min(0.032, max(0.016, 0.75 / max_h))
    z_step = z_step_norm * span

    face_entries: list[dict[str, Any]] = []
    inclusions_by_id: dict[Any, set[Any]] = {}
    total_false_inc = 0
    new_false_inc = 0
    removed_false_inc = 0
    sharp_lt15 = 0
    sharp_lt30 = 0
    min_angles: list[float] = []
    reg_ratios: list[float] = []
    hull_deficits: list[float] = []
    vertex_offsets_norm: list[float] = []
    max_vertex_offset_norm = 0.0
    invalid_faces = 0

    for edge in edges:
        mset = set(edge["nodes"])
        if len(mset) < 3:
            continue
        coords = edge_polygon_coords(edge, node_map)
        poly = make_valid_polygon(coords)
        if poly is None:
            invalid_faces += 1
            continue
        eid = edge["id"]
        inc = count_nonmember_inclusions(poly, mset, node_points, point_tree)
        inclusions_by_id[eid] = inc
        total_false_inc += len(inc)
        if baseline_inclusions_by_id is not None and eid in baseline_inclusions_by_id:
            base_set = baseline_inclusions_by_id[eid]
            new_false_inc += len(inc - base_set)
            removed_false_inc += len(base_set - inc)

        # Original-vertex coverage/offset: 0 if vertex lies inside or on boundary
        for nid in mset:
            pt = Point(node_map[nid])
            d = poly.distance(pt) / span
            vertex_offsets_norm.append(d)
            if d > max_vertex_offset_norm:
                max_vertex_offset_norm = d

        # Angles on actual rendered polygon (using raw corner count for regularity comparison)
        angs = polygon_interior_angles_deg(coords)
        if angs:
            min_a = min(angs)
            min_angles.append(min_a)
            sharp_lt15 += sum(1 for a in angs if a < 15.0)
            sharp_lt30 += sum(1 for a in angs if a < 30.0)

        # Isoperimetric ratio relative to circle (P^2 / (4*pi*A)) for cross-vertex-count comparability
        circ_ratio = (poly.length * poly.length) / (4.0 * math.pi * poly.area)
        reg_ratios.append(circ_ratio)

        hull_area = poly.convex_hull.area
        if hull_area > OVERLAP_AREA_EPS:
            hull_deficits.append(max(0.0, 1.0 - poly.area / hull_area))

        face_entries.append({
            "id": eid,
            "layer": int(round(edge["layer"])),
            "members": mset,
            "coords": coords,
            "poly": poly,
        })

    # Independent STRtree check for same-layer overlaps
    same_layer_overlaps = 0
    by_layer: dict[int, list[dict[str, Any]]] = {}
    for fe in face_entries:
        by_layer.setdefault(fe["layer"], []).append(fe)
    for layer_faces in by_layer.values():
        if len(layer_faces) < 2:
            continue
        polys = [f["poly"] for f in layer_faces]
        tree = STRtree(polys)
        for i, p_i in enumerate(polys):
            for j in tree.query(p_i):
                j = int(j)
                if j <= i:
                    continue
                if p_i.intersection(polys[j]).area > OVERLAP_AREA_EPS:
                    same_layer_overlaps += 1

    # 4-direction oblique (el=35 deg) FP / TP projection metrics
    fp_by_dir: list[int] = []
    tp_by_dir: list[int] = []
    for az in (45.0, 135.0, 225.0, 315.0):
        proj_polys: list[Polygon] = []
        proj_members: list[set[Any]] = []
        for fe in face_entries:
            z = (fe["layer"] - min_l) * z_step
            pp = project_polygon_oblique(fe["coords"], z, az, 35.0)
            if pp is not None:
                proj_polys.append(pp)
                proj_members.append(fe["members"])
        tree = STRtree(proj_polys)
        fp = 0
        tp = 0
        for i, p_i in enumerate(proj_polys):
            m_i = proj_members[i]
            for j in tree.query(p_i):
                j = int(j)
                if j <= i:
                    continue
                if p_i.intersection(proj_polys[j]).area > OVERLAP_AREA_EPS:
                    if m_i.isdisjoint(proj_members[j]):
                        fp += 1
                    else:
                        tp += 1
        fp_by_dir.append(fp)
        tp_by_dir.append(tp)

    metrics = {
        "faces_evaluated": len(face_entries),
        "invalid_faces": invalid_faces,
        "same_layer_overlaps": same_layer_overlaps,
        "total_false_inclusions": total_false_inc,
        "new_false_inclusions": new_false_inc,
        "removed_false_inclusions": removed_false_inc,
        "max_vertex_offset_pct": round(max_vertex_offset_norm * 100.0, 4),
        "mean_vertex_offset_pct": round(float(np.mean(vertex_offsets_norm)) * 100.0, 4) if vertex_offsets_norm else 0.0,
        "sharp_angles_lt15": sharp_lt15,
        "sharp_angles_lt30": sharp_lt30,
        "median_min_angle_deg": round(float(np.median(min_angles)), 2) if min_angles else 0.0,
        "mean_isoperimetric_ratio": round(float(np.mean(reg_ratios)), 3) if reg_ratios else 0.0,
        "mean_hull_deficit": round(float(np.mean(hull_deficits)), 4) if hull_deficits else 0.0,
        "proj35_4dir_fp_mean": round(float(np.mean(fp_by_dir)), 2) if fp_by_dir else 0.0,
        "proj35_4dir_fp_max": max(fp_by_dir) if fp_by_dir else 0,
        "proj35_4dir_tp_mean": round(float(np.mean(tp_by_dir)), 2) if tp_by_dir else 0.0,
        "proj35_fp_by_dir": fp_by_dir,
    }
    return metrics, inclusions_by_id


def incident_edge_sort_key(edge: dict[str, Any]) -> tuple[int, str]:
    return (-len(set(edge["nodes"])), str(edge["id"]).zfill(12))


def render_2d_gallery(
    ds_label: str,
    ds_name: str,
    focus_vertex: int,
    variant_payloads: list[tuple[str, str, dict[str, Any], dict[str, Any]]],
    out_png: Path,
) -> None:
    """Render side-by-side 2D zoom gallery comparing all shape variants on the focus 1-hop neighborhood."""
    n_cols = len(variant_payloads)
    fig, axes = plt.subplots(1, n_cols, figsize=(3.2 * n_cols, 3.65), dpi=220)
    if n_cols == 1:
        axes = [axes]

    # Shared bounding box from baseline (S0) focus edges
    base_payload = variant_payloads[0][2]
    base_nodes = build_node_map(base_payload)
    focus_ids = {e["id"] for e in base_payload["hyperedges"] if focus_vertex in e["nodes"]}
    xs, ys = [], []
    for e in base_payload["hyperedges"]:
        if e["id"] in focus_ids:
            for nid in e["nodes"]:
                xs.append(base_nodes[nid][0])
                ys.append(base_nodes[nid][1])
    pad_x = max(max(xs) - min(xs), 1e-6) * 0.14
    pad_y = max(max(ys) - min(ys), 1e-6) * 0.14
    xlim = (min(xs) - pad_x, max(xs) + pad_x)
    ylim = (min(ys) - pad_y, max(ys) + pad_y)

    # Layer-independent deterministic focus colors
    focus_edges_sorted = sorted(
        [e for e in base_payload["hyperedges"] if e["id"] in focus_ids],
        key=incident_edge_sort_key,
    )
    color_map = {
        e["id"]: OKABE_ITO_12[i % len(OKABE_ITO_12)]
        for i, e in enumerate(focus_edges_sorted)
    }

    for ax, (vid, vtitle, payload, metrics) in zip(axes, variant_payloads):
        nmap = build_node_map(payload)
        ax.set_facecolor("#f8fafc")
        # Context faces (dimmed)
        for edge in payload["hyperedges"]:
            if edge["id"] in focus_ids or len(set(edge["nodes"])) < 3:
                continue
            coords = edge_polygon_coords(edge, nmap)
            if len(coords) >= 3:
                ax.add_patch(MplPolygon(
                    coords, closed=True, facecolor="#cbd5e1", edgecolor="#94a3b8",
                    alpha=0.18, linewidth=0.45, zorder=1,
                ))

        # Focus faces + highlight any newly false-included nonmember vertices
        focus_member_ids: set[Any] = set()
        for edge in payload["hyperedges"]:
            if edge["id"] not in focus_ids:
                continue
            focus_member_ids.update(edge["nodes"])
            col = color_map.get(edge["id"], "#0072B2")
            coords = edge_polygon_coords(edge, nmap)
            if len(set(edge["nodes"])) >= 3 and len(coords) >= 3:
                ax.add_patch(MplPolygon(
                    coords, closed=True, facecolor=col, edgecolor=col,
                    alpha=0.26, linewidth=1.25, zorder=3,
                ))
                # Crisp outline pass
                ax.add_patch(MplPolygon(
                    coords, closed=True, facecolor="none", edgecolor=col,
                    alpha=0.92, linewidth=1.15, zorder=4,
                ))
            elif len(set(edge["nodes"])) == 2:
                pts = [nmap[nid] for nid in list(dict.fromkeys(edge["nodes"]))]
                ax.plot([pts[0][0], pts[1][0]], [pts[0][1], pts[1][1]], color=col, linewidth=2.0, alpha=0.9, zorder=4)

        # Draw nonmember nodes in viewport (gray) & member nodes (dark dots) & focus hub (crimson)
        non_x, non_y = [], []
        mem_x, mem_y = [], []
        for nid, (x, y) in nmap.items():
            if not (xlim[0] <= x <= xlim[1] and ylim[0] <= y <= ylim[1]):
                continue
            if nid == focus_vertex:
                continue
            if nid in focus_member_ids:
                mem_x.append(x)
                mem_y.append(y)
            else:
                non_x.append(x)
                non_y.append(y)
        if non_x:
            ax.scatter(non_x, non_y, s=7, c="#94a3b8", alpha=0.65, edgecolors="none", zorder=5)
        if mem_x:
            ax.scatter(mem_x, mem_y, s=16, c="#0f172a", edgecolors="#ffffff", linewidths=0.45, zorder=6)
        fx, fy = nmap[focus_vertex]
        ax.scatter([fx], [fy], s=42, c="#be123c", edgecolors="#ffffff", linewidths=1.0, zorder=7)

        ax.set_xlim(*xlim)
        ax.set_ylim(*ylim)
        ax.set_aspect("equal", adjustable="box")
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_edgecolor("#cbd5e1")
            sp.set_linewidth(0.8)

        ov = metrics["same_layer_overlaps"]
        nfi = metrics["new_false_inclusions"]
        sh15 = metrics["sharp_angles_lt15"]
        voff = metrics["max_vertex_offset_pct"]
        ok_tag = "SAFE" if (ov == 0 and nfi == 0) else f"WARN: ov={ov}, +FI={nfi}"
        title_col = "#0f172a" if (ov == 0 and nfi == 0) else "#b91c1c"
        ax.set_title(
            f"{vtitle}\n{ok_tag} | <15°:{sh15} | maxOff:{voff:.2f}%",
            fontsize=8.0, fontweight="bold", color=title_col, pad=5,
        )

    fig.suptitle(
        f"2D Shape Approach Comparison — {ds_label} (Focus Hub V{focus_vertex})",
        fontsize=10.5, fontweight="bold", y=0.98,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=220)
    plt.close(fig)


def capture_3d_gallery(
    ds_label: str,
    ds_name: str,
    focus_vertex: int,
    anonymize: bool,
    variant_paths: list[tuple[str, str, Path, dict[str, Any]]],
    out_png: Path,
) -> None:
    """Capture each variant in real Three.js (chromeless, 2x DPR) and stitch side-by-side."""
    shot_dir = FIGURES_DIR / "shots_3d" / ds_name
    shot_dir.mkdir(parents=True, exist_ok=True)
    images: list[tuple[str, np.ndarray, dict[str, Any]]] = []
    for vid, vtitle, layout_path, metrics in variant_paths:
        shot_png = shot_dir / f"{vid}.png"
        cmd = [
            "node", str(CAPTURE_SCRIPT),
            "--a", str(layout_path),
            "--single",
            "--vertex", str(focus_vertex),
            "--style", "focus",
            "--theme", "light",
            "--az", "45",
            "--el", "38",
            "--width", "760",
            "--height", "720",
            "--dpr", "2",
            "--focuszoom", "1",
            "--chromeless",
            "--out", str(shot_png),
        ]
        if anonymize:
            cmd.append("--anonymize")
        subprocess.run(cmd, cwd=ROOT, check=True)
        images.append((vtitle, plt.imread(shot_png), metrics))

    n_cols = len(images)
    fig, axes = plt.subplots(1, n_cols, figsize=(3.4 * n_cols, 3.85), dpi=200)
    if n_cols == 1:
        axes = [axes]
    for ax, (vtitle, img, metrics) in zip(axes, images):
        ax.imshow(img)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_edgecolor("#cbd5e1")
            sp.set_linewidth(0.8)
        ov = metrics["same_layer_overlaps"]
        nfi = metrics["new_false_inclusions"]
        fp = metrics["proj35_4dir_fp_mean"]
        tag = "SAFE" if (ov == 0 and nfi == 0) else f"ov={ov}, +FI={nfi}"
        col = "#0f172a" if (ov == 0 and nfi == 0) else "#b91c1c"
        ax.set_title(
            f"{vtitle}\n{tag} | 4dir FP:{fp:.1f}",
            fontsize=8.2, fontweight="bold", color=col, pad=5,
        )
    fig.suptitle(
        f"Real Three.js 2.5D Comparison — {ds_label} (Focus Hub V{focus_vertex})",
        fontsize=10.5, fontweight="bold", y=0.98,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=200)
    plt.close(fig)


def main() -> None:
    t0 = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    LAYOUTS_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    all_rows: list[dict[str, Any]] = []
    full_report: dict[str, Any] = {
        "experiment_id": "visnotes_visual_shape_study_01",
        "git_commit": git_commit_short(),
        "datasets": {},
    }

    for ds in DATASETS:
        ds_name = ds["name"]
        print(f"\n=== Dataset: {ds_name} ===")
        base_path: Path = ds["base"]
        base_payload = load_json(base_path)
        base_sha = sha256_file(base_path)

        # Evaluate S0 (raw)
        t_s0 = time.perf_counter()
        s0_metrics, base_inclusions = evaluate_layout_geometry(base_payload, None)
        s0_metrics["build_time_s"] = round(time.perf_counter() - t_s0, 3)

        variants: list[tuple[str, str, dict[str, Any], dict[str, Any], dict[str, Any]]] = []
        variants.append(("S0_raw", "S0: Raw XY", base_payload, s0_metrics, {}))

        # S2 (C2 safe local repair, if precomputed exists)
        c2_payload: dict[str, Any] | None = None
        c2_inclusions: dict[Any, set[Any]] | None = None
        if ds["c2"] is not None and ds["c2"].is_file():
            c2_payload = load_json(ds["c2"])
            t_s2 = time.perf_counter()
            s2_metrics, c2_inclusions = evaluate_layout_geometry(c2_payload, base_inclusions)
            s2_metrics["build_time_s"] = round(time.perf_counter() - t_s2, 3)
            variants.append(("S2_c2_repair", "S2: C2 Safe Repair", c2_payload, s2_metrics, {"source": str(ds["c2"].relative_to(ROOT))}))

        # S3 (Safe Clamped Corner Fillet on Raw XY)
        t_s3 = time.perf_counter()
        s3_payload, s3_meta = build_safe_fillet_layout(base_payload, target_ratio=0.22, samples_per_corner=4)
        s3_build = round(time.perf_counter() - t_s3, 3)
        s3_metrics, _ = evaluate_layout_geometry(s3_payload, base_inclusions)
        s3_metrics["build_time_s"] = s3_build
        variants.append(("S3_safe_fillet", "S3: Safe Fillet", s3_payload, s3_metrics, s3_meta))

        # S2+S3 (C2 Safe Repair + Safe Clamped Fillet)
        if c2_payload is not None:
            t_s23 = time.perf_counter()
            s23_payload, s23_meta = build_safe_fillet_layout(c2_payload, target_ratio=0.22, samples_per_corner=4)
            s23_build = round(time.perf_counter() - t_s23, 3)
            s23_metrics, _ = evaluate_layout_geometry(s23_payload, c2_inclusions)
            s23_metrics["build_time_s"] = s23_build
            variants.append(("S2_S3_c2_fillet", "S2+S3: C2 + Fillet", s23_payload, s23_metrics, s23_meta))

            # S2+S4b (C2 Safe Repair + Safe Clamped Outer Envelope — 0% vertex offset)
            t_s24 = time.perf_counter()
            s24_payload, s24_meta = build_envelope_layout(c2_payload, radius_frac=0.012, safe_clamp=True)
            s24_build = round(time.perf_counter() - t_s24, 3)
            s24_metrics, _ = evaluate_layout_geometry(s24_payload, c2_inclusions)
            s24_metrics["build_time_s"] = s24_build
            variants.append(("S2_S4b_c2_env", "S2+S4b: C2 + Safe Env.", s24_payload, s24_metrics, s24_meta))

        # S4b (Safe Clamped Rounded Outer Envelope on Raw XY)
        t_s4b = time.perf_counter()
        s4b_payload, s4b_meta = build_envelope_layout(base_payload, radius_frac=0.012, safe_clamp=True)
        s4b_build = round(time.perf_counter() - t_s4b, 3)
        s4b_metrics, _ = evaluate_layout_geometry(s4b_payload, base_inclusions)
        s4b_metrics["build_time_s"] = s4b_build
        variants.append(("S4b_safe_envelope", "S4b: Safe Envelope", s4b_payload, s4b_metrics, s4b_meta))

        # S4a (Unconstrained Rounded Outer Envelope — control showing safety violations)
        t_s4a = time.perf_counter()
        s4a_payload, s4a_meta = build_envelope_layout(base_payload, radius_frac=0.012, safe_clamp=False)
        s4a_build = round(time.perf_counter() - t_s4a, 3)
        s4a_metrics, _ = evaluate_layout_geometry(s4a_payload, base_inclusions)
        s4a_metrics["build_time_s"] = s4a_build
        variants.append(("S4a_unconstrained_env", "S4a: Unconst. Env.", s4a_payload, s4a_metrics, s4a_meta))

        # Persist variant layouts & collect report rows
        ds_report: dict[str, Any] = {
            "base_path": str(base_path.relative_to(ROOT)),
            "base_sha256": base_sha,
            "focus_vertex": ds["focus_vertex"],
            "variants": {},
        }
        variant_paths_for_3d: list[tuple[str, str, Path, dict[str, Any]]] = []
        variant_tuples_for_2d: list[tuple[str, str, dict[str, Any], dict[str, Any]]] = []

        for vid, vtitle, vpayload, vmetrics, vmeta in variants:
            vpath = LAYOUTS_DIR / ds_name / f"{vid}.json"
            save_json(vpath, vpayload)
            ds_report["variants"][vid] = {
                "title": vtitle,
                "layout_path": str(vpath.relative_to(ROOT)),
                "metrics": vmetrics,
                "meta": vmeta,
            }
            row = {"dataset": ds_name, "variant": vid, "title": vtitle, **vmetrics}
            all_rows.append(row)
            variant_paths_for_3d.append((vid, vtitle, vpath, vmetrics))
            variant_tuples_for_2d.append((vid, vtitle, vpayload, vmetrics))
            print(
                f"  {vid:22s} | ov={vmetrics['same_layer_overlaps']:3d} "
                f"| FI={vmetrics['total_false_inclusions']:4d} (+{vmetrics['new_false_inclusions']:3d}/-{vmetrics['removed_false_inclusions']:3d}) "
                f"| <15°={vmetrics['sharp_angles_lt15']:4d} | medMinAng={vmetrics['median_min_angle_deg']:5.1f}° "
                f"| maxOff={vmetrics['max_vertex_offset_pct']:.3f}% | 4dirFP={vmetrics['proj35_4dir_fp_mean']:.1f}"
            )

        full_report["datasets"][ds_name] = ds_report

        # Render 2D close-up gallery
        g2d = FIGURES_DIR / f"gallery_2d_{ds_name}.png"
        render_2d_gallery(ds["label"], ds_name, ds["focus_vertex"], variant_tuples_for_2d, g2d)
        print(f"  Saved 2D gallery: {g2d.relative_to(ROOT)}")

        # Capture real Three.js 2.5D gallery for top 3 representative datasets
        if ds_name in ("dblp_tvcg", "cleaned_masuta_separated", "organ_gynecologic"):
            g3d = FIGURES_DIR / f"gallery_3d_{ds_name}.png"
            capture_3d_gallery(
                ds["label"], ds_name, ds["focus_vertex"], ds["anonymize_3d"], variant_paths_for_3d, g3d
            )
            print(f"  Saved 3D gallery: {g3d.relative_to(ROOT)}")

    full_report["elapsed_s"] = round(time.perf_counter() - t0, 2)
    save_json(OUT_DIR / "summary.json", full_report)

    # Save CSV
    csv_cols = [
        "dataset", "variant", "title", "faces_evaluated", "invalid_faces",
        "same_layer_overlaps", "total_false_inclusions", "new_false_inclusions",
        "removed_false_inclusions", "max_vertex_offset_pct", "mean_vertex_offset_pct",
        "sharp_angles_lt15", "sharp_angles_lt30", "median_min_angle_deg",
        "mean_isoperimetric_ratio", "mean_hull_deficit",
        "proj35_4dir_fp_mean", "proj35_4dir_fp_max", "proj35_4dir_tp_mean", "build_time_s",
    ]
    with (OUT_DIR / "summary.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=csv_cols, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(all_rows)

    # Save Markdown summary table
    lines = [
        "# WP2: Polygon Shape Approach Comparison (`visnotes_visual_shape_study_01`)",
        "",
        f"- Git commit: `{full_report['git_commit']}`",
        f"- Elapsed time: `{full_report['elapsed_s']}s`",
        "",
        "| Dataset | Variant | Same-Layer Overlaps | False Incl. (Total / +New / -Rem) | Max Vertex Offset (%) | Sharp Angles (<15° / <30°) | Med. Min Angle | Mean Isoperim. Ratio | 4-Dir FP Mean (Max) | Build (s) |",
        "|---|---|---:|---|---:|---|---:|---:|---:|---:|",
    ]
    for r in all_rows:
        lines.append(
            f"| `{r['dataset']}` | `{r['variant']}` | {r['same_layer_overlaps']} "
            f"| {r['total_false_inclusions']} (+{r['new_false_inclusions']} / -{r['removed_false_inclusions']}) "
            f"| {r['max_vertex_offset_pct']:.3f}% "
            f"| {r['sharp_angles_lt15']} / {r['sharp_angles_lt30']} "
            f"| {r['median_min_angle_deg']:.1f}° "
            f"| {r['mean_isoperimetric_ratio']:.3f} "
            f"| {r['proj35_4dir_fp_mean']:.1f} ({r['proj35_4dir_fp_max']}) "
            f"| {r['build_time_s']:.2f} |"
        )
    (OUT_DIR / "summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"\nDone in {full_report['elapsed_s']}s. Summary saved to {OUT_DIR.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
