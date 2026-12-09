#!/usr/bin/env python3
"""Generate leak-free, distance-hack-resistant 4-condition items for the Free-XY Co-Opt reading study."""

from __future__ import annotations

import argparse
from collections import defaultdict
from datetime import datetime, timezone
from hashlib import sha256
from itertools import combinations
import json
from math import cos, radians, sin, sqrt
from pathlib import Path
import platform
import subprocess
import sys

import shapely
from shapely import STRtree
from shapely.geometry import LineString, Point, Polygon

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from solve_layers_tree import layout_metrics, prepare_problem


DEFAULT_SOURCES = {
    "planar_2d": ROOT / "results/experiments/free_xy_coopt_01/sequential/dblp_tvcg/B2_scratch_paper/seed-0/layout.json",
    "sequential_2d_z": ROOT / "results/experiments/free_xy_coopt_01/sequential/dblp_tvcg/B2_scratch_paper/seed-0/layout.json",
    "fixed_xy_25d": ROOT / "results/experiments/free_xy_coopt_01/sequential/dblp_tvcg/B2_published/seed-0/layout.json",
    "joint_free_xy_25d": ROOT / "results/experiments/free_xy_coopt_01/pilot_v2/dblp_tvcg/mode_b_free_25d/layout.json",
}
DEFAULT_OUTPUT_DIR = Path(__file__).resolve().parent
SEED = 20261215
SVG_WIDTH = 760
SVG_HEIGHT = 540
AZIMUTH_DEG = 45
ELEVATION_DEG = 35
Z_BASE = -1.5
CONDITIONS = ("planar_2d", "sequential_2d_z", "fixed_xy_25d", "joint_free_xy_25d")
OBLIQUE_CONDITIONS = ("sequential_2d_z", "fixed_xy_25d", "joint_free_xy_25d")
MAX_CLOSE_DIST_PX = 7.5
MIN_SHARING_OVERLAP_FRAC = 0.05


def sha256_bytes(data: bytes) -> str:
    return sha256(data).hexdigest()


def deterministic_key(seed: int, label: str) -> bytes:
    return sha256(f"{seed}/{label}".encode("utf-8")).digest()


def write_json(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    path.write_text(text, encoding="utf-8", newline="\n")


def project_point_world(x: float, y: float, z: float, step: float) -> tuple[float, float]:
    angle = radians(ELEVATION_DEG)
    u = (y - x) / sqrt(2.0)
    v = sin(angle) * (x + y) / sqrt(2.0) - cos(angle) * z * step
    return (u, v)


def compute_25d_projector(
    points: dict[int, tuple[float, float]],
    members: dict[int, set[int]],
    layers: dict[int, int],
    target_faces: list[int],
    step: float,
):
    xs = [points[u][0] for f in target_faces for u in members[f]]
    ys = [points[u][1] for f in target_faces for u in members[f]]
    dx = max(max(xs) - min(xs), step * 2.0)
    dy = max(max(ys) - min(ys), step * 2.0)
    pad = max(dx, dy) * 0.12
    gx0, gx1 = min(xs) - pad, max(xs) + pad
    gy0, gy1 = min(ys) - pad, max(ys) + pad
    cx_w, cy_w = (gx0 + gx1) / 2.0, (gy0 + gy1) / 2.0
    max_z = max(layers[f] for f in target_faces)
    corners = [(x, y, z) for x in (gx0, gx1) for y in (gy0, gy1) for z in (Z_BASE, max_z)]
    proj_corners = [project_point_world(x - cx_w, y - cy_w, z, step) for x, y, z in corners]
    pxs = [u for u, _ in proj_corners]
    pys = [v for _, v in proj_corners]
    scale = min(
        (SVG_WIDTH - 110.0) / max(max(pxs) - min(pxs), step),
        (SVG_HEIGHT - 90.0) / max(max(pys) - min(pys), step),
    )
    pcx, pcy = (min(pxs) + max(pxs)) / 2.0, (min(pys) + max(pys)) / 2.0

    def to_svg(x: float, y: float, z: float) -> tuple[float, float]:
        u, v = project_point_world(x - cx_w, y - cy_w, z, step)
        return (SVG_WIDTH / 2.0 + (u - pcx) * scale, SVG_HEIGHT / 2.0 + (v - pcy) * scale)

    return to_svg, scale


def compute_2d_projector(
    points: dict[int, tuple[float, float]],
    members: dict[int, set[int]],
    target_faces: list[int],
    step: float,
):
    xs = [points[u][0] for f in target_faces for u in members[f]]
    ys = [points[u][1] for f in target_faces for u in members[f]]
    dx = max(max(xs) - min(xs), step * 2.0)
    dy = max(max(ys) - min(ys), step * 2.0)
    pad = max(dx, dy) * 0.12
    gx0, gx1 = min(xs) - pad, max(xs) + pad
    gy0, gy1 = min(ys) - pad, max(ys) + pad
    rx, ry, rw, rh = 48.0, 34.0, SVG_WIDTH - 96.0, SVG_HEIGHT - 58.0
    scale = min((rw - 16.0) / (gx1 - gx0), (rh - 16.0) / (gy1 - gy0))
    cx = rx + rw / 2.0
    cy = ry + rh / 2.0
    mx = (gx0 + gx1) / 2.0
    my = (gy0 + gy1) / 2.0

    def to_svg_2d(x: float, y: float) -> tuple[float, float]:
        return (cx + (x - mx) * scale, cy - (y - my) * scale)

    return to_svg_2d, scale


def build_study_dataset(source_paths: dict[str, Path]) -> tuple[dict, dict]:
    """Load all 4 condition layouts, verify membership parity & 0-overlap, and emit anonymized JSON."""
    ref_node_ids: list[int] | None = None
    ref_members: dict[int, list[int]] | None = None
    layouts_payload: dict[str, dict] = {}
    stats: dict[str, dict] = {}

    for cond in CONDITIONS:
        src = source_paths[cond]
        raw = json.loads(src.read_text(encoding="utf-8"))
        nodes = sorted(
            [{"id": int(n["id"]), "x": float(n["x"]), "y": float(n["y"])} for n in raw["nodes"]],
            key=lambda n: n["id"],
        )
        edges = sorted(
            [
                {
                    "id": int(e["id"]),
                    "layer": 0 if cond == "planar_2d" else int(e["layer"]),
                    "nodes": [int(v) for v in e["nodes"]],
                }
                for e in raw["hyperedges"]
            ],
            key=lambda e: e["id"],
        )
        node_ids = [n["id"] for n in nodes]
        members_map = {e["id"]: sorted(set(e["nodes"])) for e in edges}

        if ref_node_ids is None:
            ref_node_ids = node_ids
            ref_members = members_map
        else:
            if node_ids != ref_node_ids:
                raise ValueError(f"Node ID set mismatch in {cond}")
            if members_map != ref_members:
                raise ValueError(f"Hyperedge membership mismatch in {cond}")

        if cond != "planar_2d":
            problem = prepare_problem(
                {
                    "nodes": nodes,
                    "hyperedges": [{"id": e["id"], "nodes": e["nodes"]} for e in edges],
                },
                reg=1e-5,
            )
            layer_list = [e["layer"] for e in edges]
            metrics = layout_metrics(problem, layer_list)
            if metrics["overlap_violation_count"] != 0:
                raise ValueError(f"Condition {cond} has {metrics['overlap_violation_count']} overlap violations.")
            stats[cond] = {
                "layers": int(metrics["used_layer_count"]),
                "pillar_length": float(metrics["pillar_length"]),
                "l2_scaled_qp": float(metrics["l2_scaled_qp"]),
                "overlap_violations": int(metrics["overlap_violation_count"]),
            }
        else:
            stats[cond] = {
                "layers": 1,
                "pillar_length": 0.0,
                "l2_scaled_qp": 0.0,
                "overlap_violations": 0,
            }

        layouts_payload[cond] = {
            "vertices": [[n["id"], n["x"], n["y"]] for n in nodes],
            "edges": [[e["id"], e["layer"], e["nodes"]] for e in edges],
        }

    assert ref_members is not None
    study_data = {
        "schema": 4,
        "dataset": "dblp_tvcg",
        "conditions": list(CONDITIONS),
        "members": [[eid, vs] for eid, vs in sorted(ref_members.items())],
        "layouts": layouts_payload,
    }
    return study_data, stats


def parse_condition_geometries(study_data: dict):
    members = {int(eid): set(vs) for eid, vs in study_data["members"]}
    incidence: dict[int, set[int]] = defaultdict(set)
    for eid, vs in members.items():
        for v in vs:
            incidence[v].add(eid)

    cond_geom: dict[str, dict] = {}
    common_valid_shapes: set[int] | None = None

    for cond in CONDITIONS:
        block = study_data["layouts"][cond]
        points = {int(vid): (float(x), float(y)) for vid, x, y in block["vertices"]}
        layers = {int(eid): int(z) for eid, z, _ in block["edges"]}
        rings = {int(eid): [int(v) for v in nodes] for eid, _, nodes in block["edges"]}
        shapes = {}
        for eid, nodes in rings.items():
            if len(members[eid]) >= 3:
                poly = Polygon([points[v] for v in nodes])
                if poly.is_valid and poly.area > 0:
                    shapes[eid] = poly
        xs = [x for x, _ in points.values()]
        ys = [y for _, y in points.values()]
        extent = max(max(xs) - min(xs), max(ys) - min(ys), 1e-6)
        step = extent / 100.0
        cond_geom[cond] = {
            "points": points,
            "layers": layers,
            "rings": rings,
            "shapes": shapes,
            "step": step,
        }
        if common_valid_shapes is None:
            common_valid_shapes = set(shapes.keys())
        else:
            common_valid_shapes &= set(shapes.keys())

    assert common_valid_shapes is not None
    return members, incidence, cond_geom, common_valid_shapes


def _pick_condition_decoys_25d(
    v: int,
    faces: list[int],
    members: dict[int, set[int]],
    geom: dict,
    valid_shapes: set[int],
    need: int,
):
    points = geom["points"]
    layers = geom["layers"]
    rings = geom["rings"]
    shapes = geom["shapes"]
    step = geom["step"]
    eids = set(faces)
    to_svg0, _ = compute_25d_projector(points, members, layers, faces, step)
    zs = [layers[f] for f in faces]
    pil0 = LineString([to_svg0(*points[v], min(zs)), to_svg0(*points[v], max(zs))])

    scored_e = []
    for e in sorted(valid_shapes - eids):
        dv = min(Point(to_svg0(*points[u], layers[e])).distance(pil0) for u in members[e])
        dp = Polygon([to_svg0(*points[u], layers[e]) for u in rings[e]]).distance(pil0)
        if dv < 40.0 or dp < 15.0:
            scored_e.append((dv, dp, e))
    scored_e.sort()
    pool = [e for _, _, e in scored_e[:20]]
    if len(pool) < need:
        return None

    best = None
    for decoys in combinations(pool, need):
        cands = faces + list(decoys)
        to_svg, _ = compute_25d_projector(points, members, layers, cands, step)
        pil = LineString([to_svg(*points[v], min(zs)), to_svg(*points[v], max(zs))])
        dvs = [min(Point(to_svg(*points[u], layers[e])).distance(pil) for u in members[e]) for e in decoys]
        dps = [Polygon([to_svg(*points[u], layers[e]) for u in rings[e]]).distance(pil) for e in decoys]
        score = (round(min(dvs), 4), round(min(dps), 4), tuple(decoys))
        if best is None or score < best[0]:
            best = (score, list(decoys))

    if best is None or best[0][0] > MAX_CLOSE_DIST_PX:
        return None

    decoys = best[1]
    cands_set = eids | set(decoys)
    to_svg, _ = compute_25d_projector(points, members, layers, sorted(cands_set), step)
    pil = LineString([to_svg(*points[v], min(zs)), to_svg(*points[v], max(zs))])
    pt_v = Point(points[v])
    bg_pool = [e for e in valid_shapes if e not in cands_set]
    bg_pool.sort(
        key=lambda e: (
            Polygon([to_svg(*points[u], layers[e]) for u in rings[e]]).distance(pil),
            shapes[e].distance(pt_v),
            e,
        )
    )
    pillar_crossings = sum(
        1
        for e in valid_shapes
        if e not in eids and Polygon([to_svg(*points[u], layers[e]) for u in rings[e]]).intersects(pil)
    )
    return {
        "decoys": decoys,
        "context": bg_pool[:4],
        "crowding": int(pillar_crossings),
        "min_decoy_vertex_px": best[0][0],
        "min_decoy_poly_px": best[0][1],
    }


def _pick_condition_decoys_2d(
    v: int,
    faces: list[int],
    members: dict[int, set[int]],
    geom: dict,
    valid_shapes: set[int],
    need: int,
):
    points = geom["points"]
    rings = geom["rings"]
    shapes = geom["shapes"]
    step = geom["step"]
    eids = set(faces)
    pt_v = Point(points[v])
    to_svg0, _ = compute_2d_projector(points, members, faces, step)
    pv0 = Point(to_svg0(*points[v]))

    scored_e = []
    for e in sorted(valid_shapes - eids):
        dp = Polygon([to_svg0(*points[u]) for u in rings[e]]).distance(pv0)
        dv = min(Point(to_svg0(*points[u])).distance(pv0) for u in members[e])
        scored_e.append((dp, dv, e))
    scored_e.sort()
    pool = [e for _, _, e in scored_e[:18]]
    if len(pool) < need:
        return None

    best = None
    for decoys in combinations(pool, need):
        cands = faces + list(decoys)
        to_svg, _ = compute_2d_projector(points, members, cands, step)
        pv = Point(to_svg(*points[v]))
        dps = [Polygon([to_svg(*points[u]) for u in rings[e]]).distance(pv) for e in decoys]
        dvs = [min(Point(to_svg(*points[u])).distance(pv) for u in members[e]) for e in decoys]
        score = (round(min(dps), 4), round(min(dvs), 4), tuple(decoys))
        if best is None or score < best[0]:
            best = (score, list(decoys))

    if best is None:
        return None

    decoys = best[1]
    cands_set = eids | set(decoys)
    to_svg, _ = compute_2d_projector(points, members, sorted(cands_set), step)
    pv = Point(to_svg(*points[v]))
    bg_pool = [e for e in valid_shapes if e not in cands_set]
    bg_pool.sort(
        key=lambda e: (
            Polygon([to_svg(*points[u]) for u in rings[e]]).distance(pv),
            shapes[e].distance(pt_v),
            e,
        )
    )
    crossings = sum(
        1
        for e in valid_shapes
        if e not in eids and Polygon([to_svg(*points[u]) for u in rings[e]]).distance(pv) <= 1.0
    )
    return {
        "decoys": decoys,
        "context": bg_pool[:4],
        "crowding": int(crossings),
        "min_decoy_vertex_px": best[0][1],
        "min_decoy_poly_px": best[0][0],
    }


def select_tracing_items(
    members: dict[int, set[int]],
    incidence: dict[int, set[int]],
    cond_geom: dict[str, dict],
    valid_shapes: set[int],
    seed: int,
) -> tuple[list[dict], list[dict], dict]:
    """Select 8 main (4 deg-2, 4 deg-3) + 1 practice tracing item valid across all 4 conditions."""
    candidates_by_deg: dict[int, list[dict]] = {2: [], 3: []}

    for v, eids in sorted(incidence.items()):
        if not eids.issubset(valid_shapes) or len(eids) not in (2, 3):
            continue
        deg = len(eids)
        faces = sorted(eids)
        if any(len({cond_geom[c]["layers"][e] for e in faces}) < 2 for c in OBLIQUE_CONDITIONS):
            continue
        need = 4 - deg

        per_cond = {}
        ok = True
        for cond in OBLIQUE_CONDITIONS:
            res = _pick_condition_decoys_25d(v, faces, members, cond_geom[cond], valid_shapes, need)
            if res is None:
                ok = False
                break
            per_cond[cond] = res
        if not ok:
            continue

        res_2d = _pick_condition_decoys_2d(v, faces, members, cond_geom["planar_2d"], valid_shapes, need)
        if res_2d is None:
            continue
        per_cond["planar_2d"] = res_2d

        worst_dv = max(per_cond[c]["min_decoy_vertex_px"] for c in OBLIQUE_CONDITIONS)
        worst_dp = max(per_cond[c]["min_decoy_poly_px"] for c in OBLIQUE_CONDITIONS)

        candidates_by_Condition = {}
        context_by_condition = {}
        crowding_by_condition = {}
        all_used_edges = set(faces)
        for cond in CONDITIONS:
            cset = set(faces) | set(per_cond[cond]["decoys"])
            all_used_edges.update(cset)
            candidates_by_Condition[cond] = sorted(
                cset, key=lambda e: deterministic_key(seed, f"trace-slot-{cond}-{v}-{e}")
            )
            context_by_condition[cond] = [int(e) for e in per_cond[cond]["context"]]
            crowding_by_condition[cond] = int(per_cond[cond]["crowding"])

        rep_crowding = int(round(sum(crowding_by_condition.values()) / len(CONDITIONS)))
        candidates_by_deg[deg].append(
            {
                "vertex": v,
                "deg": deg,
                "candidatesByCondition": candidates_by_Condition,
                "contextByCondition": context_by_condition,
                "crowdingByCondition": crowding_by_condition,
                "crowding": rep_crowding,
                "worst_decoy_vertex_px": worst_dv,
                "worst_decoy_poly_px": worst_dp,
                "all_used_edges": all_used_edges,
                "detail": {
                    c: {
                        "min_decoy_vertex_px": per_cond[c]["min_decoy_vertex_px"],
                        "min_decoy_poly_px": per_cond[c]["min_decoy_poly_px"],
                    }
                    for c in CONDITIONS
                },
            }
        )

    main_items: list[dict] = []
    used_vertices: set[int] = set()
    used_edges: set[int] = set()
    diagnostics: dict[str, object] = {}

    for deg in (2, 3):
        rows = sorted(
            candidates_by_deg[deg],
            key=lambda r: (r["worst_decoy_vertex_px"], r["worst_decoy_poly_px"], deterministic_key(seed, f"tr-{r['vertex']}")),
        )
        picked: list[dict] = []
        for r in rows:
            if len(picked) == 4:
                break
            if not (r["all_used_edges"] & used_edges):
                picked.append(r)
                used_vertices.add(r["vertex"])
                used_edges.update(r["all_used_edges"])
        for r in rows:
            if len(picked) == 4:
                break
            if r["vertex"] not in used_vertices:
                picked.append(r)
                used_vertices.add(r["vertex"])
                used_edges.update(r["all_used_edges"])
        if len(picked) < 4:
            raise ValueError(f"Insufficient close-distractor deg={deg} tracing items across all 2.5D conditions: got {len(picked)}")
        main_items.extend(picked)
        diagnostics[f"deg{deg}_pool"] = len(rows)

    rem_deg2 = [r for r in candidates_by_deg[2] if r["vertex"] not in used_vertices]
    rem_deg2.sort(key=lambda r: (r["worst_decoy_vertex_px"], r["vertex"]))
    if not rem_deg2:
        raise ValueError("No remaining tracing candidate for practice trial.")
    practice_items = [rem_deg2[0]]

    def sanitize(item: dict, item_id: str) -> dict:
        return {
            "id": item_id,
            "vertex": int(item["vertex"]),
            "candidatesByCondition": {c: [int(e) for e in item["candidatesByCondition"][c]] for c in CONDITIONS},
            "contextByCondition": {c: [int(e) for e in item["contextByCondition"][c]] for c in CONDITIONS},
            "crowdingByCondition": {c: int(item["crowdingByCondition"][c]) for c in CONDITIONS},
            "crowding": int(item["crowding"]),
        }

    main_sanitized = [sanitize(r, f"trace-{idx + 1:02d}") for idx, r in enumerate(main_items)]
    practice_sanitized = [sanitize(practice_items[0], "prac-trace-01")]
    diagnostics["selected_tracing"] = [
        {
            "id": f"trace-{idx + 1:02d}",
            "vertex": r["vertex"],
            "deg": r["deg"],
            "worst_decoy_vertex_px": r["worst_decoy_vertex_px"],
            "worst_decoy_poly_px": r["worst_decoy_poly_px"],
            "detail": r["detail"],
        }
        for idx, r in enumerate(main_items)
    ]
    return main_sanitized, practice_sanitized, diagnostics


def select_sharing_items(
    members: dict[int, set[int]],
    incidence: dict[int, set[int]],
    cond_geom: dict[str, dict],
    valid_shapes: set[int],
    excluded_edges: set[int],
    seed: int,
) -> tuple[list[dict], list[dict], dict]:
    """Select 16 main (8 shared, 8 disjoint) + 1 practice sharing item valid across all 4 conditions."""
    ids = sorted(valid_shapes)
    trees = {c: STRtree([cond_geom[c]["shapes"][i] for i in ids]) for c in CONDITIONS}
    groups: dict[bool, list[dict]] = {True: [], False: []}

    ref_cond = "fixed_xy_25d"
    for a in ids:
        for idx_b in trees[ref_cond].query(cond_geom[ref_cond]["shapes"][a]):
            b = ids[idx_b]
            if a >= b or a in excluded_edges or b in excluded_edges:
                continue
            common = members[a] & members[b]
            if len(common) > 1:
                continue

            context_by_cond = {}
            crowding_by_cond = {}
            ok = True
            for cond in CONDITIONS:
                g = cond_geom[cond]
                if cond != "planar_2d" and g["layers"][a] == g["layers"][b]:
                    ok = False
                    break
                inter = g["shapes"][a].intersection(g["shapes"][b])
                if inter.is_empty or inter.area <= 0:
                    ok = False
                    break
                overlap_frac = inter.area / min(g["shapes"][a].area, g["shapes"][b].area)
                if overlap_frac < MIN_SHARING_OVERLAP_FRAC:
                    ok = False
                    break
                probe = inter.representative_point()
                cover = sorted(ids[k] for k in trees[cond].query(probe, predicate="within") if ids[k] not in (a, b))
                extra = sorted(
                    (i for i in ids if i not in (a, b) and i not in cover),
                    key=lambda i: (g["shapes"][i].distance(probe), i),
                )
                context_by_cond[cond] = (cover + extra)[:8]
                crowding_by_cond[cond] = len(cover)
            if not ok:
                continue

            max_deg = max(len(incidence[v]) for v in (members[a] | members[b]))
            swap = deterministic_key(seed, f"ab-{a}-{b}")[0] % 2 == 1
            pair = [b, a] if swap else [a, b]
            rep_crowding = int(round(sum(crowding_by_cond.values()) / len(CONDITIONS)))
            groups[bool(common)].append(
                {
                    "pair": pair,
                    "contextByCondition": context_by_cond,
                    "crowdingByCondition": crowding_by_cond,
                    "crowding": rep_crowding,
                    "maxDegree": max_deg,
                    "truth": bool(common),
                }
            )

    chosen_main: list[dict] = []
    used_pairs: set[frozenset[int]] = set()
    used_pair_edges: set[int] = set()
    diagnostics: dict[str, object] = {}

    for truth in (True, False):
        pool = sorted(
            groups[truth],
            key=lambda r: (r["crowding"], r["maxDegree"], deterministic_key(seed, f"sh-{r['pair'][0]}-{r['pair'][1]}")),
        )
        if len(pool) < (9 if truth else 8):
            raise ValueError(f"Insufficient sharing pairs for truth={truth}: got {len(pool)}")
        picked: list[dict] = []
        picked_idx: set[int] = set()
        for q in range(8):
            target = (2 * q + 1) * len(pool) // 16
            window = sorted(range(len(pool)), key=lambda idx: (abs(idx - target), idx))
            chosen_idx = None
            for idx in window:
                if idx in picked_idx:
                    continue
                if not (set(pool[idx]["pair"]) & used_pair_edges):
                    chosen_idx = idx
                    break
            if chosen_idx is None:
                chosen_idx = next(idx for idx in window if idx not in picked_idx)
            picked_idx.add(chosen_idx)
            picked.append(pool[chosen_idx])
            used_pairs.add(frozenset(pool[chosen_idx]["pair"]))
            used_pair_edges.update(pool[chosen_idx]["pair"])
        chosen_main.extend(picked)
        diagnostics[f"sharing_{'shared' if truth else 'disjoint'}_pool"] = len(pool)

    prac_candidates = [
        r for r in groups[True]
        if frozenset(r["pair"]) not in used_pairs and not (set(r["pair"]) & used_pair_edges) and 1 <= r["crowding"] <= 4
    ]
    joint_layers = cond_geom["joint_free_xy_25d"]["layers"]
    prac_candidates.sort(
        key=lambda r: (
            abs(joint_layers[r["pair"][0]] - joint_layers[r["pair"][1]]) != 1,
            deterministic_key(seed, f"prac-{r['pair']}"),
        )
    )
    if not prac_candidates:
        prac_candidates = [r for r in groups[True] if frozenset(r["pair"]) not in used_pairs]
    chosen_practice = [prac_candidates[0]]

    chosen_main.sort(key=lambda r: deterministic_key(seed, f"mix-{r['pair'][0]}-{r['pair'][1]}"))

    def sanitize(item: dict, item_id: str) -> dict:
        return {
            "id": item_id,
            "pair": [int(item["pair"][0]), int(item["pair"][1])],
            "labels": ["A", "B"],
            "contextByCondition": {c: [int(e) for e in item["contextByCondition"][c]] for c in CONDITIONS},
            "crowdingByCondition": {c: int(item["crowdingByCondition"][c]) for c in CONDITIONS},
            "crowding": int(item["crowding"]),
        }

    main_sanitized = [sanitize(r, f"share-{idx + 1:02d}") for idx, r in enumerate(chosen_main)]
    practice_sanitized = [sanitize(chosen_practice[0], "prac-share-01")]
    return main_sanitized, practice_sanitized, diagnostics


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--planar-source", type=Path, default=DEFAULT_SOURCES["planar_2d"])
    parser.add_argument("--sequential-source", type=Path, default=DEFAULT_SOURCES["sequential_2d_z"])
    parser.add_argument("--fixed-source", type=Path, default=DEFAULT_SOURCES["fixed_xy_25d"])
    parser.add_argument("--joint-source", type=Path, default=DEFAULT_SOURCES["joint_free_xy_25d"])
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--seed", type=int, default=SEED)
    args = parser.parse_args()

    source_paths = {
        "planar_2d": args.planar_source.resolve(),
        "sequential_2d_z": args.sequential_source.resolve(),
        "fixed_xy_25d": args.fixed_source.resolve(),
        "joint_free_xy_25d": args.joint_source.resolve(),
    }
    out_dir = args.output_dir.resolve()

    study_data, data_stats = build_study_dataset(source_paths)
    data_path = out_dir / "data" / "dblp_tvcg_conditions.json"
    write_json(data_path, study_data)
    data_sha = sha256_bytes(data_path.read_bytes())

    members, incidence, cond_geom, valid_shapes = parse_condition_geometries(study_data)
    tracing_main, tracing_prac, tracing_diag = select_tracing_items(
        members, incidence, cond_geom, valid_shapes, args.seed
    )

    excluded_edges: set[int] = set()
    for item in tracing_main + tracing_prac:
        for cond in CONDITIONS:
            excluded_edges.update(item["candidatesByCondition"][cond])

    sharing_main, sharing_prac, sharing_diag = select_sharing_items(
        members, incidence, cond_geom, valid_shapes, excluded_edges, args.seed
    )

    items_bundle = {
        "protocol": 4,
        "seed": args.seed,
        "dataset": "dblp_tvcg",
        "datasetPath": "data/dblp_tvcg_conditions.json",
        "datasetSha256": data_sha,
        "svg": {
            "width": SVG_WIDTH,
            "height": SVG_HEIGHT,
            "azimuthDeg": AZIMUTH_DEG,
            "elevationDeg": ELEVATION_DEG,
            "zBase": Z_BASE,
        },
        "sharingConditions": list(CONDITIONS),
        "tracingConditions": list(CONDITIONS),
        "practice": {
            "sharing": sharing_prac,
            "tracing": tracing_prac,
        },
        "sharing": sharing_main,
        "tracing": tracing_main,
    }
    items_path = out_dir / "items.json"
    write_json(items_path, items_bundle)
    items_sha = sha256_bytes(items_path.read_bytes())

    commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    manifest = {
        "generatedAtUtc": datetime.now(timezone.utc).isoformat(),
        "gitCommit": commit,
        "python": platform.python_version(),
        "shapely": shapely.__version__,
        "seed": args.seed,
        "sourceLayouts": {
            cond: {
                "path": p.relative_to(ROOT).as_posix() if p.is_relative_to(ROOT) else str(p),
                "sha256": sha256_bytes(p.read_bytes()),
            }
            for cond, p in source_paths.items()
        },
        "studyDatasetPath": "data/dblp_tvcg_conditions.json",
        "studyDatasetSha256": data_sha,
        "itemsSha256": items_sha,
        "datasetStats": data_stats,
        "selectionDiagnostics": {**sharing_diag, **tracing_diag},
    }
    write_json(out_dir / "generation_manifest.json", manifest)
    print(f"Generated {items_path} (sha256={items_sha[:12]}...) with {len(sharing_main)} sharing + {len(tracing_main)} tracing + 2 practice items.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
