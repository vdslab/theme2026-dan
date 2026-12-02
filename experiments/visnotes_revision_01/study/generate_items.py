#!/usr/bin/env python3
"""Generate leak-free, distance-hack-resistant items for the VisNotes revision reading study."""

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

from solve_layers_compact import initial_coloring
from solve_layers_tree import layout_metrics, prepare_problem


DEFAULT_SOURCE = ROOT / "results/experiments/visnotes_agenda_a_01/measure-01/dblp/full/seed-0/layout.json"
DEFAULT_OUTPUT_DIR = Path(__file__).resolve().parent
SEED = 20261214
SVG_WIDTH = 760
SVG_HEIGHT = 540
AZIMUTH_DEG = 45
ELEVATION_DEG = 35
Z_BASE = -1.5
SHARING_CONDITIONS = ("planar_2d", "layered_2d", "first_fit_25d", "proposed_25d")
TRACING_CONDITIONS = ("first_fit_25d", "proposed_25d")
MAX_CLOSE_DIST_PX = 7.5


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
    ff_layers: dict[int, int],
    prop_layers: dict[int, int],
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
    max_z = max(max(ff_layers[f], prop_layers[f]) for f in target_faces)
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


def build_study_dataset(source_path: Path) -> tuple[dict, dict, dict]:
    raw = json.loads(source_path.read_text(encoding="utf-8"))
    input_payload = {
        "nodes": [{"id": n["id"], "x": float(n["x"]), "y": float(n["y"])} for n in raw["nodes"]],
        "hyperedges": [{"id": e["id"], "nodes": list(e["nodes"])} for e in raw["hyperedges"]],
    }
    problem = prepare_problem(input_payload, reg=1e-5)
    ff_arr = initial_coloring(problem, "greedy-input").tolist()
    prop_list = [int(e["layer"]) for e in raw["hyperedges"]]

    ff_metrics = layout_metrics(problem, ff_arr)
    prop_metrics = layout_metrics(problem, prop_list)
    if ff_metrics["overlap_violation_count"] != 0 or prop_metrics["overlap_violation_count"] != 0:
        raise ValueError("Input layout has overlap constraint violations.")

    # Anonymized public-safe dataset (no author names or paper titles)
    study_data = {
        "schema": 3,
        "dataset": "dblp_tvcg",
        "vertices": [[int(n["id"]), float(n["x"]), float(n["y"])] for n in raw["nodes"]],
        "edges": [
            [int(e["id"]), int(prop_list[idx]), int(ff_arr[idx]), [int(v) for v in e["nodes"]]]
            for idx, e in enumerate(raw["hyperedges"])
        ],
    }
    stats = {
        "nodes": len(study_data["vertices"]),
        "hyperedges": len(study_data["edges"]),
        "first_fit": {
            "layers": int(ff_metrics["used_layer_count"]),
            "pillar_length": float(ff_metrics["pillar_length"]),
            "l2_scaled_qp": float(ff_metrics["l2_scaled_qp"]),
            "overlap_violations": int(ff_metrics["overlap_violation_count"]),
        },
        "proposed": {
            "layers": int(prop_metrics["used_layer_count"]),
            "pillar_length": float(prop_metrics["pillar_length"]),
            "l2_scaled_qp": float(prop_metrics["l2_scaled_qp"]),
            "overlap_violations": int(prop_metrics["overlap_violation_count"]),
        },
    }
    return raw, study_data, stats


def parse_geometry(study_data: dict):
    points = {vid: (x, y) for vid, x, y in study_data["vertices"]}
    prop_layers = {eid: pz for eid, pz, _, _ in study_data["edges"]}
    ff_layers = {eid: fz for eid, _, fz, _ in study_data["edges"]}
    rings = {eid: nodes for eid, _, _, nodes in study_data["edges"]}
    members = {eid: set(nodes) for eid, _, _, nodes in study_data["edges"]}
    shapes = {}
    for eid, nodes in rings.items():
        if len(members[eid]) >= 3:
            poly = Polygon([points[v] for v in nodes])
            if poly.is_valid and poly.area > 0:
                shapes[eid] = poly

    incidence = defaultdict(set)
    for eid, vs in members.items():
        for v in vs:
            incidence[v].add(eid)

    xs = [x for x, _ in points.values()]
    ys = [y for _, y in points.values()]
    extent = max(max(xs) - min(xs), max(ys) - min(ys), 1e-6)
    step = extent / 100.0
    return points, prop_layers, ff_layers, rings, members, shapes, incidence, step


def select_tracing_items(
    points, prop_layers, ff_layers, rings, members, shapes, incidence, step, seed: int
) -> tuple[list[dict], list[dict], dict]:
    """Select 8 main (4 deg-2, 4 deg-3) + 1 practice tracing item with close distractors."""
    candidates_by_deg: dict[int, list[dict]] = {2: [], 3: []}
    for v, eids in sorted(incidence.items()):
        if not eids.issubset(shapes.keys()) or len(eids) not in (2, 3):
            continue
        deg = len(eids)
        faces = sorted(eids)
        if len({ff_layers[e] for e in faces}) < 2 or len({prop_layers[e] for e in faces}) < 2:
            continue
        need = 4 - deg
        pt_v = Point(points[v])
        to_svg0, _ = compute_25d_projector(points, members, ff_layers, prop_layers, faces, step)
        nearby = {
            e for e in shapes if e not in eids and shapes[e].distance(pt_v) < 8.0 * step
        }
        for layers in (ff_layers, prop_layers):
            zs = {layers[f] for f in faces}
            pil0 = LineString([to_svg0(*points[v], min(zs)), to_svg0(*points[v], max(zs))])
            for e in shapes:
                if e in eids:
                    continue
                dv = min(Point(to_svg0(*points[u], layers[e])).distance(pil0) for u in members[e])
                if dv < 30.0:
                    nearby.add(e)
        pool = sorted(nearby, key=lambda e: (shapes[e].distance(pt_v), shapes[e].area, e))[:14]
        if len(pool) < need:
            continue

        best = None
        for decoys in combinations(pool, need):
            cands = faces + list(decoys)
            to_svg, _ = compute_25d_projector(points, members, ff_layers, prop_layers, cands, step)
            worst_dv = 0.0
            worst_dp = 0.0
            detail = {}
            for mn, layers in (("first_fit", ff_layers), ("proposed", prop_layers)):
                zs = {layers[f] for f in faces}
                pil = LineString([to_svg(*points[v], min(zs)), to_svg(*points[v], max(zs))])
                dvs = [min(Point(to_svg(*points[u], layers[e])).distance(pil) for u in members[e]) for e in decoys]
                dps = [Polygon([to_svg(*points[u], layers[e]) for u in rings[e]]).distance(pil) for e in decoys]
                worst_dv = max(worst_dv, min(dvs))
                worst_dp = max(worst_dp, min(dps))
                detail[mn] = {"min_decoy_vertex_px": min(dvs), "min_decoy_poly_px": min(dps)}
            score = (round(worst_dv, 4), round(worst_dp, 4), tuple(decoys))
            if best is None or score < best[0]:
                best = (score, list(decoys), detail)

        if best is None or best[0][0] > MAX_CLOSE_DIST_PX:
            continue

        decoys = best[1]
        cands_set = set(faces) | set(decoys)
        # Choose 4 nearby context polygons (not candidates and not incident to v)
        to_svg, _ = compute_25d_projector(points, members, ff_layers, prop_layers, sorted(cands_set), step)
        zs_pr = {prop_layers[f] for f in faces}
        pil_pr = LineString([to_svg(*points[v], min(zs_pr)), to_svg(*points[v], max(zs_pr))])
        bg_pool = [e for e in shapes if e not in cands_set and e not in eids]
        bg_pool.sort(
            key=lambda e: (
                Polygon([to_svg(*points[u], prop_layers[e]) for u in rings[e]]).distance(pil_pr),
                shapes[e].distance(pt_v),
                e,
            )
        )
        pillar_crossings = sum(
            1
            for e in shapes
            if e not in eids
            and Polygon([to_svg(*points[u], prop_layers[e]) for u in rings[e]]).intersects(pil_pr)
        )
        ordered_cands = sorted(cands_set, key=lambda e: deterministic_key(seed, f"trace-slot-{v}-{e}"))
        candidates_by_deg[deg].append(
            {
                "vertex": v,
                "deg": deg,
                "candidates": ordered_cands,
                "context": bg_pool[:4],
                "crowding": int(pillar_crossings),
                "worst_decoy_vertex_px": best[0][0],
                "worst_decoy_poly_px": best[0][1],
                "decoys_internal": decoys,
                "detail": best[2],
            }
        )

    main_items: list[dict] = []
    practice_items: list[dict] = []
    used_vertices: set[int] = set()
    used_decoys: set[int] = set()
    diagnostics: dict[str, object] = {}

    for deg in (2, 3):
        rows = sorted(
            candidates_by_deg[deg],
            key=lambda r: (r["worst_decoy_vertex_px"], r["worst_decoy_poly_px"], deterministic_key(seed, f"tr-{r['vertex']}")),
        )
        picked: list[dict] = []
        # Prefer disjoint decoy sets across selected items while keeping worst_dv <= MAX_CLOSE_DIST_PX
        for r in rows:
            if len(picked) == 4:
                break
            if not (set(r["decoys_internal"]) & used_decoys):
                picked.append(r)
                used_vertices.add(r["vertex"])
                used_decoys.update(r["decoys_internal"])
        for r in rows:
            if len(picked) == 4:
                break
            if r["vertex"] not in used_vertices:
                picked.append(r)
                used_vertices.add(r["vertex"])
                used_decoys.update(r["decoys_internal"])
        if len(picked) < 4:
            raise ValueError(f"Insufficient close-distractor deg={deg} tracing items: got {len(picked)}")
        main_items.extend(picked)
        diagnostics[f"deg{deg}_pool"] = len(rows)

    # Pick 1 practice tracing item disjoint from main_items (from remaining deg=2 pool)
    rem_deg2 = [r for r in candidates_by_deg[2] if r["vertex"] not in used_vertices]
    rem_deg2.sort(key=lambda r: (r["worst_decoy_vertex_px"], r["vertex"]))
    if not rem_deg2:
        raise ValueError("No remaining tracing candidate for practice trial.")
    practice_items.append(rem_deg2[0])

    def sanitize(item: dict, item_id: str) -> dict:
        return {
            "id": item_id,
            "vertex": int(item["vertex"]),
            "candidates": [int(e) for e in item["candidates"]],
            "context": [int(e) for e in item["context"]],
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
    points, prop_layers, ff_layers, members, shapes, incidence, excluded_edges: set[int], seed: int
) -> tuple[list[dict], list[dict], dict]:
    """Select 16 main (8 shared, 8 disjoint) + 1 practice sharing item stratified by crowding."""
    ids = sorted(shapes)
    tree = STRtree([shapes[i] for i in ids])
    groups: dict[bool, list[dict]] = {True: [], False: []}

    for a in ids:
        for idx_b in tree.query(shapes[a]):
            b = ids[idx_b]
            if a >= b:
                continue
            if a in excluded_edges or b in excluded_edges:
                continue
            common = members[a] & members[b]
            if len(common) > 1:
                continue
            if ff_layers[a] == ff_layers[b] or prop_layers[a] == prop_layers[b]:
                continue
            inter = shapes[a].intersection(shapes[b])
            if inter.is_empty or inter.area <= 0:
                continue
            overlap_frac = inter.area / min(shapes[a].area, shapes[b].area)
            if overlap_frac < 0.10:
                continue
            probe = inter.representative_point()
            cover = sorted(ids[k] for k in tree.query(probe, predicate="within") if ids[k] not in (a, b))
            extra = sorted(
                (i for i in ids if i not in (a, b) and i not in cover),
                key=lambda i: (shapes[i].distance(probe), i),
            )
            context = (cover + extra)[:8]
            max_deg = max(len(incidence[v]) for v in (members[a] | members[b]))
            swap = deterministic_key(seed, f"ab-{a}-{b}")[0] % 2 == 1
            pair = [b, a] if swap else [a, b]
            groups[bool(common)].append(
                {
                    "pair": pair,
                    "context": context,
                    "crowding": len(cover),
                    "maxDegree": max_deg,
                    "overlapFraction": overlap_frac,
                    "truth": bool(common),
                }
            )

    chosen_main: list[dict] = []
    chosen_practice: list[dict] = []
    used_pairs: set[frozenset[int]] = set()
    used_pair_edges: set[int] = set()
    diagnostics: dict[str, object] = {}

    for truth in (True, False):
        pool = sorted(
            groups[truth],
            key=lambda r: (r["crowding"], r["maxDegree"], deterministic_key(seed, f"sh-{r['pair'][0]}-{r['pair'][1]}")),
        )
        if len(pool) < 9:
            raise ValueError(f"Insufficient sharing pairs for truth={truth}: got {len(pool)}")
        # Pick 8 items across crowding quantiles, preferring edge-disjoint pairs within each quantile window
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

    # Pick 1 practice sharing item disjoint from main pairs
    prac_candidates = [
        r for r in groups[True]
        if frozenset(r["pair"]) not in used_pairs and not (set(r["pair"]) & used_pair_edges) and 1 <= r["crowding"] <= 3
    ]
    prac_candidates.sort(key=lambda r: (abs(prop_layers[r["pair"][0]] - prop_layers[r["pair"][1]]) != 1, deterministic_key(seed, f"prac-{r['pair']}")))
    if not prac_candidates:
        prac_candidates = [r for r in groups[True] if frozenset(r["pair"]) not in used_pairs]
    chosen_practice.append(prac_candidates[0])

    # Sort main items deterministically so share-01..16 does not leak shared/disjoint block order
    chosen_main.sort(key=lambda r: deterministic_key(seed, f"mix-{r['pair'][0]}-{r['pair'][1]}"))

    def sanitize(item: dict, item_id: str) -> dict:
        return {
            "id": item_id,
            "pair": [int(item["pair"][0]), int(item["pair"][1])],
            "labels": ["A", "B"],
            "context": [int(c) for c in item["context"]],
            "crowding": int(item["crowding"]),
        }

    main_sanitized = [sanitize(r, f"share-{idx + 1:02d}") for idx, r in enumerate(chosen_main)]
    practice_sanitized = [sanitize(chosen_practice[0], "prac-share-01")]
    return main_sanitized, practice_sanitized, diagnostics


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=DEFAULT_SOURCE, help="input layout JSON")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR, help="study directory")
    parser.add_argument("--seed", type=int, default=SEED, help="deterministic selection seed")
    args = parser.parse_args()

    source_path = args.source.resolve()
    out_dir = args.output_dir.resolve()
    raw, study_data, data_stats = build_study_dataset(source_path)

    data_path = out_dir / "data" / "dblp_tvcg.json"
    write_json(data_path, study_data)
    data_sha = sha256_bytes(data_path.read_bytes())

    points, prop_layers, ff_layers, rings, members, shapes, incidence, step = parse_geometry(study_data)
    tracing_main, tracing_prac, tracing_diag = select_tracing_items(
        points, prop_layers, ff_layers, rings, members, shapes, incidence, step, args.seed
    )

    excluded_edges = set()
    for item in tracing_main + tracing_prac:
        excluded_edges.update(item["candidates"])

    sharing_main, sharing_prac, sharing_diag = select_sharing_items(
        points, prop_layers, ff_layers, members, shapes, incidence, excluded_edges, args.seed
    )

    items_bundle = {
        "protocol": 3,
        "seed": args.seed,
        "dataset": "dblp_tvcg",
        "datasetPath": "data/dblp_tvcg.json",
        "datasetSha256": data_sha,
        "svg": {
            "width": SVG_WIDTH,
            "height": SVG_HEIGHT,
            "azimuthDeg": AZIMUTH_DEG,
            "elevationDeg": ELEVATION_DEG,
            "zBase": Z_BASE,
        },
        "sharingConditions": list(SHARING_CONDITIONS),
        "tracingConditions": list(TRACING_CONDITIONS),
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
        "sourceLayoutPath": source_path.relative_to(ROOT).as_posix() if source_path.is_relative_to(ROOT) else str(source_path),
        "sourceLayoutSha256": sha256_bytes(source_path.read_bytes()),
        "studyDatasetPath": "data/dblp_tvcg.json",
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
