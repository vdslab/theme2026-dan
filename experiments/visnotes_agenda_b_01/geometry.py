"""One guarded smoothing sweep and an independent measurement of saved geometry."""

from collections import Counter, defaultdict
from itertools import combinations
from math import pi, tan
from statistics import mean, median
from time import monotonic

import numpy as np
from shapely.geometry import Point, Polygon
from shapely.strtree import STRtree

from experiments.tree_optimization_comparison_01.review_results import evaluate, make_geometry
from experiments.visnotes_metrics import incidence_metrics, overlap_bounds
from experiments.visnotes_polygon_trace_01.shape_experiment import (
    boundary, faces_of, measure_face,
)
from solve_layers import dsatur_coloring


AREA_THRESHOLD = 1e-9
REG = 1e-5


def same_layer_collision(faces, trial, peers):
    """Include pairs where both polygons changed through the same moved vertex."""
    for eid, candidate in trial.items():
        for other in peers[eid]:
            if other in trial and other < eid:
                continue
            polygon = trial.get(other, faces[other]).polygon
            if (candidate.polygon.intersects(polygon)
                    and candidate.polygon.intersection(polygon).area > AREA_THRESHOLD):
                return tuple(sorted((eid, other)))
    return None


def guarded_smooth(xy, edges, fixed_layers, deadline):
    """Match the archived smoother, then reject any new fixed-layer collision."""
    xy = dict(xy)
    faces, invalid = faces_of(xy, edges)
    if invalid:
        raise ValueError(f"Invalid baseline faces: {invalid}")
    areas = {eid: face.polygon.area for eid, face in faces.items()}
    by_layer = defaultdict(list)
    incident = defaultdict(list)
    for eid, face in faces.items():
        by_layer[fixed_layers[eid]].append(eid)
        for pos, vertex in enumerate(face.ids):
            incident[vertex].append((eid, pos))
    peers = {eid: [other for other in by_layer[fixed_layers[eid]] if other != eid] for eid in faces}
    attempts = Counter()
    moves, rejected = [], []
    for vertex, neighbors in sorted(incident.items()):
        if monotonic() >= deadline:
            raise TimeoutError("guarded sweep exceeded its budget")
        angle, target, pos = min((faces[eid].angles[j], eid, j) for eid, j in neighbors)
        if angle >= 30:
            continue
        face = faces[target]
        original = xy[vertex]
        left = xy[face.ids[pos - 1]]
        right = xy[face.ids[(pos + 1) % len(face.ids)]]
        direction = (left + right) / 2 - original
        distance = np.linalg.norm(direction)
        if distance == 0:
            continue
        edge_length = min(np.linalg.norm(left - original), np.linalg.norm(right - original))
        old_cost = sum(faces[eid].regularity for eid, _ in neighbors)
        for fraction in (.15, .075, .0375):
            attempts["tested"] += 1
            xy[vertex] = original + direction * min(1, edge_length * fraction / distance)
            trial = {eid: measure_face(xy, faces[eid].ids) for eid, _ in neighbors}
            move = {"vertex": vertex, "target_edge": target, "fraction": fraction}
            if any(not f or f.ccw != faces[eid].ccw for eid, f in trial.items()):
                attempts["invalid_or_reversed"] += 1
            elif any(not .9 <= f.polygon.area / areas[eid] <= 1.1 for eid, f in trial.items()):
                attempts["area_budget"] += 1
            elif trial[target].angles[pos] <= angle + 1e-8 or sum(
                    f.regularity for f in trial.values()) >= old_cost - 1e-8:
                attempts["no_improvement"] += 1
            elif collision := same_layer_collision(faces, trial, peers):
                attempts["same_layer_collision"] += 1
                rejected.append({**move, "colliding_edge_ids": collision})
            else:
                attempts["accepted"] += 1
                moves.append(move)
                faces.update(trial)
                break
            xy[vertex] = original
    return xy, {"trials": dict(attempts), "moves": moves, "collision_rejections": rejected}


def face_records(xy, edges):
    """Measure the actual rings without repairing them for shape statistics."""
    faces, invalid = {}, []
    for eid, members in edges.items():
        ring = boundary(members)
        if len(set(ring)) < 3:
            continue
        points = np.array([xy[vid] for vid in ring], dtype=float)
        polygon = Polygon(points)
        segments = np.roll(points, -1, axis=0) - points
        lengths = np.linalg.norm(segments, axis=1)
        if not polygon.is_valid or polygon.area <= 0:
            invalid.append(eid)
            continue
        previous = -np.roll(segments, 1, axis=0)
        angle_denominator = np.roll(lengths, 1) * lengths
        # The archived convention reports 180° for an undefined corner beside
        # coincident XY vertices. Record those segments separately for auditing.
        cosine = np.divide(np.einsum("ij,ij->i", previous, segments), angle_denominator,
                           out=np.full(len(ring), -1.0), where=angle_denominator != 0)
        angles = np.degrees(np.arccos(np.clip(cosine, -1, 1)))
        cross = segments[:, 0] * previous[:, 1] - segments[:, 1] * previous[:, 0]
        reflex = cross < 0 if polygon.exterior.is_ccw else cross > 0
        angles[reflex] = 360 - angles[reflex]
        n = len(ring)
        coincident = [(ring[i], ring[(i + 1) % n]) for i, length in enumerate(lengths) if length == 0]
        record = {"area": polygon.area, "ccw": polygon.exterior.is_ccw,
                  "coincident_xy_segments": coincident,
                  "minimum_angle_degrees": float(angles.min()),
                  "regular_polygon_ratio": polygon.length**2 / (4 * n * tan(pi / n) * polygon.area)}
        faces[eid] = (polygon, record)
    return faces, invalid


def containment(xy, edges, faces):
    """Index points and test strict interior, with membership from raw IDs."""
    ids = list(xy)
    tree = STRtree([Point(xy[vid]) for vid in ids])
    memberships = {eid: set(edges[eid]) for eid in faces}
    return {(eid, ids[i]) for eid, (polygon, _) in faces.items()
            for i in tree.query(polygon, predicate="contains") if ids[i] not in memberships[eid]}


def describe(values):
    return ({"mean": mean(values), "median": median(values), "min": min(values), "max": max(values)}
            if values else None)


def shape_metrics(xy, edges, reference_xy, reference_edges):
    reference, _ = face_records(reference_xy, reference_edges)
    faces, invalid = face_records(xy, edges)
    before = containment(reference_xy, reference_edges, reference)
    after = containment(xy, edges, faces)
    per_face = []
    reversals, area_outliers, worsening, new_coincident = [], [], [], []
    for eid, (_, row) in faces.items():
        row = {"edge_id": eid, **row}
        if eid in reference:
            old = reference[eid][1]
            row["area_ratio_to_baseline"] = row["area"] / old["area"]
            row["regularity_delta"] = row["regular_polygon_ratio"] - old["regular_polygon_ratio"]
            row["minimum_angle_delta_degrees"] = row["minimum_angle_degrees"] - old["minimum_angle_degrees"]
            if row["regularity_delta"] > 1e-8 or row["minimum_angle_delta_degrees"] < -1e-7:
                worsening.append(eid)
            if not .9 <= row["area_ratio_to_baseline"] <= 1.1:
                area_outliers.append(eid)
            if row["ccw"] != old["ccw"]:
                reversals.append(eid)
            for first, second in set(row["coincident_xy_segments"]) - set(old["coincident_xy_segments"]):
                new_coincident.append((eid, first, second))
        per_face.append(row)
    return {
        "valid_faces": len(faces), "invalid_edge_ids": invalid, "reversed_edge_ids": reversals,
        "area_outlier_edge_ids": area_outliers, "worsened_edge_ids": worsening, "per_face": per_face,
        "faces_with_coincident_xy_segments": sum(bool(row["coincident_xy_segments"]) for row in per_face),
        "added_coincident_xy_segments": sorted(new_coincident),
        "regular_polygon_ratio": describe([row["regular_polygon_ratio"] for row in per_face]),
        "minimum_angle_degrees": describe([row["minimum_angle_degrees"] for row in per_face]),
        "nonmember_containment": {"count": len(after), "added_face_vertex_pairs": sorted(after - before),
                                  "removed_face_vertex_pairs": sorted(before - after)},
    }


def graph_metrics(path):
    geometry = make_geometry(path, REG)
    shared_counts = {(a, b): count for a, b, count in geometry.pair_counts}
    counts = Counter(min(3, shared_counts[pair]) for pair in geometry.overlaps)
    bounds = overlap_bounds(geometry.size, geometry.overlaps)
    colors = dsatur_coloring(geometry.size, geometry.overlaps)
    levels = [colors[i] for i in range(geometry.size)]
    return geometry, levels, {"bounds": bounds,
                              "overlaps_by_shared_count": dict(zip(("0", "1", "2", "3+"),
                                                                   [counts[i] for i in range(4)])),
                              "overlaps_sha256": geometry.hashes["overlaps_sha256"],
                              "dsatur": layer_metrics(geometry, levels)}


def layer_metrics(geometry, levels):
    return {**evaluate(geometry, levels), **incidence_metrics(geometry, levels)}


def check_clique(witness, overlaps):
    pairs = set(overlaps)
    if len(set(witness)) != len(witness) or any(tuple(sorted(pair)) not in pairs
                                               for pair in combinations(witness, 2)):
        raise ValueError("invalid clique witness")
