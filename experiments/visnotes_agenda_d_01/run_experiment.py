"""Freeze the two reading tasks from their existing proposed placements."""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import platform
import subprocess
import time

import shapely
from shapely import LineString, Point, Polygon


ROOT = Path(__file__).resolve().parents[2]
BASELINE = ROOT / "results/experiments/visnotes_polygon_trace_01"
DATASETS = ("dblp", "original")
SEED = 17


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def priority(dataset, key):
    return sha256(f"{SEED}/{dataset}/{key}".encode()).digest()


def load_geometry(data):
    points = {i: (x, y) for i, x, y in data["vertices"]}
    levels = {i: z for i, z, _ in data["edges"]}
    members = {i: set(vertices) for i, _, vertices in data["edges"]}
    shapes = {}
    for i, _, vertices in data["edges"]:
        if len(members[i]) >= 3:
            polygon = Polygon([points[v] for v in vertices])
            if polygon.is_valid and polygon.area > 0:
                shapes[i] = polygon
    return points, levels, members, shapes


def freeze_sharing(old, shapes, members):
    rows = []
    for source in old["items"]:
        a, b = source["pair"]
        intersection = shapes[a].intersection(shapes[b])
        overlap_fraction = intersection.area / min(shapes[a].area, shapes[b].area)
        shared = members[a] & members[b]
        if len(shared) not in (0, 1) or overlap_fraction < 0.1:
            raise ValueError(f"Pair {(a, b)} fails the eligibility test.")
        probe = intersection.representative_point()
        ordered = sorted(source["context"], key=lambda i: (shapes[i].distance(probe), i))
        rows.append({**source, "context": ordered[:8], "oldContextSize": len(ordered),
                     "overlapFraction": overlap_fraction})
    if len({tuple(row["pair"]) for row in rows}) != 16:
        raise ValueError("Expected 16 distinct sharing pairs.")
    for shared_count in (0, 1):
        if sum(len(members[a] & members[b]) == shared_count for a, b in (r["pair"] for r in rows)) != 8:
            raise ValueError("Expected eight sharing pairs per truth value.")
    return rows


def freeze_tracing(dataset, points, levels, members, shapes, sharing):
    from math import cos, radians, sin, sqrt

    prior_pairs = {frozenset(row["pair"]) for row in sharing}
    all_incidence = defaultdict(set)
    for edge, vertices in members.items():
        for vertex in vertices:
            all_incidence[vertex].add(edge)

    extent = max(max(axis) - min(axis) for axis in zip(*points.values()))
    angle = radians(35)

    def project(x, y, z):
        return ((y - x) / sqrt(2), sin(angle) * (x + y) / sqrt(2) - cos(angle) * z * extent / 100)

    projected = {
        i: Polygon([project(x, y, levels[i]) for x, y in ring.exterior.coords])
        for i, ring in shapes.items()
    }
    eligible = defaultdict(list)
    for vertex, incident in all_incidence.items():
        faces = incident & shapes.keys()
        occupied = {levels[i] for i in incident}
        if len(faces) not in (2, 3) or len({levels[i] for i in faces}) < 2:
            continue
        if any(pair <= faces for pair in prior_pairs):
            continue
        span = max(occupied) - min(occupied)
        xy = Point(points[vertex])
        pillar = LineString([project(*points[vertex], min(occupied)), project(*points[vertex], max(occupied))])
        distractors = [i for i, polygon in projected.items() if i not in incident and polygon.intersects(pillar)]
        if len(distractors) < 4 - len(faces):
            continue
        distractors.sort(key=lambda i: (shapes[i].distance(xy), i))
        decoys = distractors[:4 - len(faces)]
        candidates = sorted(faces | set(decoys), key=lambda i: priority(dataset, f"{vertex}/{i}"))
        background = [i for i in shapes if i not in candidates and i not in incident]
        background.sort(key=lambda i: (projected[i].distance(pillar), shapes[i].distance(xy), i))
        eligible[len(faces)].append({"vertex": vertex, "candidates": candidates, "context": background[:4],
                                     "crowding": len(distractors), "span": span})

    chosen = []
    for size in (2, 3):
        pool = sorted(eligible[size], key=lambda r: (r["crowding"], priority(dataset, r["vertex"])))
        if len(pool) < 4:
            raise ValueError(f"Only {len(pool)} eligible {dataset} tracing cases with {size} connected faces.")
        # Sample each density quartile before any response or styling is examined.
        chosen.extend(pool[(2 * q + 1) * len(pool) // 8] for q in range(4))
    return chosen, {size: len(pool) for size, pool in eligible.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new output directory")
    parser.add_argument("--dataset", choices=DATASETS, default="dblp")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    source = BASELINE / "reading-items.json"
    started = time.perf_counter()
    old_items = json.loads(source.read_bytes())["datasets"]
    bundle = {"protocol": 2, "seed": SEED, "sourceItemsSha256": digest(source), "datasets": {}}
    for dataset in (args.dataset,):
        path = BASELINE / f"{dataset}.json"
        fingerprint = digest(path)
        if fingerprint != old_items[dataset]["sha256"]:
            raise ValueError(f"Input fingerprint mismatch for {dataset}.")
        points, levels, members, shapes = load_geometry(json.loads(path.read_bytes()))
        sharing = freeze_sharing(old_items[dataset], shapes, members)
        tracing, eligible = freeze_tracing(dataset, points, levels, members, shapes, sharing)
        bundle["datasets"][dataset] = {"sha256": fingerprint, "sharing": sharing, "tracing": tracing,
                                       "eligibleTracing": eligible}

    settings = {"python": platform.python_version(), "shapely": shapely.__version__,
                "commit": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
                "runnerSha256": digest(Path(__file__)), "seed": SEED,
                "wallSeconds": time.perf_counter() - started, "cases": 1,
                "termination": "completed", "command": f"python -B experiments/visnotes_agenda_d_01/run_experiment.py {args.output.as_posix()} --dataset {args.dataset}"}
    for name, content in (("items.json", bundle), ("generation.json", settings)):
        with (args.output / name).open("x", encoding="utf-8", newline="\n") as handle:
            json.dump(content, handle, ensure_ascii=False, indent=2)
            handle.write("\n")


if __name__ == "__main__":
    main()
