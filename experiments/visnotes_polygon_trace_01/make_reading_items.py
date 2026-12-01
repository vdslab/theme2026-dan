"""Freeze pilot pairs using only input XY, incidence and the published exclusion list."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
from statistics import median
import time

import shapely
from shapely import Polygon, STRtree


EXCLUDED = {"original": {(49, 169), (46, 49)}, "dblp": {(27, 338), (112, 235), (0, 2), (0, 182)}}
SEED = 17


def priority(dataset, pair):
    return sha256(f"{SEED}/{dataset}/{pair[0]}/{pair[1]}".encode()).digest()


def freeze(dataset, source):
    raw = source.read_bytes()
    data = json.loads(raw)
    points = {i: (x, y) for i, x, y in data["vertices"]}
    incidence = Counter()
    members, shapes = {}, {}
    for edge, _, ids in data["edges"]:
        unique = set(ids)
        incidence.update(unique)
        if len(unique) < 3:
            continue
        shape = Polygon([points[v] for v in ids])
        if shape.is_valid and shape.area > 0:
            shapes[edge], members[edge] = shape, unique
    ids = sorted(shapes)
    tree = STRtree([shapes[i] for i in ids])
    groups = defaultdict(list)
    for a in ids:
        for j in tree.query(shapes[a]):
            b = ids[j]
            if a >= b or (a, b) in EXCLUDED[dataset]:
                continue
            common = members[a] & members[b]
            if len(common) > 1:
                continue
            overlap = shapes[a].intersection(shapes[b])
            if overlap.area < .1 * min(shapes[a].area, shapes[b].area):
                continue
            probe = overlap.representative_point()
            cover = sorted(ids[k] for k in tree.query(probe, predicate="within") if ids[k] not in (a, b))
            degree = max(incidence[node] for node in members[a] | members[b])
            groups[bool(common)].append((a, b, degree, cover, probe))
    items, stats = [], {}
    for truth in (False, True):
        rows = groups[truth]
        if len(rows) < 8:
            raise ValueError(f"Insufficient eligible cases for {dataset}.")
        d_cut, c_cut = median(r[2] for r in rows), median(len(r[3]) for r in rows)
        bins = defaultdict(list)
        for row in sorted(rows, key=lambda r: priority(dataset, r[:2])):
            bins[(row[2] > d_cut, len(row[3]) > c_cut)].append(row)
        counts = {}
        ordered = [(d, c) for d in (False, True) for c in (False, True)]
        for key in ordered:
            counts[str(key)] = {"eligible": len(bins[key]), "selected": 0}
        selected = 0
        while selected < 8:
            for key in ordered:
                if selected == 8 or not bins[key]:
                    continue
                a, b, degree, cover, probe = bins[key].pop(0)
                extra = sorted((i for i in ids if i not in {a, b} and i not in cover),
                               key=lambda i: (shapes[i].distance(probe), i))[:8]
                items.append({"pair": [a, b], "context": sorted(cover + extra),
                              "maxDegree": degree, "crowding": len(cover)})
                counts[str(key)]["selected"] += 1
                selected += 1
        stats["shared" if truth else "disjoint"] = {"degree_median": d_cut, "crowding_median": c_cut,
                                                     "strata": counts}
    items.sort(key=lambda r: priority(dataset, r["pair"]))
    return {"sha256": sha256(raw).hexdigest(), "items": items, "selection": stats}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True, help="new reading-items.json path")
    args = parser.parse_args()
    result = {"protocol": 1, "seed": SEED, "shapely": shapely.__version__, "datasets": {}}
    start = time.monotonic()
    for name in ("original", "dblp"):
        now = time.monotonic()
        result["datasets"][name] = freeze(name, args.inputs / f"{name}.json")
        if time.monotonic() - now > 120 or time.monotonic() - start > 300:
            raise TimeoutError("Reading item selection exceeded its budget")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(result, f, ensure_ascii=False, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
