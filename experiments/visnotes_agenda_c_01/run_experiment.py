"""Render and independently review the matched display conditions from esa #9287."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import platform
import subprocess
import sys
import time

from shapely import LineString, Point, Polygon, STRtree, box
import shapely

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
ID = HERE.name
BUNDLE = ROOT / "results/experiments/visnotes_polygon_trace_01"
STYLE_CASES = json.loads((HERE / "cases.json").read_text(encoding="utf-8"))
GEOMETRY_EPSILON = 1e-7


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def write_json(path, data):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(data, stream, ensure_ascii=False, indent=2)
        stream.write("\n")


class Projection:
    def __init__(self, bundle, scene):
        self.xy = {vertex: (x, y) for vertex, x, y in bundle["vertices"]}
        self.members = {edge: ring for edge, _, ring in bundle["edges"]}
        self.layers = {edge: bundle["first_fit"][str(edge)] if scene["representation"] == "firstFit" else layer
                       for edge, layer, _ in bundle["edges"]}
        self.top = scene["representation"] == "top"
        self.elevation = scene["elevation"]
        elevation = math.radians(self.elevation)
        self.sin = math.sin(elevation)
        self.cos = math.cos(elevation)
        xs, ys = zip(*self.xy.values(), strict=True)
        self.step = max(max(xs) - min(xs), max(ys) - min(ys)) / 100
        self.frame = scene["frame"]

    def point(self, edge, vertex):
        x, y = self.xy[vertex]
        x -= self.frame["xyCenter"][0]
        y -= self.frame["xyCenter"][1]
        u, v = (x, -y) if self.top else ((y - x) / math.sqrt(2), self.sin * (x + y) / math.sqrt(2)
                                        - self.cos * self.layers[edge] * self.step)
        return (350 + (u - self.frame["cx"]) * self.frame["scale"],
                260 + (v - self.frame["cy"]) * self.frame["scale"])

    def ring(self, edge):
        return [self.point(edge, vertex) for vertex in self.members[edge]]


def same_points(expected, observed):
    return len(expected) == len(observed) and all(math.dist(a, b) < GEOMETRY_EPSILON
                                                 for a, b in zip(expected, observed, strict=True))


def measure_geometry(bundle, scene):
    projection = Projection(bundle, scene)
    pair = scene["pair"]
    target_rings = [projection.ring(edge) for edge in pair]
    if not all(same_points(expected, actual) for expected, actual in zip(target_rings, scene["targetRings"], strict=True)):
        raise ValueError(f"Independent projection disagrees for {scene['code']}.")
    shared = set(projection.members[pair[0]]) & set(projection.members[pair[1]])
    vertex = scene["vertex"]
    if shared != ({vertex} if vertex is not None else set()):
        raise ValueError(f"Membership changed for {scene['code']}.")
    expected_contacts = []
    if vertex is not None:
        expected_contacts.append(projection.point(pair[0], vertex))
        if not projection.top and projection.elevation < 90 and projection.layers[pair[0]] != projection.layers[pair[1]]:
            expected_contacts.append(projection.point(pair[1], vertex))
    if not same_points(expected_contacts, scene["contacts"]) or bool(scene["pillar"]) != (len(expected_contacts) == 2):
        raise ValueError(f"Rendered contact or pillar disagrees for {scene['code']}.")
    window = box(0, 0, 700, 520)
    backgrounds, geometry, polygon_fills = [], [], []
    for edge, vertices in projection.members.items():
        if edge in pair or not vertices:
            continue
        ring = projection.ring(edge)
        unique = len(set(vertices))
        if unique == 1:
            boundary = Point(ring[0])
            polygon = None
        elif unique == 2:
            boundary = LineString(ring)
            polygon = None
        else:
            boundary = LineString(ring + ring[:1])
            polygon = Polygon(ring)
            if not polygon.is_valid or polygon.area <= GEOMETRY_EPSILON:
                polygon = None
        backgrounds.append(edge)
        geometry.append(boundary)
        polygon_fills.append(polygon)
    tree = STRtree(geometry)

    def count_intersections(line):
        return [int(i) for i in tree.query(line, predicate="intersects")]

    target = []
    for ring in target_rings:
        boundary = LineString(ring + ring[:1]).intersection(window)
        covering = [fill for fill in polygon_fills if fill is not None and fill.intersects(boundary)]
        covered = boundary.intersection(shapely.union_all(covering)).length
        target.append({"background_boundaries_touching_or_crossing": len(count_intersections(boundary)),
                       "geometry_pixels_in_css_viewbox": boundary.length,
                       "geometry_fraction_covered_by_foreground_or_background_fills": covered / boundary.length})

    crossings = []
    nonmember_faces = 0
    if len(expected_contacts) == 2:
        line = LineString(expected_contacts)
        for index in count_intersections(line):
            edge = backgrounds[index]
            intersection = line.intersection(geometry[index])
            if vertex not in projection.members[edge]:
                crossings.append({"edge": edge, "point_distance_from_nearest_true_contact_viewbox_px": min(
                    intersection.distance(Point(p)) for p in expected_contacts)})
        nonmember_faces = sum(fill is not None and vertex not in projection.members[edge] and
                              fill.intersection(line).length > GEOMETRY_EPSILON
                              for edge, fill in zip(backgrounds, polygon_fills, strict=True))

    label_boxes = [box(label["x"], label["y"], label["x"] + label["width"], label["y"] + label["height"])
                   for label in scene["labels"]]
    padded = [label.buffer(5, join_style="mitre") for label in label_boxes]
    target_boundaries = [LineString(ring + ring[:1]).intersection(window) for ring in target_rings]
    label_checks = {"label_collisions": int(label_boxes[0].intersects(label_boxes[1])),
                    "clipped_labels": sum(not window.covers(label) for label in label_boxes),
                    "label_contact_collisions": sum(label.distance(Point(contact)) < 9
                                                   for label in label_boxes for contact in expected_contacts),
                    "label_boundary_overlap_viewbox_px": sum(label.intersection(boundary).length
                                                             for label in padded for boundary in target_boundaries)}
    span = None
    if vertex is not None:
        levels = [projection.layers[edge] for edge, ids in projection.members.items() if vertex in ids]
        span = max(levels) - min(levels)
    return {"code": scene["code"], "pair": pair, "elevation": projection.elevation, "targets": target,
            "pillar_nonmember_boundary_crossings": crossings, "pillar_nonmember_fill_intersections": nonmember_faces,
            "only_true_contacts": True, "visible_annotated_contacts": len(expected_contacts), "hub_span_layers": span,
            **label_checks}


def audit_geometry(output):
    count = 0
    for kind in ("public", "internal"):
        path = output / f"{kind}-pixel-measurements.json"
        if not path.is_file():
            continue
        capture = json.loads(path.read_text(encoding="utf-8"))
        name = "dblp" if kind == "public" else "original"
        bundle = json.loads((BUNDLE / f"{name}.json").read_text(encoding="utf-8"))
        rows = [measure_geometry(bundle, scene) for scene in capture["panels"]]
        write_json(output / f"{kind}-geometry-audit.json", rows)
        count += len(rows)
    return count


def run_capture(mode, output, timeout):
    command = ["node", "--experimental-websocket", str((HERE / "capture.mjs").relative_to(ROOT)),
               mode, str(output.resolve())]
    started = time.perf_counter()
    completed = None
    with (output / f"{mode}.log").open("xb") as log:
        try:
            completed = subprocess.run(command, cwd=ROOT, timeout=timeout, stdout=log, stderr=subprocess.STDOUT)
        except subprocess.TimeoutExpired:
            result = "time_limit"
        else:
            result = "completed" if completed.returncode == 0 else "failed"
    return {"command": command, "seconds": time.perf_counter() - started, "budget_seconds": timeout,
            "stop_reason": result, "returncode": completed.returncode if completed else None}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path, help="new output directory")
    parser.add_argument("--mode", choices=("all", "fixed", "technical", "smoke"), default="all")
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    started = time.perf_counter()
    dependencies = [*sorted(HERE.glob("*.js")), *sorted(HERE.glob("*.mjs")), *sorted(HERE.glob("*.json")),
                    HERE / "comparison.html", HERE / "comparison.css", Path(__file__),
                    ROOT / "polygon_trace_render.js", ROOT / "viewer_visnotes.html", ROOT / "viewer_visnotes.js"]
    sources = [BUNDLE / f"{name}.json" for name in ("dblp", "original")]
    sha256s = lambda paths: {path.relative_to(ROOT).as_posix(): digest(path) for path in paths}
    budget = STYLE_CASES["budget_seconds"]
    provenance = {"experiment": ID, "command": [sys.executable, "-B", *sys.argv],
                  "git_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
                  "source_sha256": sha256s(dependencies), "input_sha256": sha256s(sources),
                  "python": platform.python_version(), "shapely": shapely.__version__,
                  "layout_seed": 0, "optimization_trials": 0, "budget_seconds": budget,
                  "capture": {}}
    modes = ("fixed", "technical") if args.mode == "all" else (args.mode,)
    try:
        for mode in modes:
            limit = budget["technical_browser"] if mode == "technical" else budget["fixed_browser"]
            remaining = budget["total"] - (time.perf_counter() - started)
            if remaining <= 0:
                provenance["capture"][mode] = {"stop_reason": "overall_time_limit", "seconds": 0}
                continue
            provenance["capture"][mode] = run_capture(mode, output, min(limit, remaining))
        provenance["independently_checked_panels"] = audit_geometry(output)
        provenance["stop_reason"] = ("completed" if all(stage["stop_reason"] == "completed"
                                                        for stage in provenance["capture"].values()) else "capture_incomplete")
    finally:
        provenance["seconds"] = time.perf_counter() - started
        provenance.setdefault("stop_reason", "verification_failed")
        write_json(output / "manifest.json", provenance)
    print(f"{ID}: {provenance['stop_reason']}, {provenance['independently_checked_panels']} panels checked.")
    if provenance["stop_reason"] != "completed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
