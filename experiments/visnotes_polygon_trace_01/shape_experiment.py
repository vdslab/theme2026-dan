"""Compare local corner smoothing and archived layouts with a common DSatur solver."""

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
from hashlib import sha256
from itertools import groupby
import json
from math import pi, tan
from pathlib import Path
import platform
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy
import shapely
from shapely import contains_xy
from shapely.geometry import Polygon

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from experiments.tree_optimization_comparison_01.review_results import evaluate, make_geometry
from solve_layers import dsatur_coloring


ORIGINAL = ROOT / "original.json"
DBLP = ROOT / "results/experiments/visnotes_polygon_plan_01/figure-data.json"
ARCHIVES = ROOT / "results/layouts"
SHAPE_VARIANTS = ("paper", "scalable", "arranged")


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write(path, data):
    with path.open("x", encoding="utf-8", newline="\n") as handle:
        json.dump(data, handle, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
        handle.write("\n")


def file_hash(path):
    return sha256(path.read_bytes()).hexdigest()


def numeric_graph(xy, edges, levels=None):
    """Retain vertex, edge and member sequence; use numeric IDs throughout."""
    data = {"nodes": [{"id": i, "x": float(p[0]), "y": float(p[1])} for i, p in xy.items()],
            "hyperedges": [{"id": i, "nodes": members} for i, members in edges.items()]}
    if levels is not None:
        for edge in data["hyperedges"]:
            edge["layer"] = levels[edge["id"]]
    return data


def graph(path):
    data = read(path)
    if path == DBLP:
        public = data["public_dblp_geometry"]
        return ({i: np.array([x, y]) for i, x, y in public["vertices"]},
                {i: members for i, _, members in public["edges"]})
    return ({v["id"]: np.array([v["x"], v["y"]]) for v in data["nodes"]},
            {e["id"]: e["nodes"] for e in data["hyperedges"]})


def boundary(members):
    ids = [i for i, _ in groupby(members)]
    if len(ids) > 1 and ids[0] == ids[-1]:
        ids.pop()
    return ids


@dataclass
class Face:
    ids: list
    polygon: Polygon
    angles: np.ndarray
    regularity: float
    ccw: bool


def measure_face(xy, ids):
    points = np.array([xy[i] for i in ids])
    polygon = Polygon(points)
    if not polygon.is_valid or polygon.area <= 0:
        return None
    incoming = points - np.roll(points, 1, axis=0)
    outgoing = np.roll(incoming, -1, axis=0)
    cross = incoming[:, 0] * outgoing[:, 1] - incoming[:, 1] * outgoing[:, 0]
    turns = np.rad2deg(np.arctan2(cross, np.sum(incoming * outgoing, axis=1)))
    ccw = polygon.exterior.is_ccw
    angles = 180 - turns if ccw else 180 + turns
    n = len(ids)
    regularity = polygon.length**2 / (4 * n * tan(pi / n) * polygon.area)
    return Face(ids, polygon, angles, regularity, ccw)


def faces_of(xy, edges):
    faces, invalid = {}, []
    for eid, members in edges.items():
        ids = boundary(members)
        if len(set(ids)) < 3:
            continue
        face = measure_face(xy, ids)
        if face is None:
            invalid.append(eid)
        else:
            faces[eid] = face
    return faces, invalid


def smooth(xy, edges):
    """Visit each vertex once; reject any move that breaks an incident face."""
    xy = dict(xy)
    faces, invalid = faces_of(xy, edges)
    if invalid:
        raise ValueError(f"Local search requires valid initial faces: {invalid}")
    areas = {i: f.polygon.area for i, f in faces.items()}
    incident = defaultdict(list)
    for eid, face in faces.items():
        for pos, vertex in enumerate(face.ids):
            incident[vertex].append((eid, pos))
    attempts = Counter()
    moves = []
    for vertex in sorted(incident):
        neighbors = incident[vertex]
        angle, target, pos = min((faces[i].angles[j], i, j) for i, j in neighbors)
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
        old_cost = sum(faces[i].regularity for i, _ in neighbors)
        for fraction in (.15, .075, .0375):
            attempts["tested"] += 1
            xy[vertex] = original + direction * min(1, edge_length * fraction / distance)
            trial = {i: measure_face(xy, faces[i].ids) for i, _ in neighbors}
            if any(not f or f.ccw != faces[i].ccw for i, f in trial.items()):
                attempts["invalid_or_reversed"] += 1
            elif any(not .9 <= f.polygon.area / areas[i] <= 1.1 for i, f in trial.items()):
                attempts["area_budget"] += 1
            elif trial[target].angles[pos] <= angle + 1e-8 or sum(
                    f.regularity for f in trial.values()) >= old_cost - 1e-8:
                attempts["no_improvement"] += 1
            else:
                attempts["accepted"] += 1
                moves.append({"vertex": vertex, "target_edge": target, "fraction": fraction})
                faces.update(trial)
                break
            xy[vertex] = original
    return xy, {"trials": dict(attempts), "moves": moves}


def stats(values):
    values = np.array(values, dtype=float)
    return {"mean": float(np.mean(values)), "median": float(np.median(values)),
            "min": float(min(values)), "max": float(max(values))}


def occupied(xy, faces):
    """Strict interior; an unrelated coincident boundary vertex is not counted."""
    ids = list(xy)
    coordinates = np.array(list(xy.values()))
    pairs = set()
    for eid, face in faces.items():
        inside = np.flatnonzero(contains_xy(face.polygon, *coordinates.T))
        members = set(face.ids)
        pairs.update((eid, ids[i]) for i in inside if ids[i] not in members)
    return pairs


def band(i):
    return "3-5" if i <= 5 else "6-15" if i <= 15 else "16+"


def measure(xy, edges, reference_faces, reference_inside):
    faces, invalid = faces_of(xy, edges)
    if invalid:
        raise ValueError(f"Invalid polygon in comparison: {invalid}")
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "graph.json"
        write(path, numeric_graph(xy, edges))
        geometry = make_geometry(path, reg=1e-5)
    colors = dsatur_coloring(geometry.size, geometry.overlaps)
    levels = [colors[i] for i in range(geometry.size)]
    metrics = evaluate(geometry, levels)
    if metrics["overlap_violation_count"]:
        raise AssertionError("DSatur assigned overlapping faces to the same layer")
    ids = list(edges)
    sets = [set(edges[i]) for i in ids]
    counts = Counter(min(3, len(sets[a] & sets[b])) for a, b in geometry.overlaps)
    inside = occupied(xy, faces)
    # Values paired by face ID to distinguish shape gains from face disappearance.
    by_band = {}
    for name in ("all", "3-5", "6-15", "16+"):
        subset = [i for i, f in faces.items() if name == "all" or band(len(f.ids)) == name]
        if not subset:
            by_band[name] = {"faces": 0}
            continue
        by_band[name] = {"faces": len(subset),
                         "min_interior_degrees": stats([min(faces[i].angles) for i in subset]),
                         "regularity": stats([faces[i].regularity for i in subset]),
                         "area_ratio_to_baseline": stats(
                             [faces[i].polygon.area / reference_faces[i].polygon.area for i in subset])}
    details = {"vertices": len(xy), "edges": len(edges), "valid_faces": len(faces),
               "invalid_faces": invalid, "shape_by_arity": by_band, "coloring": metrics,
               "layers_by_edge_id": dict(zip(ids, levels)),
               "overlaps_by_shared_count": dict(zip(("0", "1", "2", "3+"), [counts[i] for i in range(4)])),
               "overlap_pairs_sha256": geometry.hashes["overlaps_sha256"],
               "nonmember_vertex_inside_face": {"pairs": len(inside),
                                                "added": len(inside - reference_inside),
                                                "removed": len(reference_inside - inside)}}
    return details


def qualifies(base, candidate):
    return (candidate["shape_by_arity"]["all"]["regularity"]["mean"]
            < base["shape_by_arity"]["all"]["regularity"]["mean"]
            and not candidate["invalid_faces"]
            and candidate["overlaps_by_shared_count"]["0"] <= base["overlaps_by_shared_count"]["0"]
            and all(candidate["coloring"][k] <= base["coloring"][k]
                    for k in ("used_layer_count", "pillar_length")))


def compare(dataset, source, output, deadline):
    original_xy, original_edges = graph(source)
    reference, invalid = faces_of(original_xy, original_edges)
    if invalid:
        raise ValueError("Invalid input polygon")
    inside = occupied(original_xy, reference)
    cases = {}
    paths = [source]
    def case(name, xy, edges, base_faces, base_inside, start=None):
        start = monotonic() if start is None else start
        result = measure(xy, edges, base_faces, base_inside)
        result["elapsed_seconds"] = round(monotonic() - start, 4)
        if result["elapsed_seconds"] > 90 or monotonic() > deadline:
            raise TimeoutError(f"{dataset}/{name} exceeded its budget")
        cases[name] = result

    case("baseline", original_xy, original_edges, reference, inside)
    start = monotonic()
    new_xy, decisions = smooth(original_xy, original_edges)
    case("local", new_xy, original_edges, reference, inside, start)
    cases["local"]["search"] = decisions
    cases["local"]["passes_predeclared_gate"] = qualifies(cases["baseline"], cases["local"])
    write(output / f"{dataset}-local.json", numeric_graph(
        new_xy, original_edges, cases["local"]["layers_by_edge_id"]))

    if dataset == "original":
        for mode in SHAPE_VARIANTS:
            path = ARCHIVES / f"original_polygon_{mode}.json"
            paths.append(path)
            variant_xy, variant_edges = graph(path)
            if list(variant_edges) != list(original_edges) or list(variant_xy) != list(original_xy) or any(
                    set(variant_edges[i]) != set(original_edges[i]) for i in original_edges):
                raise ValueError(f"{mode} membership or ID mismatch")
            case(mode, variant_xy, variant_edges, reference, inside)
            cases[mode]["changed_member_sequences"] = sum(variant_edges[i] != original_edges[i]
                                                          for i in original_edges)
        # Compare both mixed conditions with the same eligible graph in every cell.
        arranged_xy, arranged_edges = graph(paths[-1])
        cells = (("base", original_xy, original_edges), ("xy", arranged_xy, original_edges),
                 ("order", original_xy, arranged_edges), ("both", arranged_xy, arranged_edges))
        excluded = set()
        for _, xy, edges in cells:
            excluded.update(faces_of(xy, edges)[1])
        common_ref = {i: f for i, f in reference.items() if i not in excluded}
        common_inside = {pair for pair in inside if pair[0] not in excluded}
        for name, xy, edges in cells:
            kept = {i: nodes for i, nodes in edges.items() if i not in excluded}
            case("factorial_" + name, xy, kept, common_ref, common_inside)
        cases["factorial_excluded_edge_ids"] = sorted(excluded)
    return {"sources": {p.relative_to(ROOT).as_posix(): file_hash(p) for p in paths}, "cases": cases}


def plot(report, output):
    fig, axes = plt.subplots(1, 3, figsize=(10.3, 3.7))
    fig.subplots_adjust(left=.08, right=.975, top=.76, bottom=.20, wspace=.4)
    fig.suptitle("One local smoothing pass with DSatur recoloring", x=.03, ha="left", weight="bold", size=16)
    fig.text(.032, .845, "Original and DBLP TVCG, full inputs. Smaller values are better for each measure.", size=10)
    labels = ("Original", "DBLP")
    colors = ("#547283", "#dc8a40")
    for ax, title, get in zip(axes, ("Mean regularity ratio", "Overlaps, no shared ID", "DSatur layers"),
                              (lambda c: c["shape_by_arity"]["all"]["regularity"]["mean"],
                               lambda c: c["overlaps_by_shared_count"]["0"],
                               lambda c: c["coloring"]["used_layer_count"])):
        for j, condition in enumerate(("baseline", "local")):
            vals = [get(report["datasets"][d]["cases"][condition]) for d in ("original", "dblp")]
            bars = ax.bar(np.arange(2) + (j-.5)*.36, vals, width=.34, color=colors[j], label=condition)
            ax.bar_label(bars, labels=[f"{v:.2f}" if isinstance(v, float) else str(v) for v in vals],
                         fontsize=9, padding=2)
        ax.set_title(title, size=12)
        ax.set_xticks(range(2), labels)
        ax.margins(y=.20)
        ax.spines[["right", "top"]].set_visible(False)
    axes[0].legend(loc="upper left", bbox_to_anchor=(-.02, -.13), ncol=2, frameon=False)
    fig.savefig(output, dpi=160)
    plt.close(fig)


def plot_examples(directory):
    """Show the previously selected faces at unchanged scale plus a marked inset."""
    from matplotlib.patches import Rectangle

    fig, axes = plt.subplots(2, 2, figsize=(9.4, 5.8))
    fig.subplots_adjust(left=.06, right=.98, top=.79, bottom=.11, wspace=.22, hspace=.43)
    fig.suptitle("Which boundaries moved?", x=.035, ha="left", weight="bold", size=19)
    fig.text(.035, .897, "Faces from the previous reading plan. A closer view shows the corner with the largest displacement.", size=10)
    for row, (dataset, source, edge_id) in enumerate((("original", ORIGINAL, 49), ("dblp", DBLP, 27))):
        xy, edges = graph(source)
        moved, _ = graph(directory / f"{dataset}-local.json")
        ids = boundary(edges[edge_id])
        old_ring = np.asarray([xy[i] for i in [*ids, ids[0]]])
        new_ring = np.asarray([moved[i] for i in [*ids, ids[0]]])
        vid = min(ids, key=lambda i: (-np.linalg.norm(xy[i] - moved[i]), i))
        midpoint = (xy[vid] + moved[vid]) / 2
        extent = np.ptp(np.vstack((old_ring, new_ring)), axis=0).max()
        radius = max(.055 * extent, 1.05 * np.linalg.norm(xy[vid] - moved[vid]))
        b = measure_face(xy, ids)
        c = measure_face(moved, ids)
        full, detail = axes[row]
        for ax in (full, detail):
            ax.plot(*old_ring.T, "--", label="Original XY", color="#66747c", linewidth=1.3, zorder=2)
            ax.plot(*new_ring.T, "-", label="Local candidate", color="#006a83", linewidth=1.3,
                    marker="o", markersize=2.6, markerfacecolor="white")
            ax.set_aspect("equal")
            ax.set_xticks([])
            ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_color("#cbd5d9")
        label = "Original" if dataset == "original" else "DBLP"
        full.set_title(f"{label}, E{edge_id}  ·  Regularity {b.regularity:.2f} → {c.regularity:.2f}", fontsize=11)
        full.add_patch(Rectangle(midpoint-radius, 2*radius, 2*radius, fill=False,
                                 edgecolor="#bd662b", linewidth=1.4))
        detail.set_title(f"V{vid}  ·  Face min. angle {min(b.angles):.2f}° → {min(c.angles):.2f}°",
                         fontsize=10.5)
        detail.set_xlim(midpoint[0]-radius, midpoint[0]+radius)
        detail.set_ylim(midpoint[1]-radius, midpoint[1]+radius)
        detail.annotate("", xy=moved[vid], xytext=xy[vid],
                        arrowprops={"arrowstyle": "->", "color": "#bd662b", "linewidth": 1.6})
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="lower left", bbox_to_anchor=(.025, .015),
               ncol=2, frameon=False, fontsize=10)
    fig.savefig(directory / "boundaries.png", dpi=160)
    plt.close(fig)


def smoke():
    # A clockwise concave polygon must keep its reflex corner (>180 degrees).
    xy = {i: np.array(p, dtype=float) for i, p in enumerate(((0,0), (0,2), (1,1), (2,2), (2,0)))}
    f = measure_face(xy, [0,1,2,3,4])
    assert f.angles[2] == 270 and np.isclose(sum(f.angles), 540)
    bow = measure_face(xy, [0,3,1,4])
    assert bow is None
    xy[5] = np.array([.7,.7])
    xy[6] = np.array([0.,0.])
    hits = occupied(xy, {8:f})
    assert (8,5) in hits and (8,6) not in hits
    # Local changes must not detach duplicate memberships or move a vertex twice.
    xy = {0:np.array([0.,0.]), 1:np.array([.05,1.]), 2:np.array([.1,0.])}
    edges = {5:[0,1,1,2], 7:[2,1], 9:[]}
    moved, info = smooth(xy, edges)
    assert info["moves"] and moved.keys() == xy.keys()
    assert numeric_graph(moved, edges)["hyperedges"][0]["nodes"] == [0,1,1,2]
    return "passed four synthetic checks"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="new, previously unused result directory")
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    if args.smoke:
        print(smoke())
        return
    if not args.output:
        parser.error("specify --output or --smoke")
    args.output.mkdir(parents=True, exist_ok=False)
    start = monotonic()
    report = {"experiment": "visnotes_polygon_trace_01", "reg": 1e-5, "overlap_area_threshold": 1e-9,
              "seed": None, "git_commit": subprocess.check_output(
                  ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
              "script_sha256": file_hash(Path(__file__)),
              "runtime": {"executable": Path(sys.executable).name, "python": platform.python_version(),
                          "numpy": np.__version__, "scipy": scipy.__version__, "shapely": shapely.__version__},
              "command": f"python -B experiments/visnotes_polygon_trace_01/shape_experiment.py --output {args.output.as_posix()}",
              "budget_seconds": {"case": 90, "total": 720}, "datasets": {}}
    for name, source in (("original", ORIGINAL), ("dblp", DBLP)):
        report["datasets"][name] = compare(name, source, args.output, start + 720)
    report["elapsed_seconds"] = round(monotonic() - start, 4)
    report["stop_reason"] = "all predeclared cases completed"
    write(args.output / "summary.json", report)
    plot(report, args.output / "comparison.png")
    plot_examples(args.output)
    print(f"{report['stop_reason']} ({report['elapsed_seconds']:.2f}s)")


if __name__ == "__main__":
    main()
