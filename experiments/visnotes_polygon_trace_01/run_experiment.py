"""Prepare and check the numeric viewer datasets from the two archived geometries."""
import argparse
import json
import platform
import subprocess
import sys
from pathlib import Path
from time import perf_counter
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from experiments.tree_optimization_comparison_01.review_results import file_hash, overlap_pairs
from experiments.visnotes_polygon_plan_01.run_experiment import ORIGINAL, RECORD, geometry_digest, numeric_layout
from tools.make_visnotes_figures import first_fit_levels

DATA = ROOT / "results" / "experiments" / "visnotes_polygon_trace_01"


def dump(path, value, *, indent=None):
    with path.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(value, out, indent=indent, separators=None if indent else (",", ":"), allow_nan=False)
        out.write("\n")


def generate(output):
    output.mkdir(parents=True, exist_ok=False)
    archive = json.loads(RECORD.read_text(encoding="utf-8"))
    datasets = {}
    for name in ("original", "dblp"):
        start = perf_counter()
        layout = numeric_layout(ORIGINAL, name) if name == "original" else archive["public_dblp_geometry"]
        geometry_hash = geometry_digest(layout)
        if geometry_hash != archive["datasets"][name]["numeric_geometry_sha256"]:
            raise ValueError(f"{name}: coordinates, boundary order or archived layers changed")
        vertices, edges = layout["vertices"], layout["edges"]
        nodes = [dict(id=i, x=x, y=y) for i, x, y in vertices]
        ids, proposed, rings = zip(*edges)
        if name == "original":
            raw = json.loads((ROOT / "original.json").read_text(encoding="utf-8"))
            if ([(n["id"], n["x"], n["y"]) for n in raw["nodes"]] != list(map(tuple, vertices))
                    or [(e["id"], e["nodes"]) for e in raw["hyperedges"]] != list(zip(ids, rings))):
                raise ValueError("Archived original layout differs from the source geometry")
        overlaps = overlap_pairs(nodes, rings)
        first_fit = first_fit_levels(SimpleNamespace(size=len(edges), overlaps=overlaps))
        if any(layers[a] == layers[b] for layers in (proposed, first_fit) for a, b in overlaps):
            raise ValueError(f"{name}: overlap constraint violation")
        bundle = {**layout, "first_fit": dict(zip(ids, first_fit))}
        dump(output / f"{name}.json", bundle)
        incidence = {}
        for index, ring in enumerate(rings):
            for vertex in set(ring):
                incidence.setdefault(vertex, []).append(index)
        def stats(levels):
            total = sum(max(levels[i] for i in group) - min(levels[i] for i in group)
                        for group in incidence.values())
            return {"layers": len(set(levels)), "pillar_length": total, "violations": 0}
        seconds = perf_counter() - start
        if seconds > 120:
            raise TimeoutError(f"{name}: bundle budget exceeded")
        datasets[name] = dict(vertices=len(vertices), edges=len(edges), overlaps=len(overlaps),
                              geometry_sha256=geometry_hash, bundle_sha256=file_hash(output / f"{name}.json"),
                              first_fit=stats(first_fit), proposed=stats(proposed), seconds=round(seconds, 3))
    dump(output / "bundle-manifest.json",
         dict(seed=0, source_plan="https://vdslab.esa.io/posts/9282", datasets=datasets,
              python=platform.python_version(), git_base=subprocess.check_output(
                  ["git", "rev-parse", "HEAD"], text=True, cwd=ROOT).strip(),
              runner_sha256=file_hash(Path(__file__)), budget_seconds_per_input=120,
              reason="Both complete input geometries checked and exported"), indent=2)
    return datasets


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="New output directory")
    args = parser.parse_args()
    print(json.dumps(generate(args.output), indent=2))
