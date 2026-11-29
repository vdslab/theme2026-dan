"""Run the three controlled shape conditions, 39-color check, and archive audit."""

import argparse
from collections import Counter
from itertools import product
from pathlib import Path
import os
import platform
from statistics import median
import subprocess
import sys
from time import monotonic

THREADS = {name: "1" for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                                 "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS")}
os.environ.update(THREADS)

import numpy as np
import scipy
import shapely

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from experiments.visnotes_agenda_b_01.coloring import exact_coloring
from experiments.visnotes_agenda_b_01.geometry import (
    AREA_THRESHOLD, REG, check_clique, face_records, graph_metrics, guarded_smooth, layer_metrics,
    shape_metrics,
)
from experiments.visnotes_metrics import check_report_metrics, read_layout_metrics
from experiments.visnotes_polygon_trace_01.shape_experiment import (
    DBLP, ORIGINAL, ARCHIVES, SHAPE_VARIANTS, file_hash, graph, numeric_graph, read, smooth, write,
)
from experiments.visnotes_remaining_01.review_results import audit_input_profile

EXPERIMENT = "visnotes_agenda_b_01"
PREVIOUS = ROOT / "results/experiments/visnotes_polygon_trace_01/shape"
EXP05 = ROOT / "results/experiments/visnotes_remaining_01/exp05"
DATASETS = {"original": ORIGINAL, "tvcg": DBLP}
CONDITIONS = ("baseline", "local", "fixed-color-local")
LOCAL_BUDGET, COLOR_BUDGET, ARCHIVE_BUDGET = 90, 300, 540
TOTAL_BUDGET = len(DATASETS) * len(CONDITIONS) * LOCAL_BUDGET + COLOR_BUDGET + ARCHIVE_BUDGET


def source_record(path):
    return {"path": path.resolve().relative_to(ROOT).as_posix(), "sha256": file_hash(path)}


def equal_graph(first, second):
    xy, edges = first
    other_xy, other_edges = second
    return (list(xy) == list(other_xy) and list(edges.items()) == list(other_edges.items())
            and all(np.array_equal(xy[vid], other_xy[vid]) for vid in xy))


def add_layers(raw, levels, overlaps):
    data = {**raw, "hyperedges": [{**edge, "layer": layer} for edge, layer in zip(raw["hyperedges"], levels)],
            "overlaps": list(overlaps)}
    return data


def compact_shape(report):
    return {key: value for key, value in report.items() if key != "per_face"}


def local_case(dataset, condition, directory):
    started = monotonic()
    source = DATASETS[dataset]
    archived_name = "dblp" if dataset == "tvcg" else dataset
    precedent = read(PREVIOUS / "summary.json")["datasets"][archived_name]["cases"]
    xy, edges = graph(source)
    fixed = {eid: precedent["baseline"]["layers_by_edge_id"][str(eid)] for eid in edges}
    search = {"trials": {}, "moves": []}
    candidate = xy
    sources = [source_record(source), source_record(PREVIOUS / "summary.json")]
    if condition == "local":
        candidate, search = smooth(xy, edges)
        previous_layout = PREVIOUS / f"{archived_name}-local.json"
        if not equal_graph((candidate, edges), graph(previous_layout)):
            raise ValueError(f"{dataset}: conventional smoothing did not reproduce archived XY")
        sources.append(source_record(previous_layout))
    if condition == "fixed-color-local":
        candidate, search = guarded_smooth(xy, edges, fixed, started + LOCAL_BUDGET)
    raw = numeric_graph(candidate, edges)
    write(directory / "geometry.json", raw)
    geometry, dsatur, report = graph_metrics(directory / "geometry.json")
    archived = precedent[condition] if condition in ("baseline", "local") else None
    if archived and (report["overlaps_sha256"] != archived["overlap_pairs_sha256"]
                     or dsatur != [archived["layers_by_edge_id"][str(eid)] for eid in edges]):
        raise ValueError(f"{dataset}/{condition}: conflicts or DSatur colors differ from the archived experiment")
    fixed_levels = list(fixed.values())
    edge_ids = list(edges)
    fixed_conflicts = [[edge_ids[i], edge_ids[j]] for i, j in geometry.overlaps
                       if fixed_levels[i] == fixed_levels[j]]
    write(directory / "layout.json", add_layers(raw, dsatur, geometry.overlaps))
    write(directory / "fixed-layout.json", add_layers(raw, fixed_levels, geometry.overlaps))
    shapes = shape_metrics(candidate, edges, xy, edges)
    if archived and (shapes["valid_faces"] != archived["valid_faces"]
                     or shapes["nonmember_containment"]["count"] != archived["nonmember_vertex_inside_face"]["pairs"]):
        raise ValueError(f"{dataset}/{condition}: face population or containment differs from the archived protocol")
    write(directory / "per-face.json", shapes["per_face"])
    report.update(dataset=dataset, condition=condition, sources=sources, shape=compact_shape(shapes),
                  original_color_metrics=layer_metrics(geometry, fixed_levels),
                  original_color_conflicting_edge_ids=fixed_conflicts, search=search, seed=None,
                  elapsed_seconds=monotonic() - started, stop_reason="completed")
    write(directory / "report.json", report)
    print(f"{dataset}/{condition}: measured every face and saved both colorings")


def color_case(directory):
    started = monotonic()
    source = PREVIOUS / "original-local.json"
    expected = read(PREVIOUS / "summary.json")["datasets"]["original"]["cases"]["local"]
    geometry, dsatur, measured = graph_metrics(source)
    if measured["overlaps_sha256"] != expected["overlap_pairs_sha256"]:
        raise ValueError("39-color search graph differs from the archived local layout")
    bound = measured["bounds"]
    check_clique(bound["clique_witness_indices"], geometry.overlaps)
    report = exact_coloring(geometry.size, geometry.overlaps, 39, bound["clique_witness_indices"], dsatur,
                            started + COLOR_BUDGET - 1)
    if report["status"] == "feasible":
        layout = add_layers(read(source), report.pop("levels"), geometry.overlaps)
        write(directory / "coloring.json", layout)
        levels, metrics = read_layout_metrics(read(directory / "coloring.json"), geometry, "39-color witness")
        if max(levels) >= 39:
            raise ValueError("39-color witness exceeded the cap")
        report["witness_metrics"] = metrics
    lower = 40 if report["status"] == "infeasible" else bound["clique_lower_bound"]
    upper = report.get("witness_metrics", {}).get("used_layer_count", bound["dsatur_upper_bound"])
    report.update(source=source_record(source), cap=39, seed=None, overlap_bounds=bound,
                  overlaps_sha256=measured["overlaps_sha256"], certified_interval=[lower, upper],
                  elapsed_seconds=monotonic() - started, stop_reason=report["status"])
    write(directory / "report.json", report)
    print(f"39-color search: {report['status']}, interval {report['certified_interval']}")


def archive_cases(directory):
    archive_started = monotonic()
    original = graph(ORIGINAL)
    original_xy, original_edges = original
    summary = read(EXP05 / "summary.json")
    cases = {}
    for variant, source in [("original", ORIGINAL)] + [
            (name, ARCHIVES / f"original_polygon_{name}.json") for name in SHAPE_VARIANTS]:
        started = monotonic()
        xy, edges = graph(source)
        if (list(xy) != list(original_xy) or list(edges) != list(original_edges)
                or any(Counter(members) != Counter(original_edges[eid]) for eid, members in edges.items())):
            raise ValueError(f"{variant}: archive changes IDs or incidence multiplicity")
        geometry, _, overlap_report = graph_metrics(source)
        profile = summary["input_profiles"][variant]
        audit_input_profile(geometry, variant, profile, read(ORIGINAL))
        shape = shape_metrics(xy, edges, *original)
        variant_output = directory / variant
        variant_output.mkdir()
        write(variant_output / "per-face.json", shape.pop("per_face"))
        measurements = []
        for seed in range(5):
            archived = EXP05 / variant / "full" / f"seed-{seed}"
            layout_path = archived / "layout.json"
            metrics_path = archived / "report.json"
            case_path = archived / "case.json"
            logarithm = archived / "run.log"
            _, metrics = read_layout_metrics(read(layout_path), geometry, str(layout_path))
            archived_report = read(metrics_path)
            case = read(case_path)
            settings = archived_report["settings"]
            if (settings["seed"] != seed or case["seed"] != seed
                    or case["input_sha256"] != profile["input_sha256"] or case["exit_code"] != 0
                    or archived_report["problem_signature"] != geometry.hashes["problem_signature"]
                    or any(settings[key] != value for key, value in {
                        "method": "anneal", "objective": "hybrid", "alpha": 0.25, "reg": REG,
                        "max_iterations": 20000, "warm_start_extra_layers": 0,
                        "moves": ["move", "kempe", "swap", "shift"], "optimize_free_edges": True,
                    }.items())):
                raise ValueError(f"{variant}/{seed}: archived comparison conditions differ")
            final = archived_report["stages"][-1]
            check_report_metrics(final["metrics"], metrics, str(metrics_path), check_spans=True)
            if any(case["metrics"][key] != value for key, value in metrics.items()):
                raise ValueError(f"{variant}/{seed}: reported metrics differ from the saved layout")
            measurements.append({
                "seed": seed, "metrics": metrics, "elapsed_seconds": case["solver_wall_seconds"],
                "command": case["command"], "stop_reason": final["termination_reason"],
                "iterations": final["iterations"], "wall_budget_seconds": case["subprocess_wall_budget"],
                "sources": [source_record(path) for path in (layout_path, metrics_path, case_path, logarithm)],
            })
        cases[variant] = {**overlap_report, "source": source_record(source), "shape": shape,
                          "changed_member_sequences": sum(edges[eid] != original_edges[eid] for eid in edges),
                          "clique_profile": profile["overlap_profile"], "solver_runs": measurements,
                          "solver_medians": {key: median(case["metrics"][key] for case in measurements)
                                             for key in ("used_layer_count", "pillar_length", "l2_scaled_qp",
                                                         "top5_constrained_hub_mean_span")},
                          "factorial": factorial(variant_output, original, (xy, edges)) if variant != "original" else None,
                          "elapsed_seconds": monotonic() - started}
    report = {"cases": cases, "elapsed_seconds": monotonic() - archive_started, "stop_reason": "completed",
              "sources": [source_record(EXP05 / name) for name in ("summary.json", "manifest.json")],
              "deferred": ["two cleaned organ subgraphs per esa #9287"]}
    write(directory / "report.json", report)
    print("exp05: 20 previously saved solver layouts and all overlap/clique profiles verified")


def factorial(directory, original, variant):
    xy_choices = (original[0], variant[0])
    edge_choices = (original[1], variant[1])
    cells = [("base", 0, 0), ("xy", 1, 0), ("order", 0, 1), ("both", 1, 1)]
    excluded = sorted({eid for _, x, o in cells for eid in face_records(xy_choices[x], edge_choices[o])[1]})
    result = {"common_excluded_edge_ids": excluded, "populations": {}}
    for population, (name, xy_case, order_case) in product(("full", "common-valid"), cells):
        xy, edges = xy_choices[xy_case], edge_choices[order_case]
        base_edges = original[1]
        if population == "common-valid":
            edges = {eid: members for eid, members in edges.items() if eid not in excluded}
            base_edges = {eid: members for eid, members in base_edges.items() if eid not in excluded}
        path = directory / f"{population}-{name}.json"
        write(path, numeric_graph(xy, edges))
        geometry, _, overlap = graph_metrics(path)
        shape = shape_metrics(xy, edges, original[0], base_edges)
        result["populations"].setdefault(population, {})[name] = {
            **overlap, "shape": compact_shape(shape), "geometry_file": path.name,
            "geometry_sha256": file_hash(path), "edge_count": geometry.size,
        }
    return result


def run_worker(worker, directory, timeout):
    directory.mkdir(parents=True)
    command = [sys.executable, "-B", str(Path(__file__).resolve()), "--worker", worker, "--output", str(directory)]
    started = monotonic()
    with (directory / "run.log").open("x", encoding="utf-8") as log:
        try:
            process = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, timeout=timeout, cwd=ROOT)
            status = "completed" if process.returncode == 0 else "failed"
        except subprocess.TimeoutExpired:
            status = "time_limit"
    case = {"worker": worker, "command": command, "wall_budget_seconds": timeout,
            "wall_elapsed_seconds": monotonic() - started, "stop_reason": status}
    write(directory / "execution.json", case)
    print(f"{worker}: {status} ({case['wall_elapsed_seconds']:.2f}s)", flush=True)
    return case


def acceptance(baseline, candidate):
    before = baseline["shape"]
    after = candidate["shape"]
    base_layers = baseline["original_color_metrics"]
    candidate_layers = candidate["original_color_metrics"]
    return {
        "zero_same_layer_conflicts": candidate_layers["overlap_violation_count"] == 0,
        "original_layer_count_unchanged": candidate_layers["used_layer_count"] == base_layers["used_layer_count"],
        "mean_regularity_improved": after["regular_polygon_ratio"]["mean"] < before["regular_polygon_ratio"]["mean"],
        "nonmember_containment_nonincrease": after["nonmember_containment"]["count"] <= before["nonmember_containment"]["count"],
        "nonshared_overlap_nonincrease": candidate["overlaps_by_shared_count"]["0"] <= baseline["overlaps_by_shared_count"]["0"],
        "pillar_length_nonincrease": candidate_layers["pillar_length"] <= base_layers["pillar_length"],
        "no_invalid_reversed_or_out_of_budget_faces": not any(after[name] for name in (
            "invalid_edge_ids", "reversed_edge_ids", "area_outlier_edge_ids", "added_coincident_xy_segments",
        )),
    }


def overlap_changes(dataset_output, condition):
    before = read(dataset_output / "baseline" / "layout.json")
    after = read(dataset_output / condition / "layout.json")
    edge_ids = [edge["id"] for edge in before["hyperedges"]]
    members = [set(edge["nodes"]) for edge in before["hyperedges"]]
    old_pairs, new_pairs = set(map(tuple, before["overlaps"])), set(map(tuple, after["overlaps"]))

    def describe_differences(pairs):
        counts = Counter(min(3, len(members[a] & members[b])) for a, b in pairs)
        return {"count": len(pairs), "edge_id_pairs": [[edge_ids[a], edge_ids[b]] for a, b in sorted(pairs)],
                "by_shared_count": dict(zip(("0", "1", "2", "3+"), [counts[i] for i in range(4)]))}

    return {"added": describe_differences(new_pairs - old_pairs), "removed": describe_differences(old_pairs - new_pairs)}


def run(output):
    started = monotonic()
    output.mkdir(parents=True, exist_ok=False)
    provenance = {
        "experiment": EXPERIMENT, "python": sys.executable, "platform": platform.platform(),
        "python_version": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
        "shapely": shapely.__version__, "geos": shapely.geos_version_string, "threads": THREADS,
        "git_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "used_code_sha256": [source_record(path) for path in sorted(Path(__file__).parent.glob("*.py"))]
        + [source_record(ROOT / name) for name in (
            "solve_layers.py", "experiments/visnotes_metrics.py",
            "experiments/visnotes_polygon_trace_01/shape_experiment.py",
            "experiments/visnotes_remaining_01/review_results.py",
            "experiments/tree_optimization_comparison_01/review_results.py",
        )],
        "command": [sys.executable, "-B", sys.argv[0], *sys.argv[1:]],
        "threshold": AREA_THRESHOLD, "regularization": REG,
        "budgets": {"local_case": LOCAL_BUDGET, "color": COLOR_BUDGET,
                    "archive": ARCHIVE_BUDGET, "total": TOTAL_BUDGET},
    }
    write(output / "manifest.json", provenance)
    jobs = [(f"{dataset}/{condition}", output / dataset / condition, LOCAL_BUDGET)
            for dataset, condition in product(DATASETS, CONDITIONS)]
    jobs += [("color-39", output / "color-39", COLOR_BUDGET), ("exp05-audit", output / "exp05-audit", ARCHIVE_BUDGET)]
    executions = []
    for worker, directory, budget in jobs:
        remaining = TOTAL_BUDGET - (monotonic() - started)
        if remaining <= 0:
            executions.append({"worker": worker, "stop_reason": "not_run_total_budget"})
            continue
        executions.append(run_worker(worker, directory, min(remaining, budget)))
    local = {}
    for dataset in DATASETS:
        local[dataset] = {condition: read(path) for condition in CONDITIONS
                          if (path := output / dataset / condition / "report.json").is_file()}
        if "baseline" in local[dataset]:
            local[dataset]["overlap_changes_vs_baseline"] = {
                condition: overlap_changes(output / dataset, condition) for condition in CONDITIONS[1:]
                if condition in local[dataset]
            }
        if all(key in local[dataset] for key in ("baseline", "fixed-color-local")):
            checks = acceptance(local[dataset]["baseline"], local[dataset]["fixed-color-local"])
            local[dataset]["acceptance"] = {"passed": all(checks.values()), "checks": checks}
    complete = all(case["stop_reason"] == "completed" for case in executions)
    summary = {"complete": complete, "elapsed_seconds": monotonic() - started, "executions": executions,
               "datasets": local, "color_39": None, "archive_audit": None}
    for key, folder in (("color_39", "color-39"), ("archive_audit", "exp05-audit")):
        path = output / folder / "report.json"
        if path.is_file():
            summary[key] = read(path)
    if summary["color_39"] is None and any(
            case["worker"] == "color-39" and case["stop_reason"] == "time_limit" for case in executions):
        conventional = local["original"].get("local")
        if conventional:
            bounds = conventional["bounds"]
            summary["color_39"] = {"status": "time_limit", "certified_interval": [
                bounds["clique_lower_bound"], bounds["dsatur_upper_bound"],
            ]}
    write(output / "summary.json", summary)
    return 0 if complete else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--worker", help=argparse.SUPPRESS)
    args = parser.parse_args()
    output = args.output.resolve()
    if args.worker == "color-39":
        color_case(output)
    elif args.worker == "exp05-audit":
        archive_cases(output)
    elif args.worker:
        dataset, condition = args.worker.split("/")
        local_case(dataset, condition, output)
    else:
        return run(output)
    return 0


if __name__ == "__main__":
    sys.exit(main())
