"""Recheck B outputs against source IDs, recorded settings, and saved layouts."""

import argparse
from collections import Counter
from itertools import combinations
from math import isclose
from pathlib import Path
from statistics import mean, median
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from experiments.tree_optimization_comparison_01.review_results import evaluate, make_geometry
from experiments.visnotes_agenda_b_01.run_experiment import CONDITIONS, DATASETS, EXP05, PREVIOUS, REG, equal_graph
from experiments.visnotes_metrics import incidence_metrics, read_layout_metrics
from experiments.visnotes_polygon_trace_01.shape_experiment import faces_of, file_hash, graph, occupied, read, write


def require(value, label):
    if not value:
        raise ValueError(label)


def check_source(record):
    require(file_hash(ROOT / record["path"]) == record["sha256"], f"source hash mismatch: {record['path']}")


def check_local(directory, dataset, condition, precedent):
    path = directory / dataset / condition
    report = read(path / "report.json")
    for record in report["sources"]:
        check_source(record)
    saved = read(path / "fixed-layout.json")
    geometry = make_geometry(path / "geometry.json", REG)
    xy, edges = graph(path / "fixed-layout.json")
    original_xy, original_edges = graph(DATASETS[dataset])
    require(list(xy) == list(original_xy) and list(edges.items()) == list(original_edges.items()),
            f"{path}: IDs or membership order")
    require(equal_graph((xy, edges), graph(path / "layout.json"))
            and equal_graph((xy, edges), graph(path / "geometry.json")), f"{path}: inconsistent saved geometry")
    if condition in ("baseline", "local"):
        archived = DATASETS[dataset] if condition == "baseline" else PREVIOUS / (
            "dblp-local.json" if dataset == "tvcg" else "original-local.json"
        )
        require(equal_graph((xy, edges), graph(archived)), f"{path}: archived XY not reproduced")
    fixed = [edge["layer"] for edge in saved["hyperedges"]]
    require(fixed == [precedent["baseline"]["layers_by_edge_id"][str(eid)] for eid in edges], f"{path}: fixed colors")
    overlaps = list(map(tuple, saved["overlaps"]))
    require(overlaps == list(geometry.overlaps), f"{path}: reconstructed overlaps")
    edge_ids = list(edges)
    fixed_collisions = [[edge_ids[i], edge_ids[j]] for i, j in overlaps if fixed[i] == fixed[j]]
    require(fixed_collisions == report["original_color_conflicting_edge_ids"], f"{path}: collision IDs")
    require({**evaluate(geometry, fixed), **incidence_metrics(geometry, fixed)} == report["original_color_metrics"],
            f"{path}: fixed color metrics")
    _, measured = read_layout_metrics(read(path / "layout.json"), geometry, str(path))
    require(measured == report["dsatur"], f"{path}: DSatur metrics")
    counts = Counter(min(3, len(set(edges[edge_ids[a]]) & set(edges[edge_ids[b]]))) for a, b in overlaps)
    require({key: counts[i] for i, key in enumerate(("0", "1", "2", "3+"))} == report["overlaps_by_shared_count"],
            f"{path}: shared overlap bins")

    original_faces, original_invalid = faces_of(original_xy, original_edges)
    faces, invalid = faces_of(xy, edges)
    shapes = read(path / "per-face.json")
    require(not invalid and not original_invalid and [row["edge_id"] for row in shapes] == list(faces),
            f"{path}: valid face IDs")
    ratios = [face.regularity for face in faces.values()]
    minimum_angles = [float(min(face.angles)) for face in faces.values()]
    for metric, values, tolerance in (("regular_polygon_ratio", ratios, 1e-12),
                                      ("minimum_angle_degrees", minimum_angles, 1e-6)):
        record = report["shape"][metric]
        for statistic in (mean, median, min, max):
            require(isclose(record[statistic.__name__], statistic(values), abs_tol=tolerance),
                    f"{path}: summary {metric} {statistic.__name__}")
    for row in shapes:
        eid = row["edge_id"]
        old, new = original_faces[eid], faces[eid]
        require(old.ccw == new.ccw == row["ccw"] and .9 <= new.polygon.area / old.polygon.area <= 1.1,
                f"{path}: face {eid} orientation or area ratio")
        require(isclose(row["regular_polygon_ratio"], new.regularity, rel_tol=1e-12)
                and isclose(row["minimum_angle_degrees"], min(new.angles), abs_tol=1e-6), f"{path}: face {eid} statistics")
    before, after = occupied(original_xy, original_faces), occupied(xy, faces)
    assert_inside = report["shape"]["nonmember_containment"]
    require(assert_inside["count"] == len(after)
            and set(map(tuple, assert_inside["added_face_vertex_pairs"])) == after - before
            and set(map(tuple, assert_inside["removed_face_vertex_pairs"])) == before - after,
            f"{path}: containment")
    changed_ids = {vid for vid in xy if not np.array_equal(xy[vid], original_xy[vid])}
    accepted = [move["vertex"] for move in report["search"]["moves"]]
    require(changed_ids == set(accepted) and len(changed_ids) == len(accepted), f"{path}: sweep and moved XY")
    if condition == "fixed-color-local":
        require(not fixed_collisions, f"{path}: guard allowed a same-layer overlap")
    return report


def check_color(directory, report):
    path = directory / "color-39"
    geometry = make_geometry(PREVIOUS / "original-local.json", REG)
    if report.get("overlap_bounds"):
        check_source(report["source"])
        require(geometry.hashes["overlaps_sha256"] == report["overlaps_sha256"], "39-color graph hash")
        witness = report["overlap_bounds"]["clique_witness_indices"]
        require(len(set(witness)) == 39 and set(combinations(witness, 2)) <= set(geometry.overlaps),
                "39-color lower bound clique")
    if report["status"] == "feasible":
        _, metrics = read_layout_metrics(read(path / "coloring.json"), geometry, "saved 39-color witness")
        require(metrics == report["witness_metrics"] and metrics["used_layer_count"] == 39
                and report["certified_interval"] == [39, 39], "39-color feasibility witness")
    elif report["status"] == "time_limit":
        # The conventional, independently verified DSatur layout supplies the upper bound.
        require(report["certified_interval"] == [39, 40], "timeout must preserve the certified interval")
    else:
        require(report["status"] == "infeasible" and report["proof"] == "exhausted search"
                and report["certified_interval"] == [40, 40], "unrecognized infeasibility claim")


def check_archive(report):
    summary = read(EXP05 / "summary.json")
    require(set(report["cases"]) == set(summary["input_profiles"]), "archived datasets")
    for source in report["sources"]:
        check_source(source)
    original_xy, original_edges = graph(DATASETS["original"])
    for variant, case in report["cases"].items():
        check_source(case["source"])
        source = ROOT / summary["input_profiles"][variant]["file"]
        geometry = make_geometry(source, REG)
        for run in case["solver_runs"]:
            for record in run["sources"]:
                check_source(record)
            seed = run["seed"]
            directory = EXP05 / variant / "full" / f"seed-{seed}"
            _, measured = read_layout_metrics(read(directory / "layout.json"), geometry, str(directory))
            require(measured == run["metrics"], f"{variant}/{seed}: exp05 metrics")
        require([run["seed"] for run in case["solver_runs"]] == list(range(5)), f"{variant}: exp05 seeds")
        if factorial := case.get("factorial"):
            variant_xy, variant_edges = graph(source)
            cells_expected = {"base": (original_xy, original_edges), "xy": (variant_xy, original_edges),
                              "order": (original_xy, variant_edges), "both": (variant_xy, variant_edges)}
            union_invalid = {eid for xy, edges in cells_expected.values() for eid in faces_of(xy, edges)[1]}
            require(set(factorial["common_excluded_edge_ids"]) == union_invalid, f"{variant}: factorial matched IDs")
            for population, cells in factorial["populations"].items():
                for name, cell in cells.items():
                    xy, edges = cells_expected[name]
                    if population == "common-valid":
                        edges = {eid: members for eid, members in edges.items() if eid not in union_invalid}
                    file = report["result_directory"] / variant / cell["geometry_file"]
                    require(equal_graph(graph(file), (xy, edges)), f"{file}: factorial inputs")
                    geometry = make_geometry(file, REG)
                    require(len(geometry.overlaps) == cell["bounds"]["overlap_count"]
                            and file_hash(file) == cell["geometry_sha256"], f"{file}: factorial overlaps or digest")
                    if population == "common-valid":
                        require(not cell["shape"]["invalid_edge_ids"], f"{file}: invalid ring in matched sample")


def verify(directory):
    summary = read(directory / "summary.json")
    require(summary["complete"], "incomplete experiment")
    for source in read(directory / "manifest.json")["used_code_sha256"]:
        check_source(source)
    previous = read(PREVIOUS / "summary.json")["datasets"]
    for dataset in DATASETS:
        for condition in CONDITIONS:
            report = check_local(directory, dataset, condition, previous["dblp" if dataset == "tvcg" else dataset]["cases"])
            require(report == summary["datasets"][dataset][condition], f"{dataset}/{condition}: summary report")
    check_color(directory, summary["color_39"])
    check_archive({**summary["archive_audit"], "result_directory": directory / "exp05-audit"})
    result = {"local_layout_checks": 6, "archived_exp05_layout_checks": 20, "factorial_cells_checked": 24,
              "certified_color_interval": summary["color_39"]["certified_interval"], "status": "passed"}
    write(directory / "independent-check.json", result)
    print(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result_directory", type=Path)
    arguments = parser.parse_args()
    verify(arguments.result_directory)
