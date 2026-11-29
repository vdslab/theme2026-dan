"""Independent placement, report and projection checks for experiment A."""

from collections import Counter, defaultdict
import csv
from dataclasses import asdict
from itertools import groupby
import math
import re
from statistics import median
from time import monotonic

import numpy as np
from shapely import contains_xy
from shapely.affinity import affine_transform
from shapely.geometry import Polygon
from shapely.strtree import STRtree

from experiments.visnotes_common import (
    COMPACT, REG, Method, checked_compact_report, file_hash, make_geometry, read_json,
    root_relative, save_json,
)
from experiments.visnotes_remaining_01.review_results import (
    audit_compact, audit_legacy, audit_tree, compare, first_fit, measured_layout, require,
)
from experiments.tree_optimization_comparison_01.review_results import check_tree, evaluate

ELEVATIONS = (35, 75, 90)
BASELINES = ("greedy-input", "greedy-size", "greedy-degree")
KEYS = ("input", "condition", "seed")
REPORT_ERRORS = (OSError, KeyError, TypeError, ValueError, IndexError, RuntimeError)
SEARCH_ENDS = ("time_budget", "time_budget_exhausted")
ARCHIVE_AUDIT_SECONDS = 900


def spans(geometry, levels):
    by_node = {node["id"]: [] for node in geometry.data["nodes"]}
    for edge, level in zip(geometry.data["hyperedges"], levels, strict=True):
        for vertex in set(edge["nodes"]):
            by_node[vertex].append(level)
    return {node: max(heights) - min(heights) if heights else 0 for node, heights in by_node.items()}


def input_polygons(geometry):
    xy = {node["id"]: (node["x"], node["y"]) for node in geometry.data["nodes"]}
    x, y = zip(*xy.values())
    span = max(max(x) - min(x), max(y) - min(y)) or 1
    polygons = []
    for index, edge in enumerate(geometry.data["hyperedges"]):
        ring = [point for point, _ in groupby(xy[node] for node in edge["nodes"])]
        if ring and ring[-1] == ring[0]:
            ring.pop()
        if len(ring) < 3:
            continue
        polygon = Polygon(ring)
        if not polygon.is_valid:
            polygon = polygon.buffer(0)
        if polygon.area > 0:
            polygons.append((index, polygon))
    return polygons, span, ((min(x) + max(x)) / 2, (min(y) + max(y)) / 2)


def projection(polygons, span, center, levels, elevation):
    """Rasterize independently with a dense lattice and count area intersections."""
    yaw, pitch = math.radians(45), math.radians(elevation)
    factor = 384 / span
    a, b = -math.sin(yaw) * factor, math.cos(yaw) * factor
    d, e = -math.cos(yaw) * math.sin(pitch) * factor, -math.sin(yaw) * math.sin(pitch) * factor
    lift = 0 if elevation == 90 else math.cos(pitch) * (span / 100) * factor
    minimum, x, y = min(levels), *center
    shapes = [
        affine_transform(polygon, [a, b, d, e, -a * x - b * y,
                                   -d * x - e * y + (levels[index] - minimum) * lift])
        for index, polygon in polygons
    ]
    bounds = [
        (math.ceil(x0 - .5), math.ceil(y0 - .5), math.floor(x1 - .5) + 1, math.floor(y1 - .5) + 1)
        for x0, y0, x1, y1 in (shape.bounds for shape in shapes)
    ]
    left = min((box[0] for box in bounds), default=0)
    top = min((box[1] for box in bounds), default=0)
    width = max((box[2] for box in bounds), default=0) - left
    height = max((box[3] for box in bounds), default=0) - top
    require(0 <= width * height <= 10_000_000, "fixed projection raster exceeds its budget")
    raster = np.zeros((height, width), dtype=np.uint16)
    for shape, (x0, y0, x1, y1) in zip(shapes, bounds, strict=True):
        if x1 > x0 and y1 > y0:
            raster[y0 - top:y1 - top, x0 - left:x1 - left] += contains_xy(
                shape, np.arange(x0, x1)[None, :] + .5, np.arange(y0, y1)[:, None] + .5,
            )
    intersections = STRtree(shapes).query(shapes, predicate="intersects").T
    overlaps = sum(
        1 for i, j in intersections
        if i < j and shapes[i].intersection(shapes[j]).area > 1e-9
    )
    return {
        "azimuth_degrees": 45, "elevation_degrees": elevation, "pixels_per_xy_span": 384,
        "polygons_measured": len(shapes), "covered_pixel_count": int(np.count_nonzero(raster)),
        "overdraw_pixel_count": int(np.count_nonzero(raster > 1)),
        "overdraw_sample_count": int((raster.astype(np.int32) - 1).clip(min=0).sum()),
        "max_face_depth": int(raster.max(initial=0)), "positive_area_overlap_pairs": overlaps,
    }


def projected_views(geometry, levels, pillar_length, cache):
    digest = geometry.hashes["input_sha256"]
    if digest not in cache:
        cache[digest] = input_polygons(geometry)
    polygons, span, center = cache[digest]
    views = {}
    for elevation in ELEVATIONS:
        key = (digest, elevation, () if elevation == 90 else levels)
        if key not in cache:
            cache[key] = projection(polygons, span, center, levels, elevation)
        views[str(elevation)] = dict(
            cache[key], projected_pillar_length_px=(
                0 if elevation == 90 else pillar_length * math.cos(math.radians(elevation)) * 3.84
            ),
        )
    return views


def validate_tree_case(geometry, levels, report, case, directory):
    expected = {
        "method": "anneal", "seed": case["seed"], "reg": REG,
        "max_iterations": case["trial_budget"], "time_budget": case["solver_internal_budget"],
    }
    require(all(report["settings"].get(key) == value for key, value in expected.items())
            and report["provenance"]["input_sha256"] == geometry.hashes["input_sha256"],
            "tree solver used mismatched settings or input")
    require(report["problem_signature"] == geometry.hashes["problem_signature"], "tree graph signature changed")
    summary = report["summary"]
    iterations, reason = summary["attempts"], summary["stop_reason"]
    require(0 <= iterations <= case["trial_budget"] and (
        reason == "time_budget_exhausted" or
        (reason == "max_iterations_reached" and iterations == case["trial_budget"])
    ), "tree solver termination is inconsistent with its budget")
    require(0 <= summary["total_seconds"] <= case["solver_wall_seconds"], "tree solver time is invalid")
    errors = []
    check_tree(report["best"], levels, "report.best", errors)
    for filename, label in (("initial.json", "initial"), ("checkpoint.json", "best")):
        saved_levels, _ = measured_layout(geometry, read_json(directory / filename), continuous=False)
        check_tree(report[label], saved_levels, f"report.{label}", errors)
        compare(report[label]["metrics"], evaluate(geometry, saved_levels), f"report.{label}.metrics")
    require(not errors, "; ".join(errors))
    compare(report["best_metrics"], evaluate(geometry, levels), "report.best_metrics")
    return iterations, reason


def rebuild_case(case, directory, geometry, settings, projection_cache):
    record = {key: case[key] for key in (
        *KEYS, "phase", "status", "termination_reason", "solver_wall_seconds", "trial_budget",
        "solver_internal_budget", "subprocess_wall_budget", "command", "input_sha256",
        "started_at_utc", "finished_at_utc", "exit_code", "error",
    ) if key in case}
    record["case_directory"] = root_relative(directory)
    if case["status"] == "pending":
        return record
    filenames = ("case.json", "execution.json", "layout.json", "report.json", "run.log",
                 "initial.json", "checkpoint.json")
    record["artifacts"] = {
        name: file_hash(directory / name) for name in filenames if (directory / name).is_file()
    }
    try:
        require(case["input_sha256"] == geometry.hashes["input_sha256"], "per-case input hash differs")
        wall, cap = case["solver_wall_seconds"], case["subprocess_wall_budget"]
        require(math.isfinite(wall) and wall >= 0 and cap == 35, "invalid wall-clock metadata")
        if case["status"] == "timeout":
            require(wall >= cap - 0.05 and case["termination_reason"] == "case_wall_budget",
                    "saved timeout has inconsistent wall time or termination")
            require(not (directory / "layout.json").is_file(), "external timeout saved an unaudited final layout")
            return record
        require(case["status"] in ("verified", "exited") and case["exit_code"] == 0,
                "case did not exit successfully")
        layout = read_json(directory / "layout.json")
        solver = settings["solver"]
        continuous = solver in ("solve_layers.py", "solve_layers_dsatur_l1.py")
        levels, metrics = measured_layout(geometry, layout, continuous)
        if "metrics" in case:
            compare(case["metrics"], metrics, "saved metrics")
        if solver == COMPACT.solver:
            report = read_json(directory / "report.json")
            require(report["backend"] == "native", "unexpected direct solver backend")
            require(report["initial_layers"] == first_fit(geometry, settings["method"]),
                    "initial layout differs from independent deterministic coloring")
            if "stages" in case:
                audit_compact(geometry, levels, report, case, settings, {})
            else:
                method = Method(**{**settings, "moves": tuple(settings["moves"])})
                _, complete, _ = checked_compact_report(
                    report, geometry, case, method, levels, metrics, math.inf, {},
                    case["trial_budget"], case["solver_internal_budget"], wall,
                )
                require(complete, "direct solver stage did not save")
            iterations, reason = report["iterations"], report["termination_reason"]
            record["backend"] = report["backend"]
        elif solver == "solve_layers_tree.py":
            report = read_json(directory / "report.json")
            if "trajectory" in case:
                audit_tree(geometry, levels, metrics, report, case, directory)
            iterations, reason = validate_tree_case(geometry, levels, report, case, directory)
        else:
            log = (directory / "run.log").read_text(encoding="utf-8")
            if solver == "solve_layers_dsatur_l1.py":
                iterations = layout["solver"]["iterations"]
                if record["phase"] == "measurement":
                    require("HiGHS settings: threads=1 parallel=False" in log,
                            "measurement LP did not record single-thread mode")
            else:
                match = re.search(r"Optimization converged successfully in (\d+) iterations", log)
                require(match, "QP convergence is missing")
                iterations = int(match[1])
            reason = "converged"
            audit_legacy(layout, metrics, dict(case, iterations=iterations, termination_reason=reason),
                         log, case["condition"])
        if "iterations" in case:
            require(case["iterations"] == iterations and case["termination_reason"] == reason,
                    "solver termination disagrees with archived record")
        views = projected_views(geometry, levels, metrics["pillar_length"], projection_cache)
        if "projection" in case:
            expected = {key: value for key, value in views["35"].items() if key != "positive_area_overlap_pairs"}
            compare(case["projection"], expected, "fixed-view projection")
        by_node = spans(geometry, levels)
        worst = max(by_node.values(), default=0)
        metrics.update(
            worst_vertex_span=worst,
            worst_vertex_ids=[node for node, span in by_node.items() if span == worst],
        )
        record.update(
            status="verified", iterations=iterations, termination_reason=reason, metrics=metrics,
            projection=views, wall_over_budget=wall > cap,
            within_search_budget=wall <= cap and reason not in SEARCH_ENDS,
            vertex_spans=[[node, span] for node, span in by_node.items()],
        )
    except REPORT_ERRORS as error:
        record.update(status="failed", termination_reason="verification_error", error=str(error))
    return record


def case_key(case):
    return tuple(case[field] for field in KEYS)


def audit_archive(archive, output, sources, phases, plan, case_path, provenance, metadata_only=False):
    """Verify the exact #9257 case matrix, not whatever cases happen to be discoverable."""
    output.mkdir(parents=True, exist_ok=False)
    geometries = {name: make_geometry(path, REG) for name, (path, _) in sources.items()}
    manifests = {}
    records = []
    cache = {}
    start = monotonic()
    for phase, (inputs, methods) in phases.items():
        phase_path = archive / phase
        manifest_path, summary_path = phase_path / "manifest.json", phase_path / "summary.json"
        manifest, summary = read_json(manifest_path), read_json(summary_path)
        require(manifest["experiment"] == "visnotes_public_validation_01" and manifest["phase"] == "benchmark",
                "archived phase does not match the benchmark")
        require(manifest["regularization"] == REG and manifest["case_wall_limit_seconds"] == 35,
                "archived common conditions differ")
        require(set(manifest["inputs"]) == set(inputs) and all(
            manifest["inputs"][name]["sha256"] == geometries[name].hashes["input_sha256"] for name in inputs
        ), "archived input hash or roster differs")
        require(manifest["conditions"] == {
            name: {**asdict(method), "moves": list(method.moves)} for name, method in methods.items()
        }, "archived settings differ")
        expected = {case_key(case) for case in plan(inputs, methods, tuple(range(5)))}
        for label, cases in (("manifest", manifest["cases"]), ("summary", summary["cases"])):
            require(len(cases) == len(expected) and {case_key(case) for case in cases} == expected,
                    f"{phase} {label} case roster differs")
        manifests[phase] = {
            "count": len(expected), "manifest_sha256": file_hash(manifest_path),
            "summary_sha256": file_hash(summary_path), "original_provenance": manifest["provenance"],
        }
        for case in summary["cases"]:
            directory = case_path(phase_path, case)
            saved = read_json(directory / "case.json")
            require(all(case.get(key) == value for key, value in saved.items()),
                    f"{directory}: individual record differs from summary")
            require(case["trial_budget"] == 20_000, f"{directory}: wrong proposal budget")
            if not metadata_only and monotonic() - start < ARCHIVE_AUDIT_SECONDS:
                records.append(rebuild_case(
                    dict(case, phase=phase), directory, geometries[case["input"]],
                    manifest["conditions"][case["condition"]], cache,
                ))
            elif not metadata_only:
                records.append(dict(case, phase=phase, status="pending",
                                    termination_reason="total_verification_budget"))
        print(f"{phase}: {len(expected)} recorded cases", flush=True)
    manifest = {
        "experiment": "visnotes_agenda_a_01", "mode": "archive_audit", "metadata_only": metadata_only,
        "archive": str(archive), "phases": manifests, "audit_provenance": provenance,
        "total_budget_seconds": ARCHIVE_AUDIT_SECONDS, "elapsed_seconds": monotonic() - start,
        "inputs": {name: {"path": root_relative(sources[name][0]), **geometry.hashes}
                   for name, geometry in geometries.items()},
    }
    save_json(output / "manifest.json", manifest)
    if not metadata_only:
        write_summary(output, records, manifest)
    return int(any(case["status"] not in ("verified", "timeout") for case in records))


def gate_results(records):
    rows = []
    for name in dict.fromkeys(row["input"] for row in records):
        cases = [row for row in records if row["input"] == name and row["status"] == "verified"]
        refs = {row["condition"]: row["metrics"] for row in cases if row["condition"] in BASELINES}
        full = [row for row in cases if row["condition"] == "full"]
        if set(refs) != set(BASELINES) or sorted(row["seed"] for row in full) != list(range(5)):
            continue
        best = min(BASELINES, key=lambda order: (refs[order]["used_layer_count"], refs[order]["pillar_length"]))
        count, pillar = refs[best]["used_layer_count"], refs[best]["pillar_length"]
        measured = [row["metrics"] for row in full]
        per_layout = [{str(key): span for key, span in row["vertex_spans"]} for row in full]
        reference = next(
            {str(node): span for node, span in row["vertex_spans"]} for row in cases if row["condition"] == best
        )
        largest_increase = max(reference, key=lambda key: median(row[key] for row in per_layout) - reference[key])
        rows.append({
            "input": name, "baseline": best,
            "first_fit": {order: {key: metrics[key] for key in ("used_layer_count", "pillar_length")}
                          for order, metrics in refs.items()},
            "proposal": {
                "layer_counts": [m["used_layer_count"] for m in measured],
                "pillar_lengths": [m["pillar_length"] for m in measured],
                "median_pillar_length": median(m["pillar_length"] for m in measured),
                "same_layer_violations": [m["overlap_violation_count"] for m in measured],
            },
            "largest_median_span_increase": {
                "vertex_id": largest_increase, "first_fit": reference[largest_increase],
                "proposal": [row[largest_increase] for row in per_layout],
            },
            "passes_quantitative_threshold": (
                all(m["used_layer_count"] <= count and m["overlap_violation_count"] == 0 for m in measured)
                and median(m["pillar_length"] for m in measured) < pillar
            ),
        })
    return {"minimum_passing_inputs": 2, "inputs": rows,
            "passing_input_count": sum(row["passes_quantitative_threshold"] for row in rows)}


def flat_row(record):
    fields = {key: record.get(key) for key in (
        "phase", *KEYS, "status", "termination_reason", "solver_wall_seconds", "iterations",
        "wall_over_budget", "within_search_budget", "error",
    )}
    metrics = record.get("metrics", {})
    fields.update({key: metrics.get(key) for key in (
        "used_layer_count", "distinct_height_values", "height_range", "pillar_length", "l2_scaled_qp",
        "overlap_violation_count", "top5_constrained_hub_mean_span", "worst_vertex_span",
    )})
    hubs = metrics.get("constrained_hubs", [])
    fields.update(hub_ids=";".join(str(row["node_id"]) for row in hubs),
                  hub_spans=";".join(str(row["span"]) for row in hubs),
                  worst_vertex_ids=";".join(map(str, metrics.get("worst_vertex_ids", []))))
    for elevation in ELEVATIONS:
        view = record.get("projection", {}).get(str(elevation), {})
        for key in ("overdraw_pixel_count", "positive_area_overlap_pairs", "projected_pillar_length_px"):
            fields[f"{key}_{elevation}"] = view.get(key)
    return fields


def write_csv(path, rows):
    if rows:
        with path.open("x", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


def write_summary(output, records, manifest):
    provenance = manifest["audit_provenance"] if "audit_provenance" in manifest else manifest["provenance"]
    evidence = {
        "runner_git_commit": provenance["git_commit"],
        "runner_sources_sha256": {
            key if "/" in key and ":" not in key else key.replace("\\", "/").rsplit("/", 1)[-1]: value
            for key, value in provenance["source_sha256"].items()
        },
        "inputs_sha256": {
            name: (record["input_sha256"] if "input_sha256" in record else record["sha256"])
            for name, record in manifest["inputs"].items()
        },
        "archive_phases": {
            phase: {"git_commit": value["original_provenance"]["git_commit"],
                    "manifest_sha256": value["manifest_sha256"], "summary_sha256": value["summary_sha256"]}
            for phase, value in manifest.get("phases", {}).items()
        },
        "case_artifacts_sha256": [
            {**{key: row[key] for key in ("phase", *KEYS)}, "artifacts": row.get("artifacts", {})}
            for row in records
        ],
    }
    save_json(output / "provenance-public.json", evidence)
    save_json(output / "audited-cases.json", {
        "counts": dict(Counter(row["status"] for row in records)),
        "search_budget_terminations": sum(row["termination_reason"] in SEARCH_ENDS for row in records),
        "overruns": [
            {key: row[key] for key in ("phase", *KEYS, "solver_wall_seconds")}
            for row in records if row.get("wall_over_budget")
        ],
        "cases": [{key: value for key, value in row.items() if key != "vertex_spans"} for row in records],
    })
    save_json(output / "gate.json", gate_results(records))
    flat = [flat_row(row) for row in records]
    write_csv(output / "cases.csv", flat)
    groups = defaultdict(list)
    for row in flat:
        groups[(row["phase"], row["input"], row["condition"])].append(row)
    aggregates = []
    numeric_fields = [
        "solver_wall_seconds", "iterations", "used_layer_count", "distinct_height_values", "height_range",
        "pillar_length", "l2_scaled_qp", "overlap_violation_count", "top5_constrained_hub_mean_span",
        "worst_vertex_span",
        *(f"{key}_{elevation}" for elevation in ELEVATIONS for key in (
            "overdraw_pixel_count", "positive_area_overlap_pairs", "projected_pillar_length_px",
        )),
    ]
    for (phase, name, condition), members in groups.items():
        record = {"phase": phase, "input": name, "condition": condition, "planned": len(members)}
        completed = [row for row in members if row["status"] == "verified"]
        record.update(
            verified=len(completed), timeouts=sum(row["status"] == "timeout" for row in members),
            search_budget=sum(row["termination_reason"] in SEARCH_ENDS for row in members),
            wall_overruns=sum(bool(row["wall_over_budget"]) for row in members),
        )
        for field in numeric_fields:
            values = [row[field] for row in completed
                      if row[field] is not None and (field != "solver_wall_seconds" or not row["wall_over_budget"])]
            for suffix, func in (("min", min), ("median", median), ("max", max)):
                record[f"{field}_{suffix}"] = func(values) if values else None
        aggregates.append(record)
    write_csv(output / "methods.csv", aggregates)
