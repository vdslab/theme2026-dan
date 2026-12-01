"""Reaudit the public comparison and run the shared-budget VisNotes experiment A."""

import argparse
from collections import Counter
from dataclasses import asdict, replace
from datetime import datetime, timezone
import os
from pathlib import Path
import platform
import subprocess
import sys
from time import monotonic

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from experiments.visnotes_common import (
    COMPACT, CONDITIONS, OBJECTIVES, REG, file_hash, make_geometry,
    manifest_sources, read_json, root_relative, save_json, solver_command,
)
from experiments.visnotes_remaining_01.review_results import require
from experiments.visnotes_agenda_a_01.verify import (
    audit_archive, rebuild_case, write_summary,
)

EXPERIMENT = "visnotes_agenda_a_01"
INPUTS = ("dblp", "dblp-medium", "marseille")
SEEDS = tuple(range(5))
BENCHMARK = CONDITIONS["benchmark"]
METHODS = {
    "tree-sa": BENCHMARK["tree-sa"],
    "squared": OBJECTIVES["squared"],
    "full": BENCHMARK["full"],
    "qp-l2": BENCHMARK["qp-l2"],
    "lp-l1": BENCHMARK["lp-l1"],
    **{
        f"no-{omit}": replace(COMPACT, moves=tuple(move for move in COMPACT.moves if move != omit))
        for omit in COMPACT.moves
    },
}
CASE_SECONDS = 35.0
INTERNAL_SECONDS = 32.2
TOTAL_SECONDS = 4200.0
TRIALS = 20_000


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def plan(inputs, conditions, seeds):
    return [
        {"input": name, "condition": condition, "seed": seed}
        for name in inputs
        for condition in conditions
        for seed in ((None,) if conditions[condition].deterministic else seeds)
    ]


def case_path(output, case):
    seed = case["seed"]
    return output / case["input"] / case["condition"] / ("deterministic" if seed is None else f"seed-{seed}")


def archive_inputs(archive):
    main = read_json(archive / "public-main/manifest.json")
    result = {}
    for name in INPUTS:
        source = archive / "inputs" / f"{name}.json"
        source_manifest = archive / "inputs" / f"{name}.manifest.json"
        digest = file_hash(source)
        require(main["inputs"][name]["sha256"] == digest, f"{name}: archived input hash disagrees")
        require(
            read_json(source_manifest)["layout_input_sha256"] == digest,
            f"{name}: source manifest hash disagrees",
        )
        suffix = f"/inputs/{name}.manifest.json"
        [expected] = [value for key, value in main["source_data_manifests"].items() if key.endswith(suffix)]
        require(file_hash(source_manifest) == expected, f"{name}: input provenance does not match the archive")
        result[name] = (source, source_manifest)
    return result


def execute(case, method, source, output, library, trials, wall, internal):
    directory = case_path(output, case)
    directory.mkdir(parents=True, exist_ok=False)
    command = solver_command(method, source, directory, case["seed"], trials, internal)
    if method.solver == COMPACT.solver:
        command += ["--backend", "native", "--native-library", str(library)]
    if method.solver == "solve_layers_dsatur_l1.py":
        command[2] = str(Path(__file__).with_name("single_thread_lp.py"))
    record = dict(
        case, command=command, trial_budget=trials, input_sha256=file_hash(source),
        case_directory=root_relative(directory), subprocess_wall_budget=wall,
        solver_internal_budget=internal if method.solver in (COMPACT.solver, "solve_layers_tree.py") else None,
        started_at_utc=utc_now(),
    )
    start = monotonic()
    try:
        with (directory / "run.log").open("xb") as log:
            process = subprocess.run(
                command, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, timeout=wall,
                env={**os.environ, "PYTHONIOENCODING": "utf-8"}, check=False,
            )
        status = "exited" if process.returncode == 0 else "failed"
        record.update(status=status, exit_code=process.returncode, termination_reason="process_exit")
    except subprocess.TimeoutExpired:
        record.update(status="timeout", termination_reason="case_wall_budget")
    except (KeyboardInterrupt, OSError) as error:
        status = "interrupted" if isinstance(error, KeyboardInterrupt) else "failed"
        record.update(status=status, termination_reason="execution_error", error=str(error))
    record.update(solver_wall_seconds=monotonic() - start, finished_at_utc=utc_now())
    save_json(directory / "execution.json", record)
    print(f"{case['input']}/{case['condition']}/{case['seed']}: {record['status']}", flush=True)
    return record


def read_manifest_sources(methods, library=None):
    provenance = manifest_sources("benchmark", methods)
    files = sorted(Path(__file__).parent.glob("*.py"))
    files.append(ROOT / "experiments/visnotes_remaining_01/review_results.py")
    if library is not None:
        files.extend(ROOT / "native" / name for name in ("compact_search.py", "compact_search.cpp", "compact_search.h"))
        files.append(library)
    sources = provenance["source_sha256"]
    sources.update({root_relative(path): file_hash(path) for path in files})
    provenance["relevant_git_status"] = subprocess.check_output(
        ["git", "status", "--porcelain", "--untracked-files=all", "--",
         *(path for path in sources if not Path(path).is_absolute())], cwd=ROOT, text=True,
    ).splitlines()
    provenance["environment"].update(
        platform=platform.platform(), processor=platform.processor(),
        highs_threads=1, highs_parallel=False,
    )
    return provenance


def input_metadata(sources, names):
    return {
        name: {
            "path": root_relative(source), "sha256": file_hash(source),
            "source_manifest": read_json(source_manifest), "source_manifest_sha256": file_hash(source_manifest),
        }
        for name, (source, source_manifest) in sources.items() if name in names
    }


def measure(args, sources):
    inputs = args.input or ((INPUTS[0],) if args.smoke else INPUTS)
    seeds = args.seed or ((0,) if args.smoke else SEEDS)
    methods = {name: METHODS[name] for name in (args.condition or METHODS)}
    trials, wall, internal = (30, CASE_SECONDS, 3.0) if args.smoke else (TRIALS, CASE_SECONDS, INTERNAL_SECONDS)
    library = args.native_library.resolve(strict=True)
    cases = plan(inputs, methods, seeds)
    provenance = read_manifest_sources(tuple(methods.values()), library)
    output = args.output
    output.mkdir(parents=True, exist_ok=False)
    save_json(output / "manifest.json", {
        "experiment": EXPERIMENT, "mode": "measure", "smoke": args.smoke,
        "created_at_utc": utc_now(), "regularization": REG, "overlap_area_threshold": 1e-9,
        "archive": str(args.archive), "inputs": input_metadata(sources, inputs),
        "conditions": {name: asdict(method) for name, method in methods.items()},
        "cases": cases, "trial_limit": trials, "case_wall_limit_seconds": wall,
        "internal_search_limit_seconds": internal, "total_budget_seconds": TOTAL_SECONDS,
        "native_library": root_relative(library), "provenance": provenance,
    })
    start = monotonic()
    deadline = start + TOTAL_SECONDS
    executions = []
    for case in cases:
        if deadline - monotonic() < wall:
            break
        execution = execute(case, methods[case["condition"]], sources[case["input"]][0],
                            output, library, trials, wall, internal)
        executions.append(execution)
        if execution["status"] == "interrupted":
            break
    reason = "interrupted" if executions and executions[-1]["status"] == "interrupted" else "total_budget"
    executions.extend(dict(case, status="pending", termination_reason=reason) for case in cases[len(executions):])
    save_json(output / "execution-summary.json", {
        "elapsed_seconds": monotonic() - start,
        "counts": dict(Counter(case["status"] for case in executions)),
        "cases": executions,
    })
    return verify_measurement(output, sources, deadline)


def verify_measurement(output, sources, deadline):
    manifest = read_json(output / "manifest.json")
    executions = read_json(output / "execution-summary.json")["cases"]
    require([tuple(case[key] for key in ("input", "condition", "seed")) for case in executions] ==
            [tuple(case[key] for key in ("input", "condition", "seed")) for case in manifest["cases"]],
            "execution manifest and records differ")
    require(all(file_hash(ROOT / path) == digest for path, digest in manifest["provenance"]["source_sha256"].items()),
            "saved measurement code or native library has changed")
    geometries = {name: make_geometry(sources[name][0], REG) for name in manifest["inputs"]}
    for name, geometry in geometries.items():
        require(geometry.hashes["input_sha256"] == manifest["inputs"][name]["sha256"],
                f"{name}: measurement input changed")
    rows = []
    cache = {}
    for execution in executions:
        case = dict(execution, phase="measurement")
        directory = case_path(output, case)
        if case["status"] != "pending":
            require(read_json(directory / "execution.json") == execution, "execution summary differed from case")
        if monotonic() < deadline:
            case = rebuild_case(case, directory, geometries[case["input"]],
                                manifest["conditions"][case["condition"]], cache)
        else:
            case.update(status="pending", termination_reason="total_verification_budget")
        rows.append(case)
        if directory.is_dir():
            save_json(directory / "case.json", case)
    write_summary(output, rows, manifest)
    return int(any(case["status"] not in ("verified", "timeout") for case in rows))


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    subcommands = parser.add_subparsers(dest="mode", required=True)
    for mode in ("audit", "measure", "figure"):
        command = subcommands.add_parser(mode)
        command.add_argument("--output", required=True, type=Path)
        if mode != "figure":
            command.add_argument("--archive", required=True, type=Path)
        if mode == "audit":
            command.add_argument("--metadata-only", action="store_true", help="Validate input and journal coverage only")
        elif mode == "measure":
            command.add_argument("--native-library", required=True, type=Path)
            command.add_argument("--smoke", action="store_true")
            command.add_argument("--input", nargs="+", choices=INPUTS)
            command.add_argument("--condition", nargs="+", choices=tuple(METHODS))
            command.add_argument("--seed", nargs="+", type=int, choices=SEEDS)
        else:
            command.add_argument("--audit", required=True, type=Path)
            command.add_argument("--measurement", required=True, type=Path)
    args = parser.parse_args()
    args.output = args.output.resolve()
    if args.mode != "figure":
        args.archive = args.archive.resolve(strict=True)
        if args.output.is_relative_to(args.archive):
            parser.error("the new output may not be placed inside the read-only archive")
    if args.mode == "measure":
        for name in ("input", "condition", "seed"):
            picks = getattr(args, name) or []
            if len(set(picks)) != len(picks):
                parser.error(f"--{name} must contain unique values")
    return args


def main():
    args = parse_args()
    if args.mode == "figure":
        from experiments.visnotes_agenda_a_01.figures import figure
        figure(args.audit, args.measurement, args.output)
        return 0
    sources = archive_inputs(args.archive)
    if args.mode == "measure":
        return measure(args, sources)
    expected = {
        "public-main": (INPUTS, {**{name: method for name, method in BENCHMARK.items()
                                    if name not in ("qp-l2", "lp-l1", "tree-sa")}, **OBJECTIVES}),
        "public-legacy": (("dblp", "marseille"),
                          {name: BENCHMARK[name] for name in ("qp-l2", "lp-l1", "tree-sa")}),
    }
    return audit_archive(args.archive, args.output, sources, expected, plan, case_path,
                         read_manifest_sources(tuple(BENCHMARK.values())),
                         metadata_only=args.metadata_only)


if __name__ == "__main__":
    sys.exit(main())
