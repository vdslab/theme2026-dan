"""Shared JSON/hash/geometry helpers for VisNotes revision 01 data scripts."""

from __future__ import annotations

import json
from pathlib import Path
import sys

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.tree_optimization_comparison_01.review_results import file_hash, make_geometry, read_json
from experiments.visnotes_metrics import overlap_bounds
from solve_polygon_layout import PolygonProblem, measure

REG = 1e-5


def encoded_json(data: object) -> bytes:
    return (json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n").encode("utf-8")


def write_json(path: Path, data: object) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = encoded_json(data)
    path.write_bytes(payload)
    return file_hash(path)


def summarize_dataset(path: Path, data: dict | None = None, reg: float = REG) -> dict:
    payload = read_json(path) if data is None else data
    geometry = make_geometry(path, reg)
    problem = PolygonProblem(payload)
    shape = measure(problem, problem.initial, reorder=False)
    bounds = overlap_bounds(geometry.size, geometry.overlaps)
    return {
        "file": path.name,
        "path": path.relative_to(REPO_ROOT).as_posix() if path.is_relative_to(REPO_ROOT) else path.name,
        "sha256": geometry.hashes["input_sha256"],
        "problem_signature": geometry.hashes["problem_signature"],
        "overlaps_sha256": geometry.hashes["overlaps_sha256"],
        "vertex_count": len(payload["nodes"]),
        "hyperedge_count": len(payload["hyperedges"]),
        "shape_metrics": shape,
        "overlap_bounds": bounds,
    }
