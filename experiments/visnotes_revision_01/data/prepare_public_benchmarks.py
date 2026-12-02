#!/usr/bin/env python3
"""Reconstruct public DBLP benchmarks and repair the Marseille 200:1 layout collapse.

All outputs are derived strictly from repository-local archived layouts under
results/experiments/visnotes_agenda_a_01/measure-01/ without external worktrees.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from hashlib import sha256
import math
from pathlib import Path
import sys

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.tree_optimization_comparison_01.review_results import make_geometry, overlap_pairs, read_json
from experiments.visnotes_metrics import overlap_profile, projection_metrics
from experiments.visnotes_revision_01.data.io_utils import REG, encoded_json, summarize_dataset, write_json

DEFAULT_MEASURE_DIR = REPO_ROOT / "results" / "experiments" / "visnotes_agenda_a_01" / "measure-01"
DEFAULT_OUTPUT_DIR = Path(__file__).resolve().parent
MARSEILLE_GRID_COLUMNS = 4
MARSEILLE_GRID_PITCH = 2.8


def strip_layout_to_input(layout: dict) -> dict:
    return {
        "nodes": layout["nodes"],
        "hyperedges": [
            {k: v for k, v in edge.items() if k != "layer"}
            for edge in layout["hyperedges"]
        ],
    }


def connected_components(data: dict) -> list[list[int]]:
    adjacency: dict[int, set[int]] = defaultdict(set)
    for edge in data["hyperedges"]:
        members = edge["nodes"]
        for u in members:
            adjacency[u].update(members)

    seen: set[int] = set()
    components: list[list[int]] = []
    for node in data["nodes"]:
        nid = node["id"]
        if nid in seen:
            continue
        queue = [nid]
        seen.add(nid)
        comp = []
        while queue:
            u = queue.pop()
            comp.append(u)
            for v in sorted(adjacency[u]):
                if v not in seen:
                    seen.add(v)
                    queue.append(v)
        components.append(sorted(comp))
    return components


def pack_marseille_components(
    raw_input: dict,
    columns: int = MARSEILLE_GRID_COLUMNS,
    pitch: float = MARSEILLE_GRID_PITCH,
) -> tuple[dict, dict]:
    components = connected_components(raw_input)
    if len(components) != 12:
        raise ValueError(f"Expected 12 connected components in marseille, found {len(components)}")

    node_by_id = {node["id"]: dict(node) for node in raw_input["nodes"]}
    component_summaries = []
    for k, comp in enumerate(components):
        xs = [node_by_id[u]["x"] for u in comp]
        ys = [node_by_id[u]["y"] for u in comp]
        mean_x = sum(xs) / len(xs)
        mean_y = sum(ys) / len(ys)
        old_cx = float(round(mean_x)) if abs(mean_x - round(mean_x)) < 1e-11 else mean_x
        old_cy = 0.0 if abs(mean_y) < 1e-11 else mean_y
        col = k % columns
        row = k // columns
        new_cx = round(col * pitch, 6)
        new_cy = round(-row * pitch, 6)
        for u in comp:
            node_by_id[u]["x"] = round(node_by_id[u]["x"] - old_cx + new_cx, 12)
            node_by_id[u]["y"] = round(node_by_id[u]["y"] - old_cy + new_cy, 12)
        component_summaries.append({
            "component_index": k,
            "vertex_count": len(comp),
            "old_center": [old_cx, old_cy],
            "new_center": [new_cx, new_cy],
        })

    packed = {
        "nodes": [node_by_id[node["id"]] for node in raw_input["nodes"]],
        "hyperedges": raw_input["hyperedges"],
    }

    # Verify exact preservation of within-component pairwise distances and overlap pairs.
    old_map = {n["id"]: (n["x"], n["y"]) for n in raw_input["nodes"]}
    new_map = {n["id"]: (n["x"], n["y"]) for n in packed["nodes"]}
    max_shape_drift = 0.0
    for comp in components:
        for i in range(len(comp)):
            u = comp[i]
            for j in range(i + 1, len(comp)):
                v = comp[j]
                d_old = math.hypot(old_map[u][0] - old_map[v][0], old_map[u][1] - old_map[v][1])
                d_new = math.hypot(new_map[u][0] - new_map[v][0], new_map[u][1] - new_map[v][1])
                max_shape_drift = max(max_shape_drift, abs(d_old - d_new))
    if max_shape_drift > 1e-10:
        raise ValueError(f"Relative geometry drifted during Marseille packing: {max_shape_drift}")

    old_overlaps = overlap_pairs(raw_input["nodes"], [e["nodes"] for e in raw_input["hyperedges"]])
    new_overlaps = overlap_pairs(packed["nodes"], [e["nodes"] for e in packed["hyperedges"]])
    if old_overlaps != new_overlaps:
        raise ValueError("Marseille packing altered the polygon overlap graph C")

    packing_info = {
        "strategy": "deterministic_2d_grid_translation_preserving_component_shape",
        "component_count": len(components),
        "grid_columns": columns,
        "grid_pitch": pitch,
        "max_intracomponent_pairwise_distance_drift": max_shape_drift,
        "components": component_summaries,
    }
    return packed, packing_info


def dataset_metrics(path: Path, data: dict) -> dict:
    geometry = make_geometry(path, REG)
    summary = summarize_dataset(path, data=data, reg=REG)
    xs = [n["x"] for n in data["nodes"]]
    ys = [n["y"] for n in data["nodes"]]
    x_span = max(xs) - min(xs)
    y_span = max(ys) - min(ys)
    summary.update({
        "x_bounds": [min(xs), max(xs)],
        "y_bounds": [min(ys), max(ys)],
        "x_span": x_span,
        "y_span": y_span,
        "aspect_ratio_xy": max(x_span, y_span) / max(min(x_span, y_span), 1e-12),
        "overlap_profile": overlap_profile(geometry),
    })
    return summary


def build_public_benchmarks(
    measure_dir: Path = DEFAULT_MEASURE_DIR,
    output_dir: Path = DEFAULT_OUTPUT_DIR,
) -> dict:
    provenance = read_json(measure_dir / "provenance-public.json")
    expected_hashes = provenance["inputs_sha256"]

    outputs = {}
    summary: dict[str, object] = {
        "provenance_source": str(measure_dir.relative_to(REPO_ROOT).as_posix()),
        "regularization": REG,
        "datasets": {},
    }

    # 1. Reconstruct and hash-verify dblp_tvcg.json and dblp_tpami.json.
    dblp_mapping = (
        ("dblp", "dblp_tvcg.json"),
        ("dblp-medium", "dblp_tpami.json"),
    )
    for src_key, out_name in dblp_mapping:
        seed0_path = measure_dir / src_key / "full" / "seed-0" / "layout.json"
        layout = read_json(seed0_path)
        reconstructed = strip_layout_to_input(layout)
        out_path = output_dir / out_name
        digest = write_json(out_path, reconstructed)
        if digest != expected_hashes[src_key]:
            raise ValueError(
                f"Reconstructed {out_name} SHA-256 ({digest}) != archived provenance ({expected_hashes[src_key]})"
            )
        # Cross-check against another deterministic/seeded layout in the archive.
        alt_path = measure_dir / src_key / "lp-l1" / "deterministic" / "layout.json"
        if alt_path.is_file():
            alt_reconstructed = strip_layout_to_input(read_json(alt_path))
            if alt_reconstructed != reconstructed:
                raise ValueError(f"{src_key}: seed-0 and lp-l1 layouts differ in underlying input geometry")

        metrics = dataset_metrics(out_path, reconstructed)
        metrics["archived_input_sha256_verified"] = True
        metrics["source_layout"] = str(seed0_path.relative_to(REPO_ROOT).as_posix())
        summary["datasets"][out_name] = metrics
        outputs[out_name] = out_path

    # 2. Reconstruct marseille raw baseline, verify its hash, and create marseille_fixed.json.
    marseille_seed0_path = measure_dir / "marseille" / "full" / "seed-0" / "layout.json"
    marseille_layout = read_json(marseille_seed0_path)
    marseille_raw = strip_layout_to_input(marseille_layout)
    raw_digest = sha256(encoded_json(marseille_raw)).hexdigest()
    if raw_digest != expected_hashes["marseille"]:
        raise ValueError(
            f"Reconstructed raw marseille SHA-256 ({raw_digest}) != archived provenance ({expected_hashes['marseille']})"
        )

    marseille_fixed, packing_info = pack_marseille_components(marseille_raw)
    fixed_path = output_dir / "marseille_fixed.json"
    write_json(fixed_path, marseille_fixed)
    outputs["marseille_fixed.json"] = fixed_path

    # Compare 35-deg orthographic projection before vs after packing using seed-0 layers.
    seed0_levels = [edge["layer"] for edge in marseille_layout["hyperedges"]]
    geom_before = make_geometry(marseille_seed0_path, REG)
    geom_after = make_geometry(fixed_path, REG)
    proj_before = projection_metrics(geom_before, seed0_levels, azimuth=45.0, elevation=35.0)
    proj_after = projection_metrics(geom_after, seed0_levels, azimuth=45.0, elevation=35.0)

    fixed_metrics = dataset_metrics(fixed_path, marseille_fixed)
    fixed_metrics["source_layout"] = str(marseille_seed0_path.relative_to(REPO_ROOT).as_posix())
    fixed_metrics["source_raw_input_sha256"] = raw_digest
    fixed_metrics["packing"] = packing_info
    fixed_metrics["projection_35deg_seed0_before_fix"] = proj_before
    fixed_metrics["projection_35deg_seed0_after_fix"] = proj_after
    summary["datasets"]["marseille_fixed.json"] = fixed_metrics

    summary_path = output_dir / "public_benchmarks_summary.json"
    write_json(summary_path, summary)
    outputs["public_benchmarks_summary.json"] = summary_path

    return {
        "outputs": outputs,
        "summary": summary,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measure-dir", type=Path, default=DEFAULT_MEASURE_DIR)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    args = parser.parse_args(argv)
    result = build_public_benchmarks(measure_dir=args.measure_dir, output_dir=args.output_dir)
    for name, info in result["summary"]["datasets"].items():
        ob = info["overlap_bounds"]
        print(
            f"{name}: V={info['vertex_count']}, E={info['hyperedge_count']}, "
            f"aspect={info['aspect_ratio_xy']:.2f}:1, overlaps={ob['overlap_count']}, "
            f"dsatur={ob['dsatur_upper_bound']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
