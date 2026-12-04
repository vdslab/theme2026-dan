#!/usr/bin/env python3
"""Prepare and freeze 3 HGPolyVis DBLP benchmarks (TOR 2020, THMS-TOH 2023, TPAMI 2020).

All inputs are read from repository-local CC0 1.0 sources under
experiments/visnotes_revision_01/data/raw_hgpolyvis/. Datasets that already carry
published 2D coordinates have their exact coordinates frozen deterministically;
a deterministic 2D coordinate-freezing helper is also provided for
coordinate-less hypergraphs under the pre-experiment one-shot XY freeze rule.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, groupby
import math
from pathlib import Path
import sys
import time

import numpy as np
from shapely.geometry import Polygon
from shapely.strtree import STRtree

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.tree_optimization_comparison_01.review_results import file_hash, make_geometry
from experiments.visnotes_metrics import overlap_bounds, overlap_profile
from experiments.visnotes_revision_01.data.io_utils import REG, summarize_dataset, write_json
from solve_polygon_layout import PolygonProblem, starrize

DEFAULT_RAW_DIR = Path(__file__).resolve().parent / "raw_hgpolyvis"
DEFAULT_OUTPUT_DIR = Path(__file__).resolve().parent

HGPOLYVIS_SPECS = (
    {
        "raw_filename": "publishing_TOR_2013_2020.er",
        "output_filename": "dblp_tor_2020.json",
        "title": "IEEE TOR (2013-2020)",
        "source_paper": "Oliver et al. (2024), Table 1",
    },
    {
        "raw_filename": "publishing_THMS_TLT_TOE_TOH_2013_2023.er",
        "output_filename": "dblp_thms_2023.json",
        "title": "IEEE THMS/TLT/TOE/TOH (2013-2023)",
        "source_paper": "Oliver et al. (2024), Table 1",
    },
    {
        "raw_filename": "publishing_TPAMI_2013_2020.er",
        "output_filename": "dblp_tpami_2020.json",
        "title": "IEEE TPAMI (2013-2020)",
        "source_paper": "Oliver et al. (2024), Table 1",
    },
)


def parse_er_file(path: Path) -> tuple[dict, dict]:
    """Parse an HGPolyVis .er file (space- or comma-delimited) into unified JSON."""
    lines = [line.strip() for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if not lines:
        raise ValueError(f"Empty .er file: {path}")

    is_space = lines[0] == "Nary Relationship Data"
    if is_space:
        n_nodes, n_edges = map(int, lines[1].split())
        v_start = 2
    elif lines[0] == "Nary Relationship Data 2D":
        n_nodes, n_edges = map(int, lines[3].split(","))
        v_start = 4
    else:
        raise ValueError(f"Unsupported .er header in {path}: {lines[0]!r}")

    expected_lines = v_start + n_nodes + n_edges
    if len(lines) != expected_lines:
        raise ValueError(f"{path.name}: expected {expected_lines} non-empty lines, got {len(lines)}")

    nodes: list[dict] = []
    seen_ci_labels: dict[str, int] = {}
    disambiguations: list[dict] = []
    for line in lines[v_start : v_start + n_nodes]:
        if is_space:
            parts = line.split()
            nid = int(parts[0])
            x, y = float(parts[-3]), float(parts[-2])
            raw_label = " ".join(parts[1:-3]).strip()
        else:
            parts = [p.strip() for p in line.split(",")]
            nid = int(parts[0])
            x, y = float(parts[-2]), float(parts[-1])
            raw_label = ",".join(parts[1:-2]).strip()
        if not raw_label:
            raise ValueError(f"{path.name}: empty vertex label on node {nid}")
        if not (math.isfinite(x) and math.isfinite(y)):
            raise ValueError(f"{path.name}: non-finite coordinates on node {nid}")

        label = raw_label
        key = raw_label.lower()
        if key in seen_ci_labels:
            label = f"{raw_label} [id={nid}]"
            disambiguations.append({
                "node_id": nid,
                "raw_label": raw_label,
                "disambiguated_label": label,
                "collides_case_insensitively_with_node_id": seen_ci_labels[key],
            })
        seen_ci_labels[label.lower()] = nid
        nodes.append({"id": nid, "label": label, "x": x, "y": y})

    edges: list[dict] = []
    min_idx = 1 if is_space else 5
    sep = " " if is_space else ","
    label_start = 1 if is_space else 4
    for line in lines[v_start + n_nodes : expected_lines]:
        parts = line.split() if is_space else [p.strip() for p in line.split(",")]
        eid = int(parts[0])
        found = False
        for idx in range(min_idx, len(parts)):
            try:
                count = int(parts[idx])
            except ValueError:
                continue
            if count >= 0 and idx + 1 + count == len(parts):
                try:
                    members = [int(tok) for tok in parts[idx + 1 :]]
                except ValueError:
                    continue
                label = sep.join(parts[label_start:idx]).strip()
                edges.append({"id": eid, "label": label, "nodes": members})
                found = True
                break
            # Unary edges in HGPolyVis .er files carry a trailing monogon orientation float.
            if count == 1 and idx + 3 == len(parts):
                try:
                    members = [int(parts[idx + 1])]
                    float(parts[idx + 2])
                except ValueError:
                    continue
                label = sep.join(parts[label_start:idx]).strip()
                edges.append({"id": eid, "label": label, "nodes": members})
                found = True
                break
        if not found:
            raise ValueError(f"{path.name}: could not parse edge line {line!r}")

    data = {"nodes": nodes, "hyperedges": edges}
    meta = {
        "format": "space_delimited_3d_xy_plane" if is_space else "comma_delimited_2d_with_colors",
        "has_published_xy": True,
        "label_disambiguations": disambiguations,
    }
    return data, meta


def freeze_deterministic_xy(
    data: dict,
    *,
    iterations: int = 120,
    scale: float = 10.0,
) -> dict:
    """One-shot deterministic 2D XY freezing for coordinate-less hypergraphs.

    Uses a deterministic bipartite-clique spectral + Fruchterman-Reingold
    refinement (zero random state) followed by starrize boundary ordering,
    producing an immutable fixed XY input before any Z-layer optimization.
    """
    nodes = [dict(node) for node in data["nodes"]]
    edges = [dict(edge) for edge in data["hyperedges"]]
    n = len(nodes)
    if n == 0:
        raise ValueError("Cannot freeze XY for an empty hypergraph")
    id_to_idx = {node["id"]: idx for idx, node in enumerate(nodes)}

    adj = np.zeros((n, n), dtype=float)
    for edge in edges:
        mems = [id_to_idx[nid] for nid in dict.fromkeys(edge["nodes"])]
        if len(mems) < 2:
            continue
        w = 1.0 / (len(mems) - 1)
        for a in range(len(mems)):
            for b in range(a + 1, len(mems)):
                u, v = mems[a], mems[b]
                adj[u, v] += w
                adj[v, u] += w

    # Deterministic spectral / circular initialization.
    if n == 1:
        pos = np.zeros((1, 2), dtype=float)
    elif n == 2:
        pos = np.array([[-1.0, 0.0], [1.0, 0.0]], dtype=float)
    else:
        deg = adj.sum(axis=1)
        lap = np.diag(deg) - adj
        _, eigvecs = np.linalg.eigh(lap)
        pos = eigvecs[:, 1:3].copy()
        if pos.shape[1] < 2 or np.linalg.norm(pos) < 1e-10:
            angles = np.linspace(0.0, 2.0 * math.pi, n, endpoint=False)
            pos = np.column_stack((np.cos(angles), np.sin(angles)))
        # Break any exact symmetries deterministically by index offset.
        golden = math.pi * (3.0 - math.sqrt(5.0))
        for i in range(n):
            pos[i] += 1e-3 * np.array([math.cos(i * golden), math.sin(i * golden)])

        # Normalize and run deterministic repulsion-attraction sweeps.
        pos -= pos.mean(axis=0)
        rms = float(np.sqrt(np.mean(np.sum(pos * pos, axis=1))))
        if rms > 1e-12:
            pos *= scale / rms
        k_opt = scale / math.sqrt(max(n, 1))
        src_idx, dst_idx = np.nonzero(np.triu(adj, k=1))
        src_w = adj[src_idx, dst_idx]
        for step in range(iterations):
            temp = (0.15 * scale) * (1.0 - step / max(iterations, 1))
            disp = np.zeros_like(pos)
            # Repulsion
            for i in range(n):
                diff = pos[i] - pos
                dist2 = np.sum(diff * diff, axis=1)
                dist2[i] = math.inf
                dist = np.sqrt(np.maximum(dist2, 1e-12))
                disp[i] += np.sum((k_opt * k_opt / dist2)[:, None] * (diff / dist[:, None]), axis=0)
            # Attraction
            if len(src_idx):
                diff_e = pos[src_idx] - pos[dst_idx]
                dist_e = np.linalg.norm(diff_e, axis=1)
                force_e = ((dist_e * src_w) / max(k_opt, 1e-9))[:, None] * (
                    diff_e / np.maximum(dist_e, 1e-12)[:, None]
                )
                np.add.at(disp, src_idx, -force_e)
                np.add.at(disp, dst_idx, force_e)
            dnorm = np.linalg.norm(disp, axis=1)
            step_vec = disp / np.maximum(dnorm, 1e-12)[:, None] * np.minimum(dnorm, temp)[:, None]
            pos += step_vec

    pos -= pos.mean(axis=0)
    for idx, node in enumerate(nodes):
        node["x"] = round(float(pos[idx, 0]), 12)
        node["y"] = round(float(pos[idx, 1]), 12)

    pos_arr = np.array([[n_obj["x"], n_obj["y"]] for n_obj in nodes], dtype=float)
    frozen_edges = []
    for edge in edges:
        mems = [id_to_idx[nid] for nid in dict.fromkeys(edge["nodes"])]
        if len(mems) >= 3:
            ordered = [nodes[i]["id"] for i in starrize(mems, pos_arr).tolist()]
        else:
            ordered = [nodes[i]["id"] for i in mems]
        frozen_edges.append({k: v for k, v in edge.items() if k != "layer"} | {"nodes": ordered})
    return {"nodes": nodes, "hyperedges": frozen_edges}


def benchmark_strtree_vs_bruteforce(data: dict) -> dict:
    """Measure STRtree overlap preprocessing vs naive all-pairs check."""
    xy = {node["id"]: (node["x"], node["y"]) for node in data["nodes"]}
    polygons = []
    source_indices = []
    for i, edge in enumerate(data["hyperedges"]):
        ring = [pt for pt, _ in groupby(xy[nid] for nid in edge["nodes"])]
        if ring and ring[-1] == ring[0]:
            ring.pop()
        if len(ring) < 3:
            continue
        geom = Polygon(ring)
        if not geom.is_valid:
            geom = geom.buffer(0)
        if not geom.is_empty:
            polygons.append(geom)
            source_indices.append(i)

    t0 = time.perf_counter()
    tree = STRtree(polygons)
    ov_str = set()
    for left, right in tree.query(polygons, predicate="intersects").T:
        if left < right and polygons[left].intersection(polygons[right]).area > 1e-9:
            ov_str.add((source_indices[left], source_indices[right]))
    strtree_seconds = time.perf_counter() - t0

    t1 = time.perf_counter()
    ov_bf = set()
    for left, right in combinations(range(len(polygons)), 2):
        if polygons[left].intersects(polygons[right]) and polygons[left].intersection(polygons[right]).area > 1e-9:
            ov_bf.add((source_indices[left], source_indices[right]))
    bruteforce_seconds = time.perf_counter() - t1

    if ov_str != ov_bf:
        raise RuntimeError("STRtree and brute-force overlap sets disagree")

    return {
        "polygon_face_count": len(polygons),
        "candidate_all_pairs": len(polygons) * (len(polygons) - 1) // 2,
        "overlap_count": len(ov_str),
        "strtree_seconds": strtree_seconds,
        "bruteforce_seconds": bruteforce_seconds,
        "speedup_vs_bruteforce": bruteforce_seconds / max(strtree_seconds, 1e-9),
    }


def build_hgpolyvis_benchmarks(
    raw_dir: Path = DEFAULT_RAW_DIR,
    output_dir: Path = DEFAULT_OUTPUT_DIR,
) -> dict:
    outputs = {}
    datasets_summary: dict[str, dict] = {}
    for spec in HGPOLYVIS_SPECS:
        raw_path = raw_dir / spec["raw_filename"]
        data, parse_meta = parse_er_file(raw_path)
        out_path = output_dir / spec["output_filename"]
        write_json(out_path, data)
        outputs[spec["output_filename"]] = out_path

        problem = PolygonProblem(data)
        geometry = make_geometry(out_path, REG)
        xs = [n["x"] for n in data["nodes"]]
        ys = [n["y"] for n in data["nodes"]]
        x_span = max(xs) - min(xs)
        y_span = max(ys) - min(ys)
        arities = Counter(len(e["nodes"]) for e in data["hyperedges"])

        summary = summarize_dataset(out_path, data=data, reg=REG)
        summary.update({
            "title": spec["title"],
            "source_paper": spec["source_paper"],
            "raw_source_file": (
                raw_path.relative_to(REPO_ROOT).as_posix()
                if raw_path.is_relative_to(REPO_ROOT)
                else raw_path.name
            ),
            "raw_source_sha256": file_hash(raw_path),
            "parse_metadata": parse_meta,
            "xy_freeze_policy": "published_2d_coordinates_frozen_verbatim",
            "polygon_count": sum(v for k, v in arities.items() if k >= 3),
            "binary_count": arities.get(2, 0),
            "unary_count": arities.get(1, 0),
            "max_arity": max(arities),
            "x_bounds": [min(xs), max(xs)],
            "y_bounds": [min(ys), max(ys)],
            "x_span": x_span,
            "y_span": y_span,
            "aspect_ratio_xy": max(x_span, y_span) / max(min(x_span, y_span), 1e-12),
            "strtree_benchmark": benchmark_strtree_vs_bruteforce(data),
            "overlap_profile": overlap_profile(geometry),
        })
        datasets_summary[spec["output_filename"]] = summary

    payload = {
        "source_license": "CC0 1.0 Public Domain Dedication (DBLP via HGPolyVis)",
        "regularization": REG,
        "coordinate_freeze_rule": (
            "Freeze published 2D XY verbatim when present; otherwise apply deterministic "
            "one-shot spectral/FR 2D freeze (freeze_deterministic_xy) before any Z optimization."
        ),
        "datasets": datasets_summary,
    }
    summary_path = output_dir / "hgpolyvis_benchmarks_summary.json"
    write_json(summary_path, payload)
    outputs["hgpolyvis_benchmarks_summary.json"] = summary_path
    return {"outputs": outputs, "summary": payload}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path, default=DEFAULT_RAW_DIR)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    args = parser.parse_args(argv)
    result = build_hgpolyvis_benchmarks(raw_dir=args.raw_dir, output_dir=args.output_dir)
    for name, info in result["summary"]["datasets"].items():
        ob = info["overlap_bounds"]
        st = info["strtree_benchmark"]
        print(
            f"{name}: V={info['vertex_count']}, E={info['hyperedge_count']}, "
            f"overlaps={ob['overlap_count']}, dsatur={ob['dsatur_upper_bound']}, "
            f"STRtree={st['strtree_seconds']:.4f}s (vs {st['bruteforce_seconds']:.4f}s)"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
